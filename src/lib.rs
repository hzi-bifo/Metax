pub mod db;
pub mod info;
pub mod logging;
pub mod mapper;
pub mod profiler;
pub mod progress;
pub mod sequencer;
pub mod taxonomy;

use std::path::Path;
use std::sync::Arc;

use anyhow::{anyhow, bail, Context, Result};
use mapper::{
    existing_mapping_output, is_mapping_consumer_closed, Mapper, MappingOutput, MappingProgressLog,
    StreamingStructuredMappingOutput,
};
use profiler::{Host, Profiler, ProfilerConfig};
use taxonomy::{Taxonomy, TaxonomyRecord};

use crate::db::{
    build_database, genome_species_next_to_markers, DatabaseMetadata, IndexTaxa, MetamIndexOptions,
    ReferenceTypes,
};
use crate::logging::init_logging;
use crate::mapper::staging::{human_bytes, is_storage_exhausted, plan_staging_directory};
use crate::mapper::tsv::{
    load_mapping_run_metadata, new_shared_metam_profile, validate_mapping_database_summary,
    MappingProfilerMetadata, MappingRunMetadata, SharedMetamProfile,
};
use crate::profiler::ProfileMode;
use crate::progress::ProgressOptions;
use crate::sequencer::Sequencer;

pub struct MetaxApp {
    pub config: AppConfig,
}

enum PreparedMapping {
    Metam {
        output: MappingOutput,
        db: String,
    },
    MetamStream {
        mapper: Mapper,
        profile: SharedMetamProfile,
        db: String,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct ResolvedProfilerThresholds {
    identity: f64,
    mapped_len: usize,
    fraction: f64,
    sampled_mean_base_accuracy: Option<f64>,
    /// Claimed accuracy behind an automatic long-read identity cutoff, which
    /// the profiler lowers when the reads align worse.
    identity_check_accuracy: Option<f64>,
}

impl ResolvedProfilerThresholds {
    /// The settings a mapping file records; `strain` (`strain=`): the mapper
    /// keeps the best mapping of every genome, for the genome level.
    fn mapping_metadata(self, strain: bool) -> MappingProfilerMetadata {
        MappingProfilerMetadata {
            strain,
            identity: self.identity,
            mapped_len: self.mapped_len,
            fraction: self.fraction,
            sampled_mean_base_accuracy: self.sampled_mean_base_accuracy,
        }
    }
}

// CLI-facing configuration that gets resolved into profiler settings.
#[derive(Debug, Clone)]
pub struct AppConfig {
    /// Also profile the genomes within each kept species (`--strain`).
    pub genome_level: bool,
    // Input database and taxonomy locations.
    pub db: Option<String>,
    pub dmp_dir: Option<String>,
    /// Profile with a taxonomy dump that lacks database taxids.
    pub skip_missing_taxa: bool,
    /// Profile without a taxonomy dump (`--no-taxdmp`).
    pub no_taxdmp: bool,
    // Input reads (comma-separated for paired-end).
    pub input_sequences: Option<String>,
    pub outprefix: String,
    pub threads: usize,
    pub resume: bool,
    pub reuse_mappings: Option<String>,
    pub sequencer: Sequencer,
    pub is_paired: bool,
    pub mode: ProfileMode,
    // Optional overrides for profiling thresholds.
    pub max_em_iterations: usize,
    pub lenient_mapping_input: bool,
    pub identity: Option<f64>,
    /// Mean base accuracy of the reads, for a saved mapping that does not
    /// record it.
    pub base_accuracy: Option<f64>,
    pub mapped_len: Option<usize>,
    pub breadth: Option<f64>,
    pub chunk_breadth: Option<f64>,
    /// Multiplicative adjustment for an automatically estimated chunk-breadth
    /// cutoff; 1.0 leaves it as estimated.
    pub chunk_breadth_scale: f64,
    pub min_reads: Option<usize>,
    pub min_oebr: Option<f64>,
    pub min_coebr: Option<f64>,
    /// `--pcr-amplified`: evenness under the sample's GC curve.
    pub pcr_amplified: bool,
    pub min_marker_genes: usize,
    pub relative_identity_gap: Option<f64>,
    /// `--no-relative-identity-gap`: no default gap either.
    pub no_relative_identity_gap: bool,
    /// The levels above species and the even-coverage species; off with
    /// `--strict-coverage`.
    pub above_species: bool,
    pub estimate_unclassified: bool,
    pub identity_margin: Option<f64>,
    /// `--no-identity-margin`: no default margin either.
    pub no_identity_margin: bool,
    pub fraction: Option<f64>,
    pub save_decisions: bool,
    /// Write the optional per-read classification table.
    pub save_classifications: bool,
    /// Force mapped-read basis for the chunk-breadth estimate.
    ///
    /// `false` = auto (mapped basis auto-forced for low-map runs without
    /// `--host`, else total-read basis).
    /// `true` = use mapped-read basis regardless of mapping rate.
    pub by_aligned: bool,
    /// Lower-bound identity of reads without a species-level candidate for
    /// the levels above species (default 0.80).
    pub genus_identity: f64,
    /// Strict upper bound on mapping rate for the low-map path (default 0.30).
    pub low_map_rate_threshold: f64,
    pub keep_mapping_output: bool,
    /// Use the direct mapper-to-profiler channel instead of disk staging.
    pub stream_mappings: bool,
    /// Explicit directory for temporary staged mappings.
    pub temp_dir: Option<String>,
    /// `--host` with its pathogen table (`--pathogen-table`).
    pub host: Option<Host>,
    pub verbose: bool,
    pub very_verbose: bool,
    pub progress: bool,
    pub no_progress: bool,
    pub progress_interval: u64,
    // Extra mapper args passed after `--`.
    pub extra_args: Vec<String>,
}

/// Head reads sampled to estimate long-read base quality (fewer if the sample
/// is smaller).
const QUALITY_SAMPLE_READS: usize = 10_000;
/// Safety cap on quality bytes tallied while sampling, so a few pathologically
/// long reads cannot stall startup.
const QUALITY_SAMPLE_MAX_BASES: u64 = 250_000_000;
/// Mean predicted per-base accuracy below which long reads count as noisy.
pub(crate) const NOISY_LONG_READ_ACCURACY: f64 = 0.95;
/// Mean predicted per-base accuracy below which long reads get no strain beyond
/// each species' first (`--strain`): about seven errors in 100 bases.
const FURTHER_STRAIN_ACCURACY: f64 = 0.93;
/// Hard lower bound for the self-calibrated long-read identity cutoff.
const ADAPTIVE_IDENTITY_FLOOR: f64 = 0.84;
/// Hard lower bound for the short-read identity cutoff set from base accuracy:
/// qualities that are wrong or under-stated never let a species claim reads
/// below the usual species boundary.
const SHORT_READ_IDENTITY_FLOOR: f64 = 0.95;
/// `--identity-margin` when it is on without a value or by default.
pub const DEFAULT_IDENTITY_MARGIN: f64 = 0.025;
/// `--relative-identity-gap` for single-end short reads on a fractional
/// database.
const FRACTIONAL_SINGLE_END_RELATIVE_IDENTITY_GAP: f64 = 0.01;

/// Whether long reads with this sampled mean predicted base accuracy are
/// noisy. Their identity cutoff self-calibrates, and the mapper also accepts
/// seeds whose first strobe alone matches, because both strobes of a seed are
/// rarely free of errors in such reads.
fn is_noisy_long_read_accuracy(accuracy: f64) -> bool {
    accuracy.is_finite() && accuracy < NOISY_LONG_READ_ACCURACY
}

/// Whether reads from `sequencer` with this sampled mean predicted base
/// `accuracy` are noisy long reads.
fn noisy_long_reads(sequencer: Sequencer, accuracy: Option<f64>) -> bool {
    sequencer.is_long_read() && accuracy.is_some_and(is_noisy_long_read_accuracy)
}

/// Map a sampled mean predicted base accuracy to a self-calibrated long-read
/// identity cutoff, or `None` to keep the preset cutoff.
///
/// Samples that are not noisy keep the preset. Otherwise the cutoff is
/// `accuracy - margin`, where the margin is wider for recall and narrower for
/// precision, and never below [`ADAPTIVE_IDENTITY_FLOOR`]. Note that
/// base-quality accuracy reflects sequencing error only, not reference
/// divergence, so a low-quality sample's reads align a little below their base
/// quality; the margin absorbs that.
pub(crate) fn adaptive_identity_from_accuracy(accuracy: f64, mode: ProfileMode) -> Option<f64> {
    if !is_noisy_long_read_accuracy(accuracy) {
        return None;
    }
    Some(identity_below_accuracy(accuracy, mode))
}

/// An identity cutoff that leaves the profile mode's room for divergence from
/// the reference below the reads' own base accuracy: wider for recall,
/// narrower for precision, never below [`ADAPTIVE_IDENTITY_FLOOR`]. For short
/// reads the room equals the gap between error-free reads and the preset
/// cutoff, so error-free reads keep the preset.
fn identity_below_accuracy(accuracy: f64, mode: ProfileMode) -> f64 {
    let margin = match mode {
        ProfileMode::Recall => 0.04,
        ProfileMode::Default => 0.03,
        ProfileMode::Precision => 0.02,
    };
    (accuracy - margin).max(ADAPTIVE_IDENTITY_FLOOR)
}

impl AppConfig {
    /// Whether this run takes the read-level gates recorded in a reused
    /// mapping file: one made in the same mode, and, without the genome level,
    /// one made without strain-level candidates.
    fn takes_recorded_gates(&self, metadata: &MappingRunMetadata) -> bool {
        metadata.mapper_mode == self.mode.as_str()
            && (self.genome_level || !metadata.profiler.strain)
    }

    /// `--identity-margin` and `--relative-identity-gap` for this run. On a
    /// fractional database the reads of a genome's unindexed part land on
    /// indexed relatives. The margin is on by default for Illumina reads,
    /// paired or on such a database (the profiler applies it only where
    /// genomes are indexed in part); the gap for single-end short reads on
    /// such a database, which have no mate to tell relatives apart. A value
    /// given or switched off takes precedence.
    fn identity_guards(&self, fractional: bool) -> (Option<f64>, Option<f64>) {
        let illumina = self.sequencer.is_illumina();
        let fractional_single_end = fractional && illumina && !self.is_paired;
        let margin = self.identity_margin.or_else(|| {
            (illumina && (self.is_paired || fractional) && !self.no_identity_margin)
                .then_some(DEFAULT_IDENTITY_MARGIN)
        });
        let gap = self.relative_identity_gap.or_else(|| {
            (fractional_single_end && !self.no_relative_identity_gap)
                .then_some(FRACTIONAL_SINGLE_END_RELATIVE_IDENTITY_GAP)
        });
        (margin, gap)
    }
}

fn display_guard(value: Option<f64>) -> String {
    value.map_or_else(|| "off".to_string(), |value| value.to_string())
}

impl MetaxApp {
    pub fn run(&self) -> Result<()> {
        // Orchestrate mapping, profiling, and optional compression.
        self.validate_chunk_breadth_configuration()?;
        init_logging("MAIN", Some(format!("{}.log", self.config.outprefix)))?;
        if self.config.very_verbose {
            let main_command = self.build_main_command();
            log::info!(target: "MAIN", "Command:\n{}", main_command);
        }
        // Resolve or install the taxonomy dump before starting an expensive
        // mapping run. A database of labels, and `--no-taxdmp`, take none.
        let database = self
            .config
            .db
            .as_deref()
            .map(|db| crate::db::database_directory(Path::new(db)))
            .transpose()?;
        let labelled = database
            .as_deref()
            .map(crate::db::names_taxa_by_labels)
            .transpose()?
            .unwrap_or(false);
        if labelled && self.config.dmp_dir.is_some() {
            bail!("the database names its taxa by labels (built with --no-taxdmp) and takes no taxonomy dump (--dmp-dir)");
        }
        if labelled && self.config.host.is_some() {
            bail!("--host needs a database of NCBI taxids; this one names its taxa by labels (built with --no-taxdmp)");
        }
        if let (true, Some(database)) = (self.config.pcr_amplified, database.as_deref()) {
            if crate::db::is_fractional(database)? {
                bail!("--pcr-amplified needs a database of whole genomes, not a fractional one");
            }
        }
        let taxonomy_source = (!labelled && !self.config.no_taxdmp)
            .then(|| Taxonomy::prepare_dmp(self.config.dmp_dir.as_deref(), database.as_deref()))
            .transpose()?;
        let taxonomy_record = match &taxonomy_source {
            Some(_) => database
                .as_deref()
                .map(TaxonomyRecord::load_from_database)
                .transpose()?
                .flatten(),
            None => None,
        };
        let check_taxonomy = |taxonomy: &Taxonomy, source: &taxonomy::TaxonomySource| {
            taxonomy_record.as_ref().map_or(Ok(()), |record| {
                record.check(taxonomy, source.path(), self.config.skip_missing_taxa)
            })
        };
        match &taxonomy_source {
            // Another dump than the database's own is checked now, so that a
            // wrong one fails before mapping; the database's own dump is
            // checked when it is loaded for profiling.
            Some(source) => {
                if !source.is_database_dump() {
                    check_taxonomy(&source.load()?, source)?;
                }
                if database.is_some() && taxonomy_record.is_none() {
                    log::info!(
                        target: "TAXONOMY",
                        "The database has no taxonomy record; the taxonomy dump is not checked against it."
                    );
                }
            }
            None if labelled => log::info!(
                target: "TAXONOMY",
                "The database names its taxa by labels: the taxonomy comes from their lineages."
            ),
            None => log::info!(
                target: "TAXONOMY",
                "No taxonomy dump (--no-taxdmp): each reference's taxa as the database names them, without common-ancestor rows above species."
            ),
        }
        // Resolve read-level profiler gates before mapping so saved mapping
        // metadata records the exact values used by this run. Resume/reuse
        // loads those values first, making profiling reproducible without the
        // original FASTQ quality strings.
        let mapping_metadata = self.mapping_metadata_for_thresholds()?;
        let thresholds = self.resolve_thresholds(mapping_metadata.as_ref());
        // The database's own taxonomy dump does not depend on the reads: it is loaded on a
        // thread of its own while the mapping is prepared (one thread, against the mapping's
        // many), and checked after.
        let (prepared_mapping, taxonomy) = std::thread::scope(|scope| {
            let loading = taxonomy_source
                .as_ref()
                .filter(|source| source.is_database_dump())
                .map(|source| scope.spawn(|| source.load()));
            let prepared_mapping =
                self.prepare_mapping(thresholds.mapping_metadata(self.config.genome_level));
            let taxonomy = match loading {
                Some(loading) => Some(
                    loading
                        .join()
                        .unwrap_or_else(|panic| std::panic::resume_unwind(panic)),
                ),
                None => taxonomy_source.as_ref().map(|source| source.load()),
            };
            (prepared_mapping, taxonomy)
        });
        let prepared_mapping = prepared_mapping?;
        if self.config.sequencer.is_illumina() {
            log::info!(
                target: "MAIN",
                "Taxonomy profiling for Illumina short reads."
            );
        } else {
            log::info!(
                target: "MAIN",
                "Taxonomy profiling for {} reads.",
                self.config.sequencer
            );
        }
        let taxonomy = taxonomy.transpose()?;
        if let (Some(taxonomy), Some(source)) = (&taxonomy, &taxonomy_source) {
            if source.is_database_dump() {
                check_taxonomy(taxonomy, source)?;
            }
        }
        let profiler_config = self.build_profiler_config(&prepared_mapping, thresholds)?;
        let taxonomy =
            match taxonomy {
                Some(taxonomy) => taxonomy,
                None => taxonomy_without_dump(profiler_config.db_metadata.as_deref().ok_or_else(
                    || anyhow!("profiling without a taxonomy dump needs the database"),
                )?)?,
            };
        let profiler = Profiler::new(profiler_config, taxonomy);
        match prepared_mapping {
            PreparedMapping::MetamStream {
                mapper, profile, ..
            } => {
                self.run_structured_mapping(profiler, mapper, profile)?;
            }
            PreparedMapping::Metam { output, .. } => {
                let profile_result = profiler.run();
                if let Err(profile_error) = profile_result {
                    match output.preserve_after_failure() {
                        Ok(Some(path)) => log::warn!(
                            target: "MAPPER",
                            "Profiling failed; preserving completed temporary mapping output at {}.",
                            path.display()
                        ),
                        Ok(None) => {}
                        Err(preserve_error) => log::warn!(
                            target: "MAPPER",
                            "Profiling failed and the temporary mapping output could not be preserved: {:#}",
                            preserve_error
                        ),
                    }
                    return Err(profile_error);
                }
                output.cleanup_after_success()?;
            }
        }
        Ok(())
    }

    fn validate_chunk_breadth_configuration(&self) -> Result<()> {
        let factor = self.config.chunk_breadth_scale;
        if !factor.is_finite() || factor <= 0.0 {
            return Err(anyhow!(
                "chunk-breadth scale must be a finite value greater than zero, got {factor}"
            ));
        }
        if factor != 1.0 && self.config.chunk_breadth.is_some() {
            return Err(anyhow!(
                "chunk-breadth scale cannot be combined with an explicit minimum chunk breadth"
            ));
        }
        Ok(())
    }

    fn run_structured_mapping(
        &self,
        profiler: Profiler,
        mapper: Mapper,
        profile: SharedMetamProfile,
    ) -> Result<()> {
        let stream = mapper.spawn_structured_stream(
            self.config.threads,
            self.config.sequencer,
            self.config.is_paired,
            self.config.mode,
            self.config.very_verbose,
            &self.config.extra_args,
            self.profile_progress_options(),
            MappingProgressLog::streamed_default(!self.config.no_progress),
            profile,
        )?;
        let StreamingStructuredMappingOutput {
            receiver,
            profile: _profile,
            worker,
        } = stream;
        let profile_result =
            profiler.run_with_metam_mappings(receiver, "in-process structured mapping stream");
        let worker_result = worker
            .join()
            .map_err(|_| anyhow!("in-process mapper worker panicked"))?;
        match (profile_result, worker_result) {
            (Ok(()), Ok(())) => {
                log::info!(target: "MAPPER", "Structured streaming mapping finished.");
                Ok(())
            }
            (Ok(()), Err(worker_err)) => Err(worker_err),
            (Err(profile_err), Ok(())) => Err(profile_err),
            (Err(profile_err), Err(worker_err)) if is_mapping_consumer_closed(&worker_err) => {
                Err(anyhow!(
                    "profiler failed while consuming mappings: {profile_err:#}\nmapper then stopped: {worker_err:#}"
                ))
            }
            (Err(profile_err), Err(worker_err)) => Err(anyhow!(
                "in-process mapper failed: {worker_err:#}\nprofiler then stopped: {profile_err:#}"
            )),
        }
    }

    fn mapping_metadata_for_thresholds(&self) -> Result<Option<MappingRunMetadata>> {
        if let Some(path) = self.config.reuse_mappings.as_deref() {
            return load_mapping_run_metadata(Path::new(path)).map(Some);
        }
        if self.config.resume {
            if let Some(output) = existing_mapping_output(&self.config.outprefix) {
                return load_mapping_run_metadata(Path::new(&output.mappings_tsv)).map(Some);
            }
        }
        Ok(None)
    }

    fn prepare_mapping(&self, profiler: MappingProfilerMetadata) -> Result<PreparedMapping> {
        if let Some(existing) = self.existing_mapping()? {
            return Ok(existing);
        }
        let input_sequences = self
            .config
            .input_sequences
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("Please specify the input reads files."))?;
        let db = self
            .config
            .db
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("Please specify the reference database file."))?;
        let sequences: Vec<String> = input_sequences
            .split(',')
            .map(|s| s.trim().to_string())
            .collect();
        // Invoke the in-process mapper with preset + mode parameters.
        // Short reads record their accuracy too, for their identity cutoff;
        // only long reads switch the mapper's seeding.
        let noisy_long_reads =
            noisy_long_reads(self.config.sequencer, profiler.sampled_mean_base_accuracy);
        let mapper = Mapper::new(
            db.clone(),
            sequences,
            self.config.outprefix.clone(),
            noisy_long_reads,
            profiler.identity,
        )
        .with_genome_level(self.config.genome_level);
        if self.config.verbose || self.config.very_verbose {
            log::info!(
                target: "MAIN",
                "Running mapping with {} threads against {}.",
                self.config.threads,
                db
            );
        } else {
            log::info!(
                target: "MAIN",
                "Running mapping with {} threads.",
                self.config.threads
            );
        }
        log::info!(
            target: "MAPPER",
            "Alignment vectors: {}.",
            match metam::mapper::lane_kernel() {
                metam::mapper::LaneKernel::Avx512 => "AVX-512",
                metam::mapper::LaneKernel::Avx2 => "AVX2 (no AVX-512 on this CPU)",
                metam::mapper::LaneKernel::Portable => "portable (no AVX2 on this CPU)",
            }
        );
        if self.config.stream_mappings {
            return Ok(PreparedMapping::MetamStream {
                mapper,
                profile: new_shared_metam_profile(),
                db: db.clone(),
            });
        }
        let progress_log = MappingProgressLog::streamed_default(!self.config.no_progress);
        let output = if self.config.keep_mapping_output {
            mapper.run_saved(
                self.config.threads,
                self.config.sequencer,
                self.config.is_paired,
                self.config.mode,
                profiler,
                self.config.very_verbose,
                &self.config.extra_args,
                self.profile_progress_options(),
                progress_log,
            )?
        } else {
            self.run_staged(&mapper, profiler, progress_log)?
        };
        Ok(PreparedMapping::Metam {
            output,
            db: db.clone(),
        })
    }

    /// A saved mapping to profile without running the mapper: the file of
    /// `--reuse-mapping`, or with `--resume` the `<PREFIX>.mapping.tsv.gz`
    /// when it exists.
    fn existing_mapping(&self) -> Result<Option<PreparedMapping>> {
        if let Some(ref reuse) = self.config.reuse_mappings {
            let db =
                self.config.db.as_ref().ok_or_else(|| {
                    anyhow!("--reuse-mapping requires the matching --db directory")
                })?;
            log::info!(
                target: "MAIN",
                "Profiling mapping records from {} against database metadata in {} without running the mapper.",
                reuse,
                db
            );
            return Ok(Some(PreparedMapping::Metam {
                output: MappingOutput::reused(Path::new(reuse).to_path_buf()),
                db: db.clone(),
            }));
        }
        if !self.config.resume {
            return Ok(None);
        }
        let Some(output) = existing_mapping_output(&self.config.outprefix) else {
            log::warn!(
                target: "MAIN",
                "Resume requested, but {}.mapping.tsv.gz was not found; running mapping from scratch.",
                self.config.outprefix
            );
            return Ok(None);
        };
        log::info!(
            target: "MAIN",
            "Resume taxonomy profiling with existing mapping output."
        );
        let db = self
            .config
            .db
            .as_ref()
            .ok_or_else(|| anyhow!("--resume requires the matching --db directory"))?;
        Ok(Some(PreparedMapping::Metam {
            output,
            db: db.clone(),
        }))
    }

    /// Run the mapper into a temporary file. When the temporary storage fills
    /// up, the mapping runs again in the output directory.
    fn run_staged(
        &self,
        mapper: &Mapper,
        profiler: MappingProfilerMetadata,
        progress_log: MappingProgressLog,
    ) -> Result<MappingOutput> {
        let plan = plan_staging_directory(self.config.temp_dir.as_deref(), &self.config.outprefix)?;
        log::info!(
            target: "MAPPER",
            "Staging mappings in '{}'{}; the file will be removed after successful profiling.",
            plan.directory.display(),
            plan.available_bytes
                .map(|bytes| format!(" ({} available)", human_bytes(bytes)))
                .unwrap_or_default()
        );
        let run_in = |directory: &Path| {
            mapper.run_temporary(
                directory,
                self.config.threads,
                self.config.sequencer,
                self.config.is_paired,
                self.config.mode,
                profiler,
                self.config.very_verbose,
                &self.config.extra_args,
                self.profile_progress_options(),
                progress_log,
            )
        };
        match (run_in(&plan.directory), &plan.fallback_directory) {
            (Err(error), Some(fallback)) if is_storage_exhausted(&error) => {
                log::warn!(
                    target: "MAPPER",
                    "Temporary mapping storage filled while mapping; retrying in output directory '{}'. The mapping stage will run again.",
                    fallback.display()
                );
                run_in(fallback)
            }
            (staged, _) => staged,
        }
    }

    fn build_main_command(&self) -> String {
        fn fmt_option<T: ToString>(value: &Option<T>) -> String {
            value
                .as_ref()
                .map(|v| v.to_string())
                .unwrap_or_else(|| "None".to_string())
        }

        // Render boolean flags as CLI switches for logging/debugging.
        let bool_params = [
            (self.config.resume, "-r"),
            (self.config.genome_level, "--strain"),
            (self.config.no_taxdmp, "--no-taxdmp"),
            (self.config.save_decisions, "--save-decisions"),
            (self.config.save_classifications, "--save-classification"),
            (self.config.by_aligned, "--by-mapped"),
            (!self.config.above_species, "--strict-coverage"),
            (self.config.estimate_unclassified, "--estimate-unclassified"),
            (self.config.pcr_amplified, "--pcr-amplified"),
            (self.config.lenient_mapping_input, "--lenient-mapping-input"),
            (self.config.keep_mapping_output, "--save-mapping"),
            (self.config.stream_mappings, "--stream-mappings"),
            (self.config.verbose, "--verbose"),
            (self.config.very_verbose, "--very-verbose"),
        ]
        .iter()
        .filter(|(given, _)| *given)
        .map(|(_, flag)| *flag)
        .collect::<Vec<_>>()
        .join(" ");

        // Render mode as CLI string for logging/debugging.
        let mode = match self.config.mode {
            ProfileMode::Recall => "recall",
            ProfileMode::Precision => "precision",
            ProfileMode::Default => "default",
        };

        format!(
            concat!(
                "metax profile --db {} \\\n",
                "    --dmp-dir {} \\\n",
                "    -i {} \\\n",
                "    -o {} \\\n",
                "    -t {} \\\n",
                "    --reuse-mapping {} \\\n",
                "    --temp-dir {} \\\n",
                "    --sequencer {} \\\n",
                "    --mode {} \\\n",
                "    --max-em-iterations {} \\\n",
                "    --min-identity {} \\\n",
                "    -m {} \\\n",
                "    --min-breadth {} \\\n",
                "    --min-chunk-breadth {} \\\n",
                "    --chunk-breadth-scale {} \\\n",
                "    --min-reads {} \\\n",
                "    --min-oebr {} \\\n",
                "    --min-coebr {} \\\n",
                "    --min-marker-genes {} \\\n",
                "    --relative-identity-gap {} \\\n",
                "    --identity-margin {} \\\n",
                "    -f {} \\\n",
                "    --pathogen-table {} \\\n",
                "    --host {} \\\n",
                "    {} \\\n",
                "    {}"
            ),
            fmt_option(&self.config.db),
            fmt_option(&self.config.dmp_dir),
            fmt_option(&self.config.input_sequences),
            self.config.outprefix,
            self.config.threads,
            fmt_option(&self.config.reuse_mappings),
            fmt_option(&self.config.temp_dir),
            self.config.sequencer,
            mode,
            self.config.max_em_iterations,
            fmt_option(&self.config.identity),
            fmt_option(&self.config.mapped_len),
            fmt_option(&self.config.breadth),
            fmt_option(&self.config.chunk_breadth),
            self.config.chunk_breadth_scale,
            fmt_option(&self.config.min_reads),
            fmt_option(&self.config.min_oebr),
            fmt_option(&self.config.min_coebr),
            self.config.min_marker_genes,
            fmt_option(&self.config.relative_identity_gap),
            fmt_option(&self.config.identity_margin),
            fmt_option(&self.config.fraction),
            fmt_option(&self.config.host.as_ref().map(|host| &host.pathogen_table)),
            fmt_option(&self.config.host.as_ref().map(|host| host.taxid)),
            bool_params,
            self.config.extra_args.join(" ")
        )
    }

    /// Sample mean predicted base accuracy of the reads of input file `index`
    /// (0: single-end or first mate, 1: second mate). Best-effort: FASTA, empty
    /// input, or a read error treats the reads as accurate rather than failing
    /// an otherwise valid run.
    fn sample_base_accuracy(&self, index: usize) -> Option<f64> {
        let path = self
            .config
            .input_sequences
            .as_deref()?
            .split(',')
            .nth(index)
            .filter(|path| !path.is_empty())?;
        match metam::io::sample_mean_base_accuracy(
            path,
            QUALITY_SAMPLE_READS,
            QUALITY_SAMPLE_MAX_BASES,
        ) {
            Ok(accuracy) => accuracy,
            Err(error) => {
                log::warn!(
                    target: "PROFILER",
                    "Could not sample base quality from {path} ({error:#}); treating the reads as accurate (preset identity cutoff, both seed strobes must match).",
                );
                None
            }
        }
    }

    fn resolve_thresholds(
        &self,
        mapping_metadata: Option<&MappingRunMetadata>,
    ) -> ResolvedProfilerThresholds {
        // Fill in default thresholds based on sequencer and profile mode.
        let sequencer = self.config.sequencer;
        let recorded = mapping_metadata
            .filter(|metadata| self.config.takes_recorded_gates(metadata))
            .map(|metadata| metadata.profiler);
        let mut identity = self
            .config
            .identity
            .or_else(|| recorded.map(|profile| profile.identity));
        let mut mapped_len = self
            .config
            .mapped_len
            .or_else(|| recorded.map(|profile| profile.mapped_len));
        let mut fraction = self
            .config
            .fraction
            .or_else(|| recorded.map(|profile| profile.fraction));
        let mut sampled_mean_base_accuracy =
            mapping_metadata.and_then(|metadata| metadata.profiler.sampled_mean_base_accuracy);
        let mut identity_check_accuracy = None;

        if recorded.is_some() {
            log::info!(
                target: "PROFILER",
                "Using profiling settings saved in the mapping file; command-line settings take priority.",
            );
        }

        match sequencer {
            Sequencer::Illumina => {
                let (default_identity, default_mapped, default_fraction) = match self.config.mode {
                    ProfileMode::Recall => (0.96, 50, 0.6),
                    ProfileMode::Precision => (0.98, 50, 0.8),
                    ProfileMode::Default => (0.97, 50, 0.7),
                };
                identity.get_or_insert(default_identity);
                mapped_len.get_or_insert(default_mapped);
                fraction.get_or_insert(default_fraction);
                // The cutoff leaves the profile mode's room for divergence below
                // the reads' own base accuracy, averaged over both mates' files
                // for pairs, so second reads, which carry more sequencing
                // errors, and lower-quality runs are not held to the error-free
                // standard. A cutoff the user sets, now or when the mapping was
                // saved (which then records no accuracy), stays fixed.
                if self.config.identity.is_none() {
                    let accuracy_source = if sampled_mean_base_accuracy.is_some() {
                        "saved mapping metadata"
                    } else if mapping_metadata.is_some() {
                        sampled_mean_base_accuracy = self.config.base_accuracy;
                        "--base-accuracy"
                    } else {
                        let first = self.sample_base_accuracy(0);
                        let second = self
                            .config
                            .is_paired
                            .then(|| self.sample_base_accuracy(1))
                            .flatten();
                        sampled_mean_base_accuracy = match (first, second) {
                            (Some(first), Some(second)) => Some(0.5 * (first + second)),
                            (first, second) => first.or(second),
                        };
                        "input base qualities"
                    };
                    if let Some(accuracy) = sampled_mean_base_accuracy {
                        let cutoff = identity_below_accuracy(accuracy, self.config.mode)
                            .max(SHORT_READ_IDENTITY_FLOOR);
                        log::info!(
                            target: "PROFILER",
                            "Short-read identity cutoff: {cutoff:.4} (mean base accuracy {accuracy:.4} from {accuracy_source}).",
                        );
                        identity = Some(cutoff);
                    }
                }
            }
            Sequencer::Nanopore | Sequencer::PacBio => {
                // One sample of base accuracy serves the run: it tells the
                // mapper whether the reads are noisy and self-calibrates the
                // identity cutoff. Reused mappings carry it, so
                // same-mode reuse is exact and a deliberately changed mode can
                // apply its own margin without the FASTQ.
                let accuracy_source = if sampled_mean_base_accuracy.is_some() {
                    "saved mapping metadata"
                } else {
                    sampled_mean_base_accuracy = self.sample_base_accuracy(0);
                    "input base qualities"
                };
                // Length and fraction are combined with OR for long reads.
                let (default_identity, default_mapped, default_fraction) = match self.config.mode {
                    // Recall relaxes both identity and the
                    // absolute-length gate.
                    ProfileMode::Recall => (0.90, 300, 0.20),
                    ProfileMode::Default => (0.92, 500, 0.20),
                    ProfileMode::Precision => (0.94, 500, 0.30),
                };
                // Noisy long-read samples self-calibrate the identity cutoff
                // from mean predicted base accuracy.
                let calibrated = sampled_mean_base_accuracy.and_then(|accuracy| {
                    adaptive_identity_from_accuracy(accuracy, self.config.mode)
                });
                let automatic_identity = calibrated.unwrap_or(default_identity);
                if identity.is_none() {
                    match (calibrated, sampled_mean_base_accuracy) {
                        (Some(cutoff), Some(accuracy)) => log::info!(
                            target: "PROFILER",
                            "Long-read identity threshold: {cutoff:.4} (auto-calibrated from {accuracy_source}: mean predicted accuracy {accuracy:.4} < {NOISY_LONG_READ_ACCURACY:.2}, floor {ADAPTIVE_IDENTITY_FLOOR:.2}).",
                        ),
                        (None, Some(accuracy)) if accuracy >= NOISY_LONG_READ_ACCURACY => {
                            log::info!(
                                target: "PROFILER",
                                "Long-read identity: mean predicted base accuracy {accuracy:.4} from {accuracy_source} >= {NOISY_LONG_READ_ACCURACY:.2}; keeping the preset identity cutoff.",
                            )
                        }
                        _ => {}
                    }
                    identity = Some(automatic_identity);
                }
                // The profiler lowers an automatic cutoff, also one saved by
                // an earlier automatic run, when the reads align worse than
                // their base qualities claim.
                if self.config.identity.is_none() && identity == Some(automatic_identity) {
                    identity_check_accuracy = sampled_mean_base_accuracy;
                }
                mapped_len.get_or_insert(default_mapped);
                fraction.get_or_insert(default_fraction);
            }
        }

        ResolvedProfilerThresholds {
            identity: identity.unwrap_or(0.0),
            mapped_len: mapped_len.unwrap_or(0),
            fraction: fraction.unwrap_or(0.0),
            sampled_mean_base_accuracy,
            identity_check_accuracy,
        }
    }

    fn build_profiler_config(
        &self,
        mapping: &PreparedMapping,
        thresholds: ResolvedProfilerThresholds,
    ) -> Result<ProfilerConfig> {
        let ResolvedProfilerThresholds {
            identity,
            mapped_len,
            fraction,
            identity_check_accuracy,
            sampled_mean_base_accuracy,
        } = thresholds;
        // Reject invalid resolved thresholds early.
        if identity <= 0.0 || mapped_len == 0 || fraction <= 0.0 {
            return Err(anyhow::anyhow!(
                "Invalid thresholds resolved for profiler: identity {}, mapped length {}, fraction {}",
                identity,
                mapped_len,
                fraction
            ));
        }
        // NOTE: `--genus-identity` and `--low-map-rate-threshold` are
        // validated eagerly at CLI parse time (see main::parse_probability),
        // so any library caller bypassing the CLI is trusted to supply
        // values in [0.0, 1.0].
        let suppress_mapping_load_progress = matches!(mapping, PreparedMapping::MetamStream { .. });
        let (mapper_mappings, mapping_profile_memory, db_metadata) = match mapping {
            PreparedMapping::Metam { output, db } => {
                let mapping_path = Path::new(&output.mappings_tsv);
                let database = Arc::new(DatabaseMetadata::load(Path::new(db))?);
                let metadata = load_mapping_run_metadata(mapping_path)?;
                validate_mapping_database_summary(metadata.database, &database)?;
                if metadata.sequencer != self.config.sequencer
                    || metadata.is_paired != self.config.is_paired
                {
                    return Err(anyhow!(
                        "mapping metadata declares sequencer={} paired={}, but profiling resolved sequencer={} paired={}",
                        metadata.sequencer,
                        metadata.is_paired,
                        self.config.sequencer,
                        self.config.is_paired
                    ));
                }
                if metadata.mapper_mode != self.config.mode.as_str() {
                    log::warn!(
                        target: "PROFILER",
                        "Reprofiling in {} mode from mappings generated in {} mode. Profiler thresholds will change, but the saved mapper candidate set cannot be expanded or regenerated.",
                        self.config.mode.as_str(),
                        metadata.mapper_mode
                    );
                }
                if self.config.genome_level && !metadata.profiler.strain {
                    log::warn!(
                        target: "PROFILER",
                        "The mappings were not made for --strain (strain=false): the mapper kept the best mappings of each species, not of every genome, so the genome level works on species-level candidates. Map again with --strain to give it every genome's best mapping."
                    );
                }
                (Some(output.mappings_tsv.clone()), None, Some(database))
            }
            PreparedMapping::MetamStream { profile, db, .. } => (
                None,
                Some(profile.clone()),
                Some(Arc::new(DatabaseMetadata::load(Path::new(db))?)),
            ),
        };
        let fractional = db_metadata.as_ref().is_some_and(|db| db.is_fractional);
        let (identity_margin, relative_identity_gap) = self.config.identity_guards(fractional);
        if !self.config.is_paired
            && (identity_margin != self.config.identity_margin
                || relative_identity_gap != self.config.relative_identity_gap)
        {
            log::info!(
                target: "PROFILER",
                "Single-end reads on a fractional database: --identity-margin {} and --relative-identity-gap {} by default.",
                display_guard(identity_margin),
                display_guard(relative_identity_gap)
            );
        }
        let further_strains = !(self.config.sequencer.is_long_read()
            && sampled_mean_base_accuracy.is_some_and(|accuracy| {
                accuracy.is_finite() && accuracy < FURTHER_STRAIN_ACCURACY
            }));
        if self.config.genome_level && !further_strains {
            log::info!(
                target: "PROFILER",
                "Genome level: long reads with a mean predicted base accuracy below {FURTHER_STRAIN_ACCURACY:.2}; each species is reported on its first genome alone, as sequencing errors hide the differences of further strains.",
            );
        }
        Ok(ProfilerConfig {
            genome_level: self.config.genome_level,
            mapper_mappings,
            mapping_profile_memory,
            db_metadata,
            sequencer: self.config.sequencer,
            max_em_iterations: self.config.max_em_iterations.max(1),
            lenient_mapping_input: self.config.lenient_mapping_input,
            is_paired: self.config.is_paired,
            identity,
            identity_check_accuracy,
            noisy_long_reads: noisy_long_reads(self.config.sequencer, sampled_mean_base_accuracy),
            further_strains,
            mapped_len,
            breadth: self.config.breadth,
            chunk_breadth: self.config.chunk_breadth,
            chunk_breadth_scale: self.config.chunk_breadth_scale,
            min_reads: self.config.min_reads,
            min_oebr: self.config.min_oebr,
            min_coebr: self.config.min_coebr,
            pcr_amplified: self.config.pcr_amplified,
            min_marker_genes: self.config.min_marker_genes,
            relative_identity_gap,
            above_species: self.config.above_species,
            estimate_unclassified: self.config.estimate_unclassified,
            identity_margin,
            fraction,
            save_decisions: self.config.save_decisions,
            save_classifications: self.config.save_classifications,
            by_aligned: self.config.by_aligned,
            genus_identity: self.config.genus_identity,
            low_map_rate_threshold: self.config.low_map_rate_threshold,
            host: self.config.host.clone(),
            threads: self.config.threads,
            verbose: self.config.verbose,
            very_verbose: self.config.very_verbose,
            outprefix: self.config.outprefix.clone(),
            mode: self.config.mode,
            dmp_dir: self.config.dmp_dir.clone(),
            ignore_unresolved_references: self.config.skip_missing_taxa,
            progress: self.profile_progress_options(),
            suppress_mapping_load_progress,
        })
    }

    fn profile_progress_options(&self) -> ProgressOptions {
        ProgressOptions::new(
            self.config.progress,
            self.config.no_progress,
            self.config.progress_interval,
        )
    }
}

#[allow(clippy::too_many_arguments)]
pub fn build_index(
    reference: &crate::db::ReferenceSource,
    outdir: &str,
    subsample: Option<f64>,
    threads: Option<usize>,
    seed: u64,
    segment_length: usize,
    min_length: usize,
    compress_subsampled: bool,
    reference_types: ReferenceTypes,
    metam_options: MetamIndexOptions,
    dmp_dir: Option<&str>,
    no_taxdmp: bool,
) -> Result<()> {
    // The explicit dump, else the managed NCBI dump, is stored with the
    // database; a FASTA of labels takes none.
    let taxonomy = (!no_taxdmp)
        .then(|| taxonomy::TaxonomySource::prepare(dmp_dir, None))
        .transpose()?;
    let params = subsample.map(|fraction| crate::db::SubsampleParams {
        fraction,
        seed,
        segment_length,
        min_length,
    });
    build_database(
        reference,
        outdir,
        params,
        threads,
        compress_subsampled,
        &reference_types,
        &metam_options,
        match &taxonomy {
            Some(source) => IndexTaxa::Taxids(Some(source)),
            None => IndexTaxa::Labels,
        },
    )?;
    Ok(())
}

/// The taxonomy of a database profiled without a dump: the label taxonomy of a
/// database of labels, else the taxa that the reference fields name, without
/// lineages.
fn taxonomy_without_dump(db: &DatabaseMetadata) -> Result<Taxonomy> {
    if let Some(labels) = &db.labels {
        return Ok(Taxonomy::from_labels(Arc::clone(labels)));
    }
    let mut taxa = Vec::new();
    let mut previous: Option<&str> = None;
    for reference in &db.references {
        if previous != Some(&*reference.taxonomy_field) {
            taxa.push(
                db.field_taxids(&reference.taxonomy_field)
                    .with_context(|| {
                        format!(
                            "invalid taxonomy metadata for reference '{}'",
                            reference.name
                        )
                    })?,
            );
            previous = Some(&reference.taxonomy_field);
        }
    }
    Ok(Taxonomy::of_reference_taxa(taxa))
}

/// Store the taxonomy dump in `dmp_dir` with a database built without one.
pub fn attach_taxonomy(database: &Path, dmp_dir: &str) -> Result<()> {
    let source = taxonomy::TaxonomySource::prepare(Some(dmp_dir), None)?;
    crate::db::attach_taxonomy(database, &source)
}

/// In a mixed database, list the genera that hold both genome-type and
/// marker-type species: reads from the unindexed part of a marker-only genome
/// can land on the genomes of its relatives there.
pub fn report_genera_with_both_types(database: &Path) -> Result<()> {
    let metadata = DatabaseMetadata::load(database)?;
    let marker_sets = metadata
        .references
        .iter()
        .filter(|reference| reference.reference_type.is_marker_set())
        .count();
    if marker_sets == 0 || marker_sets == metadata.references.len() {
        return Ok(());
    }
    let taxonomy = match &metadata.labels {
        Some(labels) => Taxonomy::from_labels(Arc::clone(labels)),
        None => {
            let directory = crate::db::database_directory(database)?;
            taxonomy::TaxonomySource::prepare(None, Some(&directory))?.load()?
        }
    };
    let species = metadata
        .references
        .iter()
        .map(|reference| {
            let taxa = metadata.field_taxids(&reference.taxonomy_field)?;
            Ok((reference.reference_type, taxa.terminal))
        })
        .collect::<Result<Vec<_>>>()?;
    let genera = genome_species_next_to_markers(species, |taxid| {
        taxonomy
            .get_parents(taxid)
            .into_iter()
            .find(|(_, _, rank)| rank == "genus")
            .map(|(genus, _, _)| genus)
    });
    if genera.is_empty() {
        return Ok(());
    }
    let mut names: Vec<&str> = genera
        .keys()
        .map(|&genus| taxonomy.get_name(genus).unwrap_or("unnamed"))
        .collect();
    names.sort_unstable();
    eprintln!(
        "[index] warning: {} genera hold both genome-type and marker-type species ({}{}). Reads from the unindexed part of a marker-only genome can map to the genomes of its relatives there; give the species of one genus the same reference type where possible.",
        names.len(),
        names.iter().take(10).copied().collect::<Vec<_>>().join(", "),
        if names.len() > 10 { ", ..." } else { "" }
    );
    Ok(())
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    /// Construct a minimal `AppConfig` suitable for exercising
    /// `resolve_thresholds`. Only the fields consulted by that function
    /// matter; everything else gets plausible defaults. Tests override
    /// the specific fields they care about.
    fn test_app_config() -> AppConfig {
        AppConfig {
            genome_level: false,
            db: None,
            dmp_dir: None,
            skip_missing_taxa: false,
            no_taxdmp: false,
            input_sequences: None,
            outprefix: "test".to_string(),
            threads: 1,
            resume: false,
            reuse_mappings: None,
            sequencer: Sequencer::Illumina,
            is_paired: false,
            mode: ProfileMode::Default,
            max_em_iterations: 200,
            lenient_mapping_input: false,
            identity: None,
            base_accuracy: None,
            mapped_len: None,
            breadth: None,
            chunk_breadth: None,
            chunk_breadth_scale: 1.0,
            min_reads: None,
            min_oebr: None,
            min_coebr: None,
            pcr_amplified: false,
            min_marker_genes: 3,
            relative_identity_gap: None,
            no_relative_identity_gap: false,
            above_species: false,
            estimate_unclassified: false,
            identity_margin: None,
            no_identity_margin: false,
            fraction: None,
            save_decisions: false,
            save_classifications: false,
            by_aligned: false,
            genus_identity: 0.80,
            low_map_rate_threshold: 0.30,
            keep_mapping_output: false,
            stream_mappings: false,
            temp_dir: None,
            host: None,
            verbose: false,
            very_verbose: false,
            progress: false,
            no_progress: false,
            progress_interval: 100_000,
            extra_args: Vec::new(),
        }
    }

    #[test]
    fn identity_guards_are_on_for_single_end_reads_on_fractional_databases() {
        let mut config = test_app_config();
        config.sequencer = Sequencer::Illumina;
        config.is_paired = false;
        assert_eq!(config.identity_guards(false), (None, None));
        assert_eq!(
            config.identity_guards(true),
            (Some(DEFAULT_IDENTITY_MARGIN), Some(0.01))
        );
        config.identity_margin = Some(0.04);
        config.relative_identity_gap = Some(0.02);
        assert_eq!(config.identity_guards(true), (Some(0.04), Some(0.02)));
        config.identity_margin = None;
        config.relative_identity_gap = None;
        config.no_identity_margin = true;
        config.no_relative_identity_gap = true;
        assert_eq!(config.identity_guards(true), (None, None));
        config.no_identity_margin = false;
        config.no_relative_identity_gap = false;
        // Paired reads take the default margin on any database, and no gap.
        config.is_paired = true;
        assert_eq!(
            config.identity_guards(false),
            (Some(DEFAULT_IDENTITY_MARGIN), None)
        );
        assert_eq!(
            config.identity_guards(true),
            (Some(DEFAULT_IDENTITY_MARGIN), None)
        );
        config.no_identity_margin = true;
        assert_eq!(config.identity_guards(true), (None, None));
        config.no_identity_margin = false;
        config.is_paired = false;
        config.sequencer = Sequencer::Nanopore;
        assert_eq!(config.identity_guards(true), (None, None));
    }

    #[test]
    fn library_configuration_validates_chunk_breadth_scaling_invariants() {
        let mut valid = test_app_config();
        valid.chunk_breadth_scale = 0.5;
        MetaxApp { config: valid }
            .validate_chunk_breadth_configuration()
            .unwrap();

        for invalid in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let mut cfg = test_app_config();
            cfg.chunk_breadth_scale = invalid;
            assert!(
                MetaxApp { config: cfg }
                    .validate_chunk_breadth_configuration()
                    .is_err(),
                "factor {invalid:?} should be rejected"
            );
        }

        let mut explicit = test_app_config();
        explicit.chunk_breadth_scale = 0.5;
        explicit.chunk_breadth = Some(0.1);
        assert!(MetaxApp { config: explicit }
            .validate_chunk_breadth_configuration()
            .is_err());

        let mut min_reads = test_app_config();
        min_reads.chunk_breadth_scale = 0.5;
        min_reads.min_reads = Some(3);
        assert!(MetaxApp { config: min_reads }
            .validate_chunk_breadth_configuration()
            .is_ok());
    }

    fn resolve(cfg: AppConfig) -> (f64, usize, f64) {
        let resolved = MetaxApp { config: cfg }.resolve_thresholds(None);
        (resolved.identity, resolved.mapped_len, resolved.fraction)
    }

    fn recorded_long_read_metadata(
        mode: ProfileMode,
        identity: f64,
        mapped_len: usize,
        fraction: f64,
        sampled_mean_base_accuracy: Option<f64>,
    ) -> MappingRunMetadata {
        MappingRunMetadata {
            sequencer: Sequencer::Nanopore,
            is_paired: false,
            mapper_mode: mode.as_str().to_string(),
            profiler: MappingProfilerMetadata {
                strain: false,
                identity,
                mapped_len,
                fraction,
                sampled_mean_base_accuracy,
            },
            database: crate::mapper::tsv::MappingDatabaseSummary {
                is_fractional: false,
                sequences: 1,
                genomes: 1,
                fingerprint: 1,
            },
        }
    }

    #[test]
    fn long_reads_are_noisy_below_the_accuracy_threshold() {
        assert!(is_noisy_long_read_accuracy(0.9499));
        assert!(!is_noisy_long_read_accuracy(NOISY_LONG_READ_ACCURACY));
        assert!(!is_noisy_long_read_accuracy(f64::NAN));
    }

    #[test]
    fn adaptive_identity_keeps_preset_at_or_above_ceiling() {
        assert!(adaptive_identity_from_accuracy(0.95, ProfileMode::Default).is_none());
        assert!(adaptive_identity_from_accuracy(0.99, ProfileMode::Recall).is_none());
        assert!(adaptive_identity_from_accuracy(f64::NAN, ProfileMode::Default).is_none());
    }

    #[test]
    fn adaptive_identity_applies_mode_margin_below_ceiling() {
        let d = adaptive_identity_from_accuracy(0.90, ProfileMode::Default).unwrap();
        let r = adaptive_identity_from_accuracy(0.90, ProfileMode::Recall).unwrap();
        let p = adaptive_identity_from_accuracy(0.90, ProfileMode::Precision).unwrap();
        assert!((d - 0.87).abs() < 1e-12, "default={d}");
        assert!((r - 0.86).abs() < 1e-12, "recall={r}");
        assert!((p - 0.88).abs() < 1e-12, "precision={p}");
    }

    #[test]
    fn adaptive_identity_never_drops_below_floor() {
        // 0.85 - 0.03 = 0.82 -> floored to 0.84.
        let d = adaptive_identity_from_accuracy(0.85, ProfileMode::Default).unwrap();
        assert!((d - 0.84).abs() < 1e-12, "default={d}");
        // 0.86 - 0.04 = 0.82 -> floored to 0.84.
        let r = adaptive_identity_from_accuracy(0.86, ProfileMode::Recall).unwrap();
        assert!((r - 0.84).abs() < 1e-12, "recall={r}");
    }

    #[test]
    fn long_read_low_quality_sample_lowers_identity_below_preset() {
        // A Nanopore sample whose head reads are all Q10 ('+', accuracy 0.90)
        // self-calibrates identity to 0.90 - 0.03 = 0.87, below the 0.92 preset.
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fastq");
        std::fs::write(
            &path,
            "@a\nACGTACGT\n+\n++++++++\n@b\nACGTACGT\n+\n++++++++\n",
        )
        .unwrap();
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Nanopore;
        cfg.mode = ProfileMode::Default;
        cfg.input_sequences = Some(path.to_str().unwrap().to_string());
        let (identity, _, _) = resolve(cfg);
        assert!((identity - 0.87).abs() < 1e-9, "identity={identity}");
    }

    #[test]
    fn long_read_high_quality_sample_keeps_preset_identity() {
        // Head reads at Q40 ('I', accuracy 0.9999 >= 0.95) keep the 0.92 preset.
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fastq");
        std::fs::write(&path, "@a\nACGT\n+\nIIII\n@b\nACGT\n+\nIIII\n").unwrap();
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Nanopore;
        cfg.mode = ProfileMode::Default;
        cfg.input_sequences = Some(path.to_str().unwrap().to_string());
        let (identity, _, _) = resolve(cfg);
        assert!((identity - 0.92).abs() < 1e-12, "identity={identity}");
    }

    #[test]
    fn long_read_explicit_identity_overrides_adaptive() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fastq");
        std::fs::write(&path, "@a\nACGT\n+\n++++\n").unwrap();
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Nanopore;
        cfg.mode = ProfileMode::Default;
        cfg.input_sequences = Some(path.to_str().unwrap().to_string());
        cfg.identity = Some(0.91); // explicit --min-identity wins over adaptive
        let (identity, _, _) = resolve(cfg);
        assert!((identity - 0.91).abs() < 1e-12, "identity={identity}");
    }

    #[test]
    fn same_mode_reuse_restores_exact_recorded_profiler_gates() {
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Nanopore;
        cfg.mode = ProfileMode::Default;
        let metadata =
            recorded_long_read_metadata(ProfileMode::Default, 0.87321, 417, 0.23, Some(0.90321));

        let resolved = MetaxApp { config: cfg }.resolve_thresholds(Some(&metadata));
        assert_eq!(resolved.identity.to_bits(), 0.87321_f64.to_bits());
        assert_eq!(resolved.mapped_len, 417);
        assert_eq!(resolved.fraction.to_bits(), 0.23_f64.to_bits());
        assert_eq!(
            resolved.sampled_mean_base_accuracy.map(f64::to_bits),
            Some(0.90321_f64.to_bits())
        );
    }

    #[test]
    fn the_genome_level_records_strain_level_mappings_and_takes_their_gates() {
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Nanopore;
        cfg.mode = ProfileMode::Default;
        let species_level =
            recorded_long_read_metadata(ProfileMode::Default, 0.87, 417, 0.23, None);
        let mut strain_level = species_level.clone();
        strain_level.profiler.strain = true;
        // Without the genome level: species-level mappings, and only their gates.
        assert!(cfg.takes_recorded_gates(&species_level));
        assert!(!cfg.takes_recorded_gates(&strain_level));
        // The genome level records strain-level mappings and takes the gates of both kinds.
        cfg.genome_level = true;
        assert!(cfg.takes_recorded_gates(&species_level));
        assert!(cfg.takes_recorded_gates(&strain_level));
        let resolved = MetaxApp {
            config: cfg.clone(),
        }
        .resolve_thresholds(Some(&strain_level));
        assert_eq!(resolved.mapped_len, 417);
        // Another mode: no recorded gates.
        cfg.mode = ProfileMode::Recall;
        assert!(!cfg.takes_recorded_gates(&strain_level));
    }

    #[test]
    fn explicit_profiler_gates_override_recorded_values() {
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Nanopore;
        cfg.mode = ProfileMode::Default;
        cfg.identity = Some(0.91);
        cfg.mapped_len = Some(700);
        cfg.fraction = Some(0.40);
        let metadata =
            recorded_long_read_metadata(ProfileMode::Default, 0.87, 400, 0.20, Some(0.90));

        let resolved = MetaxApp { config: cfg }.resolve_thresholds(Some(&metadata));
        assert_eq!(resolved.identity.to_bits(), 0.91_f64.to_bits());
        assert_eq!(resolved.mapped_len, 700);
        assert_eq!(resolved.fraction.to_bits(), 0.40_f64.to_bits());
    }

    #[test]
    fn changed_reuse_mode_recalibrates_from_recorded_mean_accuracy() {
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Nanopore;
        cfg.mode = ProfileMode::Recall;
        let metadata =
            recorded_long_read_metadata(ProfileMode::Default, 0.87, 500, 0.20, Some(0.90));

        let resolved = MetaxApp { config: cfg }.resolve_thresholds(Some(&metadata));
        assert!((resolved.identity - 0.86).abs() < 1e-12);
        assert_eq!(resolved.mapped_len, 300);
        assert!((resolved.fraction - 0.20).abs() < 1e-12);
    }

    #[test]
    fn only_an_automatic_long_read_cutoff_is_checked_against_alignments() {
        let check = |identity: Option<f64>, recorded: f64| {
            let mut cfg = test_app_config();
            cfg.sequencer = Sequencer::Nanopore;
            cfg.mode = ProfileMode::Default;
            cfg.identity = identity;
            let metadata =
                recorded_long_read_metadata(ProfileMode::Default, recorded, 500, 0.20, Some(0.90));
            MetaxApp { config: cfg }
                .resolve_thresholds(Some(&metadata))
                .identity_check_accuracy
        };
        let automatic = adaptive_identity_from_accuracy(0.90, ProfileMode::Default).unwrap();
        // Saved by an automatic run, saved by a run that set it, set now.
        assert_eq!(check(None, automatic), Some(0.90));
        assert_eq!(check(None, 0.86), None);
        assert_eq!(check(Some(automatic), automatic), None);
    }

    #[test]
    fn short_reads_lower_the_preset_by_their_error_rate() {
        let dir = tempfile::tempdir().unwrap();
        // Phred 30 ('?', accuracy 0.999) and Phred 20 ('5', accuracy 0.99).
        let first = dir.path().join("reads_1.fastq");
        let second = dir.path().join("reads_2.fastq");
        std::fs::write(&first, "@a/1\nACGT\n+\n????\n").unwrap();
        std::fs::write(&second, "@a/2\nACGT\n+\n5555\n").unwrap();
        let illumina = |inputs: Vec<&std::path::Path>, identity: Option<f64>| {
            let mut cfg = test_app_config();
            cfg.sequencer = Sequencer::Illumina;
            cfg.mode = ProfileMode::Default;
            cfg.is_paired = inputs.len() == 2;
            cfg.identity = identity;
            let paths = inputs
                .iter()
                .map(|path| path.to_str().unwrap())
                .collect::<Vec<_>>();
            cfg.input_sequences = Some(paths.join(","));
            MetaxApp { config: cfg }.resolve_thresholds(None)
        };
        // Single-end: 0.97 less the error rate of 0.001.
        let single = illumina(vec![&first], None);
        assert!(
            (single.identity - 0.969).abs() < 1e-9,
            "{}",
            single.identity
        );
        // Pairs: the accuracy averaged over both mates' files, 0.9945.
        let paired = illumina(vec![&first, &second], None);
        assert!(
            (paired.identity - 0.9645).abs() < 1e-9,
            "{}",
            paired.identity
        );
        assert!((paired.sampled_mean_base_accuracy.unwrap() - 0.9945).abs() < 1e-12);
        // Qualities claiming much lower accuracy stop at the floor.
        let poor = dir.path().join("poor.fastq");
        std::fs::write(&poor, "@a\nACGT\n+\n++++\n").unwrap();
        let floored = illumina(vec![&poor], None);
        assert_eq!(
            floored.identity.to_bits(),
            SHORT_READ_IDENTITY_FLOOR.to_bits()
        );
        // A cutoff the user sets stays fixed and records no accuracy.
        let explicit = illumina(vec![&first, &second], Some(0.97));
        assert_eq!(explicit.identity.to_bits(), 0.97_f64.to_bits());
        assert_eq!(explicit.sampled_mean_base_accuracy, None);
    }

    #[test]
    fn short_read_reuse_takes_the_recorded_accuracy() {
        let reused = |accuracy: Option<f64>, option: Option<f64>| {
            let mut metadata =
                recorded_long_read_metadata(ProfileMode::Default, 0.97, 50, 0.7, accuracy);
            metadata.sequencer = Sequencer::Illumina;
            metadata.is_paired = true;
            let mut cfg = test_app_config();
            cfg.sequencer = Sequencer::Illumina;
            cfg.is_paired = true;
            cfg.mode = ProfileMode::Default;
            cfg.base_accuracy = option;
            MetaxApp { config: cfg }
                .resolve_thresholds(Some(&metadata))
                .identity
        };
        assert!((reused(Some(0.98), None) - 0.95).abs() < 1e-9);
        // A mapping saved without it keeps its cutoff, unless one is passed.
        assert_eq!(reused(None, None).to_bits(), 0.97_f64.to_bits());
        assert!((reused(None, Some(0.99)) - 0.96).abs() < 1e-9);
    }

    // ------------------------------------------------------------------
    // Illumina + Default mode => identity 0.97 / fraction 0.7
    // ------------------------------------------------------------------

    #[test]
    fn illumina_default_uses_its_read_gates() {
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Illumina;
        cfg.mode = ProfileMode::Default;
        let (identity, mapped_len, fraction) = resolve(cfg);
        assert!((identity - 0.97).abs() < 1e-12);
        assert_eq!(mapped_len, 50);
        assert!((fraction - 0.70).abs() < 1e-12);
    }

    #[test]
    fn illumina_default_paired_uses_the_same_read_gates() {
        // Paired-end must follow the same branch as single-end.
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Illumina;
        cfg.is_paired = true;
        cfg.mode = ProfileMode::Default;
        let (identity, _, fraction) = resolve(cfg);
        assert!((identity - 0.97).abs() < 1e-12);
        assert!((fraction - 0.70).abs() < 1e-12);
    }

    #[test]
    fn illumina_precision_and_recall_use_their_read_gates() {
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Illumina;
        cfg.mode = ProfileMode::Precision;
        let (identity, mapped_len, fraction) = resolve(cfg.clone());
        assert!((identity - 0.98).abs() < 1e-12);
        assert_eq!(mapped_len, 50);
        assert!((fraction - 0.80).abs() < 1e-12);

        let mut cfg_recall = cfg;
        cfg_recall.mode = ProfileMode::Recall;
        let (identity, mapped_len, fraction) = resolve(cfg_recall);
        assert!((identity - 0.96).abs() < 1e-12);
        assert_eq!(mapped_len, 50);
        assert!((fraction - 0.60).abs() < 1e-12);
    }

    #[test]
    fn user_overrides_beat_any_default() {
        // Explicit values pass through as given, whatever the sequencer's
        // defaults.
        let mut cfg = test_app_config();
        cfg.sequencer = Sequencer::Illumina;
        cfg.mode = ProfileMode::Default;
        cfg.identity = Some(0.80);
        cfg.fraction = Some(0.50);
        cfg.mapped_len = Some(123);
        let (identity, mapped_len, fraction) = resolve(cfg);
        assert!((identity - 0.80).abs() < 1e-12);
        assert_eq!(mapped_len, 123);
        assert!((fraction - 0.50).abs() < 1e-12);
    }

    #[test]
    fn long_read_defaults_use_length_or_fraction_gate() {
        // Long-read defaults are identity 0.92 with mapped_len >= 500
        // OR mapped fraction >= 0.20.
        for seq in [Sequencer::Nanopore, Sequencer::PacBio] {
            let mut cfg = test_app_config();
            cfg.sequencer = seq;
            cfg.mode = ProfileMode::Default;
            let (identity, mapped_len, fraction) = resolve(cfg);
            assert_eq!(mapped_len, 500, "{}", seq);
            assert!((fraction - 0.20).abs() < 1e-12, "{}", seq);
            assert!((identity - 0.92).abs() < 1e-12, "{}", seq);
        }
    }

    #[test]
    fn long_read_precision_and_recall_use_their_read_gates() {
        for seq in [Sequencer::Nanopore, Sequencer::PacBio] {
            let mut cfg = test_app_config();
            cfg.sequencer = seq;
            cfg.mode = ProfileMode::Precision;
            let (identity, mapped_len, fraction) = resolve(cfg.clone());
            assert!((identity - 0.94).abs() < 1e-12, "{}", seq);
            assert_eq!(mapped_len, 500, "{}", seq);
            assert!((fraction - 0.30).abs() < 1e-12, "{}", seq);

            let mut cfg_recall = cfg;
            cfg_recall.mode = ProfileMode::Recall;
            let (identity, mapped_len, fraction) = resolve(cfg_recall);
            assert!((identity - 0.90).abs() < 1e-12, "{}", seq);
            assert_eq!(mapped_len, 300, "{}", seq);
            assert!((fraction - 0.20).abs() < 1e-12, "{}", seq);
        }
    }
}
