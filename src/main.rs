//! Metax - Metagenomic Taxonomy Profiler
//!
//! This is the main entry point for the Metax command-line application.
//! Metax is a taxonomy profiler for metagenomic data that uses mapping-based
//! methods with coverage-informed statistics to accurately identify and quantify
//! microbial taxa in sequencing samples.
//!
//! # Subcommands
//!
//! - `profile`: Profile metagenomic reads against a reference database to
//!   generate taxonomic abundance estimates
//! - `index`: Build an index from a reference FASTA file
//! - `info`: Summarize a database or mapping index
//!
//! # Workflow
//!
//! 1. Reads are mapped to a reference database
//! 2. Mappings are parsed and filtered based on quality thresholds
//! 3. Reads are assigned to taxa using coverage and identity metrics
//! 4. Ambiguous assignments are resolved using EM (Expectation-Maximization)
//! 5. Final abundance profiles are output with statistical confidence measures

use std::{
    io::{self, Write},
    path::{Path, PathBuf},
};

use anyhow::{bail, Context, Result};
use clap::{ArgAction, Args, Parser, Subcommand};

/// A finite floating-point option value.
fn parse_finite(s: &str) -> Result<f64, String> {
    let value: f64 = s
        .parse()
        .map_err(|e: std::num::ParseFloatError| format!("not a floating-point number: {e}"))?;
    if !value.is_finite() {
        return Err(format!("expected a finite value, got {s}"));
    }
    Ok(value)
}

/// Parser for a probability-valued CLI option. Rejects non-finite values
/// and values outside `[0.0, 1.0]` at parse time so misuse is caught
/// before any I/O work begins.
fn parse_probability(s: &str) -> Result<f64, String> {
    let value = parse_finite(s)?;
    if !(0.0..=1.0).contains(&value) {
        return Err(format!("expected a value in [0.0, 1.0], got {value}"));
    }
    Ok(value)
}

/// Parser for non-negative finite floating-point thresholds.
fn parse_nonnegative_float(s: &str) -> Result<f64, String> {
    let value = parse_finite(s)?;
    if value < 0.0 {
        return Err(format!("expected a non-negative value, got {value}"));
    }
    Ok(value)
}

/// Parser for positive finite multiplicative factors.
fn parse_positive_float(s: &str) -> Result<f64, String> {
    let value = parse_finite(s)?;
    if value <= 0.0 {
        return Err(format!("expected a value greater than zero, got {value}"));
    }
    Ok(value)
}

use metax::db::{
    parse_extension, GenomeFolder, MetamIndexOptions, ReferenceSource, ReferenceType,
    ReferenceTypes, DEFAULT_SEED_CHUNK_MIB,
};
use metax::mapper::mapper_options_help;
use metax::mapper::tsv::load_mapping_run_metadata;
use metax::profiler::{Host, ProfileMode};
use metax::sequencer::Sequencer;
use metax::{
    attach_taxonomy, build_index, info::run_info, report_genera_with_both_types, AppConfig,
    MetaxApp,
};

/// Allocator of executables linked with the musl C library, whose own
/// allocator serialises threads that allocate at the same time.
#[cfg(target_env = "musl")]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// Main command-line interface structure parsed by clap.
/// Uses derive macros for automatic argument parsing and help generation.
#[derive(Parser, Debug)]
#[command(
    author,
    version,
    about = "Coverage-aware taxonomic profiling of metagenomic reads",
    long_about = "Metax builds microbial reference databases and profiles short or long metagenomic reads with coverage-aware taxonomic evidence.",
    after_help = "Typical workflow:\n  1. metax index references.fna.gz -o database -t 20\n  2. metax profile -d database -i reads_R1.fq.gz -I reads_R2.fq.gz -o sample -t 20\n  3. metax info -d database",
    propagate_version = true,
    arg_required_else_help = true
)]
struct Cli {
    // Top-level CLI dispatch target.
    /// The subcommand to execute (profile or index)
    #[command(subcommand)]
    command: Commands,
}

/// Available subcommands for Metax CLI.
///
/// Each variant corresponds to a major workflow in the application.
#[derive(Subcommand, Debug)]
enum Commands {
    /// Map reads and estimate taxonomic abundance.
    #[command(
        display_order = 1,
        override_usage = "metax profile [OPTIONS] --output <PREFIX> [-- <MAPPER_ARG>...]\n       metax profile --mapper-help",
        long_about = "Map metagenomic reads, evaluate taxonomic and coverage evidence, and estimate relative abundance.\n\nPipeline stages:\n  1. Generate candidate mappings\n  2. Share the reads among the candidate species and keep the species whose coverage is enough, even, and won\n  3. Place the reads that no kept species takes at the lowest rank above species that their matches and evidence support\n  4. With --strain, report genomes within each kept species\n  5. Apply the report filters",
        after_help = "Examples:\n  Single-end: metax profile -d DB -i reads.fq.gz -o sample -t 20\n  Paired-end: metax profile -d DB -i R1.fq.gz -I R2.fq.gz -o sample -t 20\n  Nanopore:   metax profile -d DB -i reads.fq.gz -o sample -s Nanopore -t 20\n\nSpecies at >=0.95 identity, reads placed above species at >=0.80:\n  metax profile ... --min-identity 0.95 --genus-identity 0.80\n\nMapper-only candidate-generation overrides must follow '--':\n  metax profile ... -- --top-n 20 --score-ratio 0.85 --min-identity 0.80"
    )]
    Profile(ProfileArgs),

    /// Build a profiling database from reference genomes.
    #[command(
        display_order = 2,
        long_about = "Validate a reference FASTA, build the mapping index, and write the genome/taxonomy metadata required by 'metax profile'. Optional fractional indexing samples large genomes reproducibly before index construction.",
        after_help = "Examples:\n  Full database:       metax index references.fna.gz -o DB -t 20\n  Fractional database: metax index references.fna.gz -o DB -t 20 -f 0.10\n  GTDB-Tk's genomes:   metax index --genomes genomes/ --gtdbtk gtdbtk_out/ -o DB -t 20"
    )]
    Index(IndexArgs),

    /// Summarize a database or mapping index.
    #[command(
        display_order = 3,
        long_about = "Inspect database metadata or the mapping-index header without loading the full index into memory.",
        after_help = "Examples:\n  metax info -d DB\n  metax info -i DB/metax_db.mxi"
    )]
    Info(InfoArgs),

    /// Store a taxonomy dump with a database built without one.
    #[command(
        name = "attach-taxonomy",
        display_order = 4,
        long_about = "Check every reference taxid of an existing database against a taxonomy dump, then store the dump in the database (DB/taxdmp.tar.gz) and record the reference taxa (DB/metax_taxonomy.tsv.gz), as 'metax index' does for a new database. Files already in the database are never replaced.",
        after_help = "Example:\n  metax attach-taxonomy -d DB --dmp-dir taxonomy"
    )]
    AttachTaxonomy(AttachTaxonomyArgs),
}

/// Command-line arguments for the `profile` subcommand.
///
/// These arguments control all aspects of the profiling pipeline, from input
/// files to mapping parameters to output filtering thresholds.
///
/// # Threshold Parameters
///
/// The profiler uses several key thresholds to evaluate taxonomic evidence:
/// - `identity`: Minimum identity for species/strain evidence
/// - `mapped_len`: Minimum mapped bases for species/strain evidence
/// - `fraction`: Minimum mapped fraction for species/strain evidence
/// - `min_breadth`: Minimum genome coverage breadth to report a taxon
/// - `min_cbreadth`: Minimum chunked coverage
///
/// # Profiling Modes
///
/// - `default`: Balanced sensitivity and precision
/// - `recall`: Higher sensitivity
/// - `precision`: Higher specificity
#[derive(Args, Debug)]
struct ProfileArgs {
    #[arg(
        short = 'd',
        long,
        value_name = "DB",
        help_heading = "Input and output",
        help = "Database directory created by 'metax index' (or its metax_db.tsv.gz metadata file)."
    )]
    db: Option<String>,

    #[arg(
        long = "dmp-dir",
        alias = "taxonomy-dir",
        value_name = "DIR",
        help_heading = "Input and output",
        help = "Directory containing the taxonomy dump files (nodes.dmp, names.dmp, merged.dmp, delnodes.dmp; plain or gzipped). If omitted, Metax uses the dump stored with the database (DB/taxdmp, or DB/taxdmp.tar.gz read without unpacking), and otherwise ~/.metax/taxdmp, where it downloads a validated NCBI dump when needed. A database built with 'metax index --no-taxdmp' takes no dump."
    )]
    dmp_dir: Option<String>,

    #[arg(
        long = "skip-missing-taxa",
        help_heading = "Input and output",
        help = "Profile even when database taxa are missing from the taxonomy dump: skip the references whose taxa it lacks, so reads that map only to them stay unassigned. By default such a dump stops the run before mapping. Database taxa that the dump merged or gave another name, rank or lineage, as in a newer NCBI dump, only give a warning."
    )]
    skip_missing_taxa: bool,

    #[arg(
        long = "no-taxdmp",
        conflicts_with_all = ["dmp_dir", "skip_missing_taxa", "host"],
        help_heading = "Input and output",
        help = "Profile a database of NCBI taxids without a taxonomy dump, offline: each reference's terminal taxid is a taxon of the rank its prefix gives, and its strain taxid a strain of it; merged and deleted taxids are not resolved, names are the taxids; a reference labelled at genus or a higher rank is reported at that rank, and there are no common-ancestor rows above species. A database built with 'metax index --no-taxdmp' needs no dump and no option."
    )]
    no_taxdmp: bool,

    #[arg(
        short = 'i',
        long = "reads",
        aliases = ["in-seq", "input"],
        value_name = "READS",
        help_heading = "Input and output",
        help = "Single-end/long-read file, or mate 1 for paired-end Illumina data. FASTA/FASTQ may be gzip-compressed."
    )]
    in_seq: Option<String>,

    #[arg(
        short = 'I',
        long = "reads2",
        aliases = ["in-seq2", "input2"],
        value_name = "READS2",
        help_heading = "Input and output",
        help = "Mate-2 Illumina file. Supplying -I automatically enables paired-end mode."
    )]
    in_seq2: Option<String>,

    #[arg(
        short = 'o',
        long = "output",
        alias = "outprefix",
        value_name = "PREFIX",
        required_unless_present = "mapper_help",
        help_heading = "Input and output",
        help = "Output prefix used for the profile, log, and any optional per-read files."
    )]
    outprefix: Option<String>,

    #[arg(
        short = 's',
        long = "sequencer",
        value_name = "PLATFORM",
        value_enum,
        ignore_case = true,
        help_heading = "Analysis mode and resources",
        help = "Sequencing platform; selects suitable mapper and profiler defaults. Defaults to Illumina. For --reuse-mapping it comes from the required file header."
    )]
    sequencer: Option<Sequencer>,

    #[arg(
        long = "mode",
        value_name = "MODE",
        help_heading = "Analysis mode and resources",
        help = "Evidence preset: default (balanced), recall, or precision. For deep samples (over one million reads, a read pair counting once), recall also lowers the automatic chunk-breadth cutoff; explicit coverage thresholds remain authoritative. Reused mappings default to their recorded mapper mode; an explicit override changes profiler thresholds only."
    )]
    mode: Option<ProfileMode>,

    #[arg(
        short = 'S',
        long = "strain",
        action = ArgAction::SetTrue,
        help_heading = "Analysis mode and resources",
        help = "Also profile the genomes within each kept species: the genome that fits the species' reads best gets a strain row, and up to two further genomes get one where the reads that tell them apart from the strains before them show a second strain. Each row is named by its strain taxid or accession and gives its ANI to the sample's strain. The mapper then keeps at least 50 mappings per read or mate, and a saved mapping records strain=true."
    )]
    strain: bool,

    #[arg(
        short = 'l',
        long = "low-biomass",
        alias = "lowbiomass",
        action = ArgAction::SetTrue,
        help_heading = "Analysis mode and resources",
        help = "Shorthand for --min-chunk-breadth 0: no chunk-breadth cutoff in the species amount test, for samples with few reads. Cannot be combined with --min-chunk-breadth or --chunk-breadth-scale."
    )]
    lowbiomass: bool,

    #[arg(
        short = 't',
        long = "threads",
        value_name = "N",
        default_value_t = 20,
        help_heading = "Analysis mode and resources",
        help = "Worker threads shared by mapping and profiling."
    )]
    threads: usize,

    #[arg(
        long = "min-identity",
        alias = "identity",
        value_name = "FRACTION",
        value_parser = parse_probability,
        help_heading = "Species and strain evidence",
        help = "Minimum identity for species/strain assignment (0-1). When omitted, the preset is lowered by the reads' sequencing error rate from base quality (short reads: averaged over both mates; long reads: when noisy); a value given here is used as is. It does not discard lower-identity mapper output or change --genus-identity."
    )]
    identity: Option<f64>,

    #[arg(
        long = "base-accuracy",
        value_name = "FRACTION",
        value_parser = parse_probability,
        hide = true,
        help = "Mean base accuracy of the short reads (both mates of pairs) for a saved mapping that does not record it."
    )]
    base_accuracy: Option<f64>,

    #[arg(
        short = 'm',
        long = "mapped-len",
        value_name = "BASES",
        help_heading = "Species and strain evidence",
        help = "Minimum mapped bases for species/strain assignment. A preset default is used when omitted. On long reads this value also sets the length floor for reads without a species-level match, counted above species; short reads use a fixed 50-base floor there."
    )]
    mapped_len: Option<usize>,

    #[arg(
        short = 'f',
        long = "min-mapped-fraction",
        aliases = ["fraction", "mapped-fraction"],
        value_name = "FRACTION",
        value_parser = parse_probability,
        help_heading = "Species and strain evidence",
        help = "Minimum mapped read fraction for species/strain assignment (0-1). A preset default is used when omitted. Reads without a species-level match, counted above species, need a fraction of at least 0.60 (long reads: that or the length floor)."
    )]
    fraction: Option<f64>,

    #[arg(
        long = "strict-coverage",
        action = ArgAction::SetTrue,
        help_heading = "Above-species and low-map behavior",
        help = "Report only the species kept by the species tests; the reads (a read pair counts once) that no kept species takes are dropped, and noisy long reads below the species gates are not credited to the kept species they match best. By default a removed species whose reads cover its whole genome evenly (at least 200 reads, both coverage ratios 0.9-1.1, reads in at least 90 % of its windows, both coverage p-values at least 1e-5) is reported at species when no taxon of its genus is kept. The other reads that no kept species takes (of removed species, and without a species-level match down to --genus-identity) go above species. A read whose matches within the tie margin of its best lie in one genus counts for that genus, which gets a row when at least 200 such reads of one kind (of removed species, or without a species-level match) have a mean identity at most 0.09 below the species identity cutoff and a chunk ratio of at least 0.40 on the genome holding most of them; the row then holds the unique reads of both kinds. A read tied across genera goes to those of them with a genus row, shared by the likelihood EM over the genera with a row. The other reads go to the lowest common ancestor of their matches at family, order, class, phylum or domain rank, which gets a row when at least 200 reads reach it, reach at least half of the windows of the genome holding most of them, and widened to blocks of 30 √G bases cover at least 0.30 of what as many random reads would; otherwise they move up a rank. When the genome holding most of a row's reads is represented by marker genes, the row needs at least 10 of its genes hit instead of 200 reads, and a row above genus a chunk ratio of at least 0.40 over its genes instead of the window and block tests; a row of a taxon holding kept species represented by marker genes needs at least 0.15 of their reads, as their marker genes miss and clip part of their genomes; when its own evidence is a genome reference, each such read counts by the ratio of the placements of its genome's declared size to those of its marker genes (as one read without a declared size). These recover large genomes at low depth, divergent strains, and new species and genera of taxa in the database; a reference that consists mostly of foreign DNA can still produce a false row. On a fractional database, reads not placed at a species are not reported above species, and no species is kept for even coverage."
    )]
    strict_coverage: bool,

    #[arg(
        long = "estimate-unclassified",
        action = ArgAction::SetTrue,
        conflicts_with = "host",
        help_heading = "Above-species and low-map behavior",
        help = "Estimate the share of the input reads, a read pair counting once, that the profile does not explain, and write it on the profile's first line (input_reads, estimated_unclassified_percent). Reads on a fractional database count as a full index would have given them, and species represented by marker genes as their whole genome, from the genome size declared in the reference FASTA. Off by default; not with --host."
    )]
    estimate_unclassified: bool,

    #[arg(
        long = "identity-margin",
        value_name = "FRACTION",
        num_args = 0..=1,
        default_missing_value = "0.025",
        value_parser = parse_probability,
        help_heading = "Above-species and low-map behavior",
        help = "On a fractional database, judge each kept species by the mean identity of the reads placed best on it. A species more than FRACTION below the sample's typical species (the median over the species, weighted by their reads) is mostly a relative that receives the reads of an organism missing from the database: it is left out when a species of its genus within the margin is kept, and otherwise reported at its genus. Needs at least 3 species with a measured identity. Default there 0.025 for Illumina reads, paired or single-end; other inputs use it only when it is given (without a value: 0.025). It has no effect on a full database."
    )]
    identity_margin: Option<f64>,

    #[arg(
        long = "no-identity-margin",
        action = ArgAction::SetTrue,
        conflicts_with = "identity_margin",
        help_heading = "Above-species and low-map behavior",
        help = "Do not leave out species or report them at their genus by --identity-margin."
    )]
    no_identity_margin: bool,

    #[arg(
        long = "genus-identity",
        value_name = "FRACTION",
        default_value_t = 0.80,
        value_parser = parse_probability,
        help_heading = "Above-species and low-map behavior",
        help = "Minimum identity (0-1) a read without a species-level match needs to count above species at all (at genus or a higher rank), independent of --min-identity. A genus row has its own, stricter test: the mean identity of its reads must be at least the species identity cutoff minus 0.09."
    )]
    genus_identity: f64,

    #[arg(
        long = "low-map-rate-threshold",
        value_name = "FRACTION",
        default_value_t = 0.30,
        value_parser = parse_probability,
        help_heading = "Above-species and low-map behavior",
        help = "Mapping rate below which the automatic chunk-breadth cutoff is estimated from the mapped reads instead of all input (0-1), from 1.5 times their number on a full database. Has no effect with --host."
    )]
    low_map_rate_threshold: f64,

    #[arg(
        short = 'b',
        long = "min-breadth",
        value_name = "FRACTION",
        value_parser = parse_probability,
        help_heading = "Coverage evidence and filters",
        help = "Minimum breadth (0-1): the fraction of its genome that a taxon's reads cover. A taxon below it is dropped from the profile and its reads go to no other taxon."
    )]
    breadth: Option<f64>,

    #[arg(
        short = 'c',
        long = "min-chunk-breadth",
        alias = "min-cbreadth",
        value_name = "FRACTION",
        value_parser = parse_probability,
        help_heading = "Coverage evidence and filters",
        help = "Minimum chunk breadth of the species amount test (0-1): the fraction of a genome within a fixed distance of the reads placed on it. Automatically estimated when omitted; an explicit value is never mode-scaled. Cannot be combined with --low-biomass or --chunk-breadth-scale."
    )]
    chunk_breadth: Option<f64>,

    #[arg(
        long = "chunk-breadth-scale",
        value_name = "FACTOR",
        value_parser = parse_positive_float,
        conflicts_with_all = ["chunk_breadth", "lowbiomass"],
        help_heading = "Coverage evidence and filters",
        help = "Multiply the automatically estimated minimum chunk breadth by FACTOR (default 1.0). Values below 1 relax the filter; values above 1 make it stricter. The final cutoff is capped at 1. Conflicts with --min-chunk-breadth and --low-biomass."
    )]
    chunk_breadth_scale: Option<f64>,

    #[arg(
        long = "by-mapped",
        alias = "by-aligned",
        action = ArgAction::SetTrue,
        help_heading = "Coverage evidence and filters",
        help = "Estimate the automatic chunk-breadth cutoff from mapped reads instead of all input. Auto-applied on low-map runs (see --low-map-rate-threshold)."
    )]
    by_aligned: bool,

    #[arg(
        short = 'n',
        long = "min-reads",
        value_name = "N",
        help_heading = "Coverage evidence and filters",
        help = "Minimum reads of a taxon in the profile, as counted in its column 4 (a species counts with its genome rows). A taxon below it is dropped and its reads go to no other taxon."
    )]
    min_reads: Option<usize>,

    #[arg(
        long = "min-oebr",
        value_name = "RATIO",
        value_parser = parse_nonnegative_float,
        help_heading = "Coverage evidence and filters",
        help = "Minimum observed/expected genome-breadth ratio of a species (default 0.60, which allows for the uneven base-by-base coverage of amplified libraries, such as those made with PCR-based kits)."
    )]
    min_oebr: Option<f64>,

    #[arg(
        long = "min-coebr",
        value_name = "RATIO",
        value_parser = parse_nonnegative_float,
        help_heading = "Coverage evidence and filters",
        help = "Minimum observed/expected chunk-breadth ratio of a species (default 0.75 for short reads, 0.70 for long reads)."
    )]
    min_coebr: Option<f64>,

    #[arg(
        long = "pcr-amplified",
        action = ArgAction::SetTrue,
        help_heading = "Coverage evidence and filters",
        help = "The library was amplified by PCR; long reads only (Nanopore, PacBio). PCR copies fragments of low and of high GC content less often, so a genome's coverage follows the GC content along its sequence and can fail the evenness test. The sample's coverage-to-GC curve is learned from its genomes with many reads (at least 500, passing the amount test, of species that win their share of reads); a genome with at least 50 reads that passes the other tests but falls below a lower evenness bound, and whose own reads follow the curve, is then measured against the coverage the curve expects, when the curve lowers that expectation by at least 1 %. A genome that passes without the curve is not measured again. Reads the genomes' sequences from the index cache; not on a fractional database."
    )]
    pcr_amplified: bool,

    #[arg(
        long = "min-marker-genes",
        value_name = "N",
        default_value_t = 3,
        help_heading = "Coverage evidence and filters",
        help = "Minimum number of distinct marker genes with assigned reads for a species represented by marker genes."
    )]
    min_marker_genes: usize,

    #[arg(
        long = "relative-identity-gap",
        value_name = "FRACTION",
        value_parser = parse_probability,
        help_heading = "Coverage evidence and filters",
        help = "Drop a species when a species of the same genus with more depth has a mean read identity at least FRACTION higher, so that its reads are better explained as reads of that relative. Removes relatives that only receive reads from genome parts missing from a fractional or marker index, but also a truly present species that is much less abundant than a close relative; use it when close relatives are not expected together. Off by default, except 0.01 for single-end Illumina reads on a fractional database."
    )]
    relative_identity_gap: Option<f64>,

    #[arg(
        long = "no-relative-identity-gap",
        action = ArgAction::SetTrue,
        conflicts_with = "relative_identity_gap",
        help_heading = "Coverage evidence and filters",
        help = "Do not drop species by --relative-identity-gap, also where it is on by default."
    )]
    no_relative_identity_gap: bool,

    #[arg(
        long = "host",
        value_name = "TAXID",
        help_heading = "Pathogen-focused analysis",
        help = "Host taxid; needs --pathogen-table and a database of NCBI taxids with its taxonomy dump. A taxon the table lists for this host, or for a host below it in the taxonomy, is kept and annotated; a taxon listed for other hosts only is dropped; a taxon not listed, or listed without a known host (an empty or unknown host field), is kept and annotated unknown. A strain row whose taxid has no entry with a known host follows its species. Turns off the low-map rule (--low-map-rate-threshold) and appends three columns to the profile."
    )]
    host: Option<String>,

    #[arg(
        long = "pathogen-table",
        alias = "pathogen-host",
        value_name = "TSV",
        help_heading = "Pathogen-focused analysis",
        help = "Tab-separated table with a header line and the columns pathogen_taxid, host_taxids, host_names, diseases (lists separated by semicolons). Needs --host."
    )]
    pathogen_table: Option<String>,

    #[arg(
        short = 'r',
        long = "resume",
        action = ArgAction::SetTrue,
        help_heading = "Saved and reused data",
        help = "Reuse <PREFIX>.mapping.tsv.gz when present; otherwise warn and map from the supplied reads."
    )]
    resume: bool,

    #[arg(
        long = "reuse-mapping",
        alias = "reuse-mappings",
        value_name = "MAPPING_TSV",
        requires = "db",
        conflicts_with_all = [
            "in_seq",
            "in_seq2",
            "sequencer",
            "resume",
            "keep_mapping_output",
            "stream_mappings",
            "temp_dir"
        ],
        help_heading = "Saved and reused data",
        help = "Profile a versioned Metax mapping.tsv or mapping.tsv.gz without remapping. Requires the matching --db. Platform, pairing, default mode, and the resolved read-level profiler gates come from the file header; explicit profiler options override the recorded gates."
    )]
    reuse_mappings: Option<String>,

    /// Removed SAM/BAM input; kept only to explain the removal.
    #[arg(long = "reuse-sam", value_name = "SAM_OR_BAM", hide = true)]
    reuse_sam: Option<String>,

    #[arg(
        long = "save-mapping",
        aliases = ["save-mappings", "keep-mapping-output", "keep-metam-output"],
        action = ArgAction::SetTrue,
        help_heading = "Saved and reused data",
        help = "Write <PREFIX>.mapping.tsv.gz for diagnostics, --resume, or later profiling with --reuse-mapping."
    )]
    keep_mapping_output: bool,

    #[arg(
        long = "stream-mappings",
        action = ArgAction::SetTrue,
        conflicts_with = "keep_mapping_output",
        help_heading = "Performance and robustness",
        help = "Stream mappings directly into the profiler without temporary disk space. This can increase peak memory and mapper contention."
    )]
    stream_mappings: bool,

    #[arg(
        long = "temp-dir",
        value_name = "DIR",
        conflicts_with_all = ["stream_mappings", "keep_mapping_output"],
        help_heading = "Performance and robustness",
        help = "Directory for temporary staged mappings. When omitted, Metax prefers suitable local temporary storage and falls back to network temporary storage or the output directory."
    )]
    temp_dir: Option<String>,

    #[arg(
        short = 'k',
        long = "save-decisions",
        action = ArgAction::SetTrue,
        help_heading = "Saved and reused data",
        help = "Also write <PREFIX>.decisions.tsv: how every taxon judged at every rank was decided, with the coverage measurements and tests behind each decision."
    )]
    save_decisions: bool,

    #[arg(
        long = "save-classification",
        alias = "save-classifications",
        action = ArgAction::SetTrue,
        help_heading = "Saved and reused data",
        help = "Write per-read taxonomic assignments to <PREFIX>.classify.txt.gz (gzip-compressed). Disabled by default. For species represented by marker genes, only the reads placed on those genes are listed, and on a fractional database only the reads placed on the sampled part of each genome of at least 500 kb (a warning says so)."
    )]
    save_classifications: bool,

    #[arg(
        long = "max-em-iterations",
        value_name = "N",
        default_value_t = 200usize,
        help_heading = "Performance and robustness",
        help = "Maximum iterations for redistributing ambiguous reads; normal runs stop earlier after convergence."
    )]
    max_em_iterations: usize,

    #[arg(
        long = "lenient-mapping-input",
        action = ArgAction::SetTrue,
        help_heading = "Performance and robustness",
        help = "Skip malformed rows in reused mapping files with warnings instead of stopping."
    )]
    lenient_mapping_input: bool,

    #[arg(
        short = 'v',
        long = "verbose",
        action = ArgAction::SetTrue,
        help_heading = "Progress and logging",
        help = "Show detailed resolved settings and profiling progress."
    )]
    verbose: bool,

    #[arg(
        long = "very-verbose",
        action = ArgAction::SetTrue,
        help_heading = "Progress and logging",
        help = "Show all verbose details, including complete mapper settings."
    )]
    very_verbose: bool,

    #[arg(
        long = "progress",
        action = ArgAction::SetTrue,
        conflicts_with = "no_progress",
        help_heading = "Progress and logging",
        help = "Force live progress displays even when stderr is not an interactive terminal."
    )]
    progress: bool,

    #[arg(
        long = "no-progress",
        action = ArgAction::SetTrue,
        help_heading = "Progress and logging",
        help = "Disable live progress displays and periodic mapper progress messages."
    )]
    no_progress: bool,

    #[arg(
        long = "progress-interval",
        value_name = "N",
        default_value_t = 100_000u64,
        help_heading = "Progress and logging",
        help = "Records between count-based progress refreshes for file-backed phases."
    )]
    progress_interval: u64,

    #[arg(
        long = "mapper-help",
        action = ArgAction::SetTrue,
        help_heading = "Advanced mapper candidate generation",
        help = "Show every supported mapper-only override, its effect, and platform-specific defaults, then exit."
    )]
    mapper_help: bool,

    // Removed options, kept only to say what to do instead
    // (`reject_removed_options`).
    #[arg(short = 'p', long = "is-paired", action = ArgAction::SetTrue, hide = true)]
    is_paired: bool,

    #[arg(long = "exact-ties", alias = "pe-exact-ties", num_args = 0..=1, hide = true)]
    exact_ties: Option<Option<String>>,

    #[arg(short = 'g', long = "genus-fallback", action = ArgAction::SetTrue, hide = true)]
    genus_fallback: bool,

    #[arg(long = "strict", action = ArgAction::SetTrue, hide = true)]
    strict: bool,

    #[arg(long = "batch-size", num_args = 0..=1, hide = true)]
    batch_size: Option<Option<String>>,

    #[arg(long = "save-raw-profile", alias = "keep-raw", action = ArgAction::SetTrue, hide = true)]
    save_raw_profile: bool,

    #[arg(
        last = true,
        value_name = "MAPPER_ARG",
        conflicts_with = "reuse_mappings",
        help_heading = "Advanced mapper candidate generation",
        help = "Mapper-only overrides applied before profiler evidence thresholds. Place them after '--'; run 'metax profile --mapper-help' for the complete list."
    )]
    extra_args: Vec<String>,
}

/// Command-line arguments for the `index` subcommand.
///
/// Creates an index from a reference FASTA file.
/// Optionally supports genome subsampling to reduce index size while
/// maintaining profiling accuracy for large databases.
///
/// # Subsampling Strategy
///
/// When subsampling is enabled (via `--fraction`):
/// 1. Each genome is divided into segments of `segment_length` bases
/// 2. Segments are randomly selected to achieve the target fraction
/// 3. Short segments below `min_length` are filtered for large genomes
/// 4. Original genome size is preserved in headers for count scaling
#[derive(Args, Debug)]
struct IndexArgs {
    #[arg(
        value_name = "REFERENCE_FASTA",
        required_unless_present = "genomes",
        help = "Reference FASTA to index. Headers: genome|contig|taxonomy[|genome_size], the taxonomy as rank:taxid tokens separated by ';' (rank:label with --no-taxdmp). Gzip input is supported. Or give --genomes and --gtdbtk."
    )]
    fasta: Option<String>,

    #[arg(
        long = "genomes",
        value_name = "DIR",
        conflicts_with = "fasta",
        requires = "gtdbtk",
        help_heading = "Input and output",
        help = "Index the genomes of a folder that GTDB-Tk has classified, in place of a reference FASTA: one FASTA file per genome, ending in .fna, .fa or .fasta, plain or with .gz. Needs --gtdbtk. The GTDB names become labels, as with --no-taxdmp, which need not be given. A genome that cannot be used is left out, with the reason in OUTPUT.left_out.tsv."
    )]
    genomes: Option<String>,

    #[arg(
        long = "gtdbtk",
        value_name = "DIR",
        requires = "genomes",
        conflicts_with_all = ["fasta", "dmp_dir"],
        help_heading = "Input and output",
        help = "GTDB-Tk's output folder with its summary tables (such as gtdbtk.bac120.summary.tsv and gtdbtk.ar53.summary.tsv) for the genomes of --genomes, or one such table. Repeat it for several runs or tables."
    )]
    gtdbtk: Vec<PathBuf>,

    #[arg(
        short = 'x',
        long = "extension",
        value_name = "EXT",
        requires = "genomes",
        conflicts_with = "fasta",
        value_parser = parse_extension,
        help_heading = "Input and output",
        help = "Another extension of the files of --genomes, read besides fna, fa and fasta, plain or with .gz. Repeat it for more (-x fas -x contigs)."
    )]
    extensions: Vec<String>,

    #[arg(
        short = 'o',
        long = "output",
        alias = "outdir",
        value_name = "DIR",
        help_heading = "Input and output",
        help = "Database directory to create. Contains metax_db.mxi and metax_db.tsv.gz."
    )]
    outdir: String,

    #[arg(
        long = "reference-type",
        value_name = "TYPE",
        default_value = "genome",
        value_parser = ReferenceType::NAMES,
        ignore_case = true,
        help_heading = "Input and output",
        help = "What each genome's sequences represent: genome (assembled sequences), genes (marker genes that are the same in every species, one sequence per gene) or regions (stretches selected for one species, one sequence per stretch). markers, the old name for marker sequences of either kind, is still accepted. Applies to genomes not listed in --reference-type-table."
    )]
    reference_type: String,

    #[arg(
        long = "reference-type-table",
        value_name = "TSV",
        help_heading = "Input and output",
        help = "Rows of genome_id<TAB>type that set the reference type of single genomes (see --reference-type), for databases that mix types."
    )]
    reference_type_table: Option<String>,

    #[arg(
        long = "dmp-dir",
        value_name = "DIR",
        help_heading = "Input and output",
        help = "Directory with the taxonomy dump of the reference taxids (nodes.dmp, names.dmp, merged.dmp, delnodes.dmp; plain or gzipped). Every reference taxid must be in it. The dump is stored in the database as DB/taxdmp.tar.gz, with a record of the reference taxa. If omitted, Metax uses ~/.metax/taxdmp and downloads a validated NCBI dump there when needed."
    )]
    dmp_dir: Option<String>,

    #[arg(
        long = "no-taxdmp",
        conflicts_with = "dmp_dir",
        help_heading = "Input and output",
        help = "Index a catalogue whose taxonomy fields hold labels in place of NCBI taxids, such as species-level genome bins: rank:label tokens, written from the highest rank down, e.g. d:Bacteria;p:Firmicutes;f:FGB1234;g:GGB9602;s:SGB15091, or s:SGB15091 alone. No taxonomy dump is read, looked up or downloaded. A label holds only letters, digits, '_', '.' and '-'; a taxon is its rank and label, has one lineage over all genomes, and ranks may be left out. Problems stop the index and are listed in OUTPUT.label_problems.tsv. Profiling the database needs no option."
    )]
    no_taxdmp: bool,

    #[arg(
        short = 't',
        long = "threads",
        value_name = "N",
        default_value = "1",
        help_heading = "Compute resources",
        help = "Worker threads for reading the files of --genomes, fractional sampling and seed generation."
    )]
    threads: Option<usize>,

    #[arg(
        long = "seed-chunk-mib",
        value_name = "MiB",
        default_value_t = DEFAULT_SEED_CHUNK_MIB,
        help_heading = "Compute resources",
        help = "Approximate reference bases held per parallel seeding batch. Larger values may improve utilization but increase peak RAM."
    )]
    seed_chunk_mib: usize,

    #[arg(
        long = "temp-dir",
        value_name = "DIR",
        help_heading = "Compute resources",
        help = "Existing directory for large temporary seed partitions and sort stores. Use fast local scratch for best indexing performance. Defaults to the hidden database staging area beside --output."
    )]
    temp_dir: Option<String>,

    #[arg(
        short = 'k',
        long = "seed-length",
        value_name = "BASES",
        default_value_t = 16,
        help_heading = "Seed index configuration",
        help = "Length of each syncmer component used by the seed scheme."
    )]
    k: usize,

    #[arg(
        short = 'w',
        long = "seed-window",
        value_name = "N",
        default_value_t = 37,
        help_heading = "Seed index configuration",
        help = "Seed density/window parameter; larger values generally produce fewer seeds and a smaller index."
    )]
    w: usize,

    #[arg(
        long = "max-occ",
        value_name = "N",
        help_heading = "Seed index configuration",
        help = "Discard seed keys occurring at more than N reference positions. Lower values shrink the index but may reduce sensitivity. Default 500 for an index of marker genes only (--reference-type markers without --reference-type-table or --fraction), where conserved genes share many seeds, and 100 otherwise."
    )]
    max_occ: Option<usize>,

    #[arg(
        long = "seed-mode",
        value_name = "MODE",
        default_value = "randstrobe",
        value_parser = ["randstrobe", "minimizer"],
        ignore_case = true,
        help_heading = "Seed index configuration",
        help = "Seed scheme. Randstrobes are recommended for read mapping."
    )]
    seed_mode: String,

    #[arg(
        long = "hash-bits",
        value_name = "BITS",
        default_value_t = 32,
        help_heading = "Seed index configuration",
        help = "High hash bits stored as the lookup key (24-64). More bits improve discrimination but can enlarge the index."
    )]
    hash_bits: u8,

    #[arg(
        long = "match-both-strobes",
        action = ArgAction::SetTrue,
        conflicts_with = "first_strobe_only",
        hide = true
    )]
    match_both_strobes: bool,

    #[arg(
        long = "first-strobe-only",
        action = ArgAction::SetTrue,
        conflicts_with = "match_both_strobes",
        help_heading = "Randstrobe matching",
        help = "Compatibility mode: match only the first strobe. More sensitive but less specific than the default full-pair verification."
    )]
    first_strobe_only: bool,

    #[arg(
        long = "strobe-start-dist-min",
        value_name = "BASES",
        default_value_t = 30,
        help_heading = "Randstrobe matching",
        help = "Minimum start-to-start distance from strobe 1 to strobe 2."
    )]
    strobe_start_dist_min: u16,

    #[arg(
        long = "strobe-start-dist-max",
        value_name = "BASES",
        default_value_t = 90,
        help_heading = "Randstrobe matching",
        help = "Maximum start-to-start distance from strobe 1 to strobe 2."
    )]
    strobe_start_dist_max: u16,

    #[arg(
        short = 'f',
        long = "fraction",
        value_name = "FRACTION",
        value_parser = parse_probability,
        help_heading = "Optional fractional-reference stage",
        help = "Index approximately this fraction of each eligible genome (0-1) to reduce database size."
    )]
    fraction: Option<f64>,

    #[arg(
        short = 's',
        long = "subsample-seed",
        alias = "seed",
        value_name = "SEED",
        default_value_t = 42u64,
        help_heading = "Optional fractional-reference stage",
        help = "Random seed that makes fractional genome sampling reproducible."
    )]
    seed: u64,

    #[arg(
        short = 'l',
        long = "segment-length",
        value_name = "BASES",
        default_value_t = 50_000usize,
        help_heading = "Optional fractional-reference stage",
        help = "Target length of uniformly distributed sampled genome segments."
    )]
    segment_length: usize,

    #[arg(
        short = 'm',
        long = "min-segment-length",
        alias = "min-length",
        value_name = "BASES",
        default_value_t = 3_000usize,
        help_heading = "Optional fractional-reference stage",
        help = "Discard shorter sampled segments for sufficiently large genomes."
    )]
    min_length: usize,

    #[arg(short = 'z', long = "compress", action = ArgAction::SetTrue, hide = true)]
    compress_subsampled: bool,

    #[arg(
        short = 'q',
        long = "quiet",
        action = ArgAction::SetTrue,
        help_heading = "Progress and logging",
        help = "Suppress index progress and summary messages."
    )]
    quiet: bool,

    #[arg(
        long = "progress",
        action = ArgAction::SetTrue,
        conflicts_with = "no_progress",
        help_heading = "Progress and logging",
        help = "Force live progress displays even when stderr is not an interactive terminal."
    )]
    progress: bool,

    #[arg(
        long = "no-progress",
        action = ArgAction::SetTrue,
        help_heading = "Progress and logging",
        help = "Disable live index progress displays."
    )]
    no_progress: bool,

    #[arg(
        long = "progress-interval",
        value_name = "N",
        default_value_t = 1000u64,
        help_heading = "Progress and logging",
        help = "Reference records between count-based progress refreshes."
    )]
    progress_interval: u64,
}

/// Command-line arguments for the `attach-taxonomy` subcommand.
#[derive(Args, Debug)]
struct AttachTaxonomyArgs {
    #[arg(
        short = 'd',
        long,
        value_name = "DB",
        help = "Database directory (or its metax_db.tsv.gz metadata file)."
    )]
    db: String,

    #[arg(
        long = "dmp-dir",
        value_name = "DIR",
        help = "Taxonomy dump the database was built with (nodes.dmp, names.dmp, merged.dmp, delnodes.dmp; plain or gzipped)."
    )]
    dmp_dir: String,
}

/// Command-line arguments for the `info` subcommand.
#[derive(Args, Debug)]
struct InfoArgs {
    #[arg(
        short = 'd',
        long,
        value_name = "DB",
        conflicts_with = "index",
        required_unless_present = "index",
        help_heading = "Inspection target",
        help = "Database directory (recommended) or metax_db.tsv.gz metadata file."
    )]
    db: Option<String>,

    #[arg(
        short = 'i',
        long,
        value_name = "INDEX",
        conflicts_with = "db",
        required_unless_present = "db",
        help_heading = "Inspection target",
        help = "Inspect a metax_db.mxi mapping index directly."
    )]
    index: Option<String>,
}

fn resolve_profile_inputs(
    in_seq: Option<String>,
    in_seq2: Option<String>,
) -> Result<(Option<String>, bool)> {
    let mut reads = Vec::new();
    if let Some(value) = in_seq {
        let parts: Vec<String> = value.split(',').map(|s| s.trim().to_string()).collect();
        if parts.iter().any(|part| part.is_empty()) {
            bail!("input read list contains an empty path");
        }
        if parts.len() > 2 {
            bail!("profile accepts at most two input read files");
        }
        reads.extend(parts);
    }
    if let Some(value) = in_seq2 {
        let value = value.trim().to_string();
        if value.is_empty() {
            bail!("-I/--reads2 cannot be empty");
        }
        if reads.len() != 1 {
            bail!("use either '-i R1 -I R2' or legacy '-i R1,R2', not both");
        }
        reads.push(value);
    }
    let is_paired = reads.len() == 2;
    let input_sequences = if reads.is_empty() {
        None
    } else {
        Some(reads.join(","))
    };
    Ok((input_sequences, is_paired))
}

const DEFAULT_MAX_OCC: usize = 100;
const DEFAULT_MARKER_MAX_OCC: usize = 500;

/// Seed occurrence limit of `metax index`: an explicit value, else a higher
/// limit for an index of marker genes only.
fn resolve_index_max_occ(
    explicit: Option<usize>,
    reference_type: ReferenceType,
    has_type_table: bool,
    fraction: Option<f64>,
) -> usize {
    explicit.unwrap_or(
        if reference_type.is_marker_set() && !has_type_table && fraction.is_none() {
            DEFAULT_MARKER_MAX_OCC
        } else {
            DEFAULT_MAX_OCC
        },
    )
}

fn resolve_index_match_both_strobes(
    seed_mode: &str,
    explicit_match_both: bool,
    first_strobe_only: bool,
) -> Result<bool> {
    let is_randstrobe = seed_mode.eq_ignore_ascii_case("randstrobe");
    if !is_randstrobe && (explicit_match_both || first_strobe_only) {
        bail!("--match-both-strobes and --first-strobe-only require --seed-mode randstrobe");
    }
    Ok(is_randstrobe && !first_strobe_only)
}

/// Stop a run that gives an option the profiler no longer has, saying what to
/// do instead.
fn reject_removed_options(args: &ProfileArgs) -> Result<()> {
    let removed = [
        (
            args.is_paired,
            "--is-paired is no longer an option: two read files (-i R1 -I R2) mean paired reads, and a saved mapping records the pairing in its header. Drop it.",
        ),
        (
            args.exact_ties.is_some(),
            "--exact-ties is no longer an option: reads that align equally well to several species are shared among them by the EM, and add to the coverage of a species only when they go to it with a posterior of at least 0.9. Drop it.",
        ),
        (
            args.genus_fallback,
            "--genus-fallback is no longer an option: the reads that no kept species takes are placed at the lowest rank above species that their matches and evidence support; --genus-identity sets the identity that reads without a species-level match need, and --strict-coverage switches this off. Drop it.",
        ),
        (
            args.strict,
            "--strict is no longer an option: the species tests (chunk breadth, OEBR and COEBR, won share) use no p-value, and a removed species kept for even coverage needs both coverage p-values of at least 1e-5. Drop it.",
        ),
        (
            args.batch_size.is_some(),
            "--batch-size is no longer an option: the profiler takes no batch size, and the mapper's input batch size is set after '--' (see 'metax profile --mapper-help'). Drop it.",
        ),
        (
            args.save_raw_profile,
            "--save-raw-profile is no longer an option: the decisions table (<PREFIX>.decisions.tsv) is written with --save-decisions (or -k). Use --save-decisions instead.",
        ),
    ];
    let given = removed
        .iter()
        .filter(|(given, _)| *given)
        .map(|(_, instead)| *instead)
        .collect::<Vec<_>>();
    if !given.is_empty() {
        bail!("{}", given.join("\n"));
    }
    Ok(())
}

fn parse_profile_mode_name(value: &str) -> Result<ProfileMode> {
    match value {
        "default" => Ok(ProfileMode::Default),
        "recall" => Ok(ProfileMode::Recall),
        "precision" => Ok(ProfileMode::Precision),
        _ => bail!("unsupported mapper mode '{}' in --reuse-mapping", value),
    }
}

/// Conversion from CLI ProfileArgs to the internal AppConfig structure.
impl TryFrom<ProfileArgs> for AppConfig {
    type Error = anyhow::Error;

    fn try_from(args: ProfileArgs) -> Result<Self> {
        if args.mapper_help {
            bail!("--mapper-help displays mapper options and cannot start profiling");
        }
        if args.reuse_sam.is_some() {
            bail!("SAM/BAM input is no longer supported. Save the Metax mappings of a run with --save-mapping and profile them again with --reuse-mapping.");
        }
        reject_removed_options(&args)?;
        if args.lowbiomass && args.chunk_breadth.is_some() {
            bail!(
                "--low-biomass and --min-chunk-breadth cannot be used together.\n\
                 --low-biomass already sets the minimum chunk breadth to 0.\n\
                 Use only --low-biomass for no minimum, or only --min-chunk-breadth <FRACTION> \
                 for a specific minimum."
            );
        }
        let outprefix = args
            .outprefix
            .context("--output is required for profiling")?;
        let reuse_metadata = if let Some(path) = args.reuse_mappings.as_deref() {
            if args.db.is_none() {
                bail!("--reuse-mapping requires the matching --db directory");
            }
            Some(load_mapping_run_metadata(std::path::Path::new(path))?)
        } else {
            None
        };
        let (input_sequences, is_paired) = if args.reuse_mappings.is_some() {
            let metadata = reuse_metadata
                .as_ref()
                .expect("reuse metadata is loaded above");
            (None, metadata.is_paired)
        } else {
            resolve_profile_inputs(args.in_seq, args.in_seq2)?
        };
        let sequencer = if let Some(metadata) = reuse_metadata.as_ref() {
            metadata.sequencer
        } else {
            args.sequencer.unwrap_or(Sequencer::Illumina)
        };
        // On short reads, more sisters fall just below the evenness bounds,
        // and a thinned relative's reads follow the curve on its sister too.
        if args.pcr_amplified && !sequencer.is_long_read() {
            bail!(
                "--pcr-amplified is for long reads (Nanopore, PacBio); these reads are {sequencer}"
            );
        }
        let recorded_mode = reuse_metadata
            .as_ref()
            .map(|metadata| parse_profile_mode_name(&metadata.mapper_mode))
            .transpose()?;
        let mode = args
            .mode
            .unwrap_or_else(|| recorded_mode.unwrap_or(ProfileMode::Default));
        // --strain adds the genome level.
        let genome_level = args.strain;
        // A host filters nothing without the pathogen table, and the table
        // nothing without a host: they are given together, the host as a taxid.
        let host = match (args.host, args.pathogen_table) {
            (Some(_), None) => {
                bail!("--host needs --pathogen-table: without the table no row is filtered")
            }
            (None, Some(_)) => bail!("--pathogen-table needs --host"),
            (Some(host), Some(pathogen_table)) => match host.parse::<u32>() {
                Ok(taxid) => Some(Host {
                    taxid,
                    pathogen_table,
                }),
                Err(_) => bail!("--host takes an NCBI taxid, not '{host}'"),
            },
            (None, None) => None,
        };
        let above_species = !args.strict_coverage;
        Ok(AppConfig {
            db: args.db,
            dmp_dir: args.dmp_dir,
            skip_missing_taxa: args.skip_missing_taxa,
            no_taxdmp: args.no_taxdmp,
            input_sequences,
            outprefix,
            threads: args.threads,
            resume: args.resume,
            reuse_mappings: args.reuse_mappings,
            sequencer,
            is_paired,
            genome_level,
            mode,
            max_em_iterations: args.max_em_iterations,
            lenient_mapping_input: args.lenient_mapping_input,
            identity: args.identity,
            base_accuracy: args.base_accuracy,
            mapped_len: args.mapped_len,
            breadth: args.breadth,
            chunk_breadth: args.chunk_breadth.or(args.lowbiomass.then_some(0.0)),
            chunk_breadth_scale: args.chunk_breadth_scale.unwrap_or(1.0),
            min_reads: args.min_reads,
            min_oebr: args.min_oebr,
            min_coebr: args.min_coebr,
            pcr_amplified: args.pcr_amplified,
            min_marker_genes: args.min_marker_genes,
            relative_identity_gap: args.relative_identity_gap,
            no_relative_identity_gap: args.no_relative_identity_gap,
            above_species,
            estimate_unclassified: args.estimate_unclassified,
            identity_margin: args.identity_margin,
            no_identity_margin: args.no_identity_margin,
            fraction: args.fraction,
            save_decisions: args.save_decisions,
            save_classifications: args.save_classifications,
            by_aligned: args.by_aligned,
            genus_identity: args.genus_identity,
            low_map_rate_threshold: args.low_map_rate_threshold,
            keep_mapping_output: args.keep_mapping_output,
            stream_mappings: args.stream_mappings,
            temp_dir: args.temp_dir,
            host,
            verbose: args.verbose,
            very_verbose: args.very_verbose,
            progress: args.progress,
            no_progress: args.no_progress,
            progress_interval: args.progress_interval,
            extra_args: args.extra_args,
        })
    }
}

/// Main entry point for the Metax application.
///
/// Parses command-line arguments using clap and dispatches to the
/// appropriate subcommand handler:
///
/// - `profile`: Creates a MetaxApp instance and runs the full profiling pipeline
/// - `index`: Builds an index from a reference FASTA
///
/// # Returns
///
/// Returns `Ok(())` on success, or an error if any step fails.
/// Errors are formatted with context using anyhow.
fn main() -> Result<()> {
    // Parse command-line arguments using clap's derive macros.
    let cli = Cli::parse();

    // Dispatch to the appropriate subcommand handler.
    match cli.command {
        Commands::Profile(args) => {
            if args.mapper_help {
                let mut stdout = io::BufWriter::new(io::stdout().lock());
                stdout.write_all(mapper_options_help().as_bytes())?;
                stdout.flush()?;
                return Ok(());
            }
            // Convert CLI args to internal config and run profiling
            let app = MetaxApp {
                config: args.try_into()?,
            };
            app.run()
        }
        Commands::Index(args) => {
            let match_both_strobes = resolve_index_match_both_strobes(
                &args.seed_mode,
                args.match_both_strobes,
                args.first_strobe_only,
            )?;
            let default_reference_type: ReferenceType = args.reference_type.parse()?;
            let reference_types = ReferenceTypes::new(
                default_reference_type,
                args.reference_type_table.as_deref().map(Path::new),
            )?;
            let mixed_types_possible = reference_types.has_table();
            let max_occ = resolve_index_max_occ(
                args.max_occ,
                default_reference_type,
                args.reference_type_table.is_some(),
                args.fraction,
            );
            let (reference, labelled) = match (&args.fasta, &args.genomes) {
                (_, Some(genomes)) => {
                    let folder = GenomeFolder::new(
                        Path::new(genomes),
                        &args.gtdbtk,
                        &args.extensions,
                        args.threads.unwrap_or(1),
                    )?;
                    (ReferenceSource::Genomes(folder), true)
                }
                (Some(fasta), None) => (ReferenceSource::from(fasta.as_str()), args.no_taxdmp),
                (None, None) => bail!("give a reference FASTA, or --genomes and --gtdbtk"),
            };
            build_index(
                &reference,
                &args.outdir,
                args.fraction,
                args.threads,
                args.seed,
                args.segment_length,
                args.min_length,
                args.compress_subsampled,
                reference_types,
                MetamIndexOptions {
                    k: args.k,
                    w: args.w,
                    max_occ,
                    hash_bits: args.hash_bits,
                    seed_mode: args.seed_mode,
                    match_both_strobes,
                    strobe_start_dist_min: args.strobe_start_dist_min,
                    strobe_start_dist_max: args.strobe_start_dist_max,
                    seed_chunk_mib: args.seed_chunk_mib,
                    temp_dir: args.temp_dir.map(PathBuf::from),
                    quiet: args.quiet,
                    progress: args.progress,
                    no_progress: args.no_progress,
                    progress_interval: args.progress_interval,
                },
                args.dmp_dir.as_deref(),
                labelled,
            )?;
            if mixed_types_possible {
                report_genera_with_both_types(Path::new(&args.outdir))?;
            }
            Ok(())
        }
        Commands::Info(args) => run_info(args.db.as_deref(), args.index.as_deref()),
        Commands::AttachTaxonomy(args) => attach_taxonomy(Path::new(&args.db), &args.dmp_dir),
    }
}

#[cfg(test)]
mod tests {
    use std::io::Write;
    use std::path::PathBuf;

    use clap::{CommandFactory, Parser};
    use tempfile::NamedTempFile;

    use metax::db::{DatabaseMetadata, ReferenceMetadata};
    use metax::mapper::tsv::{write_mapping_run_metadata, MappingProfilerMetadata};
    use metax::DEFAULT_IDENTITY_MARGIN;

    use super::{
        mapper_options_help, resolve_index_match_both_strobes, resolve_profile_inputs, AppConfig,
        Cli, Commands, ProfileMode, Sequencer,
    };

    fn clean_mapping(sequencer: Sequencer, paired: bool, mode: ProfileMode) -> NamedTempFile {
        let mut file = NamedTempFile::new().unwrap();
        let database = DatabaseMetadata {
            metam_index: PathBuf::new(),
            references: vec![ReferenceMetadata {
                name: "G|ctg|s:8|100".to_string(),
                length: 100,
                genome: "G".into(),
                contig: "ctg".to_string(),
                full_genome_size: 100,
                effective_indexed_size: 100,
                taxonomy_field: "s:8".into(),
                reference_type: Default::default(),
                declared_genome_size: None,
            }],
            is_fractional: false,
            labels: None,
        };
        write_mapping_run_metadata(
            file.as_file_mut(),
            sequencer,
            paired,
            mode.as_str(),
            MappingProfilerMetadata {
                strain: false,
                identity: if sequencer.is_illumina() { 0.97 } else { 0.92 },
                mapped_len: if sequencer.is_illumina() { 50 } else { 500 },
                fraction: if sequencer.is_illumina() { 0.70 } else { 0.20 },
                sampled_mean_base_accuracy: None,
            },
            &database,
        )
        .unwrap();
        writeln!(
            file,
            "r1\tG|ctg|s:8|100\t0\t100\t1\t100\t100\t{}",
            if paired { "=" } else { "NA" }
        )
        .unwrap();
        file.flush().unwrap();
        file
    }

    fn long_help(subcommand_name: &str) -> String {
        let mut command = Cli::command();
        command
            .find_subcommand_mut(subcommand_name)
            .unwrap_or_else(|| panic!("missing {subcommand_name} subcommand"))
            .render_long_help()
            .to_string()
    }

    fn assert_appears_in_order(text: &str, needles: &[&str]) {
        let mut previous = 0;
        for needle in needles {
            let relative = text[previous..]
                .find(needle)
                .unwrap_or_else(|| panic!("expected help text to contain {needle:?}\n{text}"));
            previous += relative + needle.len();
        }
    }

    #[test]
    fn paired_input_is_inferred_from_mate2_flag() {
        let (input, is_paired) =
            resolve_profile_inputs(Some("r1.fq.gz".to_string()), Some("r2.fq.gz".to_string()))
                .unwrap();
        assert_eq!(input.as_deref(), Some("r1.fq.gz,r2.fq.gz"));
        assert!(is_paired);
    }

    #[test]
    fn legacy_comma_paired_input_still_works() {
        let (input, is_paired) =
            resolve_profile_inputs(Some("r1.fq.gz,r2.fq.gz".to_string()), None).unwrap();
        assert_eq!(input.as_deref(), Some("r1.fq.gz,r2.fq.gz"));
        assert!(is_paired);
    }

    #[test]
    fn mixed_paired_input_forms_are_rejected() {
        let err = resolve_profile_inputs(
            Some("r1.fq.gz,r2.fq.gz".to_string()),
            Some("other.fq.gz".to_string()),
        )
        .unwrap_err();
        assert!(err.to_string().contains("not both"));
    }

    #[test]
    fn randstrobe_index_matches_both_strobes_by_default() {
        assert!(resolve_index_match_both_strobes("randstrobe", false, false).unwrap());
        assert!(resolve_index_match_both_strobes("RANDSTROBE", true, false).unwrap());
        assert!(!resolve_index_match_both_strobes("randstrobe", false, true).unwrap());
    }

    #[test]
    fn strobe_matching_flags_are_rejected_for_other_seed_modes() {
        assert!(!resolve_index_match_both_strobes("syncmer", false, false).unwrap());
        assert!(resolve_index_match_both_strobes("syncmer", true, false).is_err());
        assert!(resolve_index_match_both_strobes("minimizer", false, true).is_err());
    }

    #[test]
    fn cli_normalizes_supported_sequencers_and_rejects_unknown_values() {
        let cli = Cli::try_parse_from([
            "metax",
            "profile",
            "-o",
            "result",
            "--sequencer",
            "nanopore",
        ])
        .unwrap();
        let Commands::Profile(args) = cli.command else {
            panic!("expected profile command");
        };
        assert_eq!(args.sequencer, Some(Sequencer::Nanopore));

        let error = Cli::try_parse_from([
            "metax",
            "profile",
            "-o",
            "result",
            "--sequencer",
            "nanoporre",
        ])
        .unwrap_err();
        assert!(error.to_string().contains("invalid value 'nanoporre'"));
    }

    #[test]
    fn reuse_mappings_requires_database_and_infers_run_shape_and_mode() {
        let file = clean_mapping(Sequencer::Illumina, true, ProfileMode::Recall);
        let cli = Cli::try_parse_from([
            "metax",
            "profile",
            "--reuse-mapping",
            file.path().to_str().unwrap(),
            "--db",
            "db",
            "-o",
            "result",
        ])
        .unwrap();
        let Commands::Profile(args) = cli.command else {
            panic!("expected profile command");
        };
        let config = AppConfig::try_from(args).unwrap();
        assert_eq!(config.db.as_deref(), Some("db"));
        assert!(config.input_sequences.is_none());
        assert_eq!(config.sequencer, Sequencer::Illumina);
        assert!(config.is_paired);
        assert_eq!(config.mode, ProfileMode::Recall);
        assert_eq!(config.reuse_mappings.as_deref(), file.path().to_str());
    }

    #[test]
    fn identity_margin_without_a_value_takes_the_default() {
        let margin = |extra: &[&str]| {
            let argv = ["metax", "profile", "-d", "db", "-i", "r1.fq", "-o", "out"];
            let cli = Cli::try_parse_from(argv.iter().chain(extra)).unwrap();
            let Commands::Profile(args) = cli.command else {
                panic!("expected profile command");
            };
            args.identity_margin
        };
        assert_eq!(margin(&[]), None);
        assert_eq!(
            margin(&["--identity-margin"]),
            Some(DEFAULT_IDENTITY_MARGIN)
        );
        assert_eq!(margin(&["--identity-margin", "0.04"]), Some(0.04));
        assert_eq!(
            margin(&["--identity-margin", "-t", "4"]),
            Some(DEFAULT_IDENTITY_MARGIN)
        );
    }

    #[test]
    fn relative_identity_gap_can_be_switched_off() {
        let parse = |extra: &[&str]| {
            let argv = ["metax", "profile", "-d", "db", "-i", "r1.fq", "-o", "out"];
            Cli::try_parse_from(argv.iter().chain(extra))
        };
        let Commands::Profile(args) = parse(&["--no-relative-identity-gap"]).unwrap().command
        else {
            panic!("expected profile command");
        };
        let config = AppConfig::try_from(args).unwrap();
        assert!(config.no_relative_identity_gap);
        assert_eq!(config.relative_identity_gap, None);
        assert!(parse(&[
            "--no-relative-identity-gap",
            "--relative-identity-gap",
            "0.01"
        ])
        .is_err());
    }

    #[test]
    fn the_identity_margin_is_only_what_the_command_line_gives() {
        let margin = |extra: &[&str]| {
            let argv = ["metax", "profile", "-d", "db", "-o", "out"];
            let cli = Cli::try_parse_from(argv.iter().chain(extra)).unwrap();
            let Commands::Profile(args) = cli.command else {
                panic!("expected profile command");
            };
            AppConfig::try_from(args).unwrap().identity_margin
        };
        let paired = ["-i", "r1.fq", "-I", "r2.fq"];
        let with = |more: &[&'static str]| [&paired[..], more].concat();
        assert_eq!(margin(&paired), None);
        assert_eq!(margin(&with(&["--identity-margin", "0.04"])), Some(0.04));
        assert_eq!(margin(&with(&["--no-identity-margin"])), None);
        assert_eq!(margin(&with(&["--strain"])), None);
        assert_eq!(margin(&with(&["--sequencer", "Nanopore"])), None);
        assert_eq!(margin(&["-i", "r1.fq"]), None);
        assert_eq!(
            margin(&["-i", "r1.fq", "--identity-margin"]),
            Some(DEFAULT_IDENTITY_MARGIN)
        );
        let both = [
            "metax",
            "profile",
            "-o",
            "out",
            "--identity-margin",
            "--no-identity-margin",
        ];
        assert!(Cli::try_parse_from(both).is_err());
    }

    #[test]
    fn host_and_pathogen_table_go_together() {
        let config = |extra: &[&str]| {
            let argv = ["metax", "profile", "-d", "db", "-o", "out", "-i", "r1.fq"];
            let cli = Cli::try_parse_from(argv.iter().chain(extra)).unwrap();
            let Commands::Profile(args) = cli.command else {
                panic!("expected profile command");
            };
            AppConfig::try_from(args)
        };
        let error = |extra: &[&str]| config(extra).unwrap_err().to_string();
        assert!(error(&["--host", "9606"]).contains("--host needs --pathogen-table"));
        assert!(error(&["--pathogen-table", "t.tsv"]).contains("--pathogen-table needs --host"));
        assert!(error(&["--host", "human", "--pathogen-table", "t.tsv"]).contains("NCBI taxid"));
        assert!(config(&["--host", "9606", "--pathogen-table", "t.tsv"]).is_ok());
        assert!(config(&[]).is_ok());
    }

    #[test]
    fn pcr_amplified_is_for_long_reads_only() {
        let config = |extra: &[&str]| {
            let argv = ["metax", "profile", "-d", "db", "-o", "out", "-i", "r1.fq"];
            let cli = Cli::try_parse_from(argv.iter().chain(extra)).unwrap();
            let Commands::Profile(args) = cli.command else {
                panic!("expected profile command");
            };
            AppConfig::try_from(args)
        };
        let error = config(&["--pcr-amplified"]).unwrap_err().to_string();
        assert!(
            error.contains("--pcr-amplified is for long reads"),
            "{error}"
        );
        for sequencer in ["Nanopore", "PacBio"] {
            let given = ["--pcr-amplified", "--sequencer", sequencer];
            assert!(config(&given).unwrap().pcr_amplified);
        }
    }

    #[test]
    fn no_taxdmp_takes_no_dump_and_no_host() {
        let parses = |argv: &[&str]| Cli::try_parse_from(argv).is_ok();
        let profile = ["metax", "profile", "-d", "db", "-o", "out", "-i", "r1.fq"];
        let with = |extra: &[&'static str]| -> Vec<&'static str> { [&profile[..], extra].concat() };
        assert!(parses(&with(&["--no-taxdmp"])));
        assert!(!parses(&with(&["--no-taxdmp", "--dmp-dir", "taxonomy"])));
        assert!(!parses(&with(&["--no-taxdmp", "--skip-missing-taxa"])));
        assert!(!parses(&with(&[
            "--no-taxdmp",
            "--host",
            "9606",
            "--pathogen-table",
            "t.tsv"
        ])));
        let index = ["metax", "index", "ref.fa", "-o", "db"];
        assert!(parses(&[&index[..], &["--no-taxdmp"]].concat()));
        assert!(!parses(
            &[&index[..], &["--no-taxdmp", "--dmp-dir", "taxonomy"]].concat()
        ));
    }

    #[test]
    fn the_genome_level_takes_the_unclassified_estimate_and_identity_margin() {
        let config = |extra: &[&str]| {
            let argv = ["metax", "profile", "-d", "db", "-o", "out", "-i", "r1.fq"];
            let cli = Cli::try_parse_from(argv.iter().chain(extra)).unwrap();
            let Commands::Profile(args) = cli.command else {
                panic!("expected profile command");
            };
            AppConfig::try_from(args)
        };
        for option in ["--estimate-unclassified", "--identity-margin"] {
            let level = config(&["--strain", option]).unwrap();
            assert!(level.genome_level);
        }
        let level = config(&[
            "--strain",
            "--estimate-unclassified",
            "--identity-margin",
            "0.04",
        ])
        .unwrap();
        assert!(level.estimate_unclassified);
        assert_eq!(level.identity_margin, Some(0.04));
    }

    #[test]
    fn marker_only_indexes_default_to_a_higher_seed_occurrence_limit() {
        use super::resolve_index_max_occ;
        use metax::db::ReferenceType::{Genes, Genome, Markers, Regions};
        for markers in [Genes, Regions, Markers] {
            assert_eq!(resolve_index_max_occ(None, markers, false, None), 500);
        }
        assert_eq!(resolve_index_max_occ(None, Genome, false, None), 100);
        assert_eq!(resolve_index_max_occ(None, Markers, true, None), 100);
        assert_eq!(resolve_index_max_occ(None, Genome, true, None), 100);
        assert_eq!(resolve_index_max_occ(None, Markers, false, Some(0.1)), 100);
        assert_eq!(resolve_index_max_occ(Some(100), Markers, false, None), 100);
        assert_eq!(resolve_index_max_occ(Some(42), Genome, false, None), 42);
    }

    #[test]
    fn removed_species_are_reported_unless_strict_coverage() {
        let rollup = |extra: &[&str]| {
            let argv = ["metax", "profile", "-d", "db", "-o", "out", "-i", "r1.fq"];
            let cli = Cli::try_parse_from(argv.iter().chain(extra)).unwrap();
            let Commands::Profile(args) = cli.command else {
                panic!("expected profile command");
            };
            AppConfig::try_from(args).unwrap().above_species
        };
        assert!(rollup(&[]));
        assert!(rollup(&["-I", "r2.fq"]));
        assert!(rollup(&["--sequencer", "Nanopore"]));
        assert!(rollup(&["--sequencer", "PacBio"]));
        assert!(rollup(&["-I", "r2.fq", "--strain"]));
        assert!(!rollup(&["--strict-coverage"]));
        assert!(!rollup(&["-I", "r2.fq", "--strict-coverage"]));
        assert!(!rollup(&["--sequencer", "Nanopore", "--strict-coverage"]));
    }

    #[test]
    fn reuse_mappings_infers_long_read_platform() {
        let file = clean_mapping(Sequencer::Nanopore, false, ProfileMode::Default);
        let cli = Cli::try_parse_from([
            "metax",
            "profile",
            "--reuse-mapping",
            file.path().to_str().unwrap(),
            "--db",
            "db",
            "-o",
            "result",
        ])
        .unwrap();
        let Commands::Profile(args) = cli.command else {
            panic!("expected profile command");
        };
        let config = AppConfig::try_from(args).unwrap();
        assert_eq!(config.sequencer, Sequencer::Nanopore);
        assert!(!config.is_paired);
    }

    #[test]
    fn reuse_mappings_rejects_mapping_stage_inputs_and_overrides() {
        let file = clean_mapping(Sequencer::Illumina, false, ProfileMode::Default);
        for conflicting in [
            vec!["--reads", "reads.fq.gz"],
            vec!["--save-mapping"],
            vec!["--sequencer", "Illumina"],
        ] {
            let mut argv = vec![
                "metax",
                "profile",
                "--reuse-mapping",
                file.path().to_str().unwrap(),
                "--db",
                "db",
                "-o",
                "result",
            ];
            argv.extend(conflicting);
            let error = Cli::try_parse_from(argv).unwrap_err();
            assert!(error.to_string().contains("cannot be used with"));
        }

        let error = Cli::try_parse_from([
            "metax",
            "profile",
            "--reuse-mapping",
            file.path().to_str().unwrap(),
            "--db",
            "db",
            "-o",
            "result",
            "--",
            "--top-n",
            "20",
        ])
        .unwrap_err();
        assert!(error.to_string().contains("cannot be used with"));

        // The pairing of a saved mapping comes from its header.
        for flag in ["--is-paired", "-p"] {
            let cli = Cli::try_parse_from([
                "metax",
                "profile",
                "--reuse-mapping",
                file.path().to_str().unwrap(),
                "--db",
                "db",
                "-o",
                "result",
                flag,
            ])
            .unwrap();
            let Commands::Profile(args) = cli.command else {
                panic!("expected profile command");
            };
            let message = AppConfig::try_from(args).unwrap_err().to_string();
            assert!(
                message.starts_with("--is-paired is no longer an option")
                    && message.contains("in its header"),
                "{message}"
            );
        }
    }

    #[test]
    fn reuse_mappings_requires_database() {
        let file = clean_mapping(Sequencer::Illumina, false, ProfileMode::Default);
        let error = Cli::try_parse_from([
            "metax",
            "profile",
            "--reuse-mapping",
            file.path().to_str().unwrap(),
            "-o",
            "result",
        ])
        .unwrap_err();
        assert!(error.to_string().contains("--db <DB>"));
    }

    #[test]
    fn reuse_mappings_rejects_files_without_versioned_metadata() {
        let mut file = NamedTempFile::new().unwrap();
        writeln!(file, "r1\tref\t0\t10\t1\t10\t10\t=").unwrap();
        file.flush().unwrap();
        let cli = Cli::try_parse_from([
            "metax",
            "profile",
            "--reuse-mapping",
            file.path().to_str().unwrap(),
            "--db",
            "db",
            "-o",
            "result",
        ])
        .unwrap();
        let Commands::Profile(args) = cli.command else {
            panic!("expected profile command");
        };
        let error = AppConfig::try_from(args).unwrap_err();
        assert!(error.to_string().contains("missing the required"));
        assert!(error.to_string().contains("--save-mapping"));
    }

    #[test]
    fn profile_cli_accepts_canonical_workflow_names() {
        let cli = Cli::try_parse_from([
            "metax",
            "profile",
            "--db",
            "db",
            "--dmp-dir",
            "taxonomy",
            "--reads",
            "r1.fq.gz",
            "--reads2",
            "r2.fq.gz",
            "--output",
            "sample",
            "--sequencer",
            "Illumina",
            "--mode",
            "recall",
            "--min-identity",
            "0.96",
            "--mapped-len",
            "100",
            "--min-mapped-fraction",
            "0.60",
            "--min-breadth",
            "0.10",
            "--min-chunk-breadth",
            "0.20",
            "--min-reads",
            "10",
            "--save-mapping",
            "--save-classification",
            "--save-decisions",
        ])
        .unwrap();
        let Commands::Profile(args) = cli.command else {
            panic!("expected profile command");
        };
        assert_eq!(args.db.as_deref(), Some("db"));
        assert_eq!(args.dmp_dir.as_deref(), Some("taxonomy"));
        assert_eq!(args.in_seq.as_deref(), Some("r1.fq.gz"));
        assert_eq!(args.in_seq2.as_deref(), Some("r2.fq.gz"));
        assert_eq!(args.outprefix.as_deref(), Some("sample"));
        assert_eq!(args.identity, Some(0.96));
        assert_eq!(args.mapped_len, Some(100));
        assert_eq!(args.fraction, Some(0.60));
        assert_eq!(args.breadth, Some(0.10));
        assert_eq!(args.chunk_breadth, Some(0.20));
        assert_eq!(args.chunk_breadth_scale, None);
        assert_eq!(args.min_reads, Some(10));
        assert!(args.keep_mapping_output);
        assert!(args.save_classifications);
        assert!(args.save_decisions);
    }

    #[test]
    fn chunk_breadth_scale_is_positive_optional_and_mutually_exclusive() {
        let cli = Cli::try_parse_from([
            "metax",
            "profile",
            "--reads",
            "reads.fq",
            "--output",
            "sample",
            "--chunk-breadth-scale",
            "0.5",
        ])
        .unwrap();
        let Commands::Profile(args) = cli.command else {
            panic!("expected profile command");
        };
        assert_eq!(args.chunk_breadth_scale, Some(0.5));
        assert_eq!(AppConfig::try_from(args).unwrap().chunk_breadth_scale, 0.5);

        for invalid in ["0", "-1", "NaN", "inf"] {
            assert!(Cli::try_parse_from([
                "metax",
                "profile",
                "--reads",
                "reads.fq",
                "--output",
                "sample",
                "--chunk-breadth-scale",
                invalid,
            ])
            .is_err());
        }

        for conflicting in [["--min-chunk-breadth", "0.1"], ["--low-biomass", ""]] {
            let mut argv = vec![
                "metax",
                "profile",
                "--reads",
                "reads.fq",
                "--output",
                "sample",
                "--chunk-breadth-scale",
                "0.5",
                conflicting[0],
            ];
            if !conflicting[1].is_empty() {
                argv.push(conflicting[1]);
            }
            assert!(Cli::try_parse_from(argv).is_err());
        }

        let default_cli = Cli::try_parse_from([
            "metax", "profile", "--reads", "reads.fq", "--output", "sample",
        ])
        .unwrap();
        let Commands::Profile(default_args) = default_cli.command else {
            panic!("expected profile command");
        };
        assert_eq!(default_args.chunk_breadth_scale, None);
        assert_eq!(
            AppConfig::try_from(default_args)
                .unwrap()
                .chunk_breadth_scale
                .to_bits(),
            1.0f64.to_bits()
        );
    }

    #[test]
    fn per_read_classifications_are_opt_in() {
        let default_cli = Cli::try_parse_from([
            "metax", "profile", "--reads", "reads.fq", "--output", "sample",
        ])
        .unwrap();
        let Commands::Profile(default_args) = default_cli.command else {
            panic!("expected profile command");
        };
        assert!(!default_args.save_classifications);

        let enabled_cli = Cli::try_parse_from([
            "metax",
            "profile",
            "--reads",
            "reads.fq",
            "--output",
            "sample",
            "--save-classification",
        ])
        .unwrap();
        let Commands::Profile(enabled_args) = enabled_cli.command else {
            panic!("expected profile command");
        };
        assert!(enabled_args.save_classifications);
    }

    #[test]
    fn removed_options_say_what_to_do_instead() {
        let error = |extra: &[&str]| {
            let argv = ["metax", "profile", "-d", "db", "-o", "out", "-i", "r1.fq"];
            let cli = Cli::try_parse_from(argv.iter().chain(extra)).unwrap();
            let Commands::Profile(args) = cli.command else {
                panic!("expected profile command");
            };
            AppConfig::try_from(args).unwrap_err().to_string()
        };
        for (given, named, instead) in [
            (&["--is-paired"][..], "--is-paired", "mean paired reads"),
            (&["-p"][..], "--is-paired", "mean paired reads"),
            (
                &["-I", "r2.fq", "-p"][..],
                "--is-paired",
                "mean paired reads",
            ),
            (
                &["--exact-ties", "guarded-map"][..],
                "--exact-ties",
                "shared among them by the EM",
            ),
            (
                &["--exact-ties"][..],
                "--exact-ties",
                "shared among them by the EM",
            ),
            (
                &["--pe-exact-ties", "ambiguous"][..],
                "--exact-ties",
                "by the EM",
            ),
            (
                &["--genus-fallback"][..],
                "--genus-fallback",
                "above species",
            ),
            (&["-g"][..], "--genus-fallback", "above species"),
            (&["--strict"][..], "--strict", "use no p-value"),
            (&["--batch-size", "100"][..], "--batch-size", "after '--'"),
            (&["--batch-size"][..], "--batch-size", "after '--'"),
        ] {
            let message = error(given);
            assert!(
                message.starts_with(&format!("{named} is no longer an option"))
                    && message.contains(instead)
                    && message.ends_with("Drop it."),
                "{message}"
            );
        }
        // Renamed options name their new names.
        for (given, named, new) in [
            (
                &["--save-raw-profile"][..],
                "--save-raw-profile",
                "--save-decisions",
            ),
            (
                &["--keep-raw"][..],
                "--save-raw-profile",
                "--save-decisions",
            ),
        ] {
            let message = error(given);
            assert!(
                message.starts_with(&format!("{named} is no longer an option"))
                    && message.ends_with(&format!("Use {new} instead.")),
                "{message}"
            );
        }
        // Every removed option given is named.
        let message = error(&["--strict", "--batch-size"]);
        assert!(message.contains("--strict ") && message.contains("--batch-size "));
    }

    #[test]
    fn genus_identity_needs_a_value_and_defaults_to_080() {
        let parse = |extra: &[&str]| {
            let argv = ["metax", "profile", "-d", "db", "-o", "out", "-i", "r1.fq"];
            Cli::try_parse_from(argv.iter().chain(extra))
        };
        let value = |extra: &[&str]| {
            let Commands::Profile(args) = parse(extra).unwrap().command else {
                panic!("expected profile command");
            };
            args.genus_identity
        };
        assert_eq!(value(&[]), 0.80);
        assert_eq!(value(&["--genus-identity", "0.9"]), 0.9);
        assert!(parse(&["--genus-identity"]).is_err());
        assert!(parse(&["--genus-identity", "1.5"]).is_err());
    }

    #[test]
    fn low_biomass_is_a_minimum_chunk_breadth_of_zero() {
        let chunk_breadth = |extra: &[&str]| {
            let argv = ["metax", "profile", "-d", "db", "-o", "out", "-i", "r1.fq"];
            let cli = Cli::try_parse_from(argv.iter().chain(extra)).unwrap();
            let Commands::Profile(args) = cli.command else {
                panic!("expected profile command");
            };
            AppConfig::try_from(args).unwrap().chunk_breadth
        };
        assert_eq!(chunk_breadth(&[]), None);
        assert_eq!(chunk_breadth(&["--low-biomass"]), Some(0.0));
        assert_eq!(chunk_breadth(&["-l"]), Some(0.0));
        assert_eq!(chunk_breadth(&["--min-chunk-breadth", "0"]), Some(0.0));
    }

    #[test]
    fn low_biomass_and_a_minimum_chunk_breadth_cannot_be_combined() {
        for given in [
            ["--low-biomass", "--min-chunk-breadth", "0.2"],
            ["--min-chunk-breadth", "0.2", "--low-biomass"],
            ["-l", "-c", "0"],
        ] {
            let argv = ["metax", "profile", "-d", "db", "-o", "out", "-i", "r1.fq"];
            let cli = Cli::try_parse_from(argv.iter().chain(&given)).unwrap();
            let Commands::Profile(args) = cli.command else {
                panic!("expected profile command");
            };
            let Err(error) = AppConfig::try_from(args) else {
                panic!("{given:?} must be refused");
            };
            let message = error.to_string();
            assert!(message
                .starts_with("--low-biomass and --min-chunk-breadth cannot be used together."));
            assert!(message.contains("already sets the minimum chunk breadth to 0"));
            assert!(message.contains("Use only --low-biomass for no minimum"));
            assert!(message.contains("only --min-chunk-breadth <FRACTION> for a specific minimum"));
        }
    }

    #[test]
    fn profile_cli_preserves_legacy_long_option_aliases() {
        let cli = Cli::try_parse_from([
            "metax",
            "profile",
            "--db",
            "db",
            "--taxonomy-dir",
            "taxonomy",
            "--in-seq",
            "r1.fq.gz",
            "--in-seq2",
            "r2.fq.gz",
            "--outprefix",
            "sample",
            "--identity",
            "0.97",
            "--fraction",
            "0.80",
            "--min-cbreadth",
            "0.10",
            "--lowbiomass",
            "--pathogen-host",
            "pathogens.tsv",
            "--keep-mapping-output",
        ])
        .unwrap();
        let Commands::Profile(args) = cli.command else {
            panic!("expected profile command");
        };
        assert_eq!(args.dmp_dir.as_deref(), Some("taxonomy"));
        assert_eq!(args.in_seq.as_deref(), Some("r1.fq.gz"));
        assert_eq!(args.in_seq2.as_deref(), Some("r2.fq.gz"));
        assert_eq!(args.outprefix.as_deref(), Some("sample"));
        assert_eq!(args.identity, Some(0.97));
        assert_eq!(args.fraction, Some(0.80));
        assert_eq!(args.chunk_breadth, Some(0.10));
        assert_eq!(args.pathogen_table.as_deref(), Some("pathogens.tsv"));
        assert!(args.lowbiomass);
        assert!(args.keep_mapping_output);
    }

    #[test]
    fn profile_cli_accepts_explicit_staging_and_streaming_modes() {
        let staged = Cli::try_parse_from([
            "metax",
            "profile",
            "--reads",
            "reads.fq",
            "--output",
            "sample",
            "--temp-dir",
            "/scratch",
        ])
        .unwrap();
        let Commands::Profile(staged) = staged.command else {
            panic!("expected profile command");
        };
        assert_eq!(staged.temp_dir.as_deref(), Some("/scratch"));
        assert!(!staged.stream_mappings);

        let streamed = Cli::try_parse_from([
            "metax",
            "profile",
            "--reads",
            "reads.fq",
            "--output",
            "sample",
            "--stream-mappings",
        ])
        .unwrap();
        let Commands::Profile(streamed) = streamed.command else {
            panic!("expected profile command");
        };
        assert!(streamed.stream_mappings);
        assert!(streamed.temp_dir.is_none());
    }

    #[test]
    fn streaming_conflicts_with_saved_or_temporary_mapping_output() {
        for conflicting in ["--save-mapping", "--temp-dir"] {
            let mut args = vec![
                "metax",
                "profile",
                "--reads",
                "reads.fq",
                "--output",
                "sample",
                "--stream-mappings",
                conflicting,
            ];
            if conflicting == "--temp-dir" {
                args.push("/scratch");
            }
            assert!(Cli::try_parse_from(args).is_err());
        }
    }

    #[test]
    fn profile_help_is_grouped_by_pipeline_stage() {
        let help = long_help("profile");
        assert_appears_in_order(
            &help,
            &[
                "Input and output:",
                "Analysis mode and resources:",
                "Species and strain evidence:",
                "Above-species and low-map behavior:",
                "Coverage evidence and filters:",
                "Pathogen-focused analysis:",
                "Saved and reused data:",
                "Performance and robustness:",
                "Progress and logging:",
            ],
        );
        for canonical in [
            "--dmp-dir <DIR>",
            "--reads <READS>",
            "--reads2 <READS2>",
            "--min-identity <FRACTION>",
            "--min-mapped-fraction <FRACTION>",
            "--min-chunk-breadth <FRACTION>",
            "--chunk-breadth-scale <FACTOR>",
            "--reuse-mapping <MAPPING_TSV>",
            "--save-mapping",
            "--save-classification",
            "--save-decisions",
            "--genus-identity <FRACTION>",
            "--stream-mappings",
            "--temp-dir <DIR>",
            "--mapper-help",
        ] {
            assert!(
                help.contains(canonical),
                "missing {canonical:?} from help\n{help}"
            );
        }
        assert!(!help.contains("--taxonomy-dir"));
        for removed in [
            "--is-paired",
            "--exact-ties",
            "--genus-fallback",
            "--strict ",
            "--batch-size",
            "--save-raw-profile",
            "--keep-raw",
        ] {
            assert!(!help.contains(removed), "{removed:?} in help\n{help}");
        }
        assert!(!help.contains("--keep-mapping-output"));
        assert!(!help.contains("Mapping-stage acceptance:"));
        assert!(help.contains("~/.metax/taxdmp"));
        assert!(help.contains(
            "stored with the database (DB/taxdmp, or DB/taxdmp.tar.gz read without unpacking)"
        ));
        assert!(help.contains("downloads a validated NCBI dump"));
        assert!(help.contains("does not discard lower-identity mapper output"));
        assert!(help.contains("independent of --min-identity"));
        assert!(help.contains("Advanced mapper candidate generation:"));
        assert_appears_in_order(
            &help,
            &[
                "--min-chunk-breadth <FRACTION>",
                "--chunk-breadth-scale <FACTOR>",
                "--by-mapped",
                "--min-reads <N>",
            ],
        );
    }

    #[test]
    fn mapper_help_is_available_without_profile_run_arguments() {
        let cli = Cli::try_parse_from(["metax", "profile", "--mapper-help"]).unwrap();
        let Commands::Profile(args) = cli.command else {
            panic!("expected profile command");
        };
        assert!(args.mapper_help);
        assert!(args.outprefix.is_none());
        assert!(args.extra_args.is_empty());

        let error = Cli::try_parse_from(["metax", "profile"]).unwrap_err();
        assert!(error.to_string().contains("--output <PREFIX>"));
    }

    #[test]
    fn mapper_help_documents_all_user_facing_mapper_overrides() {
        let help = mapper_options_help();
        for option in [
            "--top-n",
            "--score-ratio",
            "--min-seeds",
            "--allow-single-strobe-matches",
            "--match-both-strobes",
            "--query-seed-stride",
            "--min-identity",
            "--min-mapped-frac",
            "--no-identity-filter",
            "--ignore-n",
            "--pair-aware",
            "--paired-emission",
            "--min-insert",
            "--max-insert",
            "--mate-rescue-taxa",
            "--identity-mode",
            "--extend",
            "--fast-extend",
            "--no-long-read-rescue",
            "--max-rescue-candidates",
            "--batch-size",
            "--index-cache",
            "--preset",
        ] {
            assert!(help.contains(option), "missing {option:?} from mapper help");
        }
        assert!(help.contains("top-n=50, score-ratio=0.50, min-seeds=1"));
        assert!(help.contains("mapped-length OR gate=300 bases"));
        assert!(help.contains("options before '--' configure taxonomic"));
    }

    #[test]
    fn index_cli_defaults_to_exact_randstrobe_pairs_with_opt_out() {
        let cli = Cli::try_parse_from(["metax", "index", "reference.fa", "-o", "db"]).unwrap();
        let Commands::Index(args) = cli.command else {
            panic!("expected index command");
        };
        assert!(resolve_index_match_both_strobes(
            &args.seed_mode,
            args.match_both_strobes,
            args.first_strobe_only,
        )
        .unwrap());

        let cli = Cli::try_parse_from([
            "metax",
            "index",
            "reference.fa",
            "-o",
            "db",
            "--first-strobe-only",
        ])
        .unwrap();
        let Commands::Index(args) = cli.command else {
            panic!("expected index command");
        };
        assert!(args.first_strobe_only);
        assert!(!resolve_index_match_both_strobes(
            &args.seed_mode,
            args.match_both_strobes,
            args.first_strobe_only,
        )
        .unwrap());
    }

    #[test]
    fn index_cli_accepts_canonical_names_and_legacy_aliases() {
        let cli = Cli::try_parse_from([
            "metax",
            "index",
            "reference.fa.gz",
            "--output",
            "db",
            "--threads",
            "8",
            "--temp-dir",
            "/local/scratch",
            "--seed-length",
            "17",
            "--seed-window",
            "21",
            "--fraction",
            "0.10",
            "--subsample-seed",
            "7",
            "--segment-length",
            "1000",
            "--min-segment-length",
            "100",
        ])
        .unwrap();
        let Commands::Index(args) = cli.command else {
            panic!("expected index command");
        };
        assert_eq!(args.fasta.as_deref(), Some("reference.fa.gz"));
        assert_eq!(args.outdir, "db");
        assert_eq!(args.threads, Some(8));
        assert_eq!(args.temp_dir.as_deref(), Some("/local/scratch"));
        assert_eq!(args.k, 17);
        assert_eq!(args.w, 21);
        let Commands::Index(defaults) =
            Cli::try_parse_from(["metax", "index", "ref.fa", "-o", "db"])
                .unwrap()
                .command
        else {
            panic!("expected index command");
        };
        assert_eq!((defaults.k, defaults.w), (16, 37));
        assert_eq!(args.fraction, Some(0.10));
        assert_eq!(args.seed, 7);
        assert_eq!(args.segment_length, 1000);
        assert_eq!(args.min_length, 100);

        let cli = Cli::try_parse_from([
            "metax",
            "index",
            "reference.fa",
            "--outdir",
            "legacy-db",
            "--seed",
            "9",
            "--min-length",
            "250",
        ])
        .unwrap();
        let Commands::Index(args) = cli.command else {
            panic!("expected index command");
        };
        assert_eq!(args.outdir, "legacy-db");
        assert_eq!(args.seed, 9);
        assert_eq!(args.min_length, 250);
    }

    #[test]
    fn index_help_is_grouped_by_build_stage() {
        let help = long_help("index");
        assert_appears_in_order(
            &help,
            &[
                "Input and output:",
                "Compute resources:",
                "Seed index configuration:",
                "Randstrobe matching:",
                "Optional fractional-reference stage:",
                "Progress and logging:",
            ],
        );
        for canonical in [
            "--output <DIR>",
            "--seed-length <BASES>",
            "--seed-window <N>",
            "--temp-dir <DIR>",
            "--subsample-seed <SEED>",
            "--min-segment-length <BASES>",
        ] {
            assert!(
                help.contains(canonical),
                "missing {canonical:?} from help\n{help}"
            );
        }
        assert!(!help.contains("--outdir"));
    }
}
