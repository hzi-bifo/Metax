//! Whether a species holds a further strain beside its first genome, judged at the bases where
//! a candidate genome differs from the first ([`genome_diff`](crate::profiler::genome_diff)).
//!
//! At such a base one strain shows one of the two bases, whichever genome it resembles there:
//! a strain that is a mosaic of the two genomes does too. Two strains show both, the further
//! strain's base in a share `p` of the reads that is the same all along the genome. The reads'
//! bases are fitted both ways: one strain, each base showing the first genome's base or the
//! candidate's, up to errors; two strains, some bases also showing the candidate's base in a
//! share `p` (or `1 - p`) of the reads. A further strain is there when
//! - two strains fit at least [`MIN_GAIN`] log units better,
//! - at least [`MIN_MIXED`] of the bases show both bases, as the fit has it,
//! - and bases that show both are seen in at least [`MIN_EVENNESS`] of the windows of
//!   [`WINDOW`] bases in which the fit expects to see them.
//!
//! Reads of a related species land where its genome is alike to this species' and show the
//! other species' bases there, as a second strain would. Bases in windows of [`DEPTH_WINDOW`]
//! bases far deeper than the genome's usual depth ([`DEPTH_FACTOR`], [`DEPTH_ADD`]) are left
//! out, and so are bases in such windows where the two genomes differ at more than
//! [`MAX_PER_KB`] bases: segments imported from other lineages, where such reads land. A
//! further strain differs from the first genome all along it, which the evenness test asks.
//!
//! The reads' bases are the mapper's allele table, which holds the genomes it counted, a few
//! per species (short reads at the genome level). The test reads the bases at the first
//! genome's positions, or at the candidate's when only the candidate was counted (the test is
//! the same either way round); when neither was, the species' counted genome of the most reads
//! stands for the first. The genomes' sequences come from the index's memory-mapped cache.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::Arc;

use anyhow::{bail, Context, Result};
use metam::index::{read_index_sequences, LoadedIndex};
use rayon::prelude::*;

use super::consensus::{depth_weighted, Allele};
use crate::db::DatabaseMetadata;
use crate::mapper::gzip_members;
use crate::profiler::genome_diff::compare;
use crate::profiler::ProfilerConfig;
use crate::taxonomy::labels::taxid_of_key;
use crate::taxonomy::LabelTaxa;

/// Bases of the first genome per window of the evenness test.
const WINDOW: u32 = 10_000;
/// Bases per window of the depth and divergence filters.
const DEPTH_WINDOW: u32 = 1_000;
/// A window deeper than this many times the genome's median window depth, plus
/// [`DEPTH_ADD`], is left out.
const DEPTH_FACTOR: f64 = 2.0;
const DEPTH_ADD: f64 = 2.0;
/// A window of [`DEPTH_WINDOW`] bases where the two genomes differ at more bases is left out.
const MAX_PER_KB: usize = 30;
/// The fewest log units by which two strains must fit better than one.
const MIN_GAIN: f64 = 500.0;
/// The least share of the bases that show both bases, as the fit has it.
const MIN_MIXED: f64 = 0.3;
/// The least share of the windows expected to show both bases at a base that do.
const MIN_EVENNESS: f64 = 0.7;
/// The depth table's mark of a position near a read stop.
const NEAR_STOP: u16 = 1 << 15;
/// The least error rate.
const MIN_ERROR: f64 = 1e-5;
/// The most rounds of each fit.
const EM_ROUNDS: usize = 300;

/// The further strain's shares tried: finely spaced where it is small.
fn shares() -> Vec<f64> {
    let small = (0..12).map(|i| 0.002 * 25f64.powf(f64::from(i) / 11.0));
    let large = (0..23).map(|i| 0.06 + 0.02 * f64::from(i));
    small.chain(large).collect()
}

/// One reference of a counted genome: the reads' depth at each position (with
/// [`NEAR_STOP`]), and the positions where a read shows another base than the genome, with
/// the reads that show each base (A, C, G, T) and the genome's base, sorted.
struct Contig {
    depth: Vec<u16>,
    alleles: Vec<Allele>,
}

/// A genome the mapper counted, its references by name; with the reads it counted (the pileup
/// table's `sampled_reads`, 0 without it) and their depth summed over its positions.
struct Counted {
    species: u32,
    contigs: HashMap<String, Contig>,
    reads: u64,
    depth: u64,
}

/// What the same-base test found for a candidate.
#[derive(Default)]
pub(super) struct SiteResult {
    /// Log units by which two strains fit the bases better than one.
    gain: f64,
    /// The share of the bases that show both bases, as the fit of two strains has it.
    mixed: f64,
    /// The share of the windows expected to show both bases at a base that do.
    evenness: f64,
}

impl SiteResult {
    /// Whether the candidate stands for a further strain.
    pub(super) fn further(&self) -> bool {
        self.gain >= MIN_GAIN && self.mixed >= MIN_MIXED && self.evenness >= MIN_EVENNESS
    }
}

/// The reads' bases at the genomes the mapper counted, and the genomes' sequences.
pub(super) struct SiteData {
    counted: HashMap<String, Counted>,
    /// Each genome's references (ids of the index) in the database's order.
    references: HashMap<Arc<str>, Vec<u32>>,
    index: Arc<LoadedIndex>,
}

/// The reference sequences of `db` from its index's memory-mapped cache, whose references are
/// the database's in its order. An error when the cache cannot be used; it is not built here.
pub(super) fn open_index(db: &DatabaseMetadata) -> Result<LoadedIndex> {
    let index_path = db.metam_index.to_string_lossy().to_string();
    let cache = format!("{index_path}.metamcache");
    let index = read_index_sequences(&index_path, &cache)
        .with_context(|| format!("the index cache {cache} cannot be used"))?;
    if index.reference_count() != db.references.len() {
        bail!(
            "the index has {} references, the database {}",
            index.reference_count(),
            db.references.len()
        );
    }
    Ok(index)
}

impl SiteData {
    /// The allele and depth tables beside the output or the reused mapping, for the genomes
    /// of `species`, and the index's cache (`opened` when the run has opened it already).
    /// `None`, with a warning, when one is missing.
    pub(super) fn load(
        cfg: &ProfilerConfig,
        species: &HashSet<u32>,
        opened: Option<&Arc<LoadedIndex>>,
    ) -> Option<Self> {
        match Self::read(cfg, species, opened) {
            Ok(data) => data,
            Err(error) => {
                log::warn!(
                    target: "PROFILER",
                    "Allele table: {error:#}; further strains are judged by their reads' placements alone and the consensus ANI is unweighted."
                );
                None
            }
        }
    }

    fn read(
        cfg: &ProfilerConfig,
        species: &HashSet<u32>,
        opened: Option<&Arc<LoadedIndex>>,
    ) -> Result<Option<Self>> {
        let mut prefixes = vec![cfg.outprefix.clone()];
        if let Some(prefix) = cfg
            .mapper_mappings
            .as_deref()
            .and_then(|mapping| mapping.strip_suffix(".mapping.tsv.gz"))
        {
            prefixes.push(prefix.to_string());
        }
        let Some(prefix) = prefixes
            .iter()
            .find(|prefix| Path::new(&format!("{prefix}.alleles.tsv.gz")).exists())
        else {
            log::warn!(
                target: "PROFILER",
                "No allele table at {}.alleles.tsv.gz: further strains are judged by their reads' placements alone and the consensus ANI is unweighted.",
                prefixes[0]
            );
            return Ok(None);
        };
        let Some(db) = cfg.db_metadata.as_deref() else {
            bail!("no database metadata");
        };
        let index = match opened {
            Some(index) => Arc::clone(index),
            None => Arc::new(open_index(db)?),
        };
        let mut references: HashMap<Arc<str>, Vec<u32>> = HashMap::new();
        for (id, reference) in db.references.iter().enumerate() {
            references
                .entry(Arc::clone(&reference.genome))
                .or_default()
                .push(id as u32);
        }
        let counted = read_tables(
            prefix,
            &Species {
                taxa: species,
                labels: db.labels.as_deref(),
            },
        )?;
        log::info!(
            target: "PROFILER",
            "Reads' bases at {} counted genomes of {} species read from {prefix}.alleles.tsv.gz.",
            counted.len(),
            species.len()
        );
        Ok(Some(Self {
            counted,
            references,
            index,
        }))
    }

    /// The consensus positions of `genome` weighted by their local depth ([`depth_weighted`]),
    /// when it was counted.
    pub(super) fn weighted_consensus(&self, genome: &str) -> Option<(f64, f64)> {
        let counted = self.counted.get(genome)?;
        let references = counted
            .contigs
            .values()
            .map(|contig| (contig.depth.as_slice(), contig.alleles.as_slice()))
            .collect::<Vec<_>>();
        Some(depth_weighted(&references))
    }

    /// The genome's references as base codes (4: not a base), with their names.
    fn sequences(&self, genome: &str) -> Option<Vec<(String, Vec<u8>)>> {
        let ids = self.references.get(genome)?;
        Some(
            ids.par_iter()
                .map(|&id| {
                    let reference = self.index.reference(id);
                    let codes = (0..reference.len())
                        .map(|position| reference.code_at(position).unwrap_or(4))
                        .collect();
                    (reference.id().to_string(), codes)
                })
                .collect(),
        )
    }

    /// The counted genome at whose positions `first` and `candidate` of species `taxid` are
    /// compared, and whether it is the candidate: the first genome when counted, else the
    /// candidate when counted, else the species' counted genome of the most reads (then of the
    /// most depth), standing for the first.
    fn counted_genome(
        &self,
        taxid: u32,
        first: &str,
        candidate: &str,
    ) -> Option<(&str, &Counted, bool)> {
        for (genome, swapped) in [(first, false), (candidate, true)] {
            if let Some((name, counted)) = self.counted.get_key_value(genome) {
                return Some((name.as_str(), counted, swapped));
            }
        }
        self.counted
            .iter()
            .filter(|(_, counted)| counted.species == taxid)
            .max_by(|a, b| {
                (a.1.reads, a.1.depth)
                    .cmp(&(b.1.reads, b.1.depth))
                    .then(b.0.cmp(a.0))
            })
            .map(|(name, counted)| (name.as_str(), counted, false))
    }

    /// The same-base test of `candidate` against `first`, genomes of species `taxid`; `None`
    /// when the species has no counted genome or a genome has no sequence.
    pub(super) fn test(&self, taxid: u32, first: &str, candidate: &str) -> Option<SiteResult> {
        let (name, counted, swapped) = self.counted_genome(taxid, first, candidate)?;
        let other = if swapped { first } else { candidate };
        let (on_contigs, other_contigs) =
            rayon::join(|| self.sequences(name), || self.sequences(other));
        let (on_contigs, other_contigs) = (on_contigs?, other_contigs?);
        let mut result = SiteResult::default();
        if name == other {
            return Some(result);
        }
        let diff = compare(
            &on_contigs
                .iter()
                .map(|c| c.1.as_slice())
                .collect::<Vec<_>>(),
            &other_contigs
                .iter()
                .map(|c| c.1.as_slice())
                .collect::<Vec<_>>(),
        );
        let contigs = on_contigs
            .iter()
            .map(|(name, _)| counted.contigs.get(name))
            .collect::<Vec<_>>();
        let means = contigs
            .iter()
            .map(|contig| contig.map_or_else(Vec::new, |contig| window_means(&contig.depth)))
            .collect::<Vec<_>>();
        let too_deep =
            DEPTH_FACTOR * median_above_zero(means.iter().flatten().copied()) + DEPTH_ADD;
        let mut per_kb: HashMap<(u32, u32), usize> = HashMap::new();
        for &(contig, position, _, _) in &diff.substitutions {
            if contigs[contig as usize].is_some() {
                *per_kb.entry((contig, position / DEPTH_WINDOW)).or_default() += 1;
            }
        }
        let mut sites = Vec::new();
        let (mut third, mut depth) = (0u64, 0u64);
        for &(contig, position, on_base, other_base) in &diff.substitutions {
            let Some(data) = contigs[contig as usize] else {
                continue;
            };
            let Some(&value) = data.depth.get(position as usize) else {
                continue;
            };
            let reads = u32::from(value & !NEAR_STOP);
            if value & NEAR_STOP != 0 || reads == 0 {
                continue;
            }
            if means[contig as usize][(position / DEPTH_WINDOW) as usize] > too_deep
                || per_kb[&(contig, position / DEPTH_WINDOW)] > MAX_PER_KB
            {
                continue;
            }
            let (of_on, of_other) = match data
                .alleles
                .binary_search_by_key(&position, |allele| allele.0)
            {
                Ok(i) => (
                    data.alleles[i].1[on_base as usize],
                    data.alleles[i].1[other_base as usize],
                ),
                Err(_) => (reads, 0),
            };
            third += u64::from(reads.saturating_sub(of_on + of_other));
            depth += u64::from(reads);
            let n = of_on + of_other;
            if n >= 1 {
                sites.push(((contig, position / WINDOW), of_other, n));
            }
        }
        // Reads showing a third base show two of the three other bases an error can give.
        let error = (third as f64 / (2.0 * depth.max(1) as f64)).max(MIN_ERROR);
        if sites.is_empty() {
            return Some(result);
        }
        let fit = fit(&sites, error);
        result.gain = fit.gain;
        result.mixed = fit.weights[2] + fit.weights[3];
        // Windows where some base shows both bases, against those where the fit expects one.
        let q = fit.share * (1.0 - error) + (1.0 - fit.share) * error;
        let types = [
            (fit.weights[0], error),
            (fit.weights[1], 1.0 - error),
            (result.mixed / 2.0, q),
            (result.mixed / 2.0, 1.0 - q),
        ];
        let mut windows: HashMap<(u32, u32), (f64, bool)> = HashMap::new();
        for &(window, k, n) in &sites {
            let expected = types
                .iter()
                .map(|&(weight, q)| weight * both_seen(n, q))
                .sum::<f64>();
            let cell = windows.entry(window).or_insert((0.0, false));
            cell.0 += expected;
            cell.1 |= k >= 1 && k < n;
        }
        let expected: f64 = windows.values().map(|w| 1.0 - (-w.0).exp()).sum();
        let seen = windows.values().filter(|w| w.1).count();
        result.evenness = if expected > 0.0 {
            seen as f64 / expected
        } else {
            0.0
        };
        Some(result)
    }
}

/// The positions where a read shows another base than the genome, with the reads per base, by
/// genome and reference: the allele table at `prefix`, for the genomes of `species`.
type Alleles = HashMap<(String, String), Vec<Allele>>;

fn read_alleles(prefix: &str, species: &Species) -> Result<Alleles> {
    let alleles_path = format!("{prefix}.alleles.tsv.gz");
    let file =
        File::open(&alleles_path).with_context(|| format!("failed to open {alleles_path}"))?;
    let mut reader = BufReader::new(file);
    let mut alleles = Alleles::new();
    // A member per genome: decompressed and read in parallel, added in the file's order.
    let mut members = Vec::new();
    while let Some(member) = gzip_members::read_member(&mut reader)
        .with_context(|| format!("failed reading {alleles_path}"))?
    {
        members.push(member);
    }
    type Runs = Vec<((String, String), Vec<Allele>)>;
    let parts = members
        .par_iter()
        .map(|member| -> Result<Runs> {
            let text = gzip_members::inflate_member(member)
                .with_context(|| format!("failed reading {alleles_path}"))?;
            let text = std::str::from_utf8(&text)
                .with_context(|| format!("{alleles_path} holds bytes that are not text"))?;
            let mut runs: Runs = Vec::new();
            for line in text.lines() {
                let Some(((genome, reference), allele)) = allele_row(line, species, &alleles_path)?
                else {
                    continue;
                };
                match runs.last_mut() {
                    Some(((last_genome, last_reference), run))
                        if last_genome == genome && last_reference == reference =>
                    {
                        run.push(allele)
                    }
                    _ => runs.push(((genome.to_string(), reference.to_string()), vec![allele])),
                }
            }
            Ok(runs)
        })
        .collect::<Result<Vec<Runs>>>()?;
    for (key, run) in parts.into_iter().flatten() {
        alleles.entry(key).or_default().extend(run);
    }
    Ok(alleles)
}

/// A row of the allele table at `path`: its genome and reference and the allele, when the
/// genome is of one of `species`; `None` for a comment or a row of another species.
fn allele_row<'a>(
    line: &'a str,
    species: &Species,
    path: &str,
) -> Result<Option<((&'a str, &'a str), Allele)>> {
    if line.starts_with('#') {
        return Ok(None);
    }
    let malformed = || format!("malformed line in {path}: {line}");
    let mut fields = line.split('\t');
    let genome = fields.next().with_context(malformed)?;
    let taxid = fields
        .next()
        .and_then(|field| species.of(field))
        .with_context(malformed)?;
    if !species.taxa.contains(&taxid) {
        return Ok(None);
    }
    let reference = fields.next().with_context(malformed)?;
    let position = fields
        .next()
        .and_then(|field| field.parse::<u32>().ok())
        .with_context(malformed)?;
    let base = match fields.next() {
        Some("A") => 0,
        Some("C") => 1,
        Some("G") => 2,
        Some("T") => 3,
        _ => bail!(malformed()),
    };
    let mut counts = [0u32; 4];
    for (i, field) in fields.skip(1).take(4).enumerate() {
        counts[i] = field.parse::<u32>().ok().with_context(malformed)?;
    }
    Ok(Some(((genome, reference), (position, counts, base))))
}

/// The depth and allele tables at `prefix`, for the counted genomes of `species`; the two
/// tables are read at once.
fn read_tables(prefix: &str, species: &Species) -> Result<HashMap<String, Counted>> {
    let (counted, alleles) = rayon::join(
        || read_depth(prefix, species),
        || read_alleles(prefix, species),
    );
    let mut counted = counted?;
    for ((genome, reference), mut alleles) in alleles? {
        if let Some(contig) = counted
            .get_mut(&genome)
            .and_then(|genome| genome.contigs.get_mut(&reference))
        {
            alleles.sort_unstable_by_key(|allele| allele.0);
            contig.alleles = alleles;
        }
    }
    Ok(counted)
}

/// The depth table at `prefix` and the reads of the pileup table, for the counted genomes of
/// `species`.
fn read_depth(prefix: &str, species: &Species) -> Result<HashMap<String, Counted>> {
    let index_path = format!("{prefix}.depth.tsv");
    let file = File::open(&index_path).with_context(|| format!("failed to open {index_path}"))?;
    let mut entries = Vec::new();
    for line in BufReader::new(file).lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields = line.split('\t').collect::<Vec<_>>();
        if fields.len() < 5 {
            bail!("malformed line in {index_path}: {line}");
        }
        let malformed = || format!("malformed line in {index_path}: {line}");
        let number = |i: usize| -> Result<u64> { fields[i].parse::<u64>().with_context(malformed) };
        entries.push((
            fields[0].to_string(),
            species.of(fields[1]).with_context(malformed)?,
            fields[2].to_string(),
            number(3)?,
            number(4)?,
        ));
    }
    entries.sort_by_key(|entry| entry.4);
    let depth_path = format!("{prefix}.depth.u16.gz");
    let file = File::open(&depth_path).with_context(|| format!("failed to open {depth_path}"))?;
    let contigs = read_depth_members(
        BufReader::new(file),
        &depth_path,
        &index_path,
        &entries,
        species.taxa,
        gzip_members::MEMBER_TEXT_LIMIT,
    )?;
    let mut counted: HashMap<String, Counted> = HashMap::new();
    for (entry, values) in contigs {
        let (genome, taxid, reference, _, _) = std::mem::take(&mut entries[entry]);
        let genome = counted.entry(genome).or_insert_with(|| Counted {
            species: taxid,
            contigs: HashMap::new(),
            reads: 0,
            depth: 0,
        });
        genome.depth += values
            .iter()
            .map(|&value| u64::from(value & !NEAR_STOP))
            .sum::<u64>();
        genome.contigs.insert(
            reference,
            Contig {
                depth: values,
                alleles: Vec::new(),
            },
        );
    }
    let pileup_path = format!("{prefix}.pileup.tsv");
    if let Ok(file) = File::open(&pileup_path) {
        for line in BufReader::new(file).lines() {
            let line = line?;
            let mut fields = line.split('\t');
            let (Some(genome), Some(reads)) = (fields.next(), fields.nth(1)) else {
                continue;
            };
            if let (Some(genome), Ok(reads)) = (counted.get_mut(genome), reads.parse::<u64>()) {
                genome.reads = reads;
            }
        }
    }
    Ok(counted)
}

/// The species whose counted genomes are read, and the taxa of a label database, whose tables
/// write a species as its token.
struct Species<'a> {
    taxa: &'a HashSet<u32>,
    labels: Option<&'a LabelTaxa>,
}

impl Species<'_> {
    /// The species written as `key`.
    fn of(&self, key: &str) -> Option<u32> {
        taxid_of_key(key, self.labels)
    }
}

/// A reference of the depth index: its genome, species, reference, length and offset in the
/// track.
type DepthEntry = (String, u32, String, u64, u64);

/// The positions of the `entries` (in the track's order) of the genomes of `species`, by entry,
/// from the depth track: in the index's order, one gzip member per genome, or one per
/// `member_bytes` bytes of a larger genome. The members of genomes of other species are skipped
/// without decompressing them, the others decompressed in parallel.
fn read_depth_members(
    mut reader: BufReader<File>,
    depth_path: &str,
    index_path: &str,
    entries: &[DepthEntry],
    species: &HashSet<u32>,
    member_bytes: usize,
) -> Result<Vec<(usize, Vec<u16>)>> {
    // (the genome's first and last entry + 1, its positions, its members)
    let mut wanted = Vec::new();
    let mut first = 0;
    let mut offset = 0u64;
    while first < entries.len() {
        let genome = &entries[first].0;
        let mut last = first;
        let mut positions = 0u64;
        while last < entries.len() && entries[last].0 == *genome {
            if entries[last].4 != offset {
                bail!("the references of {index_path} do not follow one another in the track");
            }
            offset += entries[last].3;
            positions += entries[last].3;
            last += 1;
        }
        let keep = entries[first..last]
            .iter()
            .any(|entry| species.contains(&entry.1));
        let mut members = Vec::new();
        for _ in 0..(2 * positions).div_ceil(member_bytes as u64).max(1) {
            let header = gzip_members::read_member_header(&mut reader)
                .with_context(|| format!("failed reading {depth_path}"))?
                .with_context(|| format!("{depth_path} ends before genome {genome}"))?;
            if keep {
                members.push(
                    header
                        .read_rest(&mut reader)
                        .with_context(|| format!("{depth_path} ends early"))?,
                );
            } else {
                reader.seek_relative(header.rest() as i64)?;
            }
        }
        if keep {
            wanted.push((first, last, positions, members));
        }
        first = last;
    }
    if !entries.is_empty() && gzip_members::read_member_header(&mut reader)?.is_some() {
        bail!("{depth_path} holds more genomes than {index_path}");
    }
    let parts = wanted
        .into_par_iter()
        .map(|(first, last, positions, members)| {
            let mut bytes = Vec::with_capacity(2 * positions as usize);
            for member in &members {
                bytes.extend(
                    gzip_members::inflate_member(member)
                        .with_context(|| format!("failed reading {depth_path}"))?,
                );
            }
            if bytes.len() as u64 != 2 * positions {
                bail!(
                    "{depth_path} holds {} positions of genome {}, {index_path} {positions}",
                    bytes.len() / 2,
                    entries[first].0
                );
            }
            let mut at = 0;
            let mut contigs = Vec::new();
            for (entry, (_, taxid, _, length, _)) in
                entries.iter().enumerate().take(last).skip(first)
            {
                let end = at + 2 * *length as usize;
                if species.contains(taxid) {
                    contigs.push((entry, depth_values(&bytes[at..end])));
                }
                at = end;
            }
            Ok(contigs)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(parts.into_iter().flatten().collect())
}

/// Depth-track entries from their little-endian bytes.
fn depth_values(bytes: &[u8]) -> Vec<u16> {
    bytes
        .chunks_exact(2)
        .map(|pair| u16::from_le_bytes([pair[0], pair[1]]))
        .collect()
}

/// The mean depth of each window of [`DEPTH_WINDOW`] bases (the last may be shorter).
fn window_means(depth: &[u16]) -> Vec<f64> {
    depth
        .chunks(DEPTH_WINDOW as usize)
        .map(|window| {
            window
                .iter()
                .map(|&value| f64::from(value & !NEAR_STOP))
                .sum::<f64>()
                / window.len() as f64
        })
        .collect()
}

/// The median of the values above zero (0 when there are none).
fn median_above_zero(values: impl Iterator<Item = f64>) -> f64 {
    let mut values = values.filter(|&value| value > 0.0).collect::<Vec<_>>();
    if values.is_empty() {
        return 0.0;
    }
    values.sort_by(f64::total_cmp);
    let middle = values.len() / 2;
    if values.len() % 2 == 1 {
        values[middle]
    } else {
        (values[middle - 1] + values[middle]) / 2.0
    }
}

/// The chance that, of `n` reads each showing the candidate's base with chance `q`, at least
/// one shows each base.
fn both_seen(n: u32, q: f64) -> f64 {
    let n = n as i32;
    1.0 - (1.0 - q).powi(n) - q.powi(n)
}

/// The log likelihood of `k` of `n` reads showing a base each read shows with chance `q`,
/// without the binomial coefficient (the same under every type, it cancels).
fn log_likelihood(k: f64, n: f64, q: f64) -> f64 {
    let q = q.clamp(1e-12, 1.0 - 1e-12);
    k * q.ln() + (n - k) * (-q).ln_1p()
}

struct Fit {
    gain: f64,
    share: f64,
    /// First genome's base, candidate's base, the candidate's at `share`, at `1 - share`.
    weights: [f64; 4],
}

/// The fits of one strain and two strains to the bases (`(_, reads showing the candidate's
/// base, reads showing either base)`) at error rate `error`; the share of two strains is the
/// best of [`shares`].
fn fit(sites: &[((u32, u32), u32, u32)], error: f64) -> Fit {
    let mut distinct: HashMap<(u32, u32), f64> = HashMap::new();
    for &(_, k, n) in sites {
        *distinct.entry((k, n)).or_default() += 1.0;
    }
    let mut distinct = distinct.into_iter().collect::<Vec<_>>();
    distinct.sort_by_key(|&(pair, _)| pair);
    let counts = distinct.iter().map(|d| d.1).collect::<Vec<_>>();
    let row = |q: f64| {
        distinct
            .iter()
            .map(|&((k, n), _)| log_likelihood(f64::from(k), f64::from(n), q))
            .collect::<Vec<_>>()
    };
    let (first, candidate) = (row(error), row(1.0 - error));
    let (one, _) = mixture(&[&first, &candidate], &counts);
    let fits = shares()
        .into_par_iter()
        .map(|share| {
            let q = share * (1.0 - error) + (1.0 - share) * error;
            let (low, high) = (row(q), row(1.0 - q));
            let (two, weights) = mixture(&[&first, &candidate, &low, &high], &counts);
            (two, share, [weights[0], weights[1], weights[2], weights[3]])
        })
        .collect::<Vec<_>>();
    // The first best in the grid's order.
    let mut best = (f64::NEG_INFINITY, 0.0, [0.0; 4]);
    for fit in fits {
        if fit.0 > best.0 {
            best = fit;
        }
    }
    Fit {
        gain: (best.0 - one).max(0.0),
        share: best.1,
        weights: best.2,
    }
}

/// The weights of the types (`types[t][row]`: a row's log likelihood under type `t`, the
/// row standing for `counts[row]` bases) by EM, and the log likelihood they reach.
fn mixture(types: &[&Vec<f64>], counts: &[f64]) -> (f64, Vec<f64>) {
    let t = types.len();
    let total: f64 = counts.iter().sum();
    let mut weights = vec![1.0 / t as f64; t];
    let mut terms = vec![0.0; t];
    for _ in 0..EM_ROUNDS {
        let logs = weights
            .iter()
            .map(|w| w.max(1e-300).ln())
            .collect::<Vec<_>>();
        let mut next = vec![0.0; t];
        for (row, &count) in counts.iter().enumerate() {
            let mut top = f64::NEG_INFINITY;
            for j in 0..t {
                terms[j] = types[j][row] + logs[j];
                top = top.max(terms[j]);
            }
            let mut sum = 0.0;
            for term in terms.iter_mut() {
                *term = (*term - top).exp();
                sum += *term;
            }
            for j in 0..t {
                next[j] += count * terms[j] / sum;
            }
        }
        let mut change: f64 = 0.0;
        for j in 0..t {
            next[j] /= total;
            change = change.max((next[j] - weights[j]).abs());
        }
        weights = next;
        if change < 1e-8 {
            break;
        }
    }
    let logs = weights
        .iter()
        .map(|w| w.max(1e-300).ln())
        .collect::<Vec<_>>();
    let mut likelihood = 0.0;
    for (row, &count) in counts.iter().enumerate() {
        let top = (0..t)
            .map(|j| types[j][row] + logs[j])
            .fold(f64::NEG_INFINITY, f64::max);
        let sum: f64 = (0..t).map(|j| (types[j][row] + logs[j] - top).exp()).sum();
        likelihood += count * (top + sum.ln());
    }
    (likelihood, weights)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    /// A genome of the tables: name, species, references with their depth entries, and its rows of
    /// the allele table.
    type TableGenome<'a> = (&'a str, u32, Vec<(&'a str, Vec<u16>)>, &'a str);

    /// Write the depth and allele tables of `genomes` at `prefix`, in members per genome as the
    /// mapper writes them.
    fn write_tables(prefix: &str, genomes: &[TableGenome]) {
        let header = "#metax_alleles\n#genome\tspecies_taxid\treference\tposition\tgenome_base\tdepth\tA\tC\tG\tT\tnear_stop\n";
        let mut index = String::from("#genome\tspecies_taxid\treference\tlength\toffset\n");
        let mut offset = 0;
        let (mut alleles, mut depth) = (Vec::new(), Vec::new());
        alleles.extend(gzip_members::member(header.as_bytes()).unwrap());
        for (name, species, contigs, rows) in genomes {
            let mut bytes = Vec::new();
            for (reference, values) in contigs {
                index += &format!(
                    "{name}\t{species}\t{reference}\t{}\t{offset}\n",
                    values.len()
                );
                offset += values.len();
                bytes.extend(values.iter().flat_map(|value| value.to_le_bytes()));
            }
            depth.extend(gzip_members::member(&bytes).unwrap());
            if !rows.is_empty() {
                alleles.extend(gzip_members::member(rows.as_bytes()).unwrap());
            }
        }
        std::fs::write(format!("{prefix}.alleles.tsv.gz"), alleles).unwrap();
        std::fs::write(format!("{prefix}.depth.u16.gz"), depth).unwrap();
        std::fs::write(format!("{prefix}.depth.tsv"), index).unwrap();
        std::fs::write(format!("{prefix}.pileup.tsv"), "GCF_1\t1\t7\nGCF_2\t2\t9\n").unwrap();
    }

    /// Genome -> (species, reads, depth, reference -> (depth entries, alleles)).
    type ReadTables = BTreeMap<String, (u32, u64, u64, BTreeMap<String, (Vec<u16>, Vec<Allele>)>)>;

    fn read(prefix: &str, species: &[u32]) -> Result<ReadTables> {
        let species: HashSet<u32> = species.iter().copied().collect();
        let species = Species {
            taxa: &species,
            labels: None,
        };
        Ok(read_tables(prefix, &species)?
            .into_iter()
            .map(|(genome, counted)| {
                let contigs = counted
                    .contigs
                    .into_iter()
                    .map(|(reference, contig)| (reference, (contig.depth, contig.alleles)))
                    .collect();
                (
                    genome,
                    (counted.species, counted.reads, counted.depth, contigs),
                )
            })
            .collect())
    }

    #[test]
    fn the_tables_are_read_by_genome_and_reference() {
        let directory = tempfile::tempdir().unwrap();
        let prefix = |name: &str| directory.path().join(name).display().to_string();
        let genomes: Vec<TableGenome> = vec![
            (
                "GCF_1",
                1,
                vec![
                    ("c1", vec![0, 3, NEAR_STOP | 2, 0, 5]),
                    ("c2", vec![1, 1, 0]),
                ],
                "GCF_1\t1\tc2\t1\tA\t1\t0\t1\t0\t0\t0\n\
                 GCF_1\t1\tc1\t4\tC\t5\t2\t3\t0\t0\t0\n\
                 GCF_1\t1\tc1\t1\tG\t3\t1\t0\t2\t0\t0\n",
            ),
            (
                "GCF_2",
                2,
                vec![("c3", vec![9, 9, 9, 9])],
                "GCF_2\t2\tc3\t0\tT\t9\t1\t0\t0\t8\t0\n",
            ),
            ("GCF_3", 1, vec![("c4", vec![0, 0])], ""),
        ];
        write_tables(&prefix("members"), &genomes);
        assert!(read(&prefix("members"), &[3]).unwrap().is_empty());
        assert_eq!(
            read(&prefix("members"), &[1, 2])
                .unwrap()
                .keys()
                .collect::<Vec<_>>(),
            ["GCF_1", "GCF_2", "GCF_3"]
        );
        let tables = read(&prefix("members"), &[1]).unwrap();
        assert_eq!(tables.keys().collect::<Vec<_>>(), ["GCF_1", "GCF_3"]);
        let (species, reads, depth, contigs) = &tables["GCF_1"];
        assert_eq!((*species, *reads, *depth), (1, 7, 12));
        assert_eq!(contigs["c1"].0, vec![0, 3, NEAR_STOP | 2, 0, 5]);
        assert_eq!(
            contigs["c1"].1,
            vec![(1, [1, 0, 2, 0], 2), (4, [2, 3, 0, 0], 1)]
        );
        assert_eq!(contigs["c2"], (vec![1, 1, 0], vec![(1, [0, 1, 0, 0], 0)]));
        // Members that do not follow the index are an error: GCF_2's member in GCF_1's place.
        let bad = prefix("bad");
        write_tables(&bad, &genomes);
        let track = std::fs::read(format!("{bad}.depth.u16.gz")).unwrap();
        let mut reader = &track[..];
        let mut members: Vec<Vec<u8>> =
            std::iter::from_fn(|| gzip_members::read_member(&mut reader).unwrap()).collect();
        assert_eq!(members.len(), 3);
        members.swap(0, 1);
        std::fs::write(format!("{bad}.depth.u16.gz"), members.concat()).unwrap();
        let message = format!("{:#}", read(&bad, &[1]).unwrap_err());
        assert!(message.contains("positions of genome GCF_1"), "{message}");
        // A genome missing from the track is an error.
        std::fs::write(format!("{bad}.depth.u16.gz"), members[..2].concat()).unwrap();
        let message = format!("{:#}", read(&bad, &[1]).unwrap_err());
        assert!(message.contains("ends before genome GCF_3"), "{message}");
    }

    /// Bases of one window each: `k` of `n` reads show the candidate's base.
    fn sites(pairs: &[(u32, u32)]) -> Vec<((u32, u32), u32, u32)> {
        pairs
            .iter()
            .enumerate()
            .map(|(i, &(k, n))| ((0, i as u32), k, n))
            .collect()
    }

    #[test]
    fn one_strain_that_is_a_mosaic_gains_nothing_from_a_second() {
        // Half the bases show the first genome's base, half the candidate's, all reads alike.
        let pairs = (0..400)
            .map(|i| if i % 2 == 0 { (0, 20) } else { (20, 20) })
            .collect::<Vec<_>>();
        let fit = fit(&sites(&pairs), 0.001);
        assert!(fit.gain < 1.0, "gain {}", fit.gain);
        assert!(fit.weights[2] + fit.weights[3] < 0.01);
    }

    #[test]
    fn two_strains_show_both_bases_at_one_share() {
        // Every base shows the candidate's base in a fifth of the reads.
        let pairs = (0..400).map(|_| (4, 20)).collect::<Vec<_>>();
        let fit = fit(&sites(&pairs), 0.001);
        assert!(fit.gain > 500.0, "gain {}", fit.gain);
        assert!((fit.share - 0.2).abs() < 0.03, "share {}", fit.share);
        assert!(fit.weights[2] + fit.weights[3] > 0.9);
    }

    #[test]
    fn the_median_leaves_out_empty_windows() {
        assert_eq!(median_above_zero([0.0, 1.0, 3.0, 0.0].into_iter()), 2.0);
        assert_eq!(median_above_zero([0.0, 5.0].into_iter()), 5.0);
        assert_eq!(median_above_zero([0.0].into_iter()), 0.0);
        assert_eq!(window_means(&[2, 4, NEAR_STOP | 6]).len(), 1);
        assert_eq!(window_means(&[2, 4, NEAR_STOP | 6])[0], 4.0);
    }

    #[test]
    fn a_genome_larger_than_a_member_is_read_from_its_members_in_turn() {
        // Members of at most 4 bytes (2 positions): the first genome takes 3 members over two
        // references, the second 1, the third 2.
        let genomes: [(&str, u32, Vec<Vec<u16>>); 3] = [
            ("GCF_1", 562, vec![vec![1, 2, 3], vec![4, 5]]),
            ("GCF_2", 1280, vec![vec![6]]),
            ("GCF_3", 562, vec![vec![7, 8, 9, 10]]),
        ];
        let (mut entries, mut track, mut offset) = (Vec::new(), Vec::new(), 0u64);
        for (genome, species, contigs) in &genomes {
            let mut bytes = gzip_members::ZeroRunText::default();
            for (i, values) in contigs.iter().enumerate() {
                entries.push((
                    genome.to_string(),
                    *species,
                    format!("{genome}_{i}"),
                    values.len() as u64,
                    offset,
                ));
                offset += values.len() as u64;
                for value in values {
                    bytes.extend_from_slice(&value.to_le_bytes());
                }
            }
            track.extend(bytes.into_members(4).unwrap());
        }
        let file = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(file.path(), &track).unwrap();
        let read = |species: &[u32]| {
            let species: HashSet<u32> = species.iter().copied().collect();
            let reader = BufReader::new(File::open(file.path()).unwrap());
            let mut contigs =
                read_depth_members(reader, "track", "index", &entries, &species, 4).unwrap();
            contigs.sort();
            contigs
        };
        assert_eq!(
            read(&[562]),
            [(0, vec![1, 2, 3]), (1, vec![4, 5]), (3, vec![7, 8, 9, 10])]
        );
        assert_eq!(read(&[1280]), [(2, vec![6])]);
        // Read with one member per genome, the track holds more members than genomes.
        let reader = BufReader::new(File::open(file.path()).unwrap());
        let all: HashSet<u32> = [562, 1280].into_iter().collect();
        assert!(read_depth_members(reader, "track", "index", &entries, &all, 1 << 30).is_err());
    }
}
