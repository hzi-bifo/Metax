//! Base counts of short reads on up to three genomes per species, for profiling strains
//! (`--strain`).
//!
//! The mapper places every short read of a species without gaps on each of the species' counted
//! genomes ([`metam::mapper::RuntimeIndex::set_pileup_references`]). Here the counted genomes of
//! each species are chosen, the reads' stretches and differing bases are added up position by
//! position, and the positions are summarised per genome as a table of
//! `(depth, reads off the commonest base, whether the commonest base differs from the genome,
//! whether the position lies near a read stop)` with the number of positions of each kind, from
//! which the profiler takes the consensus ANI. The same pass writes every counted position's own
//! counts to the allele table and the depth track ([`AlleleWriter`]).

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::Arc;

use anyhow::{Context, Result};
use metam::io::Record;
use metam::mapper::{
    best_seeded_references, MapParams, PileupBuffer, RuntimeIndex, NOT_COUNTED, PILEUP_NO_BASE,
};
use rayon::prelude::*;

use crate::db::DatabaseMetadata;
use crate::mapper::gzip_members;

/// The first line of a pileup table.
pub const PILEUP_TABLE_HEADER: &str = "#metax_pileup\tversion=2";
/// The column names of a pileup table.
pub const PILEUP_TABLE_COLUMNS: &str =
    "#genome\tspecies_taxid\tsampled_reads\tlength\tdepth\toff_consensus\tconsensus_differs\tnear_stop\tpositions";

/// Positions on a stretch's side of a stop that lie near it: past an insertion or deletion a
/// read is compared out of frame for a median of 5 positions before the mismatch run that stops
/// it, more than 30 in 3% of cases and more than 50 in 0.4% (random sequence).
const STOP_INSIDE: u32 = 50;
/// Positions beyond a stop that lie near it.
const STOP_OUTSIDE: u32 = 10;
/// A left stop at most this far before a right stop is taken as the other side of the same
/// indel, and every position between them lies near a stop.
const STOP_PAIR_SPAN: u32 = 150;
/// Reads that must stop at one position, on one side, for it to mark positions: every read that
/// enters an indel from one side stops at the same position (where the out-of-frame mismatch
/// run begins), while adapter read-through and error bursts at read ends stop reads anywhere,
/// so that single stops would mark much of a genome.
const MIN_STOP_READS: usize = 2;

/// A genome is counted only when at least this many sampled reads seed it best: below that its
/// species lies far under one read deep and the consensus would rest on a few positions.
const MIN_SAMPLED_READS: u64 = 3;

/// How many genomes of a species are counted at most: the genome the profile reports for a
/// species is not always the one that seeds most sampled reads, and its consensus ANI is known
/// only when it is counted.
const COUNTED_PER_SPECIES: usize = 3;

/// Bases before a read stop in which a counted stretch is cut back to its first mismatch, as near
/// a stop in the table ([`metam::mapper::RuntimeIndex::set_pileup_stop_trim`]).
pub const STOP_TRIM: u32 = STOP_INSIDE;

/// Lowest base quality (Phred) a read base needs to be counted
/// ([`metam::mapper::RuntimeIndex::set_pileup_min_base_quality`]): a sequencing error often
/// shows a second base at a lower quality than the genome's base.
pub const MIN_BASE_QUALITY: u8 = 20;

/// The first line of an allele table.
pub const ALLELE_TABLE_HEADER: &str = "#metax_alleles\tversion=1";
/// The columns of an allele table: one row per position of a counted genome where at least one
/// read shows another of A, C, G and T than the genome; `position` counts from 0 on the
/// reference, `depth` is the reads with A, C, G or T there.
pub const ALLELE_TABLE_COLUMNS: &str =
    "#genome\tspecies_taxid\treference\tposition\tgenome_base\tdepth\tA\tC\tG\tT\tnear_stop";
/// The columns of a depth track's index: where each reference's positions start in the track.
pub const DEPTH_INDEX_COLUMNS: &str = "#genome\tspecies_taxid\treference\tlength\toffset";
/// The bit of a depth-track entry that marks a position near a read stop.
pub const DEPTH_NEAR_STOP: u16 = 1 << 15;

/// One position of the depth track: the reads with A, C, G or T there (at most 32767), with
/// [`DEPTH_NEAR_STOP`] set near a read stop; 0 where the genome has no base.
fn depth_entry(read: u16, near_stop: bool) -> u16 {
    read.min(DEPTH_NEAR_STOP - 1) | if near_stop { DEPTH_NEAR_STOP } else { 0 }
}

/// Positions of a reference looked at together when the base counts are summarised
/// ([`PileupCounts::genome_tables`]): a block that no read reached is passed over.
const POSITION_BLOCK: usize = 64;

/// Positions of a page of depth counts ([`DepthPages`]). Reads reach a small, scattered part of
/// the counted genomes: a page is made where a read lands, and every page of a reached reference
/// has an entry; pages this size hold both in the least memory.
const DEPTH_PAGE: usize = 512;

/// Counted genomes summarised at a time ([`PileupCounts::write_table`]): their tables are built in
/// parallel and written in order.
const GENOMES_PER_BATCH: usize = 256;

/// Writes the counts of every position of the counted genomes, beside the pileup table:
/// `<prefix>.alleles.tsv.gz` ([`ALLELE_TABLE_COLUMNS`]) for the positions where a read shows
/// another base than the genome, and for all positions the depth track `<prefix>.depth.u16.gz`
/// (one little-endian `depth_entry` per position, the references one after another) with its
/// index `<prefix>.depth.tsv` ([`DEPTH_INDEX_COLUMNS`]). A further strain shows as a second base
/// at the same positions all along the genome. Each genome's rows are built and compressed apart
/// (`AlleleRows`) and written here in order, as gzip members that name their length
/// ([`gzip_members`]): in the allele table, the header and each genome with rows; in the depth
/// track, one member per genome, in the order of the index, so that a reader finds a genome's
/// positions without decompressing the others. A member holds at most
/// [`gzip_members::MEMBER_TEXT_LIMIT`] bytes of text: a larger genome's depth takes one member per
/// that many bytes, its allele rows members of whole lines. The depth's long runs of zeros, most of
/// the track, are not compressed but copied ([`gzip_members::ZeroRunText`]). Any gzip reader reads
/// either file as one text.
pub struct AlleleWriter {
    alleles: BufWriter<File>,
    depth: BufWriter<File>,
    index: BufWriter<File>,
    offset: u64,
    genomes: usize,
}

impl AlleleWriter {
    pub fn create(prefix: &str) -> Result<Self> {
        let create = |path: String| -> Result<BufWriter<File>> {
            Ok(BufWriter::new(
                File::create(&path).with_context(|| format!("failed to create {path}"))?,
            ))
        };
        let mut alleles = create(format!("{prefix}.alleles.tsv.gz"))?;
        alleles.write_all(&gzip_members::member(
            format!("{ALLELE_TABLE_HEADER}\n{ALLELE_TABLE_COLUMNS}\n").as_bytes(),
        )?)?;
        let depth = create(format!("{prefix}.depth.u16.gz"))?;
        let mut index = create(format!("{prefix}.depth.tsv"))?;
        writeln!(index, "{DEPTH_INDEX_COLUMNS}")?;
        Ok(Self {
            alleles,
            depth,
            index,
            offset: 0,
            genomes: 0,
        })
    }

    /// Write a counted genome's rows: its references follow one another in the track.
    fn genome(&mut self, genome: &CountedGenome, rows: &AlleleParts) -> Result<()> {
        for (reference, length) in &rows.references {
            writeln!(
                self.index,
                "{}\t{}\t{reference}\t{length}\t{}",
                genome.name, genome.species, self.offset
            )?;
            self.offset += *length as u64;
        }
        if let Some(alleles) = &rows.alleles {
            self.alleles.write_all(alleles)?;
        }
        self.depth.write_all(&rows.depth)?;
        self.genomes += 1;
        Ok(())
    }

    pub fn finish(mut self) -> Result<u64> {
        if self.genomes == 0 {
            // An empty member, so that the track is still a gzip file.
            self.depth.write_all(&gzip_members::member(&[])?)?;
        }
        for mut file in [self.alleles, self.depth, self.index] {
            file.flush()?;
            file.into_inner().map_err(|error| error.into_error())?;
        }
        Ok(self.offset)
    }
}

/// One counted genome's rows of the allele table and positions of the depth track, built apart
/// from the other genomes' ([`AlleleWriter`]).
#[derive(Default)]
struct AlleleRows {
    alleles: Vec<u8>,
    depth: gzip_members::ZeroRunText,
    /// The genome's references and their lengths, in order.
    references: Vec<(String, usize)>,
}

/// [`AlleleRows`] compressed, one gzip member each: the allele rows (none when the genome has
/// none) and the depth track's positions.
struct AlleleParts {
    alleles: Option<Vec<u8>>,
    depth: Vec<u8>,
    references: Vec<(String, usize)>,
}

impl AlleleRows {
    /// Start a reference of the genome: its positions follow in order.
    fn reference(&mut self, reference: &str, length: usize) {
        self.references.push((reference.to_string(), length));
    }

    /// `positions` positions without reads, read bases or read stops near: their depth entries are
    /// 0, as where the genome has no base.
    fn unread(&mut self, positions: usize) {
        self.depth.zeros(2 * positions);
    }

    /// A position where the genome has no base: its depth entry is 0.
    fn no_base(&mut self) {
        self.depth.zeros(2);
    }

    /// A position with the genome's base `base` and the reads' `counts` of A, C, G and T.
    fn position(
        &mut self,
        genome: &CountedGenome,
        reference: &str,
        position: usize,
        base: u8,
        counts: &[u16],
        near_stop: bool,
    ) -> Result<()> {
        let read = counts[..4]
            .iter()
            .fold(0u16, |sum, &n| sum.saturating_add(n));
        self.depth
            .extend_from_slice(&depth_entry(read, near_stop).to_le_bytes());
        if read > counts[base as usize] {
            writeln!(
                self.alleles,
                "{}\t{}\t{reference}\t{position}\t{}\t{read}\t{}\t{}\t{}\t{}\t{}",
                genome.name,
                genome.species,
                char::from(b"ACGT"[base as usize]),
                counts[0],
                counts[1],
                counts[2],
                counts[3],
                u8::from(near_stop)
            )?;
        }
        Ok(())
    }

    fn deflate(self) -> Result<AlleleParts> {
        self.deflate_in(gzip_members::MEMBER_TEXT_LIMIT)
    }

    /// [`Self::deflate`] with members of at most `limit` bytes of text (an even number, so that
    /// the depth is cut at whole positions; the allele rows are cut at line ends).
    fn deflate_in(self, limit: usize) -> Result<AlleleParts> {
        debug_assert_eq!(limit % 2, 0);
        Ok(AlleleParts {
            alleles: (!self.alleles.is_empty())
                .then(|| gzip_members::line_members(&self.alleles, limit))
                .transpose()?,
            depth: self.depth.into_members(limit)?,
            references: self.references,
        })
    }
}

/// What one counted genome adds to the pileup table and, when they are built, to the allele table
/// and the depth track ([`PileupCounts::write_table`]).
struct GenomeTables {
    pileup: Vec<u8>,
    read_twice: u64,
    alleles: Option<AlleleParts>,
}

/// The genomes of each species whose bases are counted.
#[derive(Debug)]
pub struct CountedGenomes {
    /// Per reference: the counted genome it belongs to, or [`NOT_COUNTED`].
    pub references: Vec<u32>,
    /// The counted genomes.
    genomes: Vec<CountedGenome>,
}

#[derive(Debug)]
struct CountedGenome {
    name: Arc<str>,
    /// Its species as the tables write it.
    species: Box<str>,
    sampled_reads: u64,
    /// Its references, in index order.
    references: Vec<u32>,
}

impl CountedGenomes {
    pub fn len(&self) -> usize {
        self.genomes.len()
    }

    pub fn is_empty(&self) -> bool {
        self.genomes.is_empty()
    }

    /// Total bases of the counted genomes.
    pub fn bases(&self, index: &RuntimeIndex) -> u64 {
        self.genomes
            .iter()
            .flat_map(|genome| genome.references.iter())
            .map(|&reference| index.reference(reference).len() as u64)
            .sum()
    }
}

/// The counted genomes of each species: of the genomes that seed at least `MIN_SAMPLED_READS`
/// sampled reads best, the `COUNTED_PER_SPECIES` that do so on most sampled reads (ties: the
/// first in the index). A sampled read counts once for each genome among its best-seeded
/// candidates. `species_of_reference` gives the profile taxon of every reference.
pub fn choose_counted_genomes(
    sample: &[Record],
    index: &RuntimeIndex,
    params: MapParams,
    database: &DatabaseMetadata,
    species_of_reference: &[u32],
    pool: &rayon::ThreadPool,
) -> CountedGenomes {
    let mut genome_of_reference = Vec::with_capacity(database.references.len());
    let mut names: Vec<Arc<str>> = Vec::new();
    let mut ids: HashMap<&str, u32> = HashMap::new();
    for reference in &database.references {
        let next = names.len() as u32;
        let id = *ids.entry(&*reference.genome).or_insert(next);
        if id == next {
            names.push(Arc::clone(&reference.genome));
        }
        genome_of_reference.push(id);
    }
    let best_of: Vec<Vec<u32>> = pool.install(|| {
        sample
            .par_iter()
            .map_init(Vec::new, |references, record| {
                best_seeded_references(&record.seq, index, params, references);
                let mut genomes: Vec<u32> = references
                    .iter()
                    .map(|&reference| genome_of_reference[reference as usize])
                    .collect();
                genomes.sort_unstable();
                genomes.dedup();
                genomes
            })
            .collect()
    });
    let mut counts = vec![0u64; names.len()];
    for genomes in &best_of {
        for &genome in genomes {
            counts[genome as usize] += 1;
        }
    }
    let mut species_of_genome = vec![u32::MAX; names.len()];
    for (reference, &genome) in genome_of_reference.iter().enumerate() {
        species_of_genome[genome as usize] = species_of_reference[reference];
    }
    // The most-sampled genomes of each species; the lower genome id wins a tie.
    let mut by_species: HashMap<u32, Vec<u32>> = HashMap::new();
    for (genome, &count) in counts.iter().enumerate() {
        if count >= MIN_SAMPLED_READS {
            by_species
                .entry(species_of_genome[genome])
                .or_default()
                .push(genome as u32);
        }
    }
    let keep = COUNTED_PER_SPECIES;
    let mut chosen: Vec<u32> = by_species
        .into_values()
        .flat_map(|mut genomes| {
            genomes.sort_by_key(|&genome| (std::cmp::Reverse(counts[genome as usize]), genome));
            genomes.truncate(keep);
            genomes
        })
        .collect();
    chosen.sort_unstable();
    let mut slot_of_genome = vec![NOT_COUNTED; names.len()];
    let mut genomes: Vec<CountedGenome> = chosen
        .iter()
        .enumerate()
        .map(|(slot, &genome)| {
            slot_of_genome[genome as usize] = slot as u32;
            CountedGenome {
                name: Arc::clone(&names[genome as usize]),
                species: database
                    .taxon_key(species_of_genome[genome as usize])
                    .to_string()
                    .into(),
                sampled_reads: counts[genome as usize],
                references: Vec::new(),
            }
        })
        .collect();
    let mut references = Vec::with_capacity(genome_of_reference.len());
    for (reference, &genome) in genome_of_reference.iter().enumerate() {
        let slot = slot_of_genome[genome as usize];
        if slot != NOT_COUNTED {
            genomes[slot as usize].references.push(reference as u32);
        }
        references.push(slot);
    }
    CountedGenomes {
        references,
        genomes,
    }
}

/// The distinct stops among `sorted` (sorted keys) that at least `min_reads` reads share.
fn shared_stops(sorted: &[u64], min_reads: usize) -> Vec<u64> {
    sorted
        .chunk_by(|a, b| a == b)
        .filter(|reads| reads.len() >= min_reads)
        .map(|reads| reads[0])
        .collect()
}

/// The positions of a reference of `length` positions that lie near one of `stops`
/// (`(position, right)`, sorted), as sorted, disjoint runs `[start, end)`: within
/// [`STOP_INSIDE`] positions on the stretch's side of a stop or [`STOP_OUTSIDE`] beyond it, or
/// between a right stop and the nearest left stop at most [`STOP_PAIR_SPAN`] before it (the two
/// sides of one indel), with [`STOP_OUTSIDE`] around.
fn near_stops(stops: &[(u32, bool)], length: usize) -> Vec<(usize, usize)> {
    let mut near = Vec::new();
    let mut mark = |from: u32, to: u32| {
        let (from, to) = (from as usize, (to as usize).min(length));
        if from < to {
            near.push((from, to));
        }
    };
    let lefts: Vec<u32> = stops
        .iter()
        .filter(|&&(_, right)| !right)
        .map(|&(position, _)| position)
        .collect();
    for &(position, right) in stops {
        if right {
            mark(
                position.saturating_sub(STOP_INSIDE),
                position.saturating_add(STOP_OUTSIDE),
            );
            let before = lefts.partition_point(|&left| left < position);
            if let Some(&left) = before
                .checked_sub(1)
                .and_then(|i| lefts.get(i))
                .filter(|&&left| position - left <= STOP_PAIR_SPAN)
            {
                mark(
                    left.saturating_sub(STOP_OUTSIDE),
                    position.saturating_add(STOP_OUTSIDE),
                );
            }
        } else {
            mark(
                position.saturating_sub(STOP_OUTSIDE),
                position.saturating_add(STOP_INSIDE),
            );
        }
    }
    near.sort_unstable();
    let mut runs: Vec<(usize, usize)> = Vec::with_capacity(near.len());
    for (from, to) in near {
        match runs.last_mut() {
            Some(run) if from <= run.1 => run.1 = run.1.max(to),
            _ => runs.push((from, to)),
        }
    }
    runs
}

/// Sorted, disjoint runs of positions `[start, end)`, asked about at increasing positions.
struct Runs<'a> {
    runs: &'a [(usize, usize)],
    at: usize,
}

impl<'a> Runs<'a> {
    fn new(runs: &'a [(usize, usize)]) -> Self {
        Self { runs, at: 0 }
    }

    /// The first position at or after `position` in a run.
    fn next_from(&mut self, position: usize) -> Option<usize> {
        while self.runs.get(self.at).is_some_and(|run| run.1 <= position) {
            self.at += 1;
        }
        self.runs.get(self.at).map(|run| run.0.max(position))
    }

    /// Whether a run holds a position of `[start, end)`.
    fn any(&mut self, start: usize, end: usize) -> bool {
        self.next_from(start).is_some_and(|position| position < end)
    }

    fn contains(&mut self, position: usize) -> bool {
        self.next_from(position) == Some(position)
    }
}

/// Reads over each position of a counted reference, in pages of [`DEPTH_PAGE`] positions made
/// when a read first reaches them.
struct DepthPages(Vec<Option<Box<[u16; DEPTH_PAGE]>>>);

impl DepthPages {
    fn new(length: usize) -> Self {
        Self(vec![None; length.div_ceil(DEPTH_PAGE)])
    }

    /// A read over the positions `[start, end)`.
    fn add(&mut self, start: usize, end: usize) {
        let mut position = start;
        while position < end {
            let (page, from) = (position / DEPTH_PAGE, position % DEPTH_PAGE);
            let to = (end - page * DEPTH_PAGE).min(DEPTH_PAGE);
            let reads = self.0[page].get_or_insert_with(|| Box::new([0; DEPTH_PAGE]));
            for reads in &mut reads[from..to] {
                *reads = reads.saturating_add(1);
            }
            position = page * DEPTH_PAGE + to;
        }
    }

    /// The reads over `position`.
    fn at(&self, position: usize) -> u16 {
        self.0[position / DEPTH_PAGE]
            .as_ref()
            .map_or(0, |page| page[position % DEPTH_PAGE])
    }

    /// Whether a read reached a position of `[start, end)`.
    fn any(&self, start: usize, end: usize) -> bool {
        let mut position = start;
        while position < end {
            let (page, from) = (position / DEPTH_PAGE, position % DEPTH_PAGE);
            let to = (end - page * DEPTH_PAGE).min(DEPTH_PAGE);
            if self.0[page]
                .as_ref()
                .is_some_and(|reads| reads[from..to].iter().fold(0, |any, &reads| any | reads) != 0)
            {
                return true;
            }
            position = page * DEPTH_PAGE + to;
        }
        false
    }

    /// The positions of the pages that reads reached, as runs `[start, end)` within a reference of
    /// `length` positions.
    fn read_runs(&self, length: usize) -> Vec<(usize, usize)> {
        let mut runs: Vec<(usize, usize)> = Vec::new();
        for (page, reads) in self.0.iter().enumerate() {
            if reads.is_some() {
                let (start, end) = (page * DEPTH_PAGE, ((page + 1) * DEPTH_PAGE).min(length));
                match runs.last_mut() {
                    Some(run) if run.1 == start => run.1 = end,
                    _ => runs.push((start, end)),
                }
            }
        }
        runs
    }
}

/// The position of a read base that differs from the genome (a key of
/// [`PileupCounts::differences`]).
fn difference_position(key: u64) -> usize {
    ((key >> 3) & 0xFFFF_FFFF) as usize
}

/// The overlap of a pair's mates counted once: a stretch of the second mate (from `second_from`
/// on) that overlaps a first-mate stretch on the same reference keeps only its longer side
/// outside it, with its differences there. Two mates read one fragment, so a position they share is one
/// observation of the strain's base, not two. The stops of both mates are kept.
///
/// At a shared position the first mate carries the pair's base (`pair_bases`): where the mates
/// read different bases one of them is wrong, and the position is not read. The two mates are
/// read on opposite strands, so an error tied to one strand, which can look like a minor strain's
/// base, shows on one mate alone.
pub fn without_mate_overlap(buffer: PileupBuffer, second_from: usize) -> PileupBuffer {
    if second_from == 0 || second_from >= buffer.stretches.len() {
        return buffer;
    }
    let mut out = PileupBuffer {
        stops: buffer.stops.clone(),
        ..PileupBuffer::default()
    };
    for (i, stretch) in buffer.stretches.iter().enumerate() {
        let (mut start, mut end) = (stretch.ref_start, stretch.ref_start + stretch.len);
        if i >= second_from {
            for first in buffer.stretches[..second_from]
                .iter()
                .filter(|first| first.ref_id == stretch.ref_id)
            {
                let (first_start, first_end) = (first.ref_start, first.ref_start + first.len);
                if first_start >= end || first_end <= start {
                    continue;
                }
                // Keep the longer side of the stretch outside the first mate's.
                let before = first_start.saturating_sub(start);
                let after = end.saturating_sub(first_end);
                if before >= after {
                    end = start + before;
                } else {
                    start = first_end;
                }
            }
        }
        if start >= end {
            continue;
        }
        let own = buffer
            .differences_of(i)
            .iter()
            .copied()
            .filter(|&(position, _)| position >= start && position < end);
        if i < second_from {
            let mut bases: Vec<(u32, u8)> = own.collect();
            for (j, second) in buffer
                .stretches
                .iter()
                .enumerate()
                .skip(second_from)
                .filter(|(_, second)| second.ref_id == stretch.ref_id)
            {
                let shared = (
                    start.max(second.ref_start),
                    end.min(second.ref_start + second.len),
                );
                if shared.0 < shared.1 {
                    bases = pair_bases(&bases, buffer.differences_of(j), shared);
                }
            }
            out.differences.extend(bases);
        } else {
            out.differences.extend(own);
        }
        out.stretches.push(metam::mapper::PileupStretch {
            ref_id: stretch.ref_id,
            ref_start: start,
            len: end - start,
            differences_end: out.differences.len() as u32,
        });
    }
    out
}

/// The first mate's differences `first` with the positions in `shared` (`[start, end)`) that
/// the second mate, with differences `second`, reads too made the pair's: the mates' base where
/// they agree, the one mate's where the other has none ([`PILEUP_NO_BASE`]), and no base where
/// they differ. A position without a difference reads the genome's base.
fn pair_bases(first: &[(u32, u8)], second: &[(u32, u8)], shared: (u32, u32)) -> Vec<(u32, u8)> {
    let inside = |&&(position, _): &&(u32, u8)| position >= shared.0 && position < shared.1;
    let mut out: Vec<(u32, u8)> = first
        .iter()
        .filter(|entry| !inside(entry))
        .copied()
        .collect();
    let mut positions: Vec<u32> = first
        .iter()
        .chain(second)
        .filter(inside)
        .map(|&(position, _)| position)
        .collect();
    positions.sort_unstable();
    positions.dedup();
    let code_at = |differences: &[(u32, u8)], position: u32| {
        differences
            .iter()
            .find(|&&(at, _)| at == position)
            .map(|&(_, code)| code)
    };
    for position in positions {
        let (one, two) = (code_at(first, position), code_at(second, position));
        let base = match (one, two) {
            _ if one == two => one,
            (Some(PILEUP_NO_BASE), _) => two,
            (_, Some(PILEUP_NO_BASE)) => one,
            _ => Some(PILEUP_NO_BASE),
        };
        if let Some(code) = base {
            out.push((position, code));
        }
    }
    out.sort_unstable_by_key(|&(position, _)| position);
    out
}

/// Bases counted over a run: the depth of every position of the counted genomes, and the read
/// bases that differ from the genome.
pub struct PileupCounts {
    counted: CountedGenomes,
    /// Per counted reference that a read reached: reads over each position.
    depth: HashMap<u32, DepthPages>,
    /// `(reference << 35) | (position << 3) | read base code`.
    differences: Vec<u64>,
    /// Where stretches stopped on a mismatch run: `(reference << 33) | (position << 1) | right`.
    stops: Vec<u64>,
}

impl PileupCounts {
    pub fn new(counted: CountedGenomes) -> Self {
        Self {
            counted,
            depth: HashMap::new(),
            differences: Vec::new(),
            stops: Vec::new(),
        }
    }

    pub fn add(&mut self, index: &RuntimeIndex, buffer: &PileupBuffer) {
        for (i, stretch) in buffer.stretches.iter().enumerate() {
            debug_assert_ne!(
                self.counted.references[stretch.ref_id as usize],
                NOT_COUNTED
            );
            self.depth
                .entry(stretch.ref_id)
                .or_insert_with(|| DepthPages::new(index.reference(stretch.ref_id).len()))
                .add(
                    stretch.ref_start as usize,
                    (stretch.ref_start + stretch.len) as usize,
                );
            self.differences
                .extend(buffer.differences_of(i).iter().map(|&(position, code)| {
                    (u64::from(stretch.ref_id) << 35) | (u64::from(position) << 3) | u64::from(code)
                }));
        }
        self.stops.extend(buffer.stops.iter().map(|stop| {
            (u64::from(stop.ref_id) << 33) | (u64::from(stop.position) << 1) | u64::from(stop.right)
        }));
    }

    /// Summarise the counts per genome and write them to `path` (see [`PILEUP_TABLE_COLUMNS`]):
    /// at every position of a counted genome where the genome has a base, `depth` reads with
    /// A, C, G or T there, `off_consensus` of them not showing the commonest base, whether
    /// that base differs from the genome's (a tie keeps the genome's base), and whether the
    /// position lies near a read stop (`near_stops`). Every position's own counts go to
    /// `alleles`. Returns the number of positions with at least two reads. The genomes' tables are
    /// built in parallel on `pool`, in batches of `GENOMES_PER_BATCH`, and written in the
    /// genomes' order.
    pub fn write_table(
        mut self,
        index: &RuntimeIndex,
        path: &Path,
        alleles: &mut AlleleWriter,
        pool: &rayon::ThreadPool,
    ) -> Result<u64> {
        pool.install(|| {
            self.differences.par_sort_unstable();
            self.stops.par_sort_unstable();
        });
        self.stops = shared_stops(&self.stops, MIN_STOP_READS);
        let mut out = BufWriter::new(
            File::create(path)
                .with_context(|| format!("failed to create pileup table {}", path.display()))?,
        );
        writeln!(out, "{PILEUP_TABLE_HEADER}")?;
        writeln!(out, "{PILEUP_TABLE_COLUMNS}")?;
        let mut read_twice = 0u64;
        for batch in self.counted.genomes.chunks(GENOMES_PER_BATCH) {
            let tables = pool.install(|| {
                batch
                    .par_iter()
                    .map(|genome| self.genome_tables(genome, index, true))
                    .collect::<Result<Vec<_>>>()
            })?;
            for (genome, tables) in batch.iter().zip(tables) {
                out.write_all(&tables.pileup)?;
                read_twice += tables.read_twice;
                if let Some(rows) = &tables.alleles {
                    alleles.genome(genome, rows)?;
                }
            }
        }
        out.flush()?;
        Ok(read_twice)
    }

    /// One counted genome's rows of the pileup table (see [`Self::write_table`]) and, with
    /// `with_alleles`, of the allele table and the depth track, compressed.
    fn genome_tables(
        &self,
        genome: &CountedGenome,
        index: &RuntimeIndex,
        with_alleles: bool,
    ) -> Result<GenomeTables> {
        self.genome_tables_in_blocks(genome, index, with_alleles, POSITION_BLOCK, false)
    }

    /// [`Self::genome_tables`] with blocks of `block` positions; with `every_block`, no block is
    /// passed over (as a test compares).
    fn genome_tables_in_blocks(
        &self,
        genome: &CountedGenome,
        index: &RuntimeIndex,
        with_alleles: bool,
        block: usize,
        every_block: bool,
    ) -> Result<GenomeTables> {
        let mut out = Vec::new();
        let mut read_twice = 0u64;
        let mut alleles = with_alleles.then(AlleleRows::default);
        let mut length = 0u64;
        // (near a stop)(depth) -> positions where all reads show the genome's base.
        let mut agreeing: [Vec<u64>; 2] = [Vec::new(), Vec::new()];
        // (depth, off consensus, differs, near a stop) -> positions, for the rest.
        let mut other: HashMap<(u16, u16, bool, bool), u64> = HashMap::new();
        for &reference in &genome.references {
            let sequence = index.reference(reference);
            let name = sequence.id();
            length += sequence.len() as u64;
            if let Some(alleles) = alleles.as_mut() {
                alleles.reference(name, sequence.len());
            }
            let depth = self.depth.get(&reference);
            let stops: Vec<(u32, bool)> = self.stops[self
                .stops
                .partition_point(|&key| (key >> 33) < u64::from(reference))
                ..self
                    .stops
                    .partition_point(|&key| (key >> 33) <= u64::from(reference))]
                .iter()
                .map(|&key| (((key >> 1) & 0xFFFF_FFFF) as u32, key & 1 == 1))
                .collect();
            let near = near_stops(&stops, sequence.len());
            let mut near = Runs::new(&near);
            let pages = depth.map_or_else(Vec::new, |depth| depth.read_runs(sequence.len()));
            let mut pages = Runs::new(&pages);
            let first = self
                .differences
                .partition_point(|&key| (key >> 35) < u64::from(reference));
            let last = self
                .differences
                .partition_point(|&key| (key >> 35) <= u64::from(reference));
            let mut differences = self.differences[first..last].iter().peekable();
            // Positions without reads, read bases or read stops near (depth 0, no differences, not
            // near a stop) hold nothing to count: their bases agree with the genome at depth 0 and
            // their depth entries are 0. The blocks of such positions are passed over, from one
            // block that holds something (on a page reads reached, at a read base, near a stop)
            // to the next, and their bases added at the end, so that the work follows the
            // positions reads reached, not the genome's length.
            let mut visited_bases = 0usize;
            let mut start = 0;
            while start < sequence.len() {
                if !every_block {
                    let next = [
                        pages.next_from(start),
                        differences.peek().map(|&&key| difference_position(key)),
                        near.next_from(start),
                    ]
                    .into_iter()
                    .flatten()
                    .min()
                    .map_or(sequence.len(), |next| next - next % block);
                    if next > start {
                        if let Some(alleles) = alleles.as_mut() {
                            alleles.unread(next - start);
                        }
                        start = next;
                        if start == sequence.len() {
                            break;
                        }
                    }
                }
                let end = (start + block).min(sequence.len());
                let reached = every_block
                    || depth.is_some_and(|depth| depth.any(start, end))
                    || differences
                        .peek()
                        .is_some_and(|&&key| difference_position(key) < end)
                    || near.any(start, end);
                if !reached {
                    if let Some(alleles) = alleles.as_mut() {
                        alleles.unread(end - start);
                    }
                    start = end;
                    continue;
                }
                for position in start..end {
                    let Some(base) = sequence.code_at(position) else {
                        if let Some(alleles) = alleles.as_mut() {
                            alleles.no_base();
                        }
                        while differences
                            .next_if(|&&key| difference_position(key) == position)
                            .is_some()
                        {}
                        continue;
                    };
                    visited_bases += 1;
                    let reads = depth.map_or(0, |depth| depth.at(position));
                    let mut counts = [0u16; 5];
                    while let Some(&key) =
                        differences.next_if(|&&key| difference_position(key) == position)
                    {
                        let code = (key & 7) as usize;
                        counts[code.min(PILEUP_NO_BASE as usize)] += 1;
                    }
                    let read = reads.saturating_sub(counts[PILEUP_NO_BASE as usize]);
                    let off_genome: u16 = counts[..4].iter().sum();
                    counts[base as usize] = read.saturating_sub(off_genome);
                    let mut commonest = base as usize;
                    for code in 0..4 {
                        if counts[code] > counts[commonest] {
                            commonest = code;
                        }
                    }
                    let off_consensus = read.saturating_sub(counts[commonest]);
                    let differs = commonest != base as usize;
                    if read >= 2 {
                        read_twice += 1;
                    }
                    let near_stop = near.contains(position);
                    if let Some(alleles) = alleles.as_mut() {
                        alleles.position(genome, name, position, base, &counts, near_stop)?;
                    }
                    if off_consensus == 0 && !differs {
                        let agreeing = &mut agreeing[usize::from(near_stop)];
                        let at = read as usize;
                        if agreeing.len() <= at {
                            agreeing.resize(at + 1, 0);
                        }
                        agreeing[at] += 1;
                    } else {
                        *other
                            .entry((read, off_consensus, differs, near_stop))
                            .or_insert(0) += 1;
                    }
                }
                start = end;
            }
            let unread = sequence
                .len()
                .checked_sub(sequence.ambiguous_bases())
                .and_then(|bases| bases.checked_sub(visited_bases))
                .with_context(|| format!("the bases of reference {name} do not add up"))?;
            if unread > 0 {
                if agreeing[0].is_empty() {
                    agreeing[0].push(0);
                }
                agreeing[0][0] += unread as u64;
            }
        }
        let mut rows: Vec<((u16, u16, bool, bool), u64)> = agreeing
            .iter()
            .enumerate()
            .flat_map(|(near_stop, agreeing)| {
                agreeing
                    .iter()
                    .enumerate()
                    .filter(|(_, &positions)| positions > 0)
                    .map(move |(depth, &positions)| {
                        ((depth as u16, 0, false, near_stop == 1), positions)
                    })
            })
            .chain(other)
            .collect();
        rows.sort_unstable();
        for ((depth, off_consensus, differs, near_stop), positions) in rows {
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{depth}\t{off_consensus}\t{}\t{}\t{positions}",
                genome.name,
                genome.species,
                genome.sampled_reads,
                length,
                u8::from(differs),
                u8::from(near_stop)
            )?;
        }
        Ok(GenomeTables {
            pileup: out,
            read_twice,
            alleles: alleles.map(AlleleRows::deflate).transpose()?,
        })
    }

    /// The counted genomes.
    pub fn counted(&self) -> &CountedGenomes {
        &self.counted
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use metam::mapper::{PileupStop, PileupStretch};

    fn stretch(ref_id: u32, ref_start: u32, len: u32, differences_end: u32) -> PileupStretch {
        PileupStretch {
            ref_id,
            ref_start,
            len,
            differences_end,
        }
    }

    #[test]
    fn a_genome_larger_than_a_member_takes_several() {
        use std::io::Read;
        let directory = tempfile::tempdir().unwrap();
        let prefix = directory.path().join("sample").display().to_string();
        let genome = CountedGenome {
            name: Arc::from("GCF_1"),
            species: "562".into(),
            sampled_reads: 10,
            references: vec![0],
        };
        let mut writer = AlleleWriter::create(&prefix).unwrap();
        let mut rows = AlleleRows::default();
        rows.reference("contig_1", 5);
        for position in 0..5 {
            rows.position(&genome, "contig_1", position, 0, &[2, 1, 0, 0, 0], false)
                .unwrap();
        }
        // Members of at most 4 bytes: the depth in 3, each allele row (longer) in its own.
        writer
            .genome(&genome, &rows.deflate_in(4).unwrap())
            .unwrap();
        assert_eq!(writer.finish().unwrap(), 5);
        let read = |path: String| {
            let mut file = std::io::BufReader::new(File::open(&path).unwrap());
            let members =
                std::iter::from_fn(|| gzip_members::read_member(&mut file).unwrap()).count();
            let mut whole = Vec::new();
            flate2::read::MultiGzDecoder::new(File::open(&path).unwrap())
                .read_to_end(&mut whole)
                .unwrap();
            (members, whole)
        };
        let (members, depth) = read(format!("{prefix}.depth.u16.gz"));
        assert_eq!(members, 3);
        assert_eq!(
            depth,
            [3u16; 5]
                .iter()
                .flat_map(|d| d.to_le_bytes())
                .collect::<Vec<_>>()
        );
        let (members, alleles) = read(format!("{prefix}.alleles.tsv.gz"));
        assert_eq!(members, 1 + 5);
        let alleles = String::from_utf8(alleles).unwrap();
        assert_eq!(
            alleles
                .lines()
                .filter(|line| line.starts_with("GCF_1"))
                .count(),
            5
        );
    }

    #[test]
    fn the_allele_table_keeps_positions_with_another_base_and_the_depth_of_all() {
        use std::io::Read;
        let directory = tempfile::tempdir().unwrap();
        let prefix = directory.path().join("sample").display().to_string();
        let genome = CountedGenome {
            name: Arc::from("GCF_1"),
            species: "562".into(),
            sampled_reads: 10,
            references: vec![0],
        };
        let mut writer = AlleleWriter::create(&prefix).unwrap();
        let mut rows = AlleleRows::default();
        rows.reference("contig_1", 4);
        // All reads show the genome's C; a second base; no genome base; near a stop, all agree.
        rows.position(&genome, "contig_1", 0, 1, &[0, 5, 0, 0, 0], false)
            .unwrap();
        rows.position(&genome, "contig_1", 1, 0, &[3, 0, 2, 0, 1], false)
            .unwrap();
        rows.no_base();
        rows.position(&genome, "contig_1", 3, 3, &[0, 0, 0, 40_000, 0], true)
            .unwrap();
        writer.genome(&genome, &rows.deflate().unwrap()).unwrap();
        assert_eq!(writer.finish().unwrap(), 4);
        // The header and the genome's rows in the allele table, the genome in the depth track: one
        // member each, naming its length.
        let members = |path: String| {
            let mut file = std::io::BufReader::new(File::open(path).unwrap());
            std::iter::from_fn(|| gzip_members::read_member(&mut file).unwrap()).count()
        };
        assert_eq!(members(format!("{prefix}.alleles.tsv.gz")), 2);
        assert_eq!(members(format!("{prefix}.depth.u16.gz")), 1);
        let mut alleles = String::new();
        flate2::read::MultiGzDecoder::new(File::open(format!("{prefix}.alleles.tsv.gz")).unwrap())
            .read_to_string(&mut alleles)
            .unwrap();
        assert_eq!(
            alleles,
            format!(
                "{ALLELE_TABLE_HEADER}\n{ALLELE_TABLE_COLUMNS}\nGCF_1\t562\tcontig_1\t1\tA\t5\t3\t0\t2\t0\t0\n"
            )
        );
        let mut depth = Vec::new();
        flate2::read::MultiGzDecoder::new(File::open(format!("{prefix}.depth.u16.gz")).unwrap())
            .read_to_end(&mut depth)
            .unwrap();
        let depth: Vec<u16> = depth
            .chunks(2)
            .map(|pair| u16::from_le_bytes([pair[0], pair[1]]))
            .collect();
        assert_eq!(depth, vec![5, 5, 0, 32_767 | DEPTH_NEAR_STOP]);
        assert_eq!(
            std::fs::read_to_string(format!("{prefix}.depth.tsv")).unwrap(),
            format!("{DEPTH_INDEX_COLUMNS}\nGCF_1\t562\tcontig_1\t4\t0\n")
        );
    }

    /// An index of the given references in full.
    fn small_index(references: &[(&str, Vec<u8>)]) -> RuntimeIndex {
        let mut fasta = tempfile::NamedTempFile::new().unwrap();
        for (id, sequence) in references {
            writeln!(fasta, ">{id}\n{}", std::str::from_utf8(sequence).unwrap()).unwrap();
        }
        fasta.flush().unwrap();
        let (index, _) = metam::index::build_index_with_progress(
            fasta.path().to_str().unwrap(),
            8,
            4,
            100,
            64,
            metam::seeds::SeedMode::Minimizer,
            false,
            None,
            1,
            metam::index::DEFAULT_INDEX_SEED_CHUNK_BYTES,
            |_| {},
        )
        .unwrap();
        RuntimeIndex::new(index)
    }

    /// Depth pages holding `reads` over each position.
    fn pages_of(reads: &[u16]) -> DepthPages {
        let mut pages = DepthPages::new(reads.len());
        for (position, &count) in reads.iter().enumerate() {
            for _ in 0..count {
                pages.add(position, position + 1);
            }
        }
        pages
    }

    #[test]
    fn depth_pages_count_what_one_array_counts() {
        let length = 3 * DEPTH_PAGE + 100;
        let mut pages = DepthPages::new(length);
        let mut array = vec![0u16; length];
        // Within a page, across a page end, over several pages, to the end of the reference.
        for (start, end) in [
            (0, 10),
            (DEPTH_PAGE - 5, DEPTH_PAGE + 5),
            (100, 2 * DEPTH_PAGE + 1),
            (length - 3, length),
        ] {
            pages.add(start, end);
            for reads in &mut array[start..end] {
                *reads += 1;
            }
        }
        assert!((0..length).all(|position| pages.at(position) == array[position]));
        for (start, end) in [
            (0, 1),
            (10, 100),
            (2 * DEPTH_PAGE + 1, length - 3),
            (0, length),
        ] {
            assert_eq!(
                pages.any(start, end),
                array[start..end].iter().any(|&reads| reads > 0),
                "{start}..{end}"
            );
        }
        assert_eq!(pages.read_runs(length), [(0, length)]);
        // A page is made only where a read lands.
        let mut one = DepthPages::new(length);
        one.add(2 * DEPTH_PAGE + 3, 2 * DEPTH_PAGE + 4);
        assert_eq!(one.0.iter().filter(|page| page.is_some()).count(), 1);
        assert_eq!(one.read_runs(length), [(2 * DEPTH_PAGE, 3 * DEPTH_PAGE)]);
        assert_eq!(
            one.read_runs(2 * DEPTH_PAGE + 10),
            [(2 * DEPTH_PAGE, 2 * DEPTH_PAGE + 10)]
        );
    }

    #[test]
    fn passing_over_unread_blocks_gives_what_visiting_every_position_gives() {
        let mut first: Vec<u8> = (0..1000)
            .map(|i| b"ACGTTGCA"[(i * 7 + i / 3) % 8])
            .collect();
        // No base: within a block, across block ends, a long run, the last position.
        first[10..20].fill(b'N');
        first[60..70].fill(b'N');
        first[500..600].fill(b'N');
        first[999] = b'N';
        let second: Vec<u8> = (0..300).map(|i| b"ACGT"[(i * 5 + i / 7) % 4]).collect();
        let third: Vec<u8> = (0..200).map(|i| b"TTGACA"[i % 6]).collect();
        let index = small_index(&[
            ("contig_1", first),
            ("contig_2", second),
            ("contig_3", third),
        ]);
        let genome = CountedGenome {
            name: Arc::from("GCF_1"),
            species: "562".into(),
            sampled_reads: 10,
            references: vec![0, 1, 2],
        };
        let mut counts = PileupCounts::new(CountedGenomes {
            references: vec![0, 0, 0],
            genomes: Vec::new(),
        });
        // Reads over 5..9, over 15 (no base there), 127..131, 700..710 and 950..1000 of the first
        // contig; the second is not reached; the third is read over its start.
        let mut depth = vec![0u16; 1000];
        for range in [5..9, 15..16, 127..131, 700..710, 950..1000] {
            for reads in &mut depth[range] {
                *reads += 3;
            }
        }
        depth[703] = 40_000;
        counts.depth.insert(0, pages_of(&depth));
        let mut depth = vec![0u16; 200];
        depth[..30].fill(1);
        counts.depth.insert(2, pages_of(&depth));
        let key =
            |reference: u64, position: u64, code: u64| (reference << 35) | (position << 3) | code;
        counts.differences = vec![
            key(0, 6, 2),
            key(0, 6, 2),
            key(0, 15, 1),
            key(0, 128, PILEUP_NO_BASE as u64),
            key(0, 703, 0),
            // A read base where no depth is counted, alone in its block.
            key(0, 800, 3),
            key(2, 0, 1),
        ];
        counts.differences.sort_unstable();
        let stop =
            |reference: u64, position: u64, right: u64| (reference << 33) | (position << 1) | right;
        // A stop on the first contig far from reads, and one on the second, which no read reached.
        counts.stops = vec![stop(0, 300, 1), stop(0, 640, 0), stop(1, 150, 0)];
        counts.stops.sort_unstable();
        let summary = |tables: GenomeTables| {
            let alleles = tables.alleles.unwrap();
            (
                tables.pileup,
                tables.read_twice,
                alleles.alleles,
                gzip_members::inflate_member(&alleles.depth).unwrap(),
                alleles.references,
            )
        };
        let expected = summary(
            counts
                .genome_tables_in_blocks(&genome, &index, true, 1, true)
                .unwrap(),
        );
        assert_eq!(
            expected.3.len(),
            2 * 1500,
            "a depth entry for every position"
        );
        assert!(expected.2.is_some(), "rows where a read shows another base");
        let pileup = String::from_utf8(expected.0.clone()).unwrap();
        assert!(pileup.contains("\t0\t0\t0\t0\t"), "{pileup}");
        for block in [1, 7, 64, 1000, 5000] {
            let found = summary(
                counts
                    .genome_tables_in_blocks(&genome, &index, true, block, false)
                    .unwrap(),
            );
            assert!(found == expected, "blocks of {block}");
        }
        assert!(summary(counts.genome_tables(&genome, &index, true).unwrap()) == expected);
    }

    #[test]
    fn the_second_mate_loses_what_the_first_reads() {
        // Mate 1 reads 100..250 of reference 0; mate 2 reads 200..350 with a difference at
        // 220 (inside the overlap, where mate 1 reads the genome's base: not read) and one at
        // 300. Mate 2 stopped at 350 on a mismatch run.
        let stop = PileupStop {
            ref_id: 0,
            position: 350,
            right: true,
        };
        let buffer = PileupBuffer {
            stretches: vec![stretch(0, 100, 150, 1), stretch(0, 200, 150, 3)],
            differences: vec![(120, 1), (220, 2), (300, 3)],
            stops: vec![stop],
        };
        let out = without_mate_overlap(buffer, 1);
        assert_eq!(
            out.stretches,
            vec![stretch(0, 100, 150, 2), stretch(0, 250, 100, 3)]
        );
        assert_eq!(
            out.differences,
            vec![(120, 1), (220, PILEUP_NO_BASE), (300, 3)]
        );
        assert_eq!(out.stops, vec![stop]);
    }

    #[test]
    fn mates_read_a_shared_position_only_where_they_agree() {
        // Mate 1 reads 100..250, mate 2 200..350. In the overlap 200..250: both read code 1 at
        // 210 and code 2 at 249 (kept); mate 1 reads code 2 at 220 and mate 2 the genome's base
        // (not read); mate 2 reads code 3 at 230 and mate 1 the genome's base (not read); mate
        // 1 has no base at 240 and mate 2 code 0 (mate 2's base); mate 2 has no base at 245
        // (mate 1's: the genome's). 120 and 300 lie outside the overlap.
        let n = PILEUP_NO_BASE;
        let buffer = PileupBuffer {
            stretches: vec![stretch(0, 100, 150, 5), stretch(0, 200, 150, 11)],
            differences: vec![
                (120, 1),
                (210, 1),
                (220, 2),
                (240, n),
                (249, 2),
                (210, 1),
                (230, 3),
                (240, 0),
                (245, n),
                (249, 2),
                (300, 3),
            ],
            stops: Vec::new(),
        };
        let out = without_mate_overlap(buffer, 1);
        assert_eq!(
            out.stretches,
            vec![stretch(0, 100, 150, 6), stretch(0, 250, 100, 7)]
        );
        assert_eq!(
            out.differences,
            vec![
                (120, 1),
                (210, 1),
                (220, n),
                (230, n),
                (240, 0),
                (249, 2),
                (300, 3)
            ]
        );
    }

    #[test]
    fn mates_on_other_references_or_apart_keep_everything() {
        let buffer = PileupBuffer {
            stretches: vec![
                stretch(0, 100, 150, 0),
                stretch(1, 100, 150, 1),
                stretch(0, 400, 50, 1),
            ],
            differences: vec![(120, 1)],
            stops: Vec::new(),
        };
        assert_eq!(without_mate_overlap(buffer.clone(), 1), buffer);
    }

    #[test]
    fn positions_near_stops_are_marked() {
        assert!(near_stops(&[], 1000).is_empty());
        let marked = |stops: &[(u32, bool)]| near_stops(stops, 1000);
        // A right stop: 50 before, 10 after; a left stop: 10 before, 50 after.
        assert_eq!(marked(&[(500, true)]), vec![(450, 510)]);
        assert_eq!(marked(&[(500, false)]), vec![(490, 550)]);
        // The two sides of one indel 120 apart: everything between them.
        assert_eq!(marked(&[(400, false), (520, true)]), vec![(390, 530)]);
        // Further apart than 150: each on its own.
        assert_eq!(
            marked(&[(300, false), (520, true)]),
            vec![(290, 350), (470, 530)]
        );
        // Clipped at the ends of the reference.
        assert_eq!(
            marked(&[(20, true), (990, false)]),
            vec![(0, 30), (980, 1000)]
        );
        // Overlapping and touching marks are one run.
        assert_eq!(marked(&[(500, true), (530, true)]), vec![(450, 540)]);
        assert_eq!(marked(&[(500, true), (560, true)]), vec![(450, 570)]);
        // The runs asked about at increasing positions.
        let runs = [(10, 20), (40, 41)];
        let mut near = Runs::new(&runs);
        assert_eq!(near.next_from(0), Some(10));
        assert!(near.contains(15) && !near.contains(20));
        assert!(!near.any(21, 40) && near.any(21, 41));
        assert_eq!(near.next_from(41), None);
    }

    #[test]
    fn only_stops_that_reads_share_are_kept() {
        assert_eq!(shared_stops(&[3, 5, 5, 7, 9, 9, 9], 2), vec![5, 9]);
        assert_eq!(shared_stops(&[3, 5, 5], 1), vec![3, 5]);
        assert!(shared_stops(&[], 2).is_empty());
    }

    #[test]
    fn a_second_mate_inside_the_first_is_dropped() {
        // Mate 2 reads another base than mate 1 at 150: the position is not read.
        let buffer = PileupBuffer {
            stretches: vec![stretch(0, 100, 150, 0), stretch(0, 120, 100, 1)],
            differences: vec![(150, 2)],
            stops: Vec::new(),
        };
        let out = without_mate_overlap(buffer, 1);
        assert_eq!(out.stretches, vec![stretch(0, 100, 150, 1)]);
        assert_eq!(out.differences, vec![(150, PILEUP_NO_BASE)]);
    }
}
