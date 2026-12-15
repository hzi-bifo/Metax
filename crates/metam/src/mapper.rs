use std::{
    collections::{HashMap, HashSet},
    fmt,
    hash::{BuildHasherDefault, Hasher},
    sync::Arc,
};

use anyhow::{bail, Result};
use serde::Serialize;

use crate::{
    index::{Index, LoadedIndex, ReferenceView, SeedLookupMode, SeedOccurrence},
    seeds::seeds_with_strobe_start_distance,
    sequence::{base_code, projected_overlap, revcomp, revcomp_into},
};

pub struct RuntimeIndex {
    index: LoadedIndex,
    lookup_mode: SeedLookupMode,
    reference_candidate_groups: Option<Box<[ReferenceCandidateGroups]>>,
    reference_kinds: Option<Box<[ReferenceKind]>>,
    has_marker_genes: bool,
    /// Per reference, the rank of its genome in the sample's tie order
    /// ([`RuntimeIndex::set_terminal_group_tie_ranks`]); without one, equally
    /// good candidates keep reference order.
    reference_tie_ranks: Option<Box<[u32]>>,
    /// Per reference: its genome is one of the sample's leading genomes of its species.
    reference_leading: Option<Box<[bool]>>,
    /// Per reference: the counted genome it belongs to, or [`NOT_COUNTED`] when the run does
    /// not count its bases ([`RuntimeIndex::set_pileup_references`]).
    reference_pileup: Option<Box<[u32]>>,
    /// Bases before a stop in which a counted stretch is cut back to its first mismatch (0: not
    /// cut; [`RuntimeIndex::set_pileup_stop_trim`]).
    pileup_stop_trim: u32,
    /// Read bases below this quality are not counted (0: all are;
    /// [`RuntimeIndex::set_pileup_min_base_quality`]).
    pileup_min_base_quality: u8,
}

/// What a reference sequence is, for what may lie beyond its ends.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ReferenceKind {
    /// An assembled genome sequence, whose ends mostly end the molecule.
    Genome,
    /// A sampled segment of a genome, which continues past its ends.
    Segment,
    /// A marker gene, cut from a genome that continues past its ends.
    MarkerGene,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct RuntimeIndexOptions {
    pub allow_single_strobe_matches: bool,
}

impl RuntimeIndex {
    pub fn new(index: Index) -> Self {
        Self::from_loaded(LoadedIndex::Owned(index))
    }

    pub fn from_loaded(index: LoadedIndex) -> Self {
        Self::from_loaded_with_options(index, RuntimeIndexOptions::default())
    }

    pub fn from_loaded_with_options(index: LoadedIndex, options: RuntimeIndexOptions) -> Self {
        let lookup_mode = if options.allow_single_strobe_matches {
            SeedLookupMode::IgnoreRandstrobeFingerprint
        } else {
            SeedLookupMode::IndexDefault
        };
        Self {
            index,
            lookup_mode,
            reference_candidate_groups: None,
            reference_kinds: None,
            has_marker_genes: false,
            reference_tie_ranks: None,
            reference_leading: None,
            reference_pileup: None,
            pileup_stop_trim: 0,
            pileup_min_base_quality: 0,
        }
    }

    /// Count the bases of reads on these references (one or a few genomes per species): every
    /// read placed without gaps on one of them adds its stretch and the bases that differ there
    /// to the mapping workspace's [`PileupBuffer`], once for each counted genome of its species.
    /// `counted` has one entry per reference: the counted genome it belongs to, or
    /// [`NOT_COUNTED`].
    pub fn set_pileup_references(&mut self, counted: Vec<u32>) -> Result<()> {
        if counted.len() != self.index.reference_count() {
            bail!(
                "pileup references cover {} sequences, but the index has {}",
                counted.len(),
                self.index.reference_count()
            );
        }
        if self.reference_candidate_groups.is_none() {
            bail!("pileup references need the reference candidate groups");
        }
        self.reference_pileup = Some(counted.into_boxed_slice());
        Ok(())
    }

    /// Cut a counted stretch that stopped on a mismatch run back to before its first mismatch
    /// in the last `window` bases before the stop (on the left: after its last mismatch in the
    /// first `window`): past an insertion or deletion the read is compared out of frame up to
    /// the stop, and the first mismatch is, most often, the indel. The read's other bases still
    /// count. 0 cuts nothing.
    pub fn set_pileup_stop_trim(&mut self, window: u32) {
        self.pileup_stop_trim = window;
    }

    /// Count a read base only when its quality (Phred) is at least `quality`: a base below it
    /// is not read, as a base other than A, C, G or T, whether or not it agrees with the
    /// reference: a sequencing run's systematic errors tend to sit on low-quality bases. Reads
    /// mapped without qualities ([`map_read_with_workspace`]) count every base. 0 counts all.
    pub fn set_pileup_min_base_quality(&mut self, quality: u8) {
        self.pileup_min_base_quality = quality;
    }

    /// Whether the run counts the bases of reads on any reference.
    #[inline]
    pub fn counts_pileup(&self) -> bool {
        self.reference_pileup.is_some()
    }

    /// The counted genome of a reference, if the run counts its bases.
    #[inline]
    fn counted_genome(&self, ref_id: u32) -> Option<u32> {
        self.reference_pileup
            .as_deref()
            .map(|counted| counted[ref_id as usize])
            .filter(|&genome| genome != NOT_COUNTED)
    }

    /// Number of most-specific candidate endpoints (genomes at the genome
    /// level): one more than the largest endpoint id.
    pub fn terminal_group_count(&self) -> usize {
        self.reference_candidate_groups
            .as_deref()
            .and_then(|groups| groups.iter().map(|g| g.terminal_taxon).max())
            .map_or(0, |max| max as usize + 1)
    }

    /// Install the order in which equally good candidates are kept: `ranks`
    /// gives each most-specific endpoint (genome) its rank, lowest first.
    /// When more genomes match a read equally well than the mapper keeps, it
    /// keeps those of lowest rank, so the rank must come from the sample (see
    /// [`best_seeded_groups`]) and not from the order of the index, which
    /// would hide the same genomes on every such read.
    pub fn set_terminal_group_tie_ranks(&mut self, ranks: &[u32]) -> Result<()> {
        let Some(groups) = self.reference_candidate_groups.as_deref() else {
            bail!("tie ranks need the reference candidate groups");
        };
        let mut by_reference = Vec::with_capacity(groups.len());
        for group in groups {
            let Some(&rank) = ranks.get(group.terminal_taxon as usize) else {
                bail!(
                    "tie ranks cover {} endpoints, but endpoint {} exists",
                    ranks.len(),
                    group.terminal_taxon
                );
            };
            by_reference.push(rank);
        }
        // The first [`LEADING_GENOMES`] genomes of every species in this order are the sample's
        // leading genomes of the species.
        let mut of_species: HashMap<u32, Vec<(u32, u32)>> = HashMap::new();
        for group in groups {
            of_species
                .entry(group.profile_taxon)
                .or_default()
                .push((ranks[group.terminal_taxon as usize], group.terminal_taxon));
        }
        let mut leading = vec![false; ranks.len()];
        for genomes in of_species.values_mut() {
            genomes.sort_unstable();
            genomes.dedup();
            for &(_, genome) in genomes.iter().take(LEADING_GENOMES) {
                leading[genome as usize] = true;
            }
        }
        self.reference_leading = Some(
            groups
                .iter()
                .map(|group| leading[group.terminal_taxon as usize])
                .collect(),
        );
        self.reference_tie_ranks = Some(by_reference.into_boxed_slice());
        Ok(())
    }

    /// Whether the reference belongs to one of the sample's leading genomes of its species.
    #[inline]
    fn reference_is_leading(&self, ref_id: u32) -> bool {
        self.reference_leading
            .as_deref()
            .is_some_and(|leading| leading[ref_id as usize])
    }

    #[inline]
    fn has_tie_ranks(&self) -> bool {
        self.reference_tie_ranks.is_some()
    }

    #[inline]
    fn reference_tie_rank(&self, ref_id: u32) -> u32 {
        self.reference_tie_ranks
            .as_deref()
            .map_or(0, |ranks| ranks[ref_id as usize])
    }

    /// Install caller-provided taxonomic grouping for bounded candidate
    /// retention. The table is indexed by the mapping index's numeric
    /// reference ID and is therefore validated once, outside the read hot
    /// path. Without a table, every reference is treated as its own group.
    pub fn set_reference_candidate_groups(
        &mut self,
        groups: Vec<ReferenceCandidateGroups>,
    ) -> Result<()> {
        if groups.len() != self.index.reference_count() {
            bail!(
                "reference candidate-group count {} does not match index reference count {}",
                groups.len(),
                self.index.reference_count()
            );
        }
        self.reference_candidate_groups = Some(groups.into_boxed_slice());
        Ok(())
    }

    /// Install the kind of every reference, indexed by numeric reference ID.
    /// Marker genes and sampled segments are open-ended: cut from a longer
    /// sequence that continues past their ends, so that a fragment can reach
    /// beyond them. Only these get lone mates (see
    /// [`mark_mates_beyond_reference_end`]), and long reads count on marker
    /// genes by the part of the gene they cover. Without a table, every
    /// reference is open-ended and none is a marker gene.
    pub fn set_reference_kinds(&mut self, kinds: Vec<ReferenceKind>) -> Result<()> {
        if kinds.len() != self.index.reference_count() {
            bail!(
                "reference kind count {} does not match index reference count {}",
                kinds.len(),
                self.index.reference_count()
            );
        }
        self.has_marker_genes = kinds.contains(&ReferenceKind::MarkerGene);
        self.reference_kinds = Some(kinds.into_boxed_slice());
        Ok(())
    }

    pub fn lookup(&self, hash: u64) -> crate::index::SeedOccurrences<'_> {
        self.index.lookup_with_mode(hash, self.lookup_mode)
    }

    fn header(&self) -> &crate::index::IndexHeader {
        self.index.header()
    }

    /// The sequence of reference `ref_id`.
    pub fn reference(&self, ref_id: u32) -> ReferenceView<'_> {
        self.index.reference(ref_id)
    }

    fn reference_id(&self, ref_id: u32) -> &str {
        self.index.reference_id(ref_id)
    }

    #[inline]
    fn reference_candidate_groups(&self, ref_id: u32) -> ReferenceCandidateGroups {
        self.reference_candidate_groups
            .as_deref()
            .map(|groups| groups[ref_id as usize])
            .unwrap_or_else(|| ReferenceCandidateGroups::for_reference(ref_id))
    }

    fn is_open_ended(&self, ref_id: u32) -> bool {
        self.reference_kinds
            .as_deref()
            .is_none_or(|kinds| kinds[ref_id as usize] != ReferenceKind::Genome)
    }

    fn is_marker_gene(&self, ref_id: u32) -> bool {
        self.has_marker_genes
            && self
                .reference_kinds
                .as_deref()
                .is_some_and(|kinds| kinds[ref_id as usize] == ReferenceKind::MarkerGene)
    }

    /// Seeds that a chain needs on a reference: at most two on a marker gene,
    /// since a short gene holds few seeds; `min_seeds` otherwise.
    fn chain_min_seeds(&self, ref_id: u32, min_seeds: usize) -> usize {
        if self.is_marker_gene(ref_id) {
            min_seeds.min(2)
        } else {
            min_seeds
        }
    }
}

/// Taxonomic endpoints used only to diversify the bounded mapper output.
///
/// `profile_taxon` is the normal community endpoint (species when known,
/// otherwise the lowest known higher rank). `terminal_taxon` is the most
/// specific declared endpoint (strain/subspecies when known, otherwise the
/// profile endpoint). Keeping both makes saved mappings suitable for either
/// community or strain profiling without increasing the number of rows.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct ReferenceCandidateGroups {
    pub profile_taxon: u32,
    pub terminal_taxon: u32,
}

impl ReferenceCandidateGroups {
    pub const fn new(profile_taxon: u32, terminal_taxon: u32) -> Self {
        Self {
            profile_taxon,
            terminal_taxon,
        }
    }

    const fn for_reference(ref_id: u32) -> Self {
        Self::new(ref_id, ref_id)
    }
}

/// Which taxonomic candidate sets may be incomplete at a configured mapper
/// boundary. The two bits share one serialized byte in saved mappings.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct CandidateBoundary(u8);

impl CandidateBoundary {
    const PROFILE_BIT: u8 = 1;
    const TERMINAL_BIT: u8 = 2;
    const VALID_BITS: u8 = Self::PROFILE_BIT | Self::TERMINAL_BIT;

    pub const COMPLETE: Self = Self(0);

    pub const fn from_bits(bits: u8) -> Option<Self> {
        if bits & !Self::VALID_BITS == 0 {
            Some(Self(bits))
        } else {
            None
        }
    }

    pub const fn bits(self) -> u8 {
        self.0
    }

    pub const fn profile_incomplete(self) -> bool {
        self.0 & Self::PROFILE_BIT != 0
    }

    pub const fn terminal_incomplete(self) -> bool {
        self.0 & Self::TERMINAL_BIT != 0
    }

    pub const fn is_complete(self) -> bool {
        self.0 == 0
    }

    const fn with_profile_incomplete(self) -> Self {
        Self(self.0 | Self::PROFILE_BIT)
    }

    const fn with_terminal_incomplete(self) -> Self {
        Self(self.0 | Self::TERMINAL_BIT)
    }

    pub const fn union(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }
}

#[derive(Clone, Debug)]
pub struct Mapping {
    pub read_id: String,
    pub ref_id: String,
    /// Position of `ref_id` among the index's reference sequences.
    pub ref_index: u32,
    pub ref_start: u32,
    pub ref_end: u32,
    pub identity: f64,
    pub read_len: usize,
    pub mapped_bases: usize,
    pub mate_ref_status: MateRefStatus,
    pub strand: i8,
    pub seed_count: usize,
    pub score: i64,
    pub second_score: i64,
    pub rank: usize,
    pub num_mappings: usize,
    pub matched_bases: usize,
    pub query_start: usize,
    pub query_end: usize,
    pub pair_score: i64,
    pub adjusted_score: i64,
    pub template_length: i64,
    pub pair_status: PairStatus,
    /// Mate number in paired-end output: 0 for unpaired reads, 1 for R1, 2 for R2.
    pub mate_number: u8,
    /// Read-local identifier of an explicitly selected paired placement.
    /// Zero means that this mapping is not part of a selected pair.
    pub pair_id: u32,
    /// Internal grouping carried through mate rescue and final output
    /// limiting. It is not serialized in mapping TSV rows.
    pub candidate_groups: ReferenceCandidateGroups,
    /// Taxonomic candidate levels that may be incomplete after configured
    /// evaluation/output limits.
    pub candidate_boundary: CandidateBoundary,
    /// Rank of the reference's genome in the sample's tie order; zero without
    /// one. Orders equally good mappings before the reference id does.
    pub tie_rank: u32,
}

#[derive(Clone, Copy, Debug)]
pub enum IdentityMode {
    Gapped,
    Ungapped,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum LongReadExtension {
    None,
    Candidate,
    Retained,
}

#[derive(Clone, Copy, Debug)]
pub struct MapParams {
    pub top_n: usize,
    pub score_ratio: f64,
    pub min_seeds: usize,
    pub min_identity: f64,
    pub min_mapped_frac: f64,
    /// Absolute mapped-length floor (bases) for the long-read length-OR-fraction
    /// coverage gate. `Some(n)` (Ont preset) admits a hit that clears `n` mapped
    /// bases even when it falls below `min_mapped_frac`; `None` (Illumina) keeps
    /// the fraction-only gate.
    pub min_mapped_len: Option<usize>,
    pub no_identity_filter: bool,
    pub ignore_n: bool,
    pub identity_mode: IdentityMode,
    pub diag_bin_size: i64,
    pub extension_max_mismatches: usize,
    pub full_read_interval: bool,
    pub fast_long_read_identity: bool,
    pub long_read_chaining: bool,
    pub long_read_extension: LongReadExtension,
    pub query_seed_stride: usize,
    pub long_read_rescue: bool,
    pub long_read_rescue_limit: Option<usize>,
    /// Score the near-best mappings of a long read on the same part of the read
    /// (`level_long_read_mappings`), so that genomes compare alike (genome level).
    pub level_long_reads: bool,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct MapProfile {
    pub total_reads: u64,
    pub mapped_reads: u64,
    pub emitted_records: u64,
    pub total_query_seeds: u64,
    /// Occurrences returned by index lookup after any full-randstrobe verification.
    pub total_seed_hits: u64,
    pub candidate_groups: u64,
    pub candidates_before_filtering: u64,
    pub candidates_after_filtering: u64,
    pub identity_comparisons: u64,
    /// Identity comparisons answered from the read's memo (equal read part and window).
    pub identity_reused: u64,
    pub elapsed_seconds: f64,
    pub reads_per_second: f64,
}

/// Reusable per-worker scratch for mapping a sequence.
///
/// The public `map_read` convenience wrapper creates this scratch on demand.
/// High-throughput callers should use `map_read_with_workspace` and retain one
/// workspace per worker so long-read edit-distance buffers are not allocated
/// again for every candidate mapping.
#[derive(Default)]
pub struct MappingWorkspace {
    edit_distance: EditDistanceWorkspace,
    candidate_selection: CandidateSelectionWorkspace,
    mate_rescue: MateRescueWorkspace,
    pileup: PileupBuffer,
    /// Per counted genome, its place among the read's counted candidates while
    /// [`counted_candidates`] chooses them ([`NO_PLACE`] between reads).
    counted_places: Vec<u32>,
}

impl MappingWorkspace {
    /// The pileup of the reads mapped since the last call, which empties it.
    pub fn take_pileup(&mut self) -> PileupBuffer {
        std::mem::take(&mut self.pileup)
    }

    /// Number of stretches in the pileup so far.
    pub fn pileup_stretches(&self) -> usize {
        self.pileup.stretches.len()
    }
}

/// Where a read lies, without gaps, on a reference whose bases the run counts
/// ([`RuntimeIndex::set_pileup_references`]): `len` positions from `ref_start`, each read once.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PileupStretch {
    pub ref_id: u32,
    pub ref_start: u32,
    pub len: u32,
    /// End of this stretch's entries in [`PileupBuffer::differences`]; they begin where the
    /// previous stretch's end.
    pub differences_end: u32,
}

/// Where a read's stretch on a counted reference stopped on a run of mismatches rather than at
/// the end of the read or of the reference: most often an insertion or deletion, past which the
/// ungapped extension reads the bases out of frame for a few positions before the run.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PileupStop {
    pub ref_id: u32,
    /// The stretch's first position (`right` false: the read went on to the left) or the
    /// position after its last (`right` true).
    pub position: u32,
    pub right: bool,
}

/// The stretches of reads on counted references, and the read bases that differ from the
/// reference there: `(reference position, read base code)`, the code [`PILEUP_NO_BASE`] where
/// the read has no A, C, G or T or its base is below the quality cutoff (the position is then
/// not read). Where the reference has no base nothing is recorded: the position is not read.
/// `stops` lists where stretches stopped on a mismatch run, those of reads that the identity or
/// mapped-fraction cutoffs leave out included.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct PileupBuffer {
    pub stretches: Vec<PileupStretch>,
    pub differences: Vec<(u32, u8)>,
    pub stops: Vec<PileupStop>,
}

impl PileupBuffer {
    pub fn is_empty(&self) -> bool {
        self.stretches.is_empty() && self.stops.is_empty()
    }

    /// The differences of stretch `i`.
    pub fn differences_of(&self, i: usize) -> &[(u32, u8)] {
        let start = if i == 0 {
            0
        } else {
            self.stretches[i - 1].differences_end as usize
        };
        &self.differences[start..self.stretches[i].differences_end as usize]
    }
}

type FastU32Set = HashSet<u32, BuildHasherDefault<FastHasher>>;

#[derive(Default)]
struct CandidateSelectionWorkspace {
    selected: Vec<bool>,
    profile_groups: FastU32Set,
    terminal_groups: FastU32Set,
}

#[derive(Clone, Copy, Debug)]
struct RescueSeedHit {
    query_pos: u32,
    occurrence: SeedOccurrence,
}

/// Reusable seed and grouping storage for paired mate rescue.
///
/// A mate can have many candidate placements. Rescanning all query seeds and
/// repeating every index lookup once per placement is especially expensive
/// with `--min-seeds 1`. The hit lists below are built once for the rescued
/// read, then filtered into each candidate mate window without changing the
/// original window-specific grouping or scoring.
#[derive(Default)]
struct MateRescueWorkspace {
    reverse_complement: Vec<u8>,
    coded: CodedRead,
    forward_hits: Vec<RescueSeedHit>,
    reverse_hits: Vec<RescueSeedHit>,
}

#[derive(Default)]
struct EditDistanceWorkspace {
    /// Query-position masks for A, C, G, T, plus an intentionally empty
    /// ambiguous-reference mask.
    peq: [Vec<u64>; 5],
    positive: Vec<u64>,
    negative: Vec<u64>,
    /// Long-read identities already computed for the current read.
    memo: IdentityMemo,
    /// The vertical deltas of [`banded_pass_lanes`], by block and lane.
    lane_positive: Vec<[u64; LANES]>,
    /// The query masks by block, then code (`peq` turned around), for the lanes.
    lane_peq: Vec<[u64; 8]>,
    lane_negative: Vec<[u64; LANES]>,
}

/// Long-read identities computed for the current read, by the exact read codes and the exact
/// reference codes they were computed on.
///
/// In a database of near-identical genomes (strains of one species) most of a read's candidates
/// on different genomes lie on windows that are letter for letter the same; their identities are
/// then the same and need computing once. Exact: a result is reused only when every read code
/// and every reference code are equal, and the identity functions read nothing but these.
/// Cleared for every read in [`select_mappings`], which bounds its size.
#[derive(Default)]
struct IdentityMemo {
    entries: Vec<MemoEntry>,
    used: usize,
    window: Vec<u8>,
    hits: u64,
    /// Edits per base of the read's last global distance: where the next band starts.
    rate: Option<f64>,
}

#[derive(Default)]
struct MemoEntry {
    kind: u8,
    hash: u64,
    query: Vec<u8>,
    codes: Vec<u8>,
    identity: Option<Identity>,
    infix: (usize, usize),
    /// Computed ahead ([`prefetch_global_identities`]) and not yet asked for: its first use is
    /// not counted as a reuse.
    fresh: bool,
}

const MEMO_GLOBAL: u8 = 0;
const MEMO_INFIX: u8 = 1;

impl IdentityMemo {
    fn clear(&mut self) {
        self.used = 0;
        self.rate = None;
    }

    /// Load the reference codes of `start..end` (ambiguous bases as `other`); the hash of
    /// them and of `query`.
    fn load(
        &mut self,
        reference: &ReferenceView<'_>,
        start: usize,
        end: usize,
        other: u8,
        query: &[u8],
    ) -> u64 {
        self.window.clear();
        self.window
            .extend((start..end).map(|pos| reference.code_at(pos).unwrap_or(other)));
        let hash = Self::hash(
            0x9E37_79B9_7F4A_7C15 ^ self.window.len() as u64,
            &self.window,
        );
        Self::hash(hash ^ query.len() as u64, query)
    }

    fn hash(mut hash: u64, codes: &[u8]) -> u64 {
        for chunk in codes.chunks(8) {
            let mut word = [0u8; 8];
            word[..chunk.len()].copy_from_slice(chunk);
            hash = (hash ^ u64::from_le_bytes(word)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            hash ^= hash >> 31;
        }
        hash
    }

    /// The position of the entry computed (or to be computed) on `query` and the loaded window.
    fn find_index(&self, kind: u8, query: &[u8], hash: u64) -> Option<usize> {
        self.entries[..self.used].iter().position(|e| {
            e.kind == kind && e.hash == hash && e.codes == self.window && e.query == query
        })
    }

    /// A new entry for `query` and the loaded window, by its position.
    fn store_index(&mut self, kind: u8, query: &[u8], hash: u64) -> usize {
        self.store(kind, query, hash);
        self.used - 1
    }

    /// A new entry for `query` and the loaded window.
    fn store(&mut self, kind: u8, query: &[u8], hash: u64) -> &mut MemoEntry {
        if self.used == self.entries.len() {
            self.entries.push(MemoEntry::default());
        }
        let entry = &mut self.entries[self.used];
        self.used += 1;
        entry.kind = kind;
        entry.hash = hash;
        entry.query.clear();
        entry.query.extend_from_slice(query);
        entry.codes.clear();
        entry.codes.extend_from_slice(&self.window);
        entry.fresh = false;
        entry
    }
}

impl MapProfile {
    pub fn add(&mut self, other: &Self) {
        self.total_reads += other.total_reads;
        self.mapped_reads += other.mapped_reads;
        self.emitted_records += other.emitted_records;
        self.total_query_seeds += other.total_query_seeds;
        self.total_seed_hits += other.total_seed_hits;
        self.candidate_groups += other.candidate_groups;
        self.candidates_before_filtering += other.candidates_before_filtering;
        self.candidates_after_filtering += other.candidates_after_filtering;
        self.identity_comparisons += other.identity_comparisons;
        self.identity_reused += other.identity_reused;
    }
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
struct CandidateKey {
    ref_id: u32,
    strand: i8,
    diag_bin: i64,
}

type CandidateMap = HashMap<CandidateKey, CandidateAccumulator, BuildHasherDefault<FastHasher>>;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct ChainKey {
    ref_id: u32,
    strand: i8,
}

type Interval = (usize, usize, usize, usize);
type FastExtensionChoice = (Interval, Identity, f64, i64);

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Anchor {
    q: u32,
    r: u32,
}

#[derive(Default)]
struct FastHasher(u64);

impl FastHasher {
    #[inline]
    fn add(&mut self, value: u64) {
        self.0 ^= value.wrapping_add(0x9E37_79B9_7F4A_7C15);
        self.0 = self.0.rotate_left(27).wrapping_mul(0x94D0_49BB_1331_11EB);
    }
}

impl Hasher for FastHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.0 ^ (self.0 >> 32)
    }

    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut chunks = bytes.chunks_exact(8);
        for chunk in &mut chunks {
            self.add(u64::from_ne_bytes(
                chunk.try_into().expect("8-byte hash chunk"),
            ));
        }
        let mut tail = 0u64;
        for (shift, byte) in chunks.remainder().iter().enumerate() {
            tail |= u64::from(*byte) << (shift * 8);
        }
        self.add(tail);
    }

    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.add(u64::from(i));
    }

    #[inline]
    fn write_i8(&mut self, i: i8) {
        self.add(i as i64 as u64);
    }

    #[inline]
    fn write_i64(&mut self, i: i64) {
        self.add(i as u64);
    }
}

#[derive(Clone, Debug)]
struct CandidateAccumulator {
    seed_count: usize,
    query_seed_start: usize,
    query_seed_end: usize,
    ref_seed_start: usize,
    ref_seed_end: usize,
    diag_sum: i128,
    diag_min: i64,
    diag_max: i64,
    last_q: Option<u32>,
}

#[derive(Clone, Copy, Debug)]
struct Candidate {
    ref_id: u32,
    strand: i8,
    diag: i64,
    seed_count: usize,
    score: i64,
    query_seed_start: usize,
    query_seed_end: usize,
    ref_seed_start: usize,
    ref_seed_end: usize,
}

#[derive(Clone, Copy, Debug)]
struct Identity {
    matches: usize,
    // Query/read bases compared or mapped. This is separate from the identity
    // denominator, which may include indel bases for gapped estimates.
    compared: usize,
    denom: usize,
    value: f64,
}

const LONG_READ_PRIMARY_EVAL_MIN: usize = 32;
const LONG_READ_PRIMARY_EVAL_MAX: usize = 128;
const LONG_READ_RESCUE_EVAL_MIN: usize = 128;
const LONG_READ_RESCUE_EVAL_MAX: usize = 512;
const LONG_READ_RESCUE_IDENTITY: f64 = 0.92;
const LONG_READ_EXTEND_XDROP: i32 = 80;
const LONG_READ_EXTEND_MAX_SIDE: usize = 10_000;
const FAST_EXTEND_MIN_FLANK_DENOM_FOR_FILTER: usize = 64;
// Minimum identity required of the *added* flank for a fast extension to be
// accepted. Anchored at the banded x-drop break-even point: with match +2 /
// mismatch -3 the alignment drifts positive above ~0.6 identity, so --extend
// keeps extending through noisy-but-homologous read ends down to ~60% identity
// and stops at non-homologous sequence. Fast-extend uses the same floor so it
// completes the same regions --extend would, while still rejecting
// non-homologous tails (random DNA is ~0.25 identity). Crucially this is
// decoupled from the core identity, so a noisy flank on a high-identity core is
// no longer rejected just for being noisier than the core.
const FAST_EXTEND_MIN_FLANK_IDENTITY: f64 = 0.60;
/// Largest alignment table computed in full; larger ones are banded.
const FULL_TABLE_MAX_CELLS: usize = 250_000;

#[derive(Clone, Copy, Debug, Default)]
struct DpCell {
    score: i32,
    matches: usize,
    compared: usize,
    denom: usize,
}

impl DpCell {
    /// The identity of the alignment that ends in this cell.
    fn identity(self) -> Identity {
        Identity {
            matches: self.matches,
            compared: self.compared,
            denom: self.denom,
            value: if self.denom == 0 {
                0.0
            } else {
                self.matches as f64 / self.denom as f64
            },
        }
    }
}

impl CandidateAccumulator {
    fn new(q: u32, diag: i64, k: usize) -> Self {
        Self {
            seed_count: 1,
            query_seed_start: q as usize,
            query_seed_end: q as usize + k,
            ref_seed_start: (diag + i64::from(q)).max(0) as usize,
            ref_seed_end: (diag + i64::from(q)).max(0) as usize + k,
            diag_sum: diag as i128,
            diag_min: diag,
            diag_max: diag,
            last_q: Some(q),
        }
    }

    fn add(&mut self, q: u32, diag: i64, k: usize) {
        if self.last_q == Some(q) {
            return;
        }
        self.seed_count += 1;
        self.query_seed_start = self.query_seed_start.min(q as usize);
        self.query_seed_end = self.query_seed_end.max(q as usize + k);
        let r = (diag + i64::from(q)).max(0) as usize;
        self.ref_seed_start = self.ref_seed_start.min(r);
        self.ref_seed_end = self.ref_seed_end.max(r + k);
        self.diag_sum += diag as i128;
        self.diag_min = self.diag_min.min(diag);
        self.diag_max = self.diag_max.max(diag);
        self.last_q = Some(q);
    }

    fn into_candidate(self, key: CandidateKey, k: usize, min_seeds: usize) -> Option<Candidate> {
        if self.seed_count < min_seeds {
            return None;
        }
        let diag = (self.diag_sum / self.seed_count as i128) as i64;
        let spread = self.diag_max - self.diag_min;
        let span = self.query_seed_end.saturating_sub(self.query_seed_start);
        let score = (self.seed_count * k + span) as i64 - spread.abs();
        Some(Candidate {
            ref_id: key.ref_id,
            strand: key.strand,
            diag,
            seed_count: self.seed_count,
            score,
            query_seed_start: self.query_seed_start,
            query_seed_end: self.query_seed_end,
            ref_seed_start: self.ref_seed_start,
            ref_seed_end: self.ref_seed_end,
        })
    }
}

pub fn map_read(
    read_id: &str,
    read: &[u8],
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
) -> Vec<Mapping> {
    let mut workspace = MappingWorkspace::default();
    map_read_with_workspace(read_id, read, index, params, profile, &mut workspace)
}

pub fn map_read_with_workspace(
    read_id: &str,
    read: &[u8],
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    workspace: &mut MappingWorkspace,
) -> Vec<Mapping> {
    map_read_with_qualities(read_id, read, &[], index, params, profile, workspace)
}

/// [`map_read_with_workspace`] for a read with its base qualities (Phred + 33, one per base;
/// empty when there are none), which only the base counts read
/// ([`RuntimeIndex::set_pileup_min_base_quality`]).
pub fn map_read_with_qualities(
    read_id: &str,
    read: &[u8],
    qualities: &[u8],
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    workspace: &mut MappingWorkspace,
) -> Vec<Mapping> {
    if read.is_empty() || params.top_n == 0 {
        return Vec::new();
    }

    let candidates = collect_candidates(read, index, params, profile, |_| true);

    profile.candidates_before_filtering += candidates.len() as u64;
    if candidates.is_empty() {
        return Vec::new();
    }
    // The candidates on counted genomes, the best of each, before selection drops any.
    let counted = if index.counts_pileup() && !params.long_read_chaining {
        counted_candidates(
            &candidates,
            |reference| index.counted_genome(reference),
            &mut workspace.counted_places,
        )
    } else {
        Vec::new()
    };
    let coded = CodedRead::new(read);
    let mut mappings = match marker_gene_read_parts(&candidates, read.len(), index, params) {
        Some(parts) => {
            let mut mappings = Vec::new();
            for part in parts {
                mappings.extend(select_mappings(
                    read_id, &coded, part, index, params, profile, workspace,
                ));
            }
            mappings.sort_unstable_by(mapping_order);
            mappings
        }
        None => select_mappings(
            read_id, &coded, candidates, index, params, profile, workspace,
        ),
    };
    profile.candidates_after_filtering += mappings.len() as u64;
    set_ranks(&mut mappings);
    if !counted.is_empty() && !mappings.is_empty() {
        add_to_pileup(
            &coded,
            qualities,
            &counted,
            &mappings,
            index,
            params,
            &mut workspace.pileup,
        );
    }
    mappings
}

/// No place among a read's counted candidates ([`MappingWorkspace::counted_places`]).
const NO_PLACE: u32 = u32::MAX;

/// The best-scored candidate on each counted genome (`genome_of` a reference), in the order in
/// which the genomes first come; of equally scored candidates the first. `places` (all
/// [`NO_PLACE`], or empty) finds a genome's candidate without searching the genomes found
/// before, whose number grows with the read's candidates; it is left all [`NO_PLACE`] again.
fn counted_candidates(
    candidates: &[Candidate],
    genome_of: impl Fn(u32) -> Option<u32>,
    places: &mut Vec<u32>,
) -> Vec<Candidate> {
    let mut best: Vec<(u32, Candidate)> = Vec::new();
    for candidate in candidates {
        let Some(genome) = genome_of(candidate.ref_id) else {
            continue;
        };
        let place = genome as usize;
        if places.len() <= place {
            places.resize(place + 1, NO_PLACE);
        }
        match places[place] {
            NO_PLACE => {
                places[place] =
                    u32::try_from(best.len()).expect("fewer counted genomes than u32::MAX");
                best.push((genome, *candidate));
            }
            kept => {
                let kept = &mut best[kept as usize].1;
                if kept.score < candidate.score {
                    *kept = *candidate;
                }
            }
        }
    }
    for &(genome, _) in &best {
        places[genome as usize] = NO_PLACE;
    }
    best.into_iter().map(|(_, candidate)| candidate).collect()
}

/// Add the read's stretch on each counted genome of its species to `pileup`.
///
/// A read counts for the species of its best mappings only (a read of another species seeds
/// conserved genes). Its stretch is the seed's diagonal extended as the mapper extends a
/// short read ([`refine_interval`]: through isolated mismatches, ends trimmed of mismatch
/// runs), so read and reference positions correspond one to one and no alignment is needed.
/// The stretch must pass the mapper's identity and mapped-fraction cutoffs; a read with an
/// insertion or deletion inside fails them or ends its stretch before it. Bases below the
/// quality cutoff are not read ([`RuntimeIndex::set_pileup_min_base_quality`]); `qualities`
/// are the read's, in its own orientation.
fn add_to_pileup(
    read: &CodedRead,
    qualities: &[u8],
    counted: &[Candidate],
    mappings: &[Mapping],
    index: &RuntimeIndex,
    params: MapParams,
    pileup: &mut PileupBuffer,
) {
    let best = mappings[0].score;
    for candidate in counted {
        let species = index
            .reference_candidate_groups(candidate.ref_id)
            .profile_taxon;
        if !mappings
            .iter()
            .take_while(|mapping| mapping.score == best)
            .any(|mapping| mapping.candidate_groups.profile_taxon == species)
        {
            continue;
        }
        let reference = index.reference(candidate.ref_id);
        let query = read.strand(candidate.strand);
        let (seed_start, seed_end) = if params.full_read_interval {
            (0, query.len())
        } else {
            (candidate.query_seed_start, candidate.query_seed_end)
        };
        let Some((qs, qe, rs, re)) = refine_interval(
            query,
            &reference,
            candidate.diag,
            seed_start,
            seed_end,
            params.extension_max_mismatches,
        ) else {
            continue;
        };
        debug_assert_eq!(qe - qs, re - rs);
        // A run of more than `extension_max_mismatches` mismatches stopped the extension where
        // more than that many bases are left past the stretch; fewer are a trimmed end.
        let run = params.extension_max_mismatches;
        let stopped_left = qs > run && rs > run;
        let stopped_right = query.len() - qe > run && reference.len() - re > run;
        if stopped_left {
            pileup.stops.push(PileupStop {
                ref_id: candidate.ref_id,
                position: rs as u32,
                right: false,
            });
        }
        if stopped_right {
            pileup.stops.push(PileupStop {
                ref_id: candidate.ref_id,
                position: re as u32,
                right: true,
            });
        }
        let start = pileup.differences.len();
        let (mut compared, mut differing) = (0usize, 0usize);
        let min_quality = index.pileup_min_base_quality;
        let checks_quality = min_quality > 0 && qualities.len() == query.len();
        let last = query.len().saturating_sub(1);
        for offset in 0..qe - qs {
            let Some(base) = reference.code_at(rs + offset) else {
                continue;
            };
            let at = qs + offset;
            let code = query[at];
            let low_quality = checks_quality && {
                // The read's own position: the reverse strand runs from its end.
                let own = if candidate.strand == 1 { at } else { last - at };
                qualities[own].saturating_sub(33) < min_quality
            };
            if code == OTHER_BASE || low_quality {
                pileup.differences.push(((rs + offset) as u32, OTHER_BASE));
                continue;
            }
            compared += 1;
            if code != base {
                differing += 1;
                pileup.differences.push(((rs + offset) as u32, code));
            }
        }
        let identity = 1.0 - differing as f64 / compared.max(1) as f64;
        if compared == 0
            || identity < params.min_identity
            || (compared as f64) < params.min_mapped_frac * query.len() as f64
        {
            pileup.differences.truncate(start);
            continue;
        }
        let (mut rs, mut re) = (rs, re);
        let window = index.pileup_stop_trim as usize;
        if window > 0 && (stopped_left || stopped_right) {
            // The stretch's mismatches, in reference order.
            let mismatches = || {
                pileup.differences[start..]
                    .iter()
                    .filter(|&&(_, code)| code != OTHER_BASE)
                    .map(|&(position, _)| position as usize)
            };
            if stopped_right {
                if let Some(first) = mismatches().find(|&position| position + window >= re) {
                    re = first;
                }
            }
            if stopped_left {
                if let Some(last) = mismatches()
                    .filter(|&position| position < re)
                    .take_while(|&position| position < rs + window)
                    .last()
                {
                    rs = last + 1;
                }
            }
            if rs >= re {
                pileup.differences.truncate(start);
                continue;
            }
            let kept: Vec<(u32, u8)> = pileup.differences[start..]
                .iter()
                .copied()
                .filter(|&(position, _)| (rs..re).contains(&(position as usize)))
                .collect();
            pileup.differences.truncate(start);
            pileup.differences.extend(kept);
        }
        pileup.stretches.push(PileupStretch {
            ref_id: candidate.ref_id,
            ref_start: rs as u32,
            len: (re - rs) as u32,
            differences_end: pileup.differences.len() as u32,
        });
    }
}

/// The candidates of a long read with a candidate on a marker gene, split by
/// the part of the read they cover, since one read can run over several
/// genes of a genome: candidates whose read intervals overlap by at least
/// half of the shorter interval, directly or through others, compete only
/// with each other. Candidates on other references join the parts they
/// overlap, so a read placed along a genome stays one part. `None` when this
/// does not apply or all candidates cover one part.
fn marker_gene_read_parts(
    candidates: &[Candidate],
    read_len: usize,
    index: &RuntimeIndex,
    params: MapParams,
) -> Option<Vec<Vec<Candidate>>> {
    if !params.long_read_chaining
        || candidates.len() < 2
        || !candidates
            .iter()
            .any(|candidate| index.is_marker_gene(candidate.ref_id))
    {
        return None;
    }
    let read_interval = |candidate: &Candidate| {
        if candidate.strand == 1 {
            (candidate.query_seed_start, candidate.query_seed_end)
        } else {
            (
                read_len - candidate.query_seed_end,
                read_len - candidate.query_seed_start,
            )
        }
    };
    let intervals: Vec<(usize, usize)> = candidates.iter().map(read_interval).collect();
    let mut order: Vec<usize> = (0..candidates.len()).collect();
    order.sort_unstable_by_key(|&i| intervals[i]);
    // Union-find over the candidates; only intervals still open at a start
    // can overlap it.
    let mut parent: Vec<usize> = (0..candidates.len()).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut open: Vec<usize> = Vec::new();
    for &i in &order {
        let (start, end) = intervals[i];
        open.retain(|&j| intervals[j].1 > start);
        for &j in &open {
            let (other_start, other_end) = intervals[j];
            let overlap = end.min(other_end).saturating_sub(start.max(other_start));
            let shorter = (end - start).min(other_end - other_start);
            if 2 * overlap >= shorter {
                let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                parent[a.max(b)] = a.min(b);
            }
        }
        open.push(i);
    }
    let mut part_of_root: HashMap<usize, usize> = HashMap::new();
    let mut parts: Vec<Vec<Candidate>> = Vec::new();
    for (i, candidate) in candidates.iter().enumerate() {
        let next = parts.len();
        let part = *part_of_root.entry(root(&mut parent, i)).or_insert(next);
        if part == next {
            parts.push(Vec::new());
        }
        parts[part].push(*candidate);
    }
    (parts.len() > 1).then_some(parts)
}

/// Mappings of a read from its candidates: score-ratio selection,
/// evaluation, long-read rescue and the top-n limit. Each mapping records
/// whether candidates were left out.
#[allow(clippy::too_many_arguments)]
fn select_mappings(
    read_id: &str,
    read: &CodedRead,
    candidates: Vec<Candidate>,
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    workspace: &mut MappingWorkspace,
) -> Vec<Mapping> {
    workspace.edit_distance.memo.clear();
    workspace.edit_distance.memo.hits = 0;
    let mappings =
        select_mappings_inner(read_id, read, candidates, index, params, profile, workspace);
    profile.identity_reused += workspace.edit_distance.memo.hits;
    mappings
}

#[allow(clippy::too_many_arguments)]
fn select_mappings_inner(
    read_id: &str,
    read: &CodedRead,
    mut candidates: Vec<Candidate>,
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    workspace: &mut MappingWorkspace,
) -> Vec<Mapping> {
    candidates.sort_unstable_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then_with(|| {
                index
                    .reference_tie_rank(a.ref_id)
                    .cmp(&index.reference_tie_rank(b.ref_id))
            })
            .then_with(|| a.ref_id.cmp(&b.ref_id))
            .then_with(|| a.diag.cmp(&b.diag))
    });
    let best_score = candidates[0].score.max(1) as f64;
    let second_score = candidates.get(1).map(|c| c.score).unwrap_or(0);
    let primary_limit = candidate_eval_limit(params);
    order_tied_candidates_by_taxon(
        &mut candidates,
        primary_limit,
        index,
        &mut workspace.candidate_selection.profile_groups,
    );

    let mut mappings = Vec::new();
    let mut evaluated = vec![false; candidates.len()];
    let primary_indices =
        select_score_ranked_candidates(&candidates, best_score, params.score_ratio, primary_limit);
    let mut candidate_evaluation_limited = score_ranked_candidate_limit_reached(
        &candidates,
        best_score,
        params.score_ratio,
        primary_indices.len(),
    );
    let mut rescue_evaluates_beyond_score_ratio = false;
    // The candidates of the genomes first in the sample's order (below) depend only on which the
    // primary limit admits: known now, and evaluated after the primary ones.
    let evaluate_leading = candidate_evaluation_limited && index.has_tie_ranks();
    let leading_indices = if evaluate_leading {
        let mut admitted = vec![false; candidates.len()];
        for &i in &primary_indices {
            admitted[i] = true;
        }
        leading_candidate_indices(&candidates, &mut admitted, index, params, best_score)
    } else {
        Vec::new()
    };
    let ahead: Vec<usize> = primary_indices
        .iter()
        .chain(&leading_indices)
        .copied()
        .collect();
    prefetch_global_identities(
        read,
        &candidates,
        &ahead,
        index,
        params,
        &mut workspace.edit_distance,
    );
    for index_in_candidates in primary_indices {
        evaluated[index_in_candidates] = true;
        if let Some(mapping) = evaluate_candidate(
            read_id,
            read,
            &candidates[index_in_candidates],
            index,
            params,
            second_score,
            profile,
            &mut workspace.edit_distance,
        ) {
            mappings.push(mapping);
        }
    }

    // The best candidate of each of the genomes first in the sample's order is evaluated as well
    // ([`leading_candidate_indices`]).
    if evaluate_leading {
        for &i in &leading_indices {
            evaluated[i] = true;
            if let Some(mapping) = evaluate_candidate(
                read_id,
                read,
                &candidates[i],
                index,
                params,
                second_score,
                profile,
                &mut workspace.edit_distance,
            ) {
                mappings.push(mapping);
            }
        }
        let min_score = best_score * params.score_ratio;
        candidate_evaluation_limited = candidates
            .iter()
            .zip(&evaluated)
            .any(|(c, seen)| !seen && c.score as f64 >= min_score);
    }

    if should_rescue_long_read(&mappings, params) {
        rescue_evaluates_beyond_score_ratio = true;
        let rescue_limit = long_read_rescue_eval_limit(params).min(candidates.len());
        let mut evaluated_count = evaluated.iter().filter(|seen| **seen).count();
        // The next candidates not yet evaluated, up to the limit: all evaluated, so their
        // global distances are computed ahead.
        let mut rescue_indices = Vec::new();
        for index_in_candidates in 0..candidates.len() {
            if evaluated_count >= rescue_limit {
                break;
            }
            if evaluated[index_in_candidates] {
                continue;
            }
            evaluated[index_in_candidates] = true;
            evaluated_count += 1;
            rescue_indices.push(index_in_candidates);
        }
        prefetch_global_identities(
            read,
            &candidates,
            &rescue_indices,
            index,
            params,
            &mut workspace.edit_distance,
        );
        for &index_in_candidates in &rescue_indices {
            if let Some(mapping) = evaluate_candidate(
                read_id,
                read,
                &candidates[index_in_candidates],
                index,
                params,
                second_score,
                profile,
                &mut workspace.edit_distance,
            ) {
                mappings.push(mapping);
            }
        }
        // Rescue continues beyond the primary cap. If it exhausts all
        // candidates, the earlier primary boundary is no longer incomplete.
        candidate_evaluation_limited =
            evaluated_count >= rescue_limit && evaluated.iter().any(|seen| !seen);
    }
    mappings.sort_unstable_by(mapping_order);
    mappings.dedup_by(|a, b| {
        a.ref_id == b.ref_id
            && a.ref_start == b.ref_start
            && a.ref_end == b.ref_end
            && a.strand == b.strand
    });
    let mut candidate_boundary = if candidate_evaluation_limited {
        unevaluated_candidate_boundary(
            &candidates,
            &evaluated,
            &mappings,
            index,
            (!rescue_evaluates_beyond_score_ratio).then_some(best_score * params.score_ratio),
            &mut workspace.candidate_selection,
        )
    } else {
        CandidateBoundary::COMPLETE
    };
    let leveled = if params.long_read_chaining && params.level_long_reads {
        let part = level_long_read_mappings(read, index, params, profile, &mut mappings, workspace);
        mappings.sort_unstable_by(mapping_order);
        part
    } else {
        None
    };
    // The top-n cut keeps the genomes that fit this read best, so a genome is seen only on the
    // reads it fits well, and looks closer to the sample than it is. The best mapping of each
    // of the sample's leading genomes is kept on every read, however many genomes fit it better.
    let mut kept_leading: Vec<Mapping> = Vec::new();
    if mappings.len() > params.top_n && index.reference_leading.is_some() {
        for mapping in &mappings {
            if index.reference_is_leading(mapping.ref_index)
                && !kept_leading.iter().any(|kept| {
                    kept.candidate_groups.terminal_taxon == mapping.candidate_groups.terminal_taxon
                })
            {
                kept_leading.push(mapping.clone());
            }
        }
    }
    candidate_boundary = candidate_boundary.union(retain_taxon_diverse_mappings(
        &mut mappings,
        params.top_n,
        &mut workspace.candidate_selection,
    ));
    for leading in kept_leading {
        if !mappings.iter().any(|kept| {
            kept.candidate_groups.terminal_taxon == leading.candidate_groups.terminal_taxon
        }) {
            mappings.push(leading);
        }
    }
    if let Some((from, to)) = leveled {
        // The leveled mappings already span the read's part; only the others are extended.
        let len = read.len();
        let (mut done, mut rest): (Vec<Mapping>, Vec<Mapping>) =
            std::mem::take(&mut mappings).into_iter().partition(|m| {
                let (start, end) = if m.strand == 1 {
                    (m.query_start, m.query_end)
                } else {
                    (
                        len.saturating_sub(m.query_end),
                        len.saturating_sub(m.query_start),
                    )
                };
                start >= from
                    && end <= to
                    && m.score == m.adjusted_score
                    && retained_support_score(m) == 0
            });
        if params.long_read_extension == LongReadExtension::Retained {
            extend_retained_long_read_mappings(read, index, params, profile, &mut rest, workspace);
        }
        done.append(&mut rest);
        mappings = done;
        dedup_mappings_preserve_order(&mut mappings);
        mappings.sort_unstable_by(mapping_order);
    } else if params.long_read_extension == LongReadExtension::Retained {
        extend_retained_long_read_mappings(read, index, params, profile, &mut mappings, workspace);
        dedup_mappings_preserve_order(&mut mappings);
        // Extension re-scores each mapping in place, so the pre-extension
        // ordering may no longer be best-first. Re-sort so the reported
        // primary (rank 1) is the highest-scoring reference after extension.
        mappings.sort_unstable_by(mapping_order);
    }
    if !candidate_boundary.is_complete() {
        for mapping in &mut mappings {
            mapping.candidate_boundary = mapping.candidate_boundary.union(candidate_boundary);
        }
    }
    mappings
}

/// Order the candidates that tie in seed score at the evaluation limit so
/// that the limit admits taxa not yet among the higher-scored candidates
/// first: one candidate for each such taxon, then the rest, each in the
/// given order. `candidates` are sorted by descending score.
fn order_tied_candidates_by_taxon(
    candidates: &mut [Candidate],
    limit: usize,
    index: &RuntimeIndex,
    seen: &mut FastU32Set,
) {
    let (Some(last), Some(next)) = (
        limit.checked_sub(1).and_then(|last| candidates.get(last)),
        candidates.get(limit),
    ) else {
        return;
    };
    if last.score != next.score {
        return;
    }
    let score = last.score;
    let start = candidates.partition_point(|candidate| candidate.score > score);
    let end = candidates.partition_point(|candidate| candidate.score >= score);
    let taxon = |candidate: &Candidate| {
        index
            .reference_candidate_groups(candidate.ref_id)
            .profile_taxon
    };
    seen.clear();
    seen.extend(candidates[..start].iter().map(taxon));
    let (mut leading, mut rest): (Vec<Candidate>, Vec<Candidate>) = candidates[start..end]
        .iter()
        .partition(|candidate| seen.insert(taxon(candidate)));
    leading.append(&mut rest);
    candidates[start..end].copy_from_slice(&leading);
}

fn dedup_mappings_preserve_order(mappings: &mut Vec<Mapping>) {
    let mut seen = HashMap::with_capacity(mappings.len());
    let mut retained = Vec::with_capacity(mappings.len());
    for mapping in mappings.drain(..) {
        let key = (
            mapping.ref_id.clone(),
            mapping.ref_start,
            mapping.ref_end,
            mapping.strand,
        );
        if let Some(&index) = seen.get(&key) {
            if is_better_duplicate(&mapping, &retained[index]) {
                retained[index] = mapping;
            }
        } else {
            seen.insert(key, retained.len());
            retained.push(mapping);
        }
    }
    *mappings = retained;
}

fn is_better_duplicate(candidate: &Mapping, current: &Mapping) -> bool {
    candidate
        .mapped_bases
        .cmp(&current.mapped_bases)
        .then_with(|| interval_span_mapping(candidate).cmp(&interval_span_mapping(current)))
        .then_with(|| candidate.identity.total_cmp(&current.identity))
        .then_with(|| candidate.score.cmp(&current.score))
        .is_gt()
}

fn interval_span_mapping(mapping: &Mapping) -> usize {
    (mapping.ref_end as usize).saturating_sub(mapping.ref_start as usize)
}

fn interval_ref_span(interval: Interval) -> usize {
    interval.3.saturating_sub(interval.2)
}

fn interval_query_span(interval: Interval) -> usize {
    interval.1.saturating_sub(interval.0)
}

#[allow(clippy::too_many_arguments)]
fn evaluate_candidate(
    read_id: &str,
    read: &CodedRead,
    candidate: &Candidate,
    index: &RuntimeIndex,
    params: MapParams,
    second_score: i64,
    profile: &mut MapProfile,
    edit_distance: &mut EditDistanceWorkspace,
) -> Option<Mapping> {
    let reference = index.reference(candidate.ref_id);
    let query = read.strand(candidate.strand);
    let interval = if params.long_read_chaining {
        chain_interval(query.len(), reference.len(), candidate, false)
    } else {
        let (seed_start, seed_end) = if params.full_read_interval {
            (0, query.len())
        } else {
            (candidate.query_seed_start, candidate.query_seed_end)
        };
        refine_interval(
            query,
            &reference,
            candidate.diag,
            seed_start,
            seed_end,
            params.extension_max_mismatches,
        )
    };
    interval.and_then(|interval| {
        evaluate_candidate_interval(
            read_id,
            read,
            query,
            &reference,
            candidate,
            params,
            second_score,
            interval,
            index,
            profile,
            edit_distance,
        )
    })
}

#[allow(clippy::too_many_arguments)]
fn evaluate_candidate_interval(
    read_id: &str,
    read: &CodedRead,
    query: &[u8],
    reference: &ReferenceView<'_>,
    candidate: &Candidate,
    params: MapParams,
    second_score: i64,
    interval: (usize, usize, usize, usize),
    index: &RuntimeIndex,
    profile: &mut MapProfile,
    edit_distance: &mut EditDistanceWorkspace,
) -> Option<Mapping> {
    let (mut interval, mut ident, mut mapped_frac, mut passes) = evaluate_interval_identity(
        read,
        query,
        reference,
        interval,
        params,
        profile,
        edit_distance,
    );
    if params.long_read_chaining
        && index.is_marker_gene(candidate.ref_id)
        && should_attempt_long_read_extension(ident, passes, params)
    {
        (interval, ident) = extend_into_marker_gene(
            query,
            reference,
            interval,
            ident,
            params,
            profile,
            edit_distance,
        );
        mapped_frac = ident.compared as f64 / read.len() as f64;
        passes = params.no_identity_filter
            || (ident.compared > 0
                && ident.value >= params.min_identity
                && mapped_frac >= params.min_mapped_frac);
    }
    if params.long_read_chaining
        && params.long_read_extension == LongReadExtension::Candidate
        && should_attempt_long_read_extension(ident, passes, params)
    {
        let extended =
            extend_long_read_interval(query, reference, interval, params.ignore_n, false);
        if extended != interval {
            let (extended_interval, extended_ident, extended_mapped_frac, extended_passes) =
                evaluate_interval_identity(
                    read,
                    query,
                    reference,
                    extended,
                    params,
                    profile,
                    edit_distance,
                );
            if should_use_extended_interval(
                ident,
                passes,
                extended_ident,
                extended_passes,
                extended_mapped_frac,
            ) {
                interval = extended_interval;
                ident = extended_ident;
                mapped_frac = extended_mapped_frac;
                passes = extended_passes;
            }
        }
    }
    let kept = passes
        || length_rescues(&ident, params)
        || (params.long_read_chaining
            && index.is_marker_gene(candidate.ref_id)
            && aligns_over_half_of_marker_gene(&ident, reference.len(), params));
    if !kept {
        return None;
    }
    let score = mapping_score(
        candidate.score,
        ident,
        mapped_frac,
        params.long_read_chaining,
    );
    let (qs, qe, rs, re) = interval;
    Some(Mapping {
        read_id: read_id.to_string(),
        ref_id: index.reference_id(candidate.ref_id).to_string(),
        ref_index: candidate.ref_id,
        ref_start: rs as u32,
        ref_end: re as u32,
        identity: ident.value,
        read_len: read.len(),
        mapped_bases: ident.compared,
        mate_ref_status: MateRefStatus::NotApplicable,
        strand: candidate.strand,
        seed_count: candidate.seed_count,
        score,
        second_score,
        rank: 0,
        num_mappings: 0,
        matched_bases: ident.matches,
        query_start: qs,
        query_end: qe,
        pair_score: 0,
        adjusted_score: score,
        template_length: 0,
        pair_status: PairStatus::Single,
        mate_number: 0,
        pair_id: 0,
        candidate_groups: index.reference_candidate_groups(candidate.ref_id),
        candidate_boundary: CandidateBoundary::COMPLETE,
        tie_rank: index.reference_tie_rank(candidate.ref_id),
    })
}

fn extend_retained_long_read_mappings(
    read: &CodedRead,
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    mappings: &mut [Mapping],
    workspace: &mut MappingWorkspace,
) {
    if !params.long_read_chaining {
        return;
    }
    for mapping in mappings {
        let ref_id = mapping.ref_index;
        let reference = index.reference(ref_id);
        let query = read.strand(mapping.strand);
        let interval = (
            mapping.query_start,
            mapping.query_end,
            mapping.ref_start as usize,
            mapping.ref_end as usize,
        );
        if interval.0 >= interval.1 || interval.2 >= interval.3 {
            continue;
        }
        let projections = fast_extension_projections(query.len(), reference.len(), interval);
        if projections.is_empty() {
            continue;
        }
        let base = Identity {
            matches: mapping.matched_bases,
            compared: mapping.mapped_bases,
            denom: identity_denom(mapping.identity, mapping.matched_bases),
            value: mapping.identity,
        };
        let mut best_extension: Option<FastExtensionChoice> = None;
        for extended in projections {
            if interval_ref_span(extended) < interval_ref_span(interval)
                || interval_query_span(extended) < interval_query_span(interval)
            {
                continue;
            }
            let ident = projected_flank_identity(
                query, &reference, interval, extended, base, params, profile, workspace,
            );
            let mapped_frac = ident.compared as f64 / read.len() as f64;
            let passes = params.no_identity_filter
                || (ident.compared > 0
                    && ident.value >= params.min_identity
                    && mapped_frac >= params.min_mapped_frac);
            if !should_use_fast_extended_interval(base, ident, passes, mapped_frac, params) {
                continue;
            }
            let score =
                long_read_mapping_score(retained_support_score(mapping), ident, mapped_frac);
            if best_extension
                .as_ref()
                .map(|(_, prev_ident, prev_mapped_frac, prev_score)| {
                    score > *prev_score
                        || (score == *prev_score
                            && (ident.value, mapped_frac) > (prev_ident.value, *prev_mapped_frac))
                })
                .unwrap_or(true)
            {
                best_extension = Some((extended, ident, mapped_frac, score));
            }
        }
        let Some((extended, ident, _mapped_frac, score)) = best_extension else {
            continue;
        };
        let (qs, qe, rs, re) = extended;
        mapping.query_start = qs;
        mapping.query_end = qe;
        mapping.ref_start = rs as u32;
        mapping.ref_end = re as u32;
        mapping.identity = ident.value;
        mapping.mapped_bases = ident.compared;
        mapping.matched_bases = ident.matches;
        mapping.score = score;
        mapping.adjusted_score = score;
    }
}

fn evaluate_interval_identity(
    read: &CodedRead,
    query: &[u8],
    reference: &ReferenceView<'_>,
    interval: (usize, usize, usize, usize),
    params: MapParams,
    profile: &mut MapProfile,
    edit_distance: &mut EditDistanceWorkspace,
) -> ((usize, usize, usize, usize), Identity, f64, bool) {
    let (qs, qe, rs, re) = interval;
    let ident = identity(
        &query[qs..qe],
        reference,
        rs,
        re,
        params.ignore_n,
        params.identity_mode,
        params.fast_long_read_identity,
        edit_distance,
    );
    profile.identity_comparisons += 1;
    let mapped_frac = ident.compared as f64 / read.len() as f64;
    let passes = params.no_identity_filter
        || (ident.compared > 0
            && ident.value >= params.min_identity
            && mapped_frac >= params.min_mapped_frac);
    (interval, ident, mapped_frac, passes)
}

fn should_attempt_long_read_extension(ident: Identity, passes: bool, params: MapParams) -> bool {
    passes
        || params.no_identity_filter
        || (ident.compared > 0 && ident.value + 0.05 >= params.min_identity)
}

fn should_use_extended_interval(
    base: Identity,
    base_passes: bool,
    extended: Identity,
    extended_passes: bool,
    extended_mapped_frac: f64,
) -> bool {
    if !extended_passes {
        return false;
    }
    if !base_passes {
        return true;
    }
    extended.compared > base.compared && extended_mapped_frac.is_finite()
}

/// Long-read length rescue: a mapping that misses `min_mapped_frac` is still
/// admitted when its absolute mapped length clears `min_mapped_len` (set only
/// for the Ont preset) and it still meets the identity cutoff. This mirrors the
/// profiler's length-OR-fraction coverage gate so that large, low-fraction
/// long-read hits survive to profiling. Returns false when `min_mapped_len` is
/// `None` (Illumina), leaving the fraction-only gate unchanged.
fn length_rescues(ident: &Identity, params: MapParams) -> bool {
    ident.compared > 0
        && ident.value >= params.min_identity
        && params
            .min_mapped_len
            .is_some_and(|min_len| ident.compared >= min_len)
}

/// A long read on a marker gene is also kept when it aligns to more than half
/// of the gene, so that a read longer than a short gene can count on it.
fn aligns_over_half_of_marker_gene(ident: &Identity, gene_len: usize, params: MapParams) -> bool {
    ident.compared > 0 && ident.value >= params.min_identity && 2 * ident.compared > gene_len
}

fn should_use_fast_extended_interval(
    base: Identity,
    extended: Identity,
    extended_passes: bool,
    extended_mapped_frac: f64,
    params: MapParams,
) -> bool {
    // Two gates, no longer tied to the core identity:
    //  1. should_use_extended_interval — the extension must add mapped bases and
    //     the extended mapping must still satisfy the read-level identity/coverage
    //     filters (this rejects large non-homologous tails outright).
    //  2. fast_extension_flank_passes — the *added* flank must be clearly
    //     homologous, so we never glue on a short non-homologous tail that slips
    //     under the read-level filter.
    should_use_extended_interval(base, true, extended, extended_passes, extended_mapped_frac)
        && fast_extension_flank_passes(base, extended, params.min_identity)
}

fn fast_extension_flank_passes(base: Identity, extended: Identity, min_identity: f64) -> bool {
    let added_denom = extended.denom.saturating_sub(base.denom);
    if added_denom < FAST_EXTEND_MIN_FLANK_DENOM_FOR_FILTER {
        // Tiny flank: trust the read-level filter rather than a noisy local estimate.
        return true;
    }
    let added_matches = extended.matches.saturating_sub(base.matches);
    let flank_identity = added_matches as f64 / added_denom as f64;
    // Demand a little more on high-identity datasets, but never below the x-drop
    // break-even floor (~0.6). Decoupled from base.value so noisy ONT read ends
    // on a clean core are still accepted.
    let min_flank_identity = (min_identity - 0.30).max(FAST_EXTEND_MIN_FLANK_IDENTITY);
    flank_identity >= min_flank_identity
}

/// Extends an alignment interval at both ends with a banded x-drop alignment of
/// the read flanks. `within_reference` bounds each read flank by the reference
/// bases left on its side, as for a gene that the read runs past.
fn extend_long_read_interval(
    query: &[u8],
    reference: &ReferenceView<'_>,
    interval: (usize, usize, usize, usize),
    ignore_n: bool,
    within_reference: bool,
) -> (usize, usize, usize, usize) {
    let (mut qs, mut qe, mut rs, mut re) = interval;
    let bound = |query_bases: usize, reference_bases: usize| {
        let bases = if within_reference {
            query_bases.min(reference_bases.saturating_add(extension_slack(reference_bases)))
        } else {
            query_bases
        };
        bases.min(LONG_READ_EXTEND_MAX_SIDE)
    };
    let left_q = bound(qs, rs);
    let left_r = rs.min(left_q.saturating_add(extension_slack(left_q)));
    if left_q > 0 && left_r > 0 {
        let query_left: Vec<u8> = query[qs - left_q..qs].iter().rev().copied().collect();
        let reference_left = reference_codes(reference, rs - left_r, rs, true);
        let (q_ext, r_ext) = banded_xdrop_extend(
            &query_left,
            &reference_left,
            ignore_n,
            LONG_READ_EXTEND_XDROP,
        );
        qs -= q_ext;
        rs -= r_ext;
    }

    let reference_right = reference.len().saturating_sub(re);
    let right_q = bound(query.len().saturating_sub(qe), reference_right);
    let right_r = reference_right.min(right_q.saturating_add(extension_slack(right_q)));
    if right_q > 0 && right_r > 0 {
        let reference_right = reference_codes(reference, re, re + right_r, false);
        let (q_ext, r_ext) = banded_xdrop_extend(
            &query[qe..qe + right_q],
            &reference_right,
            ignore_n,
            LONG_READ_EXTEND_XDROP,
        );
        qe += q_ext;
        re += r_ext;
    }
    (qs, qe, rs, re)
}

fn project_full_query_interval(
    query_len: usize,
    ref_len: usize,
    interval: (usize, usize, usize, usize),
) -> Option<(usize, usize, usize, usize)> {
    let (qs, qe, rs, re) = interval;
    if qs >= qe || rs >= re || query_len == 0 {
        return None;
    }
    let q_span = qe - qs;
    let r_span = re - rs;
    if q_span == 0 || r_span == 0 {
        return None;
    }
    let right_q = query_len.saturating_sub(qe);
    let left_r = scale_query_to_ref(qs, q_span, r_span).min(qs + fast_projection_slack(qs));
    let right_r =
        scale_query_to_ref(right_q, q_span, r_span).min(right_q + fast_projection_slack(right_q));
    let projected = (
        0,
        query_len,
        rs.saturating_sub(left_r),
        re.saturating_add(right_r).min(ref_len),
    );
    if projected.2 >= projected.3 || projected == interval {
        None
    } else {
        Some(projected)
    }
}

fn fast_extension_projections(
    query_len: usize,
    ref_len: usize,
    interval: (usize, usize, usize, usize),
) -> Vec<(usize, usize, usize, usize)> {
    let mut projections = Vec::with_capacity(2);
    if let Some(projected) = project_full_query_interval(query_len, ref_len, interval) {
        projections.push(projected);
    }
    if let Some(projected) = project_equal_query_interval(query_len, ref_len, interval) {
        if !projections.contains(&projected) {
            projections.push(projected);
        }
    }
    projections
}

fn project_equal_query_interval(
    query_len: usize,
    ref_len: usize,
    interval: (usize, usize, usize, usize),
) -> Option<(usize, usize, usize, usize)> {
    let (qs, qe, rs, re) = interval;
    if qs >= qe || rs >= re || query_len == 0 {
        return None;
    }
    let right_q = query_len.saturating_sub(qe);
    let left_r = qs.min(rs);
    let right_r = right_q.min(ref_len.saturating_sub(re));
    let projected = (0, query_len, rs - left_r, re + right_r);
    if projected.2 >= projected.3 || projected == interval {
        None
    } else {
        Some(projected)
    }
}

fn fast_projection_slack(query_bases: usize) -> usize {
    query_bases / 10 + 64
}

/// Identity of a long-read extension flank. Unlike [`identity`]/[`gapped_identity`],
/// this never takes the `n == m` ungapped shortcut: extension flanks are short but
/// indel-rich (noisy ONT read ends), and an ungapped comparison goes out of frame
/// after the first indel and reports a near-random identity — which made
/// fast-extend reject legitimate flanks and leave the mapped region incomplete.
fn flank_identity(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    ref_end: usize,
    ignore_n: bool,
    mode: IdentityMode,
    fast_long_read_identity: bool,
    workspace: &mut EditDistanceWorkspace,
) -> Identity {
    match mode {
        // The user explicitly opted out of gap handling.
        IdentityMode::Ungapped => ungapped_identity(query, reference, ref_start, ref_end, ignore_n),
        IdentityMode::Gapped => {
            if query.is_empty() || ref_end <= ref_start {
                return ungapped_identity(query, reference, ref_start, ref_end, ignore_n);
            }
            if fast_long_read_identity && query.len().max(ref_end - ref_start) > 512 {
                fast_edit_identity(query, reference, ref_start, ref_end, ignore_n, workspace)
            } else {
                banded_gapped_identity(query, reference, ref_start, ref_end, ignore_n)
            }
        }
    }
}

fn projected_flank_identity(
    query: &[u8],
    reference: &ReferenceView<'_>,
    base_interval: (usize, usize, usize, usize),
    projected_interval: (usize, usize, usize, usize),
    base: Identity,
    params: MapParams,
    profile: &mut MapProfile,
    workspace: &mut MappingWorkspace,
) -> Identity {
    let (base_qs, base_qe, base_rs, base_re) = base_interval;
    let (proj_qs, proj_qe, proj_rs, proj_re) = projected_interval;
    let mut matches = base.matches;
    let mut compared = base.compared;
    let mut denom = base.denom;

    if proj_qs < base_qs || proj_rs < base_rs {
        let q_start = proj_qs.min(base_qs);
        let q_end = base_qs.min(query.len());
        let r_start = proj_rs.min(base_rs);
        let r_end = base_rs.min(reference.len());
        if q_start < q_end || r_start < r_end {
            let ident = flank_identity(
                &query[q_start..q_end],
                reference,
                r_start,
                r_end,
                params.ignore_n,
                params.identity_mode,
                params.fast_long_read_identity,
                &mut workspace.edit_distance,
            );
            profile.identity_comparisons += 1;
            matches += ident.matches;
            compared += ident.compared;
            denom += ident.denom;
        }
    }

    if base_qe < proj_qe || base_re < proj_re {
        let q_start = base_qe.min(query.len());
        let q_end = proj_qe.min(query.len());
        let r_start = base_re.min(reference.len());
        let r_end = proj_re.min(reference.len());
        if q_start < q_end || r_start < r_end {
            let ident = flank_identity(
                &query[q_start..q_end],
                reference,
                r_start,
                r_end,
                params.ignore_n,
                params.identity_mode,
                params.fast_long_read_identity,
                &mut workspace.edit_distance,
            );
            profile.identity_comparisons += 1;
            matches += ident.matches;
            compared += ident.compared;
            denom += ident.denom;
        }
    }

    Identity {
        matches,
        compared: compared.min(query.len()),
        denom,
        value: if denom == 0 {
            0.0
        } else {
            matches as f64 / denom as f64
        },
    }
}

fn identity_denom(identity: f64, matches: usize) -> usize {
    if identity > 0.0 && identity.is_finite() {
        ((matches as f64) / identity).round().max(matches as f64) as usize
    } else {
        matches
    }
}

/// The alignment of a long read on a marker gene extended into the gene: both
/// strobes of a seed must lie inside a gene, so the seeds stop short of its
/// ends. Each end follows the read for as long as it keeps matching (banded
/// x-drop) and is kept when that flank aligns at the identity cutoff.
fn extend_into_marker_gene(
    query: &[u8],
    reference: &ReferenceView<'_>,
    interval: (usize, usize, usize, usize),
    ident: Identity,
    params: MapParams,
    profile: &mut MapProfile,
    edit_distance: &mut EditDistanceWorkspace,
) -> ((usize, usize, usize, usize), Identity) {
    let (qs, qe, rs, re) = interval;
    let (ext_qs, ext_qe, ext_rs, ext_re) =
        extend_long_read_interval(query, reference, interval, params.ignore_n, true);
    let mut flank = |q: std::ops::Range<usize>, r: std::ops::Range<usize>| {
        if q.is_empty() && r.is_empty() {
            return None;
        }
        let flank = flank_identity(
            &query[q],
            reference,
            r.start,
            r.end,
            params.ignore_n,
            params.identity_mode,
            params.fast_long_read_identity,
            edit_distance,
        );
        profile.identity_comparisons += 1;
        (flank.compared > 0 && flank.value >= params.min_identity).then_some(flank)
    };
    let (mut start, mut end, mut joined) = ((qs, rs), (qe, re), ident);
    for (side, flank) in [
        (0, flank(ext_qs..qs, ext_rs..rs)),
        (1, flank(qe..ext_qe, re..ext_re)),
    ] {
        let Some(flank) = flank else {
            continue;
        };
        if side == 0 {
            start = (ext_qs, ext_rs);
        } else {
            end = (ext_qe, ext_re);
        }
        joined.matches += flank.matches;
        joined.compared += flank.compared;
        joined.denom += flank.denom;
    }
    joined.value = if joined.denom == 0 {
        0.0
    } else {
        joined.matches as f64 / joined.denom as f64
    };
    ((start.0, end.0, start.1, end.1), joined)
}

fn extension_slack(query_bases: usize) -> usize {
    query_bases / 5 + 128
}

/// Code of a base that is not A, C, G or T.
const OTHER_BASE: u8 = 4;

/// The read base code of a [`PileupBuffer`] difference where the read has no A, C, G or T, or
/// a base below the quality cutoff.
pub const PILEUP_NO_BASE: u8 = OTHER_BASE;

/// A reference whose bases the run does not count ([`RuntimeIndex::set_pileup_references`]).
pub const NOT_COUNTED: u32 = u32::MAX;

/// A read as base codes on both strands, [`OTHER_BASE`] where a base is not
/// A, C, G or T. A read is coded once; every comparison with a reference
/// reads these codes.
#[derive(Default)]
struct CodedRead {
    forward: Vec<u8>,
    reverse: Vec<u8>,
}

impl CodedRead {
    fn new(read: &[u8]) -> Self {
        let mut coded = Self::default();
        coded.fill(read);
        coded
    }

    /// Code `read` into this storage.
    fn fill(&mut self, read: &[u8]) {
        self.forward.clear();
        self.forward.extend(
            read.iter()
                .map(|&base| base_code(base).unwrap_or(OTHER_BASE)),
        );
        self.reverse.clear();
        self.reverse.extend(self.forward.iter().rev().map(|&code| {
            if code == OTHER_BASE {
                OTHER_BASE
            } else {
                3 - code
            }
        }));
    }

    fn len(&self) -> usize {
        self.forward.len()
    }

    /// The codes of the read on `strand`: 1 forward, -1 reverse complement.
    fn strand(&self, strand: i8) -> &[u8] {
        if strand == 1 {
            &self.forward
        } else {
            &self.reverse
        }
    }
}

/// A read base code as an option, `None` for [`OTHER_BASE`].
#[inline]
fn known_code(code: u8) -> Option<u8> {
    (code != OTHER_BASE).then_some(code)
}

/// Base codes of `start..end` of a reference, backwards when `reverse`, for
/// [`banded_xdrop_extend`].
fn reference_codes(
    reference: &ReferenceView<'_>,
    start: usize,
    end: usize,
    reverse: bool,
) -> Vec<u8> {
    let code = |pos| reference.code_at(pos).unwrap_or(OTHER_BASE);
    if reverse {
        (start..end).rev().map(code).collect()
    } else {
        (start..end).map(code).collect()
    }
}

/// The query and reference bases of the best-scoring alignment of a prefix of
/// `query` with a prefix of `reference` (base codes), stopping once a whole row
/// falls `xdrop` below the best. The end is free, so the band holds only the
/// drift of indels: 96 bases, or 5 % of the longer sequence. Each row keeps
/// its cells by their offset from the diagonal, one sentinel at each end.
fn banded_xdrop_extend(
    query: &[u8],
    reference: &[u8],
    ignore_n: bool,
    xdrop: i32,
) -> (usize, usize) {
    let n = query.len();
    let m = reference.len();
    if n == 0 || m == 0 {
        return (0, 0);
    }
    let band = (n.max(m) / 20).max(96).min(n.max(m)).max(16);
    let impossible = i32::MIN / 4;
    let score = |q: u8, r: u8| {
        if q == r && q != OTHER_BASE {
            2
        } else if ignore_n && (q == OTHER_BASE || r == OTHER_BASE) {
            0
        } else {
            -3
        }
    };
    // Cell (i, j) sits at 1 + j + band - i.
    let mut prev = vec![impossible; 2 * band + 3];
    let mut curr = prev.clone();
    for j in 0..=m.min(band) {
        prev[1 + j + band] = -2 * j as i32;
    }
    let mut best_score = 0i32;
    let mut best = (0usize, 0usize);

    for i in 1..=n {
        let start = i.saturating_sub(band);
        let end = (i + band).min(m);
        if start > end {
            break;
        }
        curr.fill(impossible);
        let mut row_best = impossible;
        for j in start..=end {
            let cell = 1 + j + band - i;
            let value = if j == 0 {
                -2 * i as i32
            } else {
                let diagonal = prev[cell] + score(query[i - 1], reference[j - 1]);
                let deletion = prev[cell + 1] - 2;
                let insertion = curr[cell - 1] - 2;
                diagonal.max(deletion).max(insertion)
            };
            curr[cell] = value;
            row_best = row_best.max(value);
            if value > best_score {
                best_score = value;
                best = (i, j);
            }
        }
        if row_best < best_score - xdrop {
            break;
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    best
}

fn mapping_score(
    candidate_score: i64,
    ident: Identity,
    mapped_frac: f64,
    long_read_chaining: bool,
) -> i64 {
    if !long_read_chaining {
        return candidate_score;
    }
    long_read_mapping_score(candidate_score.clamp(0, 100_000), ident, mapped_frac)
}

fn long_read_mapping_score(support_score: i64, ident: Identity, mapped_frac: f64) -> i64 {
    let identity_score = (ident.value * 10_000_000.0).round() as i64;
    let coverage_score = (mapped_frac * 1_000_000.0).round() as i64;
    identity_score + coverage_score + ident.matches as i64 + support_score
}

fn retained_support_score(mapping: &Mapping) -> i64 {
    let identity_score = (mapping.identity * 10_000_000.0).round() as i64;
    let coverage_score =
        (mapping.mapped_bases as f64 / mapping.read_len as f64 * 1_000_000.0).round() as i64;
    (mapping.score - identity_score - coverage_score - mapping.matched_bases as i64)
        .clamp(0, 100_000)
}

fn mapping_order(a: &Mapping, b: &Mapping) -> std::cmp::Ordering {
    b.score
        .cmp(&a.score)
        .then_with(|| b.mapped_bases.cmp(&a.mapped_bases))
        .then_with(|| b.identity.total_cmp(&a.identity))
        .then_with(|| a.tie_rank.cmp(&b.tie_rank))
        .then_with(|| a.ref_id.cmp(&b.ref_id))
}

/// The genomes (most-specific candidate endpoints) that hold one of the
/// best-seeded candidates of `read`, each once, in `out`. The genome a read
/// comes from is among them on nearly every read, a relative only where the
/// two share the read's seeds; counted over a sample of reads, this orders the
/// genomes by how well the sample's reads seed them
/// ([`RuntimeIndex::set_terminal_group_tie_ranks`]). No alignment is made.
pub fn best_seeded_groups(
    read: &[u8],
    index: &RuntimeIndex,
    params: MapParams,
    out: &mut Vec<u32>,
) {
    out.clear();
    if read.is_empty() {
        return;
    }
    let mut profile = MapProfile::default();
    let candidates = collect_candidates(read, index, params, &mut profile, |_| true);
    let Some(best) = candidates.iter().map(|c| c.score).max() else {
        return;
    };
    // With leveled long reads, a long read's best-seeded genomes are those in the best band of
    // chain scores, not only those with the single best score.
    let banded = params.long_read_chaining && params.level_long_reads;
    out.extend(
        candidates
            .iter()
            .filter(|c| {
                if banded {
                    chain_score_band(c.score, best) == 0
                } else {
                    c.score == best
                }
            })
            .map(|c| index.reference_candidate_groups(c.ref_id).terminal_taxon),
    );
    out.sort_unstable();
    out.dedup();
}

/// The references that hold one of the best-seeded candidates of `read`, each once, in
/// `out` (as [`best_seeded_groups`], by reference instead of by endpoint).
pub fn best_seeded_references(
    read: &[u8],
    index: &RuntimeIndex,
    params: MapParams,
    out: &mut Vec<u32>,
) {
    out.clear();
    if read.is_empty() {
        return;
    }
    let mut profile = MapProfile::default();
    let candidates = collect_candidates(read, index, params, &mut profile, |_| true);
    let Some(best) = candidates.iter().map(|c| c.score).max() else {
        return;
    };
    out.extend(
        candidates
            .iter()
            .filter(|c| c.score == best)
            .map(|c| c.ref_id),
    );
    out.sort_unstable();
    out.dedup();
}

fn candidate_eval_limit(params: MapParams) -> usize {
    if params.long_read_chaining {
        params
            .top_n
            .saturating_mul(4)
            .clamp(LONG_READ_PRIMARY_EVAL_MIN, LONG_READ_PRIMARY_EVAL_MAX)
    } else {
        params.top_n.saturating_mul(4).max(16)
    }
}

fn long_read_rescue_eval_limit(params: MapParams) -> usize {
    let default = params
        .top_n
        .saturating_mul(24)
        .clamp(LONG_READ_RESCUE_EVAL_MIN, LONG_READ_RESCUE_EVAL_MAX);
    params
        .long_read_rescue_limit
        .map(|limit| default.min(limit.max(1)))
        .unwrap_or(default)
}

fn select_score_ranked_candidates(
    candidates: &[Candidate],
    best_score: f64,
    score_ratio: f64,
    limit: usize,
) -> Vec<usize> {
    let min_score = best_score * score_ratio;
    let mut selected = Vec::with_capacity(limit.min(candidates.len()));
    for (i, candidate) in candidates.iter().enumerate() {
        if (candidate.score as f64) < min_score {
            break;
        }
        selected.push(i);
        if selected.len() >= limit {
            break;
        }
    }
    selected
}

#[inline]
fn score_ranked_candidate_limit_reached(
    candidates: &[Candidate],
    best_score: f64,
    score_ratio: f64,
    selected: usize,
) -> bool {
    let min_score = best_score * score_ratio;
    candidates
        .get(selected)
        .is_some_and(|candidate| candidate.score as f64 >= min_score)
}

fn unevaluated_candidate_boundary(
    candidates: &[Candidate],
    evaluated: &[bool],
    mappings: &[Mapping],
    index: &RuntimeIndex,
    min_candidate_score: Option<f64>,
    selection: &mut CandidateSelectionWorkspace,
) -> CandidateBoundary {
    selection.profile_groups.clear();
    selection.terminal_groups.clear();
    for mapping in mappings {
        selection
            .profile_groups
            .insert(mapping.candidate_groups.profile_taxon);
        selection
            .terminal_groups
            .insert(mapping.candidate_groups.terminal_taxon);
    }

    let mut boundary = CandidateBoundary::COMPLETE;
    for (candidate, seen) in candidates.iter().zip(evaluated) {
        if *seen || min_candidate_score.is_some_and(|minimum| (candidate.score as f64) < minimum) {
            continue;
        }
        let groups = index.reference_candidate_groups(candidate.ref_id);
        if !selection.profile_groups.contains(&groups.profile_taxon) {
            boundary = boundary.with_profile_incomplete();
        }
        if !selection.terminal_groups.contains(&groups.terminal_taxon) {
            boundary = boundary.with_terminal_incomplete();
        }
        if boundary.bits() == CandidateBoundary::VALID_BITS {
            break;
        }
    }
    boundary
}

/// Keep a bounded set that represents taxonomic diversity before spending any
/// remaining slots on repeated positional placements. Input and output remain
/// in their original best-first order.
fn retain_taxon_diverse_mappings(
    mappings: &mut Vec<Mapping>,
    top_n: usize,
    selection: &mut CandidateSelectionWorkspace,
) -> CandidateBoundary {
    let mut boundary = mappings
        .iter()
        .fold(CandidateBoundary::COMPLETE, |boundary, mapping| {
            boundary.union(mapping.candidate_boundary)
        });
    if mappings.len() <= top_n {
        return boundary;
    }
    if top_n == 0 {
        mappings.clear();
        return boundary
            .with_profile_incomplete()
            .with_terminal_incomplete();
    }

    selection.selected.clear();
    selection.selected.resize(mappings.len(), false);
    selection.profile_groups.clear();
    selection.terminal_groups.clear();
    let mut selected_count = 0usize;

    // First preserve the best mapping for every community-profile endpoint.
    for (index, mapping) in mappings.iter().enumerate() {
        let group = mapping.candidate_groups.profile_taxon;
        if selection.profile_groups.contains(&group) {
            continue;
        }
        if selected_count == top_n {
            boundary = boundary.with_profile_incomplete();
            continue;
        }
        selection.profile_groups.insert(group);
        selection.selected[index] = true;
        selected_count += 1;
    }

    // Then preserve most-specific endpoints (notably strains) in the slots
    // left after broader profile diversity has been represented.
    for (index, mapping) in mappings.iter().enumerate() {
        if selection.selected[index] {
            selection
                .terminal_groups
                .insert(mapping.candidate_groups.terminal_taxon);
        }
    }
    for (index, mapping) in mappings.iter().enumerate() {
        let group = mapping.candidate_groups.terminal_taxon;
        if selection.terminal_groups.contains(&group) {
            continue;
        }
        if selected_count == top_n {
            boundary = boundary.with_terminal_incomplete();
            continue;
        }
        selection.terminal_groups.insert(group);
        selection.selected[index] = true;
        selected_count += 1;
    }

    // Preserve the historical best-position ordering for any capacity that
    // taxonomic representatives did not consume.
    if selected_count < top_n {
        for selected in &mut selection.selected {
            if !*selected {
                *selected = true;
                selected_count += 1;
                if selected_count == top_n {
                    break;
                }
            }
        }
    }

    let mut index = 0usize;
    mappings.retain(|_| {
        let keep = selection.selected[index];
        index += 1;
        keep
    });
    boundary
}

fn should_rescue_long_read(mappings: &[Mapping], params: MapParams) -> bool {
    if !params.long_read_chaining || !params.long_read_rescue {
        return false;
    }
    let rescue_threshold = params.min_identity.max(LONG_READ_RESCUE_IDENTITY);
    mappings
        .iter()
        .map(|mapping| mapping.identity)
        .max_by(f64::total_cmp)
        .is_none_or(|best_identity| best_identity < rescue_threshold)
}

fn collect_candidates<F>(
    read: &[u8],
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    mut accept: F,
) -> Vec<Candidate>
where
    F: FnMut(SeedOccurrence) -> bool,
{
    if params.long_read_chaining {
        return collect_chained_candidates(read, index, params, profile, accept);
    }

    let rc = revcomp(read);
    let k = index.header().k;
    let mut groups: CandidateMap =
        HashMap::with_capacity_and_hasher(512, BuildHasherDefault::default());
    for (query, strand) in [(read, 1i8), (rc.as_slice(), -1i8)] {
        let query_seeds = seeds_with_strobe_start_distance(
            query,
            index.header().k,
            index.header().w,
            index.header().seed_mode,
            index.header().strobe_start_dist,
            index.header().randstrobe_hash(),
            index.header().seed_thinning(),
        );
        let stride = params.query_seed_stride.max(1);
        let mut used_query_seeds = 0u64;
        for (seed_idx, seed) in query_seeds.into_iter().enumerate() {
            if seed_idx % stride != 0 {
                continue;
            }
            used_query_seeds += 1;
            let occs = index.lookup(seed.hash);
            for occ in occs.iter() {
                profile.total_seed_hits += 1;
                if !accept(occ) {
                    continue;
                }
                let diag = i64::from(occ.pos) - i64::from(seed.pos);
                let key = CandidateKey {
                    ref_id: occ.ref_id,
                    strand,
                    diag_bin: diag_bin(diag, params.diag_bin_size),
                };
                groups
                    .entry(key)
                    .and_modify(|acc| acc.add(seed.pos, diag, k))
                    .or_insert_with(|| CandidateAccumulator::new(seed.pos, diag, k));
            }
        }
        profile.total_query_seeds += used_query_seeds;
    }
    profile.candidate_groups += groups.len() as u64;
    groups
        .into_iter()
        .filter_map(|(key, acc)| acc.into_candidate(key, k, params.min_seeds))
        .collect()
}

fn collect_chained_candidates<F>(
    read: &[u8],
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    mut accept: F,
) -> Vec<Candidate>
where
    F: FnMut(SeedOccurrence) -> bool,
{
    let rc = revcomp(read);
    let mut hits = Vec::new();
    for (query, strand) in [(read, 1i8), (rc.as_slice(), -1i8)] {
        let query_seeds = seeds_with_strobe_start_distance(
            query,
            index.header().k,
            index.header().w,
            index.header().seed_mode,
            index.header().strobe_start_dist,
            index.header().randstrobe_hash(),
            index.header().seed_thinning(),
        );
        let stride = params.query_seed_stride.max(1);
        let mut used_query_seeds = 0u64;
        for (seed_idx, seed) in query_seeds.into_iter().enumerate() {
            if seed_idx % stride != 0 {
                continue;
            }
            used_query_seeds += 1;
            let occs = index.lookup(seed.hash);
            for occ in occs.iter() {
                profile.total_seed_hits += 1;
                if !accept(occ) {
                    continue;
                }
                let key = ChainKey {
                    ref_id: occ.ref_id,
                    strand,
                };
                hits.push((
                    key,
                    Anchor {
                        q: seed.pos,
                        r: occ.pos,
                    },
                ));
            }
        }
        profile.total_query_seeds += used_query_seeds;
    }
    chain_hit_groups(
        &mut hits,
        index.header().k,
        read.len(),
        |ref_id| index.chain_min_seeds(ref_id, params.min_seeds),
        profile,
    )
}

fn prepare_mate_rescue_hits(
    read: &[u8],
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    workspace: &mut MateRescueWorkspace,
) {
    workspace.forward_hits.clear();
    workspace.reverse_hits.clear();
    revcomp_into(read, &mut workspace.reverse_complement);
    workspace.coded.fill(read);

    collect_rescue_seed_hits(read, index, params, profile, &mut workspace.forward_hits);
    collect_rescue_seed_hits(
        &workspace.reverse_complement,
        index,
        params,
        profile,
        &mut workspace.reverse_hits,
    );
}

fn collect_rescue_seed_hits(
    query: &[u8],
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    output: &mut Vec<RescueSeedHit>,
) {
    let query_seeds = seeds_with_strobe_start_distance(
        query,
        index.header().k,
        index.header().w,
        index.header().seed_mode,
        index.header().strobe_start_dist,
        index.header().randstrobe_hash(),
        index.header().seed_thinning(),
    );
    let stride = params.query_seed_stride.max(1);
    let mut used_query_seeds = 0u64;
    for (seed_index, seed) in query_seeds.into_iter().enumerate() {
        if seed_index % stride != 0 {
            continue;
        }
        used_query_seeds += 1;
        for occurrence in index.lookup(seed.hash).iter() {
            profile.total_seed_hits += 1;
            output.push(RescueSeedHit {
                query_pos: seed.pos,
                occurrence,
            });
        }
    }
    profile.total_query_seeds += used_query_seeds;
}

fn collect_cached_rescue_candidates(
    read_len: usize,
    ref_id: u32,
    window_start: usize,
    window_end: usize,
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    workspace: &mut MateRescueWorkspace,
) -> Vec<Candidate> {
    let k = index.header().k;
    if params.long_read_chaining {
        let mut chain_hits = Vec::new();
        for (hits, strand) in [
            (workspace.forward_hits.as_slice(), 1i8),
            (workspace.reverse_hits.as_slice(), -1i8),
        ] {
            for hit in hits {
                let occurrence = hit.occurrence;
                if occurrence.ref_id != ref_id
                    || !(window_start..window_end).contains(&(occurrence.pos as usize))
                {
                    continue;
                }
                let anchor = Anchor {
                    q: hit.query_pos,
                    r: occurrence.pos,
                };
                chain_hits.push((ChainKey { ref_id, strand }, anchor));
            }
        }
        return chain_hit_groups(
            &mut chain_hits,
            k,
            read_len,
            |ref_id| index.chain_min_seeds(ref_id, params.min_seeds),
            profile,
        );
    }

    let mut groups: CandidateMap =
        HashMap::with_capacity_and_hasher(512, BuildHasherDefault::default());
    for (hits, strand) in [
        (workspace.forward_hits.as_slice(), 1i8),
        (workspace.reverse_hits.as_slice(), -1i8),
    ] {
        for hit in hits {
            let occurrence = hit.occurrence;
            if occurrence.ref_id != ref_id
                || !(window_start..window_end).contains(&(occurrence.pos as usize))
            {
                continue;
            }
            let diag = i64::from(occurrence.pos) - i64::from(hit.query_pos);
            let key = CandidateKey {
                ref_id,
                strand,
                diag_bin: diag_bin(diag, params.diag_bin_size),
            };
            groups
                .entry(key)
                .and_modify(|acc| acc.add(hit.query_pos, diag, k))
                .or_insert_with(|| CandidateAccumulator::new(hit.query_pos, diag, k));
        }
    }
    profile.candidate_groups += groups.len() as u64;
    groups
        .into_iter()
        .filter_map(|(key, acc)| acc.into_candidate(key, k, params.min_seeds))
        .collect()
}

/// Long-read candidates from seed hits: the hits are grouped by reference and strand by sorting
/// one list, since a noisy read hits thousands of references once or twice, and only groups of
/// at least `min_seeds(reference)` hits are chained.
fn chain_hit_groups(
    hits: &mut [(ChainKey, Anchor)],
    k: usize,
    read_len: usize,
    min_seeds: impl Fn(u32) -> usize,
    profile: &mut MapProfile,
) -> Vec<Candidate> {
    hits.sort_unstable_by_key(|(key, _)| (key.ref_id, key.strand));
    let mut candidates = Vec::new();
    let mut anchors = Vec::new();
    for group in hits.chunk_by(|a, b| a.0 == b.0) {
        profile.candidate_groups += 1;
        let min_seeds = min_seeds(group[0].0.ref_id);
        if group.len() < min_seeds {
            continue;
        }
        anchors.clear();
        anchors.extend(group.iter().map(|(_, anchor)| *anchor));
        candidates.extend(chain_anchors(
            group[0].0,
            &mut anchors,
            k,
            read_len,
            min_seeds,
        ));
    }
    candidates
}

fn chain_anchors(
    key: ChainKey,
    anchors: &mut Vec<Anchor>,
    k: usize,
    read_len: usize,
    min_seeds: usize,
) -> Option<Candidate> {
    if anchors.len() < min_seeds {
        return None;
    }
    anchors.sort_unstable_by_key(|anchor| (anchor.q, anchor.r));
    anchors.dedup();

    let n = anchors.len();
    if n < min_seeds {
        return None;
    }
    let max_prev = 128usize;
    let max_gap = read_len.saturating_mul(2).clamp(2_000, 50_000) as u32;
    let mut scores = vec![k as i64; n];
    let mut lengths = vec![1usize; n];
    let mut predecessors = vec![None; n];
    // The highest score of the anchors up to each. No step adds more than `k`, and an anchor
    // takes a predecessor only on a strictly higher score: once the highest score of the anchors
    // still to look back at, plus `k`, does not exceed the anchor's score, none of them can be
    // taken, and the look-back stops. The chains are those of the full look-back; on a read's
    // collinear anchors it stops after two or three instead of up to `max_prev`.
    let mut highest = vec![0i64; n];
    let mut best = 0usize;

    for i in 0..n {
        let anchor_i = anchors[i];
        let lower = i.saturating_sub(max_prev);
        for j in (lower..i).rev() {
            if highest[j] + k as i64 <= scores[i] {
                break;
            }
            let anchor_j = anchors[j];
            if anchor_j.q >= anchor_i.q || anchor_j.r >= anchor_i.r {
                continue;
            }
            let dq = anchor_i.q - anchor_j.q;
            if dq > max_gap {
                break;
            }
            let dr = anchor_i.r - anchor_j.r;
            if dr > max_gap {
                continue;
            }
            let gap_diff = dq.abs_diff(dr) as i64;
            let gap = dq.max(dr) as i64;
            let penalty = gap_diff / 4 + gap / 5000;
            let step = k as i64 - penalty;
            if step <= 0 {
                continue;
            }
            let score = scores[j] + step;
            if score > scores[i] {
                scores[i] = score;
                lengths[i] = lengths[j] + 1;
                predecessors[i] = Some(j);
            }
        }
        highest[i] = if i == 0 {
            scores[i]
        } else {
            highest[i - 1].max(scores[i])
        };
        if scores[i] > scores[best] || (scores[i] == scores[best] && lengths[i] > lengths[best]) {
            best = i;
        }
    }

    if lengths[best] < min_seeds {
        return None;
    }

    let mut chain = Vec::with_capacity(lengths[best]);
    let mut cursor = Some(best);
    while let Some(i) = cursor {
        chain.push(anchors[i]);
        cursor = predecessors[i];
    }
    chain.reverse();

    let first = chain.first().copied()?;
    let last = chain.last().copied()?;
    let query_seed_start = first.q as usize;
    let query_seed_end = (last.q as usize + k).min(read_len);
    let ref_seed_start = first.r as usize;
    let ref_seed_end = last.r as usize + k;
    let diag_sum = chain
        .iter()
        .map(|anchor| i128::from(anchor.r) - i128::from(anchor.q))
        .sum::<i128>();
    let diag = (diag_sum / chain.len() as i128) as i64;
    let q_span = query_seed_end.saturating_sub(query_seed_start) as i64;
    let r_span = ref_seed_end.saturating_sub(ref_seed_start) as i64;
    let span_bonus = q_span.min(r_span).min(read_len as i64);
    let drift = (q_span - r_span).abs();
    let score = scores[best] + span_bonus / 8 - drift / 4;

    Some(Candidate {
        ref_id: key.ref_id,
        strand: key.strand,
        diag,
        seed_count: chain.len(),
        score,
        query_seed_start,
        query_seed_end,
        ref_seed_start,
        ref_seed_end,
    })
}

/// The genomes of each species that the sample's genome order puts first: each keeps its best
/// mapping on every read it maps to, however many genomes fit the read better.
const LEADING_GENOMES: usize = 4;

/// Seed-chain scores of a long read that differ by less than a twentieth of
/// the read's best score fall in one band: the chains of one read on genomes
/// that are identical along it differ by that much in which seeds the index
/// holds, so the difference says nothing about which genome the read is from.
#[inline]
fn chain_score_band(score: i64, best: i64) -> i64 {
    let best = best.max(1);
    ((best - score).max(0) * 20) / best
}

/// Fewest edits between the whole `query` and any stretch of the reference
/// codes (an infix of them: neither end of the reference is charged), with the
/// number of reference codes up to the end of the best stretch (the first of
/// the best). The Myers bit-vector recurrence of
/// [`exact_bitvector_edit_distance`] with a top row of zeros.
fn infix_bitvector_edit_distance<I>(
    query: &[u8],
    reference_codes: I,
    workspace: &mut EditDistanceWorkspace,
) -> (usize, usize)
where
    I: IntoIterator<Item = u8>,
{
    debug_assert!(!query.is_empty());
    const WORD_BITS: usize = u64::BITS as usize;
    let word_count = query.len().div_ceil(WORD_BITS);
    for masks in &mut workspace.peq {
        masks.resize(word_count, 0);
        masks.fill(0);
    }
    for (position, &code) in query.iter().enumerate() {
        if let Some(code) = known_code(code) {
            workspace.peq[usize::from(code)][position / WORD_BITS] |=
                1u64 << (position % WORD_BITS);
        }
    }
    let tail_bits = query.len() % WORD_BITS;
    let tail_mask = if tail_bits == 0 {
        u64::MAX
    } else {
        (1u64 << tail_bits) - 1
    };
    let last_word = word_count - 1;
    let score_bit = 1u64 << ((query.len() - 1) % WORD_BITS);
    workspace.positive.resize(word_count, u64::MAX);
    workspace.positive.fill(u64::MAX);
    workspace.positive[last_word] = tail_mask;
    workspace.negative.resize(word_count, 0);
    workspace.negative.fill(0);

    let mut score = query.len();
    let (mut best, mut best_end) = (score, 0usize);
    for (column, reference_code) in reference_codes.into_iter().enumerate() {
        let eq = &workspace.peq[usize::from(reference_code)];
        let mut add_carry = false;
        // The top row is zero everywhere: nothing is carried into the first limb.
        let mut positive_shift_carry = 0u64;
        let mut negative_shift_carry = 0u64;
        for word in 0..word_count {
            let positive = workspace.positive[word];
            let negative = workspace.negative[word];
            let equality = eq[word];
            let vertical = equality | negative;
            let (sum, carry1) = (equality & positive).overflowing_add(positive);
            let (sum, carry2) = sum.overflowing_add(u64::from(add_carry));
            add_carry = carry1 || carry2;
            let horizontal = (sum ^ positive) | equality;
            let positive_horizontal = negative | !(horizontal | positive);
            let negative_horizontal = positive & horizontal;
            if word == last_word {
                if positive_horizontal & score_bit != 0 {
                    score += 1;
                } else if negative_horizontal & score_bit != 0 {
                    score -= 1;
                }
            }
            let next_positive_carry = positive_horizontal >> (WORD_BITS - 1);
            let next_negative_carry = negative_horizontal >> (WORD_BITS - 1);
            let shifted_positive = (positive_horizontal << 1) | positive_shift_carry;
            let shifted_negative = (negative_horizontal << 1) | negative_shift_carry;
            positive_shift_carry = next_positive_carry;
            negative_shift_carry = next_negative_carry;
            let mask = if word == last_word {
                tail_mask
            } else {
                u64::MAX
            };
            workspace.positive[word] = (shifted_negative | !(vertical | shifted_positive)) & mask;
            workspace.negative[word] = (shifted_positive & vertical) & mask;
        }
        if score < best {
            best = score;
            best_end = column + 1;
        }
    }
    (best, best_end)
}

/// The edit distance of [`exact_bitvector_edit_distance`] (`infix` false) or of
/// [`infix_bitvector_edit_distance`] (`infix` true, with the first column of the best), computed
/// on a band of diagonals only, and exact all the same.
///
/// A path with at most `k` edits stays within `k` of the diagonals it starts and ends on, so only
/// those cells are computed (Ukkonen's band), 64 query rows at a time (Myers 1999, the block
/// algorithm). Cells left out above the band are taken one larger every column, and rows that
/// join below it one larger every row: never smaller than they are. A distance of at most `k` is
/// then exact (its path lies in the band), and a larger result means more than `k` edits: `k`
/// doubles until the distance fits. It starts at `hint` (edits per base, from the read's
/// previous alignment) with a margin, else at the length difference plus [`BAND_START`] of the
/// length: a hint only sets how fast the result comes, never what it is.
fn banded_edit_distance(
    query: &[u8],
    codes: &[u8],
    infix: bool,
    hint: Option<f64>,
    workspace: &mut EditDistanceWorkspace,
) -> (usize, usize) {
    debug_assert!(!query.is_empty() && !codes.is_empty());
    let (m, n) = (query.len(), codes.len());
    load_query_masks(query, workspace);
    let most = if infix { m } else { m.max(n) };
    let start = if infix {
        m.saturating_sub(n)
    } else {
        m.abs_diff(n)
    };
    let first_k = match hint {
        Some(rate) => {
            start.max((rate * BAND_HINT_MARGIN * m.max(n) as f64) as usize) + BAND_HINT_PAD
        }
        None => start + (m.max(n) as f64 * BAND_START) as usize + 32,
    };
    let mut k = first_k;
    loop {
        k = k.min(most);
        if let Some(found) = banded_pass(m, codes, k, infix, workspace) {
            return found;
        }
        if k == most {
            // Unreachable: no distance exceeds `most`.
            debug_assert!(false, "a band of {k} edits failed");
            return if infix {
                infix_bitvector_edit_distance(query, codes.iter().copied(), workspace)
            } else {
                (
                    exact_bitvector_edit_distance(query, codes.iter().copied(), workspace),
                    n,
                )
            };
        }
        k = if hint.is_some() {
            ((k as f64 * BAND_GROWTH) as usize).max(k + 1)
        } else {
            k * 2
        };
    }
}

/// The share of the length a band starts with when nothing hints at the distance.
const BAND_START: f64 = 0.12;

/// A hinted edits-per-base rate is taken this much larger, and the band this many edits wider.
const BAND_HINT_MARGIN: f64 = 1.15;
const BAND_HINT_PAD: usize = 24;

/// A hinted band too narrow for the distance grows by this factor. Only the speed depends on
/// where a band starts and how fast it grows, never the result.
const BAND_GROWTH: f64 = 2.0;

/// Query-position masks of `query` for A, C, G, T (and none for ambiguous codes).
fn load_query_masks(query: &[u8], workspace: &mut EditDistanceWorkspace) {
    let word_count = query.len().div_ceil(64);
    for masks in &mut workspace.peq {
        masks.resize(word_count, 0);
        masks.fill(0);
    }
    for (position, &code) in query.iter().enumerate() {
        if let Some(code) = known_code(code) {
            workspace.peq[usize::from(code)][position / 64] |= 1u64 << (position % 64);
        }
    }
}

/// Myers' column step on one 64-row word of a wide integer: the vertical deltas `pv`/`mv`
/// advance by a reference code with equality mask `eq`; the addition's carry and the bits
/// shifted out pass on to the next word. Returns the horizontal deltas (before the shift).
#[inline(always)]
fn myers_word(
    pv: &mut u64,
    mv: &mut u64,
    eq: u64,
    carry: &mut u64,
    shift_positive: &mut u64,
    shift_negative: &mut u64,
) -> (u64, u64) {
    let xv = eq | *mv;
    let wide = u128::from(eq & *pv) + u128::from(*pv) + u128::from(*carry);
    *carry = (wide >> 64) as u64;
    let xh = ((wide as u64) ^ *pv) | eq;
    let ph = *mv | !(xh | *pv);
    let mh = *pv & xh;
    let ph_shifted = (ph << 1) | *shift_positive;
    let mh_shifted = (mh << 1) | *shift_negative;
    *shift_positive = ph >> 63;
    *shift_negative = mh >> 63;
    *pv = mh_shifted | !(xv | ph_shifted);
    *mv = ph_shifted & xv;
    (ph, mh)
}

/// One pass of [`banded_edit_distance`] for at most `k` edits: the distance (and for an infix the
/// first column of the best) when it is at most `k`.
///
/// Computed: the blocks of 64 rows that can hold a cell of a path with at most `k` edits. A
/// path's cells hold at most `k`, and so does a cell plus the least it still costs to reach the
/// last row (rows left over columns left). Blocks join below while the bottom row of the lowest
/// holds at most `k + 1` (a path reaches the rows below through it, in this column or
/// diagonally from the one before), and leave below once all their cells exceed `k`; blocks
/// leave above once every cell exceeds `k` with that cost added, or lies off Ukkonen's band. An
/// infix path may start in any column of the top row: until no later start can stay within `k`,
/// no block leaves above. The cells of a path within `k` are then always computed and exact
/// (induction along the path); the others are never smaller than they are. Only the values at
/// the bottom of the first and the last block are kept: a block's rows add up its deltas.
fn banded_pass(
    m: usize,
    codes: &[u8],
    k: usize,
    infix: bool,
    workspace: &mut EditDistanceWorkspace,
) -> Option<(usize, usize)> {
    const WORD: usize = 64;
    let (rows, columns, k) = (m as i64, codes.len() as i64, k as i64);
    let delta = columns - rows;
    // The diagonals (column - row) a path of at most k edits can use.
    let (low, high) = if infix {
        if -delta > k {
            return None;
        }
        (-k, delta + k)
    } else {
        if delta.abs() > k {
            return None;
        }
        let spare = (k - delta.abs()) / 2;
        (delta.min(0) - spare, delta.max(0) + spare)
    };
    let final_block = (m - 1) / WORD;
    let score_bit = 1u64 << ((m - 1) % WORD);
    let tail_mask = if m.is_multiple_of(WORD) {
        u64::MAX
    } else {
        (1u64 << (m % WORD)) - 1
    };
    let bottom_row = |block: usize| m.min((block + 1) * WORD) as i64;
    let block_rows = |block: usize| bottom_row(block) - (block * WORD) as i64;
    let mask = |block: usize| {
        if block == final_block {
            tail_mask
        } else {
            u64::MAX
        }
    };
    let out_bit = |block: usize| {
        if block == final_block {
            score_bit
        } else {
            1u64 << 63
        }
    };
    let step = |ph: u64, mh: u64, block: usize| {
        let bit = out_bit(block);
        i64::from(ph & bit != 0) - i64::from(mh & bit != 0)
    };
    let EditDistanceWorkspace {
        peq,
        positive,
        negative,
        ..
    } = workspace;
    positive.resize(final_block + 1, 0);
    negative.resize(final_block + 1, 0);
    // The rise from the row above a block to its bottom row.
    let rise = |pv: u64, mv: u64, block: usize| {
        let mask = mask(block);
        i64::from((pv & mask).count_ones()) - i64::from((mv & mask).count_ones())
    };
    // Column 0 holds the row numbers; below row k + 1 no path of at most k edits starts.
    let mut first = 0usize;
    let mut last = (rows.min(k + 1).max(1) - 1) as usize / WORD;
    for block in 0..=last {
        positive[block] = mask(block);
        negative[block] = 0;
    }
    let mut top = bottom_row(first);
    let mut bottom = bottom_row(last);
    let (mut best, mut best_end) = (rows, 0usize);
    for (index, &code) in codes.iter().enumerate() {
        let column = index as i64 + 1;
        let eq_column = &peq[usize::from(code)];
        // Above the band the row rises by one a column (the top row of an infix stays 0).
        let mut carry = 0u64;
        let mut shift_positive = u64::from(!(infix && first == 0));
        let mut shift_negative = 0u64;
        let (ph, mh) = myers_word(
            &mut positive[first],
            &mut negative[first],
            eq_column[first],
            &mut carry,
            &mut shift_positive,
            &mut shift_negative,
        );
        let top_step = step(ph, mh, first);
        let (mut ph, mut mh) = (ph, mh);
        for ((pv, mv), &eq) in positive[first + 1..=last]
            .iter_mut()
            .zip(&mut negative[first + 1..=last])
            .zip(&eq_column[first + 1..=last])
        {
            (ph, mh) = myers_word(
                pv,
                mv,
                eq,
                &mut carry,
                &mut shift_positive,
                &mut shift_negative,
            );
        }
        let mut last_step = step(ph, mh, last);
        top += top_step;
        bottom += last_step;
        // Rows below join while a path can reach them through the last block's bottom row,
        // in this column or diagonally from the one before (one more, at most).
        let mut joined = false;
        while last < final_block
            && bottom <= k + 1
            && ((last + 1) * WORD + 1) as i64 <= column - low
        {
            // The new block one column ago: one more every row below the block above.
            bottom = bottom - last_step + block_rows(last + 1);
            last += 1;
            positive[last] = mask(last);
            negative[last] = 0;
            (ph, mh) = myers_word(
                &mut positive[last],
                &mut negative[last],
                eq_column[last],
                &mut carry,
                &mut shift_positive,
                &mut shift_negative,
            );
            last_step = step(ph, mh, last);
            bottom += last_step;
            joined = true;
        }
        if !joined {
            // All cells of the last block exceed k; or, for a global path, with the least it
            // still costs to reach the last cell (columns left over rows left) added.
            while last > first
                && (bottom - (block_rows(last) - 1) > k
                    || (!infix
                        && bottom
                            - ((rows - bottom_row(last)) - (columns - column))
                            - 2 * (block_rows(last) - 1)
                            > k))
            {
                bottom -= rise(positive[last], negative[last], last);
                last -= 1;
            }
        }
        if !infix || column > high {
            while first < last {
                let at = bottom_row(first);
                let least_left = (rows - at) - (columns - column);
                if top - (WORD as i64 - 1) > k || top + least_left > k || column - at > high {
                    first += 1;
                    top += rise(positive[first], negative[first], first);
                } else {
                    break;
                }
            }
        }
        if infix && last == final_block && bottom < best {
            best = bottom;
            best_end = column as usize;
        }
    }
    if infix {
        (best <= k).then_some((best as usize, best_end))
    } else {
        (last == final_block && bottom <= k).then_some((bottom as usize, codes.len()))
    }
}

/// Windows aligned at once by [`banded_pass_lanes`].
const LANES: usize = 4;

/// One window of [`banded_pass_lanes`] and the state of its band, as in [`banded_pass`].
#[derive(Clone, Copy, Default)]
struct BandLane {
    columns: usize,
    k: i64,
    low: i64,
    high: i64,
    first: usize,
    last: usize,
    top: i64,
    bottom: i64,
    best: i64,
    best_end: usize,
    running: bool,
    /// The first block's horizontal deltas this column, and the last block's with the carries
    /// that leave it.
    top_ph: u64,
    top_mh: u64,
    ph: u64,
    mh: u64,
    carry: u64,
    shift_positive: u64,
    shift_negative: u64,
}

/// [`myers_word`] on the same block of [`LANES`] windows: each lane its own vertical deltas,
/// equality mask and carries. The addition's carry is taken from the top bits (no wider integer),
/// so that the lanes vectorize: `a + p` carries out where both top bits are set or one is and the
/// sum's is not; adding the 0 or 1 that comes in carries out only from all ones.
#[inline(always)]
fn myers_lanes(
    pv: &mut [u64; LANES],
    mv: &mut [u64; LANES],
    eq: &[u64; LANES],
    carry: &mut [u64; LANES],
    shift_positive: &mut [u64; LANES],
    shift_negative: &mut [u64; LANES],
    ph_out: &mut [u64; LANES],
    mh_out: &mut [u64; LANES],
) {
    for l in 0..LANES {
        let (p, n, e) = (pv[l], mv[l], eq[l]);
        let xv = e | n;
        let a = e & p;
        let sum = a.wrapping_add(p);
        let out = ((a & p) | ((a | p) & !sum)) >> 63;
        let total = sum.wrapping_add(carry[l]);
        carry[l] = out | ((sum & !total) >> 63);
        let xh = (total ^ p) | e;
        let ph = n | !(xh | p);
        let mh = p & xh;
        let ph_shifted = (ph << 1) | shift_positive[l];
        let mh_shifted = (mh << 1) | shift_negative[l];
        shift_positive[l] = ph >> 63;
        shift_negative[l] = mh >> 63;
        pv[l] = mh_shifted | !(xv | ph_shifted);
        mv[l] = ph_shifted & xv;
        ph_out[l] = ph;
        mh_out[l] = mh;
    }
}

/// [`banded_pass`] of the loaded query (`m` codes), global or an infix, in up to [`LANES`]
/// windows at once, each with its own `k`: for every lane exactly the result `banded_pass` gives
/// (an empty window is an unused lane, `None`).
///
/// Each lane keeps its own band, and the blocks of a column are computed for the union of the
/// lanes' bands, one step for all lanes per block. A lane's carries start at its own first block,
/// and its band's state is taken at its own first and last block; the blocks a lane computes
/// outside its band, for the others, never reach its results: those above it are never used
/// again (a band's first block only moves down), and one below is set afresh when it joins. The
/// rest of a column (blocks joining or leaving, the best end) is `banded_pass`'s, lane by lane.
fn banded_pass_lanes(
    m: usize,
    windows: [&[u8]; LANES],
    ks: [usize; LANES],
    infix: bool,
    workspace: &mut EditDistanceWorkspace,
) -> [Option<(usize, usize)>; LANES] {
    let kernel = lane_kernel();
    const WORD: usize = 64;
    let rows = m as i64;
    let final_block = (m - 1) / WORD;
    let score_bit = 1u64 << ((m - 1) % WORD);
    let tail_mask = if m.is_multiple_of(WORD) {
        u64::MAX
    } else {
        (1u64 << (m % WORD)) - 1
    };
    let bottom_row = |block: usize| m.min((block + 1) * WORD) as i64;
    let block_rows = |block: usize| bottom_row(block) - (block * WORD) as i64;
    let mask = |block: usize| {
        if block == final_block {
            tail_mask
        } else {
            u64::MAX
        }
    };
    let out_bit = |block: usize| {
        if block == final_block {
            score_bit
        } else {
            1u64 << 63
        }
    };
    let step = |ph: u64, mh: u64, block: usize| {
        let bit = out_bit(block);
        i64::from(ph & bit != 0) - i64::from(mh & bit != 0)
    };
    let rise = |pv: u64, mv: u64, block: usize| {
        let mask = mask(block);
        i64::from((pv & mask).count_ones()) - i64::from((mv & mask).count_ones())
    };
    let EditDistanceWorkspace {
        peq,
        lane_peq,
        lane_positive: pv,
        lane_negative: mv,
        ..
    } = workspace;
    let lane_peq = &lane_peq[..=final_block];
    pv.resize(final_block + 1, [0; LANES]);
    mv.resize(final_block + 1, [0; LANES]);
    let mut found = [None; LANES];
    let mut lanes = [BandLane::default(); LANES];
    for l in 0..LANES {
        let columns = windows[l].len() as i64;
        let k = ks[l] as i64;
        let delta = columns - rows;
        let (low, high) = if infix {
            if columns == 0 || -delta > k {
                continue;
            }
            (-k, delta + k)
        } else {
            if columns == 0 || delta.abs() > k {
                continue;
            }
            let spare = (k - delta.abs()) / 2;
            (delta.min(0) - spare, delta.max(0) + spare)
        };
        // Column 0 holds the row numbers; below row k + 1 no path of at most k edits starts.
        let last = (rows.min(k + 1).max(1) - 1) as usize / WORD;
        for block in 0..=last {
            pv[block][l] = mask(block);
            mv[block][l] = 0;
        }
        lanes[l] = BandLane {
            columns: columns as usize,
            k,
            low,
            high,
            first: 0,
            last,
            top: bottom_row(0),
            bottom: bottom_row(last),
            best: rows,
            best_end: 0,
            running: true,
            ..BandLane::default()
        };
    }
    let longest = lanes.iter().map(|lane| lane.columns).max().unwrap_or(0);
    for index in 0..longest {
        let column = index as i64 + 1;
        // The lanes in this column, their codes (the empty mask for the others) and the blocks
        // where a band starts or ends.
        let mut codes = [OTHER_BASE; LANES];
        let mut events = [usize::MAX; 2 * LANES];
        let mut any = false;
        for l in 0..LANES {
            if lanes[l].running {
                any = true;
                codes[l] = windows[l][index];
                events[2 * l] = lanes[l].first;
                events[2 * l + 1] = lanes[l].last;
            }
        }
        if !any {
            break;
        }
        events.sort_unstable();
        match kernel {
            // SAFETY: the CPU has AVX-512F and VL; `pv`, `mv` and `lane_peq` hold every block of
            // the query.
            #[cfg(target_arch = "x86_64")]
            LaneKernel::Avx512 => unsafe {
                lanes_column_avx512(pv, mv, lane_peq, &codes, &events, infix, &mut lanes)
            },
            // SAFETY: the CPU has AVX2; as above.
            #[cfg(target_arch = "x86_64")]
            LaneKernel::Avx2 => unsafe {
                lanes_column_avx2(pv, mv, lane_peq, &codes, &events, infix, &mut lanes)
            },
            _ => lanes_column(pv, mv, lane_peq, &codes, &events, infix, &mut lanes),
        }
        for l in 0..LANES {
            let lane = &mut lanes[l];
            if !lane.running {
                continue;
            }
            let eq_column = &peq[usize::from(codes[l])];
            let top_step = step(lane.top_ph, lane.top_mh, lane.first);
            let mut last_step = step(lane.ph, lane.mh, lane.last);
            lane.top += top_step;
            lane.bottom += last_step;
            let (mut carry, mut shift_positive, mut shift_negative) =
                (lane.carry, lane.shift_positive, lane.shift_negative);
            let mut joined = false;
            while lane.last < final_block
                && lane.bottom <= lane.k + 1
                && ((lane.last + 1) * WORD + 1) as i64 <= column - lane.low
            {
                lane.bottom = lane.bottom - last_step + block_rows(lane.last + 1);
                lane.last += 1;
                let (mut p, mut n) = (mask(lane.last), 0u64);
                let (ph, mh) = myers_word(
                    &mut p,
                    &mut n,
                    eq_column[lane.last],
                    &mut carry,
                    &mut shift_positive,
                    &mut shift_negative,
                );
                pv[lane.last][l] = p;
                mv[lane.last][l] = n;
                last_step = step(ph, mh, lane.last);
                lane.bottom += last_step;
                joined = true;
            }
            if !joined {
                let columns_left = lane.columns as i64 - column;
                while lane.last > lane.first
                    && (lane.bottom - (block_rows(lane.last) - 1) > lane.k
                        || (!infix
                            && lane.bottom
                                - ((rows - bottom_row(lane.last)) - columns_left)
                                - 2 * (block_rows(lane.last) - 1)
                                > lane.k))
                {
                    lane.bottom -= rise(pv[lane.last][l], mv[lane.last][l], lane.last);
                    lane.last -= 1;
                }
            }
            if !infix || column > lane.high {
                while lane.first < lane.last {
                    let at = bottom_row(lane.first);
                    let least_left = (rows - at) - (lane.columns as i64 - column);
                    if lane.top - (WORD as i64 - 1) > lane.k
                        || lane.top + least_left > lane.k
                        || column - at > lane.high
                    {
                        lane.first += 1;
                        lane.top += rise(pv[lane.first][l], mv[lane.first][l], lane.first);
                    } else {
                        break;
                    }
                }
            }
            if infix && lane.last == final_block && lane.bottom < lane.best {
                lane.best = lane.bottom;
                lane.best_end = column as usize;
            }
            if index + 1 == lane.columns {
                lane.running = false;
                found[l] = if infix {
                    (lane.best <= lane.k).then_some((lane.best as usize, lane.best_end))
                } else {
                    (lane.last == final_block && lane.bottom <= lane.k)
                        .then_some((lane.bottom as usize, lane.columns))
                };
            }
        }
    }
    found
}

/// The blocks of one column of [`banded_pass_lanes`], for all lanes: from the first to
/// the last block where a lane's band starts or ends (`events`, ascending, `usize::MAX` after
/// them), each lane's carries set at its own first block, and its state taken at its own first
/// and last block.
fn lanes_column(
    pv: &mut [[u64; LANES]],
    mv: &mut [[u64; LANES]],
    lane_peq: &[[u64; 8]],
    codes: &[u8; LANES],
    events: &[usize; 2 * LANES],
    infix: bool,
    lanes: &mut [BandLane; LANES],
) {
    let mut carry = [0u64; LANES];
    let mut shift_positive = [0u64; LANES];
    let mut shift_negative = [0u64; LANES];
    let mut ph = [0u64; LANES];
    let mut mh = [0u64; LANES];
    let mut eq = [0u64; LANES];
    let mut block = events[0];
    let mut previous_event = usize::MAX;
    for &event in events {
        if event == usize::MAX {
            break;
        }
        if event == previous_event {
            continue;
        }
        previous_event = event;
        while block <= event {
            if block == event {
                for (l, lane) in lanes.iter().enumerate() {
                    if lane.running && lane.first == event {
                        carry[l] = 0;
                        // Above the band the row rises by one a column (the top row of an
                        // infix stays 0).
                        shift_positive[l] = u64::from(!(infix && event == 0));
                        shift_negative[l] = 0;
                    }
                }
            }
            let masks = &lane_peq[block];
            for l in 0..LANES {
                eq[l] = masks[usize::from(codes[l] & 7)];
            }
            myers_lanes(
                &mut pv[block],
                &mut mv[block],
                &eq,
                &mut carry,
                &mut shift_positive,
                &mut shift_negative,
                &mut ph,
                &mut mh,
            );
            block += 1;
        }
        for (l, lane) in lanes.iter_mut().enumerate() {
            if !lane.running {
                continue;
            }
            if lane.first == event {
                lane.top_ph = ph[l];
                lane.top_mh = mh[l];
            }
            if lane.last == event {
                lane.ph = ph[l];
                lane.mh = mh[l];
                lane.carry = carry[l];
                lane.shift_positive = shift_positive[l];
                lane.shift_negative = shift_negative[l];
            }
        }
    }
}

/// [`lanes_column`] with the four lanes in one AVX2 register: the same bits.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn lanes_column_avx2(
    pv: &mut [[u64; LANES]],
    mv: &mut [[u64; LANES]],
    lane_peq: &[[u64; 8]],
    codes: &[u8; LANES],
    events: &[usize; 2 * LANES],
    infix: bool,
    lanes: &mut [BandLane; LANES],
) {
    use std::arch::x86_64::*;
    const _: () = assert!(LANES == 4);
    let ones = _mm256_set1_epi64x(-1);
    let zero = _mm256_setzero_si256();
    let (mut carry, mut shift_positive, mut shift_negative) = (zero, zero, zero);
    let (mut ph, mut mh) = (zero, zero);
    let c = codes.map(|code| usize::from(code & 7));
    let pv_ptr = pv.as_mut_ptr() as *mut __m256i;
    let mv_ptr = mv.as_mut_ptr() as *mut __m256i;
    let last_event = events
        .iter()
        .copied()
        .filter(|&e| e != usize::MAX)
        .max()
        .unwrap_or(0);
    debug_assert!(last_event < pv.len() && last_event < mv.len() && last_event < lane_peq.len());
    let to_array = |v: __m256i| {
        let mut out = [0u64; LANES];
        _mm256_storeu_si256(out.as_mut_ptr() as *mut __m256i, v);
        out
    };
    let mut block = events[0];
    let mut previous_event = usize::MAX;
    for &event in events {
        if event == usize::MAX {
            break;
        }
        if event == previous_event {
            continue;
        }
        previous_event = event;
        while block <= event {
            if block == event && lanes.iter().any(|lane| lane.running && lane.first == event) {
                let (mut cy, mut sp, mut sn) = (
                    to_array(carry),
                    to_array(shift_positive),
                    to_array(shift_negative),
                );
                for (l, lane) in lanes.iter().enumerate() {
                    if lane.running && lane.first == event {
                        cy[l] = 0;
                        sp[l] = u64::from(!(infix && event == 0));
                        sn[l] = 0;
                    }
                }
                carry = _mm256_loadu_si256(cy.as_ptr() as *const __m256i);
                shift_positive = _mm256_loadu_si256(sp.as_ptr() as *const __m256i);
                shift_negative = _mm256_loadu_si256(sn.as_ptr() as *const __m256i);
            }
            let masks = lane_peq.get_unchecked(block);
            let eq = _mm256_set_epi64x(
                *masks.get_unchecked(c[3]) as i64,
                *masks.get_unchecked(c[2]) as i64,
                *masks.get_unchecked(c[1]) as i64,
                *masks.get_unchecked(c[0]) as i64,
            );
            let p = _mm256_loadu_si256(pv_ptr.add(block));
            let n = _mm256_loadu_si256(mv_ptr.add(block));
            let xv = _mm256_or_si256(eq, n);
            let a = _mm256_and_si256(eq, p);
            let sum = _mm256_add_epi64(a, p);
            let out = _mm256_srli_epi64(
                _mm256_or_si256(
                    _mm256_and_si256(a, p),
                    _mm256_andnot_si256(sum, _mm256_or_si256(a, p)),
                ),
                63,
            );
            let total = _mm256_add_epi64(sum, carry);
            carry = _mm256_or_si256(out, _mm256_srli_epi64(_mm256_andnot_si256(total, sum), 63));
            let xh = _mm256_or_si256(_mm256_xor_si256(total, p), eq);
            ph = _mm256_or_si256(n, _mm256_xor_si256(_mm256_or_si256(xh, p), ones));
            mh = _mm256_and_si256(p, xh);
            let ph_shifted = _mm256_or_si256(_mm256_slli_epi64(ph, 1), shift_positive);
            let mh_shifted = _mm256_or_si256(_mm256_slli_epi64(mh, 1), shift_negative);
            shift_positive = _mm256_srli_epi64(ph, 63);
            shift_negative = _mm256_srli_epi64(mh, 63);
            _mm256_storeu_si256(
                pv_ptr.add(block),
                _mm256_or_si256(
                    mh_shifted,
                    _mm256_xor_si256(_mm256_or_si256(xv, ph_shifted), ones),
                ),
            );
            _mm256_storeu_si256(mv_ptr.add(block), _mm256_and_si256(ph_shifted, xv));
            block += 1;
        }
        if lanes
            .iter()
            .any(|lane| lane.running && (lane.first == event || lane.last == event))
        {
            let (ph_a, mh_a) = (to_array(ph), to_array(mh));
            let (cy, sp, sn) = (
                to_array(carry),
                to_array(shift_positive),
                to_array(shift_negative),
            );
            for (l, lane) in lanes.iter_mut().enumerate() {
                if !lane.running {
                    continue;
                }
                if lane.first == event {
                    lane.top_ph = ph_a[l];
                    lane.top_mh = mh_a[l];
                }
                if lane.last == event {
                    lane.ph = ph_a[l];
                    lane.mh = mh_a[l];
                    lane.carry = cy[l];
                    lane.shift_positive = sp[l];
                    lane.shift_negative = sn[l];
                }
            }
        }
    }
}

/// [`lanes_column`] with AVX-512 instructions on the same four lanes (their 256-bit forms,
/// AVX-512F and VL): three-input logic folds the step's pairs of boolean operations, one
/// two-table permute picks each lane's mask by its code, and masked moves start a lane's
/// carries. The same bits as [`lanes_column_avx2`], with about half the vector operations.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn lanes_column_avx512(
    pv: &mut [[u64; LANES]],
    mv: &mut [[u64; LANES]],
    lane_peq: &[[u64; 8]],
    codes: &[u8; LANES],
    events: &[usize; 2 * LANES],
    infix: bool,
    lanes: &mut [BandLane; LANES],
) {
    use std::arch::x86_64::*;
    const _: () = assert!(LANES == 4);
    // Truth tables of `_mm256_ternarylogic_epi64(a, b, c, _)`, with a, b and c as 0xF0, 0xCC
    // and 0xAA.
    const A: u8 = 0xF0;
    const B: u8 = 0xCC;
    const C: u8 = 0xAA;
    // (a & p) | ((a | p) & !sum): the addition's carry out, in the top bit.
    const CARRY_OUT: i32 = ((A & B) | ((A | B) & !C)) as i32;
    // out | (sum & !total): with the carry in.
    const OR_AND_NOT: i32 = (A | (B & !C)) as i32;
    // (total ^ p) | eq
    const XOR_OR: i32 = ((A ^ B) | C) as i32;
    // n | !(xh | p), and the same form for the new vertical positive deltas.
    const OR_NOR: i32 = (A | !(B | C)) as i32;
    let zero = _mm256_setzero_si256();
    let (mut carry, mut shift_positive, mut shift_negative) = (zero, zero, zero);
    let (mut ph, mut mh) = (zero, zero);
    // A block's eight masks are two vectors; bit 2 of a lane's code picks the second.
    let select = _mm256_set_epi64x(
        i64::from(codes[3] & 7),
        i64::from(codes[2] & 7),
        i64::from(codes[1] & 7),
        i64::from(codes[0] & 7),
    );
    let pv_ptr = pv.as_mut_ptr() as *mut __m256i;
    let mv_ptr = mv.as_mut_ptr() as *mut __m256i;
    let peq_ptr = lane_peq.as_ptr() as *const __m256i;
    let last_event = events
        .iter()
        .copied()
        .filter(|&e| e != usize::MAX)
        .max()
        .unwrap_or(0);
    debug_assert!(last_event < pv.len() && last_event < mv.len() && last_event < lane_peq.len());
    let to_array = |v: __m256i| {
        let mut out = [0u64; LANES];
        _mm256_storeu_si256(out.as_mut_ptr() as *mut __m256i, v);
        out
    };
    let mut block = events[0];
    let mut previous_event = usize::MAX;
    for &event in events {
        if event == usize::MAX {
            break;
        }
        if event == previous_event {
            continue;
        }
        previous_event = event;
        while block <= event {
            if block == event {
                let mut starting: __mmask8 = 0;
                for (l, lane) in lanes.iter().enumerate() {
                    if lane.running && lane.first == event {
                        starting |= 1 << l;
                    }
                }
                if starting != 0 {
                    carry = _mm256_maskz_mov_epi64(!starting, carry);
                    shift_positive = _mm256_mask_mov_epi64(
                        shift_positive,
                        starting,
                        _mm256_set1_epi64x(i64::from(!(infix && event == 0))),
                    );
                    shift_negative = _mm256_maskz_mov_epi64(!starting, shift_negative);
                }
            }
            let eq = _mm256_permutex2var_epi64(
                _mm256_loadu_si256(peq_ptr.add(2 * block)),
                select,
                _mm256_loadu_si256(peq_ptr.add(2 * block + 1)),
            );
            let p = _mm256_loadu_si256(pv_ptr.add(block));
            let n = _mm256_loadu_si256(mv_ptr.add(block));
            let xv = _mm256_or_si256(eq, n);
            let a = _mm256_and_si256(eq, p);
            let sum = _mm256_add_epi64(a, p);
            let out = _mm256_ternarylogic_epi64(a, p, sum, CARRY_OUT);
            let total = _mm256_add_epi64(sum, carry);
            carry = _mm256_srli_epi64(_mm256_ternarylogic_epi64(out, sum, total, OR_AND_NOT), 63);
            let xh = _mm256_ternarylogic_epi64(total, p, eq, XOR_OR);
            ph = _mm256_ternarylogic_epi64(n, xh, p, OR_NOR);
            mh = _mm256_and_si256(p, xh);
            let ph_shifted = _mm256_or_si256(_mm256_slli_epi64(ph, 1), shift_positive);
            let mh_shifted = _mm256_or_si256(_mm256_slli_epi64(mh, 1), shift_negative);
            shift_positive = _mm256_srli_epi64(ph, 63);
            shift_negative = _mm256_srli_epi64(mh, 63);
            _mm256_storeu_si256(
                pv_ptr.add(block),
                _mm256_ternarylogic_epi64(mh_shifted, xv, ph_shifted, OR_NOR),
            );
            _mm256_storeu_si256(mv_ptr.add(block), _mm256_and_si256(ph_shifted, xv));
            block += 1;
        }
        if lanes
            .iter()
            .any(|lane| lane.running && (lane.first == event || lane.last == event))
        {
            let (ph_a, mh_a) = (to_array(ph), to_array(mh));
            let (cy, sp, sn) = (
                to_array(carry),
                to_array(shift_positive),
                to_array(shift_negative),
            );
            for (l, lane) in lanes.iter_mut().enumerate() {
                if !lane.running {
                    continue;
                }
                if lane.first == event {
                    lane.top_ph = ph_a[l];
                    lane.top_mh = mh_a[l];
                }
                if lane.last == event {
                    lane.ph = ph_a[l];
                    lane.mh = mh_a[l];
                    lane.carry = cy[l];
                    lane.shift_positive = sp[l];
                    lane.shift_negative = sn[l];
                }
            }
        }
    }
}

/// The vector instructions of the long-read lanes' column step (`banded_pass_lanes`): all give
/// the same bits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LaneKernel {
    Portable,
    Avx2,
    Avx512,
}

/// The widest column step the CPU runs, chosen once at run time: AVX-512 (F and VL), else
/// AVX2, else the portable one, so that one binary runs on any x86-64 machine.
pub fn lane_kernel() -> LaneKernel {
    static KERNEL: std::sync::OnceLock<LaneKernel> = std::sync::OnceLock::new();
    *KERNEL.get_or_init(|| {
        #[cfg(target_arch = "x86_64")]
        {
            let avx2 = std::is_x86_feature_detected!("avx2");
            let avx512 = avx2
                && std::is_x86_feature_detected!("avx512f")
                && std::is_x86_feature_detected!("avx512vl");
            if avx512 {
                LaneKernel::Avx512
            } else if avx2 {
                LaneKernel::Avx2
            } else {
                LaneKernel::Portable
            }
        }
        #[cfg(not(target_arch = "x86_64"))]
        LaneKernel::Portable
    })
}

/// The query masks of [`load_query_masks`], and the same by block then code for
/// [`banded_pass_lanes`] (one cache line a block: a lane's mask is one load).
fn load_lane_masks(query: &[u8], workspace: &mut EditDistanceWorkspace) {
    load_query_masks(query, workspace);
    let words = query.len().div_ceil(64);
    workspace.lane_peq.clear();
    workspace.lane_peq.extend((0..words).map(|w| {
        let mut masks = [0u64; 8];
        for (code, column) in workspace.peq.iter().enumerate() {
            masks[code] = column[w];
        }
        masks
    }));
}

/// [`banded_edit_distance`] of `query` against each of `windows` (global or an infix): the same
/// results, exactly. Without a `hint` the first window is aligned alone (its distance sets where
/// the others' bands start); the rest go [`LANES`] at a time ([`banded_pass_lanes`]), each
/// lane's `k` growing on its own until its distance fits.
fn banded_distances(
    query: &[u8],
    windows: &[&[u8]],
    hint: Option<f64>,
    infix: bool,
    workspace: &mut EditDistanceWorkspace,
) -> Vec<(usize, usize)> {
    let m = query.len();
    let mut out = vec![(0, 0); windows.len()];
    let Some(first) = windows.first() else {
        return out;
    };
    // Bands start from the largest distance per base of the windows aligned just before: the
    // windows come best first, so the next ones are close to it or a little farther. With no
    // hint, the first window alone finds where to start.
    let (mut rate, skip) = match hint {
        Some(rate) => (rate, 0),
        None => {
            out[0] = banded_edit_distance(query, first, infix, hint, workspace);
            (out[0].0 as f64 / m.max(first.len()) as f64, 1)
        }
    };
    if windows.len() == skip {
        return out;
    }
    load_lane_masks(query, workspace);
    // As in [`banded_edit_distance`]: no distance is below `start` or above `ceiling`.
    let ceiling = |n: usize| if infix { m } else { m.max(n) };
    let first_k = |n: usize, rate: f64| {
        let start = if infix {
            m.saturating_sub(n)
        } else {
            m.abs_diff(n)
        };
        (start.max((rate * BAND_HINT_MARGIN * m.max(n) as f64) as usize) + BAND_HINT_PAD)
            .min(ceiling(n))
    };
    let mut again: Vec<(usize, usize)> = Vec::new();
    let run = |chunk: &[(usize, usize)],
               out: &mut Vec<(usize, usize)>,
               again: &mut Vec<(usize, usize)>,
               workspace: &mut EditDistanceWorkspace|
     -> f64 {
        if let [(i, k)] = *chunk {
            // One window: the scalar pass (a lane pass would cost the same steps a vector each),
            // its `k` growing as in the lanes.
            let window = windows[i];
            let mut k = k;
            loop {
                if let Some(found) = banded_pass(m, window, k, infix, workspace) {
                    out[i] = found;
                    return found.0 as f64 / m.max(window.len()) as f64;
                }
                if k >= ceiling(window.len()) {
                    // Unreachable: no distance exceeds `ceiling`.
                    debug_assert!(false, "a band of {k} edits failed");
                    let codes = window.iter().copied();
                    out[i] = if infix {
                        infix_bitvector_edit_distance(query, codes, workspace)
                    } else {
                        (
                            exact_bitvector_edit_distance(query, codes, workspace),
                            window.len(),
                        )
                    };
                    load_lane_masks(query, workspace);
                    return out[i].0 as f64 / m.max(window.len()) as f64;
                }
                k = (((k as f64 * BAND_GROWTH) as usize).max(k + 1)).min(ceiling(window.len()));
            }
        }
        let mut lane_windows: [&[u8]; LANES] = [&[]; LANES];
        let mut ks = [0usize; LANES];
        for (l, &(i, k)) in chunk.iter().enumerate() {
            lane_windows[l] = windows[i];
            ks[l] = k;
        }
        let found = banded_pass_lanes(m, lane_windows, ks, infix, workspace);
        let mut most = 0.0f64;
        for (l, &(i, k)) in chunk.iter().enumerate() {
            match found[l] {
                Some(result) => {
                    out[i] = result;
                    most = most.max(result.0 as f64 / m.max(windows[i].len()) as f64);
                }
                None if k >= ceiling(windows[i].len()) => {
                    // Unreachable: no distance exceeds `ceiling`.
                    debug_assert!(false, "a band of {k} edits failed");
                    let window = windows[i].iter().copied();
                    out[i] = if infix {
                        infix_bitvector_edit_distance(query, window, workspace)
                    } else {
                        (
                            exact_bitvector_edit_distance(query, window, workspace),
                            windows[i].len(),
                        )
                    };
                    load_lane_masks(query, workspace);
                }
                None => again.push((
                    i,
                    (((k as f64 * BAND_GROWTH) as usize).max(k + 1)).min(ceiling(windows[i].len())),
                )),
            }
        }
        most
    };
    // A window whose band was too narrow is aligned again before the next ones start, so that
    // its distance (the list's distances rise as it goes) sets where their bands start.
    let rest: Vec<usize> = (skip..windows.len()).collect();
    for chunk in rest.chunks(LANES) {
        let jobs: Vec<(usize, usize)> = chunk
            .iter()
            .map(|&i| (i, first_k(windows[i].len(), rate)))
            .collect();
        let mut most = run(&jobs, &mut out, &mut again, workspace);
        while !again.is_empty() {
            let queue = std::mem::take(&mut again);
            for retry in queue.chunks(LANES) {
                most = most.max(run(retry, &mut out, &mut again, workspace));
            }
        }
        if most > 0.0 {
            rate = most;
        }
    }
    out
}

/// Align the read part of each of `jobs` (infix memo entries not yet computed) in its window,
/// the entries with the same read part together ([`banded_distances`]), and store the results
/// in the entries.
fn align_infix_jobs(jobs: &[usize], hint: Option<f64>, edit: &mut EditDistanceWorkspace) {
    align_memo_jobs(jobs, hint, true, edit);
}

/// [`align_infix_jobs`], global or infix. A global result is stored as the entry's identity
/// (that of [`identity`]); returns the distance per base of the last job, as [`identity`]
/// leaves it for the next band.
fn align_memo_jobs(
    jobs: &[usize],
    mut hint: Option<f64>,
    infix: bool,
    edit: &mut EditDistanceWorkspace,
) -> Option<f64> {
    if jobs.is_empty() {
        return None;
    }
    let mut entries = std::mem::take(&mut edit.memo.entries);
    let mut done = vec![false; jobs.len()];
    let mut results: Vec<(usize, (usize, usize))> = Vec::with_capacity(jobs.len());
    for g in 0..jobs.len() {
        if done[g] {
            continue;
        }
        let query = &entries[jobs[g]].query;
        let mut group: Vec<usize> = Vec::new();
        for j in g..jobs.len() {
            if !done[j] && entries[jobs[j]].query == *query {
                done[j] = true;
                group.push(jobs[j]);
            }
        }
        let windows: Vec<&[u8]> = group.iter().map(|&e| entries[e].codes.as_slice()).collect();
        let found = banded_distances(query, &windows, hint, infix, edit);
        // The next read part's bands start from this one's last distance.
        if let (Some(&last), Some(window)) = (found.last(), windows.last()) {
            hint = Some(last.0 as f64 / query.len().max(window.len()) as f64);
        }
        results.extend(group.iter().copied().zip(found));
    }
    let last = jobs[jobs.len() - 1];
    let mut last_rate = None;
    for (at, found) in results {
        let entry = &mut entries[at];
        if infix {
            entry.infix = found;
        } else {
            entry.identity = Some(edit_identity(entry.query.len(), entry.codes.len(), found.0));
        }
        if at == last {
            last_rate = Some(found.0 as f64 / entry.query.len().max(entry.codes.len()) as f64);
        }
    }
    edit.memo.entries = entries;
    last_rate
}

/// The evaluation limit admits the candidates that this read seeds best. Seed scores of genomes
/// that are alike along the read differ by chance (each keeps its own thinned seeds), so the
/// genome the read is from can fall outside the limit however common it is in the sample. The
/// best candidate of each of the first `top_n` genomes in the sample's genome order among this
/// read's candidates (those within the score ratio) is therefore evaluated as well: these
/// candidates, in order, those not `evaluated` already (marked as they are taken).
fn leading_candidate_indices(
    candidates: &[Candidate],
    evaluated: &mut [bool],
    index: &RuntimeIndex,
    params: MapParams,
    best_score: f64,
) -> Vec<usize> {
    let min_score = best_score * params.score_ratio;
    let genome = |c: &Candidate| index.reference_candidate_groups(c.ref_id).terminal_taxon;
    let mut leading: Vec<usize> = (0..candidates.len())
        .filter(|&i| candidates[i].score as f64 >= min_score)
        .collect();
    leading.sort_unstable_by(|&a, &b| {
        index
            .reference_tie_rank(candidates[a].ref_id)
            .cmp(&index.reference_tie_rank(candidates[b].ref_id))
            .then_with(|| candidates[b].score.cmp(&candidates[a].score))
            .then_with(|| a.cmp(&b))
    });
    let mut seen: Vec<u32> = Vec::with_capacity(params.top_n);
    let mut out = Vec::new();
    for i in leading {
        let genome = genome(&candidates[i]);
        if seen.contains(&genome) {
            continue;
        }
        if seen.len() == params.top_n {
            break;
        }
        seen.push(genome);
        if std::mem::replace(&mut evaluated[i], true) {
            continue;
        }
        out.push(i);
    }
    out
}

/// The global distances the evaluation of `primary` (candidates of one read, all evaluated) will
/// ask [`identity`] for, computed ahead and stored in the memo: those of one read part
/// [`LANES`] at a time. Exact: an entry holds what [`identity`] computes on the same read and
/// reference codes, and only the speed depends on where the bands start. Only for long reads
/// (chained intervals) whose identity is a banded global distance.
fn prefetch_global_identities(
    read: &CodedRead,
    candidates: &[Candidate],
    primary: &[usize],
    index: &RuntimeIndex,
    params: MapParams,
    edit: &mut EditDistanceWorkspace,
) {
    if !(params.long_read_chaining
        && params.fast_long_read_identity
        && !params.ignore_n
        && matches!(params.identity_mode, IdentityMode::Gapped))
    {
        return;
    }
    let mut jobs: Vec<usize> = Vec::new();
    for &i in primary {
        let candidate = &candidates[i];
        let reference = index.reference(candidate.ref_id);
        let query = read.strand(candidate.strand);
        let Some((qs, qe, rs, re)) = chain_interval(query.len(), reference.len(), candidate, false)
        else {
            continue;
        };
        let part = &query[qs..qe];
        // As in `identity`: the memo's banded global distance.
        if part.is_empty() || re == rs || part.len().max(re - rs) <= 512 {
            continue;
        }
        let hash = edit.memo.load(&reference, rs, re, 4, part);
        if edit.memo.find_index(MEMO_GLOBAL, part, hash).is_some() {
            continue;
        }
        let at = edit.memo.store_index(MEMO_GLOBAL, part, hash);
        edit.memo.entries[at].fresh = true;
        jobs.push(at);
    }
    let hint = edit.memo.rate;
    if let Some(rate) = align_memo_jobs(&jobs, hint, false, edit) {
        edit.memo.rate = Some(rate);
    }
}

/// A long-read mapping whose identity is within this of the read's best is
/// scored again on the best mapping's part of the read.
const LEVEL_NEAR_IDENTITY: f64 = 0.03;

/// Score the near-best mappings of a long read on the SAME part of the read (genome level,
/// [`MapParams::level_long_reads`]).
///
/// Each mapping of a long read is aligned between the ends of its own seed
/// chain, and its ends are then projected outwards on its own reference. On
/// genomes that are identical along the read the chains still end tens of
/// bases apart, so the same read is compared over different stretches, with
/// different reference windows, and its identity differs between them by more
/// than the one or two real differences between close genomes. The genome
/// level then sees a clear winner on almost every such read, a different one
/// each time.
///
/// Here the part of the read that the near-best mappings' seed chains span
/// together is taken for all of them (without the projected ends, which on a
/// read with unaligned ends add tens of unrelated bases to some mappings and
/// not to others), and each is aligned to its own reference with both ends
/// free ([`infix_bitvector_edit_distance`]) inside a window a little wider
/// than the projection. Identical reference sequence then gives an identical
/// result, whatever the chain. The seed-chain support leaves the score of
/// these mappings, so that equal alignments tie and the sample's genome order
/// decides which of them are kept. `mappings` are sorted best first. Returns
/// that part of the read in forward coordinates.
fn level_long_read_mappings(
    read: &CodedRead,
    index: &RuntimeIndex,
    params: MapParams,
    profile: &mut MapProfile,
    mappings: &mut [Mapping],
    workspace: &mut MappingWorkspace,
) -> Option<(usize, usize)> {
    let len = read.len();
    let forward = |start: usize, end: usize, strand: i8| {
        if strand == 1 {
            (start, end)
        } else {
            (len.saturating_sub(end), len.saturating_sub(start))
        }
    };
    let lead = mappings.first()?;
    let (lead_from, lead_to) = forward(lead.query_start, lead.query_end, lead.strand);
    if lead_to <= lead_from {
        return None;
    }
    let near = lead.identity - LEVEL_NEAR_IDENTITY;
    // The near-best mappings on the best mapping's part of the read.
    let with_lead = |mapping: &Mapping| {
        if mapping.identity < near || mapping.query_end <= mapping.query_start {
            return None;
        }
        let (own_from, own_to) = forward(mapping.query_start, mapping.query_end, mapping.strand);
        let shared = own_to.min(lead_to).saturating_sub(own_from.max(lead_from));
        (2 * shared >= (own_to - own_from).min(lead_to - lead_from)).then_some((own_from, own_to))
    };
    // The part of the read that their seed chains span together: wherever one of them has
    // seeds the read is homologous to it, and the others are aligned there too.
    let (mut from, mut to) = (lead_from, lead_to);
    for mapping in mappings.iter() {
        if let Some((own_from, own_to)) = with_lead(mapping) {
            from = from.min(own_from);
            to = to.max(own_to);
        }
    }
    let _ = &params;
    // The near-best mappings' read parts and windows, in order. A window not aligned before for
    // this read part (letter for letter, see `IdentityMemo`) becomes a job; the jobs are aligned
    // together, and then every mapping takes its result in order. The bands start from the edits
    // per base of the first job's mapping (one minus its identity): on near-identical genomes
    // the next alignment is close to it.
    let edit = &mut workspace.edit_distance;
    let mut plans: Vec<(usize, usize, usize, usize, usize)> = Vec::new();
    let mut jobs: Vec<usize> = Vec::new();
    let mut hint: Option<f64> = None;
    for (position, mapping) in mappings.iter().enumerate() {
        if with_lead(mapping).is_none() {
            continue;
        }
        let (mut qs, mut qe) = if mapping.strand == 1 {
            (from, to)
        } else {
            (len - to, len - from)
        };
        let reference = index.reference(mapping.ref_index);
        let ref_len = reference.len() as i64;
        // Where the part of the read would start and end on this reference.
        let mut start = i64::from(mapping.ref_start) - (mapping.query_start as i64 - qs as i64);
        let mut end = i64::from(mapping.ref_end) + (qe as i64 - mapping.query_end as i64);
        // A read that runs past an end of the reference is aligned up to that end.
        if start < 0 {
            qs = (qs as i64 - start).min(qe as i64) as usize;
            start = 0;
        }
        if end > ref_len {
            qe = (qe as i64 - (end - ref_len)).max(qs as i64) as usize;
            end = ref_len;
        }
        if qe <= qs || end <= start {
            continue;
        }
        let query = &read.strand(mapping.strand)[qs..qe];
        let slack = (query.len() / 20 + 32) as i64;
        let window_start = (start - slack).max(0) as usize;
        let window_end = (end + slack).min(ref_len) as usize;
        let hash = edit
            .memo
            .load(&reference, window_start, window_end, OTHER_BASE, query);
        let entry = match edit.memo.find_index(MEMO_INFIX, query, hash) {
            Some(entry) => {
                edit.memo.hits += 1;
                entry
            }
            None => {
                hint.get_or_insert(1.0 - mapping.identity);
                let entry = edit.memo.store_index(MEMO_INFIX, query, hash);
                jobs.push(entry);
                entry
            }
        };
        plans.push((position, qs, qe, window_start, entry));
    }
    align_infix_jobs(&jobs, hint, edit);
    for &(position, qs, qe, window_start, entry) in &plans {
        let mapping = &mut mappings[position];
        let (edits, ended) = edit.memo.entries[entry].infix;
        let query_len = qe - qs;
        profile.identity_comparisons += 1;
        let matches = query_len.saturating_sub(edits);
        let ident = Identity {
            matches,
            compared: query_len,
            denom: query_len,
            value: matches as f64 / query_len as f64,
        };
        let mapped_frac = ident.compared as f64 / len as f64;
        let ref_end = window_start + ended;
        mapping.query_start = qs;
        mapping.query_end = qe;
        mapping.ref_end = ref_end as u32;
        mapping.ref_start = ref_end.saturating_sub(query_len).max(window_start) as u32;
        mapping.identity = ident.value;
        mapping.mapped_bases = ident.compared;
        mapping.matched_bases = ident.matches;
        mapping.score = long_read_mapping_score(0, ident, mapped_frac);
        mapping.adjusted_score = mapping.score;
    }
    Some((from, to))
}

fn chain_interval(
    query_len: usize,
    ref_len: usize,
    candidate: &Candidate,
    full_query_interval: bool,
) -> Option<(usize, usize, usize, usize)> {
    if candidate.query_seed_start >= candidate.query_seed_end
        || candidate.ref_seed_start >= candidate.ref_seed_end
    {
        return None;
    }

    let (q_start, q_end) = if full_query_interval {
        (0, query_len)
    } else {
        (
            candidate.query_seed_start.min(query_len),
            candidate.query_seed_end.min(query_len),
        )
    };
    if q_start >= q_end {
        return None;
    }

    let chain_q = candidate
        .query_seed_end
        .saturating_sub(candidate.query_seed_start)
        .max(1);
    let chain_r = candidate
        .ref_seed_end
        .saturating_sub(candidate.ref_seed_start)
        .max(1);
    let left_q = candidate.query_seed_start.saturating_sub(q_start);
    let right_q = q_end.saturating_sub(candidate.query_seed_end);
    let left_r = scale_query_to_ref(left_q, chain_q, chain_r);
    let right_r = scale_query_to_ref(right_q, chain_q, chain_r);
    let ref_start = candidate.ref_seed_start.saturating_sub(left_r);
    let ref_end = candidate.ref_seed_end.saturating_add(right_r).min(ref_len);

    if ref_start >= ref_end {
        None
    } else {
        Some((q_start, q_end, ref_start, ref_end))
    }
}

fn scale_query_to_ref(
    query_bases: usize,
    chain_query_bases: usize,
    chain_ref_bases: usize,
) -> usize {
    let scaled = (query_bases as u128 * chain_ref_bases as u128) / chain_query_bases as u128;
    scaled.min(usize::MAX as u128) as usize
}

fn diag_bin(diag: i64, bin_size: i64) -> i64 {
    diag.div_euclid(bin_size.max(1))
}

fn refine_interval(
    query: &[u8],
    reference: &ReferenceView<'_>,
    diag: i64,
    seed_q_start: usize,
    seed_q_end: usize,
    extension_max_mismatches: usize,
) -> Option<(usize, usize, usize, usize)> {
    let (overlap_ql, overlap_qr, overlap_rl, overlap_rr) =
        projected_overlap(query.len(), reference.len(), diag)?;
    let mut ql = overlap_ql.max(seed_q_start.min(query.len()));
    let mut qr = overlap_qr.min(seed_q_end.min(query.len()));
    let mut rl;
    let mut rr;
    if ql >= qr {
        ql = overlap_ql;
        qr = overlap_qr;
        rl = overlap_rl;
        rr = overlap_rr;
    } else {
        rl = (diag + ql as i64).max(0) as usize;
        let len = (qr - ql).min(reference.len().saturating_sub(rl));
        qr = ql + len;
        rr = rl + len;
    }
    if ql >= qr || rl >= rr {
        return None;
    }

    let mut mismatch_run = 0usize;
    while ql > 0 && rl > 0 {
        let next_q = ql - 1;
        let next_r = rl - 1;
        if matches_reference(query[next_q], reference.code_at(next_r)) {
            mismatch_run = 0;
        } else {
            mismatch_run += 1;
            if mismatch_run > extension_max_mismatches {
                break;
            }
        }
        ql = next_q;
        rl = next_r;
    }
    trim_left_run(query, reference, &mut ql, &mut rl, qr, rr);

    mismatch_run = 0;
    while qr < query.len() && rr < reference.len() {
        if matches_reference(query[qr], reference.code_at(rr)) {
            mismatch_run = 0;
        } else {
            mismatch_run += 1;
            if mismatch_run > extension_max_mismatches {
                break;
            }
        }
        qr += 1;
        rr += 1;
    }
    trim_right_run(query, reference, ql, rl, &mut qr, &mut rr);

    if ql < qr && rl < rr {
        Some((ql, qr, rl, rr))
    } else {
        None
    }
}

fn trim_left_run(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ql: &mut usize,
    rl: &mut usize,
    qr: usize,
    rr: usize,
) {
    while *ql < qr && *rl < rr && !matches_reference(query[*ql], reference.code_at(*rl)) {
        *ql += 1;
        *rl += 1;
    }
}

fn trim_right_run(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ql: usize,
    rl: usize,
    qr: &mut usize,
    rr: &mut usize,
) {
    while *qr > ql && *rr > rl && !matches_reference(query[*qr - 1], reference.code_at(*rr - 1)) {
        *qr -= 1;
        *rr -= 1;
    }
}

/// Whether a read base code matches a reference position.
///
/// Takes the reference side as an already-decoded code so the caller can read
/// it straight out of the packed reference. Ambiguity on either side is never
/// a match: a reference code is never [`OTHER_BASE`].
#[inline]
fn matches_reference(q: u8, r: Option<u8>) -> bool {
    r == Some(q)
}

fn identity(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    ref_end: usize,
    ignore_n: bool,
    mode: IdentityMode,
    fast_long_read_identity: bool,
    workspace: &mut EditDistanceWorkspace,
) -> Identity {
    match mode {
        IdentityMode::Gapped if fast_long_read_identity && !ignore_n => {
            let hash = workspace.memo.load(reference, ref_start, ref_end, 4, query);
            if let Some(at) = workspace.memo.find_index(MEMO_GLOBAL, query, hash) {
                let entry = &mut workspace.memo.entries[at];
                let ident = entry.identity.expect("a global entry holds an identity");
                if entry.fresh {
                    entry.fresh = false;
                } else {
                    workspace.memo.hits += 1;
                }
                return ident;
            }
            let ident = if query.len().max(ref_end - ref_start) > 512 {
                if query.is_empty() || ref_end == ref_start {
                    fast_edit_identity(query, reference, ref_start, ref_end, ignore_n, workspace)
                } else {
                    let window = std::mem::take(&mut workspace.memo.window);
                    let hint = workspace.memo.rate;
                    let (edits, _) = banded_edit_distance(query, &window, false, hint, workspace);
                    workspace.memo.rate = Some(edits as f64 / query.len().max(window.len()) as f64);
                    workspace.memo.window = window;
                    edit_identity(query.len(), ref_end - ref_start, edits)
                }
            } else {
                // A long read's interval of equal length on both sides may
                // still hold an insertion and a deletion that cancel.
                gapped_alignment_identity(query, reference, ref_start, ref_end, ignore_n)
            };
            workspace.memo.store(MEMO_GLOBAL, query, hash).identity = Some(ident);
            ident
        }
        IdentityMode::Gapped => {
            if fast_long_read_identity && query.len().max(ref_end - ref_start) > 512 {
                fast_edit_identity(query, reference, ref_start, ref_end, ignore_n, workspace)
            } else if fast_long_read_identity {
                // A long read's interval of equal length on both sides may
                // still hold an insertion and a deletion that cancel.
                gapped_alignment_identity(query, reference, ref_start, ref_end, ignore_n)
            } else {
                gapped_identity(query, reference, ref_start, ref_end, ignore_n)
            }
        }
        IdentityMode::Ungapped => ungapped_identity(query, reference, ref_start, ref_end, ignore_n),
    }
}

/// [`identity`] of the whole `query` against each window `ref_start..ref_start + len`,
/// for `len` in `lens`.
///
/// The windows share their start, so where a full alignment table is used
/// the table of the longest window holds those of the shorter ones.
fn identities_from(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    lens: std::ops::RangeInclusive<usize>,
    params: MapParams,
    workspace: &mut EditDistanceWorkspace,
) -> Vec<Identity> {
    let n = query.len();
    let longest = *lens.end();
    let shared_row = (matches!(params.identity_mode, IdentityMode::Gapped)
        && !params.fast_long_read_identity
        && n > 0
        && n.saturating_mul(longest) <= FULL_TABLE_MAX_CELLS)
        .then(|| {
            alignment_table_last_row(
                query,
                reference,
                ref_start,
                ref_start + longest,
                params.ignore_n,
            )
        });
    lens.map(|len| match &shared_row {
        // Equal-length and empty windows are not read from a table.
        Some(row) if len != n && len > 0 => row[len].identity(),
        _ => identity(
            query,
            reference,
            ref_start,
            ref_start + len,
            params.ignore_n,
            params.identity_mode,
            params.fast_long_read_identity,
            workspace,
        ),
    })
    .collect()
}

fn ungapped_identity(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    ref_end: usize,
    ignore_n: bool,
) -> Identity {
    let mut matches = 0usize;
    let mut compared = 0usize;
    let mut denom = 0usize;
    for (i, &q) in query.iter().take(ref_end - ref_start).enumerate() {
        let qb = known_code(q);
        let rb = reference.code_at(ref_start + i);
        if ignore_n && (qb.is_none() || rb.is_none()) {
            continue;
        }
        compared += 1;
        denom += 1;
        if matches!((qb, rb), (Some(a), Some(b)) if a == b) {
            matches += 1;
        }
    }
    Identity {
        matches,
        compared,
        denom,
        value: if denom == 0 {
            0.0
        } else {
            matches as f64 / denom as f64
        },
    }
}

fn gapped_identity(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    ref_end: usize,
    ignore_n: bool,
) -> Identity {
    let n = query.len();
    let m = ref_end - ref_start;
    if n == m && n <= 512 {
        return ungapped_identity(query, reference, ref_start, ref_end, ignore_n);
    }
    gapped_alignment_identity(query, reference, ref_start, ref_end, ignore_n)
}

/// Identity of the best gapped alignment of the whole `query` with
/// `reference[ref_start..ref_end]`.
fn gapped_alignment_identity(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    ref_end: usize,
    ignore_n: bool,
) -> Identity {
    let n = query.len();
    let m = ref_end - ref_start;
    if n == 0 || m == 0 {
        return Identity {
            matches: 0,
            compared: n,
            denom: n.max(m),
            value: 0.0,
        };
    }
    if n.saturating_mul(m) > FULL_TABLE_MAX_CELLS {
        return banded_gapped_identity(query, reference, ref_start, ref_end, ignore_n);
    }
    alignment_table_last_row(query, reference, ref_start, ref_end, ignore_n)[m].identity()
}

/// Last row of the table that aligns the whole `query` with
/// `reference[ref_start..ref_end]`.
///
/// Cell `j` holds the best alignment of the query with the first `j`
/// reference bases, so one table answers for every window that starts at
/// `ref_start` and is no longer than this one.
fn alignment_table_last_row(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    ref_end: usize,
    ignore_n: bool,
) -> Vec<DpCell> {
    let m = ref_end - ref_start;
    let mut prev = vec![DpCell::default(); m + 1];
    for j in 1..=m {
        let rb = reference.code_at(ref_start + j - 1);
        prev[j] = ref_gap(prev[j - 1], rb, ignore_n);
    }
    let mut curr = vec![DpCell::default(); m + 1];
    for &q in query {
        let qb = known_code(q);
        curr[0] = query_gap(prev[0], qb, ignore_n);
        for j in 1..=m {
            let rb = reference.code_at(ref_start + j - 1);
            let diag = diag_cell(prev[j - 1], qb, rb, ignore_n);
            let up = query_gap(prev[j], qb, ignore_n);
            let left = ref_gap(curr[j - 1], rb, ignore_n);
            curr[j] = best_cell(diag, up, left);
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    prev
}

fn banded_gapped_identity(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    ref_end: usize,
    ignore_n: bool,
) -> Identity {
    let n = query.len();
    let m = ref_end - ref_start;
    let band = n.abs_diff(m).max(n.max(m) / 20).max(64);
    let impossible = DpCell {
        score: i32::MIN / 4,
        matches: 0,
        compared: 0,
        denom: 0,
    };
    let mut prev = vec![impossible; m + 1];
    prev[0] = DpCell::default();
    for j in 1..=m.min(band) {
        let rb = reference.code_at(ref_start + j - 1);
        prev[j] = ref_gap(prev[j - 1], rb, ignore_n);
    }

    let mut curr = vec![impossible; m + 1];
    for i in 1..=n {
        let qb = known_code(query[i - 1]);
        let j_start = i.saturating_sub(band);
        let j_end = (i + band).min(m);
        // Clearing all m+1 cells made this banded DP cost O(n*m), defeating the
        // band. Only the band plus one cell either side is ever read: this row
        // reads curr[j_start-1] as its left neighbour, and the next row reads
        // prev[j_end+1], which no row wrote. Cells outside that span are never
        // read before being cleared again, so leaving them stale is safe.
        curr[j_start.saturating_sub(1)..=(j_end + 1).min(m)].fill(impossible);
        if j_start == 0 && prev[0].score > impossible.score {
            curr[0] = query_gap(prev[0], qb, ignore_n);
        }
        for j in j_start.max(1)..=j_end {
            let rb = reference.code_at(ref_start + j - 1);
            let mut best = impossible;
            if prev[j - 1].score > impossible.score {
                best = better_cell(best, diag_cell(prev[j - 1], qb, rb, ignore_n));
            }
            if prev[j].score > impossible.score {
                best = better_cell(best, query_gap(prev[j], qb, ignore_n));
            }
            if curr[j - 1].score > impossible.score {
                best = better_cell(best, ref_gap(curr[j - 1], rb, ignore_n));
            }
            curr[j] = best;
        }
        std::mem::swap(&mut prev, &mut curr);
    }

    let best = prev[m];
    if best.score <= impossible.score {
        return ungapped_identity(query, reference, ref_start, ref_end, ignore_n);
    }
    best.identity()
}

/// Oracle for [`banded_gapped_identity`]: identical except that it clears the
/// whole DP row every iteration, as that function did before the clear was
/// restricted to the band. Used only to assert the two agree exactly.
#[cfg(test)]
fn banded_gapped_identity_full_row_clear(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    ref_end: usize,
    ignore_n: bool,
) -> Identity {
    let n = query.len();
    let m = ref_end - ref_start;
    let band = n.abs_diff(m).max(n.max(m) / 20).max(64);
    let impossible = DpCell {
        score: i32::MIN / 4,
        matches: 0,
        compared: 0,
        denom: 0,
    };
    let mut prev = vec![impossible; m + 1];
    prev[0] = DpCell::default();
    for j in 1..=m.min(band) {
        let rb = reference.code_at(ref_start + j - 1);
        prev[j] = ref_gap(prev[j - 1], rb, ignore_n);
    }

    let mut curr = vec![impossible; m + 1];
    for i in 1..=n {
        curr.fill(impossible);
        let qb = known_code(query[i - 1]);
        let j_start = i.saturating_sub(band);
        let j_end = (i + band).min(m);
        if j_start == 0 && prev[0].score > impossible.score {
            curr[0] = query_gap(prev[0], qb, ignore_n);
        }
        for j in j_start.max(1)..=j_end {
            let rb = reference.code_at(ref_start + j - 1);
            let mut best = impossible;
            if prev[j - 1].score > impossible.score {
                best = better_cell(best, diag_cell(prev[j - 1], qb, rb, ignore_n));
            }
            if prev[j].score > impossible.score {
                best = better_cell(best, query_gap(prev[j], qb, ignore_n));
            }
            if curr[j - 1].score > impossible.score {
                best = better_cell(best, ref_gap(curr[j - 1], rb, ignore_n));
            }
            curr[j] = best;
        }
        std::mem::swap(&mut prev, &mut curr);
    }

    let best = prev[m];
    if best.score <= impossible.score {
        return ungapped_identity(query, reference, ref_start, ref_end, ignore_n);
    }
    best.identity()
}

/// Fast exact Levenshtein identity for ordinary DNA symbols.
///
/// The previous long-read path used a scalar diagonal band. That path was
/// quick relative to a full dynamic-programming matrix, but still evaluated
/// hundreds of scalar cells per query base and could overestimate distance
/// when the optimal path temporarily left its heuristic band. The multiword
/// Myers recurrence below computes the exact global edit distance using 64
/// query positions per machine word, so it cannot report a lower identity
/// than a band-limited search would.
///
/// `--ignore-n` has deliberately different denominator semantics, so it keeps
/// using the existing gapped implementation rather than treating N as a fifth
/// ordinary symbol.
fn fast_edit_identity(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    ref_end: usize,
    ignore_n: bool,
    workspace: &mut EditDistanceWorkspace,
) -> Identity {
    if ignore_n {
        return banded_gapped_identity(query, reference, ref_start, ref_end, true);
    }

    let query_len = query.len();
    let reference_len = ref_end - ref_start;
    if query_len == 0 || reference_len == 0 {
        let denom = query_len.max(reference_len);
        return Identity {
            matches: 0,
            compared: query_len,
            denom,
            value: 0.0,
        };
    }

    let edit_distance = exact_bitvector_edit_distance(
        query,
        (ref_start..ref_end).map(|pos| reference.code_at(pos).unwrap_or(4)),
        workspace,
    );
    edit_identity(query_len, reference_len, edit_distance)
}

fn edit_identity(query_len: usize, reference_len: usize, edit_distance: usize) -> Identity {
    let denom = query_len.max(reference_len);
    let matches = denom
        .saturating_sub(edit_distance)
        .min(query_len)
        .min(reference_len);
    Identity {
        matches,
        compared: query_len,
        denom,
        value: if denom == 0 {
            0.0
        } else {
            matches as f64 / denom as f64
        },
    }
}

/// Exact global Levenshtein distance using the arbitrary-width form of the
/// Myers bit-vector recurrence. `query` and `reference_codes` hold A/C/G/T as
/// 0..=3 and ambiguous bases as 4. Ambiguous symbols deliberately have no equality
/// mask, so N-vs-N is a mismatch just as it is in the scalar gapped identity
/// path when `--ignore-n` is not active.
fn exact_bitvector_edit_distance<I>(
    query: &[u8],
    reference_codes: I,
    workspace: &mut EditDistanceWorkspace,
) -> usize
where
    I: IntoIterator<Item = u8>,
{
    debug_assert!(!query.is_empty());
    const WORD_BITS: usize = u64::BITS as usize;

    let word_count = query.len().div_ceil(WORD_BITS);
    for masks in &mut workspace.peq {
        masks.resize(word_count, 0);
        masks.fill(0);
    }
    for (position, &code) in query.iter().enumerate() {
        if let Some(code) = known_code(code) {
            workspace.peq[usize::from(code)][position / WORD_BITS] |=
                1u64 << (position % WORD_BITS);
        }
    }

    let tail_bits = query.len() % WORD_BITS;
    let tail_mask = if tail_bits == 0 {
        u64::MAX
    } else {
        (1u64 << tail_bits) - 1
    };
    let last_word = word_count - 1;
    let score_bit = 1u64 << ((query.len() - 1) % WORD_BITS);

    workspace.positive.resize(word_count, u64::MAX);
    workspace.positive.fill(u64::MAX);
    workspace.positive[last_word] = tail_mask;
    workspace.negative.resize(word_count, 0);
    workspace.negative.fill(0);

    let mut score = query.len();
    for reference_code in reference_codes {
        let eq = &workspace.peq[usize::from(reference_code)];
        let mut add_carry = false;
        let mut positive_shift_carry = 1u64;
        let mut negative_shift_carry = 0u64;

        for word in 0..word_count {
            let positive = workspace.positive[word];
            let negative = workspace.negative[word];
            let equality = eq[word];
            let vertical = equality | negative;

            // The Myers addition is one arbitrary-width integer operation.
            // Carry must therefore propagate between the 64-bit limbs.
            let (sum, carry1) = (equality & positive).overflowing_add(positive);
            let (sum, carry2) = sum.overflowing_add(u64::from(add_carry));
            add_carry = carry1 || carry2;

            let horizontal = (sum ^ positive) | equality;
            let positive_horizontal = negative | !(horizontal | positive);
            let negative_horizontal = positive & horizontal;

            if word == last_word {
                if positive_horizontal & score_bit != 0 {
                    score += 1;
                } else if negative_horizontal & score_bit != 0 {
                    score -= 1;
                }
            }

            let next_positive_carry = positive_horizontal >> (WORD_BITS - 1);
            let next_negative_carry = negative_horizontal >> (WORD_BITS - 1);
            let shifted_positive = (positive_horizontal << 1) | positive_shift_carry;
            let shifted_negative = (negative_horizontal << 1) | negative_shift_carry;
            positive_shift_carry = next_positive_carry;
            negative_shift_carry = next_negative_carry;

            let mask = if word == last_word {
                tail_mask
            } else {
                u64::MAX
            };
            workspace.positive[word] = (shifted_negative | !(vertical | shifted_positive)) & mask;
            workspace.negative[word] = (shifted_positive & vertical) & mask;
        }
    }
    score
}

#[cfg(test)]
fn scalar_banded_edit_identity(
    query: &[u8],
    reference: &ReferenceView<'_>,
    ref_start: usize,
    ref_end: usize,
    ignore_n: bool,
) -> Identity {
    if ignore_n {
        return banded_gapped_identity(query, reference, ref_start, ref_end, ignore_n);
    }
    let n = query.len();
    let m = ref_end - ref_start;
    if n == 0 || m == 0 {
        let denom = n.max(m);
        return Identity {
            matches: 0,
            compared: n,
            denom,
            value: 0.0,
        };
    }

    let ref_codes = (ref_start..ref_end)
        .map(|pos| reference.code_at(pos))
        .collect::<Vec<_>>();
    let band = n.abs_diff(m).saturating_add(96).max(n.max(m) / 100);
    let band = band.min(n.max(m));
    let inf = i32::MAX / 4;

    let mut prev_start = 0usize;
    let mut prev_end = m.min(band);
    let mut prev = (prev_start..=prev_end)
        .map(|j| j as i32)
        .collect::<Vec<_>>();
    let mut curr = Vec::with_capacity(prev.len());

    for i in 1..=n {
        let start = i.saturating_sub(band);
        let end = i.saturating_add(band).min(m);
        let query_code = known_code(query[i - 1]);
        curr.clear();
        curr.resize(end - start + 1, inf);
        for j in start..=end {
            let idx = j - start;
            if j == 0 {
                curr[idx] = i as i32;
                continue;
            }
            let subst_cost =
                i32::from(!matches!((query_code, ref_codes[j - 1]), (Some(a), Some(b)) if a == b));
            let diag = if (prev_start..=prev_end).contains(&(j - 1)) {
                prev[j - 1 - prev_start].saturating_add(subst_cost)
            } else {
                inf
            };
            let deletion = if (prev_start..=prev_end).contains(&j) {
                prev[j - prev_start].saturating_add(1)
            } else {
                inf
            };
            let insertion = if j > start {
                curr[idx - 1].saturating_add(1)
            } else {
                inf
            };
            curr[idx] = diag.min(deletion).min(insertion);
        }
        std::mem::swap(&mut prev, &mut curr);
        prev_start = start;
        prev_end = end;
    }

    let edit_distance = if (prev_start..=prev_end).contains(&m) {
        prev[m - prev_start].max(0) as usize
    } else {
        return banded_gapped_identity(query, reference, ref_start, ref_end, ignore_n);
    };
    edit_identity(n, m, edit_distance)
}

fn diag_cell(mut cell: DpCell, qb: Option<u8>, rb: Option<u8>, ignore_n: bool) -> DpCell {
    if matches!((qb, rb), (Some(a), Some(b)) if a == b) {
        cell.score += 2;
        cell.matches += 1;
        cell.compared += 1;
        cell.denom += 1;
    } else if ignore_n && (qb.is_none() || rb.is_none()) {
        // Keep score and denominator unchanged for ignored ambiguous bases.
    } else {
        cell.score -= 1;
        cell.compared += 1;
        cell.denom += 1;
    }
    cell
}

fn query_gap(mut cell: DpCell, qb: Option<u8>, ignore_n: bool) -> DpCell {
    cell.score -= 1;
    if !(ignore_n && qb.is_none()) {
        cell.compared += 1;
        cell.denom += 1;
    }
    cell
}

fn ref_gap(mut cell: DpCell, rb: Option<u8>, ignore_n: bool) -> DpCell {
    cell.score -= 1;
    if !(ignore_n && rb.is_none()) {
        cell.denom += 1;
    }
    cell
}

fn best_cell(diag: DpCell, up: DpCell, left: DpCell) -> DpCell {
    if diag.score >= up.score && diag.score >= left.score {
        diag
    } else if up.score >= left.score {
        up
    } else {
        left
    }
}

fn better_cell(a: DpCell, b: DpCell) -> DpCell {
    if a.score >= b.score {
        a
    } else {
        b
    }
}

pub fn apply_pair_awareness(
    r1: &mut [Mapping],
    r2: &mut [Mapping],
    min_insert: usize,
    max_insert: usize,
    enabled: bool,
) {
    score_against_mates(r1, r2, min_insert, max_insert, enabled);
    score_against_mates(r2, r1, min_insert, max_insert, enabled);
    if enabled {
        let pair_order = |a: &Mapping, b: &Mapping| {
            b.adjusted_score
                .cmp(&a.adjusted_score)
                .then_with(|| mapping_order(a, b))
        };
        r1.sort_by(pair_order);
        r2.sort_by(pair_order);
        set_ranks(r1);
        set_ranks(r2);
    }
}

pub fn has_proper_pair(
    r1: &[Mapping],
    r2: &[Mapping],
    min_insert: usize,
    max_insert: usize,
) -> bool {
    r1.iter()
        .any(|a| has_proper_mate(a, r2, min_insert, max_insert))
}

/// Whether `mapping` forms a proper pair with any of `mates`.
fn has_proper_mate(
    mapping: &Mapping,
    mates: &[Mapping],
    min_insert: usize,
    max_insert: usize,
) -> bool {
    mates.iter().any(|mate| {
        pair_compatibility(mapping, mate, min_insert, max_insert).relation
            == PairRelation::ProperPair
    })
}

/// Most matched bases over the R1/R2 placement pairs that share a reference.
fn best_same_reference_matches(r1: &[Mapping], r2: &[Mapping]) -> usize {
    r1.iter()
        .flat_map(|a| {
            r2.iter()
                .filter(move |b| b.ref_id == a.ref_id)
                .map(move |b| a.matched_bases + b.matched_bases)
        })
        .max()
        .unwrap_or(0)
}

pub fn limit_mappings(mappings: &mut Vec<Mapping>, top_n: usize) {
    let mut selection = CandidateSelectionWorkspace::default();
    limit_mappings_with_selection(mappings, top_n, &mut selection);
}

/// Allocation-reusing form used by the high-throughput paired mapper.
pub fn limit_mappings_with_workspace(
    mappings: &mut Vec<Mapping>,
    top_n: usize,
    workspace: &mut MappingWorkspace,
) {
    limit_mappings_with_selection(mappings, top_n, &mut workspace.candidate_selection);
}

fn limit_mappings_with_selection(
    mappings: &mut Vec<Mapping>,
    top_n: usize,
    selection: &mut CandidateSelectionWorkspace,
) {
    let boundary = retain_taxon_diverse_mappings(mappings, top_n, selection);
    for mapping in mappings.iter_mut() {
        mapping.candidate_boundary = mapping.candidate_boundary.union(boundary);
    }
    set_ranks(mappings);
}

fn score_against_mates(
    reads: &mut [Mapping],
    mates: &[Mapping],
    min_insert: usize,
    max_insert: usize,
    enabled: bool,
) {
    for read in reads {
        if mates.is_empty() {
            read.pair_status = PairStatus::MateUnmapped;
            read.template_length = 0;
            read.pair_score = 0;
            read.adjusted_score = read.score;
            continue;
        }
        let mut best = PairCompatibility {
            score: i64::MIN,
            template_length: 0,
            relation: PairRelation::DiscordantRef,
        };
        for mate in mates {
            let candidate = pair_compatibility(read, mate, min_insert, max_insert);
            if candidate.score > best.score {
                best = candidate;
            }
        }
        read.pair_score = best.score.max(0);
        read.template_length = best.template_length;
        read.pair_status = PairStatus::Paired(best.relation);
        read.adjusted_score = if enabled {
            read.score + read.pair_score
        } else {
            read.score
        };
    }
}

/// Which reference a mapping's mate landed on, as reported beside it.
///
/// Only [`Self::Same`] carries meaning downstream; the other variants are
/// diagnostic. Modelling it as an enum removes a `String` allocated once per
/// evaluated candidate and makes the "same reference" test typed rather than a
/// comparison against `"="`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum MateRefStatus {
    /// No mate evaluation applies to this mapping.
    NotApplicable,
    /// The mate mapped to this same reference.
    Same,
    /// The mate produced no mapping at all.
    Unmapped,
    /// The mate mapped to a different reference, named here.
    Other(Arc<str>),
    /// The mate has no placement on this reference, and the insert window on
    /// the side where it must lie runs past the end of this reference: the
    /// mate may come from sequence the reference does not contain.
    BeyondEnd,
}

impl MateRefStatus {
    #[inline]
    pub fn is_same(&self) -> bool {
        matches!(self, Self::Same)
    }

    #[inline]
    pub fn is_beyond_end(&self) -> bool {
        matches!(self, Self::BeyondEnd)
    }
}

impl fmt::Display for MateRefStatus {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotApplicable => formatter.write_str("NA"),
            Self::Same => formatter.write_str("="),
            Self::Unmapped => formatter.write_str("*"),
            Self::Other(name) => formatter.write_str(name),
            Self::BeyondEnd => formatter.write_str(">"),
        }
    }
}

/// How two mate placements relate on the reference.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PairRelation {
    ProperPair,
    SameRefBadInsert,
    SameRefBadOrientation,
    DiscordantRef,
}

impl PairRelation {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::ProperPair => "proper_pair",
            Self::SameRefBadInsert => "same_ref_bad_insert",
            Self::SameRefBadOrientation => "same_ref_bad_orientation",
            Self::DiscordantRef => "discordant_ref",
        }
    }
}

/// Pairing state of one emitted mapping. Every value is a fixed label, so an
/// enum replaces what was a `String` allocated once per evaluated candidate.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PairStatus {
    /// Not evaluated against a mate.
    Single,
    /// Evaluated, but the mate produced no mapping.
    MateUnmapped,
    /// Ordinary pair-aware relation.
    Paired(PairRelation),
    /// Placement recovered by mate rescue, with the relation it achieved.
    Rescued(PairRelation),
}

impl PairStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Single => "single",
            Self::MateUnmapped => "mate_unmapped",
            Self::Paired(relation) => relation.as_str(),
            Self::Rescued(PairRelation::ProperPair) => "rescued_proper_pair",
            Self::Rescued(PairRelation::SameRefBadInsert) => "rescued_same_ref_bad_insert",
            Self::Rescued(PairRelation::SameRefBadOrientation) => {
                "rescued_same_ref_bad_orientation"
            }
            Self::Rescued(PairRelation::DiscordantRef) => "rescued_discordant_ref",
        }
    }
}

impl fmt::Display for PairStatus {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.as_str())
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PairCompatibility {
    pub score: i64,
    pub template_length: i64,
    pub relation: PairRelation,
}

/// Pair score of a proper pair, the highest that `pair_compatibility` gives.
const PROPER_PAIR_SCORE: i64 = 80;

/// Most a rescued placement gains for the share of the read that matches.
const RESCUE_MATCH_BONUS: i64 = 1000;

pub fn pair_compatibility(
    a: &Mapping,
    b: &Mapping,
    min_insert: usize,
    max_insert: usize,
) -> PairCompatibility {
    if a.ref_id != b.ref_id {
        return PairCompatibility {
            score: -50,
            template_length: 0,
            relation: PairRelation::DiscordantRef,
        };
    }
    let start = a.ref_start.min(b.ref_start) as i64;
    let end = a.ref_end.max(b.ref_end) as i64;
    let template = end - start;
    let inward_facing = inward_facing_pair(a, b);
    if inward_facing && (min_insert as i64..=max_insert as i64).contains(&template) {
        PairCompatibility {
            score: PROPER_PAIR_SCORE,
            template_length: template,
            relation: PairRelation::ProperPair,
        }
    } else if inward_facing {
        PairCompatibility {
            score: 45,
            template_length: template,
            relation: PairRelation::SameRefBadInsert,
        }
    } else {
        PairCompatibility {
            score: 25,
            template_length: template,
            relation: PairRelation::SameRefBadOrientation,
        }
    }
}

/// Return whether two opposite-strand mappings face inward on the reference.
///
/// Mate labels do not determine which read is leftmost: a fragment sampled
/// from the reverse genomic strand swaps the R1/R2 positions. Comparing
/// mapping midpoints makes this relation symmetric and also handles
/// overlapping inserts. Exact midpoint ties are accepted when the strands
/// are opposite because neither outward geometry can be inferred.
#[inline]
fn inward_facing_pair(a: &Mapping, b: &Mapping) -> bool {
    let a_midpoint_twice = u64::from(a.ref_start) + u64::from(a.ref_end);
    let b_midpoint_twice = u64::from(b.ref_start) + u64::from(b.ref_end);
    match (a.strand, b.strand) {
        (1, -1) => a_midpoint_twice <= b_midpoint_twice,
        (-1, 1) => b_midpoint_twice <= a_midpoint_twice,
        _ => false,
    }
}

pub fn set_mate_status(r1: &mut [Mapping], r2: &mut [Mapping]) {
    // The fallback reference name is shared by every mapping that needs it, so
    // it is interned once per side rather than cloned per mapping.
    let best_r1: Option<Arc<str>> = r1.first().map(|m| Arc::from(m.ref_id.as_str()));
    let best_r2: Option<Arc<str>> = r2.first().map(|m| Arc::from(m.ref_id.as_str()));
    assign_mate_status(r1, r2, best_r2.as_ref());
    assign_mate_status(r2, r1, best_r1.as_ref());
}

/// Mark the placements without a mate on their reference whose mate may lie
/// beyond the reference end: the insert window on the mate's side (after a
/// forward read, before a reverse one) runs past the end, so mate rescue could
/// search only part of it. Only open-ended references are marked
/// ([`RuntimeIndex::set_reference_kinds`]): the end of a marker gene or
/// a sampled segment cuts the sequence a fragment came from, the end of an
/// assembled genome sequence mostly does not.
pub fn mark_mates_beyond_reference_end(
    reads: &mut [Mapping],
    index: &RuntimeIndex,
    max_insert: usize,
) {
    for read in reads
        .iter_mut()
        .filter(|read| !read.mate_ref_status.is_same())
    {
        let ref_id = read.ref_index;
        if !index.is_open_ended(ref_id) {
            continue;
        }
        let window_runs_past_end = if read.strand == 1 {
            read.ref_end as usize + max_insert > index.reference(ref_id).len()
        } else {
            (read.ref_start as usize) < max_insert
        };
        if window_runs_past_end {
            read.mate_ref_status = MateRefStatus::BeyondEnd;
        }
    }
}

fn assign_mate_status(reads: &mut [Mapping], mates: &[Mapping], fallback: Option<&Arc<str>>) {
    for read in reads.iter_mut() {
        read.mate_ref_status = if mates.iter().any(|mate| mate.ref_id == read.ref_id) {
            MateRefStatus::Same
        } else {
            match fallback {
                Some(name) => MateRefStatus::Other(Arc::clone(name)),
                None => MateRefStatus::Unmapped,
            }
        };
    }
}

/// The best placement of `read` beside any of `mate_mappings`. With
/// `seedless_identity`, the read's best ungapped position within that
/// identity is also tried in a long window that holds no seeded candidate
/// (see [`rescue_beside_mate`]).
#[allow(clippy::too_many_arguments)]
pub fn rescue_mate_with_workspace(
    read_id: &str,
    read: &[u8],
    index: &RuntimeIndex,
    mate_mappings: &[Mapping],
    params: MapParams,
    min_insert: usize,
    max_insert: usize,
    seedless_identity: Option<f64>,
    profile: &mut MapProfile,
    workspace: &mut MappingWorkspace,
) -> Vec<Mapping> {
    if read.is_empty() || mate_mappings.is_empty() {
        return Vec::new();
    }
    prepare_mate_rescue_hits(read, index, params, profile, &mut workspace.mate_rescue);
    let mut best = None;
    for mate in mate_mappings {
        rescue_beside_mate(
            read_id,
            read,
            index,
            mate,
            params,
            min_insert,
            max_insert,
            seedless_identity,
            profile,
            workspace,
            &mut best,
        );
    }
    best.into_iter().collect()
}

/// Recover the mates of taxa that seeding placed on one mate only.
///
/// `mate_mappings` are the placements of the other mate, best first, and
/// `own` those of `read`. A taxon is unpaired when none of its placements in
/// `mate_mappings` forms a proper pair with a placement in `own`. Ordinary
/// mate rescue never looks at such a taxon once any other taxon pairs
/// properly, and concordant-only emission then drops it. Here, for the first
/// `max_taxa` unpaired taxa, `read` is searched beside the taxon's best
/// placement. A recovered mate is returned only when its pair matches at
/// least as many bases as the best pair that seeding placed on one reference:
/// the search may add an explanation of the fragment that is as good as the
/// seeded one, never a worse one.
///
/// A taxon whose placement is too weak for that even with a perfectly
/// matching mate is not searched, and the read is seeded only when a search
/// takes place, unless `hits_prepared` says that `workspace` already holds
/// the mate-rescue seed hits of `read`.
#[allow(clippy::too_many_arguments)]
pub fn rescue_competing_mates_with_workspace(
    read_id: &str,
    read: &[u8],
    index: &RuntimeIndex,
    mate_mappings: &[Mapping],
    own: &[Mapping],
    params: MapParams,
    min_insert: usize,
    max_insert: usize,
    max_taxa: usize,
    hits_prepared: bool,
    profile: &mut MapProfile,
    workspace: &mut MappingWorkspace,
) -> Vec<Mapping> {
    let mut rescued = Vec::new();
    if read.is_empty() || max_taxa == 0 {
        return rescued;
    }
    let mut considered = 0usize;
    let mut seeded = hits_prepared;
    let mut seeded_matches = None;
    for (rank, mate) in mate_mappings.iter().enumerate() {
        if considered == max_taxa {
            break;
        }
        let taxon = mate.candidate_groups.profile_taxon;
        let same_taxon = |other: &Mapping| other.candidate_groups.profile_taxon == taxon;
        // Each taxon is considered once, at its best placement.
        if mate_mappings[..rank].iter().any(same_taxon)
            || mate_mappings[rank..].iter().any(|other| {
                same_taxon(other) && has_proper_mate(other, own, min_insert, max_insert)
            })
        {
            continue;
        }
        considered += 1;
        let seeded_matches =
            *seeded_matches.get_or_insert_with(|| best_same_reference_matches(mate_mappings, own));
        if mate.matched_bases + read.len() < seeded_matches {
            continue;
        }
        if !seeded {
            prepare_mate_rescue_hits(read, index, params, profile, &mut workspace.mate_rescue);
            seeded = true;
        }

        let mut candidate = None;
        rescue_beside_mate(
            read_id,
            read,
            index,
            mate,
            params,
            min_insert,
            max_insert,
            None,
            profile,
            workspace,
            &mut candidate,
        );
        if let Some(candidate) = candidate {
            if candidate.matched_bases + mate.matched_bases >= seeded_matches {
                rescued.push(candidate);
            }
        }
    }
    rescued
}

/// Search the insert window around one mate placement for `read`, replacing
/// `best` when the placement found there scores higher.
///
/// A candidate is judged exactly as seeding judges one, so a rescued
/// placement carries the identity and mapped bases of its aligned interval.
/// In a longer window without seeded candidates, the read's best ungapped
/// position within `seedless_identity` is judged as a candidate. When no
/// candidate is found, the read is aligned as a whole at every position of a
/// window of at most 256 bases (`brute_force_rescue`).
///
/// The seed hits of `read` must already be prepared in `workspace`.
#[allow(clippy::too_many_arguments)]
fn rescue_beside_mate(
    read_id: &str,
    read: &[u8],
    index: &RuntimeIndex,
    mate: &Mapping,
    params: MapParams,
    min_insert: usize,
    max_insert: usize,
    seedless_identity: Option<f64>,
    profile: &mut MapProfile,
    workspace: &mut MappingWorkspace,
    best: &mut Option<Mapping>,
) {
    let ref_id = mate.ref_index;
    let reference = index.reference(ref_id);
    if reference.is_empty() {
        return;
    }
    let window_start = (mate.ref_start as usize).saturating_sub(max_insert);
    let window_end = (mate.ref_end as usize)
        .saturating_add(max_insert)
        .min(reference.len());

    let mut candidates = collect_cached_rescue_candidates(
        read.len(),
        ref_id,
        window_start,
        window_end,
        index,
        params,
        profile,
        &mut workspace.mate_rescue,
    );
    // A read without seed hits in a long window is tried at its best ungapped
    // position within `seedless_identity`, judged as any candidate is.
    if candidates.is_empty() && window_end.saturating_sub(window_start) > 256 {
        if let Some((pos, strand)) = seedless_identity.and_then(|identity| {
            best_ungapped_placement(
                &workspace.mate_rescue.coded,
                &reference,
                window_start,
                window_end,
                identity,
            )
        }) {
            candidates.push(Candidate {
                ref_id,
                strand,
                diag: pos as i64,
                seed_count: 0,
                score: 0,
                query_seed_start: 0,
                query_seed_end: read.len(),
                ref_seed_start: pos,
                ref_seed_end: pos + read.len(),
            });
        }
    }
    candidates.sort_unstable_by(|a, b| b.score.cmp(&a.score));
    for candidate in candidates.into_iter().take(params.top_n.max(4)) {
        // A short-read placement scores its candidate's score plus the match
        // and pair bonuses; once that cannot reach `best`, no later candidate can.
        if !params.long_read_chaining
            && best.as_ref().is_some_and(|best| {
                candidate.score + RESCUE_MATCH_BONUS + PROPER_PAIR_SCORE < best.score
            })
        {
            break;
        }
        let Some(mut mapping) = evaluate_candidate(
            read_id,
            &workspace.mate_rescue.coded,
            &candidate,
            index,
            params,
            0,
            profile,
            &mut workspace.edit_distance,
        ) else {
            continue;
        };
        if mapping.ref_end as usize <= window_start || mapping.ref_start as usize >= window_end {
            continue;
        }
        // A rescue window offers few seeds, so the share of the read that
        // matches carries most of the score.
        mapping.score +=
            (mapping.matched_bases as f64 / read.len() as f64 * RESCUE_MATCH_BONUS as f64) as i64;
        keep_better_rescue(best, mapping, mate, min_insert, max_insert);
    }

    if best.is_none() && window_end.saturating_sub(window_start) <= 256 {
        *best = brute_force_rescue(
            read_id,
            &workspace.mate_rescue.coded,
            &reference,
            ref_id,
            mate,
            params,
            min_insert,
            max_insert,
            window_start,
            window_end,
            index,
            profile,
            &mut workspace.edit_distance,
        );
    }
}

/// Start and strand of the ungapped placement of the whole read in
/// `start..end` with the fewest mismatches, if they stay within
/// `1 - identity` of the read's length (ambiguous bases are mismatches);
/// the first such placement on a tie.
fn best_ungapped_placement(
    read: &CodedRead,
    reference: &ReferenceView<'_>,
    start: usize,
    end: usize,
    identity: f64,
) -> Option<(usize, i8)> {
    let len = read.len();
    if len == 0 || end < start + len {
        return None;
    }
    let mut allowed = ((1.0 - identity) * len as f64).floor() as usize;
    let mut best = None;
    for strand in [1i8, -1i8] {
        let query = read.strand(strand);
        'position: for pos in start..=end - len {
            let mut mismatches = 0usize;
            for (offset, &code) in query.iter().enumerate() {
                if reference.code_at(pos + offset) != Some(code) {
                    mismatches += 1;
                    if mismatches > allowed {
                        continue 'position;
                    }
                }
            }
            if mismatches == 0 {
                return Some((pos, strand));
            }
            best = Some((pos, strand));
            // Later starts must match strictly better.
            allowed = mismatches - 1;
        }
    }
    best
}

/// Align the whole read (and its reverse complement) at every start in the
/// window, over reference spans up to 8 bases shorter or longer than the read.
/// Unlike seeded and rescued candidates, identity and mapped fraction are
/// taken over the whole read; the window is at most 256 bases, so this is the
/// fallback for very short references only.
#[allow(clippy::too_many_arguments)]
fn brute_force_rescue(
    read_id: &str,
    read: &CodedRead,
    reference: &ReferenceView<'_>,
    ref_id: u32,
    mate: &Mapping,
    params: MapParams,
    min_insert: usize,
    max_insert: usize,
    window_start: usize,
    window_end: usize,
    index: &RuntimeIndex,
    profile: &mut MapProfile,
    edit_distance: &mut EditDistanceWorkspace,
) -> Option<Mapping> {
    let mut best = None;
    let window_len = window_end.saturating_sub(window_start);
    for strand in [1i8, -1i8] {
        let query = read.strand(strand);
        let min_len = query.len().saturating_sub(8).max(1);
        let max_len = query.len().saturating_add(8).min(reference.len());
        if window_len < min_len || max_len < min_len {
            continue;
        }
        // Identities by start position, then by window length from `min_len`.
        let identities = (window_start..=window_end - min_len)
            .map(|pos| {
                let lens = min_len..=max_len.min(window_end - pos);
                identities_from(query, reference, pos, lens, params, edit_distance)
            })
            .collect::<Vec<_>>();
        for ref_len in min_len..=max_len {
            if window_len < ref_len {
                continue;
            }
            for pos in window_start..=window_end - ref_len {
                let ident = identities[pos - window_start][ref_len - min_len];
                profile.identity_comparisons += 1;
                let mapped_frac = ident.compared as f64 / read.len() as f64;
                let passes = params.no_identity_filter
                    || (ident.compared > 0
                        && ident.value >= params.min_identity
                        && mapped_frac >= params.min_mapped_frac);
                if !passes {
                    continue;
                }
                let base_score = (ident.value * 1000.0) as i64 + ident.compared as i64;
                let mapping = Mapping {
                    read_id: read_id.to_string(),
                    ref_id: index.reference_id(ref_id).to_string(),
                    ref_index: ref_id,
                    ref_start: pos as u32,
                    ref_end: (pos + ref_len) as u32,
                    identity: ident.value,
                    read_len: read.len(),
                    mapped_bases: ident.compared,
                    mate_ref_status: MateRefStatus::NotApplicable,
                    strand,
                    seed_count: 0,
                    score: base_score,
                    second_score: 0,
                    rank: 1,
                    num_mappings: 1,
                    matched_bases: ident.matches,
                    query_start: 0,
                    query_end: read.len(),
                    pair_score: 0,
                    adjusted_score: base_score,
                    template_length: 0,
                    pair_status: PairStatus::Single,
                    mate_number: 0,
                    pair_id: 0,
                    candidate_groups: index.reference_candidate_groups(ref_id),
                    candidate_boundary: CandidateBoundary::COMPLETE,
                    tie_rank: index.reference_tie_rank(ref_id),
                };
                keep_better_rescue(&mut best, mapping, mate, min_insert, max_insert);
            }
        }
    }
    best
}

/// Record how a rescued placement pairs with `mate`, and keep it in `best`
/// when it scores higher than the placement held there.
fn keep_better_rescue(
    best: &mut Option<Mapping>,
    mut mapping: Mapping,
    mate: &Mapping,
    min_insert: usize,
    max_insert: usize,
) {
    let pair = pair_compatibility(&mapping, mate, min_insert, max_insert);
    mapping.pair_score = pair.score.max(0);
    mapping.template_length = pair.template_length;
    mapping.pair_status = PairStatus::Rescued(pair.relation);
    mapping.score += mapping.pair_score;
    mapping.adjusted_score = mapping.score;
    mapping.rank = 1;
    mapping.num_mappings = 1;
    if best.as_ref().is_none_or(|prev| {
        mapping.score > prev.score
            || (mapping.score == prev.score && mapping.identity > prev.identity)
    }) {
        *best = Some(mapping);
    }
}

fn set_ranks(mappings: &mut [Mapping]) {
    let n = mappings.len();
    for (i, mapping) in mappings.iter_mut().enumerate() {
        mapping.rank = i + 1;
        mapping.num_mappings = n;
    }
}

#[cfg(test)]
mod tests {

    /// A read drawn from a random reference with substitutions, insertions and deletions at
    /// `rate`, some ambiguous codes on both, and flanks around it.
    fn banded_case(seed: u64, len: usize, rate: f64, flank: usize) -> (Vec<u8>, Vec<u8>) {
        banded_case_repeat(seed, len, rate, flank, 0)
    }

    /// [`banded_case`] on a tandem repeat of a unit of `unit` codes (5% of them changed), when
    /// `unit` is not 0: cells off the read's path then stay low, as on a genome's repeats.
    fn banded_case_repeat(
        seed: u64,
        len: usize,
        rate: f64,
        flank: usize,
        unit: usize,
    ) -> (Vec<u8>, Vec<u8>) {
        let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let code = |next: &mut dyn FnMut() -> u64| {
            if next().is_multiple_of(500) {
                4
            } else {
                (next() % 4) as u8
            }
        };
        let pattern: Vec<u8> = (0..unit.max(1)).map(|_| code(&mut next)).collect();
        let source: Vec<u8> = (0..len)
            .map(|i| {
                if unit == 0 || next() % 20 == 0 {
                    code(&mut next)
                } else {
                    pattern[i % unit]
                }
            })
            .collect();
        let mut query = Vec::new();
        for &base in &source {
            let roll = (next() % 1_000_000) as f64 / 1_000_000.0;
            if roll < rate / 3.0 {
                query.push(code(&mut next));
            } else if roll < 2.0 * rate / 3.0 {
                query.push(base);
                query.push(code(&mut next));
            } else if roll >= rate {
                query.push(base);
            }
        }
        if query.is_empty() {
            query.push(0);
        }
        let mut reference: Vec<u8> = (0..flank).map(|_| code(&mut next)).collect();
        reference.extend_from_slice(&source);
        reference.extend((0..flank).map(|_| code(&mut next)));
        (query, reference)
    }

    #[test]
    fn banded_edit_distance_equals_the_full_bitvectors() {
        let mut workspace = EditDistanceWorkspace::default();
        let mut cases = 0;
        for seed in 1..400u64 {
            for &(len, rate) in &[
                (5, 0.3),
                (63, 0.1),
                (64, 0.05),
                (65, 0.2),
                (700, 0.07),
                (2_000, 0.15),
                (3_000, 0.5),
            ] {
                let len = len + (seed as usize % 7);
                for flank in [0, 3, len / 20 + 32] {
                    let (query, reference) = banded_case(seed * 31 + len as u64, len, rate, flank);
                    let full = exact_bitvector_edit_distance(
                        &query,
                        reference.iter().copied(),
                        &mut workspace,
                    );
                    let (banded, _) =
                        banded_edit_distance(&query, &reference, false, None, &mut workspace);
                    assert_eq!(
                        banded, full,
                        "global seed {seed} len {len} rate {rate} flank {flank}"
                    );
                    let full = infix_bitvector_edit_distance(
                        &query,
                        reference.iter().copied(),
                        &mut workspace,
                    );
                    let banded =
                        banded_edit_distance(&query, &reference, true, None, &mut workspace);
                    assert_eq!(
                        banded, full,
                        "infix seed {seed} len {len} rate {rate} flank {flank}"
                    );
                    // The reverse roles: a reference shorter than the query.
                    let full = exact_bitvector_edit_distance(
                        &reference,
                        query.iter().copied(),
                        &mut workspace,
                    );
                    let (banded, _) =
                        banded_edit_distance(&reference, &query, false, None, &mut workspace);
                    assert_eq!(banded, full, "global swapped seed {seed} len {len}");
                    let full = infix_bitvector_edit_distance(
                        &reference,
                        query.iter().copied(),
                        &mut workspace,
                    );
                    let banded =
                        banded_edit_distance(&reference, &query, true, None, &mut workspace);
                    assert_eq!(banded, full, "infix swapped seed {seed} len {len}");
                    cases += 4;
                }
            }
        }
        assert!(cases > 30_000);
    }

    /// A query and `LANES` windows around variants of its source (substitutions, indels,
    /// different flanks): the windows of one read part on near-identical genomes.
    fn lanes_case(seed: u64, len: usize, rate: f64, unit: usize) -> (Vec<u8>, Vec<Vec<u8>>) {
        let (query, reference) = banded_case_repeat(seed, len, rate, len / 20 + 32, unit);
        let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let windows = (0..LANES)
            .map(|l| {
                let mut w: Vec<u8> = Vec::with_capacity(reference.len() + 16);
                let trim_left = (next() % 40) as usize * usize::from(l % 2 == 1);
                for &base in &reference[trim_left.min(reference.len() - 1)..] {
                    match next() % 400 {
                        0 => w.push((next() % 4) as u8),
                        1 => {}
                        2 => {
                            w.push(base);
                            w.push((next() % 4) as u8);
                        }
                        _ => w.push(base),
                    }
                }
                if l == 3 && w.len() > 50 {
                    w.truncate(w.len() - (next() % 50) as usize);
                }
                if w.is_empty() {
                    w.push(0);
                }
                w
            })
            .collect();
        (query, windows)
    }

    /// The AVX2 and AVX-512 column steps and the portable one leave the same bits: deltas,
    /// captured states and carries, for random deltas, masks, codes (all eight) and bands (lanes
    /// out, lanes sharing blocks).
    #[test]
    fn lanes_column_paths_agree() {
        #[cfg(target_arch = "x86_64")]
        {
            if !std::is_x86_feature_detected!("avx2") {
                return;
            }
            let avx512 = std::is_x86_feature_detected!("avx512f")
                && std::is_x86_feature_detected!("avx512vl");
            let mut state = 0x2545_F491_4F6C_DD1Du64;
            let mut next = move || {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state
            };
            for case in 0..4000 {
                let blocks = 1 + (next() % 12) as usize;
                let pv0: Vec<[u64; LANES]> = (0..blocks)
                    .map(|_| [next(), next(), next(), next()])
                    .collect();
                let mv0: Vec<[u64; LANES]> =
                    pv0.iter().map(|words| words.map(|w| next() & !w)).collect();
                let lane_peq: Vec<[u64; 8]> = (0..blocks)
                    .map(|_| {
                        let mut masks = [0u64; 8];
                        for mask in masks.iter_mut() {
                            *mask = next();
                        }
                        masks
                    })
                    .collect();
                let mut lanes = [BandLane::default(); LANES];
                let mut codes = [OTHER_BASE; LANES];
                let mut events = [usize::MAX; 2 * LANES];
                for l in 0..LANES {
                    if l == 0 || next() % 4 != 0 {
                        let a = (next() % blocks as u64) as usize;
                        let b = (next() % blocks as u64) as usize;
                        lanes[l].running = true;
                        lanes[l].first = a.min(b);
                        lanes[l].last = a.max(b);
                        codes[l] = (next() % 8) as u8;
                        events[2 * l] = lanes[l].first;
                        events[2 * l + 1] = lanes[l].last;
                    }
                }
                events.sort_unstable();
                let infix = case % 2 == 0;
                let (mut pv_a, mut mv_a, mut lanes_a) = (pv0.clone(), mv0.clone(), lanes);
                let (mut pv_b, mut mv_b, mut lanes_b) = (pv0.clone(), mv0.clone(), lanes);
                lanes_column(
                    &mut pv_a,
                    &mut mv_a,
                    &lane_peq,
                    &codes,
                    &events,
                    infix,
                    &mut lanes_a,
                );
                // SAFETY: AVX2 was detected above; every event lies inside the blocks.
                unsafe {
                    lanes_column_avx2(
                        &mut pv_b,
                        &mut mv_b,
                        &lane_peq,
                        &codes,
                        &events,
                        infix,
                        &mut lanes_b,
                    )
                };
                assert_eq!(pv_a, pv_b, "case {case}");
                assert_eq!(mv_a, mv_b, "case {case}");
                let captured = |lane: &BandLane| {
                    (
                        lane.top_ph,
                        lane.top_mh,
                        lane.ph,
                        lane.mh,
                        lane.carry,
                        lane.shift_positive,
                        lane.shift_negative,
                    )
                };
                for l in 0..LANES {
                    assert_eq!(
                        captured(&lanes_a[l]),
                        captured(&lanes_b[l]),
                        "case {case} lane {l}"
                    );
                }
                if avx512 {
                    let (mut pv_c, mut mv_c, mut lanes_c) = (pv0.clone(), mv0.clone(), lanes);
                    // SAFETY: AVX-512F and VL were detected above; as above.
                    unsafe {
                        lanes_column_avx512(
                            &mut pv_c,
                            &mut mv_c,
                            &lane_peq,
                            &codes,
                            &events,
                            infix,
                            &mut lanes_c,
                        )
                    };
                    assert_eq!(pv_a, pv_c, "avx512 case {case}");
                    assert_eq!(mv_a, mv_c, "avx512 case {case}");
                    for l in 0..LANES {
                        assert_eq!(
                            captured(&lanes_a[l]),
                            captured(&lanes_c[l]),
                            "avx512 case {case} lane {l}"
                        );
                    }
                }
            }
            eprintln!(
                "lanes_column_paths_agree: AVX-512 path {}",
                if avx512 { "checked" } else { "not on this CPU" }
            );
        }
    }

    /// A query and `LANES` copies of it with substitutions and indels at `rate` (the windows
    /// of a global alignment: the read part's interval on near-identical genomes).
    fn lanes_global_case(seed: u64, len: usize, rate: f64) -> (Vec<u8>, Vec<Vec<u8>>) {
        let mut state = seed.wrapping_mul(0xD134_2543_DE82_EF95) | 1;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let query: Vec<u8> = (0..len).map(|_| (next() % 4) as u8).collect();
        let windows = (0..LANES)
            .map(|l| {
                let lane_rate = rate * (0.5 + 0.4 * l as f64);
                let mut w = Vec::with_capacity(len + 16);
                for &base in &query {
                    let roll = (next() % 1_000_000) as f64 / 1_000_000.0;
                    if roll < lane_rate / 3.0 {
                        w.push((base + 1 + (next() % 3) as u8) % 4);
                    } else if roll < 2.0 * lane_rate / 3.0 {
                    } else if roll < lane_rate {
                        w.push(base);
                        w.push((next() % 4) as u8);
                    } else {
                        w.push(base);
                    }
                }
                if w.is_empty() {
                    w.push(0);
                }
                w
            })
            .collect();
        (query, windows)
    }

    /// The lanes give each window what [`banded_pass`] gives it, for every `k`, in both modes;
    /// the driver gives the exact distances.
    fn check_lanes(
        query: &[u8],
        windows: &[Vec<u8>],
        infix: bool,
        label: &str,
        workspace: &mut EditDistanceWorkspace,
    ) -> usize {
        let m = query.len();
        let exact: Vec<(usize, usize)> = windows
            .iter()
            .map(|w| {
                if infix {
                    infix_bitvector_edit_distance(query, w.iter().copied(), workspace)
                } else {
                    (
                        exact_bitvector_edit_distance(query, w.iter().copied(), workspace),
                        w.len(),
                    )
                }
            })
            .collect();
        let most = |l: usize| if infix { m } else { m.max(windows[l].len()) };
        let mut cases = 0;
        // Every k from far too small to the most, the same for all lanes and mixed.
        for &scale in &[0.3, 0.8, 0.95, 1.0, 1.05, 1.5, 3.0] {
            for mixed in [false, true] {
                let ks: [usize; LANES] = std::array::from_fn(|l| {
                    let f = if mixed {
                        scale * (0.7 + 0.25 * l as f64)
                    } else {
                        scale
                    };
                    ((exact[l].0 as f64 * f) as usize).min(most(l))
                });
                load_lane_masks(query, workspace);
                let lanes = banded_pass_lanes(
                    m,
                    std::array::from_fn(|l| windows[l].as_slice()),
                    ks,
                    infix,
                    workspace,
                );
                for l in 0..LANES {
                    load_query_masks(query, workspace);
                    let scalar = banded_pass(m, &windows[l], ks[l], infix, workspace);
                    assert_eq!(lanes[l], scalar, "{label} lane {l} k {}", ks[l]);
                    if let Some(found) = scalar {
                        assert_eq!(found, exact[l], "{label} lane {l}");
                    }
                    cases += 1;
                }
            }
        }
        // Fewer windows than lanes, and the batch driver.
        load_lane_masks(query, workspace);
        let two = banded_pass_lanes(
            m,
            [windows[0].as_slice(), &[], windows[2].as_slice(), &[]],
            [most(0), m, most(2), m],
            infix,
            workspace,
        );
        assert_eq!(two, [Some(exact[0]), None, Some(exact[2]), None], "{label}");
        // Window counts that leave a batch of one (the scalar pass), with and without a hint.
        let all_refs: Vec<&[u8]> = windows
            .iter()
            .chain(windows.iter())
            .map(|w| w.as_slice())
            .collect();
        for count in [1, 2, 5, 2 * LANES] {
            let refs = &all_refs[..count];
            for hint in [None, Some(0.0), Some(0.05), Some(0.5)] {
                let all = banded_distances(query, refs, hint, infix, workspace);
                for (i, found) in all.iter().enumerate() {
                    assert_eq!(
                        *found,
                        exact[i % LANES],
                        "{label} driver {count} window {i} hint {hint:?}"
                    );
                }
            }
        }
        cases
    }

    #[test]
    fn lanes_give_each_window_the_scalar_pass() {
        let mut workspace = EditDistanceWorkspace::default();
        let mut cases = 0;
        for seed in 1..160u64 {
            for &(len, rate, unit) in &[
                (40, 0.2, 0),
                (64, 0.1, 0),
                (130, 0.15, 0),
                (700, 0.08, 0),
                (1_500, 0.12, 0),
                (2_000, 0.2, 3),
                (900, 0.1, 64),
            ] {
                let (query, windows) = lanes_case(seed * 17 + len as u64, len, rate, unit);
                for infix in [true, false] {
                    let label = format!("flanked seed {seed} len {len} unit {unit} infix {infix}");
                    cases += check_lanes(&query, &windows, infix, &label, &mut workspace);
                }
            }
            for &(len, rate) in &[
                (50, 0.2),
                (64, 0.05),
                (129, 0.1),
                (600, 0.12),
                (1_000, 0.03),
                (2_500, 0.15),
            ] {
                let (query, windows) = lanes_global_case(seed * 31 + len as u64, len, rate);
                for infix in [false, true] {
                    let label = format!("copies seed {seed} len {len} infix {infix}");
                    cases += check_lanes(&query, &windows, infix, &label, &mut workspace);
                }
            }
        }
        assert!(cases > 40_000);
    }

    #[test]
    fn banded_edit_distance_is_exact_with_any_hint() {
        let mut workspace = EditDistanceWorkspace::default();
        for seed in 1..200u64 {
            for &(len, rate, unit) in &[
                (70, 0.1, 0),
                (900, 0.08, 0),
                (2_000, 0.2, 0),
                (1_500, 0.1, 3),
            ] {
                let (query, reference) =
                    banded_case_repeat(seed * 13 + len as u64, len, rate, len / 20 + 32, unit);
                let global = exact_bitvector_edit_distance(
                    &query,
                    reference.iter().copied(),
                    &mut workspace,
                );
                let infix = infix_bitvector_edit_distance(
                    &query,
                    reference.iter().copied(),
                    &mut workspace,
                );
                for hint in [0.0, 0.01, 0.05, 0.1, 0.3, 0.9, 2.0] {
                    let (banded, _) =
                        banded_edit_distance(&query, &reference, false, Some(hint), &mut workspace);
                    assert_eq!(banded, global, "global seed {seed} len {len} hint {hint}");
                    let banded =
                        banded_edit_distance(&query, &reference, true, Some(hint), &mut workspace);
                    assert_eq!(banded, infix, "infix seed {seed} len {len} hint {hint}");
                }
            }
        }
    }

    #[test]
    fn banded_edit_distance_equals_the_full_bitvectors_on_repeats() {
        let mut workspace = EditDistanceWorkspace::default();
        for seed in 1..300u64 {
            for &(len, rate) in &[(40, 0.2), (130, 0.1), (900, 0.08), (2_500, 0.15)] {
                for unit in [1, 2, 3, 7, 64, 100] {
                    for flank in [0, len / 20 + 32] {
                        let (query, reference) =
                            banded_case_repeat(seed * 7 + unit as u64, len, rate, flank, unit);
                        for (a, b) in [(&query, &reference), (&reference, &query)] {
                            let full =
                                exact_bitvector_edit_distance(a, b.iter().copied(), &mut workspace);
                            let (banded, _) =
                                banded_edit_distance(a, b, false, None, &mut workspace);
                            assert_eq!(
                                banded, full,
                                "global seed {seed} len {len} unit {unit} flank {flank}"
                            );
                            let full =
                                infix_bitvector_edit_distance(a, b.iter().copied(), &mut workspace);
                            let banded = banded_edit_distance(a, b, true, None, &mut workspace);
                            assert_eq!(
                                banded, full,
                                "infix seed {seed} len {len} unit {unit} flank {flank}"
                            );
                        }
                    }
                }
            }
        }
    }
    use super::*;
    use crate::seeds::seeds;
    use crate::{
        index::{
            Index, IndexHeader, Reference, SeedOccurrence, SeedTable, INDEX_MAGIC, INDEX_VERSION,
        },
        seeds::SeedMode,
        sequence::{pack_dna_2bit, BitMask},
    };

    fn tiny_runtime_index() -> RuntimeIndex {
        let seq = b"ACGTACGTACGTACGTACGT".to_vec();
        let reference = Reference {
            id: "r1".to_string(),
            len: seq.len() as u64,
            packed_bases: pack_dna_2bit(&seq),
            ambiguous: BitMask::from_ambiguous(&seq),
        };
        let mut seed_rows = seeds(&seq, 8, 4, SeedMode::Minimizer)
            .into_iter()
            .map(|s| {
                (
                    s.hash,
                    SeedOccurrence {
                        ref_id: 0,
                        pos: s.pos,
                    },
                )
            })
            .collect::<Vec<_>>();
        seed_rows
            .sort_unstable_by_key(|(hash, occurrence)| (*hash, occurrence.ref_id, occurrence.pos));
        let mut seed_table = SeedTable::default();
        let mut i = 0usize;
        while i < seed_rows.len() {
            let hash = seed_rows[i].0;
            let mut j = i + 1;
            while j < seed_rows.len() && seed_rows[j].0 == hash {
                j += 1;
            }
            let occurrences = seed_rows[i..j]
                .iter()
                .map(|(_, occurrence)| *occurrence)
                .collect::<Vec<_>>();
            seed_table
                .push_occurrence_group(hash, &occurrences)
                .expect("valid tiny seed group");
            i = j;
        }
        let index = Index {
            header: IndexHeader {
                magic: INDEX_MAGIC,
                version: INDEX_VERSION,
                metam_version: "test".to_string(),
                k: 8,
                w: 4,
                seed_mode: SeedMode::Minimizer,
                max_occ: 100,
                hash_bits: 64,
                exact_randstrobe_match: false,
                strobe_start_dist: None,
                reference_count: 1,
                total_reference_bases: seq.len() as u64,
                indexed_seed_hashes: seed_table.group_count() as u64,
                indexed_seed_occurrences: seed_table.occurrence_count() as u64,
                filtered_seed_hashes: 0,
                reference_storage_bytes: 0,
                created_unix_seconds: 0,
            },
            references: vec![reference],
            seed_table,
        };
        RuntimeIndex::new(index)
    }

    fn deterministic_read(len: usize) -> Vec<u8> {
        let mut state = 0x6eed_5eed_1234_5678u64;
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407 + i as u64);
            out.push(match (state >> 62) & 3 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            });
        }
        out
    }

    #[test]
    fn band_limited_row_clear_matches_full_row_clear() {
        // The band-limited clear is an optimization only: it must agree with the
        // previous full-row clear on every input, including the shapes that
        // exercise the band edges (query longer than reference and vice versa,
        // spans below and above the 64-cell band floor, and ambiguous bases).
        let mut state = 0x51ed_5eed_0bad_c0deu64;
        let mut compared = 0usize;
        for case in 0..240usize {
            let query_len = 1 + (case * 7 % 300);
            let ref_len = 1 + (case * 13 % 400);
            let query = codes(&deterministic_bases(&mut state, query_len));
            let reference_sequence = deterministic_bases(&mut state, ref_len);
            let reference = owned_reference("band", &reference_sequence);
            let reference = ReferenceView::Owned(&reference);
            for ignore_n in [false, true] {
                let banded =
                    banded_gapped_identity(&query, &reference, 0, reference.len(), ignore_n);
                let oracle = banded_gapped_identity_full_row_clear(
                    &query,
                    &reference,
                    0,
                    reference.len(),
                    ignore_n,
                );
                assert_eq!(
                    (banded.matches, banded.compared, banded.denom),
                    (oracle.matches, oracle.compared, oracle.denom),
                    "case {case} n={query_len} m={ref_len} ignore_n={ignore_n}"
                );
                assert_eq!(banded.value.to_bits(), oracle.value.to_bits());
                compared += 1;
            }
        }
        assert_eq!(compared, 480);
    }

    /// Base codes of `bases`, as the mapper compares them.
    fn codes(bases: &[u8]) -> Vec<u8> {
        CodedRead::new(bases).forward
    }

    #[test]
    fn coded_reverse_strand_is_the_coded_reverse_complement() {
        let read = b"ACGTNacgtuURYx";
        let coded = CodedRead::new(read);
        assert_eq!(coded.strand(1), codes(read).as_slice());
        assert_eq!(coded.strand(-1), codes(&revcomp(read)).as_slice());
        assert_eq!(coded.len(), read.len());
    }

    fn deterministic_bases(state: &mut u64, len: usize) -> Vec<u8> {
        (0..len)
            .map(|_| {
                *state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                match (*state >> 61) & 7 {
                    0 => b'N',
                    1 | 2 => b'A',
                    3 | 4 => b'C',
                    5 => b'G',
                    _ => b'T',
                }
            })
            .collect()
    }

    fn short_test_params() -> MapParams {
        MapParams {
            top_n: 5,
            score_ratio: 0.8,
            min_seeds: 1,
            min_identity: 0.8,
            min_mapped_frac: 0.5,
            min_mapped_len: None,
            no_identity_filter: false,
            ignore_n: false,
            identity_mode: IdentityMode::Gapped,
            diag_bin_size: 1,
            extension_max_mismatches: 4,
            full_read_interval: false,
            fast_long_read_identity: false,
            long_read_chaining: false,
            long_read_extension: LongReadExtension::None,
            query_seed_stride: 1,
            long_read_rescue: false,
            long_read_rescue_limit: None,
            level_long_reads: false,
        }
    }

    fn candidate_signature(
        candidate: &Candidate,
    ) -> (u32, i8, i64, usize, i64, usize, usize, usize, usize) {
        (
            candidate.ref_id,
            candidate.strand,
            candidate.diag,
            candidate.seed_count,
            candidate.score,
            candidate.query_seed_start,
            candidate.query_seed_end,
            candidate.ref_seed_start,
            candidate.ref_seed_end,
        )
    }

    #[test]
    fn cached_mate_rescue_hits_preserve_windowed_candidates() {
        let index = tiny_runtime_index();
        let read = b"ACGTACGTACGT";

        for chained in [false, true] {
            let mut params = short_test_params();
            params.long_read_chaining = chained;
            let mut workspace = MateRescueWorkspace::default();
            let mut cached_profile = MapProfile::default();
            prepare_mate_rescue_hits(read, &index, params, &mut cached_profile, &mut workspace);
            let cached_query_seeds = cached_profile.total_query_seeds;
            let cached_seed_hits = cached_profile.total_seed_hits;

            for (window_start, window_end) in [(0usize, 20usize), (4, 16)] {
                let mut expected_profile = MapProfile::default();
                let expected =
                    collect_candidates(read, &index, params, &mut expected_profile, |occurrence| {
                        occurrence.ref_id == 0
                            && (window_start..window_end).contains(&(occurrence.pos as usize))
                    });
                let actual = collect_cached_rescue_candidates(
                    read.len(),
                    0,
                    window_start,
                    window_end,
                    &index,
                    params,
                    &mut cached_profile,
                    &mut workspace,
                );
                let expected = expected.iter().map(candidate_signature).collect::<Vec<_>>();
                let actual = actual.iter().map(candidate_signature).collect::<Vec<_>>();
                assert_eq!(actual, expected, "chained={chained}");
            }

            assert_eq!(cached_profile.total_query_seeds, cached_query_seeds);
            assert_eq!(cached_profile.total_seed_hits, cached_seed_hits);
        }
    }

    fn owned_reference(id: &str, sequence: &[u8]) -> Reference {
        Reference {
            id: id.to_string(),
            len: sequence.len() as u64,
            packed_bases: pack_dna_2bit(sequence),
            ambiguous: BitMask::from_ambiguous(sequence),
        }
    }

    fn mutate_every(seq: &[u8], stride: usize) -> Vec<u8> {
        seq.iter()
            .enumerate()
            .map(|(i, base)| {
                if i % stride == 0 {
                    match base {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        b'T' => b'A',
                        _ => b'N',
                    }
                } else {
                    *base
                }
            })
            .collect()
    }

    fn full_edit_distance(query: &[u8], reference: &[u8]) -> usize {
        let mut previous = (0..=reference.len()).collect::<Vec<_>>();
        let mut current = vec![0usize; reference.len() + 1];
        for (i, &query_base) in query.iter().enumerate() {
            current[0] = i + 1;
            let query_code = base_code(query_base);
            for (j, &reference_base) in reference.iter().enumerate() {
                let reference_code = base_code(reference_base);
                let substitution = usize::from(
                    !matches!((query_code, reference_code), (Some(a), Some(b)) if a == b),
                );
                current[j + 1] = previous[j + 1]
                    .saturating_add(1)
                    .min(current[j].saturating_add(1))
                    .min(previous[j].saturating_add(substitution));
            }
            std::mem::swap(&mut previous, &mut current);
        }
        previous[reference.len()]
    }

    #[test]
    fn exact_bitvector_distance_matches_full_dp_across_word_boundaries() {
        let lengths = [1usize, 2, 7, 31, 63, 64, 65, 95, 127, 128, 129, 191];
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut workspace = EditDistanceWorkspace::default();

        for query_len in lengths {
            for reference_len in lengths {
                for _ in 0..3 {
                    let mut sequence = |len: usize| {
                        (0..len)
                            .map(|_| {
                                state = state
                                    .wrapping_mul(6364136223846793005)
                                    .wrapping_add(1442695040888963407);
                                match state % 11 {
                                    0 => b'N',
                                    1..=3 => b'A',
                                    4..=5 => b'C',
                                    6..=7 => b'G',
                                    _ => b'T',
                                }
                            })
                            .collect::<Vec<_>>()
                    };
                    let query = sequence(query_len);
                    let reference = sequence(reference_len);
                    let expected = full_edit_distance(&query, &reference);
                    let observed = exact_bitvector_edit_distance(
                        &codes(&query),
                        reference.iter().map(|base| base_code(*base).unwrap_or(4)),
                        &mut workspace,
                    );
                    assert_eq!(
                        observed, expected,
                        "query_len={query_len}, reference_len={reference_len}"
                    );
                }
            }
        }
    }

    #[test]
    fn exact_bitvector_workspace_is_safe_to_reuse_for_smaller_queries() {
        let mut workspace = EditDistanceWorkspace::default();
        let large_query = deterministic_read(513);
        let large_reference = mutate_every(&large_query, 17);
        let large = exact_bitvector_edit_distance(
            &codes(&large_query),
            large_reference
                .iter()
                .map(|base| base_code(*base).unwrap_or(4)),
            &mut workspace,
        );
        assert_eq!(large, full_edit_distance(&large_query, &large_reference));

        let query = b"ACGTNAC";
        let reference = b"AGGTNTC";
        let observed = exact_bitvector_edit_distance(
            &codes(query),
            reference.iter().map(|base| base_code(*base).unwrap_or(4)),
            &mut workspace,
        );
        assert_eq!(observed, full_edit_distance(query, reference));
    }

    #[test]
    fn exact_bitvector_distance_handles_long_indel_drift_and_ambiguous_bases() {
        let mut query = deterministic_read(1_025);
        query[64] = b'N';
        query[512] = b'u';

        // Exercise both insertion and deletion drift beyond several 64-bit
        // boundaries. Ambiguous symbols use code 4 on the reference side but
        // have no query equality mask, so every ambiguous comparison costs
        // one unless `--ignore-n` selects the scalar path.
        let mut reference = Vec::with_capacity(query.len());
        reference.extend_from_slice(&query[..197]);
        reference.extend_from_slice(b"ACGTNNN");
        reference.extend_from_slice(&query[197..733]);
        reference.extend_from_slice(&query[750..]);
        for position in (41..reference.len()).step_by(97) {
            reference[position] = match reference[position].to_ascii_uppercase() {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }

        let expected = full_edit_distance(&query, &reference);
        let mut workspace = EditDistanceWorkspace::default();
        let observed = exact_bitvector_edit_distance(
            &codes(&query),
            reference.iter().map(|base| base_code(*base).unwrap_or(4)),
            &mut workspace,
        );
        assert_eq!(observed, expected);
    }

    #[test]
    fn exact_long_read_identity_never_falls_below_legacy_banded_identity() {
        let mut state = 0xd1b5_4a32_d192_ed03u64;
        let mut workspace = EditDistanceWorkspace::default();

        // Deterministic pseudo-random substitutions and indels exercise long
        // intervals, ambiguous symbols, unequal lengths, and workspace reuse.
        // The legacy dynamic program minimizes over a subset of the paths
        // considered by exact global Levenshtein distance, so its identity may
        // be equal or lower, but never higher.
        for case in 0..24usize {
            let query_len = 513 + (state as usize % 1_536);
            let query = deterministic_bases(&mut state, query_len);
            let mut reference_sequence = query.clone();

            let substitutions = 1 + query_len / (31 + case % 23);
            for _ in 0..substitutions {
                state = state
                    .wrapping_mul(2862933555777941757)
                    .wrapping_add(3037000493);
                let position = state as usize % reference_sequence.len();
                reference_sequence[position] = match reference_sequence[position] {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    b'T' => b'A',
                    _ => b'T',
                };
            }

            let inserted_len = 1 + (case * 17 % 79);
            let inserted = deterministic_bases(&mut state, inserted_len);
            let insert_at = 1 + state as usize % (reference_sequence.len() - 1);
            reference_sequence.splice(insert_at..insert_at, inserted);

            if case % 2 == 0 {
                let deleted_len = 1 + (case * 11 % 61);
                if reference_sequence.len() > deleted_len + 2 {
                    let delete_at = 1
                        + (state.rotate_left(17) as usize
                            % (reference_sequence.len() - deleted_len - 1));
                    reference_sequence.drain(delete_at..delete_at + deleted_len);
                }
            }

            let reference = owned_reference("property", &reference_sequence);
            let reference = ReferenceView::Owned(&reference);
            let query = codes(&query);
            let legacy = scalar_banded_edit_identity(&query, &reference, 0, reference.len(), false);
            let exact = fast_edit_identity(
                &query,
                &reference,
                0,
                reference.len(),
                false,
                &mut workspace,
            );
            assert!(
                exact.matches >= legacy.matches,
                "case={case} query_len={} reference_len={} exact={} legacy={}",
                query.len(),
                reference.len(),
                exact.value,
                legacy.value
            );
        }
    }

    #[test]
    fn exact_identity_can_cross_the_long_read_rescue_boundary() {
        // Keep both sequences the same length, but insert 128 bases near the
        // left and remove 128 much later. The optimal path temporarily drifts
        // beyond the legacy 96-base diagonal band and then returns. Exact
        // identity recovers the homologous middle; the banded approximation
        // cannot, which is precisely the case that motivated the Myers kernel.
        let query = deterministic_read(4_096);
        let mut state = 0xa076_1d64_78bd_642fu64;
        let inserted = deterministic_bases(&mut state, 128);
        let mut reference_sequence = Vec::with_capacity(query.len());
        reference_sequence.extend_from_slice(&query[..512]);
        reference_sequence.extend_from_slice(&inserted);
        reference_sequence.extend_from_slice(&query[512..3_072]);
        reference_sequence.extend_from_slice(&query[3_200..]);
        assert_eq!(reference_sequence.len(), query.len());

        let reference = owned_reference("drift", &reference_sequence);
        let reference = ReferenceView::Owned(&reference);
        let query = codes(&query);
        let legacy = scalar_banded_edit_identity(&query, &reference, 0, reference.len(), false);
        let mut workspace = EditDistanceWorkspace::default();
        let exact = fast_edit_identity(
            &query,
            &reference,
            0,
            reference.len(),
            false,
            &mut workspace,
        );

        assert!(exact.value >= LONG_READ_RESCUE_IDENTITY, "{exact:?}");
        assert!(legacy.value < LONG_READ_RESCUE_IDENTITY, "{legacy:?}");
        assert!(exact.value > legacy.value);

        let mut params = default_long_read_test_params();
        params.min_identity = 0.80;
        let legacy_mapping = test_mapping("read", "drift", 0, 100, 100, legacy.value, 100);
        let exact_mapping = test_mapping("read", "drift", 0, 100, 100, exact.value, 100);
        assert!(should_rescue_long_read(&[legacy_mapping], params));
        assert!(!should_rescue_long_read(&[exact_mapping], params));
    }

    fn biased_long_read_runtime_index(read: &[u8]) -> RuntimeIndex {
        let wrong = mutate_every(read, 7);
        let correct = read.to_vec();
        let references = vec![
            Reference {
                id: "wrong_species".to_string(),
                len: wrong.len() as u64,
                packed_bases: pack_dna_2bit(&wrong),
                ambiguous: BitMask::from_ambiguous(&wrong),
            },
            Reference {
                id: "correct_species".to_string(),
                len: correct.len() as u64,
                packed_bases: pack_dna_2bit(&correct),
                ambiguous: BitMask::from_ambiguous(&correct),
            },
        ];

        let query_seeds = seeds(read, 8, 4, SeedMode::Minimizer);
        assert!(query_seeds.len() > 20);
        let mut seed_rows = Vec::new();
        for seed in query_seeds.iter().step_by(2).take(80) {
            seed_rows.push((
                seed.hash,
                SeedOccurrence {
                    ref_id: 0,
                    pos: seed.pos,
                },
            ));
        }
        let mut correct_indices = vec![0, query_seeds.len() / 2, query_seeds.len() - 1];
        correct_indices.sort_unstable();
        correct_indices.dedup();
        for i in correct_indices {
            let seed = query_seeds[i];
            seed_rows.push((
                seed.hash,
                SeedOccurrence {
                    ref_id: 1,
                    pos: seed.pos,
                },
            ));
        }
        seed_rows
            .sort_unstable_by_key(|(hash, occurrence)| (*hash, occurrence.ref_id, occurrence.pos));

        let mut seed_table = SeedTable::default();
        let mut i = 0usize;
        while i < seed_rows.len() {
            let hash = seed_rows[i].0;
            let mut j = i + 1;
            while j < seed_rows.len() && seed_rows[j].0 == hash {
                j += 1;
            }
            let occurrences = seed_rows[i..j]
                .iter()
                .map(|(_, occurrence)| *occurrence)
                .collect::<Vec<_>>();
            seed_table
                .push_occurrence_group(hash, &occurrences)
                .expect("valid biased seed group");
            i = j;
        }
        seed_table.rebuild_lookup_index();

        let index = Index {
            header: IndexHeader {
                magic: INDEX_MAGIC,
                version: INDEX_VERSION,
                metam_version: "test".to_string(),
                k: 8,
                w: 4,
                seed_mode: SeedMode::Minimizer,
                max_occ: 100,
                hash_bits: 64,
                exact_randstrobe_match: false,
                strobe_start_dist: None,
                reference_count: references.len(),
                total_reference_bases: references.iter().map(|r| r.len).sum(),
                indexed_seed_hashes: seed_table.group_count() as u64,
                indexed_seed_occurrences: seed_table.occurrence_count() as u64,
                filtered_seed_hashes: 0,
                reference_storage_bytes: 0,
                created_unix_seconds: 0,
            },
            references,
            seed_table,
        };
        RuntimeIndex::new(index)
    }

    #[test]
    fn maps_forward_read() {
        let idx = tiny_runtime_index();
        let mut profile = MapProfile::default();
        let out = map_read(
            "r",
            b"ACGTACGTACGT",
            &idx,
            MapParams {
                top_n: 5,
                score_ratio: 0.8,
                min_seeds: 1,
                min_identity: 0.8,
                min_mapped_frac: 0.5,
                min_mapped_len: None,
                no_identity_filter: false,
                ignore_n: false,
                identity_mode: IdentityMode::Gapped,
                diag_bin_size: 1,
                extension_max_mismatches: 4,
                full_read_interval: false,
                fast_long_read_identity: false,
                long_read_chaining: false,
                long_read_extension: LongReadExtension::None,
                query_seed_stride: 1,
                long_read_rescue: false,
                long_read_rescue_limit: None,
                level_long_reads: false,
            },
            &mut profile,
        );
        assert!(!out.is_empty());
        assert_eq!(out[0].ref_id, "r1");
        assert!(out[0].identity >= 0.99);
    }

    #[test]
    fn long_read_rescue_reranks_low_seed_true_hit_by_identity() {
        let read = deterministic_read(1200);
        let idx = biased_long_read_runtime_index(&read);
        let mut profile = MapProfile::default();
        let out = map_read(
            "ont",
            &read,
            &idx,
            MapParams {
                top_n: 1,
                score_ratio: 0.8,
                min_seeds: 2,
                min_identity: 0.8,
                min_mapped_frac: 0.3,
                min_mapped_len: None,
                no_identity_filter: false,
                ignore_n: false,
                identity_mode: IdentityMode::Gapped,
                diag_bin_size: 128,
                extension_max_mismatches: 40,
                full_read_interval: true,
                fast_long_read_identity: true,
                long_read_chaining: true,
                long_read_extension: LongReadExtension::None,
                query_seed_stride: 1,
                long_read_rescue: true,
                long_read_rescue_limit: None,
                level_long_reads: false,
            },
            &mut profile,
        );

        assert_eq!(out.len(), 1);
        assert_eq!(out[0].ref_id, "correct_species");
        assert!(out[0].identity > 0.99, "{out:?}");
        assert!(profile.identity_comparisons > 1);
    }

    #[test]
    fn long_read_hits_are_chained_per_reference_and_strand() {
        let hit = |ref_id, strand, q, r| (ChainKey { ref_id, strand }, Anchor { q, r });
        // Interleaved hits: three on reference 2 forward, two on reference 1, one on reference 2 reverse.
        let mut hits = vec![
            hit(2, 1, 80, 1080),
            hit(1, 1, 0, 500),
            hit(2, -1, 10, 300),
            hit(2, 1, 0, 1000),
            hit(1, 1, 40, 540),
            hit(2, 1, 40, 1040),
        ];
        let mut profile = MapProfile::default();
        let candidates = chain_hit_groups(&mut hits, 16, 120, |_| 3, &mut profile);
        assert_eq!(profile.candidate_groups, 3);
        assert_eq!(candidates.len(), 1, "{candidates:?}");
        let candidate = &candidates[0];
        assert_eq!(
            (candidate.ref_id, candidate.strand, candidate.seed_count),
            (2, 1, 3)
        );
        assert_eq!(
            (candidate.query_seed_start, candidate.ref_seed_start),
            (0, 1000)
        );
    }

    /// The look-back of [`chain_anchors`] stops early only where no earlier anchor can be taken:
    /// on random anchor sets (collinear runs with indels, repeat copies, anchors sharing a read
    /// position, noise) its chain is that of the full look-back of up to 128 anchors.
    #[test]
    fn chain_look_back_stops_without_changing_the_chain() {
        fn full_look_back(anchors: &[Anchor], k: usize, read_len: usize) -> Option<Candidate> {
            let mut anchors = anchors.to_vec();
            anchors.sort_unstable_by_key(|anchor| (anchor.q, anchor.r));
            anchors.dedup();
            let n = anchors.len();
            let max_gap = read_len.saturating_mul(2).clamp(2_000, 50_000) as u32;
            let mut scores = vec![k as i64; n];
            let mut lengths = vec![1usize; n];
            let mut predecessors = vec![None; n];
            let mut best = 0usize;
            for i in 0..n {
                for j in (i.saturating_sub(128)..i).rev() {
                    let (a, b) = (anchors[j], anchors[i]);
                    if a.q >= b.q || a.r >= b.r {
                        continue;
                    }
                    let (dq, dr) = (b.q - a.q, b.r - a.r);
                    if dq > max_gap {
                        break;
                    }
                    if dr > max_gap {
                        continue;
                    }
                    let step = k as i64 - (dq.abs_diff(dr) as i64 / 4 + dq.max(dr) as i64 / 5000);
                    if step > 0 && scores[j] + step > scores[i] {
                        scores[i] = scores[j] + step;
                        lengths[i] = lengths[j] + 1;
                        predecessors[i] = Some(j);
                    }
                }
                if scores[i] > scores[best]
                    || (scores[i] == scores[best] && lengths[i] > lengths[best])
                {
                    best = i;
                }
            }
            let mut chain = Vec::new();
            let mut cursor = Some(best);
            while let Some(i) = cursor {
                chain.push(anchors[i]);
                cursor = predecessors[i];
            }
            chain.reverse();
            let (first, last) = (chain[0], chain[chain.len() - 1]);
            let (qs, qe) = (first.q as usize, (last.q as usize + k).min(read_len));
            let (rs, re) = (first.r as usize, last.r as usize + k);
            let diag_sum: i128 = chain
                .iter()
                .map(|a| i128::from(a.r) - i128::from(a.q))
                .sum();
            let (q_span, r_span) = ((qe - qs) as i64, (re - rs) as i64);
            let bonus = q_span.min(r_span).min(read_len as i64);
            Some(Candidate {
                ref_id: 0,
                strand: 1,
                diag: (diag_sum / chain.len() as i128) as i64,
                seed_count: chain.len(),
                score: scores[best] + bonus / 8 - (q_span - r_span).abs() / 4,
                query_seed_start: qs,
                query_seed_end: qe,
                ref_seed_start: rs,
                ref_seed_end: re,
            })
        }
        let mut state = 0x2545_F491_4F6C_DD1Du64;
        let mut next = |below: u32| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % u64::from(below)) as u32
        };
        let key = ChainKey {
            ref_id: 0,
            strand: 1,
        };
        for _ in 0..3_000 {
            let read_len = 500 + next(12_000) as usize;
            let mut anchors = Vec::new();
            for _ in 0..1 + next(3) {
                // A collinear run, then a copy of part of it elsewhere (a repeat).
                let (mut q, mut r) = (next(read_len as u32 / 2), 1_000 + next(100_000));
                let mut run = Vec::new();
                while (q as usize) < read_len {
                    run.push(Anchor { q, r });
                    let dq = 1 + next(45);
                    let indel = match next(10) {
                        0 => next(40) as i64 - 20,
                        1..=3 => next(7) as i64 - 3,
                        _ => 0,
                    };
                    q += dq;
                    r = (i64::from(r) + i64::from(dq) + indel).max(0) as u32;
                }
                let copy = next(60_000) + 3_000;
                let from = next(run.len() as u32 + 1) as usize;
                let to = (from + next(80) as usize).min(run.len());
                anchors.extend(run[from..to].iter().map(|a| Anchor {
                    q: a.q,
                    r: a.r + copy,
                }));
                anchors.extend(run);
            }
            for _ in 0..next(60) {
                anchors.push(Anchor {
                    q: next(read_len as u32),
                    r: next(200_000),
                });
            }
            let expected = full_look_back(&anchors, 16, read_len);
            let mut mine = anchors.clone();
            let got = chain_anchors(key, &mut mine, 16, read_len, 1);
            assert_eq!(format!("{got:?}"), format!("{expected:?}"));
        }
    }

    #[test]
    fn chains_on_marker_genes_need_two_seeds() {
        let gene = deterministic_read(2_000);
        let genome = deterministic_read(2_000)
            .into_iter()
            .rev()
            .collect::<Vec<_>>();
        let mut index = rescue_runtime_index(&[("gene", &gene), ("genome", &genome)]);
        index
            .set_reference_kinds(vec![ReferenceKind::MarkerGene, ReferenceKind::Genome])
            .unwrap();
        // Two hits on each reference.
        let hit = |ref_id, q, r| (ChainKey { ref_id, strand: 1 }, Anchor { q, r });
        let hits = [
            hit(0, 0, 100),
            hit(0, 40, 140),
            hit(1, 0, 100),
            hit(1, 40, 140),
        ];
        let chained = |index: &RuntimeIndex| {
            let mut profile = MapProfile::default();
            let mut hits = hits.to_vec();
            chain_hit_groups(
                &mut hits,
                16,
                1_000,
                |ref_id| index.chain_min_seeds(ref_id, 3),
                &mut profile,
            )
            .iter()
            .map(|candidate| candidate.ref_id)
            .collect::<Vec<_>>()
        };
        assert_eq!(chained(&index), [0]);
        index.lookup_mode = SeedLookupMode::IgnoreRandstrobeFingerprint;
        assert_eq!(chained(&index), [0]);
    }

    #[test]
    fn long_read_extend_option_expands_chain_interval() {
        let read = deterministic_read(1600);
        let reference = Reference {
            id: "r1".to_string(),
            len: read.len() as u64,
            packed_bases: pack_dna_2bit(&read),
            ambiguous: BitMask::from_ambiguous(&read),
        };
        let mut seed_rows = seeds(&read, 8, 4, SeedMode::Minimizer)
            .into_iter()
            .filter(|seed| (450..=1050).contains(&(seed.pos as usize)))
            .map(|seed| {
                (
                    seed.hash,
                    SeedOccurrence {
                        ref_id: 0,
                        pos: seed.pos,
                    },
                )
            })
            .collect::<Vec<_>>();
        assert!(seed_rows.len() > 10);
        seed_rows
            .sort_unstable_by_key(|(hash, occurrence)| (*hash, occurrence.ref_id, occurrence.pos));
        let mut seed_table = SeedTable::default();
        let mut i = 0usize;
        while i < seed_rows.len() {
            let hash = seed_rows[i].0;
            let mut j = i + 1;
            while j < seed_rows.len() && seed_rows[j].0 == hash {
                j += 1;
            }
            let occurrences = seed_rows[i..j]
                .iter()
                .map(|(_, occurrence)| *occurrence)
                .collect::<Vec<_>>();
            seed_table
                .push_occurrence_group(hash, &occurrences)
                .expect("valid extension seed group");
            i = j;
        }
        seed_table.rebuild_lookup_index();
        let idx = RuntimeIndex::new(Index {
            header: IndexHeader {
                magic: INDEX_MAGIC,
                version: INDEX_VERSION,
                metam_version: "test".to_string(),
                k: 8,
                w: 4,
                seed_mode: SeedMode::Minimizer,
                max_occ: 100,
                hash_bits: 64,
                exact_randstrobe_match: false,
                strobe_start_dist: None,
                reference_count: 1,
                total_reference_bases: read.len() as u64,
                indexed_seed_hashes: seed_table.group_count() as u64,
                indexed_seed_occurrences: seed_table.occurrence_count() as u64,
                filtered_seed_hashes: 0,
                reference_storage_bytes: 0,
                created_unix_seconds: 0,
            },
            references: vec![reference],
            seed_table,
        });
        let params = MapParams {
            top_n: 1,
            score_ratio: 0.8,
            min_seeds: 2,
            min_identity: 0.9,
            min_mapped_frac: 0.2,
            min_mapped_len: None,
            no_identity_filter: false,
            ignore_n: false,
            identity_mode: IdentityMode::Gapped,
            diag_bin_size: 128,
            extension_max_mismatches: 40,
            full_read_interval: true,
            fast_long_read_identity: true,
            long_read_chaining: true,
            long_read_extension: LongReadExtension::None,
            query_seed_stride: 1,
            long_read_rescue: true,
            long_read_rescue_limit: None,
            level_long_reads: false,
        };

        let mut default_profile = MapProfile::default();
        let default = map_read("ont", &read, &idx, params, &mut default_profile);
        assert_eq!(default.len(), 1);
        assert!(default[0].query_start > 0, "{default:?}");
        assert!(default[0].query_end < read.len(), "{default:?}");

        let mut extended_profile = MapProfile::default();
        let extended = map_read(
            "ont",
            &read,
            &idx,
            MapParams {
                long_read_extension: LongReadExtension::Candidate,
                ..params
            },
            &mut extended_profile,
        );
        assert_eq!(extended.len(), 1);
        assert_eq!(extended[0].query_start, 0);
        assert_eq!(extended[0].query_end, read.len());
        assert!(extended[0].mapped_bases > default[0].mapped_bases);
        assert!(extended_profile.identity_comparisons > default_profile.identity_comparisons);

        let mut fast_extended_profile = MapProfile::default();
        let fast_extended = map_read(
            "ont",
            &read,
            &idx,
            MapParams {
                long_read_extension: LongReadExtension::Retained,
                ..params
            },
            &mut fast_extended_profile,
        );
        assert_eq!(fast_extended.len(), 1);
        assert_eq!(fast_extended[0].query_start, 0);
        assert_eq!(fast_extended[0].query_end, read.len());
        assert!(fast_extended[0].mapped_bases > default[0].mapped_bases);
        assert!(fast_extended_profile.identity_comparisons > default_profile.identity_comparisons);
    }

    #[test]
    fn retained_dedup_preserves_longest_duplicate_mapping() {
        let mut mappings = vec![
            test_mapping("r", "ref", 10, 50, 40, 0.99, 100),
            test_mapping("r", "ref", 10, 50, 80, 0.98, 120),
            test_mapping("r", "other", 10, 50, 70, 0.99, 110),
        ];

        dedup_mappings_preserve_order(&mut mappings);

        assert_eq!(mappings.len(), 2);
        assert_eq!(mappings[0].ref_id, "ref");
        assert_eq!(mappings[0].mapped_bases, 80);
        assert_eq!(mappings[1].ref_id, "other");
        assert_eq!(mappings[1].mapped_bases, 70);
    }

    #[test]
    fn fast_extend_rejects_non_homologous_added_flank() {
        // A flank well below the x-drop break-even (~0.6) is non-homologous and
        // must be rejected even though the overall mapping still passes the
        // read-level identity filter.
        let params = default_long_read_test_params();
        let base = Identity {
            matches: 2850,
            compared: 3000,
            denom: 3000,
            value: 0.95,
        };
        let extended = Identity {
            matches: 2890, // added flank: 40 matches / 100 denom = 0.40
            compared: 3100,
            denom: 3100,
            value: 2890.0 / 3100.0,
        };

        assert!(
            extended.value >= params.min_identity,
            "overall still passes"
        );
        assert!(!should_use_fast_extended_interval(
            base, extended, true, 1.0, params
        ));
    }

    #[test]
    fn fast_extend_accepts_noisy_homologous_flank() {
        // Real ONT read ends are noisy (~0.75-0.85) but homologous. They sit
        // below the core identity yet above the x-drop floor, so fast-extend
        // must accept them (this is the incomplete-region regression).
        let params = default_long_read_test_params();
        let base = Identity {
            matches: 2850,
            compared: 3000,
            denom: 3000,
            value: 0.95,
        };
        let extended = Identity {
            matches: 2928, // added flank: 78 matches / 100 denom = 0.78
            compared: 3100,
            denom: 3100,
            value: 2928.0 / 3100.0,
        };

        assert!(should_use_fast_extended_interval(
            base, extended, true, 1.0, params
        ));
    }

    #[test]
    fn fast_extend_accepts_high_identity_added_flank() {
        let params = default_long_read_test_params();
        let base = Identity {
            matches: 2850,
            compared: 3000,
            denom: 3000,
            value: 0.95,
        };
        let extended = Identity {
            matches: 2940,
            compared: 3100,
            denom: 3100,
            value: 2940.0 / 3100.0,
        };

        assert!(should_use_fast_extended_interval(
            base, extended, true, 1.0, params
        ));
    }

    #[test]
    fn length_rescue_admits_long_low_fraction_long_read_hits() {
        let mut params = default_long_read_test_params();
        params.min_identity = 0.80;
        params.min_mapped_len = Some(300);
        // 320 bp mapped at 0.85 identity clears the length floor -> rescued even
        // when the mapped fraction would be low.
        let long_hit = Identity {
            matches: 300,
            compared: 320,
            denom: 320,
            value: 0.85,
        };
        assert!(length_rescues(&long_hit, params));
        // Below the 300 bp floor -> not rescued.
        let short_hit = Identity {
            matches: 250,
            compared: 280,
            denom: 280,
            value: 0.85,
        };
        assert!(!length_rescues(&short_hit, params));
        // Long enough but identity under the cutoff -> not rescued.
        let low_identity = Identity {
            matches: 240,
            compared: 320,
            denom: 340,
            value: 0.75,
        };
        assert!(!length_rescues(&low_identity, params));
        // Illumina (no length floor) never rescues.
        params.min_mapped_len = None;
        assert!(!length_rescues(&long_hit, params));
    }

    #[test]
    fn proper_pair_requires_inward_facing_geometry() {
        let mut left = test_mapping("r/1", "ref", 100, 200, 100, 1.0, 100);
        let mut right = test_mapping("r/2", "ref", 300, 400, 100, 1.0, 100);
        left.strand = 1;
        right.strand = -1;
        assert_eq!(
            pair_compatibility(&left, &right, 0, 1_000).relation,
            PairRelation::ProperPair
        );
        assert_eq!(
            pair_compatibility(&right, &left, 0, 1_000).relation,
            PairRelation::ProperPair
        );

        // R1/R2 labels can swap genomic sides for a reverse-oriented
        // fragment; geometry, not mate label, determines proper pairing.
        left.strand = -1;
        right.strand = 1;
        assert_eq!(
            pair_compatibility(&left, &right, 0, 1_000).relation,
            PairRelation::SameRefBadOrientation
        );
        assert_eq!(
            pair_compatibility(&right, &left, 0, 1_000).relation,
            PairRelation::SameRefBadOrientation
        );

        std::mem::swap(&mut left.ref_start, &mut right.ref_start);
        std::mem::swap(&mut left.ref_end, &mut right.ref_end);
        assert_eq!(
            pair_compatibility(&left, &right, 0, 1_000).relation,
            PairRelation::ProperPair
        );
    }

    fn identity_fields(identity: Identity) -> (usize, usize, usize, u64) {
        (
            identity.matches,
            identity.compared,
            identity.denom,
            identity.value.to_bits(),
        )
    }

    fn substituted(base: u8) -> u8 {
        if base == b'A' {
            b'C'
        } else {
            b'A'
        }
    }

    #[test]
    fn long_reads_align_equal_length_intervals_with_gaps() {
        let sequence = deterministic_read(300);
        let owned = owned_reference("gene", &sequence);
        let reference = ReferenceView::Owned(&owned);
        // One deletion and, 100 bases later, one insertion: the read spans as
        // many bases as the reference interval, with 100 bases out of frame.
        let mut read = sequence[0..300].to_vec();
        read.remove(100);
        read.insert(199, b'T');
        assert_eq!(read.len(), 300);
        let read = codes(&read);
        let mut workspace = EditDistanceWorkspace::default();
        let mut score = |fast_long_read_identity| {
            identity(
                &read,
                &reference,
                0,
                300,
                false,
                IdentityMode::Gapped,
                fast_long_read_identity,
                &mut workspace,
            )
            .value
        };
        assert!(score(true) > 0.99, "{}", score(true));
        // Short reads keep the ungapped comparison.
        assert!(score(false) < 0.8, "{}", score(false));
    }

    #[test]
    fn windows_sharing_a_start_get_the_identity_of_separate_alignments() {
        let mut sequence = deterministic_read(700);
        sequence[70] = b'N';
        let owned = owned_reference("windows", &sequence);
        let reference = ReferenceView::Owned(&owned);
        // A read with a substitution, a deletion, an insertion and an N, and
        // one whose table would exceed the full-table limit.
        let mut short = sequence[20..120].to_vec();
        short[10] = substituted(short[10]);
        short.remove(40);
        short.insert(60, b'T');
        short[80] = b'N';
        let mut long = sequence[..600].to_vec();
        long[300] = substituted(long[300]);
        let mut workspace = EditDistanceWorkspace::default();

        let (short, long) = (codes(&short), codes(&long));
        for query in [&short, &long] {
            for (ignore_n, identity_mode, fast_long_read_identity) in [
                (false, IdentityMode::Gapped, false),
                (true, IdentityMode::Gapped, false),
                (false, IdentityMode::Gapped, true),
                (false, IdentityMode::Ungapped, false),
            ] {
                let params = MapParams {
                    ignore_n,
                    identity_mode,
                    fast_long_read_identity,
                    ..short_test_params()
                };
                for start in [0, 13, 20, 27, 90] {
                    let lens = query.len() - 8..=query.len() + 8;
                    let shared = identities_from(
                        query,
                        &reference,
                        start,
                        lens.clone(),
                        params,
                        &mut workspace,
                    );
                    assert_eq!(shared.len(), 17);
                    for (len, shared) in lens.zip(shared) {
                        let separate = identity(
                            query,
                            &reference,
                            start,
                            start + len,
                            ignore_n,
                            identity_mode,
                            fast_long_read_identity,
                            &mut workspace,
                        );
                        assert_eq!(
                            identity_fields(shared),
                            identity_fields(separate),
                            "read of {} bases, start {start}, window {len}",
                            query.len()
                        );
                    }
                }
            }
        }
    }

    /// Index the given references in full; each one is its own taxon.
    fn rescue_runtime_index(references: &[(&str, &[u8])]) -> RuntimeIndex {
        let mut seed_rows = Vec::new();
        for (ref_id, (_, sequence)) in references.iter().enumerate() {
            for seed in seeds(sequence, 8, 4, SeedMode::Minimizer) {
                seed_rows.push((
                    seed.hash,
                    SeedOccurrence {
                        ref_id: ref_id as u32,
                        pos: seed.pos,
                    },
                ));
            }
        }
        seed_rows
            .sort_unstable_by_key(|(hash, occurrence)| (*hash, occurrence.ref_id, occurrence.pos));
        let mut seed_table = SeedTable::default();
        for group in seed_rows.chunk_by(|a, b| a.0 == b.0) {
            let occurrences = group
                .iter()
                .map(|(_, occurrence)| *occurrence)
                .collect::<Vec<_>>();
            seed_table
                .push_occurrence_group(group[0].0, &occurrences)
                .expect("valid rescue seed group");
        }
        seed_table.rebuild_lookup_index();
        let references = references
            .iter()
            .map(|(id, sequence)| owned_reference(id, sequence))
            .collect::<Vec<_>>();
        RuntimeIndex::new(Index {
            header: IndexHeader {
                magic: INDEX_MAGIC,
                version: INDEX_VERSION,
                metam_version: "test".to_string(),
                k: 8,
                w: 4,
                seed_mode: SeedMode::Minimizer,
                max_occ: 100,
                hash_bits: 64,
                exact_randstrobe_match: false,
                strobe_start_dist: None,
                reference_count: references.len(),
                total_reference_bases: references.iter().map(|r| r.len).sum(),
                indexed_seed_hashes: seed_table.group_count() as u64,
                indexed_seed_occurrences: seed_table.occurrence_count() as u64,
                filtered_seed_hashes: 0,
                reference_storage_bytes: 0,
                created_unix_seconds: 0,
            },
            references,
            seed_table,
        })
    }

    /// The placements of a 300-base fragment's mates on `ref_id`: R1 forward on
    /// the first 100 bases, R2 reverse on the last 100.
    fn fragment_placements(index: &RuntimeIndex, ref_id: &str, taxon: u32) -> (Mapping, Mapping) {
        let r1 = indexed(index, test_mapping("pair", ref_id, 0, 100, 100, 1.0, 100));
        let mut r2 = indexed(index, test_mapping("pair", ref_id, 200, 300, 100, 1.0, 100));
        r2.strand = -1;
        (with_groups(r1, taxon, taxon), with_groups(r2, taxon, taxon))
    }

    /// `mapping` with the index position of its reference, as the mapper
    /// sets it.
    fn indexed(index: &RuntimeIndex, mut mapping: Mapping) -> Mapping {
        mapping.ref_index = (0..index.index.reference_count() as u32)
            .find(|&id| index.reference_id(id) == mapping.ref_id)
            .expect("reference of the test index");
        mapping
    }

    fn rescue_competing(
        read: &[u8],
        index: &RuntimeIndex,
        mates: &[Mapping],
        own: &[Mapping],
        max_taxa: usize,
        profile: &mut MapProfile,
    ) -> Vec<Mapping> {
        rescue_competing_mates_with_workspace(
            "pair",
            read,
            index,
            mates,
            own,
            short_test_params(),
            0,
            1_000,
            max_taxa,
            false,
            profile,
            &mut MappingWorkspace::default(),
        )
    }

    /// Two species: "a" (counted) and "b", a copy of "a" with three substitutions near its end.
    fn pileup_index(fragment: &[u8]) -> RuntimeIndex {
        let mut other = fragment.to_vec();
        for position in [220, 250, 280] {
            other[position] = substitute(other[position]);
        }
        let mut index = rescue_runtime_index(&[("a", fragment), ("b", &other)]);
        index
            .set_reference_candidate_groups(vec![
                ReferenceCandidateGroups::new(1, 0),
                ReferenceCandidateGroups::new(2, 1),
            ])
            .expect("two references");
        index
            .set_pileup_references(vec![0, NOT_COUNTED])
            .expect("two references");
        index
    }

    fn substitute(base: u8) -> u8 {
        match base {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    fn code_of(base: u8) -> u8 {
        base_code(base).expect("A, C, G or T")
    }

    #[test]
    fn a_read_on_the_counted_genome_adds_its_stretch_and_differences() {
        let fragment = deterministic_read(300);
        let index = pileup_index(&fragment);
        let mut read = fragment[50..200].to_vec();
        read[50] = substitute(read[50]);
        read[70] = b'N';
        let mut workspace = MappingWorkspace::default();
        let mut profile = MapProfile::default();
        let mappings = map_read_with_workspace(
            "r",
            &read,
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert_eq!(mappings[0].ref_id, "a", "{mappings:?}");
        let pileup = workspace.take_pileup();
        assert_eq!(
            pileup.stretches,
            vec![PileupStretch {
                ref_id: 0,
                ref_start: 50,
                len: 150,
                differences_end: 2
            }]
        );
        assert_eq!(
            pileup.differences,
            vec![(100, code_of(read[50])), (120, PILEUP_NO_BASE)]
        );
        assert!(
            workspace.take_pileup().is_empty(),
            "taking the pileup empties it"
        );

        // The reverse strand gives the same stretch and the base of the forward strand.
        let reverse = revcomp(&read);
        map_read_with_workspace(
            "r",
            &reverse,
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert_eq!(workspace.take_pileup(), pileup);
    }

    #[test]
    fn bases_below_the_quality_cutoff_are_not_read() {
        let fragment = deterministic_read(300);
        let mut index = pileup_index(&fragment);
        index.set_pileup_min_base_quality(20);
        let mut read = fragment[50..200].to_vec();
        read[50] = substitute(read[50]);
        read[60] = substitute(read[60]);
        // Read positions 60 (a difference) and 90 (agreeing) are Q2; the rest Q40.
        let mut qualities = vec![b'I'; read.len()];
        qualities[60] = b'#';
        qualities[90] = b'#';
        let mut workspace = MappingWorkspace::default();
        let mut profile = MapProfile::default();
        let expected = vec![
            (100, code_of(read[50])),
            (110, PILEUP_NO_BASE),
            (140, PILEUP_NO_BASE),
        ];
        map_read_with_qualities(
            "r",
            &read,
            &qualities,
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert_eq!(workspace.take_pileup().differences, expected);

        // On the reverse strand the qualities run the other way and mark the same bases.
        let reverse = revcomp(&read);
        let reverse_qualities: Vec<u8> = qualities.iter().rev().copied().collect();
        map_read_with_qualities(
            "r",
            &reverse,
            &reverse_qualities,
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert_eq!(workspace.take_pileup().differences, expected);

        // Without qualities, or with the cutoff at 0, every base counts.
        let all = vec![(100, code_of(read[50])), (110, code_of(read[60]))];
        map_read_with_workspace(
            "r",
            &read,
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert_eq!(workspace.take_pileup().differences, all);
        index.set_pileup_min_base_quality(0);
        map_read_with_qualities(
            "r",
            &read,
            &qualities,
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert_eq!(workspace.take_pileup().differences, all);
    }

    #[test]
    fn a_read_of_another_species_adds_nothing() {
        let fragment = deterministic_read(300);
        let index = pileup_index(&fragment);
        let mut read = fragment[150..300].to_vec();
        for position in [220, 250, 280] {
            read[position - 150] = substitute(read[position - 150]);
        }
        let mut workspace = MappingWorkspace::default();
        let mut profile = MapProfile::default();
        let mappings = map_read_with_workspace(
            "r",
            &read,
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert_eq!(mappings[0].ref_id, "b", "{mappings:?}");
        assert!(workspace.take_pileup().is_empty());
    }

    #[test]
    fn a_stretch_that_stops_at_a_deletion_records_the_stop() {
        let fragment = deterministic_read(300);
        let index = pileup_index(&fragment);
        // The read lacks base 120 of "a": one side of the deletion is read out of frame.
        let read: Vec<u8> = [&fragment[50..120], &fragment[121..200]].concat();
        let mut workspace = MappingWorkspace::default();
        let mut profile = MapProfile::default();
        let mappings = map_read_with_workspace(
            "r",
            &read,
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert_eq!(mappings[0].ref_id, "a", "{mappings:?}");
        let pileup = workspace.take_pileup();
        assert_eq!(pileup.stops.len(), 1, "{pileup:?}");
        let stop = pileup.stops[0];
        let (start, end) = pileup
            .stretches
            .first()
            .map_or((stop.position, stop.position), |s| {
                (s.ref_start, s.ref_start + s.len)
            });
        if stop.right {
            assert!((120..=170).contains(&stop.position), "{stop:?}");
            assert_eq!(stop.position, end);
        } else {
            assert!((70..=121).contains(&stop.position), "{stop:?}");
            assert_eq!(stop.position, start);
        }

        // A read without the deletion runs to its ends: no stop.
        map_read_with_workspace(
            "r",
            &fragment[50..200],
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert!(workspace.take_pileup().stops.is_empty());
    }

    #[test]
    fn a_stopped_stretch_is_cut_back_to_its_first_mismatch_on_request() {
        let fragment = deterministic_read(300);
        let mut index = pileup_index(&fragment);
        // The read lacks base 120 of "a"; it differs truly at 60 and 190, far from the deletion.
        let mut read: Vec<u8> = [&fragment[50..120], &fragment[121..200]].concat();
        let last = read.len() - 10;
        read[10] = substitute(read[10]);
        read[last] = substitute(read[last]);
        let map = |index: &RuntimeIndex| {
            let mut workspace = MappingWorkspace::default();
            let mut profile = MapProfile::default();
            map_read_with_workspace(
                "r",
                &read,
                index,
                short_test_params(),
                &mut profile,
                &mut workspace,
            );
            workspace.take_pileup()
        };
        let uncut = map(&index);
        index.set_pileup_stop_trim(50);
        let cut = map(&index);
        assert_eq!(cut.stops, uncut.stops);
        let stop = cut.stops[0];
        let (before, after) = (uncut.stretches[0], cut.stretches[0]);
        // The out-of-frame bases between the deletion and the stop are gone, with their
        // differences; the true difference on the read's other side stays.
        if stop.right {
            assert_eq!(after.ref_start, before.ref_start);
            assert!(after.ref_start + after.len <= 121, "{after:?}");
            assert_eq!(cut.differences_of(0), &[(60, code_of(read[10]))]);
        } else {
            assert_eq!(after.ref_start + after.len, before.ref_start + before.len);
            assert!(after.ref_start >= 120, "{after:?}");
            assert_eq!(cut.differences_of(0), &[(190, code_of(read[last]))]);
        }
        assert!(uncut.differences_of(0).len() > cut.differences_of(0).len());
    }

    #[test]
    fn counted_candidates_are_the_first_best_of_each_genome_in_the_order_genomes_come() {
        // Reads of 0 to 400 candidates on 300 references, two thirds of them counted, on 60
        // genomes, with scores of few values (many ties): the candidates chosen must be those
        // that a search of the genomes found before chooses, and the places must be left empty
        // for the next read.
        let genome_of_reference = (0..300u32)
            .map(|r| (r % 3 != 0).then_some(r % 60))
            .collect::<Vec<_>>();
        let genome_of = |reference: u32| genome_of_reference[reference as usize];
        let by_search = |candidates: &[Candidate]| {
            let mut best: Vec<(u32, Candidate)> = Vec::new();
            for candidate in candidates {
                let Some(genome) = genome_of(candidate.ref_id) else {
                    continue;
                };
                match best.iter_mut().find(|(counted, _)| *counted == genome) {
                    Some((_, kept)) if kept.score >= candidate.score => {}
                    Some((_, kept)) => *kept = *candidate,
                    None => best.push((genome, *candidate)),
                }
            }
            best.into_iter()
                .map(|(_, candidate)| candidate)
                .collect::<Vec<_>>()
        };
        let mut state = 0x853c_49e6_748f_ea9b_u64;
        let mut next = |below: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % below
        };
        let mut places = Vec::new();
        for read in 0..500 {
            let candidates = (0..next(401))
                .map(|seed| Candidate {
                    ref_id: next(300) as u32,
                    strand: if next(2) == 0 { 1 } else { -1 },
                    diag: next(1_000) as i64,
                    seed_count: seed as usize,
                    score: next(4) as i64 * 10,
                    query_seed_start: 0,
                    query_seed_end: 0,
                    ref_seed_start: 0,
                    ref_seed_end: 0,
                })
                .collect::<Vec<_>>();
            let chosen = counted_candidates(&candidates, genome_of, &mut places);
            let expected = by_search(&candidates);
            let key = |c: &Candidate| (c.ref_id, c.strand, c.diag, c.seed_count, c.score);
            assert_eq!(
                chosen.iter().map(key).collect::<Vec<_>>(),
                expected.iter().map(key).collect::<Vec<_>>(),
                "read {read}"
            );
            assert!(places.iter().all(|&place| place == NO_PLACE), "read {read}");
        }
        assert_eq!(places.len(), 60);
    }

    #[test]
    fn a_read_counts_on_every_counted_genome_of_its_species() {
        // "a" and "a2", two genomes of one species, both counted; "a2" has two substitutions
        // under the read.
        let fragment = deterministic_read(300);
        let mut other = fragment.clone();
        for position in [100, 150] {
            other[position] = substitute(other[position]);
        }
        let mut index = rescue_runtime_index(&[("a", &fragment), ("a2", &other)]);
        index
            .set_reference_candidate_groups(vec![
                ReferenceCandidateGroups::new(1, 0),
                ReferenceCandidateGroups::new(1, 1),
            ])
            .expect("two references");
        index
            .set_pileup_references(vec![0, 1])
            .expect("two references");
        let mut workspace = MappingWorkspace::default();
        let mut profile = MapProfile::default();
        let mappings = map_read_with_workspace(
            "r",
            &fragment[50..200],
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert_eq!(mappings[0].ref_id, "a", "{mappings:?}");
        let pileup = workspace.take_pileup();
        let mut stretches: Vec<(u32, u32, u32, usize)> = pileup
            .stretches
            .iter()
            .enumerate()
            .map(|(i, s)| (s.ref_id, s.ref_start, s.len, pileup.differences_of(i).len()))
            .collect();
        stretches.sort_unstable();
        assert_eq!(stretches, vec![(0, 50, 150, 0), (1, 50, 150, 2)]);
    }

    #[test]
    fn nothing_is_counted_without_pileup_references() {
        let fragment = deterministic_read(300);
        let index = rescue_runtime_index(&[("a", &fragment)]);
        let mut workspace = MappingWorkspace::default();
        let mut profile = MapProfile::default();
        map_read_with_workspace(
            "r",
            &fragment[50..200],
            &index,
            short_test_params(),
            &mut profile,
            &mut workspace,
        );
        assert!(!index.counts_pileup());
        assert!(workspace.take_pileup().is_empty());
    }

    #[test]
    fn competing_taxon_is_rescued_when_its_pair_is_as_good() {
        let fragment = deterministic_read(300);
        let index = rescue_runtime_index(&[("a", &fragment), ("b", &fragment)]);
        let read2 = revcomp(&fragment[200..]);
        let (a1, a2) = fragment_placements(&index, "a", 0);
        let (b1, _) = fragment_placements(&index, "b", 1);
        let mates = [a1, b1];
        let own = [a2];
        let mut profile = MapProfile::default();

        // Taxon 0 pairs properly; taxon 1 was seeded on R1 only.
        let rescued = rescue_competing(&read2, &index, &mates, &own, 8, &mut profile);
        assert_eq!(rescued.len(), 1, "{rescued:?}");
        let mate = &rescued[0];
        assert_eq!(mate.ref_id, "b");
        assert_eq!((mate.ref_start, mate.ref_end, mate.strand), (200, 300, -1));
        assert_eq!(mate.matched_bases, 100);
        assert_eq!(
            mate.pair_status,
            PairStatus::Rescued(PairRelation::ProperPair)
        );

        // Ordinary rescue still returns one placement for the whole mate.
        let single = rescue_mate_with_workspace(
            "pair",
            &read2,
            &index,
            &mates,
            short_test_params(),
            0,
            1_000,
            None,
            &mut profile,
            &mut MappingWorkspace::default(),
        );
        assert_eq!(single.len(), 1, "{single:?}");
        assert_eq!(single[0].ref_id, "a");
    }

    #[test]
    fn competing_taxon_is_dropped_when_its_pair_is_worse() {
        let fragment = deterministic_read(300);
        let mut diverged = fragment.clone();
        for position in [220, 250, 280] {
            diverged[position] = match diverged[position] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        let index = rescue_runtime_index(&[("a", &fragment), ("b", &diverged)]);
        let read2 = revcomp(&fragment[200..]);
        let (a1, mut a2) = fragment_placements(&index, "a", 0);
        let (b1, _) = fragment_placements(&index, "b", 1);
        let mates = [a1, b1];
        let mut profile = MapProfile::default();

        // The seeded pair matches 200 bases, the pair on "b" only 197.
        let rescued = rescue_competing(&read2, &index, &mates, &[a2.clone()], 8, &mut profile);
        assert!(rescued.is_empty(), "{rescued:?}");
        assert!(profile.identity_comparisons > 0, "the mate was searched");

        // Against a weaker seeded pair the same placement is kept.
        a2.matched_bases = 96;
        let rescued = rescue_competing(&read2, &index, &mates, &[a2], 8, &mut profile);
        assert_eq!(rescued.len(), 1, "{rescued:?}");
        assert_eq!(rescued[0].ref_id, "b");
        assert_eq!(rescued[0].matched_bases, 97);
    }

    #[test]
    fn taxon_that_cannot_match_the_seeded_pair_is_not_searched() {
        let fragment = deterministic_read(300);
        let index = rescue_runtime_index(&[("a", &fragment), ("b", &fragment), ("c", &fragment)]);
        let read2 = revcomp(&fragment[200..]);
        let (a1, a2) = fragment_placements(&index, "a", 0);
        let (mut b1, _) = fragment_placements(&index, "b", 1);
        let (c1, _) = fragment_placements(&index, "c", 2);
        // The seeded pair matches 200 bases. With 99 matched bases on "b", a
        // perfect 100-base mate would still leave that pair one base short.
        b1.matched_bases = 99;
        let own = [a2];

        let mut profile = MapProfile::default();
        let mates = [a1, b1, c1];
        let rescued = rescue_competing(&read2, &index, &mates[..2], &own, 8, &mut profile);
        assert!(rescued.is_empty(), "{rescued:?}");
        assert_eq!(profile.total_query_seeds, 0, "the read was never seeded");

        // Such a taxon still counts towards the limit, as it did when every
        // unpaired taxon was searched.
        let rescued = rescue_competing(&read2, &index, &mates, &own, 1, &mut profile);
        assert!(rescued.is_empty(), "{rescued:?}");
        let rescued = rescue_competing(&read2, &index, &mates, &own, 2, &mut profile);
        assert_eq!(rescued.len(), 1, "{rescued:?}");
        assert_eq!(rescued[0].ref_id, "c");
    }

    /// The reverse mate of a 300-base fragment, with its last `unaligned` bases
    /// replaced by bases that cannot match.
    fn read2_with_unaligned_end(fragment: &[u8], unaligned: usize) -> Vec<u8> {
        let mut read = revcomp(&fragment[200..]);
        let aligned = read.len() - unaligned;
        for base in &mut read[aligned..] {
            *base = substituted(*base);
        }
        read
    }

    fn rescue_beside(
        read: &[u8],
        index: &RuntimeIndex,
        mate: &Mapping,
        params: MapParams,
    ) -> Vec<Mapping> {
        rescue_mate_with_workspace(
            "pair",
            read,
            index,
            std::slice::from_ref(mate),
            params,
            0,
            1_000,
            None,
            &mut MapProfile::default(),
            &mut MappingWorkspace::default(),
        )
    }

    #[test]
    fn best_ungapped_placement_finds_the_closest_placement_within_the_identity() {
        let sequence = deterministic_read(400);
        let owned = owned_reference("long", &sequence);
        let reference = ReferenceView::Owned(&owned);
        let mut read = sequence[100..200].to_vec();
        read[10] = substituted(read[10]);
        read[60] = substituted(read[60]);
        let coded = CodedRead::new(&read);
        assert_eq!(
            best_ungapped_placement(&coded, &reference, 0, 400, 0.97),
            Some((100, 1))
        );
        // Two mismatches in 100 bases exceed one per cent.
        assert_eq!(
            best_ungapped_placement(&coded, &reference, 0, 400, 0.99),
            None
        );
        // The window must hold the whole read.
        assert_eq!(
            best_ungapped_placement(&coded, &reference, 120, 400, 0.97),
            None
        );
        // The reverse strand is searched too.
        let reverse = CodedRead::new(&revcomp(&sequence[250..350]));
        assert_eq!(
            best_ungapped_placement(&reverse, &reference, 0, 400, 0.97),
            Some((250, -1))
        );
    }

    #[test]
    fn long_rescue_window_without_seeds_is_searched_within_the_identity() {
        let sequence = deterministic_read(3_000);
        // No seeds at all: only the seedless search can place the mate.
        let references = vec![owned_reference("genome", &sequence)];
        let mut seed_table = SeedTable::default();
        seed_table.rebuild_lookup_index();
        let index = RuntimeIndex::new(Index {
            header: IndexHeader {
                magic: INDEX_MAGIC,
                version: INDEX_VERSION,
                metam_version: "test".to_string(),
                k: 8,
                w: 4,
                seed_mode: SeedMode::Minimizer,
                max_occ: 100,
                hash_bits: 64,
                exact_randstrobe_match: false,
                strobe_start_dist: None,
                reference_count: 1,
                total_reference_bases: 3_000,
                indexed_seed_hashes: 0,
                indexed_seed_occurrences: 0,
                filtered_seed_hashes: 0,
                reference_storage_bytes: 0,
                created_unix_seconds: 0,
            },
            references,
            seed_table,
        });
        let mut mate = test_mapping("pair", "genome", 1_000, 1_100, 100, 1.0, 100);
        mate.strand = 1;
        let mut read = revcomp(&sequence[1_200..1_300]);
        read[30] = substituted(read[30]);
        let rescue = |identity| {
            rescue_mate_with_workspace(
                "pair",
                &read,
                &index,
                std::slice::from_ref(&mate),
                short_test_params(),
                0,
                1_000,
                identity,
                &mut MapProfile::default(),
                &mut MappingWorkspace::default(),
            )
        };
        assert!(rescue(None).is_empty());
        let placed = rescue(Some(0.97));
        assert_eq!(placed.len(), 1, "{placed:?}");
        assert_eq!(
            (placed[0].ref_start, placed[0].ref_end, placed[0].strand),
            (1_200, 1_300, -1)
        );
        assert_eq!(placed[0].matched_bases, 99);
        // One mismatch in 100 bases exceeds a cutoff of 0.995.
        assert!(rescue(Some(0.995)).is_empty());
    }

    /// What a rescued and a seeded placement must agree on.
    fn placement(mapping: &Mapping) -> (u32, u32, i8, usize, usize, usize, usize, u64) {
        (
            mapping.ref_start,
            mapping.ref_end,
            mapping.strand,
            mapping.query_start,
            mapping.query_end,
            mapping.mapped_bases,
            mapping.matched_bases,
            mapping.identity.to_bits(),
        )
    }

    #[test]
    fn lone_mates_near_a_reference_end_are_marked() {
        let gene = deterministic_read(2_000);
        let index = rescue_runtime_index(&[("gene", &gene)]);
        let place = |start: u32, strand: i8, status: MateRefStatus| {
            let mut mapping = test_mapping("pair", "gene", start, start + 100, 100, 1.0, 100);
            mapping.strand = strand;
            mapping.mate_ref_status = status;
            mapping
        };
        // A forward read's mate lies downstream, a reverse read's upstream.
        let mut reads = vec![
            place(1_400, 1, MateRefStatus::Unmapped),
            place(500, 1, MateRefStatus::Unmapped),
            place(500, -1, MateRefStatus::Other(Arc::from("other"))),
            place(1_400, -1, MateRefStatus::Unmapped),
            place(1_900, 1, MateRefStatus::Same),
        ];
        mark_mates_beyond_reference_end(&mut reads, &index, 600);
        let beyond: Vec<bool> = reads
            .iter()
            .map(|read| read.mate_ref_status.is_beyond_end())
            .collect();
        assert_eq!(beyond, [true, false, true, false, false]);
    }

    #[test]
    fn a_long_read_is_kept_on_more_than_half_of_a_marker_gene() {
        let params = MapParams {
            top_n: 10,
            score_ratio: 0.7,
            min_seeds: 3,
            min_identity: 0.8,
            min_mapped_frac: 0.3,
            min_mapped_len: Some(300),
            no_identity_filter: false,
            ignore_n: false,
            identity_mode: IdentityMode::Gapped,
            diag_bin_size: 128,
            extension_max_mismatches: 40,
            full_read_interval: false,
            fast_long_read_identity: true,
            long_read_chaining: true,
            long_read_extension: LongReadExtension::None,
            query_seed_stride: 1,
            long_read_rescue: true,
            long_read_rescue_limit: None,
            level_long_reads: false,
        };
        let aligned = |compared, value| Identity {
            matches: compared,
            compared,
            denom: compared,
            value,
        };
        // 250 aligned bases of a 3,000-base read: neither 300 bases nor 30 %
        // of the read, but more than half of a 480-base gene.
        assert!(aligns_over_half_of_marker_gene(
            &aligned(250, 1.0),
            480,
            params
        ));
        assert!(!aligns_over_half_of_marker_gene(
            &aligned(250, 1.0),
            500,
            params
        ));
        // The identity cutoff still applies.
        assert!(!aligns_over_half_of_marker_gene(
            &aligned(250, 0.7),
            480,
            params
        ));
    }

    #[test]
    fn a_long_read_is_aligned_to_the_ends_of_a_marker_gene() {
        // A 3,000-base read that runs over a whole 250-base gene.
        let read = deterministic_read(3_000);
        let gene = read[1_400..1_650].to_vec();
        let params = MapParams {
            top_n: 10,
            score_ratio: 0.7,
            min_seeds: 3,
            min_identity: 0.8,
            min_mapped_frac: 0.3,
            min_mapped_len: Some(300),
            no_identity_filter: false,
            ignore_n: false,
            identity_mode: IdentityMode::Gapped,
            diag_bin_size: 128,
            extension_max_mismatches: 40,
            full_read_interval: false,
            fast_long_read_identity: true,
            long_read_chaining: true,
            long_read_extension: LongReadExtension::None,
            query_seed_stride: 1,
            long_read_rescue: true,
            long_read_rescue_limit: None,
            level_long_reads: false,
        };
        let mut index = rescue_runtime_index(&[("gene", &gene)]);
        // As a genome sequence it holds too little of the read.
        index
            .set_reference_kinds(vec![ReferenceKind::Genome])
            .unwrap();
        let mut profile = MapProfile::default();
        assert!(map_read("ont", &read, &index, params, &mut profile).is_empty());

        index
            .set_reference_kinds(vec![ReferenceKind::MarkerGene])
            .unwrap();
        let mappings = map_read("ont", &read, &index, params, &mut profile);
        assert_eq!(mappings.len(), 1, "{mappings:?}");
        let mapping = &mappings[0];
        assert_eq!((mapping.ref_start, mapping.ref_end), (0, 250));
        assert_eq!((mapping.mapped_bases, mapping.identity), (250, 1.0));

        // The alignment does not follow the read into gene bases it does not match.
        let mut gene = gene;
        let other = deterministic_read(600);
        gene[170..].copy_from_slice(&other[520..600]);
        let mut index = rescue_runtime_index(&[("gene", &gene)]);
        index
            .set_reference_kinds(vec![ReferenceKind::MarkerGene])
            .unwrap();
        let mappings = map_read("ont", &read, &index, params, &mut profile);
        assert_eq!(mappings.len(), 1, "{mappings:?}");
        assert!(mappings[0].ref_end <= 175, "{mappings:?}");
    }

    #[test]
    fn genes_on_different_parts_of_a_long_read_do_not_compete() {
        // A 4,000-base read runs over an 800-base and a 400-base gene; the
        // shorter gene has fewer seeds, below the score ratio of the longer.
        let read = deterministic_read(4_000);
        let long_gene = read[500..1_300].to_vec();
        let short_gene = read[2_500..2_900].to_vec();
        let params = MapParams {
            top_n: 10,
            score_ratio: 0.7,
            min_seeds: 3,
            min_identity: 0.8,
            min_mapped_frac: 0.3,
            min_mapped_len: Some(300),
            no_identity_filter: false,
            ignore_n: false,
            identity_mode: IdentityMode::Gapped,
            diag_bin_size: 128,
            extension_max_mismatches: 40,
            full_read_interval: false,
            fast_long_read_identity: true,
            long_read_chaining: true,
            long_read_extension: LongReadExtension::None,
            query_seed_stride: 1,
            long_read_rescue: true,
            long_read_rescue_limit: None,
            level_long_reads: false,
        };
        let mut profile = MapProfile::default();
        // A genome along the whole read keeps the read one part, where the
        // genes compete with it.
        let mut index = rescue_runtime_index(&[
            ("long", &long_gene),
            ("short", &short_gene),
            ("genome", &read),
        ]);
        index
            .set_reference_kinds(vec![
                ReferenceKind::MarkerGene,
                ReferenceKind::MarkerGene,
                ReferenceKind::Genome,
            ])
            .unwrap();
        let mappings = map_read("ont", &read, &index, params, &mut profile);
        assert_eq!(mappings.len(), 1, "{mappings:?}");
        assert_eq!(mappings[0].ref_id, "genome");

        // Otherwise the parts do not compete, also when one lies on another
        // kind of reference; only alignments on marker genes reach the gene
        // ends.
        let mut index = rescue_runtime_index(&[("long", &long_gene), ("short", &short_gene)]);
        for (kinds, short_span) in [
            (vec![ReferenceKind::MarkerGene; 2], Some((0, 400))),
            (
                vec![ReferenceKind::MarkerGene, ReferenceKind::Segment],
                None,
            ),
        ] {
            index.set_reference_kinds(kinds).unwrap();
            let mappings = map_read("ont", &read, &index, params, &mut profile);
            let mut found: Vec<_> = mappings
                .iter()
                .map(|mapping| (mapping.ref_id.as_str(), mapping.ref_start, mapping.ref_end))
                .collect();
            found.sort_unstable();
            assert_eq!(found.len(), 2, "{found:?}");
            assert_eq!(found[0], ("long", 0, 800));
            assert_eq!(found[1].0, "short");
            if let Some(span) = short_span {
                assert_eq!((found[1].1, found[1].2), span);
            }
            // Ranks run over both parts, best first.
            assert_eq!(mappings[0].ref_id, "long");
            assert_eq!((mappings[1].rank, mappings[1].num_mappings), (2, 2));
        }
    }

    #[test]
    fn lone_mates_are_marked_only_on_open_ended_references() {
        let gene = deterministic_read(2_000);
        let genome = deterministic_read(2_000)
            .into_iter()
            .rev()
            .collect::<Vec<_>>();
        let mut index = rescue_runtime_index(&[("gene", &gene), ("genome", &genome)]);
        assert!(index
            .set_reference_kinds(vec![ReferenceKind::MarkerGene])
            .is_err());
        index
            .set_reference_kinds(vec![ReferenceKind::MarkerGene, ReferenceKind::Genome])
            .unwrap();
        // Both placements end 100 bases before their reference does.
        let mut reads = ["gene", "genome"].map(|reference| {
            let mut mapping = indexed(
                &index,
                test_mapping("pair", reference, 1_800, 1_900, 100, 1.0, 100),
            );
            mapping.mate_ref_status = MateRefStatus::Unmapped;
            mapping
        });
        mark_mates_beyond_reference_end(&mut reads, &index, 600);
        assert!(reads[0].mate_ref_status.is_beyond_end());
        assert!(matches!(reads[1].mate_ref_status, MateRefStatus::Unmapped));
    }

    #[test]
    fn rescued_placement_is_described_like_a_seeded_one() {
        let fragment = deterministic_read(300);
        let index = rescue_runtime_index(&[("a", &fragment)]);
        let read2 = read2_with_unaligned_end(&fragment, 15);
        let (a1, _) = fragment_placements(&index, "a", 0);

        // Without gaps as well: the aligned part of the read is compared, not
        // its first bases.
        for identity_mode in [IdentityMode::Gapped, IdentityMode::Ungapped] {
            let params = MapParams {
                identity_mode,
                ..short_test_params()
            };
            let rescued = rescue_beside(&read2, &index, &a1, params);
            assert_eq!(rescued.len(), 1, "{rescued:?}");
            let rescued = &rescued[0];
            // The 85 aligned bases match; the unaligned end is not part of the identity.
            assert_eq!((rescued.ref_start, rescued.ref_end), (215, 300));
            assert_eq!((rescued.mapped_bases, rescued.matched_bases), (85, 85));
            assert_eq!(rescued.identity, 1.0);

            let seeded = map_read("pair", &read2, &index, params, &mut MapProfile::default());
            assert_eq!(seeded.len(), 1, "{seeded:?}");
            assert_eq!(placement(rescued), placement(&seeded[0]));
        }
    }

    #[test]
    fn rescued_chained_placement_is_described_like_a_seeded_one() {
        let fragment = deterministic_read(300);
        let index = rescue_runtime_index(&[("a", &fragment)]);
        // A deletion in the mate: one diagonal covers only part of it.
        let mut target = fragment[200..].to_vec();
        target.remove(50);
        let read2 = revcomp(&target);
        let (a1, _) = fragment_placements(&index, "a", 0);
        let params = MapParams {
            long_read_chaining: true,
            ..short_test_params()
        };

        let rescued = rescue_beside(&read2, &index, &a1, params);
        assert_eq!(rescued.len(), 1, "{rescued:?}");
        // The placement spans the deletion, as the chain does.
        assert!(rescued[0].ref_start < 240 && rescued[0].ref_end > 260);

        let seeded = map_read("pair", &read2, &index, params, &mut MapProfile::default());
        assert_eq!(seeded.len(), 1, "{seeded:?}");
        assert_eq!(placement(&rescued[0]), placement(&seeded[0]));
    }

    #[test]
    fn rescue_accepts_what_seeding_accepts() {
        let fragment = deterministic_read(300);
        let index = rescue_runtime_index(&[("a", &fragment)]);
        let (a1, _) = fragment_placements(&index, "a", 0);

        // 70 of 100 bases align: above the mapped-fraction cutoff of 0.5.
        let rescued = rescue_beside(
            &read2_with_unaligned_end(&fragment, 30),
            &index,
            &a1,
            short_test_params(),
        );
        assert_eq!(rescued.len(), 1, "{rescued:?}");
        assert_eq!((rescued[0].mapped_bases, rescued[0].identity), (70, 1.0));

        // 45 of 100 bases align: below it, for a seeded placement as well.
        let read2 = read2_with_unaligned_end(&fragment, 55);
        assert!(rescue_beside(&read2, &index, &a1, short_test_params()).is_empty());
        let seeded = map_read(
            "pair",
            &read2,
            &index,
            short_test_params(),
            &mut MapProfile::default(),
        );
        assert!(seeded.is_empty(), "{seeded:?}");
    }

    #[test]
    fn rescue_prefers_the_placement_that_matches_more_of_the_read() {
        let fragment = deterministic_read(300);
        let target = &fragment[200..];
        // The whole mate with five substitutions, and further on a perfect copy
        // of its first 60 bases only.
        let mut whole = target.to_vec();
        for position in [10, 30, 50, 70, 90] {
            whole[position] = substituted(whole[position]);
        }
        let mut partial = target.to_vec();
        for base in &mut partial[60..] {
            *base = substituted(*base);
        }
        let reference = [&fragment[..200], &whole, &fragment[..50], &partial].concat();
        let index = rescue_runtime_index(&[("a", &reference)]);
        let (a1, _) = fragment_placements(&index, "a", 0);

        let rescued = rescue_beside(&revcomp(target), &index, &a1, short_test_params());
        assert_eq!(rescued.len(), 1, "{rescued:?}");
        assert_eq!((rescued[0].ref_start, rescued[0].ref_end), (200, 300));
        assert_eq!(
            (rescued[0].mapped_bases, rescued[0].matched_bases),
            (100, 95)
        );
    }

    #[test]
    fn properly_paired_taxa_are_not_searched() {
        let fragment = deterministic_read(300);
        let index = rescue_runtime_index(&[("a", &fragment), ("b", &fragment)]);
        let read2 = revcomp(&fragment[200..]);
        // Both references belong to one taxon, which pairs properly on "a".
        let (a1, a2) = fragment_placements(&index, "a", 7);
        let (b1, _) = fragment_placements(&index, "b", 7);
        let mut profile = MapProfile::default();

        let rescued = rescue_competing(&read2, &index, &[b1, a1], &[a2], 8, &mut profile);
        assert!(rescued.is_empty(), "{rescued:?}");
        assert_eq!(profile.total_query_seeds, 0, "the read was never seeded");
    }

    #[test]
    fn competing_rescue_is_bounded_and_seeds_the_read_once() {
        let fragment = deterministic_read(300);
        let index = rescue_runtime_index(&[("a", &fragment), ("b", &fragment), ("c", &fragment)]);
        let read2 = revcomp(&fragment[200..]);
        let (a1, a2) = fragment_placements(&index, "a", 0);
        let (b1, _) = fragment_placements(&index, "b", 1);
        let (c1, _) = fragment_placements(&index, "c", 2);
        let mates = [a1, b1, c1];
        let own = [a2];
        let refs = |rescued: &[Mapping]| {
            rescued
                .iter()
                .map(|mapping| mapping.ref_id.clone())
                .collect::<Vec<_>>()
        };

        let mut disabled = MapProfile::default();
        assert!(rescue_competing(&read2, &index, &mates, &own, 0, &mut disabled).is_empty());
        assert_eq!(disabled.total_query_seeds, 0);

        let mut one = MapProfile::default();
        let rescued = rescue_competing(&read2, &index, &mates, &own, 1, &mut one);
        assert_eq!(refs(&rescued), ["b"]);

        let mut all = MapProfile::default();
        let rescued = rescue_competing(&read2, &index, &mates, &own, 8, &mut all);
        assert_eq!(refs(&rescued), ["b", "c"]);
        assert!(one.total_query_seeds > 0);
        assert_eq!(all.total_query_seeds, one.total_query_seeds);
    }

    /// The window search of `brute_force_rescue`, written out position by
    /// position and length by length.
    #[allow(clippy::too_many_arguments)]
    fn brute_force_by_position(
        read: &[u8],
        index: &RuntimeIndex,
        mate: &Mapping,
        params: MapParams,
        min_insert: usize,
        max_insert: usize,
        window_start: usize,
        window_end: usize,
    ) -> Option<Mapping> {
        let reference = index.reference(0);
        let coded = CodedRead::new(read);
        let mut workspace = EditDistanceWorkspace::default();
        let mut best = None;
        for strand in [1i8, -1i8] {
            let query = coded.strand(strand);
            let min_len = query.len().saturating_sub(8).max(1);
            let max_len = query.len().saturating_add(8).min(reference.len());
            for ref_len in min_len..=max_len {
                for pos in window_start..=window_end.saturating_sub(ref_len) {
                    if pos + ref_len > window_end {
                        continue;
                    }
                    let ident = identity(
                        query,
                        &reference,
                        pos,
                        pos + ref_len,
                        params.ignore_n,
                        params.identity_mode,
                        params.fast_long_read_identity,
                        &mut workspace,
                    );
                    let mapped_frac = ident.compared as f64 / read.len() as f64;
                    if ident.compared == 0
                        || ident.value < params.min_identity
                        || mapped_frac < params.min_mapped_frac
                    {
                        continue;
                    }
                    let score = (ident.value * 1000.0) as i64 + ident.compared as i64;
                    let mut mapping = test_mapping(
                        "pair",
                        "tiny",
                        pos as u32,
                        (pos + ref_len) as u32,
                        ident.compared,
                        ident.value,
                        score,
                    );
                    mapping.strand = strand;
                    mapping.matched_bases = ident.matches;
                    mapping.read_len = read.len();
                    keep_better_rescue(&mut best, mapping, mate, min_insert, max_insert);
                }
            }
        }
        best
    }

    #[test]
    fn small_reference_rescue_aligns_the_whole_read_at_every_position() {
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut next = |bound: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % bound as u64) as usize
        };
        let mut found = 0;
        for case in 0..60 {
            let reference = {
                let len = 120 + next(137);
                let mut sequence = deterministic_read(len + case);
                sequence.drain(..case);
                sequence
            };
            let index = rescue_runtime_index(&[("tiny", &reference)]);
            // A read from the reference with up to 3 substitutions and an
            // insertion or deletion, on either strand.
            let start = next(reference.len() - 100);
            let mut read = reference[start..start + 100].to_vec();
            for _ in 0..next(4) {
                let at = next(read.len());
                read[at] = substituted(read[at]);
            }
            match next(3) {
                0 => {
                    read.insert(next(100), b'G');
                }
                1 => {
                    read.remove(next(100));
                }
                _ => {}
            }
            if next(2) == 1 {
                read = revcomp(&read);
            }
            let mut mate = test_mapping("pair", "tiny", 0, 50, 50, 1.0, 50);
            mate.strand = if next(2) == 1 { 1 } else { -1 };
            let params = short_test_params();
            let window_end = reference.len();

            let mut profile = MapProfile::default();
            let expected =
                brute_force_by_position(&read, &index, &mate, params, 0, 1_000, 0, window_end);
            let actual = brute_force_rescue(
                "pair",
                &CodedRead::new(&read),
                &index.reference(0),
                0,
                &mate,
                params,
                0,
                1_000,
                0,
                window_end,
                &index,
                &mut profile,
                &mut EditDistanceWorkspace::default(),
            );
            let key = |m: &Mapping| {
                (
                    m.ref_start,
                    m.ref_end,
                    m.strand,
                    m.identity.to_bits(),
                    m.mapped_bases,
                    m.matched_bases,
                    m.score,
                    m.pair_status,
                )
            };
            assert_eq!(
                actual.as_ref().map(key),
                expected.as_ref().map(key),
                "case {case}: reference of {} bases, read from {start}",
                reference.len()
            );
            found += usize::from(actual.is_some());
        }
        assert!(found > 30, "most reads are placed: {found} of 60");
    }

    #[test]
    fn inward_pair_outside_insert_bounds_is_not_proper() {
        let mut left = test_mapping("r/1", "ref", 100, 200, 100, 1.0, 100);
        let mut right = test_mapping("r/2", "ref", 300, 400, 100, 1.0, 100);
        left.strand = 1;
        right.strand = -1;
        let compatibility = pair_compatibility(&left, &right, 350, 500);
        assert_eq!(compatibility.template_length, 300);
        assert_eq!(compatibility.relation, PairRelation::SameRefBadInsert);
    }

    #[test]
    fn fast_identity_counts_ambiguous_pairs_as_mismatches_unless_ignored() {
        let mut query = vec![b'A'; 513];
        query[256] = b'N';
        let reference = owned_reference("ambiguous", &query);
        let reference = ReferenceView::Owned(&reference);
        let mut workspace = EditDistanceWorkspace::default();
        let query = codes(&query);
        let counted = fast_edit_identity(&query, &reference, 0, query.len(), false, &mut workspace);
        assert_eq!(counted.matches, 512);
        assert_eq!(counted.denom, 513);
        assert_eq!(counted.value.to_bits(), (512.0f64 / 513.0).to_bits());

        let ignored = fast_edit_identity(&query, &reference, 0, query.len(), true, &mut workspace);
        assert_eq!(ignored.matches, 512);
        assert_eq!(ignored.denom, 512);
        assert_eq!(ignored.value.to_bits(), 1.0f64.to_bits());
    }

    #[test]
    fn output_limit_preserves_taxon_diversity_before_repeated_positions() {
        let mut mappings = vec![
            with_groups(
                test_mapping("read", "species-a-best", 0, 100, 100, 1.0, 100),
                10,
                11,
            ),
            with_groups(
                test_mapping("read", "species-a-repeat", 10, 110, 100, 0.99, 99),
                10,
                11,
            ),
            with_groups(
                test_mapping("read", "species-b", 0, 100, 100, 0.98, 98),
                20,
                21,
            ),
        ];
        limit_mappings(&mut mappings, 2);
        assert_eq!(
            mappings
                .iter()
                .map(|mapping| mapping.ref_id.as_str())
                .collect::<Vec<_>>(),
            vec!["species-a-best", "species-b"]
        );
        assert!(mappings
            .iter()
            .all(|mapping| mapping.candidate_boundary.is_complete()));
    }

    #[test]
    fn output_limit_keeps_original_best_positions_when_one_taxon_is_present() {
        let mut mappings = vec![
            with_groups(test_mapping("read", "best", 0, 100, 100, 1.0, 100), 10, 11),
            with_groups(
                test_mapping("read", "second", 10, 110, 100, 0.99, 99),
                10,
                11,
            ),
            with_groups(
                test_mapping("read", "third", 20, 120, 100, 0.98, 98),
                10,
                11,
            ),
        ];
        limit_mappings(&mut mappings, 2);
        assert_eq!(
            mappings
                .iter()
                .map(|mapping| mapping.ref_id.as_str())
                .collect::<Vec<_>>(),
            vec!["best", "second"]
        );
        assert!(mappings
            .iter()
            .all(|mapping| mapping.candidate_boundary.is_complete()));
    }

    #[test]
    fn output_limit_distinguishes_terminal_from_profile_incompleteness() {
        let mut mappings = vec![
            with_groups(
                test_mapping("read", "species-a-strain-1", 0, 100, 100, 1.0, 100),
                10,
                11,
            ),
            with_groups(
                test_mapping("read", "species-a-strain-2", 0, 100, 100, 0.99, 99),
                10,
                12,
            ),
            with_groups(
                test_mapping("read", "species-b", 0, 100, 100, 0.98, 98),
                20,
                21,
            ),
        ];
        limit_mappings(&mut mappings, 2);
        assert_eq!(
            mappings
                .iter()
                .map(|mapping| mapping.ref_id.as_str())
                .collect::<Vec<_>>(),
            vec!["species-a-strain-1", "species-b"]
        );
        assert!(mappings.iter().all(|mapping| {
            !mapping.candidate_boundary.profile_incomplete()
                && mapping.candidate_boundary.terminal_incomplete()
        }));
    }

    #[test]
    fn output_limit_marks_unrepresented_profile_taxa() {
        let mut mappings = vec![
            with_groups(test_mapping("read", "a", 0, 100, 100, 1.0, 100), 10, 11),
            with_groups(test_mapping("read", "b", 0, 100, 100, 0.99, 99), 20, 21),
            with_groups(test_mapping("read", "c", 0, 100, 100, 0.98, 98), 30, 31),
        ];
        limit_mappings(&mut mappings, 2);
        assert_eq!(mappings.len(), 2);
        assert!(mappings.iter().all(|mapping| {
            mapping.candidate_boundary.profile_incomplete()
                && mapping.candidate_boundary.terminal_incomplete()
        }));
    }

    #[test]
    fn output_limit_ignores_repeated_placements_on_the_same_reference() {
        let mut mappings = vec![
            test_mapping("read", "ref", 0, 100, 100, 1.0, 100),
            test_mapping("read", "ref", 10, 110, 100, 0.99, 99),
        ];
        limit_mappings(&mut mappings, 1);
        assert_eq!(mappings.len(), 1);
        assert!(mappings[0].candidate_boundary.is_complete());
    }

    #[test]
    fn pair_awareness_orders_equal_adjusted_scores_by_mapping_quality() {
        // Equal adjusted scores: the mapping with more mapped bases comes
        // first, whatever the input order.
        let mut r1 = vec![
            test_mapping("read", "fewer-bases", 0, 90, 90, 1.0, 100),
            test_mapping("read", "more-bases", 0, 100, 100, 1.0, 100),
        ];
        let mut r2 = Vec::new();
        apply_pair_awareness(&mut r1, &mut r2, 0, 1_000, true);
        assert_eq!(
            r1.iter()
                .map(|mapping| (mapping.ref_id.as_str(), mapping.rank))
                .collect::<Vec<_>>(),
            [("more-bases", 1), ("fewer-bases", 2)]
        );
    }

    #[test]
    fn tied_candidates_at_the_evaluation_limit_lead_with_new_taxa() {
        let sequence = deterministic_read(200);
        let index = rescue_runtime_index(&[("a", &sequence), ("b", &sequence), ("c", &sequence)]);
        let candidate = |ref_id, score, diag| Candidate {
            ref_id,
            strand: 1,
            diag,
            seed_count: 1,
            score,
            query_seed_start: 0,
            query_seed_end: 10,
            ref_seed_start: 0,
            ref_seed_end: 10,
        };
        let mut seen = FastU32Set::default();
        let mut candidates = vec![
            candidate(0, 10, 0),
            candidate(0, 5, 0),
            candidate(0, 5, 2),
            candidate(1, 5, 0),
            candidate(2, 5, 0),
            candidate(2, 5, 4),
            candidate(1, 3, 0),
        ];
        order_tied_candidates_by_taxon(&mut candidates, 2, &index, &mut seen);
        assert_eq!(
            candidates
                .iter()
                .map(|candidate| (candidate.ref_id, candidate.score, candidate.diag))
                .collect::<Vec<_>>(),
            [
                (0, 10, 0),
                (1, 5, 0),
                (2, 5, 0),
                (0, 5, 0),
                (0, 5, 2),
                (2, 5, 4),
                (1, 3, 0)
            ]
        );

        // No tie at the limit: the order stays.
        let before = candidates.clone();
        order_tied_candidates_by_taxon(&mut candidates, 6, &index, &mut seen);
        assert_eq!(
            candidates
                .iter()
                .map(|c| (c.ref_id, c.diag))
                .collect::<Vec<_>>(),
            before
                .iter()
                .map(|c| (c.ref_id, c.diag))
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn prior_candidate_boundary_survives_later_nontruncating_limit() {
        let mut mappings = vec![test_mapping("read", "ref", 0, 100, 100, 1.0, 100)];
        mappings[0].candidate_boundary = CandidateBoundary::from_bits(1).unwrap();
        limit_mappings(&mut mappings, 2);
        assert!(mappings[0].candidate_boundary.profile_incomplete());
    }

    fn default_long_read_test_params() -> MapParams {
        MapParams {
            top_n: 1,
            score_ratio: 0.8,
            min_seeds: 2,
            min_identity: 0.9,
            min_mapped_frac: 0.2,
            min_mapped_len: None,
            no_identity_filter: false,
            ignore_n: false,
            identity_mode: IdentityMode::Gapped,
            diag_bin_size: 128,
            extension_max_mismatches: 40,
            full_read_interval: true,
            fast_long_read_identity: true,
            long_read_chaining: true,
            long_read_extension: LongReadExtension::Retained,
            query_seed_stride: 1,
            long_read_rescue: true,
            long_read_rescue_limit: None,
            level_long_reads: false,
        }
    }

    fn test_mapping(
        read_id: &str,
        ref_id: &str,
        ref_start: u32,
        ref_end: u32,
        mapped_bases: usize,
        identity: f64,
        score: i64,
    ) -> Mapping {
        Mapping {
            read_id: read_id.to_string(),
            ref_id: ref_id.to_string(),
            ref_index: 0,
            ref_start,
            ref_end,
            identity,
            read_len: 100,
            mapped_bases,
            mate_ref_status: MateRefStatus::NotApplicable,
            strand: 1,
            seed_count: 1,
            score,
            second_score: 0,
            rank: 0,
            num_mappings: 0,
            matched_bases: mapped_bases,
            query_start: 0,
            query_end: mapped_bases,
            pair_score: 0,
            adjusted_score: score,
            template_length: 0,
            pair_status: PairStatus::Single,
            mate_number: 0,
            pair_id: 0,
            candidate_groups: ReferenceCandidateGroups::new(1, 1),
            candidate_boundary: CandidateBoundary::COMPLETE,
            tie_rank: 0,
        }
    }

    fn with_groups(mut mapping: Mapping, profile_taxon: u32, terminal_taxon: u32) -> Mapping {
        mapping.candidate_groups = ReferenceCandidateGroups::new(profile_taxon, terminal_taxon);
        mapping
    }
}
