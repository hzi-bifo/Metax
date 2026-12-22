//! Rows above species: the fragments that no kept species takes, placed at the
//! lowest rank that their matches and their evidence support.
//!
//! Two kinds of fragments come here:
//!
//! - fragments without a species-level candidate, placed at the floor gates
//!   (`--genus-identity`, a fixed mapped length on short reads or the species
//!   length cutoff on long reads, and a fixed aligned fraction); on noisy long
//!   reads not those whose best match, or one tied with it, is a kept
//!   species, which count for that species;
//! - fragments with species-level candidates of which none is kept, placed at
//!   the species gates.
//!
//! A fragment's tie set holds the taxa (species, or units labelled above
//! species) whose placements, on genome references or marker genomes, lie
//! within the tie margin of its best one.
//!
//! A match below species to a genome represented by selected regions places no
//! fragment ([`Level::places`]). The regions of related species lie at
//! different places of their genomes, so a fragment from an unselected part of
//! a genome often meets a relative's region, while its own species has no
//! sequence there: such a match shows a relative, not a missing organism. A
//! fragment without a species-level candidate therefore keeps only the best
//! placements and the tie set on other genomes; one whose best placements are
//! all on selected regions stays unexplained. Marker genes are the same in
//! every species, so there the fragment would have met its own species' gene.
//!
//! A candidate row's fragments are measured on the genome they fit best as a
//! set, its evidence genome: the genome that most of them fit with their
//! fewest errors. A fragment that fits several genomes equally well counts on
//! each of them, so that the numbering of the taxa decides nothing. Of
//! genomes that equally many fragments fit so, it is the one with the nearest
//! kept relative ([`Placing::nearest_kept`]), as related taxa tend to occur
//! together, then the first in the database. Its tests come from that genome's evidence model, as the
//! species tests do ([`RowRules`]): [`GENOME_ROWS`] for a genome reference,
//! [`MARKER_ROWS`] for a genome represented by marker genes, whose genes stand
//! for its chunks and on which a fragment counts on every gene it covers.
//!
//! A kept unit represented by marker genes leaves part of its own fragments
//! to its relatives: its marker set misses genes of its genome, and its genes
//! clip reads at their ends; those fragments land on relatives' genes or
//! genomes. A taxon above such kept units therefore gets a row only when its
//! fragments reach the model's spill share of theirs ([`spill_bounds`]); when
//! the row's evidence is a genome reference, each of their fragments counts
//! as the whole-genome fragments it stands for by its genome's declared size
//! ([`SpillCounted::WholeGenome`]). Kept units on genome references leave no
//! such share.
//!
//! 1. Genus rows. A fragment whose tie set lies in one genus is unique to it.
//!    The two kinds of fragments unique to a genus are judged separately, each
//!    on its own evidence genome, never added together: the genus gets a row
//!    when the unique fragments of one kind meet the amount of their evidence
//!    model, their mean identity is at least the run's species identity cutoff
//!    minus the model's margin, and their chunk ratio (COEBR) on the evidence
//!    genome reaches the model's bound; its unique fragments of both kinds
//!    together must also reach the spill bound of the kept units beneath the
//!    genus. Its row then holds the fragments of both kinds unique to it, also
//!    those of a kind that failed or was too few to judge; the unique
//!    fragments of a genus without a row go to the first taxon above the genus
//!    at family, order, class, phylum or domain rank (step 3).
//! 2. Ties between genera. A fragment whose tie set spans several genera, one
//!    or more of them with a genus row, goes to the genera with a genus row,
//!    shared by the likelihood EM over those genera, as the species level's EM
//!    shares fragments among kept species; to step 3 when none of its tie
//!    set's genera has one.
//! 3. Rows above genus. The other fragments go to the lowest common ancestor of
//!    their tie set's taxa, or the first taxon above it at family, order,
//!    class, phylum or domain rank; a fragment with none below the root stays
//!    unexplained. A taxon gets a row when the fragments that reach it meet
//!    the amount and the evenness of their evidence model ([`taxon_failures`]:
//!    on a genome reference their window spread and block ratio, on a marker
//!    genome their chunk ratio over its genes) and reach the spill bound of
//!    the kept units beneath it; otherwise they move to the next taxon above
//!    it at one of those ranks, and stay unexplained above domain.
//!
//! A row's depth is that of its evidence genome, on which the row's tests
//! measure them (for a genus row, the unique fragments of the kind its row
//! shows). On a genome reference it is the first-read bases of all its
//! fragments over the genome's indexed length; on a marker genome, as for a
//! species reported on one, each fragment adds its read length on every gene
//! it covers over the placements that the genome's genes offer a read of that
//! length. Genomes tied exactly with it on that number share the depth: it is
//! the mean of the depths over each of them. A row on a marker genome explains
//! its fragments times that genome's whole-genome scale in the unclassified
//! estimate, as a species row does.

use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt;
use std::ops::Range;
use std::sync::Arc;

use super::{
    best_tied, candidate_errors, fold_candidates, fragment_depth, longest_alignment,
    placement_identity, ranked_on, share_reads_after, CoverageTests, EmSettings, Fragment,
};
use crate::profiler::community::MappingData;
use crate::profiler::evidence::{
    EvidenceCoverage, EvidenceMode, EvidencePolicy, PresenceAssembly, PresenceInterval,
};
use crate::profiler::likelihood_em::{self, ReadGroups};
use crate::profiler::rollup::GenomeLayout;
use crate::profiler::unclassified::GenomeReads;
use crate::taxonomy::Taxonomy;

/// What a row above species must show, and how it is counted, by the
/// evidence model of its evidence genome. A candidate's amount comes first:
/// fragments short of it are not judged.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct RowRules {
    /// What a genus row's unique fragments of one kind, or the fragments
    /// reaching a taxon above genus, must reach on the evidence genome.
    pub(super) amount: Amount,
    /// How far the mean identity of a genus row's unique fragments may lie
    /// below the run's species identity cutoff.
    pub(super) genus_identity_margin: f64,
    /// Lowest chunk ratio (COEBR) of a genus row's unique fragments.
    pub(super) genus_min_chunk_ratio: f64,
    /// How the fragments of a row above genus spread over the evidence genome.
    pub(super) above_genus: Evenness,
    /// Share of a kept unit's fragments that may land on its relatives: a row
    /// of a taxon above kept units of this model needs at least this share of
    /// their fragments.
    pub(super) spill_share: f64,
    /// What a row's fragments are compared with in the spill test.
    pub(super) spill_counted: SpillCounted,
    /// How a row's depth is taken.
    pub(super) depth: Depth,
    /// Whether the unclassified estimate counts a row's fragments times its
    /// evidence genome's whole-genome scale, rather than as they are.
    pub(super) whole_genome_scaled: bool,
}

/// The amount test of a candidate row.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Amount {
    /// Fewest fragments.
    Fragments(usize),
    /// Fewest genes hit, a fragment counting on every gene it covers.
    Genes(usize),
}

/// The evenness test of a row above genus.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Evenness {
    /// Lowest share of the evidence genome's windows that the fragments reach,
    /// and lowest block ratio of the fragments there
    /// ([`GenomeLayout::block_ratio`]): a few scattered reads reach many
    /// windows, but only reads spread over the genome reach the blocks that
    /// random reads would.
    Windows { spread: f64, blocks: f64 },
    /// Lowest chunk ratio (COEBR) of the fragments.
    ChunkRatio(f64),
}

/// The spill of kept units that a row's fragments are compared with.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum SpillCounted {
    /// Their fragments on marker genes.
    OnMarkerGenes,
    /// Their fragments, each times the placements of its marker genome's
    /// declared size over those of the genome's genes
    /// ([`MarkerModel::declared_genome_scale`]), or as it is when the genome
    /// declares no size.
    ///
    /// [`MarkerModel::declared_genome_scale`]: crate::profiler::markers::MarkerModel::declared_genome_scale
    WholeGenome,
}

/// How a row's depth is taken.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Depth {
    /// Its fragments' first-read bases over the evidence genome's indexed
    /// length.
    BasesOverLength,
    /// The depths its fragments add to the evidence genome, each as to a
    /// species on it ([`super::fragment_depth`]).
    OfEachFragment,
}

/// Rows on a genome reference: fragments spread over its sequence.
pub(super) const GENOME_ROWS: RowRules = RowRules {
    amount: Amount::Fragments(200),
    genus_identity_margin: 0.09,
    genus_min_chunk_ratio: 0.40,
    above_genus: Evenness::Windows {
        spread: 0.50,
        blocks: 0.30,
    },
    spill_share: 0.0,
    spill_counted: SpillCounted::WholeGenome,
    depth: Depth::BasesOverLength,
    whole_genome_scaled: false,
};

/// Rows on a genome represented by marker genes: fragments spread over its
/// genes, whose number stands for the amount since the genes hold a small
/// share of a genome's reads.
pub(super) const MARKER_ROWS: RowRules = RowRules {
    amount: Amount::Genes(10),
    genus_identity_margin: 0.09,
    genus_min_chunk_ratio: 0.40,
    above_genus: Evenness::ChunkRatio(0.40),
    spill_share: 0.15,
    spill_counted: SpillCounted::OnMarkerGenes,
    depth: Depth::OfEachFragment,
    whole_genome_scaled: true,
};

/// The evidence model of a genome ([`CoverageTests::model_of`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Model {
    Genome,
    Markers,
}

impl Model {
    /// Its row rules.
    pub(super) fn rules(self) -> &'static RowRules {
        match self {
            Self::Genome => &GENOME_ROWS,
            Self::Markers => &MARKER_ROWS,
        }
    }

    /// The fewest fragments a candidate row needs on `data`'s database: the
    /// amount of [`GENOME_ROWS`] when every genome is a genome reference,
    /// otherwise one, as a few fragments can hit many marker genes.
    fn fewest_fragments(data: &MappingData) -> usize {
        match (data.marker_model.is_some(), GENOME_ROWS.amount) {
            (false, Amount::Fragments(fewest)) => fewest,
            _ => 1,
        }
    }
}

/// The spill bound of a taxon from the kept units beneath it: the fragments
/// they may leave to relatives, counted on marker genes and as whole-genome
/// fragments ([`SpillCounted`]).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct SpillBound {
    pub(super) marker_fragments: f64,
    pub(super) whole_genome: f64,
}

impl SpillBound {
    /// The bound of a row with `rules`.
    fn of_row(&self, rules: &RowRules) -> f64 {
        match rules.spill_counted {
            SpillCounted::OnMarkerGenes => self.marker_fragments,
            SpillCounted::WholeGenome => self.whole_genome,
        }
    }
}

/// The spill bound of every taxon at genus to domain rank in the lineages of
/// the kept `units`, the unit's own taxon included when it is labelled at one
/// of those ranks; each unit given as (taxid, model of its best-fit genome at
/// the species level, fragments, whole-genome fragments per fragment on that
/// genome): the spill share of their model of their fragments, summed; a unit
/// without a whole-genome scale counts its fragments as they are. Units are
/// summed in taxid order.
pub(super) fn spill_bounds(
    units: impl IntoIterator<Item = (u32, Model, f64, Option<f64>)>,
    lineages: &Lineages,
) -> HashMap<u32, SpillBound> {
    let mut units = units.into_iter().collect::<Vec<_>>();
    units.sort_unstable_by_key(|unit| unit.0);
    let mut bounds: HashMap<u32, SpillBound> = HashMap::new();
    for (taxid, model, fragments, scale) in units {
        let spill = model.rules().spill_share * fragments;
        if spill <= 0.0 {
            continue;
        }
        for &(ancestor, rank) in lineages.of(taxid).iter() {
            if rank.is_some() {
                let bound = bounds.entry(ancestor).or_default();
                bound.marker_fragments += spill;
                bound.whole_genome += spill * scale.unwrap_or(1.0);
            }
        }
    }
    bounds
}

/// The two kinds of fragments placed above species.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(super) enum Kind {
    /// No species-level candidate; placed at the floor gates.
    BelowSpecies,
    /// Species-level candidates, none of them kept.
    NotKept,
}

impl Kind {
    pub(super) fn words(self) -> &'static str {
        match self {
            Self::BelowSpecies => "without a species-level match",
            Self::NotKept => "of species not kept",
        }
    }
}

/// The ranks of the rows above species, lowest first.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(super) enum Rank {
    Genus,
    Family,
    Order,
    Class,
    Phylum,
    Domain,
}

impl Rank {
    /// The rank of a taxonomy rank name; `None` for ranks without rows.
    fn of(rank: &str) -> Option<Self> {
        match rank {
            "genus" => Some(Self::Genus),
            "family" => Some(Self::Family),
            "order" => Some(Self::Order),
            "class" => Some(Self::Class),
            "phylum" => Some(Self::Phylum),
            "domain" | "superkingdom" => Some(Self::Domain),
            _ => None,
        }
    }

    pub(super) fn as_str(self) -> &'static str {
        match self {
            Self::Genus => "genus",
            Self::Family => "family",
            Self::Order => "order",
            Self::Class => "class",
            Self::Phylum => "phylum",
            Self::Domain => "domain",
        }
    }
}

/// A taxon's lineage, the taxon first, each with its rank among [`Rank`].
pub(super) type Lineage = Arc<[(u32, Option<Rank>)]>;

/// Lineages read from the taxonomy, once per taxon.
pub(super) struct Lineages<'t> {
    taxonomy: &'t Taxonomy,
    known: RefCell<HashMap<u32, Lineage>>,
}

impl<'t> Lineages<'t> {
    pub(super) fn new(taxonomy: &'t Taxonomy) -> Self {
        Self {
            taxonomy,
            known: RefCell::new(HashMap::new()),
        }
    }

    pub(super) fn of(&self, taxid: u32) -> Lineage {
        let taxonomy = self.taxonomy;
        Arc::clone(self.known.borrow_mut().entry(taxid).or_insert_with(|| {
            taxonomy
                .get_parents(taxid)
                .into_iter()
                .map(|(ancestor, _, rank)| (ancestor, Rank::of(&rank)))
                .collect()
        }))
    }

    /// The taxa of the lineage of `taxid`, the taxon first.
    pub(super) fn ancestors(&self, taxid: u32) -> Vec<u32> {
        self.of(taxid).iter().map(|node| node.0).collect()
    }

    /// The taxon of the lineage of `taxid` at `rank`: the taxon itself, or its
    /// ancestor there.
    pub(super) fn at_rank(&self, taxid: u32, rank: Rank) -> Option<u32> {
        self.of(taxid)
            .iter()
            .find(|node| node.1 == Some(rank))
            .map(|node| node.0)
    }

    /// The first taxon of the lineage of `taxid` ranked above `rank`.
    fn above(&self, taxid: u32, rank: Rank) -> Option<(u32, Rank)> {
        first_above(&self.of(taxid), rank)
    }

    /// Where the fragments of a tie set of `taxa` that lies in no one genus
    /// start: their lowest common ancestor when it is ranked above genus,
    /// else the first taxon above it that is; `None` when there is none below
    /// the root.
    fn common_start(&self, taxa: &[u32]) -> Option<(u32, Rank)> {
        let first = self.of(taxa[0]);
        let mut at = 0;
        for &taxid in &taxa[1..] {
            let other = self.of(taxid);
            while at < first.len() && !other.iter().any(|node| node.0 == first[at].0) {
                at += 1;
            }
        }
        first_above(&first[at..], Rank::Genus)
    }
}

/// The first taxon of `lineage` ranked above `rank`.
fn first_above(lineage: &[(u32, Option<Rank>)], rank: Rank) -> Option<(u32, Rank)> {
    lineage
        .iter()
        .find_map(|&(taxid, of)| of.filter(|&of| of > rank).map(|of| (taxid, of)))
}

/// What the level places and with what.
pub(super) struct Level<'a> {
    pub(super) data: &'a MappingData,
    pub(super) tests: &'a CoverageTests,
    pub(super) layout: &'a GenomeLayout,
    /// The reads without a species-level candidate (on noisy long reads, not
    /// those whose best match is a kept species), and the floor gates.
    pub(super) below_species: (&'a [usize], EvidencePolicy),
    /// The reads of fragments whose candidate species are none kept, and the
    /// species gates.
    pub(super) not_kept: (&'a [usize], EvidencePolicy),
    pub(super) em: EmSettings,
    /// Keep each fragment's shares for the per-read classifications.
    pub(super) keep_shares: bool,
    /// The fragments of the kept units of each taxon that may land on
    /// relatives ([`spill_bounds`]).
    pub(super) spill_bounds: &'a HashMap<u32, SpillBound>,
    /// The kept units and every taxon above them.
    pub(super) kept_lineages: &'a HashSet<u32>,
}

impl Level<'_> {
    /// The gates of the fragments of `kind`.
    fn policy(&self, kind: Kind) -> EvidencePolicy {
        match kind {
            Kind::BelowSpecies => self.below_species.1,
            Kind::NotKept => self.not_kept.1,
        }
    }

    /// Whether a match to genome `assembly` can place a fragment of `kind`
    /// above species: not that of a fragment without a species-level candidate
    /// to a genome represented by selected regions.
    fn places(&self, kind: Kind, assembly: u32) -> bool {
        kind != Kind::BelowSpecies
            || !self
                .tests
                .markers
                .as_deref()
                .is_some_and(|model| model.is_regions_genome(assembly))
    }

    /// Whether the reads are long reads.
    fn long_reads(&self) -> bool {
        self.not_kept.1.mode == EvidenceMode::Long
    }
}

/// A fragment of the level: its read, its kind, its tie set (an index into
/// the level's tie sets), the identity, first read's mapped bases and read
/// length of its best placement, and its placements with the fewest errors,
/// one per genome (a range of the level's placements), the best first.
struct Placed {
    read: usize,
    kind: Kind,
    ties: u32,
    identity: f32,
    bases: f32,
    read_len: u32,
    placements: Range<u32>,
}

/// A genome holding a placement: its indexed length, and the taxon (species, or
/// unit labelled above species) it belongs to.
struct GenomeOf {
    length: f64,
    taxid: u32,
}

/// A placement of a fragment with its fewest errors: its genome, its interval
/// there, and the fragment's hits on further marker genes of the genome (a
/// range of the level's gene hits).
struct Placement {
    assembly: u32,
    interval: PresenceInterval,
    gene_hits: Range<u32>,
}

/// The level's fragments, their distinct tie sets (taxa by taxid), their
/// placements, the genomes holding them, the fragments' hits on further
/// marker genes, and the number of fragments that no best placement can place
/// ([`Level::places`]).
#[derive(Default)]
struct Collected {
    placed: Vec<Placed>,
    placements: Vec<Placement>,
    sets: Vec<Vec<u32>>,
    genomes: HashMap<u32, GenomeOf>,
    gene_hits: Vec<PresenceInterval>,
    on_regions: usize,
}

/// The genera of a tie set's taxa that have one, by taxid, and the genus
/// when every taxon lies in it.
struct Genera {
    genera: Vec<u32>,
    unique: Option<u32>,
}

/// A candidate row's evidence: the model of its evidence genome, the number
/// of fragments there, and their coverage and window spread on it, and for a
/// row above genus on a genome reference their block ratio there; the
/// genomes holding as many of its fragments, the evidence genome first
/// ([`Self::genome`]), over which its depth is averaged; and
/// with the unclassified estimate, on a marker genome, the whole-genome
/// fragments that each of its fragments there stands for, when the genome
/// declares its size.
#[derive(Clone, Debug)]
pub(super) struct Measured {
    pub(super) model: Model,
    pub(super) fragments: usize,
    pub(super) coverage: EvidenceCoverage,
    pub(super) spread: Option<f64>,
    pub(super) blocks: Option<f64>,
    pub(super) tied: Arc<[u32]>,
    pub(super) whole_genome_scale: Option<f64>,
}

impl Measured {
    /// The row rules of its evidence model.
    pub(super) fn rules(&self) -> &'static RowRules {
        self.model.rules()
    }

    /// Its evidence genome ([`Placing::evidence_genome`]).
    pub(super) fn genome(&self) -> u32 {
        self.tied[0]
    }

    /// What the unclassified estimate counts each of a row's fragments as,
    /// when its rules scale them ([`RowRules::whole_genome_scaled`]): its
    /// whole-genome scale, `None` when unknown.
    pub(super) fn unclassified_scale(&self) -> Option<Option<f64>> {
        self.rules()
            .whole_genome_scaled
            .then_some(self.whole_genome_scale)
    }
}

/// A test a candidate row fails, with its bound.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Failure {
    Identity { identity: f64, floor: f64 },
    ChunkRatio { ratio: f64, bound: f64 },
    Windows { spread: Option<f64>, bound: f64 },
    Blocks { ratio: f64, bound: f64 },
    Spill { fragments: usize, bound: f64 },
}

impl fmt::Display for Failure {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match *self {
            Self::Identity { identity, floor } => {
                write!(f, "identity: {identity:.4} < {floor:.4}")
            }
            Self::ChunkRatio { ratio, bound } => write!(f, "chunk ratio: {ratio:.4} < {bound}"),
            Self::Windows { spread: None, .. } => {
                write!(f, "window spread: too few reads to measure")
            }
            Self::Windows {
                spread: Some(spread),
                bound,
            } => write!(f, "window spread: {spread:.4} < {bound}"),
            Self::Blocks { ratio, bound } => write!(f, "block ratio: {ratio:.4} < {bound}"),
            Self::Spill { fragments, bound } => write!(
                f,
                "spill of kept units beneath: {fragments} reads < {bound:.1}"
            ),
        }
    }
}

/// The chunk ratio test: `ratio` at least `bound`.
fn chunk_ratio_failure(ratio: f64, bound: f64) -> Option<Failure> {
    (ratio.is_nan() || ratio < bound).then_some(Failure::ChunkRatio { ratio, bound })
}

/// The tests a genus fails with its unique fragments of one kind: their mean
/// `identity` against `floor`, and their chunk ratio on the evidence genome
/// against the bound of its model.
fn genus_failures(identity: f64, floor: f64, measured: &Measured) -> Vec<Failure> {
    let mut failed = Vec::new();
    if identity < floor {
        failed.push(Failure::Identity { identity, floor });
    }
    failed.extend(chunk_ratio_failure(
        measured.coverage.coebr,
        measured.rules().genus_min_chunk_ratio,
    ));
    failed
}

/// The tests a taxon above genus fails with the fragments that reach it: how
/// they spread over the evidence genome, by its model. A spread or block ratio
/// that could not be measured fails.
pub(super) fn taxon_failures(measured: &Measured) -> Vec<Failure> {
    match measured.rules().above_genus {
        Evenness::Windows {
            spread: spread_bound,
            blocks: block_bound,
        } => {
            let spread = measured.spread;
            let ratio = measured.blocks.unwrap_or(f64::NAN);
            let windows =
                spread
                    .is_none_or(|spread| spread < spread_bound)
                    .then_some(Failure::Windows {
                        spread,
                        bound: spread_bound,
                    });
            let blocks = (ratio.is_nan() || ratio < block_bound).then_some(Failure::Blocks {
                ratio,
                bound: block_bound,
            });
            windows.into_iter().chain(blocks).collect()
        }
        Evenness::ChunkRatio(bound) => chunk_ratio_failure(measured.coverage.coebr, bound)
            .into_iter()
            .collect(),
    }
}

/// The evidence of a taxon above genus that passes [`taxon_failures`], in
/// words.
pub(super) fn taxon_evidence(measured: &Measured) -> String {
    match measured.rules().above_genus {
        Evenness::Windows { spread, blocks } => format!(
            "window spread {:.4} >= {spread}, block ratio {:.4} >= {blocks}",
            measured.spread.unwrap_or(f64::NAN),
            measured.blocks.unwrap_or(f64::NAN)
        ),
        Evenness::ChunkRatio(bound) => format!(
            "{} genes hit, chunk ratio {:.4} >= {bound}",
            measured.coverage.marker_genes_hit.unwrap_or(0),
            measured.coverage.coebr
        ),
    }
}

/// A genus whose unique fragments of one kind meet the amount of their
/// evidence model: those fragments, the fragments of the kind tied between it
/// and other genera, their mean identity, its floor and their evidence, the
/// tests it fails, and whether its evidence is the one its genus row shows
/// (its passing kind with most unique fragments).
pub(super) struct GenusCandidate {
    pub(super) genus: u32,
    pub(super) kind: Kind,
    pub(super) unique: usize,
    pub(super) tied: usize,
    pub(super) identity: f64,
    pub(super) identity_floor: f64,
    pub(super) measured: Measured,
    /// The spill bound of the kept units beneath the genus, if any, which
    /// its unique fragments of both kinds must reach.
    pub(super) spill: Option<f64>,
    pub(super) failures: Vec<Failure>,
    pub(super) shown: bool,
}

/// A taxon above genus whose fragments meet the amount of their evidence
/// model: those tied across genera, those unique to genera without a genus
/// row, and those moved up from lower ranks; the genera its tied fragments
/// list most often (at most three, most first); their evidence and the tests
/// it fails.
pub(super) struct TaxonCandidate {
    pub(super) taxid: u32,
    pub(super) rank: Rank,
    pub(super) tied: usize,
    pub(super) from_genera: usize,
    pub(super) from_below: usize,
    pub(super) tied_genera: Vec<u32>,
    pub(super) measured: Measured,
    /// The spill bound of the kept units beneath the taxon, if any.
    pub(super) spill: Option<f64>,
    pub(super) failures: Vec<Failure>,
}

impl TaxonCandidate {
    pub(super) fn fragments(&self) -> usize {
        self.tied + self.from_genera + self.from_below
    }
}

/// A row above species: its fragments (a pair counting once), of a genus row
/// those unique to the genus by kind, its depth (see the [module
/// documentation](self)), and its evidence.
pub(super) struct HigherRow {
    pub(super) taxid: u32,
    pub(super) rank: Rank,
    pub(super) reads: f64,
    pub(super) unique: [usize; 2],
    pub(super) depth: f64,
    pub(super) measured: Measured,
}

/// What the levels above species find.
pub(super) struct HigherLevels {
    /// Rows by rank, then taxid.
    pub(super) rows: Vec<HigherRow>,
    /// Genus candidates by genus, then kind.
    pub(super) genera: Vec<GenusCandidate>,
    /// Candidates above genus by rank, then taxid.
    pub(super) taxa: Vec<TaxonCandidate>,
    /// Fragments of each kind, and those left unexplained.
    pub(super) fragments: [usize; 2],
    pub(super) unexplained: usize,
    /// The unexplained fragments without a species-level candidate whose best
    /// placements are all on genomes represented by selected regions.
    pub(super) on_regions: usize,
    /// With `keep_shares`, each placed fragment's read and its shares.
    pub(super) shares: FragmentShares,
    /// Where the fragments of each taxon without a row moved: the next taxon
    /// above it, or `None` (unexplained).
    pub(super) moved: HashMap<u32, Option<u32>>,
    /// Where the unique fragments of each genus without a genus row of their
    /// kind went: the first taxon above it, or `None` (unexplained).
    pub(super) genus_start: HashMap<u32, Option<u32>>,
}

impl HigherLevels {
    /// The row that took the fragments starting at `taxid`, if any.
    pub(super) fn end_of(&self, mut taxid: u32) -> Option<&HigherRow> {
        loop {
            if let Some(row) = self.row(taxid) {
                return Some(row);
            }
            taxid = (*self.moved.get(&taxid)?)?;
        }
    }

    /// The row that took the unique fragments of `genus` failing its tests.
    pub(super) fn end_of_genus(&self, genus: u32) -> Option<&HigherRow> {
        self.end_of((*self.genus_start.get(&genus)?)?)
    }

    pub(super) fn row(&self, taxid: u32) -> Option<&HigherRow> {
        self.rows.iter().find(|row| row.taxid == taxid)
    }
}

/// Where a fragment went.
#[derive(Clone, Copy)]
enum Destination {
    Unexplained,
    Taxon(u32),
    /// Shared by the posteriors of one of step 2's read groups.
    Shared(u32),
}

/// The fragments that reach a taxon above genus, by where they come from.
#[derive(Default)]
struct Arrivals {
    fragments: Vec<u32>,
    tied: usize,
    from_genera: usize,
    from_below: usize,
    /// Tied fragments per tie set.
    sets: HashMap<u32, usize>,
}

/// Place the level's fragments ([module documentation](self)), with the
/// taxa's `lineages`.
pub(super) fn place(level: &Level, lineages: &Lineages) -> HigherLevels {
    let Collected {
        placed,
        placements,
        sets,
        genomes,
        gene_hits,
        on_regions,
    } = collect(level);
    let genera = sets
        .iter()
        .map(|taxa| genera_of(taxa, lineages))
        .collect::<Vec<_>>();
    let mut placing = Placing {
        level,
        lineages,
        placed: &placed,
        placements: &placements,
        gene_hits: &gene_hits,
        sets: &sets,
        genera: &genera,
        genomes: &genomes,
        fewest_fragments: Model::fewest_fragments(level.data),
        destination: vec![Destination::Unexplained; placed.len()],
        pending: HashMap::new(),
        unexplained: on_regions,
    };
    let GenusRows {
        candidates,
        with_row,
        genus_start,
    } = placing.genus_rows();
    let tied_shares = placing.share_across_genera(&with_row);
    let AboveGenus {
        taxa,
        mut evidence,
        moved,
    } = placing.rows_above_genus();
    for candidate in candidates.iter().filter(|candidate| candidate.shown) {
        evidence.insert((Rank::Genus, candidate.genus), candidate.measured.clone());
    }
    let (rows, shares) = placing.rows(evidence, &tied_shares, &with_row);
    let mut fragments = [0; 2];
    for fragment in &placed {
        fragments[fragment.kind as usize] += 1;
    }
    fragments[Kind::BelowSpecies as usize] += on_regions;
    HigherLevels {
        rows,
        genera: candidates,
        taxa,
        fragments,
        unexplained: placing.unexplained,
        on_regions,
        shares,
        moved,
        genus_start,
    }
}

/// Each placed fragment's read and its shares of the rows' taxa.
pub(super) type FragmentShares = Vec<(usize, Vec<(u32, f64)>)>;

/// Step 1's genus rows: the genus candidates, by genus and kind; the genera
/// with a genus row, with their unique fragments of each kind; and where the
/// unique fragments of each other genus went: the first taxon above it, or
/// none (unexplained).
struct GenusRows {
    candidates: Vec<GenusCandidate>,
    with_row: BTreeMap<u32, [usize; 2]>,
    genus_start: HashMap<u32, Option<u32>>,
}

/// Step 3's rows above genus: the candidates, by rank and taxid; the
/// evidence of each taxon with a row; and where the fragments of each taxon
/// without a row moved: the next taxon above it, or none (unexplained).
struct AboveGenus {
    taxa: Vec<TaxonCandidate>,
    evidence: BTreeMap<(Rank, u32), Measured>,
    moved: HashMap<u32, Option<u32>>,
}

/// The placing of the level's fragments: where each fragment went, the
/// fragments waiting at a taxon above genus (with its rank), and the
/// fragments left unexplained.
struct Placing<'p> {
    level: &'p Level<'p>,
    lineages: &'p Lineages<'p>,
    placed: &'p [Placed],
    placements: &'p [Placement],
    gene_hits: &'p [PresenceInterval],
    sets: &'p [Vec<u32>],
    genera: &'p [Genera],
    genomes: &'p HashMap<u32, GenomeOf>,
    /// The fewest fragments a candidate row needs ([`Model::fewest_fragments`]).
    fewest_fragments: usize,
    destination: Vec<Destination>,
    pending: HashMap<u32, (Rank, Arrivals)>,
    unexplained: usize,
}

impl Placing<'_> {
    /// The evidence of the fragments `list` ([`Measured`]) when they meet the
    /// amount of their evidence model, otherwise `None`.
    fn measure(&self, list: &[u32]) -> Option<Measured> {
        if list.len() < self.fewest_fragments {
            return None;
        }
        let (tied, on_genome) = self.evidence_genome(list);
        let genome = tied[0];
        let model = self.level.tests.model_of(genome);
        let amount = model.rules().amount;
        if !self.may_meet(amount, list, &on_genome) {
            return None;
        }
        let (coverage, spread) = self.coverage(genome, &on_genome);
        if matches!(amount, Amount::Genes(fewest) if coverage.marker_genes_hit.unwrap_or(0) < fewest)
        {
            return None;
        }
        Some(Measured {
            model,
            fragments: on_genome.len(),
            coverage,
            spread,
            blocks: None,
            whole_genome_scale: self.whole_genome_scale(genome, &on_genome),
            tied: tied.into(),
        })
    }

    /// The block ratio of the fragments `list` on the evidence genome of
    /// `measured`, when its rules test rows above genus by it; `None`
    /// otherwise. Measured only for rows above genus, not genus candidates.
    fn block_ratio(&self, measured: &Measured, list: &[u32]) -> Option<f64> {
        let Evenness::Windows { .. } = measured.rules().above_genus else {
            return None;
        };
        let genome = measured.genome();
        let on_genome = list
            .iter()
            .filter_map(|&i| self.placement_on(&self.placed[i as usize], genome))
            .map(|placement| &placement.interval);
        Some(
            self.level
                .layout
                .block_ratio(on_genome, self.genomes[&genome].length),
        )
    }

    /// The placements of `fragment` with its fewest errors, the best first.
    fn placements_of(&self, fragment: &Placed) -> &[Placement] {
        &self.placements[fragment.placements.start as usize..fragment.placements.end as usize]
    }

    /// The placement of `fragment` with its fewest errors on genome `genome`.
    fn placement_on(&self, fragment: &Placed, genome: u32) -> Option<&Placement> {
        self.placements_of(fragment)
            .iter()
            .find(|placement| placement.assembly == genome)
    }

    /// How near the nearest kept relative of genome `genome` is: 0 when its
    /// own unit is kept, 1 when a kept unit lies in its genus, then one more
    /// for each of family, order, class, phylum and domain rank; the most when
    /// there is none.
    fn nearest_kept(&self, genome: u32) -> u8 {
        let taxid = self.genomes[&genome].taxid;
        let kept = self.level.kept_lineages;
        self.lineages
            .of(taxid)
            .iter()
            .filter(|(ancestor, _)| kept.contains(ancestor))
            .find_map(|&(ancestor, rank)| match rank {
                _ if ancestor == taxid => Some(0),
                Some(rank) => Some(1 + rank as u8),
                None => None,
            })
            .unwrap_or(u8::MAX)
    }

    /// The genomes that most of the fragments `list` fit with their fewest
    /// errors, the evidence genome first: the one with the nearest kept
    /// relative ([`Self::nearest_kept`]), then by assembly id; and the
    /// fragments there with their placements. A fragment counts on every
    /// genome it fits so.
    fn evidence_genome(&self, list: &[u32]) -> (Vec<u32>, Vec<(&Placed, &Placement)>) {
        let mut counts: HashMap<u32, usize> = HashMap::new();
        for &i in list {
            for placement in self.placements_of(&self.placed[i as usize]) {
                *counts.entry(placement.assembly).or_default() += 1;
            }
        }
        let most = counts
            .values()
            .copied()
            .max()
            .expect("a candidate row has reads");
        let mut tied = counts
            .into_iter()
            .filter(|&(_, n)| n == most)
            .map(|(id, _)| id)
            .collect::<Vec<_>>();
        if tied.len() > 1 {
            tied.sort_unstable_by_key(|&genome| (self.nearest_kept(genome), genome));
        }
        let on_genome = list
            .iter()
            .filter_map(|&i| {
                let fragment = &self.placed[i as usize];
                Some((fragment, self.placement_on(fragment, tied[0])?))
            })
            .collect();
        (tied, on_genome)
    }

    /// Whether the fragments `list`, with `on_genome` on the evidence genome,
    /// can meet `amount`. The genes hit can be no more than the genes the
    /// fragments cover, which spares measuring the coverage of most
    /// candidates.
    fn may_meet(&self, amount: Amount, list: &[u32], on_genome: &[(&Placed, &Placement)]) -> bool {
        match amount {
            Amount::Fragments(fewest) => list.len() >= fewest,
            Amount::Genes(fewest) => {
                let mut genes = on_genome
                    .iter()
                    .flat_map(|(_, placement)| {
                        std::iter::once(placement.interval.reference_id)
                            .chain(self.hits_of(placement).iter().map(|hit| hit.reference_id))
                    })
                    .collect::<Vec<_>>();
                genes.sort_unstable();
                genes.dedup();
                genes.len() >= fewest
            }
        }
    }

    /// The coverage of the fragments `on_genome` on genome `genome`, a
    /// fragment counting on every further marker gene it covers, and the
    /// window spread of their placements.
    fn coverage(
        &self,
        genome: u32,
        on_genome: &[(&Placed, &Placement)],
    ) -> (EvidenceCoverage, Option<f64>) {
        let mut assembly = PresenceAssembly {
            asm_len: self.genomes[&genome].length,
            count: on_genome.len() as u64,
            intervals: Vec::with_capacity(on_genome.len()),
            ..PresenceAssembly::default()
        };
        for (_, placement) in on_genome {
            assembly.add_interval(placement.interval);
        }
        let spread = self.level.layout.window_spread(genome, &assembly.intervals);
        for (_, placement) in on_genome {
            let hits = self.hits_of(placement);
            assembly.other_gene_hits += hits.len() as u64;
            for &hit in hits {
                assembly.add_interval(hit);
            }
        }
        (self.level.tests.measure(genome, &mut assembly), spread)
    }

    /// With the unclassified estimate, the whole-genome fragments that a
    /// fragment on marker genome `genome` stands for, from the fragments
    /// `on_genome` placed there, as a species reported on the genome counts
    /// its fragments in the estimate: for short reads the genome's scale times
    /// their gene hits per fragment, for long reads the whole-genome reads of
    /// each read over their number. `None` without the estimate, for a genome
    /// without marker genes or a declared size, or without a gene that can
    /// hold a read.
    fn whole_genome_scale(&self, genome: u32, on_genome: &[(&Placed, &Placement)]) -> Option<f64> {
        let data = self.level.data;
        data.unclassified_species.as_ref()?;
        let markers = data.marker_model.as_deref()?;
        let size = markers.declared_size(genome)?;
        let mut reads = GenomeReads::default();
        if !self.level.long_reads() {
            for (_, placement) in on_genome {
                reads.add_fragment(1 + placement.gene_hits.len() as u32);
            }
            return Some(reads.short_read_scale(markers.genome_scale(genome, size)?));
        }
        for (fragment, placement) in on_genome {
            let genes = std::iter::once(placement.interval.reference_id)
                .chain(self.hits_of(placement).iter().map(|hit| hit.reference_id));
            if let Some((hits, per_hit)) =
                markers.whole_genome_reads(genome, fragment.read_len, genes)
            {
                reads.add(hits, per_hit);
            }
        }
        reads.whole_genome_per_read(size)
    }

    /// The hits of a fragment on further marker genes of the genome of its
    /// `placement`.
    fn hits_of(&self, placement: &Placement) -> &[PresenceInterval] {
        &self.gene_hits[placement.gene_hits.start as usize..placement.gene_hits.end as usize]
    }

    /// What `fragment` adds to the depth of a row measured as `measured`,
    /// before [`Self::depth`] ([`RowRules::depth`]): its first-read bases, or
    /// the mean over the tied genomes of the depth it adds to each
    /// ([`fragment_depth`]).
    fn depth_part(&self, measured: &Measured, fragment: &Placed) -> f64 {
        let bases = f64::from(fragment.bases);
        match measured.rules().depth {
            Depth::BasesOverLength => bases,
            Depth::OfEachFragment => {
                let markers = self.level.data.marker_model.as_deref();
                let placement = self
                    .placement_on(fragment, measured.genome())
                    .unwrap_or(&self.placements_of(fragment)[0]);
                let genes = 1 + placement.gene_hits.len() as u32;
                let tied = &measured.tied;
                tied.iter()
                    .map(|&genome| {
                        let at = (genome, self.genomes[&genome].length);
                        fragment_depth(markers, at, fragment.read_len, genes, bases)
                    })
                    .sum::<f64>()
                    / tied.len() as f64
            }
        }
    }

    /// The depth of a row measured as `measured`, from the summed parts of
    /// its fragments ([`Self::depth_part`]).
    fn depth(&self, measured: &Measured, parts: f64) -> f64 {
        match measured.rules().depth {
            Depth::BasesOverLength => parts / self.depth_length(&measured.tied),
            Depth::OfEachFragment => parts,
        }
    }

    /// The spill test of taxon `taxid` with `fragments` fragments measured as
    /// `measured`: the bound of the kept units beneath it, when there are
    /// any, and its failure.
    fn spill_test(
        &self,
        taxid: u32,
        measured: &Measured,
        fragments: usize,
    ) -> (Option<f64>, Option<Failure>) {
        let bound = self
            .level
            .spill_bounds
            .get(&taxid)
            .map(|bound| bound.of_row(measured.rules()));
        let failure = bound
            .filter(|&bound| (fragments as f64) < bound)
            .map(|bound| Failure::Spill { fragments, bound });
        (bound, failure)
    }

    /// The fragments waiting at `taxid` of `rank`.
    fn arrivals(&mut self, taxid: u32, rank: Rank) -> &mut Arrivals {
        &mut self
            .pending
            .entry(taxid)
            .or_insert_with(|| (rank, Arrivals::default()))
            .1
    }

    /// Step 1: genus rows from unique fragments, by kind ([`GenusRows`]).
    fn genus_rows(&mut self) -> GenusRows {
        let (placed, genera) = (self.placed, self.genera);
        let mut unique: BTreeMap<(u32, Kind), Vec<u32>> = BTreeMap::new();
        let mut tied: HashMap<(u32, Kind), usize> = HashMap::new();
        for (i, fragment) in placed.iter().enumerate() {
            let of = &genera[fragment.ties as usize];
            match of.unique {
                Some(genus) => unique
                    .entry((genus, fragment.kind))
                    .or_default()
                    .push(i as u32),
                None => {
                    for &genus in &of.genera {
                        *tied.entry((genus, fragment.kind)).or_default() += 1;
                    }
                }
            }
        }
        let mut of_genus: HashMap<u32, usize> = HashMap::new();
        for (&(genus, _), list) in &unique {
            *of_genus.entry(genus).or_default() += list.len();
        }
        let cutoff = self.level.not_kept.1.identity;
        let mut candidates = Vec::new();
        for (&(genus, kind), list) in &unique {
            let Some(measured) = self.measure(list) else {
                continue;
            };
            let identity = list
                .iter()
                .map(|&i| f64::from(placed[i as usize].identity))
                .sum::<f64>()
                / list.len() as f64;
            let identity_floor = cutoff - measured.rules().genus_identity_margin;
            let (spill, spill_failure) = self.spill_test(genus, &measured, of_genus[&genus]);
            let mut failures = genus_failures(identity, identity_floor, &measured);
            failures.extend(spill_failure);
            candidates.push(GenusCandidate {
                genus,
                kind,
                unique: list.len(),
                tied: tied.get(&(genus, kind)).copied().unwrap_or(0),
                identity,
                identity_floor,
                measured,
                spill,
                failures,
                shown: false,
            });
        }
        // A genus with a row from either kind holds the fragments of both
        // kinds unique to it; those of the others go to the first taxon above
        // their genus at family, order, class, phylum or domain rank.
        let mut with_row: BTreeMap<u32, [usize; 2]> = candidates
            .iter()
            .filter(|candidate| candidate.failures.is_empty())
            .map(|candidate| (candidate.genus, [0; 2]))
            .collect();
        let mut genus_start: HashMap<u32, Option<u32>> = HashMap::new();
        for ((genus, kind), list) in unique {
            if let Some(unique) = with_row.get_mut(&genus) {
                unique[kind as usize] = list.len();
                for &i in &list {
                    self.destination[i as usize] = Destination::Taxon(genus);
                }
                continue;
            }
            let start = self.lineages.above(genus, Rank::Genus);
            genus_start.insert(genus, start.map(|(taxid, _)| taxid));
            match start {
                Some((start, rank)) => {
                    let arrivals = self.arrivals(start, rank);
                    arrivals.from_genera += list.len();
                    arrivals.fragments.extend(list);
                }
                None => self.unexplained += list.len(),
            }
        }
        // The genus row shows the evidence of its kind with most unique
        // fragments.
        let mut shown: HashMap<u32, usize> = HashMap::new();
        for (index, candidate) in candidates.iter().enumerate() {
            if candidate.failures.is_empty() {
                let best = shown.entry(candidate.genus).or_insert(index);
                if candidates[*best].unique < candidate.unique {
                    *best = index;
                }
            }
        }
        for &index in shown.values() {
            candidates[index].shown = true;
        }
        GenusRows {
            candidates,
            with_row,
            genus_start,
        }
    }

    /// Step 2: fragments tied across genera go to the genera with a genus row
    /// (`with_row`) when their tie set holds one, shared by the EM
    /// ([`share_tied`]), and otherwise wait at the first taxon above genus of
    /// their tie set ([`Lineages::common_start`]). Returns the posteriors of
    /// the EM's read groups.
    fn share_across_genera(
        &mut self,
        with_row: &BTreeMap<u32, [usize; 2]>,
    ) -> Vec<Vec<(u32, f64)>> {
        let (placed, genera, sets, lineages) = (self.placed, self.genera, self.sets, self.lineages);
        let mut tied: Vec<u32> = Vec::new();
        let mut starts: HashMap<u32, Option<(u32, Rank)>> = HashMap::new();
        for (i, fragment) in placed.iter().enumerate() {
            let of = &genera[fragment.ties as usize];
            if of.unique.is_some() {
                continue;
            }
            if of.genera.iter().any(|genus| with_row.contains_key(genus)) {
                tied.push(i as u32);
                continue;
            }
            let start = *starts
                .entry(fragment.ties)
                .or_insert_with(|| lineages.common_start(&sets[fragment.ties as usize]));
            match start {
                Some((start, rank)) => {
                    let arrivals = self.arrivals(start, rank);
                    arrivals.tied += 1;
                    *arrivals.sets.entry(fragment.ties).or_default() += 1;
                    arrivals.fragments.push(i as u32);
                }
                None => self.unexplained += 1,
            }
        }
        if tied.is_empty() {
            return Vec::new();
        }
        let (em, groups) = share_tied(self.level, placed, &tied, with_row, lineages);
        for (i, group) in groups {
            let group = group.expect("a read with a genus row among its tie set's genera");
            self.destination[i as usize] = Destination::Shared(group as u32);
        }
        em.posteriors
    }

    /// Step 3: rows above genus, rank by rank ([`AboveGenus`]).
    fn rows_above_genus(&mut self) -> AboveGenus {
        let mut taxa = Vec::new();
        let mut evidence: BTreeMap<(Rank, u32), Measured> = BTreeMap::new();
        let mut moved: HashMap<u32, Option<u32>> = HashMap::new();
        for rank in [
            Rank::Family,
            Rank::Order,
            Rank::Class,
            Rank::Phylum,
            Rank::Domain,
        ] {
            let mut here = self
                .pending
                .iter()
                .filter(|(_, (of, _))| *of == rank)
                .map(|(&taxid, _)| taxid)
                .collect::<Vec<_>>();
            here.sort_unstable();
            for taxid in here {
                let (_, arrivals) = self.pending.remove(&taxid).expect("listed above");
                let passed = self.measure(&arrivals.fragments).is_some_and(|measured| {
                    let measured = Measured {
                        blocks: self.block_ratio(&measured, &arrivals.fragments),
                        ..measured
                    };
                    let (spill, spill_failure) =
                        self.spill_test(taxid, &measured, arrivals.fragments.len());
                    let mut failures = taxon_failures(&measured);
                    failures.extend(spill_failure);
                    let passed = failures.is_empty();
                    if passed {
                        evidence.insert((rank, taxid), measured.clone());
                    }
                    taxa.push(TaxonCandidate {
                        taxid,
                        rank,
                        tied: arrivals.tied,
                        from_genera: arrivals.from_genera,
                        from_below: arrivals.from_below,
                        tied_genera: most_listed(&arrivals.sets, self.genera),
                        measured,
                        spill,
                        failures,
                    });
                    passed
                });
                if passed {
                    for &i in &arrivals.fragments {
                        self.destination[i as usize] = Destination::Taxon(taxid);
                    }
                    continue;
                }
                let next = self.lineages.above(taxid, rank);
                moved.insert(taxid, next.map(|(next, _)| next));
                match next {
                    Some((next, next_rank)) => {
                        let above = self.arrivals(next, next_rank);
                        above.from_below += arrivals.fragments.len();
                        above.fragments.extend(arrivals.fragments);
                    }
                    None => self.unexplained += arrivals.fragments.len(),
                }
            }
        }
        debug_assert!(self.pending.is_empty());
        AboveGenus {
            taxa,
            evidence,
            moved,
        }
    }

    /// The rows of the taxa with `evidence`, each fragment counted where it
    /// went (`tied_shares`: the posteriors of step 2's read groups; `with_row`:
    /// each genus row's unique fragments by kind), and with
    /// [`Level::keep_shares`], each placed fragment's read and shares.
    fn rows(
        &self,
        evidence: BTreeMap<(Rank, u32), Measured>,
        tied_shares: &[Vec<(u32, f64)>],
        with_row: &BTreeMap<u32, [usize; 2]>,
    ) -> (Vec<HigherRow>, FragmentShares) {
        let index = evidence
            .keys()
            .enumerate()
            .map(|(row, &(_, taxid))| (taxid, row))
            .collect::<HashMap<_, _>>();
        let measured = evidence.values().collect::<Vec<_>>();
        // Reads and depth parts, by row.
        let mut totals = vec![[0.0; 2]; evidence.len()];
        let mut shares = Vec::new();
        for (fragment, to) in self.placed.iter().zip(&self.destination) {
            let whole;
            let parts: &[(u32, f64)] = match *to {
                Destination::Unexplained => continue,
                Destination::Taxon(taxid) => {
                    whole = [(taxid, 1.0)];
                    &whole
                }
                Destination::Shared(index) => &tied_shares[index as usize],
            };
            for &(taxid, share) in parts {
                let row = index[&taxid];
                let total = &mut totals[row];
                total[0] += share;
                total[1] += share * self.depth_part(measured[row], fragment);
            }
            if self.level.keep_shares {
                shares.push((fragment.read, parts.to_vec()));
            }
        }
        let rows = evidence
            .into_iter()
            .zip(totals)
            .map(|(((rank, taxid), measured), [reads, parts])| HigherRow {
                taxid,
                rank,
                reads,
                unique: with_row.get(&taxid).copied().unwrap_or_default(),
                depth: self.depth(&measured, parts),
                measured,
            })
            .collect();
        (rows, shares)
    }

    /// The length a depth on genome references is taken over, for evidence
    /// on the genomes `tied`: the genome's indexed length, or the harmonic
    /// mean of the tied genomes' indexed lengths, so that the depth is the
    /// mean of the depths on them. Several lengths are summed in sorted
    /// order.
    fn depth_length(&self, tied: &[u32]) -> f64 {
        let mut lengths = tied
            .iter()
            .map(|id| self.genomes[id].length.max(1.0))
            .collect::<Vec<_>>();
        match lengths[..] {
            [length] => length,
            _ => {
                lengths.sort_unstable_by(f64::total_cmp);
                lengths.len() as f64 / lengths.iter().map(|length| 1.0 / length).sum::<f64>()
            }
        }
    }
}

/// Step 2's shares of the fragments `list`, tied across genera: the
/// likelihood EM over the genera with a genus row (`with_row`, with their
/// unique fragments of both kinds, which count for them alone). Each fragment
/// lists those genera among the genera of its candidates under the gates of
/// its kind, each with the fewest errors of its taxa (tied candidates carrying
/// the best's errors), as the species level's EM lists kept species. The EM,
/// and each fragment with its read group.
fn share_tied(
    level: &Level,
    placed: &[Placed],
    list: &[u32],
    with_row: &BTreeMap<u32, [usize; 2]>,
    lineages: &Lineages,
) -> (likelihood_em::EmResult, Vec<(u32, Option<usize>)>) {
    // Each genus's unique fragments, one read group per genus.
    let mut unique_groups = ReadGroups::default();
    for (&genus, unique) in with_row {
        let reads = unique.iter().sum::<usize>();
        if reads > 0 {
            unique_groups.add_reads(&mut vec![(genus, 0.0)], reads as f64);
        }
    }
    let mut fragments = Vec::with_capacity(list.len());
    let mut order = Vec::with_capacity(list.len());
    for kind in [Kind::BelowSpecies, Kind::NotKept] {
        let policy = level.policy(kind);
        let of_kind = list
            .iter()
            .copied()
            .filter(|&i| placed[i as usize].kind == kind)
            .collect::<Vec<_>>();
        fold_candidates(
            level.data,
            policy,
            &of_kind,
            |&i| placed[i as usize].read,
            |_, candidates| {
                ranked_on(candidates, policy.mode, |id| level.places(kind, id)).map(|found| found.0)
            },
            |&i, found| {
                let fragment = &placed[i as usize];
                let candidates = found
                    .iter()
                    .flatten()
                    .filter_map(|&(taxid, errors)| {
                        lineages
                            .at_rank(taxid, Rank::Genus)
                            .filter(|genus| with_row.contains_key(genus))
                            .map(|genus| (genus, errors))
                    })
                    .collect();
                order.push(i);
                fragments.push(Fragment {
                    read: fragment.read,
                    candidates,
                    bases: f64::from(fragment.bases),
                });
            },
        );
    }
    let shared = share_reads_after(unique_groups, &fragments, |_| true, level.em.penalty);
    let em = level.em.run(&shared.groups);
    let groups = order.into_iter().zip(shared.group_of).collect();
    (em, groups)
}

/// Build the level's fragments: each read of both kinds with its tie set
/// ([`tie_set`]) and its placements with the fewest errors ([`ranked_on`]), the
/// first in the mapping output, its best, before the others; both on the
/// genomes that can place it ([`Level::places`]). A read without such a
/// placement with the fewest errors is only counted, not placed by a worse one.
fn collect(level: &Level) -> Collected {
    let mut index: HashMap<Vec<u32>, u32> = HashMap::new();
    let mut found = Collected::default();
    for (kind, (reads, policy)) in [
        (Kind::BelowSpecies, level.below_species),
        (Kind::NotKept, level.not_kept),
    ] {
        fold_candidates(
            level.data,
            policy,
            reads,
            |&read| read,
            |_, candidates| {
                let places = |assembly| level.places(kind, assembly);
                let (ranked, fewest) = ranked_on(candidates, policy.mode, places)?;
                let longest = longest_alignment(candidates.iter().map(|c| &c.best));
                let mut best = candidates
                    .iter()
                    .flat_map(|candidate| candidate.placements.iter().map(move |p| (p, candidate)))
                    .filter(|(placement, _)| {
                        candidate_errors(placement, longest) <= fewest
                            && places(placement.assembly_id)
                    })
                    .map(|(placement, candidate)| {
                        let hits = candidate
                            .other_gene_hits
                            .iter()
                            .filter(|hit| hit.assembly_id == placement.assembly_id)
                            .map(|hit| hit.interval)
                            .collect::<Vec<_>>();
                        (*placement, hits)
                    })
                    .collect::<Vec<_>>();
                best.sort_by_key(|(placement, _)| (placement.input_order, placement.reference_id));
                Some((tie_set(&ranked), best))
            },
            |&read, result| {
                let Some((taxa, placements)) = result else {
                    return;
                };
                let Some(&(best, _)) = placements.first() else {
                    found.on_regions += 1;
                    return;
                };
                let next = index.len() as u32;
                let ties = *index.entry(taxa).or_insert(next);
                let first = found.placements.len() as u32;
                for (placement, hits) in placements {
                    found
                        .genomes
                        .entry(placement.assembly_id)
                        .or_insert(GenomeOf {
                            length: placement.asm_len,
                            taxid: placement.taxid,
                        });
                    let first_hit = found.gene_hits.len() as u32;
                    found.gene_hits.extend(hits);
                    found.placements.push(Placement {
                        assembly: placement.assembly_id,
                        interval: PresenceInterval::from(&placement),
                        gene_hits: first_hit..found.gene_hits.len() as u32,
                    });
                }
                found.placed.push(Placed {
                    read,
                    kind,
                    ties,
                    identity: placement_identity(&best) as f32,
                    bases: best.r1_mapped as f32,
                    read_len: best.read_len,
                    placements: first..found.placements.len() as u32,
                });
            },
        );
    }
    found.sets = vec![Vec::new(); index.len()];
    for (taxa, id) in index {
        found.sets[id as usize] = taxa;
    }
    found
}

/// The taxa of a fragment's tie set: those of its `ranked` candidates tied
/// with the best ([`best_tied`]), by taxid.
fn tie_set(ranked: &[(u32, f64)]) -> Vec<u32> {
    best_tied(ranked)
        .iter()
        .map(|candidate| candidate.0)
        .collect()
}

/// The genera of a tie set's `taxa`.
fn genera_of(taxa: &[u32], lineages: &Lineages) -> Genera {
    let of = taxa
        .iter()
        .map(|&taxid| lineages.at_rank(taxid, Rank::Genus))
        .collect::<Vec<_>>();
    let mut genera = of.iter().flatten().copied().collect::<Vec<_>>();
    genera.sort_unstable();
    genera.dedup();
    let unique = match genera[..] {
        [genus] if of.iter().all(Option::is_some) => Some(genus),
        _ => None,
    };
    Genera { genera, unique }
}

/// The genera that the tied fragments of the tie sets `sets` (each with its
/// fragments) list most often, at most three, most first, then by taxid.
fn most_listed(sets: &HashMap<u32, usize>, genera: &[Genera]) -> Vec<u32> {
    let mut listed: HashMap<u32, usize> = HashMap::new();
    for (&set, &fragments) in sets {
        for &genus in &genera[set as usize].genera {
            *listed.entry(genus).or_default() += fragments;
        }
    }
    let mut listed = listed.into_iter().collect::<Vec<_>>();
    listed.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    listed.into_iter().take(3).map(|(genus, _)| genus).collect()
}

#[cfg(test)]
mod tests {
    use super::super::ranked;
    use super::super::test_fixtures::{data, row};
    use super::*;
    use crate::profiler::evidence::{CandidateScratch, EvidenceAlignment, EvidenceMode};
    use crate::profiler::markers::{FragmentGeometry, FragmentLayout, MarkerModel};
    use crate::profiler::unclassified::MarkerSpecies;

    /// Domain 2 (phylum 10, class 20): order 30 holds family 40 (genera 100 and 101) and family 41 (genus 102);
    /// order 31 holds family 42 (genus 103). Species 1000 + i lie in genus 100 + i (species 1001 and 1002 in genus
    /// 100); species 5000 lies in domain 5 (no lower rank).
    fn taxonomy() -> Taxonomy {
        let node = |parent: u32, rank: &str| (parent, rank.to_string());
        Taxonomy::from_parts(
            HashMap::from([
                (1, node(1, "no rank")),
                (2, node(1, "domain")),
                (5, node(1, "domain")),
                (10, node(2, "phylum")),
                (20, node(10, "class")),
                (30, node(20, "order")),
                (31, node(20, "order")),
                (40, node(30, "family")),
                (41, node(30, "family")),
                (42, node(31, "family")),
                (100, node(40, "genus")),
                (101, node(40, "genus")),
                (102, node(41, "genus")),
                (103, node(42, "genus")),
                (1001, node(100, "species")),
                (1002, node(100, "species")),
                (1011, node(101, "species")),
                (1021, node(102, "species")),
                (1031, node(103, "species")),
                (5000, node(5, "species")),
            ]),
            HashMap::new(),
            HashMap::new(),
            HashSet::new(),
        )
    }

    /// A read of 100 bases at `start` of every genome in `on` (species, genome, identity).
    fn read(on: &[(u32, u32, f32)], start: u32) -> Vec<EvidenceAlignment> {
        on.iter()
            .map(|&(taxid, genome, identity)| EvidenceAlignment {
                span: (start, start + 100),
                fixed_chunk: (start, start + 100),
                flex_chunk: (start.saturating_sub(950), start + 1_050),
                ..row(taxid, genome, identity)
            })
            .collect()
    }

    /// A read as [`read`], with genome 5 of 100 kb.
    fn read_small(on: &[(u32, u32, f32)], start: u32) -> Vec<EvidenceAlignment> {
        read(on, start)
            .into_iter()
            .map(|a| match a.assembly_id {
                5 => EvidenceAlignment {
                    asm_len: 100_000.0,
                    ..a
                },
                _ => a,
            })
            .collect()
    }

    /// `n` reads on `on`, spread evenly along its 1 Mb genomes, or clustered in 10 kb.
    fn reads(on: &[(u32, u32, f32)], n: u32, spread: bool) -> Vec<Vec<EvidenceAlignment>> {
        (0..n)
            .map(|i| {
                read(
                    on,
                    if spread {
                        i * (990_000 / n)
                    } else {
                        500_000 + i * 25
                    },
                )
            })
            .collect()
    }

    fn policy(identity: f64) -> EvidencePolicy {
        EvidencePolicy {
            mode: EvidenceMode::Single,
            identity,
            mapped_len: 50,
            fraction: 0.6,
        }
    }

    /// A test's level: reads without a species-level match (`below`, at the floor identity 0.80) and of species
    /// not kept (`not_kept`, at the species identity 0.95), on genome references (genome 5 of 100 kb, the others of
    /// 1 Mb) or, with a marker model, on marker genome 60 with the unclassified estimate; with the spill bounds
    /// `spill_bounds` and beside the kept units `kept`.
    #[derive(Default)]
    struct Setup {
        below: Vec<Vec<EvidenceAlignment>>,
        not_kept: Vec<Vec<EvidenceAlignment>>,
        markers: Option<Arc<MarkerModel>>,
        spill_bounds: HashMap<u32, SpillBound>,
        kept: Vec<u32>,
    }

    impl Setup {
        /// Reads on genome references.
        fn genomes(
            below: Vec<Vec<EvidenceAlignment>>,
            not_kept: Vec<Vec<EvidenceAlignment>>,
        ) -> Self {
            Self {
                below,
                not_kept,
                ..Self::default()
            }
        }

        /// Reads of species not kept on marker genome 60 ([`marker_model`]).
        fn markers(not_kept: Vec<Vec<EvidenceAlignment>>) -> Self {
            Self {
                not_kept,
                markers: Some(Arc::new(marker_model())),
                ..Self::default()
            }
        }

        /// With the spill bounds `spill_bounds`.
        fn beside(self, spill_bounds: HashMap<u32, SpillBound>) -> Self {
            Self {
                spill_bounds,
                ..self
            }
        }

        /// Beside the kept units `kept`.
        fn with_kept(self, kept: &[u32]) -> Self {
            Self {
                kept: kept.to_vec(),
                ..self
            }
        }

        /// With the genomes `regions` represented by selected regions.
        fn on_regions(self, regions: &[u32]) -> Self {
            let geometry = FragmentGeometry::new(FragmentLayout::Reads, 100, 100, 50, 0.6);
            let model = MarkerModel::from_gene_lengths(&[], geometry);
            self.with_model(model.with_regions(regions.iter().copied().collect()))
        }

        /// With the marker model `model`.
        fn with_model(self, model: MarkerModel) -> Self {
            Self {
                markers: Some(Arc::new(model)),
                ..self
            }
        }

        /// `f` of the level and the lineages of [`taxonomy`].
        fn with_level<R>(self, f: impl FnOnce(&Level, &Lineages) -> R) -> R {
            let below = (0..self.below.len()).collect::<Vec<_>>();
            let not_kept = (below.len()..below.len() + self.not_kept.len()).collect::<Vec<_>>();
            let mut data = data(self.below.into_iter().chain(self.not_kept).collect());
            let on_genes = self
                .markers
                .as_ref()
                .is_some_and(|model| model.is_marker_genome(60));
            data.marker_model = self.markers.clone();
            data.unclassified_species = on_genes.then(MarkerSpecies::new);
            let tests = CoverageTests {
                multiple_tests: 1,
                chunk_cutoff: 0.0,
                ratio_bounds: (0.6, 0.75),
                min_marker_genes: if on_genes { 3 } else { 0 },
                markers: self.markers,
                low_abundance: false,
                gc: None,
            };
            let layout = if on_genes {
                GenomeLayout::new(std::iter::once((0, 1)).chain((1..=40).map(|_| (60, 1_000))))
            } else {
                GenomeLayout::new(
                    (0..=60).map(|id| (id, if id == 5 { 100_000 } else { 1_000_000 })),
                )
            };
            let taxonomy = taxonomy();
            let lineages = Lineages::new(&taxonomy);
            let kept_lineages = self
                .kept
                .iter()
                .flat_map(|&taxid| lineages.ancestors(taxid))
                .collect();
            let level = Level {
                data: &data,
                tests: &tests,
                layout: &layout,
                below_species: (&below, policy(0.80)),
                not_kept: (&not_kept, policy(0.95)),
                em: EmSettings {
                    penalty: 3.0,
                    max_iterations: 1000,
                },
                keep_shares: true,
                spill_bounds: &self.spill_bounds,
                kept_lineages: &kept_lineages,
            };
            f(&level, &lineages)
        }

        /// The level's rows and candidates ([`place`]).
        fn place(self) -> HigherLevels {
            self.with_level(place)
        }
    }

    /// Marker genome 60 of species 1001 (genus 100): 40 genes of 1,000 bases, reference ids 1 to 40.
    fn marker_model() -> MarkerModel {
        MarkerModel::from_gene_lengths(
            &[(60, &[1_000; 40])],
            FragmentGeometry::new(FragmentLayout::Reads, 100, 100, 50, 0.6),
        )
    }

    /// A read of 100 bases of species 1001 at `start` of gene `gene` of marker genome 60.
    fn marker_read(gene: u32, start: u32, identity: f32) -> Vec<EvidenceAlignment> {
        vec![EvidenceAlignment {
            reference_id: gene,
            asm_len: 40_000.0,
            span: (start, start + 100),
            fixed_chunk: (start, start + 100),
            flex_chunk: (start, start + 100),
            marker_gene_len: 1_000,
            ..row(1001, 60, identity)
        }]
    }

    /// `per_gene` reads of species 1001 on each of the first `genes` genes of marker genome 60.
    fn marker_reads(genes: u32, per_gene: u32) -> Vec<Vec<EvidenceAlignment>> {
        (1..=genes)
            .flat_map(|gene| (0..per_gene).map(move |i| marker_read(gene, 50 + i * 150, 0.99)))
            .collect()
    }

    #[test]
    fn a_row_on_marker_genes_has_the_depth_and_whole_genome_scale_of_a_species_on_them() {
        // 72 reads of 100 bases on genome 60, whose 40 genes of 1,000 bases offer 40 x (1,000 - 2 x 60 + 101)
        // placements to a read that needs 60 of its bases inside a gene.
        let placements = 40.0 * (1_000.0 - 2.0 * 60.0 + 101.0);
        let found = Setup::markers(marker_reads(24, 3))
            .with_model(marker_model().with_declared(HashMap::from([(60, 2_000_000)])))
            .place();
        let row = &found.rows[0];
        assert!((row.depth - 72.0 * 100.0 / placements).abs() < 1e-12);
        assert_eq!(&row.measured.tied[..], [60]);
        // In the unclassified estimate each read stands for the genome's placements over those of its genes.
        let scale = (2_000_000.0 - 120.0 + 101.0) / placements;
        assert!((row.measured.whole_genome_scale.unwrap() - scale).abs() < 1e-9);
        assert_eq!(
            row.measured.unclassified_scale(),
            Some(row.measured.whole_genome_scale)
        );
        // Without a declared genome size there is no scale, which the estimate cannot do without.
        let found = Setup::markers(marker_reads(24, 3)).place();
        assert_eq!(found.rows[0].measured.unclassified_scale(), Some(None));
    }

    #[test]
    fn kept_units_on_marker_genes_bound_the_rows_of_the_taxa_above_them() {
        let taxonomy = taxonomy();
        let lineages = Lineages::new(&taxonomy);
        // Species 1001 (genus 100) on marker genes with 400 fragments, each standing for 20 whole-genome
        // fragments; species 1011 (genus 101) on a genome reference leaves no spill.
        let beneath = spill_bounds(
            [
                (1001, Model::Markers, 400.0, Some(20.0)),
                (1011, Model::Genome, 1_000.0, None),
            ],
            &lineages,
        );
        let share = MARKER_ROWS.spill_share;
        assert_eq!(GENOME_ROWS.spill_share, 0.0);
        let expected = SpillBound {
            marker_fragments: share * 400.0,
            whole_genome: share * 8_000.0,
        };
        for taxon in [100, 40, 30, 20, 10, 2] {
            assert_eq!(beneath[&taxon], expected, "{taxon}");
        }
        assert!(!beneath.contains_key(&101) && !beneath.contains_key(&1001));
        // A row on marker genes compares with their fragments, a row on a genome reference with their whole-genome
        // equivalents.
        assert_eq!(expected.of_row(&MARKER_ROWS), share * 400.0);
        assert_eq!(expected.of_row(&GENOME_ROWS), share * 8_000.0);
    }

    #[test]
    fn a_genus_row_beside_kept_marker_units_needs_more_than_their_spill() {
        // 72 reads over 24 genes of genus 100: a row alone, but not beside kept units spilling 100 fragments.
        let bound = |marker_fragments| {
            HashMap::from([(
                100,
                SpillBound {
                    marker_fragments,
                    whole_genome: 50.0 * marker_fragments,
                },
            )])
        };
        let found = Setup::markers(marker_reads(24, 3))
            .beside(bound(100.0))
            .place();
        // The genus fails; its reads move up to the family, which has no kept units beneath here.
        assert_eq!(rows(&found), [(40, Rank::Family, 72.0)]);
        let candidate = &found.genera[0];
        assert_eq!(candidate.spill, Some(100.0));
        assert_eq!(
            candidate.failures,
            [Failure::Spill {
                fragments: 72,
                bound: 100.0
            }]
        );
        assert_eq!(
            candidate.failures[0].to_string(),
            "spill of kept units beneath: 72 reads < 100.0"
        );
        let found = Setup::markers(marker_reads(24, 3))
            .beside(bound(72.0))
            .place();
        assert_eq!(rows(&found), [(100, Rank::Genus, 72.0)]);
    }

    #[test]
    fn reads_on_marker_genes_make_a_genus_row_from_ten_genes_hit() {
        // 72 reads over 24 of the 40 genes: far fewer than 200 reads, but 24 genes hit, evenly.
        let found = Setup::markers(marker_reads(24, 3)).place();
        assert_eq!(rows(&found), [(100, Rank::Genus, 72.0)]);
        let candidate = &found.genera[0];
        assert_eq!(candidate.measured.model, Model::Markers);
        assert_eq!(candidate.measured.coverage.marker_genes_hit, Some(24));
        assert!(candidate.measured.coverage.coebr >= MARKER_ROWS.genus_min_chunk_ratio);
        // Reads on 6 genes: too few genes for a candidate at the genus or above it; they stay unexplained.
        let found = Setup::markers(marker_reads(6, 12)).place();
        assert!(found.rows.is_empty() && found.genera.is_empty() && found.taxa.is_empty());
        assert_eq!(found.unexplained, 72);
        // 400 reads piled on 12 genes: enough genes, but their chunk ratio fails; the family above fails it too.
        let found = Setup::markers(marker_reads(12, 34)).place();
        assert!(found.rows.is_empty());
        assert!(matches!(
            found.genera[0].failures[..],
            [Failure::ChunkRatio { ratio, bound }] if ratio < bound
        ));
        assert!(matches!(
            found.taxa[0].failures[..],
            [Failure::ChunkRatio { .. }]
        ));
    }

    #[test]
    fn a_fragment_counts_on_every_further_marker_gene_it_covers() {
        // Four reads on genes 1-4 of marker genome 60, each also covering two further genes: 12 genes hit.
        let interval = |gene: u32| PresenceInterval {
            reference_id: gene,
            span: (100, 200),
            mate_span: (0, 0),
            fixed_chunk: (100, 200),
            flex_chunk: (100, 200),
        };
        let placed = (0..4u32)
            .map(|i| Placed {
                read: i as usize,
                kind: Kind::NotKept,
                ties: 0,
                identity: 0.99,
                bases: 100.0,
                read_len: 100,
                placements: i..i + 1,
            })
            .collect::<Vec<_>>();
        // The placements with the further genes, then without.
        let placements = |further: u32| {
            (0..4u32)
                .map(|i| Placement {
                    assembly: 60,
                    interval: interval(i + 1),
                    gene_hits: further * i..further * (i + 1),
                })
                .collect::<Vec<_>>()
        };
        let (with_further, alone) = (placements(2), placements(0));
        let gene_hits = (5..=12).map(interval).collect::<Vec<_>>();
        let genomes = HashMap::from([(
            60,
            GenomeOf {
                length: 40_000.0,
                taxid: 1001,
            },
        )]);
        Setup::markers(Vec::new()).with_level(|level, lineages| {
            let placing = Placing {
                level,
                lineages,
                placed: &placed,
                placements: &with_further,
                gene_hits: &gene_hits,
                sets: &[],
                genera: &[],
                genomes: &genomes,
                fewest_fragments: 1,
                destination: Vec::new(),
                pending: HashMap::new(),
                unexplained: 0,
            };
            let measured = placing.measure(&[0, 1, 2, 3]).expect("12 genes hit");
            assert_eq!(measured.coverage.marker_genes_hit, Some(12));
            assert_eq!(measured.fragments, 4);
            // Without the further genes the four reads hit 4 genes, too few to be judged.
            let placing = Placing {
                placements: &alone,
                ..placing
            };
            assert!(placing.measure(&[0, 1, 2, 3]).is_none());
        });
    }

    /// Each row's taxid, rank and reads (to six decimals).
    fn rows(found: &HigherLevels) -> Vec<(u32, Rank, f64)> {
        found
            .rows
            .iter()
            .map(|row| (row.taxid, row.rank, (row.reads * 1e6).round() / 1e6))
            .collect()
    }

    #[test]
    fn a_tie_set_holds_the_taxa_within_the_margin_of_the_best() {
        let alignments = read(&[(1001, 1, 0.99), (1011, 11, 0.99), (1021, 21, 0.97)], 100);
        let mut scratch = CandidateScratch::default();
        let candidates = scratch.build(&alignments, policy(0.95));
        let mode = policy(0.95).mode;
        let (found, best) = ranked(candidates, mode).unwrap();
        // Species 1021 has two more errors: not tied; the best is the first tied species by taxid.
        assert_eq!(
            found.iter().map(|c| c.0).collect::<Vec<_>>(),
            [1001, 1011, 1021]
        );
        assert!((found[0].1 - 1.0).abs() < 1e-9 && found[0].1 == found[1].1);
        assert!((found[2].1 - 3.0).abs() < 1e-9);
        assert_eq!(tie_set(&found), [1001, 1011]);
        assert_eq!(best.taxid, 1001);
        assert!(ranked(&[], mode).is_none());
    }

    #[test]
    fn a_lineage_gives_the_taxa_at_each_rank_above_species() {
        let taxonomy = taxonomy();
        let lineages = Lineages::new(&taxonomy);
        assert_eq!(lineages.at_rank(1001, Rank::Genus), Some(100));
        assert_eq!(lineages.at_rank(100, Rank::Genus), Some(100));
        assert_eq!(lineages.at_rank(1001, Rank::Family), Some(40));
        assert_eq!(lineages.at_rank(5000, Rank::Genus), None);
        assert_eq!(lineages.ancestors(1001)[..3], [1001, 100, 40]);
    }

    #[test]
    fn a_tie_set_in_one_genus_is_unique_to_it() {
        let taxonomy = taxonomy();
        let lineages = Lineages::new(&taxonomy);
        let one = genera_of(&[1001, 1002], &lineages);
        assert_eq!((one.genera, one.unique), (vec![100], Some(100)));
        let two = genera_of(&[1001, 1011], &lineages);
        assert_eq!((two.genera, two.unique), (vec![100, 101], None));
        // A taxon without a genus keeps the set from lying in one genus.
        let partly = genera_of(&[1001, 5000], &lineages);
        assert_eq!((partly.genera, partly.unique), (vec![100], None));
    }

    /// Evidence measured on genome 7 of `model`, with `fragments` fragments there, `genes` marker genes hit, chunk
    /// ratio `coebr` and window spread `spread`.
    fn measured(
        model: Model,
        fragments: usize,
        genes: Option<usize>,
        coebr: f64,
        spread: Option<f64>,
    ) -> Measured {
        Measured {
            model,
            fragments,
            coverage: EvidenceCoverage {
                coebr,
                marker_genes_hit: genes,
                ..EvidenceCoverage::default()
            },
            spread,
            blocks: (model == Model::Genome).then_some(1.0),
            tied: Arc::from([7]),
            whole_genome_scale: None,
        }
    }

    #[test]
    fn each_evidence_model_judges_candidates_by_its_own_amount() {
        // Genome references: 200 unique reads make a genus candidate, 199 do not.
        let on_genome = |reads_n| {
            Setup::genomes(Vec::new(), reads(&[(1001, 1, 0.99)], reads_n, true))
                .place()
                .genera
                .len()
        };
        assert_eq!((on_genome(199), on_genome(200)), (0, 1));
        // Marker genes: 10 genes hit make a genus candidate, 9 do not, however many reads.
        let on_markers = |genes| Setup::markers(marker_reads(genes, 30)).place().genera.len();
        assert_eq!((on_markers(9), on_markers(10)), (0, 1));
    }

    #[test]
    fn genus_tests_take_their_bounds_from_the_evidence_model() {
        let marker = measured(Model::Markers, 40, Some(12), 0.35, None);
        assert_eq!(
            genus_failures(0.95, 0.9, &marker),
            [Failure::ChunkRatio {
                ratio: 0.35,
                bound: MARKER_ROWS.genus_min_chunk_ratio
            }]
        );
        let even = measured(Model::Markers, 40, Some(12), 0.9, None);
        assert_eq!(
            genus_failures(0.85, 0.9, &even),
            [Failure::Identity {
                identity: 0.85,
                floor: 0.9
            }]
        );
        assert!(genus_failures(0.95, 0.9, &even).is_empty());
        // A chunk ratio that cannot be measured fails.
        let unmeasured = measured(Model::Genome, 300, None, f64::NAN, Some(1.0));
        assert!(matches!(
            genus_failures(0.95, 0.9, &unmeasured)[..],
            [Failure::ChunkRatio { .. }]
        ));
    }

    #[test]
    fn rows_above_genus_spread_over_windows_on_genomes_and_over_genes_on_marker_genomes() {
        // A genome: the window spread and the block ratio decide; the spread
        // fails also when too few reads measure it.
        let genome = measured(Model::Genome, 300, None, 1.0, Some(0.4));
        assert_eq!(
            taxon_failures(&genome),
            [Failure::Windows {
                spread: Some(0.4),
                bound: 0.5
            }]
        );
        let unmeasured = measured(Model::Genome, 300, None, 1.0, None);
        assert_eq!(
            taxon_failures(&unmeasured)[0].to_string(),
            "window spread: too few reads to measure"
        );
        // Reads reaching enough windows must also reach enough blocks; a block
        // ratio not measured fails.
        let piled = Measured {
            blocks: Some(0.2),
            ..measured(Model::Genome, 300, None, 1.0, Some(0.9))
        };
        assert_eq!(
            taxon_failures(&piled),
            [Failure::Blocks {
                ratio: 0.2,
                bound: 0.3
            }]
        );
        assert_eq!(
            taxon_failures(&piled)[0].to_string(),
            "block ratio: 0.2000 < 0.3"
        );
        let even = measured(Model::Genome, 300, None, 1.0, Some(0.9));
        assert!(taxon_failures(&even).is_empty());
        assert_eq!(
            taxon_evidence(&even),
            "window spread 0.9000 >= 0.5, block ratio 1.0000 >= 0.3"
        );
        let blocks_unmeasured = Measured {
            blocks: None,
            ..even
        };
        assert!(matches!(
            taxon_failures(&blocks_unmeasured)[..],
            [Failure::Blocks { ratio, .. }] if ratio.is_nan()
        ));
        // A marker genome: the chunk ratio over its genes decides; windows play no part.
        let marker = measured(Model::Markers, 30, Some(15), 0.8, None);
        assert!(taxon_failures(&marker).is_empty());
        assert_eq!(
            taxon_evidence(&marker),
            "15 genes hit, chunk ratio 0.8000 >= 0.4"
        );
        let clumped = measured(Model::Markers, 30, Some(10), 0.3, Some(0.9));
        assert_eq!(
            taxon_failures(&clumped)[0].to_string(),
            "chunk ratio: 0.3000 < 0.4"
        );
    }

    #[test]
    fn a_genus_row_needs_enough_unique_reads_identity_and_an_even_chunk_ratio() {
        // 250 reads of a species not kept, unique to genus 100 and spread along its genome.
        let found = Setup::genomes(Vec::new(), reads(&[(1001, 1, 0.99)], 250, true)).place();
        assert_eq!(rows(&found), [(100, Rank::Genus, 250.0)]);
        let candidate = &found.genera[0];
        assert_eq!(
            (candidate.kind, candidate.unique, candidate.tied),
            (Kind::NotKept, 250, 0)
        );
        assert!(candidate.shown && candidate.failures.is_empty());
        assert!((candidate.identity - 0.99).abs() < 1e-6);
        assert!(
            (candidate.identity_floor - (0.95 - GENOME_ROWS.genus_identity_margin)).abs() < 1e-12
        );
        assert_eq!(candidate.measured.model, Model::Genome);
        // Depth: first-read bases over the genome's length.
        assert!((found.rows[0].depth - 250.0 * 100.0 / 1_000_000.0).abs() < 1e-12);
        // Fewer than 200 unique reads: no candidate; the reads go to the family, too few for a row there too.
        let found = Setup::genomes(Vec::new(), reads(&[(1001, 1, 0.99)], 199, true)).place();
        assert!(found.rows.is_empty() && found.genera.is_empty());
        assert_eq!(found.unexplained, 199);
        // Reads in one place: the chunk ratio fails, and the family's window spread and block ratio too.
        let found = Setup::genomes(Vec::new(), reads(&[(1001, 1, 0.99)], 250, false)).place();
        assert!(found.rows.is_empty());
        assert!(
            matches!(found.genera[0].failures[..], [Failure::ChunkRatio { ratio, bound }] if ratio < bound && bound == 0.4)
        );
        assert_eq!(found.taxa[0].taxid, 40);
        assert_eq!(found.taxa[0].from_genera, 250);
        // Reads without a species-level match below the genus row's mean identity test (0.95 - 0.09): their family takes them.
        let found = Setup::genomes(reads(&[(1001, 1, 0.85)], 250, true), Vec::new()).place();
        assert!(matches!(
            found.genera[0].failures[..],
            [Failure::Identity { identity, .. }] if (identity - 0.85).abs() < 1e-6
        ));
        assert_eq!(rows(&found), [(40, Rank::Family, 250.0)]);
        assert_eq!(found.end_of_genus(100).map(|row| row.taxid), Some(40));
    }

    #[test]
    fn a_genus_row_holds_the_unique_reads_of_both_kinds() {
        // Genus 100: 250 even reads of species not kept, and 250 without a species match below the genus
        // identity. The first give the genus its row; the second fail on their own but join it.
        let found = Setup::genomes(
            reads(&[(1001, 1, 0.85)], 250, true),
            reads(&[(1001, 1, 0.99)], 250, true),
        )
        .place();
        assert_eq!(rows(&found), [(100, Rank::Genus, 500.0)]);
        assert_eq!(found.rows[0].unique, [250, 250]);
        let kinds = found
            .genera
            .iter()
            .map(|c| (c.kind, c.failures.is_empty(), c.shown))
            .collect::<Vec<_>>();
        assert_eq!(
            kinds,
            [
                (Kind::BelowSpecies, false, false),
                (Kind::NotKept, true, true)
            ]
        );
        // Unique reads of a kind too few to judge join the row as well.
        let found = Setup::genomes(
            reads(&[(1001, 1, 0.85)], 50, true),
            reads(&[(1001, 1, 0.99)], 250, true),
        )
        .place();
        assert_eq!(rows(&found), [(100, Rank::Genus, 300.0)]);
        assert_eq!(found.rows[0].unique, [50, 250]);
        assert_eq!(found.genera.len(), 1);
    }

    /// The shares of the placed fragments that more than one genus takes.
    fn split(found: &HigherLevels) -> Vec<&Vec<(u32, f64)>> {
        found
            .shares
            .iter()
            .map(|s| &s.1)
            .filter(|s| s.len() > 1)
            .collect()
    }

    #[test]
    fn reads_tied_across_genera_are_shared_by_the_em_among_the_genera_with_a_row() {
        let tied = reads(&[(1001, 1, 0.99), (1011, 11, 0.99)], 10, true);
        // Genus 100 with 300 unique reads, genus 101 with 200: the EM shares the tied reads 3:2.
        let mut not_kept = reads(&[(1001, 1, 0.99)], 300, true);
        not_kept.extend(reads(&[(1011, 11, 0.99)], 200, true));
        not_kept.extend(tied.clone());
        let found = Setup::genomes(Vec::new(), not_kept).place();
        let reads_of = |found: &HigherLevels| {
            found
                .rows
                .iter()
                .map(|row| (row.taxid, row.reads))
                .collect::<Vec<_>>()
        };
        let rows_found = reads_of(&found);
        assert_eq!((rows_found[0].0, rows_found[1].0), (100, 101));
        assert!((rows_found[0].1 - 306.0).abs() < 1e-3 && (rows_found[1].1 - 204.0).abs() < 1e-3);
        let shared = split(&found);
        assert_eq!(shared.len(), 10);
        assert_eq!((shared[0][0].0, shared[0][1].0), (100, 101));
        assert!((shared[0][0].1 - 0.6).abs() < 1e-4);
        assert_eq!(found.genera[0].tied, 10);
        // Only genus 100 has a row: it takes the tied reads whole.
        let mut not_kept = reads(&[(1001, 1, 0.99)], 300, true);
        not_kept.extend(reads(&[(1011, 11, 0.99)], 150, true));
        not_kept.extend(tied.clone());
        let found = Setup::genomes(Vec::new(), not_kept).place();
        assert_eq!(rows(&found)[0], (100, Rank::Genus, 310.0));
        // A genus with a row that matches worse than the tie set takes a share by its likelihood; a tie set
        // without a genus with a row goes above genus even when a worse match has one.
        let mut not_kept = reads(&[(1001, 1, 0.99)], 300, true);
        not_kept.extend(reads(&[(1021, 21, 0.99)], 300, true));
        not_kept.extend(reads(
            &[(1001, 1, 0.99), (1011, 11, 0.99), (1021, 21, 0.98)],
            10,
            true,
        ));
        not_kept.extend(reads(
            &[(1011, 11, 0.99), (1031, 31, 0.99), (1021, 21, 0.98)],
            5,
            true,
        ));
        let found = Setup::genomes(Vec::new(), not_kept).place();
        let shared = split(&found);
        assert_eq!(shared.len(), 10);
        assert_eq!((shared[0][0].0, shared[0][1].0), (100, 102));
        assert!(shared[0][1].1 > 0.0 && shared[0][1].1 < 0.1);
        assert_eq!(found.unexplained, 5);
        // A genus row takes the tied reads of either kind: the tied reads without a species-level match go to
        // genus 100, whose row comes from reads of species not kept; genus 101's 150 unique reads are too few for
        // a row there or above.
        let mut below = reads(&[(1011, 11, 0.85)], 150, true);
        below.extend(reads(&[(1001, 1, 0.85), (1011, 11, 0.85)], 60, true));
        let found = Setup::genomes(below, reads(&[(1001, 1, 0.99)], 300, true)).place();
        assert_eq!(rows(&found), [(100, Rank::Genus, 360.0)]);
        assert_eq!(found.unexplained, 150);
        assert!(found.taxa.is_empty());
        // Tied reads without a genus row in their tie set go above genus, with the genera they list.
        let mut below = reads(&[(1011, 11, 0.85)], 150, true);
        below.extend(reads(&[(1001, 1, 0.85), (1011, 11, 0.85)], 60, true));
        let found = Setup::genomes(below, Vec::new()).place();
        assert_eq!(rows(&found), [(40, Rank::Family, 210.0)]);
        assert_eq!((found.taxa[0].tied, found.taxa[0].from_genera), (60, 150));
        assert_eq!(found.taxa[0].tied_genera, [100, 101]);
    }

    #[test]
    fn the_shares_of_the_placed_reads_sum_to_each_row() {
        let mut not_kept = reads(&[(1001, 1, 0.99)], 300, true);
        not_kept.extend(reads(&[(1011, 11, 0.99)], 200, true));
        not_kept.extend(reads(&[(1001, 1, 0.99), (1011, 11, 0.99)], 30, true));
        not_kept.extend(reads(&[(1021, 21, 0.99), (1031, 31, 0.99)], 250, true));
        let found = Setup::genomes(reads(&[(1001, 1, 0.85)], 220, true), not_kept).place();
        assert_eq!(found.rows.len(), 3);
        for row in &found.rows {
            let sum = found
                .shares
                .iter()
                .flat_map(|s| &s.1)
                .filter(|share| share.0 == row.taxid)
                .map(|share| share.1)
                .sum::<f64>();
            assert!((sum - row.reads).abs() < 1e-9, "{}", row.taxid);
        }
    }

    #[test]
    fn other_reads_go_to_the_lowest_common_ancestor_of_their_matches() {
        let found_at = |on: &[(u32, u32, f32)]| {
            let found = Setup::genomes(Vec::new(), reads(on, 250, true)).place();
            (rows(&found), found.unexplained)
        };
        // Genera of one family, of one order, of one class.
        assert_eq!(
            found_at(&[(1001, 1, 0.99), (1011, 11, 0.99)]),
            (vec![(40, Rank::Family, 250.0)], 0)
        );
        assert_eq!(
            found_at(&[(1001, 1, 0.99), (1021, 21, 0.99)]),
            (vec![(30, Rank::Order, 250.0)], 0)
        );
        assert_eq!(
            found_at(&[(1001, 1, 0.99), (1031, 31, 0.99)]),
            (vec![(20, Rank::Class, 250.0)], 0)
        );
        // Taxa of two domains: none below the root.
        assert_eq!(
            found_at(&[(1001, 1, 0.99), (5000, 50, 0.99)]),
            (Vec::new(), 250)
        );
    }

    #[test]
    fn reads_of_a_taxon_without_a_row_move_up_rank_by_rank() {
        // Clustered reads tied across genera 100 and 101: family 40 fails its window spread and its block ratio,
        // and so does every rank above it; the reads stay unexplained above the domain.
        let found = Setup::genomes(
            Vec::new(),
            reads(&[(1001, 1, 0.99), (1011, 11, 0.99)], 250, false),
        )
        .place();
        assert!(found.rows.is_empty());
        let path = found
            .taxa
            .iter()
            .map(|taxon| (taxon.taxid, taxon.rank, taxon.fragments(), taxon.from_below))
            .collect::<Vec<_>>();
        assert_eq!(
            path,
            [
                (40, Rank::Family, 250, 0),
                (30, Rank::Order, 250, 250),
                (20, Rank::Class, 250, 250),
                (10, Rank::Phylum, 250, 250),
                (2, Rank::Domain, 250, 250),
            ]
        );
        assert!(matches!(
            found.taxa[0].failures[..],
            [
                Failure::Windows { spread: Some(spread), bound: spread_bound },
                Failure::Blocks { ratio, bound: block_bound },
            ] if spread < spread_bound && spread_bound == 0.5 && ratio < block_bound && block_bound == 0.3
        ));
        assert_eq!(found.unexplained, 250);
        assert!(found.end_of(40).is_none());
        // 150 tied reads at family 40 and 100 at family 41 are too few for either; together they make the
        // order's row, spread along the genome.
        let mut not_kept = reads(&[(1001, 1, 0.99), (1011, 11, 0.99)], 150, true);
        not_kept.extend(reads(&[(1021, 21, 0.99), (1022, 22, 0.99)], 100, true));
        let found = Setup::genomes(Vec::new(), not_kept).place();
        // Species 1022 is not in the taxonomy: the second set's ancestor is the root, so its reads stay
        // unexplained; family 40's reads move up alone and are too few.
        assert!(found.rows.is_empty());
        assert_eq!(found.unexplained, 250);
        let mut not_kept = reads(&[(1001, 1, 0.99), (1011, 11, 0.99)], 150, true);
        not_kept.extend(reads(&[(1021, 21, 0.99), (1001, 1, 0.99)], 100, true));
        let found = Setup::genomes(Vec::new(), not_kept).place();
        assert_eq!(rows(&found), [(30, Rank::Order, 250.0)]);
        assert_eq!(found.end_of(40).map(|row| row.taxid), Some(30));
    }

    #[test]
    fn a_row_s_depth_is_its_reads_over_the_genome_they_fit_best() {
        let depth = |found: &HigherLevels| found.rows[0].depth;
        // Genus 100: 150 reads on genome 1 (1 Mb) and 100 on genome 5 (100 kb). All 250 count over genome 1,
        // which holds most of them.
        let mut not_kept = reads(&[(1001, 1, 0.99)], 150, true);
        not_kept.extend((0..100).map(|i| read_small(&[(1002, 5, 0.99)], i * 990)));
        let found = Setup::genomes(Vec::new(), not_kept).place();
        assert_eq!(rows(&found), [(100, Rank::Genus, 250.0)]);
        assert_eq!(found.rows[0].measured.genome(), 1);
        // The unclassified estimate counts the reads of a row on a genome reference as they are.
        assert_eq!(found.rows[0].measured.unclassified_scale(), None);
        assert!((depth(&found) - 250.0 * 100.0 / 1e6).abs() < 1e-12);
        // Reads tied across genera 100 and 101, 125 on genomes 5 (100 kb) and 11 (1 Mb) and 125 on genomes 6 and 12
        // (1 Mb): family 40 is measured on genome 5 and its depth is the mean of the depths over the four genomes.
        let mut across = (0..125)
            .map(|i| read_small(&[(1001, 5, 0.99), (1011, 11, 0.99)], i * 790))
            .collect::<Vec<_>>();
        across.extend(reads(&[(1001, 6, 0.99), (1011, 12, 0.99)], 125, true));
        let found = Setup::genomes(Vec::new(), across).place();
        assert_eq!(rows(&found), [(40, Rank::Family, 250.0)]);
        assert_eq!(found.rows[0].measured.genome(), 5);
        assert!((depth(&found) - 250.0 * 100.0 * (1.0 / 1e5 + 3.0 / 1e6) / 4.0).abs() < 1e-12);
    }

    #[test]
    fn a_read_counts_on_every_genome_it_fits_equally_well() {
        // 150 reads fit genomes 1 and 11 equally well and 100 more fit genomes 3 and 11: genome 11 holds all 250 and
        // is the evidence genome of family 40, whether its species has the higher taxid or the lower.
        for (others, species) in [(1001, 1011), (1011, 1001)] {
            let mut across = reads(&[(others, 1, 0.99), (species, 11, 0.99)], 150, true);
            across.extend(reads(&[(others, 3, 0.99), (species, 11, 0.99)], 100, true));
            let found = Setup::genomes(Vec::new(), across).place();
            assert_eq!(rows(&found), [(40, Rank::Family, 250.0)]);
            let measured = &found.rows[0].measured;
            assert_eq!((&measured.tied[..], measured.fragments), (&[11][..], 250));
        }
        // A read with one more error on a genome does not count there.
        let worse = reads(&[(1001, 1, 0.98), (1011, 11, 0.99)], 250, true);
        let found = Setup::genomes(Vec::new(), worse).place();
        assert!(found
            .taxa
            .iter()
            .all(|taxon| taxon.measured.tied[..] == [11]));
    }

    #[test]
    fn a_match_below_species_to_selected_regions_places_no_read() {
        // Reads without a species-level match on genome 1 (genus 100) make a row, but not when regions selected for
        // its species represent it.
        let below = || reads(&[(1001, 1, 0.85)], 250, true);
        let found = Setup::genomes(below(), Vec::new()).place();
        assert_eq!(rows(&found), [(40, Rank::Family, 250.0)]);
        let found = Setup::genomes(below(), Vec::new()).on_regions(&[1]).place();
        assert!(found.rows.is_empty() && found.genera.is_empty() && found.taxa.is_empty());
        assert_eq!((found.fragments, found.unexplained), ([250, 0], 250));
        assert_eq!(found.on_regions, 250);
        assert!(found.shares.is_empty());
        // Reads of species not kept, which match a species, are placed as on any genome.
        let not_kept = reads(&[(1001, 1, 0.99)], 250, true);
        let found = Setup::genomes(Vec::new(), not_kept)
            .on_regions(&[1])
            .place();
        assert_eq!(rows(&found), [(100, Rank::Genus, 250.0)]);
        assert_eq!((found.unexplained, found.on_regions), (0, 0));
    }

    #[test]
    fn a_read_tied_with_selected_regions_goes_to_its_other_matches() {
        // Tied between genome 1 (genus 100) on regions and genome 11 (genus 101): unique to genus 101.
        let tied = reads(&[(1001, 1, 0.90), (1011, 11, 0.90)], 250, true);
        let found = Setup::genomes(tied.clone(), Vec::new()).place();
        assert_eq!(rows(&found), [(40, Rank::Family, 250.0)]);
        let found = Setup::genomes(tied, Vec::new()).on_regions(&[1]).place();
        assert_eq!(rows(&found), [(101, Rank::Genus, 250.0)]);
        assert_eq!(found.rows[0].measured.tied[..], [11]);
        // A worse match elsewhere, even within the tie margin, does not stand in for the best on regions.
        for worse in [0.897, 0.88] {
            let reads = reads(&[(1001, 1, 0.90), (1011, 11, worse)], 250, true);
            let found = Setup::genomes(reads, Vec::new()).on_regions(&[1]).place();
            assert!(found.rows.is_empty());
            assert_eq!(found.on_regions, 250);
        }
        // Species 1001 has genome 1 on regions and genome 2: it stays in the tie set of a read best on genome 11
        // only with a match to genome 2 within the tie margin.
        for (on_genome_2, row) in [
            (0.897, (40, Rank::Family, 250.0)),
            (0.88, (101, Rank::Genus, 250.0)),
        ] {
            let on = [(1001, 1, 0.90), (1001, 2, on_genome_2), (1011, 11, 0.90)];
            let found = Setup::genomes(reads(&on, 250, true), Vec::new())
                .on_regions(&[1])
                .place();
            assert_eq!(rows(&found), [row], "{on_genome_2}");
        }
    }

    #[test]
    fn a_read_tied_across_genera_takes_no_share_of_a_genus_it_meets_on_selected_regions() {
        // Genera 100 and 102 have rows. Reads without a species-level match tied between genera 101 and 102 also
        // match genome 1 of genus 100 a little worse.
        let mut not_kept = reads(&[(1001, 1, 0.99)], 300, true);
        not_kept.extend(reads(&[(1021, 21, 0.99)], 300, true));
        let on = [(1011, 11, 0.90), (1021, 21, 0.90), (1001, 1, 0.89)];
        let genera_of = |regions: &[u32]| {
            let found = Setup::genomes(reads(&on, 10, true), not_kept.clone())
                .on_regions(regions)
                .place();
            assert_eq!(found.unexplained, 0);
            let tied = found.shares.iter().find(|(read, _)| *read == 0).unwrap();
            tied.1.iter().map(|share| share.0).collect::<Vec<_>>()
        };
        assert_eq!(genera_of(&[]), [100, 102]);
        assert_eq!(genera_of(&[1]), [102]);
    }

    #[test]
    fn of_equal_genomes_the_one_with_the_nearest_kept_relative_is_the_evidence() {
        // 250 reads fit genome 1 (species 1001, genus 100) and genome 11 (species 1011, genus 101) equally well.
        let evidence = |kept: &[u32]| {
            let across = reads(&[(1001, 1, 0.99), (1011, 11, 0.99)], 250, true);
            let found = Setup::genomes(Vec::new(), across).with_kept(kept).place();
            assert_eq!(rows(&found), [(40, Rank::Family, 250.0)]);
            found.rows[0].measured.tied.to_vec()
        };
        // Without a kept relative, or with one as near to both, the first genome of the database.
        assert_eq!(evidence(&[]), [1, 11]);
        assert_eq!(evidence(&[1021]), [1, 11]);
        // Species 1011 itself kept, or a unit labelled at its genus.
        assert_eq!(evidence(&[1011]), [11, 1]);
        assert_eq!(evidence(&[101]), [11, 1]);
        // A species of genus 100 beside one of another family: genome 1.
        assert_eq!(evidence(&[1002, 1021]), [1, 11]);
        // The species itself is nearer than a species of the genus.
        assert_eq!(evidence(&[1002, 1011]), [11, 1]);
    }
}
