//! Genomes within each kept species.
//!
//! The fragments that the species-level EM gives to a species are shared
//! among the species' genomes by the same match-quality EM. The genome with the
//! largest share is the species' best-fit genome, and the mean identity of the
//! species' fragments to it estimates how close the sample's strain is to it.
//! At the genome level (`--strain`) genomes are also reported on their own:
//! the best-fit genome as the species' first strain, and up to two further
//! strains, each the genome that the fragments telling it apart from the
//! strains before it show ([`members_explained_by_genomes`]). A genome
//! represented by marker genes never is: its genes are conserved and too short
//! to tell strains apart. A genome reported on its own counts each of its
//! fragments by the species' share of the fragment in the species-level EM
//! times the genome EM's posterior, so that a fragment counts once within its
//! species' rows; the species' reads that its genomes do not hold go to them
//! in proportion to their reads, and the species then has no row of its own.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use rayon::prelude::*;

use super::sites::SiteData;
use super::{
    add_placement, candidate_errors, fold_candidate_of, fold_candidates, longest_alignment,
    placement_identity, tie_margin, tied_errors, with_errors, CoverageTests, EmSettings, Fragment,
    GenomeEvidence, LONG_TIE_SHARE, MIN_JUDGED_SPECIES,
};
use crate::profiler::community::MappingData;
use crate::profiler::evidence::{
    EvidenceCoverage, EvidenceMode, EvidencePolicy, TerminalCandidate,
};
use crate::profiler::likelihood_em::{self, ReadGroups};
use crate::profiler::ProfileRank;

/// Genome candidates of a long fragment whose errors exceed the best by less
/// than this share of the fragment's longest placement count as tied; short
/// fragments tie as species candidates do ([`tie_margin`]).
const GENOME_LONG_TIE_SHARE: f64 = 0.001;
/// A fragment matches a genome at strain-level identity when it aligns to the
/// genome at an identity of at least the sample's identity to its own genomes
/// less this margin: a strain within 99.5 % ANI of the genome, for every read
/// technology.
const STRAIN_MARGIN: f64 = 0.005;
/// Fewest fragments a species' mean identity is taken over for it to set the
/// reference identity ([`GenomeResult::reference_identity`]).
const REFERENCE_FRAGMENTS: f64 = 1000.0;

/// One fragment of a species: its read, mapped bases for depth, the
/// species' share of it in the species-level EM, and per genome of the
/// species `(assembly, errors, identity)`.
struct GenomeFragment {
    read: usize,
    bases: f64,
    share: f64,
    genomes: Vec<(u32, f64, f64)>,
}

/// A genome reported on its own, with its reads and their bases: each
/// fragment counted by the species' share of it times the genome EM's
/// posterior.
pub(super) struct StrainGenome {
    pub(super) assembly_id: u32,
    pub(super) reads: f64,
    pub(super) bases: f64,
    pub(super) mean_identity: f64,
    pub(super) coverage: EvidenceCoverage,
    pub(super) asm_len: f64,
}

/// What the genome level finds for one species.
pub(super) struct SpeciesGenomes {
    pub(super) best_fit: u32,
    /// Mean identity to the best-fit genome of the fragments whose best species
    /// match is this species, at any identity the mapper reports.
    pub(super) mean_identity: f64,
    pub(super) strains: Vec<StrainGenome>,
    /// With [`GenomeLevel::keep_shares`], each fragment's shares of the
    /// genomes reported on their own.
    pub(super) shares: StrainShares,
}

/// The fragments that the genome EM over the genomes reported on their own
/// shares among them: each fragment's read and read group, and each group's
/// posteriors over those genomes.
#[derive(Default)]
pub(super) struct StrainShares {
    pub(super) members: Vec<(usize, usize)>,
    pub(super) posteriors: Vec<Vec<(u32, f64)>>,
}

/// One genome's genome-level tests, for the decisions table.
pub(super) struct StrainDiagnostic {
    pub(super) taxid: u32,
    pub(super) assembly_id: u32,
    pub(super) best_fit: bool,
    pub(super) em_share: f64,
    pub(super) resolved: u64,
    pub(super) gated: u64,
    pub(super) coverage: Option<EvidenceCoverage>,
    /// A genome left with its species below [`SEPARABLE_MIN_SHARE`] of its reads, with its
    /// share of the species' reads and its depth.
    pub(super) below_floor: Option<(f64, f64)>,
}

/// The genome level of a sample.
pub(super) struct GenomeResult {
    pub(super) species: HashMap<u32, SpeciesGenomes>,
    /// Identity of reads to the genome they come from, measured on the
    /// species: the fragment-weighted median of their mean identity to their
    /// best-fit genome (`SpeciesGenomes::mean_identity`).
    pub(super) baseline_identity: f64,
    /// Identity of reads to their own genome, which a species' estimated ANI
    /// is measured from: the larger of one minus the sample's error rate and
    /// the highest mean identity of a species measured on at least
    /// [`REFERENCE_FRAGMENTS`] fragments. The first falls short when reads of
    /// strains rank among the best-matching ones, the second when no species
    /// of the sample has its own genome in the database.
    pub(super) reference_identity: f64,
    pub(super) diagnostics: Vec<StrainDiagnostic>,
    /// Per genome with a row, one less the distance that the row was decided on.
    pub(super) explained_ani: HashMap<u32, f64>,
    /// The first strain of each species that has one: its best-fit genome.
    pub(super) first_strains: HashSet<u32>,
}

/// One species' genome EM.
struct SpeciesShare {
    taxid: u32,
    members: Vec<GenomeFragment>,
    em: likelihood_em::EmResult,
    best_fit: u32,
}

/// Settings shared by every species.
pub(super) struct GenomeLevel {
    pub(super) policy: EvidencePolicy,
    /// The sample's error rate for identities: one minus it is the least
    /// reference identity, and the baseline identity when no species is
    /// measured.
    pub(super) error_rate: f64,
    pub(super) em: EmSettings,
    /// Report genomes on their own (`--strain`).
    pub(super) report_strains: bool,
    /// Keep each fragment's shares of the genomes reported on their own, for
    /// the per-read classifications.
    pub(super) keep_shares: bool,
    pub(super) chunk_cutoff: f64,
    /// The reads' bases for the same-base test of a further strain (short reads).
    pub(super) sites: Option<Arc<SiteData>>,
    /// Report strains beyond each species' first ([`members_explained_by_genomes`]). Not on
    /// long reads with more than about seven errors in 100 bases: a minor strain's few
    /// differences (one in 1,000 bases between strains 99.9% apart) cannot then be told from
    /// sequencing errors.
    pub(super) further_strains: bool,
}

impl GenomeLevel {
    /// The coverage tests that measure a genome reported on its own, corrected
    /// for `multiple_tests` genomes. Its coverage is reported, not tested.
    pub(super) fn tests(&self, multiple_tests: usize) -> CoverageTests {
        CoverageTests {
            multiple_tests,
            chunk_cutoff: self.chunk_cutoff,
            // No breadth-ratio bounds: a genome's coverage is not tested.
            ratio_bounds: (0.0, 0.0),
            // Marker genomes are never reported on their own.
            markers: None,
            min_marker_genes: 0,
            // Only the species tests keep a species at low abundance.
            low_abundance: false,
            gc: None,
        }
    }
}

/// For each species of `species_of` (each fragment's species and its share of
/// the fragment), share its fragments among its genomes; then measure the
/// sample's baseline identity on the species (not on the units labelled above
/// species, `labels`) and, with `report_strains`, find the genomes reported
/// on their own.
pub(super) fn resolve(
    data: &MappingData,
    fragments: &[Fragment],
    species_of: &[Option<(u32, f64)>],
    labels: &HashMap<u32, ProfileRank>,
    level: &GenomeLevel,
) -> GenomeResult {
    let shares = genome_fragments(
        data,
        fragments,
        species_of,
        level.policy,
        level.report_strains,
    )
    .into_iter()
    .collect::<Vec<_>>()
    .into_par_iter()
    .map(|(taxid, members)| {
        let mut groups = ReadGroups::default();
        let mut candidates = Vec::new();
        for m in &members {
            candidates.clear();
            candidates.extend(m.genomes.iter().map(|g| (g.0, g.1)));
            groups.add(&mut candidates);
        }
        let em = level.em.run(&groups);
        let em_best = em
            .weight
            .iter()
            .max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(a.0)))
            .map(|(&assembly, _)| assembly)
            .expect("a species has at least one genome");
        SpeciesShare {
            taxid,
            members,
            em,
            best_fit: em_best,
        }
    })
    .collect::<Vec<_>>();
    let best_fit = shares.iter().map(|s| (s.taxid, s.best_fit)).collect();
    let identity = identity_to_best_fit(data, &best_fit, level.policy);
    let baseline_identity = weighted_median(
        identity
            .iter()
            .filter(|(taxid, _)| !labels.contains_key(taxid))
            .map(|(_, &value)| value),
    )
    .unwrap_or(1.0 - level.error_rate);
    let reference_identity = identity
        .iter()
        .filter(|(taxid, m)| !labels.contains_key(taxid) && m.1 >= REFERENCE_FRAGMENTS)
        .map(|(_, m)| m.0)
        .fold(1.0 - level.error_rate, f64::max);
    let strain_identity = baseline_identity - STRAIN_MARGIN;
    // Species are independent; their results are taken in their order.
    let found = shares
        .into_par_iter()
        .map(|share| {
            let mut diagnostics = Vec::new();
            let (strains, shares, explained_ani, first) = if level.report_strains {
                strain_genomes(data, &share, strain_identity, level, &mut diagnostics)
            } else {
                (Vec::new(), StrainShares::default(), HashMap::new(), None)
            };
            let genomes = SpeciesGenomes {
                best_fit: share.best_fit,
                mean_identity: identity.get(&share.taxid).map_or(f64::NAN, |m| m.0),
                strains,
                shares,
            };
            (share.taxid, genomes, diagnostics, explained_ani, first)
        })
        .collect::<Vec<_>>();
    let mut species = HashMap::new();
    let mut diagnostics = Vec::new();
    let mut explained_ani = HashMap::new();
    let mut first_strains = HashSet::new();
    for (taxid, genomes, rows, ani, first) in found {
        species.insert(taxid, genomes);
        diagnostics.extend(rows);
        explained_ani.extend(ani);
        first_strains.extend(first);
    }
    GenomeResult {
        species,
        baseline_identity,
        reference_identity,
        diagnostics,
        explained_ani,
        first_strains,
    }
}

/// Median of `(value, weight)` pairs (one per species) with finite values
/// and positive weight; `None` for fewer than [`MIN_JUDGED_SPECIES`].
fn weighted_median(values: impl Iterator<Item = (f64, f64)>) -> Option<f64> {
    let mut values = values
        .filter(|v| v.0.is_finite() && v.1 > 0.0)
        .collect::<Vec<_>>();
    if values.len() < MIN_JUDGED_SPECIES {
        return None;
    }
    values.sort_by(|a, b| a.0.total_cmp(&b.0));
    let half = values.iter().map(|v| v.1).sum::<f64>() / 2.0;
    let mut seen = 0.0;
    values.iter().find_map(|&(value, weight)| {
        seen += weight;
        (seen >= half).then_some(value)
    })
}

/// Per species, its fragments with their errors and identity on each of its
/// genomes; genome candidates within the tie margin get the best errors.
fn genome_fragments(
    data: &MappingData,
    fragments: &[Fragment],
    species_of: &[Option<(u32, f64)>],
    policy: EvidencePolicy,
    leveled: bool,
) -> HashMap<u32, Vec<GenomeFragment>> {
    let resolved = fragments
        .iter()
        .zip(species_of)
        .filter_map(|(fragment, species)| species.map(|(taxid, share)| (fragment, taxid, share)))
        .collect::<Vec<_>>();
    let mut out: HashMap<u32, Vec<GenomeFragment>> = HashMap::new();
    fold_candidate_of(
        data,
        policy,
        &resolved,
        (|r| r.0.read, |r| r.1),
        |_, candidate| Some(candidate_genomes(candidate?, policy, leveled)),
        |&(fragment, taxid, share), genomes| {
            if let Some(genomes) = genomes {
                out.entry(taxid).or_default().push(GenomeFragment {
                    read: fragment.read,
                    bases: fragment.bases,
                    share,
                    genomes,
                });
            }
        },
    );
    out
}

/// A species candidate's genomes with errors and identity; genomes within
/// the tie margin of the best get the best errors. With `leveled` (the genome
/// level), the mapper scores a long read alike on genomes that are identical
/// along it ([`metam::mapper::MapParams::level_long_reads`]), so one edit more
/// is a real difference, as on short reads.
fn candidate_genomes(
    candidate: &TerminalCandidate,
    policy: EvidencePolicy,
    leveled: bool,
) -> Vec<(u32, f64, f64)> {
    let longest = longest_alignment(candidate.placements.iter());
    let mut genomes = candidate
        .placements
        .iter()
        .map(|p| {
            (
                p.assembly_id,
                candidate_errors(p, longest),
                placement_identity(p),
            )
        })
        .collect::<Vec<_>>();
    let fewest = genomes.iter().map(|g| g.1).fold(f64::INFINITY, f64::min);
    let margin = if policy.mode == EvidenceMode::Long && leveled {
        tie_margin(EvidenceMode::Single, longest, GENOME_LONG_TIE_SHARE)
    } else {
        tie_margin(policy.mode, longest, GENOME_LONG_TIE_SHARE)
    };
    for genome in &mut genomes {
        genome.1 = tied_errors(genome.1, fewest, margin);
    }
    genomes
}

/// Per species with a best-fit genome in `best_fit`, the mean identity to
/// that genome and the number of fragments behind it. A fragment counts when
/// the species is its best species match at any identity the mapper reports
/// (fewest errors, within the species-level tie margin) and it aligns to the
/// best-fit genome. With the species identity cutoff off, the mean of a
/// distant strain is not cut off from below; fragments that match another
/// species better stay out.
fn identity_to_best_fit(
    data: &MappingData,
    best_fit: &HashMap<u32, u32>,
    policy: EvidencePolicy,
) -> HashMap<u32, (f64, f64)> {
    let ungated = EvidencePolicy {
        identity: 0.0,
        ..policy
    };
    // Only reads that align to a best-fit genome can add an identity.
    let genomes: HashSet<u32> = best_fit.values().copied().collect();
    let reads = (0..data.read_alignments.len())
        .into_par_iter()
        .filter(|&read| {
            data.read_alignments[read]
                .alignments
                .iter()
                .any(|a| genomes.contains(&a.assembly_id))
        })
        .collect::<Vec<_>>();
    let mut sums: HashMap<u32, (f64, f64)> = HashMap::new();
    fold_candidates(
        data,
        ungated,
        &reads,
        |&read| read,
        |_, candidates| best_fit_identities(candidates, best_fit, policy.mode),
        |_, identities| {
            for (taxid, identity) in identities {
                let entry = sums.entry(taxid).or_insert((0.0, 0.0));
                entry.0 += identity;
                entry.1 += 1.0;
            }
        },
    );
    sums.into_iter()
        .map(|(taxid, (sum, count))| (taxid, (sum / count, count)))
        .collect()
}

/// A fragment's identity to the best-fit genome of each unit in `best_fit`
/// that is its best match among its candidate units (fewest errors, within
/// the species-level tie margin), in candidate order.
fn best_fit_identities(
    candidates: &[TerminalCandidate],
    best_fit: &HashMap<u32, u32>,
    mode: EvidenceMode,
) -> Vec<(u32, f64)> {
    let species = with_errors(candidates);
    // The best is the first candidate with the fewest errors, in candidate
    // order; its aligned bases set the tie margin of long reads.
    let Some(&(fewest, best)) = species.iter().min_by(|a, b| a.0.total_cmp(&b.0)) else {
        return Vec::new();
    };
    let margin = tie_margin(mode, f64::from(best.best.both_mapped), LONG_TIE_SHARE);
    species
        .iter()
        .filter(|&&(errors, _)| errors - fewest < margin)
        .filter_map(|&(_, candidate)| {
            let placement = candidate.placement_on(*best_fit.get(&candidate.taxid)?)?;
            Some((candidate.taxid, placement_identity(placement)))
        })
        .collect()
}

/// Genomes of one species reported on their own ([`members_explained_by_genomes`]), with
/// their coverage from the fragments they explain at strain-level identity (reported, not
/// tested), and a second genome EM over them for their reads and depth, with each
/// fragment's shares of them when [`GenomeLevel::keep_shares`].
fn strain_genomes(
    data: &MappingData,
    share: &SpeciesShare,
    strain_identity: f64,
    level: &GenomeLevel,
    diagnostics: &mut Vec<StrainDiagnostic>,
) -> (
    Vec<StrainGenome>,
    StrainShares,
    HashMap<u32, f64>,
    Option<u32>,
) {
    let resolved = members_explained_by_genomes(
        data,
        level.policy,
        share,
        strain_identity,
        level.sites.as_deref(),
        level.further_strains,
    );
    // The rows' coverage is reported, not tested: a further strain's strain-level fragments
    // are mostly those of the strains before it, wherever the genomes are alike.
    let evidence = strain_level_evidence(data, share.taxid, &resolved.strain_level, level);
    push_genome_diagnostics(share, &resolved.counts, &evidence, diagnostics);
    let kept = evidence
        .into_iter()
        .map(|(assembly, genome)| {
            let coverage = genome.coverage.expect("measured above");
            (assembly, (coverage, genome.assembly.asm_len))
        })
        .collect();
    let (strains, shares, below) =
        genomes_within_ani(&share.members, kept, strain_identity, level, &resolved.ani);
    for (assembly, of_reads, depth) in below {
        if let Some(diagnostic) = diagnostics
            .iter_mut()
            .rev()
            .find(|d| d.taxid == share.taxid && d.assembly_id == assembly)
        {
            diagnostic.below_floor = Some((of_reads, depth));
        }
    }
    (strains, shares, resolved.ani, resolved.first)
}

/// Differences per base up to which a set of genomes counts as the sample's own strains:
/// four in 100 kb. An indexed strain itself leaves fragments to other genomes, through
/// sequencing errors and the mapper's limits, and more of long reads than of short ones; the
/// share of fragments that this distance leaves unexplained grows with their length as well.
const EXACT_DISTANCE: f64 = 4e-5;

/// A further genome is one of the sample's strains only if it explains more than this
/// share of the fragments that the genomes before it leave unexplained. A second strain
/// explains nearly all of them; what errors or an unindexed strain leave unexplained is
/// spread over many genomes, none of which explains much of it.
const EXPLAINS_THE_REST: f64 = 0.5;

/// Most genomes of one species that are reported as the sample's own strains.
const EXACT_GENOMES: usize = 3;

/// Fewest overlapping fragments that decide whether two genomes' reads lie at the same places.
const SAME_PLACE_PARTNERS: usize = 10;

/// A further strain is confirmed when the fragments that overlap its own fit the strains
/// before it at least this often, relative to how often fragments do so everywhere.
const SAME_PLACE_SHARE: f64 = 0.5;

/// Most fragments of the further strain whose surroundings are examined.
const SAME_PLACE_ANCHORS: usize = 20_000;

/// What lies around the fragments that fit a further genome better than the genomes before it.
#[derive(Clone, Copy)]
struct SamePlace {
    /// Reads that overlap them by half or more and fit one side better.
    partners: usize,
    /// Share of the partners that fit the genomes before it better.
    mixed: f64,
    /// Share of all fragments that fit one side better which fit the genomes before it better.
    everywhere: f64,
}

impl SamePlace {
    fn confirms(&self) -> bool {
        self.partners >= SAME_PLACE_PARTNERS && self.mixed >= SAME_PLACE_SHARE * self.everywhere
    }
}

/// Whether the reads that fit `candidate` better and the reads that fit the genomes of `set`
/// better lie at the same places: the test of [`separable_genome`] for a further strain where
/// the same-base test does not decide.
///
/// Counts of fragments cannot tell two strains from one strain that is not in the database
/// and resembles one genome here and another there: both leave fragments that fit the
/// first genome better and fragments that fit the second better. Places can. Where two
/// genomes differ, a sample that holds both holds reads of both, so the fragments that fit
/// one better and those that fit the other better overlap, in the proportion in which they
/// occur everywhere. One strain has a single sequence at each place, so every fragment
/// over it fits the same genome better.
///
/// Places are taken on the first genome of `set`, from the alignments already in memory.
fn seen_at_the_same_places(
    data: &MappingData,
    policy: EvidencePolicy,
    share: &SpeciesShare,
    set: &[u32],
    candidate: u32,
) -> SamePlace {
    let on = set[0];
    // 1: fits the candidate better; -1: fits a genome of the set better. A genome that the
    // fragment does not list fits it worse than one that it lists.
    let items = share
        .members
        .iter()
        .filter_map(|member| {
            let (mut of_set, mut of_candidate, mut placed) = (f64::INFINITY, f64::INFINITY, false);
            for g in &member.genomes {
                placed |= g.0 == on;
                if g.0 == candidate {
                    of_candidate = g.1;
                } else if set.contains(&g.0) {
                    of_set = of_set.min(g.1);
                }
            }
            let side = if of_candidate < of_set {
                1i8
            } else if of_set < of_candidate {
                -1i8
            } else {
                0i8
            };
            (placed && side != 0).then_some((member.read, side))
        })
        .collect::<Vec<(usize, i8)>>();
    let fit_set = items.iter().filter(|item| item.1 < 0).count();
    let everywhere = fit_set as f64 / items.len().max(1) as f64;
    let taxid = share.taxid;
    // Reference, start, end, side, read.
    let mut spans: Vec<(u32, u32, u32, i8, usize)> = Vec::new();
    fold_candidate_of(
        data,
        policy,
        &items,
        (|item| item.0, |_| taxid),
        |_, candidate| {
            candidate.and_then(|candidate| {
                candidate
                    .placements
                    .iter()
                    .find(|p| p.assembly_id == on)
                    .map(|p| (p.reference_id, p.span, p.mate_span))
            })
        },
        |item, place| {
            if let Some((reference, span, mate_span)) = place {
                for (start, end) in [span, mate_span] {
                    if end > start {
                        spans.push((reference, start, end, item.1, item.0));
                    }
                }
            }
        },
    );
    spans.sort_unstable();
    let longest = spans.iter().map(|s| s.2 - s.1).max().unwrap_or(0);
    let stride = spans
        .iter()
        .filter(|s| s.3 > 0)
        .count()
        .div_ceil(SAME_PLACE_ANCHORS)
        .max(1);
    let (mut seen, mut with_set, mut with_candidate) = (0usize, 0usize, 0usize);
    for (i, a) in spans.iter().enumerate() {
        if a.3 <= 0 {
            continue;
        }
        seen += 1;
        if (seen - 1) % stride != 0 {
            continue;
        }
        let mut count = |b: &(u32, u32, u32, i8, usize)| {
            let overlap = a.2.min(b.2).saturating_sub(a.1.max(b.1));
            if b.4 != a.4 && overlap > 0 && 2 * overlap >= (a.2 - a.1).min(b.2 - b.1) {
                if b.3 < 0 {
                    with_set += 1;
                } else {
                    with_candidate += 1;
                }
            }
        };
        spans[i + 1..]
            .iter()
            .take_while(|b| b.0 == a.0 && b.1 < a.2)
            .for_each(&mut count);
        spans[..i]
            .iter()
            .rev()
            .take_while(|b| b.0 == a.0 && b.1 + longest > a.1)
            .for_each(&mut count);
    }
    let partners = with_set + with_candidate;
    SamePlace {
        partners,
        mixed: with_set as f64 / partners.max(1) as f64,
        everywhere,
    }
}

/// Errors by which a further genome must fit a fragment better than every genome before it
/// for the fragment to count for it. A sequencing error turns a fragment towards another
/// genome only where it makes that genome's base, about one error in three at a place where
/// the genomes differ; two such errors in one fragment almost never happen.
const SEPARABLE_MARGIN: f64 = 2.0;

/// Least share of its species' reads that a genome needs for a row of its own; below it its
/// reads stay with the species. Reads of other samples of the same sequencing run (index
/// hopping, barcode bleed) put a few hundredths of a percent of a sample's reads into a
/// species' genomes, in proportion to the sample's reads rather than to depth.
pub(super) const SEPARABLE_MIN_SHARE: f64 = 0.001;

/// Fewest fragments, each counted by its species' share of it, that a further strain needs.
const SEPARABLE_FRAGMENTS: f64 = 20.0;
/// Bases of the first genome per window in which the fragments are placed.
const SEPARABLE_WINDOW: u32 = 10_000;
/// Share of the expected windows that a further strain's fragments must reach.
const SEPARABLE_SPREAD: f64 = 0.5;

/// The genome that the sample holds as a further strain beside the genomes of `set`, judged
/// only by the fragments that tell it from them.
///
/// Coverage cannot decide a further strain: the fragments that match it at strain-level
/// identity are mostly those of the strains before it, wherever the genomes are alike, so
/// their coverage follows where the genomes are alike, not where the further strain is, and a
/// minor strain fails the evenness test. Nor can the fragments that the strains before it
/// leave unexplained: a minor strain leaves no more of them than sequencing errors could.
///
/// Here a fragment counts for a genome outside the set when that genome fits it best and has
/// at least [`SEPARABLE_MARGIN`] fewer errors on it than the genomes of the set (a fragment
/// that no genome of the set lists lies outside their shared sequence and is not counted).
/// The genome with the most such fragments is the candidate. Where the species' reads' bases
/// were counted, the first further strain is decided by the same-base test of the candidate
/// against the first genome ([`SiteData::test`]). Otherwise the candidate is a further strain
/// when
/// - it has at least [`SEPARABLE_FRAGMENTS`] of them, and more than [`EXPLAINS_THE_REST`] of
///   all fragments that some genome outside the set fits that much better;
/// - they lie where the fragments that fit the set better by the margin lie, as two strains
///   that differ along the whole genome leave them: placed on the first genome in windows of
///   [`SEPARABLE_WINDOW`] bases, they reach at least [`SEPARABLE_SPREAD`] of the windows they
///   would reach if they fell into each window in proportion to the set's fragments there.
///   Fragments of a repeat or of one recombined segment that fit another genome better pile
///   up in a few windows;
/// - and they are seen at the same places as the set's ([`seen_at_the_same_places`]).
fn separable_genome(
    data: &MappingData,
    policy: EvidencePolicy,
    share: &SpeciesShare,
    set: &[u32],
    fewest: &[f64],
    is_marker: &dyn Fn(u32) -> bool,
    sites: Option<&SiteData>,
) -> Option<u32> {
    let members = &share.members;
    let of_set = members
        .iter()
        .map(|member| {
            member
                .genomes
                .iter()
                .filter(|g| set.contains(&g.0))
                .map(|g| g.1)
                .fold(f64::INFINITY, f64::min)
        })
        .collect::<Vec<_>>();
    let mut gain: HashMap<u32, f64> = HashMap::new();
    let mut total = 0.0;
    for ((member, &of_set), &fewest) in members.iter().zip(&of_set).zip(fewest) {
        if !of_set.is_finite() {
            continue;
        }
        let mut counted = false;
        for g in member.genomes.iter().filter(|g| {
            g.1 <= fewest
                && of_set - g.1 >= SEPARABLE_MARGIN
                && !set.contains(&g.0)
                && !is_marker(g.0)
        }) {
            *gain.entry(g.0).or_insert(0.0) += member.share;
            counted = true;
        }
        if counted {
            total += member.share;
        }
    }
    let (candidate, gained) = gain
        .into_iter()
        .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)))?;
    let on = set[0];
    let taxid = share.taxid;
    let name = |genome: u32| data.assembly_names.get(genome as usize).map(|name| &**name);
    let site = sites
        .filter(|_| set.len() == 1)
        .and_then(|sites| sites.test(taxid, name(on)?, name(candidate)?));
    if let Some(site) = site {
        return site.further().then_some(candidate);
    }
    if !(gained >= SEPARABLE_FRAGMENTS && gained > EXPLAINS_THE_REST * total) {
        return None;
    }
    // The fragments placed on the first genome that fit the candidate or the set better by
    // the margin, per window of the first genome: (fit the set better, fit the candidate
    // better).
    let items = members
        .iter()
        .zip(&of_set)
        .filter_map(|(member, &of_set)| {
            let of_candidate = member.genomes.iter().find(|g| g.0 == candidate)?.1;
            if !of_set.is_finite() || !member.genomes.iter().any(|g| g.0 == on) {
                return None;
            }
            if of_set - of_candidate >= SEPARABLE_MARGIN {
                Some((member.read, true))
            } else if of_candidate - of_set >= SEPARABLE_MARGIN {
                Some((member.read, false))
            } else {
                None
            }
        })
        .collect::<Vec<(usize, bool)>>();
    let mut windows: HashMap<(u32, u32), (u32, u32)> = HashMap::new();
    fold_candidate_of(
        data,
        policy,
        &items,
        (|item| item.0, |_| taxid),
        |_, built| {
            built.and_then(|built| {
                built
                    .placements
                    .iter()
                    .find(|p| p.assembly_id == on)
                    .map(|p| (p.reference_id, p.span.0))
            })
        },
        |item, place| {
            if let Some((reference, start)) = place {
                let cell = windows
                    .entry((reference, start / SEPARABLE_WINDOW))
                    .or_insert((0, 0));
                if item.1 {
                    cell.1 += 1;
                } else {
                    cell.0 += 1;
                }
            }
        },
    );
    let of_the_set: u32 = windows.values().map(|w| w.0).sum();
    let placed: u32 = windows.values().map(|w| w.1).sum();
    let expected: f64 = windows
        .values()
        .filter(|w| w.0 > 0)
        .map(|w| 1.0 - (-f64::from(placed) * f64::from(w.0) / f64::from(of_the_set)).exp())
        .sum();
    let reached = windows.values().filter(|w| w.0 > 0 && w.1 > 0).count();
    let spread = if expected > 0.0 {
        reached as f64 / expected
    } else {
        0.0
    };
    (spread >= SEPARABLE_SPREAD
        && seen_at_the_same_places(data, policy, share, set, candidate).confirms())
    .then_some(candidate)
}

/// The genomes of a species that get a row, each with the distance its row is decided on.
///
/// A fragment is explained by a genome that has the fewest errors on it, alone or tied: two
/// strains that are both present tie on most fragments. Distances are measured on all the
/// species' fragments, not on those that resolve to a genome: those are by construction the
/// ones it fits best, so they say little about how far the sample is from it.
///
/// The best-fit genome comes first, and then, while fragments are left unexplained, the
/// genome that explains most of them, if it explains more than [`EXPLAINS_THE_REST`] of
/// them. If these genomes (at most [`EXACT_GENOMES`]) leave no more fragments unexplained
/// than differences of [`EXACT_DISTANCE`] per base would, they are the sample's own strains,
/// and the first strain's distance from the sample is measured on all of them: the errors
/// they have beyond the fewest any genome has, per base of the fragments that list one of
/// them. Otherwise the sample holds a strain that is not in the database, and the best-fit
/// genome stands for it, at its own distance measured the same way. Sequencing errors count
/// against every genome alike and cancel.
///
/// Only the first strain, the best-fit genome, is taken from these genomes; further strains
/// are the genomes that the fragments telling them apart from the strains before them show
/// ([`separable_genome`]), none without [`GenomeLevel::further_strains`]. Each row is
/// decided by its measured distance, not by the coverage tests.
fn members_explained_by_genomes(
    data: &MappingData,
    policy: EvidencePolicy,
    share: &SpeciesShare,
    strain_identity: f64,
    sites: Option<&SiteData>,
    further_strains: bool,
) -> ResolvedMembers {
    let none = || ResolvedMembers {
        ani: HashMap::new(),
        counts: HashMap::new(),
        strain_level: Vec::new(),
        first: None,
    };
    let is_marker = |assembly: u32| {
        data.marker_model
            .as_deref()
            .is_some_and(|model| model.is_marker_genome(assembly))
    };
    if is_marker(share.best_fit) {
        return none();
    }
    let members = &share.members;
    let fewest = members
        .iter()
        .map(|m| m.genomes.iter().map(|g| g.1).fold(f64::INFINITY, f64::min))
        .collect::<Vec<_>>();
    let total: f64 = members.iter().map(|m| m.share).sum();
    if total <= 0.0 {
        return none();
    }
    let mean_bases = members.iter().map(|m| m.share * m.bases).sum::<f64>() / total;
    let allowed = total * (1.0 - (-mean_bases * EXACT_DISTANCE).exp());
    let mut explained = vec![false; members.len()];
    let mut unexplained = total;
    let mut set = Vec::new();
    let mut next = Some(share.best_fit);
    while let Some(genome) = next.take() {
        set.push(genome);
        for (i, member) in members.iter().enumerate() {
            if !explained[i]
                && member
                    .genomes
                    .iter()
                    .any(|g| g.0 == genome && g.1 <= fewest[i])
            {
                explained[i] = true;
                unexplained -= member.share;
            }
        }
        if set.len() == EXACT_GENOMES || unexplained <= allowed {
            break;
        }
        let mut gain: HashMap<u32, f64> = HashMap::new();
        for (i, member) in members.iter().enumerate() {
            if !explained[i] {
                for g in member.genomes.iter().filter(|g| g.1 <= fewest[i]) {
                    *gain.entry(g.0).or_insert(0.0) += member.share;
                }
            }
        }
        let best = gain
            .into_iter()
            .filter(|(assembly, _)| !is_marker(*assembly))
            .max_by(|a, b| a.1.total_cmp(&b.1).then(b.0.cmp(&a.0)));
        if let Some((assembly, gained)) = best {
            if gained > EXPLAINS_THE_REST * unexplained {
                next = Some(assembly);
            }
        }
    }
    // The path ends at the first step within the tolerance: these genomes are the sample's
    // own strains if that step is.
    let exact = unexplained <= allowed;
    // The errors that the genomes of a set have on the fragments that list one of them,
    // beyond the fewest any genome has there, and the bases of those fragments.
    let excess_of = |set: &[u32]| {
        let (mut excess, mut bases) = (0.0, 0.0);
        for (member, fewest) in members.iter().zip(&fewest) {
            let of_set = member
                .genomes
                .iter()
                .filter(|g| set.contains(&g.0))
                .map(|g| g.1)
                .fold(f64::INFINITY, f64::min);
            if of_set.is_finite() {
                excess += member.share * (of_set - fewest).max(0.0);
                bases += member.share * member.bases;
            }
        }
        (excess, bases)
    };
    // The distance of the set from the sample: the differences per base that would leave
    // as many fragments unexplained.
    let mut set_ani =
        1.0 + (1.0 - (unexplained / total).clamp(0.0, 0.999_999)).ln() / mean_bases.max(1.0);
    if exact {
        // The differences per base that are there, as for a near relative below. (One
        // difference on every unexplained fragment gives the same figure as above; a strain
        // that is not indexed and still within the tolerance has more.)
        let (excess, bases) = excess_of(&set);
        if bases > 0.0 {
            set_ani = 1.0 - excess / bases;
        }
    }
    if !exact {
        // Not the sample's own strains: the best-fit genome stands for the sample's strain.
        let (excess, bases) = excess_of(&[share.best_fit]);
        set.clear();
        if bases > 0.0 {
            set.push(share.best_fit);
            set_ani = 1.0 - excess / bases;
        }
    }
    // After the first strain, the genomes that the fragments telling them apart show to be
    // further strains; none on long reads with many errors
    // ([`GenomeLevel::further_strains`]).
    set.truncate(1);
    while further_strains && !set.is_empty() && set.len() < EXACT_GENOMES {
        let Some(genome) = separable_genome(data, policy, share, &set, &fewest, &is_marker, sites)
        else {
            break;
        };
        set.push(genome);
    }
    // Each further strain's distance from the sample's strain it stands for: the errors it has
    // beyond the fewest any genome has, per base, on the fragments it fits better than the
    // genomes before it and that one of them also aligns. Sequencing errors count against
    // every genome alike and cancel, so the measure holds whatever the reads' error rate (the
    // identity of its reads does not: a strain sequenced with more errors than the rest of the
    // sample reads as a relative). A fragment that no genome before it aligns may be the first
    // strain's own sequence that its genome lacks and the further genome has; its errors there
    // are the first strain's distance, not the further strain's.
    let mut separable_ani = HashMap::new();
    for (k, &genome) in set.iter().enumerate().skip(1) {
        let before = &set[..k];
        let (mut excess, mut bases) = (0.0, 0.0);
        for (member, &fewest) in members.iter().zip(&fewest) {
            let Some(own) = member.genomes.iter().find(|g| g.0 == genome).map(|g| g.1) else {
                continue;
            };
            let of_before = member
                .genomes
                .iter()
                .filter(|g| before.contains(&g.0))
                .map(|g| g.1)
                .fold(f64::INFINITY, f64::min);
            if own < of_before && of_before.is_finite() {
                excess += member.share * (own - fewest).max(0.0);
                bases += member.share * member.bases;
            }
        }
        if bases > 0.0 {
            separable_ani.insert(genome, 1.0 - excess / bases);
        }
    }
    let mut counts_of: HashMap<u32, (u64, u64)> = HashMap::new();
    let mut strain_level = Vec::new();
    for (member, fewest) in members.iter().zip(&fewest) {
        for g in member
            .genomes
            .iter()
            .filter(|g| set.contains(&g.0) && g.1 <= *fewest)
        {
            let counts = counts_of.entry(g.0).or_insert((0, 0));
            counts.0 += 1;
            if g.2 >= strain_identity {
                counts.1 += 1;
                strain_level.push((member.read, g.0));
            }
        }
    }
    ResolvedMembers {
        ani: set
            .iter()
            .map(|&assembly| {
                let ani = separable_ani.get(&assembly).copied().unwrap_or(set_ani);
                (assembly, ani)
            })
            .collect(),
        counts: counts_of,
        strain_level,
        first: set.first().copied(),
    }
}

/// The genomes of a species that get a row, with the fragments they explain.
struct ResolvedMembers {
    /// One less the distance each genome's row is decided on.
    ani: HashMap<u32, f64>,
    /// Per genome, their number and how many match it at strain-level identity.
    counts: HashMap<u32, (u64, u64)>,
    /// The strain-level fragments with their genome.
    strain_level: Vec<(usize, u32)>,
    /// The first strain, which the others are found from.
    first: Option<u32>,
}

/// Each genome's coverage from its strain-level fragments.
fn strain_level_evidence(
    data: &MappingData,
    taxid: u32,
    strain_level: &[(usize, u32)],
    level: &GenomeLevel,
) -> HashMap<u32, GenomeEvidence> {
    let mut evidence: HashMap<u32, GenomeEvidence> = HashMap::new();
    fold_candidate_of(
        data,
        level.policy,
        strain_level,
        (|r| r.0, |_| taxid),
        |&(_, assembly), candidate| candidate.and_then(|c| c.placement_on(assembly)).copied(),
        |_, placement| {
            if let Some(placement) = placement {
                add_placement(&mut evidence, taxid, &placement, true);
            }
        },
    );
    let tests = level.tests(evidence.len().max(1));
    for (&assembly, genome) in evidence.iter_mut() {
        genome.coverage = Some(tests.measure(assembly, &mut genome.assembly));
    }
    evidence
}

/// One decision row for each genome of the species with a row, and for its
/// best-fit genome, in assembly-id order.
fn push_genome_diagnostics(
    share: &SpeciesShare,
    resolved: &HashMap<u32, (u64, u64)>,
    evidence: &HashMap<u32, GenomeEvidence>,
    diagnostics: &mut Vec<StrainDiagnostic>,
) {
    let total_weight = share.em.total_weight().max(1e-12);
    let mut listed = resolved.keys().copied().collect::<Vec<_>>();
    if !resolved.contains_key(&share.best_fit) {
        listed.push(share.best_fit);
    }
    listed.sort_unstable();
    for assembly in listed {
        let (resolved, gated) = resolved.get(&assembly).copied().unwrap_or((0, 0));
        let coverage = evidence.get(&assembly).and_then(|genome| genome.coverage);
        diagnostics.push(StrainDiagnostic {
            taxid: share.taxid,
            assembly_id: assembly,
            best_fit: assembly == share.best_fit,
            em_share: share.em.weight.get(&assembly).copied().unwrap_or(0.0) / total_weight,
            resolved,
            gated,
            coverage,
            below_floor: None,
        });
    }
}

/// Second genome EM over the `kept` genomes, with the fragments that match at
/// least one of them at strain-level identity; the rest stay with the
/// species. A genome without a measured distance in `decided` is dropped, and
/// so is a genome below [`SEPARABLE_MIN_SHARE`] of the species' reads,
/// returned with its share and depth; the EM is then rerun over the rest.
fn genomes_within_ani(
    members: &[GenomeFragment],
    mut kept: HashMap<u32, (EvidenceCoverage, f64)>,
    strain_identity: f64,
    level: &GenomeLevel,
    decided: &HashMap<u32, f64>,
) -> (Vec<StrainGenome>, StrainShares, Vec<(u32, f64, f64)>) {
    let species_reads: f64 = members.iter().map(|member| member.share).sum();
    let mut below = Vec::new();
    loop {
        if kept.is_empty() {
            return (Vec::new(), StrainShares::default(), below);
        }
        let KeptShares {
            em,
            slots,
            reads,
            bases,
            identity,
        } = share_among_kept(members, &kept, strain_identity, level);
        let mean_identity = |assembly: &u32| {
            identity
                .get(assembly)
                .filter(|(_, weight)| *weight > 0.0)
                .map_or(f64::NAN, |(sum, weight)| sum / weight)
        };
        let failing = kept
            .keys()
            .filter(|assembly| decided.get(*assembly).is_none_or(|ani| ani.is_nan()))
            .copied()
            .collect::<Vec<_>>();
        if !failing.is_empty() {
            for assembly in failing {
                kept.remove(&assembly);
            }
            continue;
        }
        let thin = kept
            .iter()
            .filter_map(|(&assembly, &(_, asm_len))| {
                let of_reads =
                    reads.get(&assembly).copied().unwrap_or(0.0) / species_reads.max(1e-12);
                let depth = bases.get(&assembly).copied().unwrap_or(0.0) / asm_len.max(1.0);
                (of_reads < SEPARABLE_MIN_SHARE).then_some((assembly, of_reads, depth))
            })
            .collect::<Vec<_>>();
        if !thin.is_empty() {
            for &(assembly, _, _) in &thin {
                kept.remove(&assembly);
            }
            below.extend(thin);
            continue;
        }
        let mut strains = kept
            .iter()
            .map(|(&assembly_id, &(coverage, asm_len))| StrainGenome {
                assembly_id,
                reads: reads.get(&assembly_id).copied().unwrap_or(0.0),
                bases: bases.get(&assembly_id).copied().unwrap_or(0.0),
                mean_identity: mean_identity(&assembly_id),
                coverage,
                asm_len,
            })
            .collect::<Vec<_>>();
        strains.sort_by(|a, b| {
            b.reads
                .total_cmp(&a.reads)
                .then(a.assembly_id.cmp(&b.assembly_id))
        });
        let shares = if level.keep_shares {
            StrainShares {
                members: members
                    .iter()
                    .zip(slots)
                    .filter_map(|(member, slot)| slot.map(|group| (member.read, group)))
                    .collect(),
                posteriors: em.posteriors,
            }
        } else {
            StrainShares::default()
        };
        return (strains, shares, below);
    }
}

/// The genome EM over the kept genomes of a species, sharing each fragment
/// among the kept genomes it matches at strain-level identity (each member's
/// read group, if any), with each genome's reads and their bases (each
/// fragment counted by the species' share of it times its posterior) and the
/// posterior-weighted sum and weight of its fragments' identity to it.
struct KeptShares {
    em: likelihood_em::EmResult,
    slots: Vec<Option<usize>>,
    reads: HashMap<u32, f64>,
    bases: HashMap<u32, f64>,
    identity: HashMap<u32, (f64, f64)>,
}

fn share_among_kept(
    members: &[GenomeFragment],
    kept: &HashMap<u32, (EvidenceCoverage, f64)>,
    strain_identity: f64,
    level: &GenomeLevel,
) -> KeptShares {
    let mut groups = ReadGroups::default();
    let mut candidates = Vec::new();
    let slots = members
        .iter()
        .map(|member| {
            candidates.clear();
            candidates.extend(
                member
                    .genomes
                    .iter()
                    .filter(|g| kept.contains_key(&g.0) && g.2 >= strain_identity)
                    .map(|g| (g.0, g.1)),
            );
            groups.add(&mut candidates)
        })
        .collect::<Vec<_>>();
    let em = level.em.run(&groups);
    let mut reads: HashMap<u32, f64> = HashMap::new();
    let mut bases: HashMap<u32, f64> = HashMap::new();
    let mut identity: HashMap<u32, (f64, f64)> = HashMap::new();
    for (member, slot) in members.iter().zip(&slots) {
        let Some(slot) = *slot else {
            continue;
        };
        for &(assembly, posterior) in &em.posteriors[slot] {
            let count = member.share * posterior;
            *reads.entry(assembly).or_insert(0.0) += count;
            *bases.entry(assembly).or_insert(0.0) += member.bases * count;
            if let Some(g) = member.genomes.iter().find(|g| g.0 == assembly) {
                let entry = identity.entry(assembly).or_insert((0.0, 0.0));
                entry.0 += posterior * g.2;
                entry.1 += posterior;
            }
        }
    }
    KeptShares {
        em,
        slots,
        reads,
        bases,
        identity,
    }
}

#[cfg(test)]
mod tests {
    use super::super::test_fixtures::{data, row};
    use super::*;
    use crate::profiler::evidence::EvidenceAlignment;

    fn level() -> GenomeLevel {
        GenomeLevel {
            policy: EvidencePolicy {
                mode: EvidenceMode::Single,
                identity: 0.97,
                mapped_len: 50,
                fraction: 0.5,
            },
            error_rate: 0.003,
            em: EmSettings {
                penalty: likelihood_em::error_penalty(0.003),
                max_iterations: 200,
            },
            report_strains: false,
            keep_shares: false,
            chunk_cutoff: 0.5,
            sites: None,
            further_strains: true,
        }
    }

    /// Every read gets the species-level candidate of its first row's species,
    /// which the species-level EM gives it whole.
    fn fragments(data: &MappingData) -> (Vec<Fragment>, Vec<Option<(u32, f64)>>) {
        data.read_alignments
            .iter()
            .enumerate()
            .map(|(read, bundle)| {
                let taxid = bundle.alignments[0].profile_taxid;
                (
                    Fragment {
                        read,
                        candidates: vec![(taxid, 0.0)],
                        bases: 100.0,
                    },
                    Some((taxid, 1.0)),
                )
            })
            .unzip()
    }

    #[test]
    fn weighted_median_needs_three_values_and_follows_the_weights() {
        assert_eq!(
            weighted_median([(0.99, 1.0), (0.98, 1.0)].into_iter()),
            None
        );
        assert_eq!(
            weighted_median([(0.99, 1.0), (0.98, 1.0), (0.97, 1.0)].into_iter()),
            Some(0.98)
        );
        assert_eq!(
            weighted_median([(0.99, 10.0), (0.98, 1.0), (0.97, 1.0)].into_iter()),
            Some(0.99)
        );
        assert_eq!(
            weighted_median([(0.99, 1.0), (f64::NAN, 5.0), (0.97, 0.0), (0.95, 1.0)].into_iter()),
            None
        );
    }

    #[test]
    fn best_fit_is_the_genome_the_fragments_match_best() {
        // Species 1 has genomes 10, 11 and 12; its reads match genome 10 exactly and genome 11 with two errors;
        // genome 12 is matched by one read only.
        let mut reads = (0..6)
            .map(|_| vec![row(1, 10, 1.0), row(1, 11, 0.98)])
            .collect::<Vec<_>>();
        reads.push(vec![row(1, 12, 0.99)]);
        let data = data(reads);
        let (fragments, species_of) = fragments(&data);
        let result = resolve(&data, &fragments, &species_of, &HashMap::new(), &level());
        let species = &result.species[&1];
        assert_eq!(species.best_fit, 10);
        // Fragments whose best species is species 1 and that align to the best-fit genome: the six exact ones.
        assert!((species.mean_identity - 1.0).abs() < 1e-9);
        assert!(species.strains.is_empty());
    }

    #[test]
    fn reference_identity_is_the_best_well_measured_species_or_one_less_the_error_rate() {
        // Species 1 matches at 0.999 on 1,000 fragments, species 2 at 1 on 10 and species 3 at 0.99 on 1,000.
        let reads = |n: usize, taxid: u32, identity: f32| {
            (0..n).map(move |_| vec![row(taxid, taxid * 10, identity)])
        };
        let reference = |with_species_1: bool| {
            let mut all = reads(10, 2, 1.0)
                .chain(reads(1000, 3, 0.99))
                .collect::<Vec<_>>();
            if with_species_1 {
                all.extend(reads(1000, 1, 0.999));
            }
            let data = data(all);
            let (fragments, species_of) = fragments(&data);
            resolve(&data, &fragments, &species_of, &HashMap::new(), &level()).reference_identity
        };
        // Species 2 has too few fragments to count.
        assert!((reference(true) - 0.999).abs() < 1e-5);
        // Species 3 is below one less the error rate of 0.003.
        assert!((reference(false) - 0.997).abs() < 1e-9);
    }

    #[test]
    fn identity_counts_fragments_below_the_species_cutoff_whose_best_species_it_is() {
        let data = data(vec![
            // Above the species cutoff of 0.97.
            vec![row(1, 10, 0.99)],
            // Below it, with species 1 still the best match: counted.
            vec![row(1, 10, 0.95)],
            // Species 2 matches better: left out of species 1.
            vec![row(1, 10, 0.93), row(2, 20, 0.99)],
            // Species 1 only on another of its genomes: no identity to the best-fit genome.
            vec![row(1, 11, 0.99)],
        ]);
        let best_fit = HashMap::from([(1, 10), (2, 20)]);
        let identity = identity_to_best_fit(&data, &best_fit, level().policy);
        let (mean, count) = identity[&1];
        assert_eq!(count, 2.0);
        assert!((mean - 0.97).abs() < 1e-9, "{mean}");
        assert_eq!(identity[&2], (0.99, 1.0));
    }

    /// A read of 100 bases at the `i`-th of 300 positions tiling a genome of 10 kb.
    fn tiled(taxid: u32, assembly: u32, identity: f32, i: u32) -> EvidenceAlignment {
        let start = i * 33;
        EvidenceAlignment {
            asm_len: 10_000.0,
            span: (start, start + 100),
            fixed_chunk: (start, start + 100),
            flex_chunk: (start, start + 100),
            ..row(taxid, assembly, identity)
        }
    }

    #[test]
    fn a_genome_whose_fragments_match_it_only_as_a_relative_is_not_reported() {
        // Strain A is genome 10. Strain B is a relative of genome 11: its reads match genome 11 better than genome 10,
        // by one error a read, less than the margin a further strain needs.
        let mut reads = (0..300)
            .map(|i| vec![tiled(1, 10, 0.998, i), tiled(1, 11, 0.990, i)])
            .collect::<Vec<_>>();
        reads.extend((0..300).map(|i| vec![tiled(1, 11, 0.995, i), tiled(1, 10, 0.985, i)]));
        let data = data(reads);
        let (fragments, species_of) = fragments(&data);
        let level = GenomeLevel {
            report_strains: true,
            chunk_cutoff: 0.1,
            ..level()
        };
        let result = resolve(&data, &fragments, &species_of, &HashMap::new(), &level);
        let strains = &result.species[&1].strains;
        // Genome 10 is the only row. Strain B's reads do not match genome 10 at strain-level identity, so they stay
        // with the species instead of going to 10.
        assert_eq!(strains.len(), 1);
        assert_eq!(strains[0].assembly_id, 10);
        assert!(
            (strains[0].reads - 300.0).abs() < 1e-6,
            "{}",
            strains[0].reads
        );
        assert!((strains[0].mean_identity - 0.998).abs() < 1e-9);
        let rows = result
            .diagnostics
            .iter()
            .map(|d| d.assembly_id)
            .collect::<Vec<_>>();
        assert_eq!(rows, [10]);
    }

    #[test]
    fn a_second_strain_whose_reads_fit_it_better_all_along_the_genome_is_reported() {
        // Strain A is genome 10 (300 reads), strain B genome 11 (100 reads, every third place of A's). Each strain's
        // reads have three errors more on the other genome, and the reads of both overlap all along genome 10.
        let mut reads = (0..300)
            .map(|i| vec![tiled(1, 10, 0.999, i), tiled(1, 11, 0.97, i)])
            .collect::<Vec<_>>();
        reads.extend((0..100).map(|i| vec![tiled(1, 11, 0.999, 3 * i), tiled(1, 10, 0.97, 3 * i)]));
        let data = data(reads);
        let (fragments, species_of) = fragments(&data);
        let level = GenomeLevel {
            report_strains: true,
            ..level()
        };
        let result = resolve(&data, &fragments, &species_of, &HashMap::new(), &level);
        let strains = &result.species[&1].strains;
        assert_eq!(
            strains.iter().map(|s| s.assembly_id).collect::<Vec<_>>(),
            [10, 11]
        );
        assert!(
            (strains[0].reads - 300.0).abs() < 1e-6,
            "{}",
            strains[0].reads
        );
        assert!(
            (strains[1].reads - 100.0).abs() < 1e-6,
            "{}",
            strains[1].reads
        );
        assert_eq!(result.first_strains, [10].into());
        // Each strain fits its own genome with the fewest errors: no distance beyond them.
        assert_eq!(result.explained_ani[&10], 1.0);
        assert_eq!(result.explained_ani[&11], 1.0);
    }

    #[test]
    fn the_best_fit_genome_is_each_species_first_strain() {
        // Species 2, 3 and 4 are exact strains of genomes 20, 30 and 40, with a tail of reads carrying more
        // sequencing errors. Species 1 is a strain related to genome 10: half its reads match it closely, half
        // poorly. Baseline 0.9981 (all reads).
        let mut reads = Vec::new();
        for (taxid, assembly) in [(2, 20), (3, 30), (4, 40)] {
            reads.extend((0..270).map(|i| vec![tiled(taxid, assembly, 0.999, i)]));
            reads.extend((270..300).map(|i| vec![tiled(taxid, assembly, 0.990, i)]));
        }
        reads.extend((0..300).map(|i| vec![tiled(1, 10, 0.9975, i)]));
        reads.extend((0..300).map(|i| vec![tiled(1, 10, 0.985, i)]));
        let data = data(reads);
        let (fragments, species_of) = fragments(&data);
        let level = GenomeLevel {
            report_strains: true,
            chunk_cutoff: 0.1,
            ..level()
        };
        let result = resolve(&data, &fragments, &species_of, &HashMap::new(), &level);
        assert!((result.baseline_identity - 0.9981).abs() < 1e-9);
        // A relative too is reported by its nearest genome.
        for taxid in [1, 2, 3, 4] {
            let strains = &result.species[&taxid].strains;
            assert_eq!(strains.len(), 1, "species {taxid}");
            assert_eq!(strains[0].assembly_id, 10 * taxid, "species {taxid}");
        }
        assert_eq!(result.first_strains, [10, 20, 30, 40].into());
    }

    #[test]
    fn long_reads_use_the_same_strain_level_margin() {
        // An exact strain of genome 10 and, as many reads, a strain at 99.0 % to it. Baseline 0.997, so strain-level
        // identity is 0.992: the relative's reads at 0.989 must not count as matches of genome 10 at strain level.
        let mut reads = (0..300)
            .map(|i| vec![tiled(1, 10, 0.999, i)])
            .collect::<Vec<_>>();
        reads.extend((0..300).map(|i| vec![tiled(1, 10, 0.989, i)]));
        let data = data(reads);
        let (fragments, species_of) = fragments(&data);
        let mut level = GenomeLevel {
            report_strains: true,
            chunk_cutoff: 0.1,
            ..level()
        };
        level.policy.mode = EvidenceMode::Long;
        let result = resolve(&data, &fragments, &species_of, &HashMap::new(), &level);
        let strains = &result.species[&1].strains;
        assert_eq!(strains.len(), 1);
        assert!((strains[0].mean_identity - 0.999).abs() < 1e-9);
        assert!((strains[0].reads - 300.0).abs() < 1e-6);
    }

    #[test]
    fn a_genome_row_counts_its_fragments_by_their_species_share() {
        // Species 1 is an exact strain of genome 10. The species-level EM gives it 0.8 of the first 150 of its 300
        // fragments (another species holds the rest of them) and the other 150 whole.
        let reads = (0..300)
            .map(|i| vec![tiled(1, 10, 0.999, i)])
            .collect::<Vec<_>>();
        let data = data(reads);
        let (fragments, mut species_of) = fragments(&data);
        for species in &mut species_of[..150] {
            *species = Some((1, 0.8));
        }
        let level = GenomeLevel {
            report_strains: true,
            chunk_cutoff: 0.1,
            ..level()
        };
        let result = resolve(&data, &fragments, &species_of, &HashMap::new(), &level);
        let strains = &result.species[&1].strains;
        assert_eq!(strains.len(), 1);
        // The genome row counts each fragment by the species' share of it.
        assert!((strains[0].reads - 270.0).abs() < 1e-9);
        assert!((strains[0].bases - 27_000.0).abs() < 1e-6);
        // The species also holds half of ten fragments that the genome level does not resolve: its species row keeps
        // those 5 reads, and its rows together hold its 275 reads. The other species keep their shares of the
        // fragments, which the genome level does not touch.
        let species_reads = 270.0 + 10.0 * 0.5;
        let (species_row, _) = super::super::species_remainder(
            species_reads,
            27_500.0,
            strains.iter().map(|s| (s.reads, s.bases)),
        )
        .unwrap();
        assert!((species_row - 5.0).abs() < 1e-9);
        assert!((species_row + strains[0].reads - species_reads).abs() < 1e-9);
    }
}
