//! The coverage-to-GC curve of a PCR-amplified library (`--pcr-amplified`), and the coverage a
//! genome is expected to get under it.
//!
//! PCR copies fragments of low and of high GC content less often than the others, the same way
//! for every species of a library, so a genome's reads thin out where its sequence is GC-poor or
//! GC-rich and its coverage looks uneven to the evenness test. The sample's curve is learned from
//! its genomes with many fragments, evenly covered or not ([`fit`]): fragments per bin ~
//! Poisson(exp(a_genome + s(gc))), with a level per genome and one natural cubic spline `s` of
//! four degrees of freedom shared by all. The option is for long reads: a fragment is one read.
//! A genome is cut into the bins of the chunk expectation, `K = max(1, ⌊√G / 2⌋)` bins of `G / K`
//! bases over its sequences in index order; every fragment aligned to the genome's species counts,
//! at its placement on the genome, in the bin of its midpoint, whichever species it goes to, and a
//! bin's GC is that of its A, C, G and T bases in the index ([`GenomeSequences`]). Under the curve
//! bin `k` takes the share `q_k = f_k / Σ f` of the fragments, `f_k = exp(s(gc_k))`, and the
//! expectations become ([`GcAllowance::expected`])
//!
//! - breadth: `mean_k [1 - (1 - min(1, d K q_k))^n]`, `d` the depth per fragment;
//! - chunk breadth: `mean_k [1 - (1 - q_k)^n]`;
//!
//! for even coverage (`q_k = 1 / K`) they are those of reads placed evenly.
//!
//! A genome is measured under the curve only when its own fragments follow it ([`follows_curve`]):
//! reads that relatives share, or parts of the genome that the sample's strain lacks, also leave a
//! genome uneven, but not in step with the GC content of its bins. A correction smaller than
//! [`MIN_LOWERING`] is not applied either: it is within the error of the fitted curve.

use std::collections::HashMap;
use std::sync::{Arc, OnceLock};

use metam::index::LoadedIndex;

use crate::db::DatabaseMetadata;
use crate::profiler::evidence::{chunk_bins, PresenceAssembly, PresenceInterval};

/// Fragments on a genome for it to teach the curve.
pub(super) const FIT_FRAGMENTS: u64 = 500;
/// Fragments on a genome for it to be measured under the curve.
pub(super) const MIN_FRAGMENTS: usize = 50;
/// A run of at least this many bins without a fragment, whose expected fragments sum to at least
/// [`GAP_FRAGMENTS`], is a part of the indexed genome that the sample's strain lacks.
const GAP_BINS: usize = 3;
const GAP_FRAGMENTS: f64 = 9.0;
/// Fits at most, leaving out the gaps of the fit before.
const MAX_ROUNDS: usize = 10;
/// Quantiles (percent) of the fit bins' GC at the spline's knots.
const KNOT_QUANTILES: [f64; 5] = [5.0, 27.5, 50.0, 72.5, 95.0];
/// GC is held within these percentiles of the fit bins' GC.
const GC_LIMITS: (f64, f64) = (1.0, 99.0);
/// Iterations of the likelihood fit at most, and the change of every coefficient below which it
/// has converged.
const MAX_ITERATIONS: usize = 100;
const TOLERANCE: f64 = 1e-9;
/// Added to the diagonal of the fit's normal equations.
const RIDGE: f64 = 1e-10;
/// One-sided 1 % point of the standard normal: a genome's fragments follow the curve when the
/// slope of their regression on the curve's log rate lies this many standard errors above 0.
const FOLLOWS_Z: f64 = 2.326_347_874;
/// The curve must lower the expectation of a failed evenness ratio by at least this fraction of
/// its value for even coverage: a smaller correction is within the error of the fitted curve.
const MIN_LOWERING: f64 = 0.01;
/// GC contents (percent) at which the log reports the curve.
pub(super) const REPORTED_GC: [f64; 6] = [30.0, 40.0, 50.0, 60.0, 65.0, 70.0];

/// The genomes' sequences in the index, read for their GC by bin.
pub(super) struct GenomeSequences {
    index: Arc<LoadedIndex>,
    /// Each genome's references (ids of the index) with their offsets in the genome, in index
    /// order; by assembly id.
    references: Vec<Vec<(u32, u64)>>,
    /// The offset of each reference in its genome.
    offsets: Vec<u64>,
    /// Each genome's GC by bin (percent), read once.
    gc: Vec<OnceLock<Box<[f64]>>>,
}

impl GenomeSequences {
    /// The sequences of `index`, whose references are those of `db` in its order; `genomes`
    /// names the assembly ids.
    pub(super) fn new(
        index: Arc<LoadedIndex>,
        db: &DatabaseMetadata,
        genomes: &[Arc<str>],
    ) -> Self {
        let id_of: HashMap<&str, usize> = genomes
            .iter()
            .enumerate()
            .map(|(id, genome)| (&**genome, id))
            .collect();
        let mut references = vec![Vec::new(); genomes.len()];
        let mut lengths = vec![0u64; genomes.len()];
        let mut offsets = Vec::with_capacity(db.references.len());
        for (id, reference) in db.references.iter().enumerate() {
            let Some(&genome) = id_of.get(&*reference.genome) else {
                offsets.push(0);
                continue;
            };
            offsets.push(lengths[genome]);
            references[genome].push((id as u32, lengths[genome]));
            lengths[genome] += reference.length as u64;
        }
        Self {
            index,
            references,
            offsets,
            gc: (0..genomes.len()).map(|_| OnceLock::new()).collect(),
        }
    }

    /// The index, for other readers of the genomes' sequences.
    pub(super) fn index(&self) -> &Arc<LoadedIndex> {
        &self.index
    }

    /// GC (percent) of each bin of genome `assembly` of `genome_size` bases; a bin without A, C,
    /// G or T takes the genome's GC.
    pub(super) fn gc_by_bin(&self, assembly: u32, genome_size: f64) -> &[f64] {
        self.gc[assembly as usize].get_or_init(|| {
            let (bins, width) = bins_of(genome_size);
            let (mut gc, mut bases) = (vec![0u64; bins], vec![0u64; bins]);
            for &(id, offset) in &self.references[assembly as usize] {
                let reference = self.index.reference(id);
                let mut position = 0;
                while position < reference.len() {
                    let bin = bin_at(offset + position as u64, width, bins);
                    let end = if bin + 1 == bins {
                        reference.len()
                    } else {
                        let bin_end = ((bin + 1) as f64 * width).ceil() as u64;
                        (bin_end.saturating_sub(offset) as usize)
                            .clamp(position + 1, reference.len())
                    };
                    for code in (position..end).filter_map(|p| reference.code_at(p)) {
                        bases[bin] += 1;
                        // 2-bit codes: 1 is C, 2 is G.
                        gc[bin] += u64::from(code == 1 || code == 2);
                    }
                    position = end;
                }
            }
            let genome = percent(gc.iter().sum(), bases.iter().sum());
            gc.iter()
                .zip(&bases)
                .map(|(&gc, &bases)| {
                    if bases > 0 {
                        percent(gc, bases)
                    } else {
                        genome
                    }
                })
                .collect()
        })
    }

    /// Fragments of `assembly` (a genome of `genome_size` bases) in each of its bins.
    pub(super) fn fragments_by_bin(
        &self,
        assembly: &PresenceAssembly,
        genome_size: f64,
    ) -> Vec<f64> {
        let (bins, width) = bins_of(genome_size);
        let mut fragments = vec![0.0; bins];
        for interval in &assembly.intervals {
            fragments[bin_at(self.midpoint(interval), width, bins)] += 1.0;
        }
        fragments
    }

    /// The position in its genome (from 0) of the midpoint of a fragment.
    fn midpoint(&self, interval: &PresenceInterval) -> u64 {
        let (start, end) = interval.span;
        let midpoint = u64::from(start) + u64::from(end.saturating_sub(start)) / 2;
        self.offsets[interval.reference_id as usize] + midpoint.saturating_sub(1)
    }
}

/// The number of bins of a genome of `genome_size` bases, and their width.
fn bins_of(genome_size: f64) -> (usize, f64) {
    let genome_size = genome_size.max(1.0);
    let bins = chunk_bins(genome_size, 2.0);
    (bins as usize, genome_size / bins)
}

/// The bin of genome position `position`.
fn bin_at(position: u64, width: f64, bins: usize) -> usize {
    ((position as f64 / width) as usize).min(bins - 1)
}

fn percent(part: u64, whole: u64) -> f64 {
    100.0 * part as f64 / whole.max(1) as f64
}

/// The sample's relative rate of fragments by GC: `exp(s(gc))`, `s` a natural cubic spline of GC
/// held within the fit range.
#[derive(Clone, Debug)]
pub(super) struct GcCurve {
    range: (f64, f64),
    /// Knots on the spline's scale ([`scaled`]).
    knots: [f64; 5],
    coefficients: [f64; 4],
}

impl GcCurve {
    /// The relative rate at GC `gc` (percent).
    pub(super) fn rate(&self, gc: f64) -> f64 {
        dot(&self.basis(gc), &self.coefficients).exp()
    }

    fn basis(&self, gc: f64) -> [f64; 4] {
        spline_basis(scaled(gc.clamp(self.range.0, self.range.1)), &self.knots)
    }

    /// The GC range (percent) of the fit, within which the curve is shaped.
    pub(super) fn range(&self) -> (f64, f64) {
        self.range
    }

    /// The rate at each of `gc` over the highest rate within the fit range.
    pub(super) fn relative_rates(&self, gc: &[f64]) -> Vec<f64> {
        let (low, high) = self.range;
        let top = (0..200)
            .map(|step| self.rate(low + (high - low) * step as f64 / 199.0))
            .fold(f64::MIN, f64::max);
        gc.iter().map(|&x| self.rate(x) / top).collect()
    }
}

/// GC (percent) on the spline's scale, in tens of percent around 50.
fn scaled(gc: f64) -> f64 {
    (gc - 50.0) / 10.0
}

/// The natural cubic spline basis with knots `knots`, without its constant (Hastie, Tibshirani
/// and Friedman, The Elements of Statistical Learning, eq. 5.4-5.5): `x` and
/// `d_k(x) - d_4(x)` for the first three knots, `d_k(x) = ((x - ξ_k)₊³ - (x - ξ_5)₊³) / (ξ_5 - ξ_k)`.
fn spline_basis(x: f64, knots: &[f64; 5]) -> [f64; 4] {
    let cube = |v: f64| if v > 0.0 { v * v * v } else { 0.0 };
    let last = knots[4];
    let d = |k: usize| (cube(x - knots[k]) - cube(x - last)) / (last - knots[k]);
    let d4 = d(3);
    [x, d(0) - d4, d(1) - d4, d(2) - d4]
}

fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// One genome that teaches the curve: its bins' GC and fragments, in genome order.
pub(super) struct FitGenome {
    pub(super) gc: Vec<f64>,
    pub(super) fragments: Vec<f64>,
}

/// The fitted curve, with what the log reports of the fit.
pub(super) struct Fit {
    pub(super) curve: GcCurve,
    /// Fits made, each without the gaps of the one before.
    pub(super) rounds: usize,
    /// Share of the bins left out as gaps.
    pub(super) left_out: f64,
}

/// The curve of the fragments on `genomes`. Gaps (runs of at least [`GAP_BINS`] bins without a
/// fragment whose expected fragments sum to at least [`GAP_FRAGMENTS`]) are left out and the
/// curve fitted again until the bins left out no longer change, at most [`MAX_ROUNDS`] fits.
/// `None` when no genome holds a fragment or the knots are not distinct.
pub(super) fn fit(genomes: &[FitGenome]) -> Option<Fit> {
    let mut keep: Vec<Vec<bool>> = genomes.iter().map(|g| vec![true; g.gc.len()]).collect();
    let mut rounds = 0;
    loop {
        rounds += 1;
        let (curve, levels) = fit_once(genomes, &keep)?;
        let next: Vec<Vec<bool>> = genomes
            .iter()
            .zip(&levels)
            .map(|(genome, level)| {
                let expected = genome
                    .gc
                    .iter()
                    .map(|&gc| level.exp() * curve.rate(gc))
                    .collect::<Vec<_>>();
                gaps(&genome.fragments, &expected)
                    .into_iter()
                    .map(|gap| !gap)
                    .collect()
            })
            .collect();
        if next == keep || rounds == MAX_ROUNDS {
            let bins: usize = keep.iter().map(Vec::len).sum();
            let kept: usize = keep.iter().map(|k| k.iter().filter(|&&k| k).count()).sum();
            return Some(Fit {
                curve,
                rounds,
                left_out: 1.0 - kept as f64 / bins.max(1) as f64,
            });
        }
        keep = next;
    }
}

/// The bins in runs of at least [`GAP_BINS`] bins without a fragment whose `expected` fragments
/// sum to at least [`GAP_FRAGMENTS`].
fn gaps(fragments: &[f64], expected: &[f64]) -> Vec<bool> {
    let mut gap = vec![false; fragments.len()];
    let mut start = 0;
    while start < fragments.len() {
        if fragments[start] > 0.0 {
            start += 1;
            continue;
        }
        let end = (start..fragments.len())
            .find(|&bin| fragments[bin] > 0.0)
            .unwrap_or(fragments.len());
        if end - start >= GAP_BINS && expected[start..end].iter().sum::<f64>() >= GAP_FRAGMENTS {
            gap[start..end].fill(true);
        }
        start = end;
    }
    gap
}

/// One maximum-likelihood fit on the bins `keep` marks: the curve and each genome's level
/// (log fragments per bin at the curve's rate 1; minus infinity for a genome without a kept
/// fragment). Iteratively reweighted least squares; the genome levels are eliminated from the
/// normal equations, leaving four unknowns.
fn fit_once(genomes: &[FitGenome], keep: &[Vec<bool>]) -> Option<(GcCurve, Vec<f64>)> {
    let used: Vec<usize> = (0..genomes.len())
        .filter(|&g| {
            keep[g]
                .iter()
                .zip(&genomes[g].fragments)
                .any(|(&k, &y)| k && y > 0.0)
        })
        .collect();
    let kept = |g: usize| {
        genomes[g]
            .gc
            .iter()
            .zip(&genomes[g].fragments)
            .zip(&keep[g])
            .filter(|(_, &k)| k)
            .map(|(bin, _)| bin)
    };
    let mut gc: Vec<f64> = used
        .iter()
        .flat_map(|&g| kept(g).map(|(&x, _)| x))
        .collect();
    if gc.is_empty() {
        return None;
    }
    gc.sort_unstable_by(f64::total_cmp);
    let range = (percentile(&gc, GC_LIMITS.0), percentile(&gc, GC_LIMITS.1));
    let held: Vec<f64> = gc.iter().map(|x| x.clamp(range.0, range.1)).collect();
    let knots_gc = KNOT_QUANTILES.map(|q| percentile(&held, q));
    let rounded = knots_gc.map(|k| (k * 1e6).round());
    if rounded.windows(2).any(|pair| pair[0] == pair[1]) {
        return None;
    }
    let mut curve = GcCurve {
        range,
        knots: knots_gc.map(scaled),
        coefficients: [0.0; 4],
    };
    // Rows: (genome among `used`, basis, fragments).
    let rows: Vec<(usize, [f64; 4], f64)> = used
        .iter()
        .enumerate()
        .flat_map(|(i, &g)| kept(g).map(move |(&x, &y)| (i, x, y)))
        .map(|(i, x, y)| (i, curve.basis(x), y))
        .collect();
    let mut levels: Vec<f64> = used
        .iter()
        .map(|&g| {
            let (sum, bins) = kept(g).fold((0.0, 0.0), |(s, n), (_, &y)| (s + y, n + 1.0));
            (sum / bins).max(1e-9).ln()
        })
        .collect();
    let m = used.len();
    for _ in 0..MAX_ITERATIONS {
        // Normal equations [D C; Cᵀ E] [levels; coefficients] = [u; v], D diagonal.
        let mut d = vec![RIDGE; m];
        let mut c = vec![[0.0; 4]; m];
        let mut u = vec![0.0; m];
        let mut e = [[0.0; 4]; 4];
        let mut v = [0.0; 4];
        for (j, row) in e.iter_mut().enumerate() {
            row[j] = RIDGE;
        }
        for &(i, basis, y) in &rows {
            let eta = levels[i] + dot(&basis, &curve.coefficients);
            let mu = eta.exp();
            let z = eta + (y - mu) / mu;
            d[i] += mu;
            u[i] += mu * z;
            for j in 0..4 {
                c[i][j] += mu * basis[j];
                v[j] += mu * basis[j] * z;
                for l in 0..4 {
                    e[j][l] += mu * basis[j] * basis[l];
                }
            }
        }
        // Schur complement of D: (E - Cᵀ D⁻¹ C) b = v - Cᵀ D⁻¹ u.
        for i in 0..m {
            for j in 0..4 {
                v[j] -= c[i][j] * u[i] / d[i];
                for l in 0..4 {
                    e[j][l] -= c[i][j] * c[i][l] / d[i];
                }
            }
        }
        let coefficients = solve4(e, v)?;
        let mut change = coefficients
            .iter()
            .zip(&curve.coefficients)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        for i in 0..m {
            let level = (u[i] - dot(&c[i], &coefficients)) / d[i];
            change = change.max((level - levels[i]).abs());
            levels[i] = level;
        }
        curve.coefficients = coefficients;
        if change < TOLERANCE {
            break;
        }
    }
    let mut all = vec![f64::NEG_INFINITY; genomes.len()];
    for (i, &g) in used.iter().enumerate() {
        all[g] = levels[i];
    }
    Some((curve, all))
}

/// The `q`-th percentile of `sorted`, interpolated linearly between its closest values.
fn percentile(sorted: &[f64], q: f64) -> f64 {
    let rank = q / 100.0 * (sorted.len() - 1) as f64;
    let (below, above) = (rank.floor() as usize, rank.ceil() as usize);
    sorted[below] + (sorted[above] - sorted[below]) * (rank - below as f64)
}

/// The solution of `a x = b` by Gaussian elimination with partial pivoting; `None` when `a` is
/// singular.
fn solve4(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    for col in 0..4 {
        let pivot = (col..4).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if a[pivot][col] == 0.0 || a[pivot][col].is_nan() {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        let top = a[col];
        for row in col + 1..4 {
            let factor = a[row][col] / top[col];
            for (value, above) in a[row].iter_mut().zip(&top).skip(col) {
                *value -= factor * above;
            }
            b[row] -= factor * b[col];
        }
    }
    let mut x = [0.0; 4];
    for row in (0..4).rev() {
        let rest: f64 = (row + 1..4).map(|k| a[row][k] * x[k]).sum();
        x[row] = (b[row] - rest) / a[row][row];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// The sample's curve with the genomes' sequences: the expectations of a genome measured under
/// the curve.
pub(super) struct GcAllowance {
    curve: GcCurve,
    sequences: Arc<GenomeSequences>,
}

impl GcAllowance {
    pub(super) fn new(curve: GcCurve, sequences: Arc<GenomeSequences>) -> Self {
        Self { curve, sequences }
    }

    /// Whether the fragments of genome `assembly` ([`GenomeSequences::fragments_by_bin`]) follow
    /// the curve at the GC of its bins ([`follows_curve`]).
    pub(super) fn follows(&self, assembly: u32, genome: &PresenceAssembly) -> bool {
        let size = genome.asm_len;
        let log_rates: Vec<f64> = self
            .sequences
            .gc_by_bin(assembly, size)
            .iter()
            .map(|&gc| self.curve.rate(gc).ln())
            .collect();
        follows_curve(&log_rates, &self.sequences.fragments_by_bin(genome, size))
    }

    /// Expected breadth and chunk breadth of `count` fragments at read depth `read_depth` on
    /// genome `assembly` of `genome_size` bases, when each bin takes fragments in proportion to
    /// the curve's rate at its GC.
    pub(super) fn expected(
        &self,
        assembly: u32,
        genome_size: f64,
        count: usize,
        read_depth: f64,
    ) -> (f64, f64) {
        let rates: Vec<f64> = self
            .sequences
            .gc_by_bin(assembly, genome_size)
            .iter()
            .map(|&gc| self.curve.rate(gc))
            .collect();
        let total: f64 = rates.iter().sum();
        let bins = rates.len() as f64;
        let n = count as f64;
        let span = if n > 0.0 {
            (read_depth / n).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let (breadth, chunks) = rates.iter().fold((0.0, 0.0), |(breadth, chunks), rate| {
            let share = rate / total;
            (
                breadth + 1.0 - (1.0 - (span * bins * share).min(1.0)).powf(n),
                chunks + 1.0 - (1.0 - share).powf(n),
            )
        });
        (breadth / bins, chunks / bins)
    }
}

/// Whether the curve lowers an expectation, `even` for even coverage, by at least
/// [`MIN_LOWERING`].
pub(super) fn lowers_enough(even: f64, expected: f64) -> bool {
    expected <= (1.0 - MIN_LOWERING) * even
}

/// Whether `fragments` per bin follow a curve whose log rate at the bins is `log_rates`: the
/// quasi-Poisson regression `log E[y_k] = a + b log f_k` has `b` at least [`FOLLOWS_Z`] standard
/// errors above 0, its variance scaled by the dispersion (the Pearson chi-square over `K - 2`).
/// Bins that all take one rate do not follow it.
fn follows_curve(log_rates: &[f64], fragments: &[f64]) -> bool {
    let bins = fragments.len();
    let total: f64 = fragments.iter().sum();
    let mean = log_rates.iter().sum::<f64>() / bins.max(1) as f64;
    let x: Vec<f64> = log_rates.iter().map(|rate| rate - mean).collect();
    if bins < 3 || total <= 0.0 || x.iter().all(|x| x.abs() < 1e-12) {
        return false;
    }
    // Score, information (aa, ab, bb) with its determinant, and Pearson chi-square at (a, b).
    let moments = |a: f64, b: f64| {
        let (mut score, mut information, mut pearson) = ([0.0; 2], [0.0; 3], 0.0);
        for (&x, &y) in x.iter().zip(fragments) {
            let mu = (a + b * x).exp();
            score[0] += y - mu;
            score[1] += (y - mu) * x;
            information[0] += mu;
            information[1] += mu * x;
            information[2] += mu * x * x;
            pearson += (y - mu).powi(2) / mu;
        }
        let determinant = information[0] * information[2] - information[1] * information[1];
        (score, information, determinant, pearson)
    };
    let (mut a, mut b) = ((total / bins as f64).ln(), 0.0);
    for _ in 0..MAX_ITERATIONS {
        let (score, information, determinant, _) = moments(a, b);
        if !determinant.is_finite() || determinant <= 0.0 {
            return false;
        }
        let step_a = (information[2] * score[0] - information[1] * score[1]) / determinant;
        let step_b = (information[0] * score[1] - information[1] * score[0]) / determinant;
        a += step_a;
        b += step_b;
        if step_a.abs().max(step_b.abs()) < TOLERANCE {
            break;
        }
    }
    let (_, information, determinant, pearson) = moments(a, b);
    let variance = information[0] / determinant * pearson / (bins - 2) as f64;
    b > 0.0 && b >= FOLLOWS_Z * variance.sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Fragments drawn deterministically around `rate(gc) * level` per bin.
    fn genome(gc: &[f64], level: f64, rate: impl Fn(f64) -> f64) -> FitGenome {
        FitGenome {
            gc: gc.to_vec(),
            fragments: gc.iter().map(|&x| (level * rate(x)).round()).collect(),
        }
    }

    fn spread(from: f64, to: f64, bins: usize) -> Vec<f64> {
        (0..bins)
            .map(|k| from + (to - from) * ((k * 37) % bins) as f64 / (bins - 1) as f64)
            .collect()
    }

    #[test]
    fn a_genome_follows_the_curve_only_when_its_fragments_go_with_it() {
        let gc = spread(55.0, 75.0, 600);
        let log_rate = |gc: f64| -0.15 * (gc - 55.0);
        let log_rates: Vec<f64> = gc.iter().map(|&x| log_rate(x)).collect();
        let with = genome(&gc, 8.0, |x| log_rate(x).exp());
        assert!(follows_curve(&log_rates, &with.fragments));
        let flat = genome(&gc, 3.0, |_| 1.0);
        assert!(!follows_curve(&log_rates, &flat.fragments));
        let against = genome(&gc, 1.0, |x| (-log_rate(x)).exp());
        assert!(!follows_curve(&log_rates, &against.fragments));
        // Fragments in some stretches only (reads a relative shares), whatever their GC.
        let shared: Vec<f64> = (0..600)
            .map(|k| if k % 50 < 20 { 6.0 } else { 0.0 })
            .collect();
        assert!(!follows_curve(&log_rates, &shared));
        assert!(!follows_curve(&[0.4; 600], &with.fragments));
        assert!(!follows_curve(&log_rates, &[0.0; 600]));
    }

    #[test]
    fn a_correction_within_the_error_of_the_curve_is_not_enough() {
        assert!(lowers_enough(0.8, 0.7));
        assert!(lowers_enough(1.0, 0.99));
        assert!(!lowers_enough(1.0, 0.995));
        assert!(!lowers_enough(0.8, 0.8));
        assert!(!lowers_enough(0.8, f64::NAN));
    }

    #[test]
    fn a_flat_library_gives_a_flat_curve() {
        let genomes = vec![
            genome(&spread(30.0, 50.0, 400), 40.0, |_| 1.0),
            genome(&spread(45.0, 70.0, 400), 25.0, |_| 1.0),
        ];
        let fit = fit(&genomes).unwrap();
        let rates = fit.curve.relative_rates(&[35.0, 50.0, 65.0]);
        assert!(rates.iter().all(|&r| (r - 1.0).abs() < 1e-6), "{rates:?}");
        assert_eq!(fit.rounds, 1);
        assert_eq!(fit.left_out, 0.0);
    }

    #[test]
    fn the_curve_follows_a_library_that_loses_both_ends() {
        // Fewer fragments at low and at high GC, shared by genomes of different depths.
        let pcr = |gc: f64| (-((gc - 50.0) / 12.0).powi(2)).exp();
        let genomes = vec![
            genome(&spread(28.0, 55.0, 600), 200.0, pcr),
            genome(&spread(45.0, 72.0, 600), 80.0, pcr),
        ];
        let fit = fit(&genomes).unwrap();
        let rates = fit.curve.relative_rates(&[32.0, 50.0, 68.0]);
        for (rate, gc) in rates.iter().zip([32.0, 50.0, 68.0]) {
            assert!((rate - pcr(gc)).abs() < 0.05, "{gc}: {rate} vs {}", pcr(gc));
        }
    }

    #[test]
    fn a_strain_gap_is_left_out_of_the_fit() {
        let gc = spread(35.0, 65.0, 500);
        let mut with_gap = genome(&gc, 50.0, |_| 1.0);
        with_gap.fragments[100..140].fill(0.0);
        let fit = fit(&[with_gap]).unwrap();
        assert_eq!(fit.rounds, 2);
        assert!((fit.left_out - 40.0 / 500.0).abs() < 1e-12);
        let rates = fit.curve.relative_rates(&[40.0, 60.0]);
        assert!(rates.iter().all(|&r| (r - 1.0).abs() < 1e-6), "{rates:?}");
    }

    #[test]
    fn gaps_need_enough_bins_and_enough_expected_fragments() {
        let fragments = [1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0];
        assert_eq!(
            gaps(&fragments, &[4.0; 11]),
            [false, false, false, false, true, true, true, false, true, true, true]
        );
        assert!(!gaps(&fragments, &[2.0; 11]).contains(&true));
    }

    #[test]
    fn no_curve_without_fragments_or_distinct_knots() {
        assert!(fit(&[FitGenome {
            gc: vec![40.0; 10],
            fragments: vec![0.0; 10]
        }])
        .is_none());
        assert!(fit(&[FitGenome {
            gc: vec![40.0; 10],
            fragments: vec![3.0; 10]
        }])
        .is_none());
    }

    #[test]
    fn percentiles_interpolate_between_values() {
        let sorted = [1.0, 2.0, 3.0, 4.0, 5.0];
        assert_eq!(percentile(&sorted, 0.0), 1.0);
        assert_eq!(percentile(&sorted, 50.0), 3.0);
        assert!((percentile(&sorted, 27.5) - 2.1).abs() < 1e-12);
        assert_eq!(percentile(&sorted, 100.0), 5.0);
    }

    #[test]
    fn the_spline_is_linear_beyond_its_boundary_knots() {
        let knots = [-2.0, -1.0, 0.0, 1.0, 2.0];
        let at = |x: f64| spline_basis(x, &knots);
        for x in [-4.0, -3.0, 3.0, 4.0] {
            let (a, b, c) = (at(x - 0.5), at(x), at(x + 0.5));
            for j in 0..4 {
                assert!((a[j] - 2.0 * b[j] + c[j]).abs() < 1e-9, "{x} {j}");
            }
        }
    }

    #[test]
    fn solves_a_small_system() {
        let a = [
            [4.0, 1.0, 0.0, 0.0],
            [1.0, 3.0, 1.0, 0.0],
            [0.0, 1.0, 2.0, 1.0],
            [0.0, 0.0, 1.0, 5.0],
        ];
        let x = [1.0, -2.0, 0.5, 3.0];
        let b = a.map(|row| row.iter().zip(&x).map(|(a, x)| a * x).sum::<f64>());
        let solved = solve4(a, b).unwrap();
        assert!(solved.iter().zip(&x).all(|(s, x)| (s - x).abs() < 1e-12));
        assert!(solve4([[0.0; 4]; 4], [1.0; 4]).is_none());
    }
}
