//! Where two genomes of a species differ: the substitutions in the first genome's coordinates,
//! only where the second genome lines up with it once and without gaps.
//!
//! k-mers that occur once in each genome anchor the second genome on the first. Anchors on one
//! diagonal (the same offset and strand) at most [`MAX_GAP`] bases apart join into a gapless
//! block; blocks of at least [`MIN_BLOCK`] bases are compared base by base. A position of the
//! first genome that two blocks cover lies in a repeat and is left out. An insertion or a
//! deletion moves the diagonal and so ends a block; regions that differ at more than about
//! one base in ten have too few anchors to line up and are left out too.
//!
//! Bases are codes: 0, 1, 2, 3 for A, C, G, T; any other value is not a base.
//!
//! The sorts run on the rayon pool, and [`compare`] finds both genomes' k-mers at once; every sort
//! key is unique, so the result does not depend on the number of threads.

use rayon::prelude::*;

/// The k-mer length of the anchors.
pub const K: usize = 31;
/// The most bases between two anchors of one block.
pub const MAX_GAP: u32 = 300;
/// The fewest bases a block needs to be compared.
pub const MIN_BLOCK: u32 = 1000;

/// The differences of a second genome from a first.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct GenomeDiff {
    /// `(contig of the first genome, position, first genome's base, second genome's base)`,
    /// sorted.
    pub substitutions: Vec<(u32, u32, u8, u8)>,
    /// Positions of the first genome covered by exactly one block: where the two compare.
    pub aligned_once: u64,
    /// Those positions as runs `(contig of the first genome, start, end)`, end exclusive,
    /// sorted.
    pub compared: Vec<(u32, u32, u32)>,
}

/// A first genome ready to be compared with others: its contigs and its k-mers that occur
/// once, sorted.
pub struct FirstGenome<'a> {
    contigs: Vec<&'a [u8]>,
    kmers: Vec<(u64, u64)>,
}

/// `(k-mer, location)` of each k-mer that occurs once in `contigs`, sorted by k-mer. The k-mer
/// is the smaller of the two strands' (2 bits a base); the location packs
/// `(contig << 33) | (start << 1) | (1 when the k-mer is the forward strand's)`. Palindromic
/// k-mers tell no strand and are left out.
fn unique_kmers(contigs: &[&[u8]]) -> Vec<(u64, u64)> {
    let mask = (1u64 << (2 * K)) - 1;
    let shift = 2 * (K - 1);
    let mut all = Vec::with_capacity(contigs.iter().map(|c| c.len()).sum());
    for (contig, sequence) in contigs.iter().enumerate() {
        let (mut forward, mut reverse, mut run) = (0u64, 0u64, 0usize);
        for (i, &base) in sequence.iter().enumerate() {
            if base > 3 {
                run = 0;
                continue;
            }
            forward = ((forward << 2) | u64::from(base)) & mask;
            reverse = (reverse >> 2) | (u64::from(3 - base) << shift);
            run += 1;
            if run >= K && forward != reverse {
                let start = (i + 1 - K) as u64;
                let (kmer, strand) = if forward < reverse {
                    (forward, 1)
                } else {
                    (reverse, 0)
                };
                all.push((kmer, ((contig as u64) << 33) | (start << 1) | strand));
            }
        }
    }
    all.par_sort_unstable_by_key(|&(kmer, _)| kmer);
    let mut once = Vec::with_capacity(all.len());
    let mut i = 0;
    while i < all.len() {
        let mut j = i + 1;
        while j < all.len() && all[j].0 == all[i].0 {
            j += 1;
        }
        if j == i + 1 {
            once.push(all[i]);
        }
        i = j;
    }
    once
}

fn contig_of(location: u64) -> u32 {
    (location >> 33) as u32
}

fn start_of(location: u64) -> u32 {
    ((location >> 1) & 0xFFFF_FFFF) as u32
}

/// An anchor: the second genome's k-mer at `second` matches the first genome's at `first`.
#[derive(Clone, Copy)]
struct Anchor {
    first_contig: u32,
    second_contig: u32,
    /// Whether the two k-mers lie on the same strand.
    same: bool,
    /// Same strand: first - second start; other strand: first + second start.
    diagonal: i64,
    second: u32,
}

impl Anchor {
    /// The first genome's position of the second genome's base at `second`.
    fn first_of(&self, second: u32) -> i64 {
        if self.same {
            self.diagonal + i64::from(second)
        } else {
            self.diagonal - i64::from(second) + K as i64 - 1
        }
    }
}

/// The differences of `second` from `first` (contigs as base codes), the k-mers of both found at
/// once: for a single comparison; [`FirstGenome`] keeps the first genome's k-mers for several.
pub fn compare(first: &[&[u8]], second: &[&[u8]]) -> GenomeDiff {
    let (mine, theirs) = rayon::join(|| unique_kmers(first), || unique_kmers(second));
    diff_of(first, &mine, second, &theirs)
}

impl<'a> FirstGenome<'a> {
    pub fn new(contigs: Vec<&'a [u8]>) -> Self {
        let kmers = unique_kmers(&contigs);
        Self { contigs, kmers }
    }

    /// The differences of `second` (its contigs as base codes) from this genome.
    pub fn diff(&self, second: &[&[u8]]) -> GenomeDiff {
        diff_of(&self.contigs, &self.kmers, second, &unique_kmers(second))
    }
}

/// The differences of `second` from `first`, given each genome's k-mers that occur once.
fn diff_of(
    first: &[&[u8]],
    kmers: &[(u64, u64)],
    second: &[&[u8]],
    theirs: &[(u64, u64)],
) -> GenomeDiff {
    let mut anchors = Vec::new();
    let (mut i, mut j) = (0, 0);
    while i < kmers.len() && j < theirs.len() {
        match kmers[i].0.cmp(&theirs[j].0) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                let (mine, other) = (kmers[i].1, theirs[j].1);
                let same = (mine & 1) == (other & 1);
                let (f, s) = (i64::from(start_of(mine)), i64::from(start_of(other)));
                anchors.push(Anchor {
                    first_contig: contig_of(mine),
                    second_contig: contig_of(other),
                    same,
                    diagonal: if same { f - s } else { f + s },
                    second: start_of(other),
                });
                i += 1;
                j += 1;
            }
        }
    }
    anchors.par_sort_unstable_by_key(|a| {
        (
            a.first_contig,
            a.second_contig,
            a.same,
            a.diagonal,
            a.second,
        )
    });
    // Blocks: (anchor of the diagonal, first and last start of the second genome's k-mers).
    let mut blocks: Vec<(Anchor, u32, u32)> = Vec::new();
    let mut k = 0;
    while k < anchors.len() {
        let a = anchors[k];
        let (mut from, mut to) = (a.second, a.second);
        let mut m = k + 1;
        while m < anchors.len() {
            let b = anchors[m];
            let same_diagonal = (b.first_contig, b.second_contig, b.same, b.diagonal)
                == (a.first_contig, a.second_contig, a.same, a.diagonal);
            if !same_diagonal {
                break;
            }
            if b.second - to > MAX_GAP {
                if to + K as u32 - from >= MIN_BLOCK {
                    blocks.push((a, from, to));
                }
                from = b.second;
            }
            to = b.second;
            m += 1;
        }
        if to + K as u32 - from >= MIN_BLOCK {
            blocks.push((a, from, to));
        }
        k = m;
    }
    // How many blocks cover each position of the first genome.
    let mut cover: Vec<Vec<u8>> = first.iter().map(|c| vec![0u8; c.len()]).collect();
    let span = |block: &(Anchor, u32, u32)| {
        let (a, from, to) = *block;
        let ends = [a.first_of(from), a.first_of(to + K as u32 - 1)];
        (ends[0].min(ends[1]), ends[0].max(ends[1]))
    };
    for block in &blocks {
        let (lo, hi) = span(block);
        let contig = &mut cover[block.0.first_contig as usize];
        for position in lo.max(0)..=hi.min(contig.len() as i64 - 1) {
            contig[position as usize] = contig[position as usize].saturating_add(1);
        }
    }
    let mut compared = Vec::new();
    for (contig, cover) in cover.iter().enumerate() {
        let mut start = None;
        for (position, &n) in cover.iter().chain(std::iter::once(&0)).enumerate() {
            match (n == 1, start) {
                (true, None) => start = Some(position as u32),
                (false, Some(from)) => {
                    compared.push((contig as u32, from, position as u32));
                    start = None;
                }
                _ => {}
            }
        }
    }
    let aligned_once = compared
        .iter()
        .map(|&(_, from, to)| u64::from(to - from))
        .sum();
    let mut substitutions = Vec::new();
    for &(a, from, to) in &blocks {
        let theirs = second[a.second_contig as usize];
        let mine = first[a.first_contig as usize];
        for s in from..to + K as u32 {
            let f = a.first_of(s);
            if f < 0 || f as usize >= mine.len() || s as usize >= theirs.len() {
                continue;
            }
            if cover[a.first_contig as usize][f as usize] != 1 {
                continue;
            }
            let (x, y) = (mine[f as usize], theirs[s as usize]);
            let y = if a.same || y > 3 { y } else { 3 - y };
            if x <= 3 && y <= 3 && x != y {
                substitutions.push((a.first_contig, f as u32, x, y));
            }
        }
    }
    substitutions.par_sort_unstable();
    GenomeDiff {
        substitutions,
        aligned_once,
        compared,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A reproducible random sequence of base codes.
    fn sequence(length: usize, seed: u64) -> Vec<u8> {
        let mut state = seed;
        (0..length)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                ((state >> 33) & 3) as u8
            })
            .collect()
    }

    fn reverse_complement(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| if b <= 3 { 3 - b } else { b })
            .collect()
    }

    #[test]
    fn substitutions_are_found_on_both_strands() {
        let first = sequence(20_000, 1);
        let mut second = first.clone();
        let changed = [1_000usize, 5_003, 12_345, 19_000];
        for &p in &changed {
            second[p] = (second[p] + 1) % 4;
        }
        let genome = FirstGenome::new(vec![&first]);
        let expected: Vec<(u32, u32, u8, u8)> = changed
            .iter()
            .map(|&p| (0, p as u32, first[p], second[p]))
            .collect();
        let forward = genome.diff(&[&second]);
        assert_eq!(forward.substitutions, expected);
        assert_eq!(forward.aligned_once, 20_000);
        assert_eq!(forward.compared, vec![(0, 0, 20_000)]);
        let reverse = reverse_complement(&second);
        assert_eq!(genome.diff(&[&reverse]).substitutions, expected);
    }

    #[test]
    fn an_insertion_ends_a_block_and_a_repeat_is_left_out() {
        let first = sequence(30_000, 2);
        // The second genome: the first's 0..10_000, one inserted base, 10_000..30_000, with a
        // substitution at 20_000 of the first genome.
        let mut second = first[..10_000].to_vec();
        second.push(0);
        second.extend_from_slice(&first[10_000..]);
        second[20_001] = (second[20_001] + 1) % 4;
        let genome = FirstGenome::new(vec![&first]);
        let diff = genome.diff(&[&second]);
        assert_eq!(
            diff.substitutions,
            vec![(0, 20_000, first[20_000], second[20_001])]
        );
        // The second genome twice: every position is covered twice, nothing compares.
        let twice = [second.clone(), second].concat();
        let diff = genome.diff(&[&twice]);
        assert!(diff.substitutions.is_empty());
        assert_eq!(diff.aligned_once, 0);
    }

    #[test]
    fn short_matches_and_missing_bases_are_not_compared() {
        let first = sequence(5_000, 3);
        let mut second = first[..800].to_vec();
        second[400] = (second[400] + 1) % 4;
        let genome = FirstGenome::new(vec![&first]);
        assert_eq!(genome.diff(&[&second]), GenomeDiff::default());
        let mut gap = first.clone();
        gap[2_000] = 4;
        let diff = genome.diff(&[&gap]);
        assert!(diff.substitutions.is_empty());
    }
}
