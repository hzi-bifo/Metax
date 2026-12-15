//! The consensus ANI of a species.
//!
//! At a position that enough reads cover and agree on, the base the reads show is the sample's
//! strain's base; the share of such positions where it differs from the genome is one minus the
//! ANI of the strain with the genome. Sequencing errors do not count, since the reads must agree,
//! so no error rate is needed. At the genome level the mapper counts the bases of short reads on
//! a few genomes per species and writes them to `<outprefix>.pileup.tsv`
//! (`crate::mapper::pileup`); a species whose reported genome was counted takes its ANI from
//! there. The positions near a read stop (an insertion or deletion, past which reads are compared
//! out of frame) count: leaving them out would drop the most divergent regions of a distant
//! strain and raise its ANI. The mapper cuts the out-of-frame bases off the reads instead.
//!
//! Where the mapper's allele table holds the reads' bases at each position, the positions are
//! weighted by their local depth ([`depth_weighted`]).

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rayon::prelude::*;

use crate::mapper::pileup::{DEPTH_NEAR_STOP, PILEUP_TABLE_HEADER};
use crate::profiler::ProfilerConfig;

/// Fewest positions a consensus ANI may rest on: one difference then moves it by 1e-4 at most.
pub(super) const MIN_CONSENSUS_POSITIONS: u64 = 10_000;

/// Bases on each side of a position over which its local depth is the mean depth.
const LOCAL_WINDOW: usize = 500;
/// The largest weight of a position.
const MAX_WEIGHT: f64 = 20.0;
/// Positions whose local depth is below this share of the genome's median depth are left out.
const MIN_LOCAL_SHARE: f64 = 0.25;
/// The classes of local depth (reads per position): each runs from its bound up to the next,
/// the last has none.
const DEPTH_CLASSES: [f64; 21] = [
    0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0,
    20.0, 30.0, 50.0,
];

/// A position where a read shows another base than the genome: the position, the reads with
/// each base (A, C, G, T) and the genome's base.
pub(super) type Allele = (u32, [u32; 4], u8);

/// The positions of a counted genome with at least 3 reads, at least 80% of them showing one
/// base, and those where that base differs from the genome, each weighted by its local depth:
/// `(weighted positions, weighted differing)`. `references` gives each reference's depth track
/// (reads per position, with [`DEPTH_NEAR_STOP`]) and its alleles, sorted by position.
///
/// Reads from a stretch where the strain differs much from the genome are often not placed on
/// it (they fail the mapper's identity cutoffs), so such stretches have fewer reads, fewer of
/// their positions have 3, and the positions that do differ less often than the genome's
/// average: unweighted, the ANI of a distant strain reads too high. A position's local depth
/// is the mean over [`LOCAL_WINDOW`] bases on each side; its weight is one over the share of
/// the genome's positions of its class of local depth ([`DEPTH_CLASSES`]) that have enough
/// reads, at most [`MAX_WEIGHT`], so each class counts by its positions in the genome.
///
/// Positions whose local depth is below [`MIN_LOCAL_SHARE`] of the genome's median depth (of
/// the positions with reads) are left out: mostly stretches the strain lacks, where a few reads
/// of other genomes land and differ at many positions (the true ANI counts shared sequence
/// only). Stretches the strain shares but that differ by more than the mapper's identity cutoff
/// lose their reads as well and look the same, so they are left out too, and the ANI of a
/// distant strain still reads somewhat high.
pub(super) fn depth_weighted(references: &[(&[u16], &[Allele])]) -> (f64, f64) {
    let reads_at = |value: u16| u64::from(value & !DEPTH_NEAR_STOP);
    let mut by_depth = vec![0u64; usize::from(DEPTH_NEAR_STOP)];
    for (depth, _) in references {
        for &value in *depth {
            by_depth[reads_at(value) as usize] += 1;
        }
    }
    by_depth[0] = 0;
    let lowest = MIN_LOCAL_SHARE * median_of(&by_depth);
    let classes = DEPTH_CLASSES.len();
    let (mut all, mut counted, mut differing) = (
        vec![0u64; classes],
        vec![0u64; classes],
        vec![0u64; classes],
    );
    for &(depth, alleles) in references {
        let reads: Vec<u64> = depth.iter().map(|&value| reads_at(value)).collect();
        let mut sums = Vec::with_capacity(reads.len() + 1);
        sums.push(0u64);
        for &n in &reads {
            sums.push(sums[sums.len() - 1] + n);
        }
        let mut alleles = alleles.iter().peekable();
        for (position, &n) in reads.iter().enumerate() {
            let (from, to) = (
                position.saturating_sub(LOCAL_WINDOW),
                (position + LOCAL_WINDOW + 1).min(reads.len()),
            );
            let local = (sums[to] - sums[from]) as f64 / (to - from) as f64;
            if local < lowest {
                continue;
            }
            let class = DEPTH_CLASSES.partition_point(|&bound| bound <= local) - 1;
            all[class] += 1;
            while alleles
                .next_if(|allele| (allele.0 as usize) < position)
                .is_some()
            {}
            let (commonest, differs) = match alleles.next_if(|allele| allele.0 as usize == position)
            {
                Some(&(_, counts, base)) => {
                    // A tie keeps the genome's base, as the mapper's pileup does.
                    let mut commonest = base as usize;
                    for code in 0..4 {
                        if counts[code] > counts[commonest] {
                            commonest = code;
                        }
                    }
                    (u64::from(counts[commonest]), commonest != base as usize)
                }
                None => (n, false),
            };
            if n >= 3 && 5 * commonest >= 4 * n {
                counted[class] += 1;
                differing[class] += u64::from(differs);
            }
        }
    }
    let (mut positions, mut differs) = (0.0, 0.0);
    for class in 0..classes {
        if counted[class] > 0 {
            let weight = (all[class] as f64 / counted[class] as f64).min(MAX_WEIGHT);
            positions += weight * counted[class] as f64;
            differs += weight * differing[class] as f64;
        }
    }
    (positions, differs)
}

/// The median of the values counted in `counts` (`counts[value]`), the mean of the two middle
/// ones when there is an even number of them; 0 without values.
fn median_of(counts: &[u64]) -> f64 {
    let n: u64 = counts.iter().sum();
    let at = |k: u64| {
        let mut seen = 0;
        for (value, &count) in counts.iter().enumerate() {
            seen += count;
            if seen > k {
                return value as f64;
            }
        }
        0.0
    };
    match n {
        0 => 0.0,
        _ if n % 2 == 1 => at(n / 2),
        _ => (at(n / 2 - 1) + at(n / 2)) / 2.0,
    }
}

/// The positions of a counted genome that decide its consensus ANI.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct GenomeConsensus {
    /// Positions with at least 3 reads, at least 80% of them showing one base, and those where
    /// that base differs from the genome.
    pub three: (u64, u64),
    /// Positions with at least 2 reads that all show one base, and those where it differs.
    pub two: (u64, u64),
    /// `three` weighted by the positions' local depth ([`depth_weighted`]), when weighed.
    pub weighted: Option<(f64, f64)>,
}

/// How a consensus ANI was measured.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct ConsensusAni {
    pub ani: f64,
    /// 3: from positions with at least 3 reads; 2: from positions with 2 reads.
    pub reads: u8,
    pub positions: u64,
    pub differing: u64,
    /// Whether the positions were weighted by their local depth.
    pub weighted: bool,
}

impl GenomeConsensus {
    /// The consensus ANI: on positions with at least 3 reads when there are enough of them (a
    /// lone error cannot sway such a position), else on positions with 2 reads that agree (at
    /// low depth; an error there makes the reads disagree and the position drops out, unless
    /// both reads err alike). `None` with too few positions.
    pub fn ani(&self) -> Option<ConsensusAni> {
        let (reads, (positions, differing)) = if self.three.0 >= MIN_CONSENSUS_POSITIONS {
            (3, self.three)
        } else if self.two.0 >= MIN_CONSENSUS_POSITIONS {
            (2, self.two)
        } else {
            return None;
        };
        let weighted = self
            .weighted
            .filter(|&(positions, _)| reads == 3 && positions > 0.0);
        Some(ConsensusAni {
            ani: match weighted {
                Some((positions, differing)) => 1.0 - differing / positions,
                None => 1.0 - differing as f64 / positions as f64,
            },
            reads,
            positions,
            differing,
            weighted: weighted.is_some(),
        })
    }

    fn add(&mut self, depth: u64, off_consensus: u64, differs: bool, positions: u64) {
        if depth >= 3 && 5 * (depth - off_consensus) >= 4 * depth {
            self.three.0 += positions;
            if differs {
                self.three.1 += positions;
            }
        }
        if depth >= 2 && off_consensus == 0 {
            self.two.0 += positions;
            if differs {
                self.two.1 += positions;
            }
        }
    }
}

/// The counted genomes of a run, by accession.
#[derive(Debug, Default)]
pub(super) struct ConsensusTable {
    by_genome: HashMap<String, GenomeConsensus>,
}

impl ConsensusTable {
    /// The run's table when counting is on: `<outprefix>.pileup.tsv`, else the one beside a reused
    /// mapping (`<prefix>.mapping.tsv.gz` -> `<prefix>.pileup.tsv`). `None` when counting is off
    /// or no table exists (logged).
    pub fn load(cfg: &ProfilerConfig) -> Result<Option<Self>> {
        if !cfg.genome_level {
            return Ok(None);
        }
        let mut paths = vec![PathBuf::from(format!("{}.pileup.tsv", cfg.outprefix))];
        if let Some(prefix) = cfg
            .mapper_mappings
            .as_deref()
            .and_then(|mapping| mapping.strip_suffix(".mapping.tsv.gz"))
        {
            paths.push(PathBuf::from(format!("{prefix}.pileup.tsv")));
        }
        let Some(path) = paths.iter().find(|path| path.exists()) else {
            log::warn!(
                target: "PROFILER",
                "Consensus ANI: no base counts at {}; the estimated ANI stays.",
                paths[0].display()
            );
            return Ok(None);
        };
        let table = Self::read(path)?;
        log::info!(
            target: "PROFILER",
            "Consensus ANI: base counts of {} genomes read from {}.",
            table.by_genome.len(),
            path.display()
        );
        Ok(Some(table))
    }

    /// Read a pileup table; positions near a read stop count like the others.
    fn read(path: &Path) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("failed to open pileup table {}", path.display()))?;
        let mut lines = BufReader::new(file).lines();
        let first = lines.next().transpose()?.unwrap_or_default();
        if first != PILEUP_TABLE_HEADER {
            bail!(
                "{} is not a pileup table: its first line is '{first}', not '{PILEUP_TABLE_HEADER}'",
                path.display()
            );
        }
        let mut table = Self::default();
        for (number, line) in lines.enumerate() {
            let line = line?;
            if line.starts_with('#') || line.is_empty() {
                continue;
            }
            let fields: Vec<&str> = line.split('\t').collect();
            let parse = |column: usize| -> Result<u64> {
                fields
                    .get(column)
                    .and_then(|value| value.parse::<u64>().ok())
                    .with_context(|| {
                        format!(
                            "{} line {}: column {} is not a count",
                            path.display(),
                            number + 2,
                            column + 1
                        )
                    })
            };
            let (depth, off_consensus, differs) = (parse(4)?, parse(5)?, parse(6)? == 1);
            let positions = parse(8)?;
            table
                .by_genome
                .entry(fields[0].to_string())
                .or_default()
                .add(depth, off_consensus, differs, positions);
        }
        Ok(table)
    }

    /// Weigh the positions of each counted genome by their local depth, `weighted` giving them
    /// ([`depth_weighted`]) where the genome's bases are at hand; the number of genomes weighed.
    pub fn weigh(&mut self, weighted: impl Fn(&str) -> Option<(f64, f64)> + Sync) -> usize {
        let found = self
            .by_genome
            .keys()
            .collect::<Vec<_>>()
            .into_par_iter()
            .filter_map(|genome| weighted(genome).map(|w| (genome.clone(), w)))
            .collect::<Vec<_>>();
        for (genome, w) in &found {
            if let Some(consensus) = self.by_genome.get_mut(genome) {
                consensus.weighted = Some(*w);
            }
        }
        found.len()
    }

    /// The consensus of `genome`, when it was counted.
    pub fn genome(&self, genome: &str) -> Option<&GenomeConsensus> {
        self.by_genome.get(genome)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positions_count_by_their_reads() {
        let mut genome = GenomeConsensus::default();
        genome.add(10, 2, false, 100); // 80% agree: counts with 3 reads, not with 2
        genome.add(10, 3, true, 7); // 70% agree: neither
        genome.add(2, 0, true, 50); // two reads agree on another base
        genome.add(3, 0, true, 5);
        genome.add(1, 0, true, 1000); // one read: never
        assert_eq!(genome.three, (105, 5));
        assert_eq!(genome.two, (55, 55));
    }

    #[test]
    fn the_ani_takes_three_reads_when_enough_positions_have_them() {
        let genome = GenomeConsensus {
            three: (20_000, 20),
            two: (50_000, 100),
            weighted: None,
        };
        let ani = genome.ani().unwrap();
        assert_eq!((ani.reads, ani.positions, ani.differing), (3, 20_000, 20));
        assert!((ani.ani - 0.999).abs() < 1e-12);
        assert!(!ani.weighted);
        let low = GenomeConsensus {
            three: (9_999, 0),
            two: (20_000, 40),
            weighted: Some((30_000.0, 300.0)),
        };
        // The weights are for positions with 3 reads; with 2 the ANI is unweighted.
        let ani = low.ani().unwrap();
        assert_eq!((ani.reads, ani.weighted), (2, false));
        assert!((ani.ani - 0.998).abs() < 1e-12);
        assert!(GenomeConsensus {
            three: (10, 0),
            two: (9_999, 0),
            weighted: None,
        }
        .ani()
        .is_none());
        let weighted = GenomeConsensus {
            weighted: Some((40_000.0, 80.0)),
            ..genome
        };
        let ani = weighted.ani().unwrap();
        assert_eq!(
            (ani.positions, ani.differing, ani.weighted),
            (20_000, 20, true)
        );
        assert!((ani.ani - 0.998).abs() < 1e-12);
    }

    #[test]
    fn positions_weigh_by_their_class_of_local_depth() {
        // A deep reference: every position has 10 reads and counts, one in 100 differs.
        let deep = vec![10u16; 3_000];
        let deep_alleles: Vec<Allele> = (0..30).map(|i| (i * 100, [0, 10, 0, 0], 0)).collect();
        let deep = (deep.as_slice(), deep_alleles.as_slice());
        assert_eq!(depth_weighted(&[deep]), (3_000.0, 30.0));
        // A shallow reference: 2 of every 5 positions have 3 reads (some near a stop), the
        // rest none, local depth 1.2 throughout; 1,599 of its 4,000 positions count, each
        // weighing 4,000 / 1,599. Position 10 differs; position 20 has 2 of 3 reads on its
        // base, short of 80%, and does not count; position 31 differs.
        let shallow: Vec<u16> = (0..4_000)
            .map(|i| match i % 5 {
                0 if i % 10 == 0 => 3 | DEPTH_NEAR_STOP,
                0 | 1 => 3,
                _ => 0,
            })
            .collect();
        let shallow_alleles: Vec<Allele> = vec![
            (10, [0, 0, 3, 0], 1),
            (20, [0, 1, 2, 0], 2),
            (31, [3, 0, 0, 0], 3),
        ];
        let shallow = (shallow.as_slice(), shallow_alleles.as_slice());
        let (positions, differing) = depth_weighted(&[shallow]);
        assert!((positions - 4_000.0).abs() < 1e-9);
        assert!((differing - 2.0 * 4_000.0 / 1_599.0).abs() < 1e-9);
        // Beside the deep reference (median depth 10) the shallow one's local depth is below a
        // quarter of the median: it is left out.
        assert_eq!(depth_weighted(&[deep, shallow]), (3_000.0, 30.0));
        // A class with few positions that count weighs at most MAX_WEIGHT: one read at each
        // position and 3 at one in 100 (local depth 1.02, median 1).
        let sparse: Vec<u16> = (0..5_000)
            .map(|i| if i % 100 == 0 { 3 } else { 1 })
            .collect();
        let (positions, _) = depth_weighted(&[(sparse.as_slice(), &[][..])]);
        assert_eq!(positions, 50.0 * MAX_WEIGHT);
    }

    #[test]
    fn the_median_of_counted_values() {
        assert_eq!(median_of(&[0, 3, 0, 1]), 1.0);
        assert_eq!(median_of(&[0, 2, 0, 2]), 2.0);
        assert_eq!(median_of(&[0, 0, 0, 0]), 0.0);
    }

    #[test]
    fn a_table_is_read_by_genome() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("run.pileup.tsv");
        std::fs::write(
            &path,
            format!(
                "{PILEUP_TABLE_HEADER}\n#genome\tspecies_taxid\tsampled_reads\tlength\tdepth\toff_consensus\tconsensus_differs\tnear_stop\tpositions\n\
                 G1\t562\t40\t1000\t0\t0\t0\t0\t100\n\
                 G1\t562\t40\t1000\t5\t0\t0\t0\t880\n\
                 G1\t562\t40\t1000\t5\t1\t1\t0\t20\n\
                 G2\t561\t9\t500\t2\t0\t1\t0\t3\n"
            ),
        )
        .unwrap();
        let table = ConsensusTable::read(&path).unwrap();
        assert_eq!(
            table.genome("G1"),
            Some(&GenomeConsensus {
                three: (900, 20),
                two: (880, 0),
                weighted: None,
            })
        );
        assert_eq!(table.genome("G2").unwrap().two, (3, 3));
        assert!(table.genome("G3").is_none());
        std::fs::write(&path, "genome\tdepth\n").unwrap();
        assert!(ConsensusTable::read(&path).is_err());
    }

    #[test]
    fn positions_near_a_stop_count() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("run.pileup.tsv");
        std::fs::write(
            &path,
            format!(
                "{PILEUP_TABLE_HEADER}\n#genome\tspecies_taxid\tsampled_reads\tlength\tdepth\toff_consensus\tconsensus_differs\tnear_stop\tpositions\n\
                 G1\t562\t40\t1000\t5\t0\t0\t0\t880\n\
                 G1\t562\t40\t1000\t5\t0\t0\t1\t60\n\
                 G1\t562\t40\t1000\t5\t0\t1\t1\t15\n\
                 G1\t562\t40\t1000\t5\t2\t0\t1\t5\n"
            ),
        )
        .unwrap();
        let all = ConsensusTable::read(&path).unwrap();
        // 3 of 5 reads agreeing fall short of the 80% a consensus needs.
        assert_eq!(all.genome("G1").unwrap().three, (955, 15));
    }
}
