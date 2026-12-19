//! Per-read classifications (`--save-classification`,
//! `<prefix>.classify.txt.gz`): one row per fragment (a read pair counts once)
//! with its read id, the taxid and rank of its largest share, the taxids of its
//! shares and the shares, largest first (equal shares by taxid); a fragment
//! with a single share has share `1`.
//!
//! A fragment's shares are the ones the profile's rows count it with:
//!
//! - a fragment with candidate species at the species identity is shared
//!   among the kept species by the second EM (its read group's posteriors). A
//!   species reported at species counts its share in its species row, and a
//!   unit whose references are labelled above species in its row at that
//!   rank; with `--strain`, a fragment that the genome EM shares among the
//!   genomes reported on their own splits its species share among their strain
//!   rows by that EM's posteriors. A species reported at its genus counts its share
//!   in the genus row; a species left out, or dropped by `--host`,
//!   `--min-reads` or `--min-breadth`, counts it nowhere;
//! - a fragment without a species-level candidate is, on noisy long reads,
//!   credited to the kept species tied with its best match, shared by their
//!   weights and counted as above;
//! - any other fragment that no kept species takes goes to the rows above
//!   species that place it ([`super::higher`]): whole to a genus or a taxon
//!   above genus, or shared among the tied genera with genus rows.
//!
//! Shares on taxa without a row in the profile are dropped and the others
//! renormalised; a fragment without any is not written. Rows follow the
//! mapping file's read order. Like the profile, the file holds only the
//! fragments on what the index holds of a genome: on a marker genome those on
//! its genes, on a fractional database those on the sampled part of each
//! genome of at least 500 kb.
//!
//! Summed over the file, a taxon's shares equal its reads in the profile
//! (column 4), as the profile counts each fragment the same way, except where
//! shares were renormalised and where a species row is left out for holding
//! less than one read.

use std::collections::HashMap;
use std::io::Write;

use anyhow::Result;

use super::genomes::SpeciesGenomes;
use super::{Fragment, TaxonBlock};
use crate::profiler::community::MappingData;
use crate::profiler::output::{
    create_classification_writer, finish_classification_writer, format_five,
};
use crate::taxonomy::{LabelTaxa, TaxonKey, Taxonomy};

/// Columns of the per-read classifications, named on their second line.
pub(super) const CLASSIFY_COLUMNS: [&str; 5] = ["read_id", "taxid", "rank", "taxids", "shares"];

/// A fragment's shares: taxid and rank of a profile row, and the share.
type Shares<'r> = Vec<(u32, &'r str, f64)>;

/// A read group's posteriors over units.
type Posteriors = [(u32, f64)];

/// The profile's rows a share can go to.
struct ProfileTaxa<'r> {
    /// The rank of each taxon's row: a unit's row (species, or the taxon its
    /// references are labelled with), or a row above species.
    rows: HashMap<u32, &'r str>,
    /// Taxid of each genome's strain row, by assembly id.
    strain_rows: HashMap<u32, u32>,
    /// Genus row of each species reported at its genus.
    at_genus: HashMap<u32, u32>,
}

impl<'r> ProfileTaxa<'r> {
    fn of(blocks: &'r [TaxonBlock], genus_members: &[(u32, u32, f64)]) -> Self {
        let mut taxa = Self {
            rows: HashMap::new(),
            strain_rows: HashMap::new(),
            at_genus: HashMap::new(),
        };
        for block in blocks {
            if let Some(row) = &block.taxon {
                taxa.rows.insert(block.taxid, row.rank.as_str());
            }
            for row in &block.genomes {
                taxa.strain_rows.insert(row.best_fit.assembly_id, row.taxid);
            }
        }
        for &(genus, species, _) in genus_members {
            if taxa.rows.contains_key(&genus) {
                taxa.at_genus.insert(species, genus);
            }
        }
        taxa
    }
}

/// How the levels share the fragments.
pub(super) struct Classifications<'a> {
    /// The fragments with candidate species, each with its read group in the
    /// second EM over the kept species (`None` without a kept candidate), and
    /// the groups' posteriors.
    pub(super) fragments: &'a [Fragment],
    pub(super) group_of: &'a [Option<usize>],
    pub(super) posteriors: &'a [Vec<(u32, f64)>],
    pub(super) genome_level: &'a HashMap<u32, SpeciesGenomes>,
    /// Species reported at their genus: (genus, species, reads).
    pub(super) genus_members: &'a [(u32, u32, f64)],
    /// Fragments placed above species: read and shares of the rows' taxa.
    pub(super) higher: &'a [(usize, Vec<(u32, f64)>)],
    /// Credited fragments: read and shares of the kept species.
    pub(super) credited: &'a [(usize, Vec<(u32, f64)>)],
}

impl Classifications<'_> {
    /// Write `path` for the profile's `blocks`, after the `header` lines;
    /// returns the fragments written.
    pub(super) fn write(
        &self,
        path: &str,
        header: &str,
        blocks: &[TaxonBlock],
        data: &MappingData,
        taxonomy: &Taxonomy,
    ) -> Result<usize> {
        let mut writer = create_classification_writer(path)?;
        writer.write_all(header.as_bytes())?;
        let labels = taxonomy.labels();
        let written = self.for_each_row(blocks, |read, shares| {
            write_row(
                &mut writer,
                &data.read_alignments[read].read_name,
                shares,
                labels,
            )
        })?;
        finish_classification_writer(writer)?;
        Ok(written)
    }

    /// Hand each written fragment's read and its shares on the profile's rows,
    /// renormalised, to `each` in read order; returns the fragments written.
    fn for_each_row<'r>(
        &self,
        blocks: &'r [TaxonBlock],
        mut each: impl FnMut(usize, &Shares<'r>) -> std::io::Result<()>,
    ) -> std::io::Result<usize> {
        let taxa = ProfileTaxa::of(blocks, self.genus_members);
        // The genome EM's posteriors of each fragment it shares, by read.
        let mut genome_shares: HashMap<usize, (u32, &Posteriors)> = HashMap::new();
        for (&species, genomes) in self.genome_level {
            for &(read, group) in &genomes.shares.members {
                genome_shares.insert(read, (species, &genomes.shares.posteriors[group]));
            }
        }
        let species_share = |shares: &mut Shares<'r>, read: usize, species: u32, share: f64| {
            if let Some(&genus) = taxa.at_genus.get(&species) {
                shares.push((genus, "genus", share));
            } else if let Some(&(_, posteriors)) =
                genome_shares.get(&read).filter(|(of, _)| *of == species)
            {
                for &(genome, posterior) in posteriors {
                    if let Some(&taxid) = taxa.strain_rows.get(&genome) {
                        shares.push((taxid, "strain", share * posterior));
                    }
                }
            } else if let Some(&rank) = taxa.rows.get(&species) {
                shares.push((species, rank, share));
            }
        };
        // The three sources hold disjoint reads. The fragments with candidate
        // species and the credited fragments come in read order; the
        // fragments placed above species are put in it.
        let mut with_species = self
            .fragments
            .iter()
            .zip(self.group_of)
            .filter_map(|(fragment, group)| group.map(|group| (fragment.read, group)))
            .peekable();
        let mut credited = self.credited.iter().peekable();
        let mut higher = self.higher.iter().collect::<Vec<_>>();
        higher.sort_unstable_by_key(|placed| placed.0);
        let mut higher = higher.into_iter().peekable();
        let mut shares: Shares = Vec::new();
        let mut written = 0;
        loop {
            let next = [
                with_species.peek().map(|f| f.0),
                credited.peek().map(|c| c.0),
                higher.peek().map(|h| h.0),
            ];
            let Some(read) = next.iter().flatten().min().copied() else {
                break;
            };
            shares.clear();
            if next[0] == Some(read) {
                let (_, group) = with_species.next().expect("peeked");
                for &(species, posterior) in &self.posteriors[group] {
                    species_share(&mut shares, read, species, posterior);
                }
            } else if next[1] == Some(read) {
                let (_, credited) = credited.next().expect("peeked");
                for &(species, share) in credited {
                    species_share(&mut shares, read, species, share);
                }
            } else {
                let (_, placed) = higher.next().expect("peeked");
                shares.extend(placed.iter().filter_map(|&(taxid, share)| {
                    taxa.rows.get(&taxid).map(|&rank| (taxid, rank, share))
                }));
            }
            if renormalise(&mut shares) {
                each(read, &shares)?;
                written += 1;
            }
        }
        Ok(written)
    }
}

/// Sum the `shares` on one row, renormalise them to 1 and order them largest
/// first (equal shares by taxid, then rank); `false` without a positive
/// share.
fn renormalise(shares: &mut Shares) -> bool {
    shares.retain(|share| share.2.is_finite() && share.2 > 0.0);
    shares.sort_by_key(|share| (share.0, share.1));
    shares.dedup_by(|later, kept| {
        let same = (later.0, later.1) == (kept.0, kept.1);
        if same {
            kept.2 += later.2;
        }
        same
    });
    let total: f64 = shares.iter().map(|share| share.2).sum();
    if total <= 0.0 {
        return false;
    }
    for share in shares.iter_mut() {
        share.2 /= total;
    }
    shares.sort_by(|a, b| b.2.total_cmp(&a.2).then(a.0.cmp(&b.0)).then(a.1.cmp(b.1)));
    true
}

/// Write one row of the file: read id, taxid and rank of the largest share,
/// the taxids, and the shares (`1` for a single one, else five decimals). The
/// taxa of a label database are written as their tokens.
fn write_row(
    out: &mut impl Write,
    read: &str,
    shares: &Shares,
    labels: Option<&LabelTaxa>,
) -> std::io::Result<()> {
    let key = |taxid| TaxonKey { taxid, labels };
    let (taxid, rank, _) = shares[0];
    write!(out, "{read}\t{}\t{rank}\t", key(taxid))?;
    for (index, share) in shares.iter().enumerate() {
        let separator = if index == 0 { "" } else { ";" };
        write!(out, "{separator}{}", key(share.0))?;
    }
    if shares.len() == 1 {
        return out.write_all(b"\t1\n");
    }
    for (index, share) in shares.iter().enumerate() {
        let separator = if index == 0 { "\t" } else { ";" };
        write!(out, "{separator}{}", format_five(share.2))?;
    }
    out.write_all(b"\n")
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::super::genomes::{StrainGenome, StrainShares};
    use super::super::profile_row;
    use super::*;
    use crate::profiler::evidence::EvidenceCoverage;

    /// Each written fragment's read and shares.
    fn written_rows<'r>(
        classifications: &Classifications,
        blocks: &'r [TaxonBlock],
    ) -> Vec<(usize, Shares<'r>)> {
        let mut rows = Vec::new();
        classifications
            .for_each_row(blocks, |read, shares| {
                rows.push((read, shares.clone()));
                Ok(())
            })
            .unwrap();
        rows
    }

    /// The file's lines, with read ids `read<read>`.
    fn lines(classifications: &Classifications, blocks: &[TaxonBlock]) -> Vec<String> {
        written_rows(classifications, blocks)
            .into_iter()
            .map(|(read, shares)| {
                let mut line = Vec::new();
                write_row(&mut line, &format!("read{read}"), &shares, None).unwrap();
                String::from_utf8(line).unwrap().trim_end().to_string()
            })
            .collect()
    }

    /// A profile row of `rank` for `taxid` on genome `GCF_<genome>`.
    fn row(taxid: u32, rank: &str, genome: u32) -> crate::profiler::output::ProfileRow {
        profile_row(
            format!("Taxon {taxid}"),
            taxid,
            rank,
            (1.0, 1.0, 1.0),
            &EvidenceCoverage::default(),
            (genome, Arc::from(format!("GCF_{genome}"))),
            (f64::NAN, f64::NAN),
        )
    }

    fn block(
        taxid: u32,
        taxon: Option<crate::profiler::output::ProfileRow>,
        genomes: Vec<crate::profiler::output::ProfileRow>,
    ) -> TaxonBlock {
        TaxonBlock {
            taxid,
            unit: taxon.as_ref().is_none_or(|row| row.rank == "species"),
            taxon,
            genomes,
            breadth: 1.0,
        }
    }

    fn fragment(read: usize) -> Fragment {
        Fragment {
            read,
            candidates: Vec::new(),
            bases: 100.0,
        }
    }

    fn strain(assembly_id: u32) -> StrainGenome {
        StrainGenome {
            assembly_id,
            reads: 1.0,
            bases: 1.0,
            mean_identity: 1.0,
            coverage: EvidenceCoverage::default(),
            asm_len: 1.0,
        }
    }

    /// The profile: species 1 (species row), species 4 with a species row
    /// and strain rows on genomes 40 (strain 400) and 41 (under the species'
    /// taxid), species 2 at genus 100, genus 100 (also a genus row of
    /// fragments no kept species takes), and family 1000. Species 3 is kept
    /// but not reported (left out).
    fn blocks() -> Vec<TaxonBlock> {
        vec![
            block(1, Some(row(1, "species", 10)), Vec::new()),
            block(
                4,
                Some(row(4, "species", 40)),
                vec![row(400, "strain", 40), row(4, "strain", 41)],
            ),
            block(100, Some(row(100, "genus", 20)), Vec::new()),
            block(1000, Some(row(1000, "family", 80)), Vec::new()),
        ]
    }

    #[test]
    fn fragments_are_labelled_with_the_profile_rows_that_count_them() {
        let fragments = (0..6).map(fragment).collect::<Vec<_>>();
        // Read 0: species 1 only. Read 1: species 1 and species 3 (left out). Read 2: species 2 (at genus 100).
        // Read 3: species 4, a fragment the genome EM shares among its genomes. Read 4: species 4, not shared by the
        // genome EM. Read 5: no kept candidate.
        let group_of = [Some(0), Some(1), Some(2), Some(3), Some(3), None];
        let posteriors = vec![
            vec![(1, 1.0)],
            vec![(1, 0.6), (3, 0.4)],
            vec![(2, 1.0)],
            vec![(4, 0.9), (1, 0.1)],
        ];
        let genome_level = HashMap::from([(
            4,
            SpeciesGenomes {
                best_fit: 40,
                mean_identity: 1.0,
                strains: vec![strain(40), strain(41)],
                shares: StrainShares {
                    members: vec![(3, 0)],
                    posteriors: vec![vec![(40, 0.75), (41, 0.25)]],
                },
            },
        )]);
        let classifications = Classifications {
            fragments: &fragments,
            group_of: &group_of,
            posteriors: &posteriors,
            genome_level: &genome_level,
            genus_members: &[(100, 2, 1.0)],
            // Read 5: genus 100. Read 6: genus 100 and genus 200 (no row), tied. Read 7: family 2000 (no row).
            // Read 9: genus 100 and family 1000.
            higher: &[
                (5, vec![(100, 1.0)]),
                (6, vec![(100, 0.6), (200, 0.4)]),
                (7, vec![(2000, 1.0)]),
                (9, vec![(100, 0.25), (1000, 0.75)]),
            ],
            // Read 8: credited to species 1 and 4.
            credited: &[(8, vec![(1, 0.25), (4, 0.75)])],
        };
        let rows = lines(&classifications, &blocks());
        assert_eq!(
            rows,
            [
                "read0\t1\tspecies\t1\t1",
                // The left-out species' share is dropped and the rest renormalised.
                "read1\t1\tspecies\t1\t1",
                "read2\t100\tgenus\t100\t1",
                // The species share split among the strain rows.
                "read3\t400\tstrain\t400;4;1\t0.67500;0.22500;0.10000",
                "read4\t4\tspecies\t4;1\t0.90000;0.10000",
                "read5\t100\tgenus\t100\t1",
                // The share on a genus without a row is dropped.
                "read6\t100\tgenus\t100\t1",
                "read8\t4\tspecies\t4;1\t0.75000;0.25000",
                "read9\t1000\tfamily\t1000;100\t0.75000;0.25000",
            ]
        );
        // The genome row on genome 41, under the species' taxid, keeps its rank.
        let blocks = blocks();
        let shares = written_rows(&classifications, &blocks);
        let read3 = &shares.iter().find(|row| row.0 == 3).unwrap().1;
        assert_eq!((read3[1].0, read3[1].1), (4, "strain"));
        assert!((read3[1].2 - 0.225).abs() < 1e-12);
    }

    #[test]
    fn shares_on_one_row_are_summed_and_renormalised() {
        let mut shares = vec![
            (100, "genus", 0.25),
            (7, "species", 0.5),
            (100, "genus", 0.25),
            (8, "species", 0.0),
        ];
        assert!(renormalise(&mut shares));
        assert_eq!(shares.len(), 2);
        assert_eq!((shares[0].0, shares[0].1), (7, "species"));
        assert!((shares[0].2 - 0.5).abs() < 1e-12 && (shares[1].2 - 0.5).abs() < 1e-12);
        // Equal shares come by taxid.
        assert_eq!(shares[1].0, 100);
        assert!(!renormalise(&mut vec![(1, "species", 0.0)]));
        let mut line = Vec::new();
        write_row(&mut line, "r", &shares, None).unwrap();
        assert_eq!(
            String::from_utf8(line).unwrap(),
            "r\t7\tspecies\t7;100\t0.50000;0.50000\n"
        );
        let mut line = Vec::new();
        write_row(&mut line, "r", &shares[..1].to_vec(), None).unwrap();
        assert_eq!(String::from_utf8(line).unwrap(), "r\t7\tspecies\t7\t1\n");
        // The names of these five fields, on the file's second line.
        assert_eq!(
            CLASSIFY_COLUMNS.join("\t"),
            "read_id\ttaxid\trank\ttaxids\tshares"
        );
    }

    #[test]
    fn a_fragment_counted_in_a_labelled_unit_s_row_carries_its_rank() {
        // Unit 100 is labelled at genus; read 0 is shared between it and species 1.
        let fragments = vec![fragment(0)];
        let posteriors = vec![vec![(100, 0.7), (1, 0.3)]];
        let blocks = vec![
            block(1, Some(row(1, "species", 10)), Vec::new()),
            TaxonBlock {
                unit: true,
                ..block(100, Some(row(100, "genus", 20)), Vec::new())
            },
        ];
        let classifications = Classifications {
            fragments: &fragments,
            group_of: &[Some(0)],
            posteriors: &posteriors,
            genome_level: &HashMap::new(),
            genus_members: &[],
            higher: &[],
            credited: &[],
        };
        let rows = lines(&classifications, &blocks);
        assert_eq!(rows, ["read0\t100\tgenus\t100;1\t0.70000;0.30000"]);
    }
}
