//! Taxa named by labels in place of NCBI taxids, for catalogues of genome bins built with
//! `metax index --no-taxdmp`.
//!
//! A taxon is its rank and label: `g:UBA7526` and `f:UBA7526` are two taxa. A label holds only
//! letters, digits, `_`, `.` and `-`. Lineages come from the taxonomy fields: every token above a
//! taxon in a field is its ancestor at that rank, and the ancestors that its descendants place
//! above it are its ancestors too. A taxon has at most one ancestor at each rank; ranks may be
//! left out (gaps). Each taxon's parent is its lowest ancestor, else the root.
//!
//! The taxa are numbered at every load from the sorted (label, rank) pairs, from [`FIRST_ID`]
//! (1 is the root), so the numbers depend only on the set of taxa. They are never printed: a
//! taxon is written as its token, `s:SGB15091`.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt;
use std::io::Write;
use std::path::Path;

use anyhow::{anyhow, bail, Context, Result};

use super::field::{rank_name, FieldTaxids, FieldTokens, PREFIXES};

/// The number of the root of a label taxonomy.
pub const ROOT_ID: u32 = 1;
/// The number of the first label taxon.
pub const FIRST_ID: u32 = 2;

/// Genomes listed per kind of problem in the error message; the problem file lists all.
const LISTED_PER_KIND: usize = 20;

/// Whether `c` may stand in a label.
fn label_char(c: char) -> bool {
    c.is_ascii_alphanumeric() || matches!(c, '_' | '.' | '-')
}

/// The taxa of a label database.
#[derive(Debug)]
pub struct LabelTaxa {
    /// The taxa by number minus [`FIRST_ID`], sorted by label, then rank.
    taxa: Vec<LabelTaxon>,
}

#[derive(Debug)]
struct LabelTaxon {
    label: Box<str>,
    /// Index of the rank in [`PREFIXES`].
    rank: u8,
    parent: u32,
}

impl LabelTaxa {
    /// The taxa of the taxonomy fields of the genomes, `(genome, field)` for each reference or
    /// genome; every problem of a label or a lineage is collected, with each genome it concerns.
    pub fn new<'a>(
        references: impl IntoIterator<Item = (&'a str, &'a str)>,
    ) -> Result<Self, LabelProblems> {
        let mut problems = LabelProblems::default();
        let mut fields: Vec<Field> = Vec::new();
        let mut slots: HashMap<&str, usize> = HashMap::new();
        let mut previous = None;
        for (genome, field) in references {
            // The references of a genome follow one another.
            if previous == Some((genome, field)) {
                continue;
            }
            previous = Some((genome, field));
            let slot = *slots.entry(field).or_insert(fields.len());
            if slot == fields.len() {
                fields.push(Field {
                    text: field,
                    tokens: FieldTokens::parse(field),
                    genomes: Vec::new(),
                });
            }
            if fields[slot].genomes.last() != Some(&genome) {
                fields[slot].genomes.push(genome);
            }
        }
        let fields: Vec<Field> = fields
            .into_iter()
            .filter(|field| match &field.tokens {
                Ok(_) => true,
                Err(error) => {
                    for genome in &field.genomes {
                        problems.push(
                            ProblemKind::Grammar,
                            genome,
                            field.text,
                            format!("{error:#}"),
                            "write the field as rank:label tokens separated by ';'".to_string(),
                        );
                    }
                    false
                }
            })
            .collect();
        check_values(&fields, &mut problems);

        let mut pairs: Vec<(&str, u8)> = fields
            .iter()
            .flat_map(|field| tokens_of(field.tokens()))
            .collect::<HashSet<_>>()
            .into_iter()
            .collect();
        pairs.sort_unstable();
        let ids: HashMap<(&str, u8), u32> = pairs
            .iter()
            .enumerate()
            .map(|(index, &pair)| (pair, FIRST_ID + index as u32))
            .collect();
        let ranks: Vec<u8> = pairs.iter().map(|&(_, rank)| rank).collect();
        let lineages = Lineages::close(&fields, &ids, &ranks);
        if !lineages.conflicts.is_empty() {
            report_conflicts(&lineages, &fields, &ids, &pairs, &mut problems);
        }
        if !problems.is_empty() {
            return Err(problems);
        }
        Ok(Self {
            taxa: pairs
                .into_iter()
                .zip(lineages.parents)
                .map(|((label, rank), parent)| LabelTaxon {
                    label: label.into(),
                    rank,
                    parent,
                })
                .collect(),
        })
    }

    pub fn len(&self) -> usize {
        self.taxa.len()
    }

    pub fn is_empty(&self) -> bool {
        self.taxa.is_empty()
    }

    fn taxon(&self, id: u32) -> Option<&LabelTaxon> {
        self.taxa.get(id.checked_sub(FIRST_ID)? as usize)
    }

    /// The prefix and label of taxon `id`.
    pub fn token(&self, id: u32) -> Option<(char, &str)> {
        self.taxon(id)
            .map(|taxon| (PREFIXES[taxon.rank as usize], &*taxon.label))
    }

    /// The number of the taxon with `prefix` and `label`.
    pub fn id(&self, prefix: char, label: &str) -> Option<u32> {
        let rank = PREFIXES.iter().position(|&known| known == prefix)? as u8;
        self.taxa
            .binary_search_by(|taxon| (&*taxon.label, taxon.rank).cmp(&(label, rank)))
            .ok()
            .map(|index| FIRST_ID + index as u32)
    }

    /// The number of the taxon written as `key`, `prefix:label`.
    pub fn id_of_key(&self, key: &str) -> Option<u32> {
        let (prefix, label) = key.split_once(':')?;
        let mut chars = prefix.chars();
        match (chars.next(), chars.next()) {
            (Some(prefix), None) => self.id(prefix, label),
            _ => None,
        }
    }

    /// The numbers of the strain and terminal taxa of a taxonomy `field` of the database.
    pub fn taxids(&self, field: &str) -> Result<FieldTaxids> {
        let tokens = FieldTokens::parse(field)?;
        let id = |(prefix, label): (char, &str)| {
            self.id(prefix, label)
                .ok_or_else(|| anyhow!("taxon {prefix}:{label} is not a taxon of the database"))
        };
        let (terminal_prefix, terminal) = tokens.terminal();
        Ok(FieldTaxids {
            strain: tokens.strain().map(|label| id(('t', label))).transpose()?,
            terminal: id((terminal_prefix, terminal))?,
            terminal_prefix,
        })
    }

    /// Each taxon: number, parent, rank name and label.
    pub fn nodes(&self) -> impl Iterator<Item = (u32, u32, &'static str, &str)> {
        self.taxa.iter().enumerate().map(|(index, taxon)| {
            (
                FIRST_ID + index as u32,
                taxon.parent,
                rank_name(PREFIXES[taxon.rank as usize]).expect("a known prefix"),
                &*taxon.label,
            )
        })
    }
}

/// A distinct taxonomy field, with the genomes that hold it.
struct Field<'a> {
    text: &'a str,
    tokens: Result<FieldTokens<'a>>,
    genomes: Vec<&'a str>,
}

impl<'a> Field<'a> {
    fn tokens(&self) -> &FieldTokens<'a> {
        self.tokens
            .as_ref()
            .expect("fields that do not parse are set aside")
    }
}

/// A taxon as the outputs write it: its NCBI taxid, or its token `prefix:label` in a label
/// database.
#[derive(Clone, Copy)]
pub struct TaxonKey<'a> {
    pub(crate) taxid: u32,
    pub(crate) labels: Option<&'a LabelTaxa>,
}

impl fmt::Display for TaxonKey<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.labels.and_then(|labels| labels.token(self.taxid)) {
            Some((prefix, label)) => write!(f, "{prefix}:{label}"),
            None => fmt::Display::fmt(&self.taxid, f),
        }
    }
}

/// The taxon written as `key` ([`TaxonKey`]): an NCBI taxid, or a token of `labels`.
pub fn taxid_of_key(key: &str, labels: Option<&LabelTaxa>) -> Option<u32> {
    match labels {
        Some(labels) => labels.id_of_key(key),
        None => key.parse().ok(),
    }
}

/// The (label, rank) pairs of a field's tokens with a label.
fn tokens_of<'a>(tokens: &FieldTokens<'a>) -> impl Iterator<Item = (&'a str, u8)> {
    tokens
        .iter()
        .filter(|(_, label)| !label.is_empty())
        .map(|(prefix, label)| (label, rank_index(prefix)))
}

fn rank_index(prefix: char) -> u8 {
    PREFIXES
        .iter()
        .position(|&known| known == prefix)
        .expect("a parsed prefix") as u8
}

/// The empty values and the labels with other characters than [`label_char`], with a
/// replacement for each; and a FASTA that holds both numbers and labels.
fn check_values(fields: &[Field], problems: &mut LabelProblems) {
    // The replacement of each label with other characters.
    let mut replacements: BTreeMap<(u8, &str), String> = BTreeMap::new();
    let mut numeric: Vec<(&Field, String)> = Vec::new();
    let mut labelled = 0usize;
    for field in fields {
        let mut numbers = Vec::new();
        for (prefix, label) in field.tokens().iter() {
            if label.is_empty() {
                for genome in &field.genomes {
                    problems.push(
                        ProblemKind::Empty,
                        genome,
                        &format!("{prefix}:"),
                        "the token has no label".to_string(),
                        "give it a label, or leave the token out".to_string(),
                    );
                }
            } else if label.bytes().all(|byte| byte.is_ascii_digit()) {
                numbers.push(format!("{prefix}:{label}"));
            } else {
                labelled += 1;
                if !label.chars().all(label_char) {
                    replacements
                        .entry((rank_index(prefix), label))
                        .or_insert_with(|| replacement(label));
                }
            }
        }
        if !numbers.is_empty() {
            numeric.push((field, numbers.join(";")));
        }
    }
    if labelled > 0 {
        for (field, numbers) in numeric {
            for genome in &field.genomes {
                problems.push(
                    ProblemKind::Mixed,
                    genome,
                    &numbers,
                    "a number among the labels of other genomes".to_string(),
                    "give the taxon a label (a database of NCBI taxids is built without --no-taxdmp)"
                        .to_string(),
                );
            }
        }
    }
    if replacements.is_empty() {
        return;
    }
    // Labels that share a replacement at one rank, with the labels already written so.
    let mut meeting: HashMap<(u8, &str), BTreeSet<&str>> = HashMap::new();
    for (&(rank, label), replaced) in &replacements {
        meeting.entry((rank, replaced)).or_default().insert(label);
    }
    for field in fields {
        for (label, rank) in tokens_of(field.tokens()) {
            if let Some(labels) = meeting.get_mut(&(rank, label)) {
                labels.insert(label);
            }
        }
    }
    for field in fields {
        for (prefix, label) in field.tokens().iter() {
            let rank = rank_index(prefix);
            let Some(replaced) = replacements.get(&(rank, label)) else {
                continue;
            };
            // The replacement may already be a label, or replace other labels too: the same
            // taxon is written alike, another taxon needs a label of its own.
            let meets = &meeting[&(rank, replaced.as_str())];
            let mut met = Vec::new();
            if meets.contains(replaced.as_str()) {
                met.push("is the label of other genomes".to_string());
            }
            let alike = meets
                .iter()
                .filter(|&&other| other != label && other != replaced)
                .map(|other| format!("'{prefix}:{other}'"))
                .collect::<Vec<_>>();
            if !alike.is_empty() {
                met.push(format!("would also replace {}", alike.join(", ")));
            }
            let fix = if replaced.is_empty() {
                "choose a label of letters, digits, '_', '.' and '-'".to_string()
            } else if met.is_empty() {
                format!("write it {prefix}:{replaced}")
            } else {
                format!(
                    "{prefix}:{replaced} {}: write it so if it is the same taxon, else choose a label of its own",
                    met.join(" and ")
                )
            };
            let problem = format!("the label holds {}", other_chars(label));
            for genome in &field.genomes {
                problems.push(
                    ProblemKind::Characters,
                    genome,
                    &format!("{prefix}:{label}"),
                    problem.clone(),
                    fix.clone(),
                );
            }
        }
    }
}

/// `label` with each run of characters other than [`label_char`] replaced by one `_`, and no
/// `_` at either end.
fn replacement(label: &str) -> String {
    let mut replaced = String::with_capacity(label.len());
    for c in label.chars() {
        if label_char(c) {
            replaced.push(c);
        } else if !replaced.ends_with('_') {
            replaced.push('_');
        }
    }
    replaced.trim_matches('_').to_string()
}

/// The characters of `label` that a label may not hold, in words.
fn other_chars(label: &str) -> String {
    let mut seen = Vec::new();
    for c in label.chars().filter(|&c| !label_char(c)) {
        if !seen.contains(&c) {
            seen.push(c);
        }
    }
    seen.iter()
        .map(|&c| match c {
            ' ' => "a space".to_string(),
            '\t' => "a tab".to_string(),
            c if c.is_whitespace() || c.is_control() => format!("U+{:04X}", c as u32),
            c => format!("'{c}'"),
        })
        .collect::<Vec<_>>()
        .join(", ")
}

/// The lineages of the taxa, closed over what descendants imply.
struct Lineages {
    /// The parent of each taxon, by number minus [`FIRST_ID`].
    parents: Vec<u32>,
    /// Taxa with more than one ancestor at a rank: (taxon, rank) and the ancestors.
    conflicts: BTreeMap<(u32, u8), BTreeSet<u32>>,
}

impl Lineages {
    /// Gather each taxon's ancestor at every rank from the fields, then, from the lowest rank
    /// up, hand each taxon's ancestors above its parent on to the parent.
    fn close(fields: &[Field], ids: &HashMap<(&str, u8), u32>, ranks: &[u8]) -> Self {
        // The ancestor of each taxon at each rank; 0 for none.
        let mut above = vec![[0u32; PREFIXES.len()]; ranks.len()];
        let mut conflicts: BTreeMap<(u32, u8), BTreeSet<u32>> = BTreeMap::new();
        let mut set = |above: &mut [[u32; PREFIXES.len()]], taxon: u32, rank: u8, ancestor: u32| {
            let slot = &mut above[(taxon - FIRST_ID) as usize][rank as usize];
            if *slot == 0 {
                *slot = ancestor;
            } else if *slot != ancestor {
                let found = conflicts.entry((taxon, rank)).or_default();
                found.insert(*slot);
                found.insert(ancestor);
            }
        };
        for field in fields {
            let taxa: Vec<(u32, u8)> = tokens_of(field.tokens())
                .map(|(label, rank)| (ids[&(label, rank)], rank))
                .collect();
            // Most specific first: each token's ancestors are the tokens after it.
            for (index, &(taxon, _)) in taxa.iter().enumerate() {
                for &(ancestor, rank) in &taxa[index + 1..] {
                    set(&mut above, taxon, rank, ancestor);
                }
            }
        }
        let mut parents = vec![ROOT_ID; ranks.len()];
        // Most specific rank first, so that a taxon has all it inherits before it hands on.
        let mut by_rank: Vec<u32> = (FIRST_ID..FIRST_ID + ranks.len() as u32).collect();
        by_rank.sort_by_key(|&taxon| ranks[(taxon - FIRST_ID) as usize]);
        for taxon in by_rank {
            let index = (taxon - FIRST_ID) as usize;
            let ancestors = above[index];
            let Some(parent_rank) = ancestors.iter().position(|&ancestor| ancestor != 0) else {
                continue;
            };
            let parent = ancestors[parent_rank];
            parents[index] = parent;
            for (rank, &ancestor) in ancestors.iter().enumerate().skip(parent_rank + 1) {
                if ancestor != 0 {
                    set(&mut above, parent, rank as u8, ancestor);
                }
            }
        }
        Self { parents, conflicts }
    }
}

/// List each genome whose field takes part in a conflict: its most specific taxon lies within
/// the taxon with two ancestors at a rank, and the field names one of them there.
fn report_conflicts(
    lineages: &Lineages,
    fields: &[Field],
    ids: &HashMap<(&str, u8), u32>,
    pairs: &[(&str, u8)],
    problems: &mut LabelProblems,
) {
    let key = |id: u32| {
        let (label, rank) = pairs[(id - FIRST_ID) as usize];
        format!("{}:{label}", PREFIXES[rank as usize])
    };
    let mut at: HashMap<u32, Vec<(u8, &BTreeSet<u32>)>> = HashMap::new();
    for (&(taxon, rank), ancestors) in &lineages.conflicts {
        at.entry(taxon).or_default().push((rank, ancestors));
    }
    for field in fields {
        let mut taxa = [0u32; PREFIXES.len()];
        for (label, rank) in tokens_of(field.tokens()) {
            taxa[rank as usize] = ids[&(label, rank)];
        }
        let Some(&lowest) = taxa.iter().find(|&&id| id != 0) else {
            continue;
        };
        let mut taxon = lowest;
        while taxon != ROOT_ID {
            for &(rank, ancestors) in at.get(&taxon).into_iter().flatten() {
                let here = taxa[rank as usize];
                if !ancestors.contains(&here) {
                    continue;
                }
                let through = if taxon == lowest {
                    String::new()
                } else {
                    format!(" (through {})", key(lowest))
                };
                let others = ancestors
                    .iter()
                    .filter(|&&other| other != here)
                    .map(|&other| key(other))
                    .collect::<Vec<_>>()
                    .join(", ");
                let problem = format!(
                    "lies under {} here{through}, under {others} in other genomes",
                    key(here)
                );
                let fix = format!(
                    "give {} one {}: in all genomes, or leave the rank out where it is not known (gaps are allowed); different taxa that share a label at one rank need labels of their own",
                    key(taxon),
                    PREFIXES[rank as usize]
                );
                for genome in &field.genomes {
                    problems.push(
                        ProblemKind::Hierarchy,
                        genome,
                        &key(taxon),
                        problem.clone(),
                        fix.clone(),
                    );
                }
            }
            taxon = lineages.parents[(taxon - FIRST_ID) as usize];
        }
    }
}

/// The kinds of problem of a label FASTA, in the order they are reported.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum ProblemKind {
    Grammar,
    Empty,
    Characters,
    Mixed,
    Hierarchy,
}

impl ProblemKind {
    fn as_str(self) -> &'static str {
        match self {
            Self::Grammar => "grammar",
            Self::Empty => "empty",
            Self::Characters => "characters",
            Self::Mixed => "mixed",
            Self::Hierarchy => "hierarchy",
        }
    }

    /// The rule broken, in words.
    fn rule(self) -> &'static str {
        match self {
            Self::Grammar => "a taxonomy field is rank:label tokens separated by ';', one per rank",
            Self::Empty => "every token names a label",
            Self::Characters => {
                "a label holds only letters, digits, '_', '.' and '-' (runs of other characters are best replaced by one '_', none at the ends)"
            }
            Self::Mixed => {
                "a label database names every taxon by a label, or every taxon by a number"
            }
            Self::Hierarchy => {
                "each taxon (rank and label) has at most one ancestor at each rank, over all genomes and what their lineages imply"
            }
        }
    }
}

/// A problem of one genome's taxonomy field.
#[derive(Debug)]
pub struct LabelProblem {
    pub kind: ProblemKind,
    pub genome: String,
    pub token: String,
    pub problem: String,
    pub fix: String,
}

/// The problems of a label FASTA, in the order found.
#[derive(Debug, Default)]
pub struct LabelProblems(Vec<LabelProblem>);

impl LabelProblems {
    fn push(&mut self, kind: ProblemKind, genome: &str, token: &str, problem: String, fix: String) {
        self.0.push(LabelProblem {
            kind,
            genome: genome.to_string(),
            token: token.to_string(),
            problem,
            fix,
        });
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn iter(&self) -> impl Iterator<Item = &LabelProblem> {
        self.0.iter()
    }

    /// The problems grouped by kind.
    fn grouped(&self) -> BTreeMap<ProblemKind, Vec<&LabelProblem>> {
        let mut groups: BTreeMap<ProblemKind, Vec<&LabelProblem>> = BTreeMap::new();
        for problem in &self.0 {
            groups.entry(problem.kind).or_default().push(problem);
        }
        groups
    }

    /// Write every problem to `path`: kind, genome, token, problem and fix.
    pub fn write_tsv(&self, path: &Path) -> Result<()> {
        let mut out = std::io::BufWriter::new(
            std::fs::File::create(path)
                .with_context(|| format!("failed to create {}", path.display()))?,
        );
        writeln!(out, "kind\tgenome\ttoken\tproblem\tfix")?;
        for (kind, problems) in self.grouped() {
            for problem in problems {
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}\t{}",
                    kind.as_str(),
                    problem.genome,
                    problem.token.escape_default(),
                    problem.problem,
                    problem.fix
                )?;
            }
        }
        out.flush()
            .with_context(|| format!("failed to write {}", path.display()))
    }

    /// Fail with the problems grouped by kind: the rule, and up to [`LISTED_PER_KIND`] genomes
    /// with the problem and its fix.
    pub fn fail<T>(&self, listed_in: Option<&Path>) -> Result<T> {
        let counted = |n: usize| match n {
            1 => "1 problem".to_string(),
            n => format!("{n} problems"),
        };
        let mut message = format!(
            "{} in the taxonomy labels of the reference FASTA",
            counted(self.len())
        );
        for (kind, problems) in self.grouped() {
            message.push_str(&format!(
                "\n\n{} ({}): {}",
                kind.as_str(),
                counted(problems.len()),
                kind.rule()
            ));
            for problem in problems.iter().take(LISTED_PER_KIND) {
                message.push_str(&format!(
                    "\n  {} {}: {}; {}",
                    problem.genome,
                    problem.token.escape_default(),
                    problem.problem,
                    problem.fix
                ));
            }
            if problems.len() > LISTED_PER_KIND {
                message.push_str(&format!(
                    "\n  ... {} more",
                    problems.len() - LISTED_PER_KIND
                ));
            }
        }
        if let Some(path) = listed_in {
            message.push_str(&format!(
                "\n\nAll problems are listed in {}",
                path.display()
            ));
        }
        bail!(message)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::taxonomy::Taxonomy;
    use std::sync::Arc;

    fn taxa(fields: &[(&str, &str)]) -> LabelTaxa {
        LabelTaxa::new(fields.iter().copied()).unwrap()
    }

    fn problems(fields: &[(&str, &str)]) -> Vec<(ProblemKind, String, String, String, String)> {
        LabelTaxa::new(fields.iter().copied())
            .unwrap_err()
            .iter()
            .map(|p| {
                (
                    p.kind,
                    p.genome.clone(),
                    p.token.clone(),
                    p.problem.clone(),
                    p.fix.clone(),
                )
            })
            .collect()
    }

    /// The lineage of `key` as tokens, the taxon first, without the root.
    fn lineage(taxa: &LabelTaxa, key: &str) -> Vec<String> {
        let mut id = taxa.id_of_key(key).unwrap();
        let mut keys = Vec::new();
        while id != ROOT_ID {
            let (prefix, label) = taxa.token(id).unwrap();
            keys.push(format!("{prefix}:{label}"));
            id = taxa.taxon(id).unwrap().parent;
        }
        keys
    }

    #[test]
    fn a_taxon_is_its_rank_and_label_and_its_lineage_spans_genomes() {
        let taxa = taxa(&[
            (
                "A",
                "d:Bacteria;p:Firmicutes;o:Clostridiales;f:FGB1;g:GGB1;s:SGB1",
            ),
            (
                "A",
                "d:Bacteria;p:Firmicutes;o:Clostridiales;f:FGB1;g:GGB1;s:SGB1",
            ),
            // A bin alone, a genus row-less gap, and a genus named like its family.
            ("B", "s:SGB1"),
            ("C", "t:C1;s:SGB2;f:FGB1"),
            ("D", "d:Bacteria;g:FGB1;s:SGB3"),
        ]);
        assert_eq!(
            lineage(&taxa, "s:SGB1"),
            [
                "s:SGB1",
                "g:GGB1",
                "f:FGB1",
                "o:Clostridiales",
                "p:Firmicutes",
                "d:Bacteria"
            ]
        );
        // The family's lineage comes from genome A.
        assert_eq!(
            lineage(&taxa, "t:C1"),
            [
                "t:C1",
                "s:SGB2",
                "f:FGB1",
                "o:Clostridiales",
                "p:Firmicutes",
                "d:Bacteria"
            ]
        );
        assert_eq!(lineage(&taxa, "s:SGB3"), ["s:SGB3", "g:FGB1", "d:Bacteria"]);
        assert_ne!(taxa.id_of_key("g:FGB1"), taxa.id_of_key("f:FGB1"));
        // Numbers follow the sorted (label, rank) pairs.
        assert_eq!(taxa.id_of_key("d:Bacteria"), Some(FIRST_ID));
        assert_eq!(taxa.id_of_key("t:C1"), Some(FIRST_ID + 1));
        assert_eq!(taxa.len(), 10);
        assert_eq!(taxa.id_of_key("s:SGB9"), None);
        assert_eq!(taxa.id_of_key("SGB1"), None);
        let field = taxa.taxids("t:C1;s:SGB2;f:FGB1").unwrap();
        assert_eq!(field.strain, taxa.id_of_key("t:C1"));
        assert_eq!(field.terminal, taxa.id_of_key("s:SGB2").unwrap());
        assert_eq!(field.terminal_prefix, 's');
        assert_eq!(taxa.taxids("g:GGB1").unwrap().terminal_prefix, 'g');
        assert!(taxa.taxids("s:SGB9").is_err());
    }

    #[test]
    fn token_order_is_free() {
        let forward = taxa(&[
            ("A", "d:Bacteria;p:P1;c:C1;o:O1;f:F1;g:G1;s:S1"),
            ("B", "t:T2;s:S2;g:G1"),
        ]);
        let reversed = taxa(&[
            ("A", "s:S1;g:G1;f:F1;o:O1;c:C1;p:P1;d:Bacteria"),
            ("B", "g:G1;s:S2;t:T2"),
        ]);
        let nodes = |taxa: &LabelTaxa| {
            taxa.nodes()
                .map(|(id, parent, rank, label)| (id, parent, rank, label.to_string()))
                .collect::<Vec<_>>()
        };
        assert_eq!(nodes(&forward), nodes(&reversed));
    }

    #[test]
    fn a_placeholder_label_repeated_down_a_lineage_is_one_taxon_per_rank() {
        let fixture = "d:Bacteria;p:Bacteria_unclassified;c:Bacteria_unclassified;o:Bacteria_unclassified;f:Bacteria_unclassified;g:GGB1;s:SGB1";
        let taxa = taxa(&[("A", fixture), ("B", "s:SGB2;g:GGB1")]);
        assert_eq!(
            lineage(&taxa, "s:SGB2"),
            [
                "s:SGB2",
                "g:GGB1",
                "f:Bacteria_unclassified",
                "o:Bacteria_unclassified",
                "c:Bacteria_unclassified",
                "p:Bacteria_unclassified",
                "d:Bacteria"
            ]
        );
        // The placeholder under another phylum is a second parent of c:Bacteria_unclassified.
        let found = problems(&[
            ("A", fixture),
            (
                "B",
                "d:Bacteria;p:Firmicutes;c:Bacteria_unclassified;g:GGB2;s:SGB2",
            ),
        ]);
        assert_eq!(found.len(), 2);
        assert!(found.iter().all(|p| p.0 == ProblemKind::Hierarchy
            && p.2 == "c:Bacteria_unclassified"
            && p.4.contains("leave the rank out")));
        assert_eq!(
            found[0].3,
            "lies under p:Bacteria_unclassified here (through s:SGB1), under p:Firmicutes in other genomes"
        );
        assert_eq!(found[1].1, "B");
    }

    #[test]
    fn a_taxon_with_two_ancestors_at_a_rank_lists_every_genome_involved() {
        let found = problems(&[
            ("A", "g:G1;s:S1"),
            ("B", "g:G2;s:S1"),
            ("C", "g:G2;s:S1"),
            ("D", "g:G1;s:S2"),
        ]);
        let genomes = found.iter().map(|p| p.1.as_str()).collect::<Vec<_>>();
        assert_eq!(genomes, ["A", "B", "C"]);
        assert!(found.iter().all(|p| p.2 == "s:S1"));
        assert_eq!(
            found[0].3,
            "lies under g:G1 here, under g:G2 in other genomes"
        );
        assert_eq!(
            found[1].3,
            "lies under g:G2 here, under g:G1 in other genomes"
        );
    }

    #[test]
    fn ancestors_that_descendants_imply_must_agree() {
        // S1 lies in G1 (A) and in F2 (B), so G1 lies in F2; C puts G1 in F1.
        let found = problems(&[("A", "s:S1;g:G1"), ("B", "s:S1;f:F2"), ("C", "g:G1;f:F1")]);
        assert_eq!(found.len(), 2, "{found:?}");
        assert!(found.iter().all(|p| p.2 == "g:G1"));
        assert_eq!(
            found
                .iter()
                .map(|p| (p.1.as_str(), p.3.as_str()))
                .collect::<Vec<_>>(),
            [
                (
                    "B",
                    "lies under f:F2 here (through s:S1), under f:F1 in other genomes"
                ),
                ("C", "lies under f:F1 here, under f:F2 in other genomes"),
            ]
        );
        // Gaps that agree are fine.
        let taxa = taxa(&[("A", "s:S1;g:G1"), ("B", "s:S1;f:F1"), ("C", "g:G1;f:F1")]);
        assert_eq!(lineage(&taxa, "s:S1"), ["s:S1", "g:G1", "f:F1"]);
        // A strain has one species.
        let found = problems(&[("A", "t:T1;s:S1"), ("B", "t:T1;s:S2")]);
        assert_eq!(found.len(), 2);
        assert_eq!(found[0].2, "t:T1");
    }

    #[test]
    fn labels_with_other_characters_get_a_replacement_and_collisions_are_named() {
        assert_eq!(replacement("Escherichia coli"), "Escherichia_coli");
        assert_eq!(replacement(" a: b|c "), "a_b_c");
        assert_eq!(replacement("_a b_"), "a_b");
        assert_eq!(replacement("?!"), "");
        let found = problems(&[
            ("A", "g:Escherichia;s:Escherichia coli"),
            ("B", "s:Escherichia_coli"),
            ("C", "s:SGB 7"),
            ("D", "s:SGB:7"),
            ("E", "s:x\ty"),
            ("F", "s:"),
            ("G", "s:??"),
        ]);
        let by = |genome: &str| found.iter().find(|p| p.1 == genome).unwrap();
        assert_eq!(by("A").0, ProblemKind::Characters);
        assert_eq!(by("A").3, "the label holds a space");
        assert_eq!(
            by("A").4,
            "s:Escherichia_coli is the label of other genomes: write it so if it is the same taxon, else choose a label of its own"
        );
        assert_eq!(
            by("C").4,
            "s:SGB_7 would also replace 's:SGB:7': write it so if it is the same taxon, else choose a label of its own"
        );
        assert!(by("D").4.contains("would also replace 's:SGB 7'"));
        assert_eq!(by("D").3, "the label holds ':'");
        assert_eq!(by("E").3, "the label holds a tab");
        assert_eq!(by("E").4, "write it s:x_y");
        assert_eq!(by("F").0, ProblemKind::Empty);
        assert_eq!(by("F").2, "s:");
        assert!(by("G").4.starts_with("choose a label"));
        assert!(!found.iter().any(|p| p.1 == "B"));
    }

    #[test]
    fn numbers_among_labels_are_rejected_and_numbers_alone_are_labels() {
        let found = problems(&[("A", "s:SGB1"), ("B", "t:5;s:562"), ("C", "g:561;s:SGB2")]);
        assert_eq!(
            found
                .iter()
                .map(|p| (p.0, p.1.as_str(), p.2.as_str()))
                .collect::<Vec<_>>(),
            [
                (ProblemKind::Mixed, "B", "t:5;s:562"),
                (ProblemKind::Mixed, "C", "g:561")
            ]
        );
        let taxa = taxa(&[("A", "s:562;g:561"), ("B", "s:1280")]);
        assert_eq!(lineage(&taxa, "s:562"), ["s:562", "g:561"]);
    }

    #[test]
    fn the_report_groups_problems_by_kind_and_lists_them_all_in_a_file() {
        let fields = (0..25)
            .map(|i| (format!("G{i}"), format!("s:bin {i}")))
            .chain([("H".to_string(), "s:".to_string())])
            .collect::<Vec<_>>();
        let found =
            LabelTaxa::new(fields.iter().map(|(g, f)| (g.as_str(), f.as_str()))).unwrap_err();
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("db.label_problems.tsv");
        found.write_tsv(&path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert_eq!(text.lines().count(), 27);
        assert!(text.starts_with("kind\tgenome\ttoken\tproblem\tfix\nempty\tH\ts:\t"));
        let message = format!("{:#}", found.fail::<()>(Some(&path)).unwrap_err());
        assert!(message.starts_with("26 problems in the taxonomy labels"));
        assert!(message.contains("\n\nempty (1 problem): every token names a label"));
        assert!(message.contains("\n\ncharacters (25 problems): a label holds only"));
        assert!(message.contains("\n  G0 s:bin 0: the label holds a space; write it s:bin_0"));
        assert!(message.contains("\n  ... 5 more"));
        assert!(message.ends_with(&format!("All problems are listed in {}", path.display())));
    }

    #[test]
    fn a_label_taxonomy_ranks_names_and_writes_its_taxa() {
        let labels = Arc::new(taxa(&[
            ("A", "d:Bacteria;k:Bacillati;g:G1;s:S1"),
            ("B", "d:Viruses;s:V1"),
        ]));
        let taxonomy = Taxonomy::from_labels(Arc::clone(&labels));
        let s1 = labels.id('s', "S1").unwrap();
        assert_eq!(taxonomy.get_name(s1), Some("S1"));
        assert_eq!(taxonomy.get_rank(s1), Some("species"));
        assert_eq!(
            taxonomy
                .get_parents(s1)
                .into_iter()
                .map(|(_, name, rank)| format!("{rank} {name}"))
                .collect::<Vec<_>>(),
            [
                "species S1",
                "genus G1",
                "kingdom Bacillati",
                "domain Bacteria",
                "no rank root"
            ]
        );
        assert_eq!(taxonomy.key(s1).to_string(), "s:S1");
        assert_eq!(taxonomy.key(ROOT_ID).to_string(), "1");
        assert_eq!(taxid_of_key("s:S1", Some(&labels)), Some(s1));
        assert_eq!(taxid_of_key("562", None), Some(562));
        assert_eq!(
            taxonomy.domain_taxa(),
            [labels.id('d', "Viruses"), labels.id('d', "Bacteria"), None]
        );
    }
}
