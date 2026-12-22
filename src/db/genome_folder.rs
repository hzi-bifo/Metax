//! A folder of genomes with their GTDB-Tk classification, the input of
//! `metax index --genomes DIR --gtdbtk DIR` in place of a reference FASTA.
//!
//! The folder holds one FASTA per genome. A genome's name is the `user_genome`
//! of GTDB-Tk's summary tables, the file name without its extension. The
//! genomes are read as one FASTA in the order of their file names, several files
//! at a time ([`FolderReader`]), with the headers `genome|contig|labels` made on
//! the way ([`GenomeReader`]): the contig is the first word of the record's
//! header, the labels are the GTDB lineage ([`labels_of`]). No combined file is
//! written.
//!
//! The files and tables are checked before any sequence is indexed
//! ([`GenomeFolder::new`]). A genome that cannot be used is left out and
//! listed with the reason ([`LeftOut`]); an input that contradicts itself is an
//! error.

use std::collections::{BTreeSet, HashMap, HashSet, VecDeque};
use std::fmt;
use std::fs;
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{sync_channel, Receiver};
use std::sync::Arc;

use anyhow::{bail, Context, Result};
use rayon::prelude::*;

use super::open_text_reader;

/// The extensions of genome files that are always read, plain or with `.gz`.
const EXTENSIONS: [&str; 3] = ["fna", "fa", "fasta"];
/// Bytes that a reading thread hands over at a time, and how many such blocks of a
/// genome wait to be taken: what is read ahead stays small for any genome size.
const BLOCK: usize = 1 << 18;
const BLOCKS_AHEAD: usize = 4;
/// Genomes read at the same time at most: more only compete for the disk.
const MAX_READERS: usize = 32;
/// How many left-out genomes are named on the screen; the table names all.
const NAMED_ON_SCREEN: usize = 20;

/// The reference sequences to index.
#[derive(Clone, Debug)]
pub enum ReferenceSource {
    /// A reference FASTA with Metax headers.
    Fasta(PathBuf),
    /// Genomes in a folder with their GTDB-Tk classification.
    Genomes(GenomeFolder),
}

impl ReferenceSource {
    /// The sequences as one FASTA with Metax headers.
    pub(super) fn open(&self) -> Result<Box<dyn BufRead + Send>> {
        match self {
            Self::Fasta(path) => Ok(Box::new(BufReader::new(open_text_reader(path)?))),
            Self::Genomes(folder) => Ok(folder.open()),
        }
    }
}

impl From<&str> for ReferenceSource {
    fn from(fasta: &str) -> Self {
        Self::Fasta(PathBuf::from(fasta))
    }
}

impl fmt::Display for ReferenceSource {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Fasta(path) => write!(f, "{}", path.display()),
            Self::Genomes(folder) => write!(f, "the genomes of {}", folder.dir.display()),
        }
    }
}

/// The genomes of a folder that GTDB-Tk classified, in file name order.
#[derive(Clone, Debug)]
pub struct GenomeFolder {
    dir: PathBuf,
    genomes: Arc<[Genome]>,
    /// Files read at the same time.
    readers: usize,
    left_out: LeftOut,
}

#[derive(Debug)]
struct Genome {
    name: String,
    path: PathBuf,
    /// The taxonomy field of its headers.
    labels: String,
}

/// The genomes of the folder and the tables that are not indexed, each with
/// the reason.
#[derive(Clone, Debug, Default)]
struct LeftOut(Vec<(String, String)>);

impl GenomeFolder {
    /// The genomes of the folder `dir` that the GTDB-Tk results `gtdbtk`
    /// (output folders or summary tables) classify, and those left out. Files
    /// with one of [`EXTENSIONS`] or of `extensions` are genomes. `threads`
    /// files are read at the same time.
    pub fn new(
        dir: &Path,
        gtdbtk: &[PathBuf],
        extensions: &[String],
        threads: usize,
    ) -> Result<Self> {
        let readers = threads.clamp(1, MAX_READERS);
        let tables = summary_tables(gtdbtk)?;
        let lineages = read_tables(&tables)?;
        let files = genome_files(dir, &lineages, extensions)?;
        let mut left_out = LeftOut::default();
        let mut genomes = Vec::new();
        let mut names_of_labels: HashMap<String, String> = HashMap::new();
        let mut found: HashSet<&str> = HashSet::new();
        let first_bytes = in_parallel(readers, &files, |(_, path)| first_byte(path))?;
        for ((name, path), first) in files.into_iter().zip(first_bytes) {
            let Some((known, lineage)) = lineages.get_key_value(&name) else {
                left_out.add(&name, "not in the GTDB-Tk tables");
                continue;
            };
            found.insert(known);
            let labels = labels_of(lineage, &mut names_of_labels)
                .with_context(|| format!("GTDB-Tk's classification of genome {name}"))?;
            let Some(labels) = labels else {
                left_out.add(&name, &format!("GTDB-Tk: {lineage}"));
                continue;
            };
            match first? {
                None => left_out.add(&name, "its file holds no sequence"),
                Some(b'>') => genomes.push(Genome { name, path, labels }),
                Some(_) => bail!("{} is not a FASTA file", path.display()),
            }
        }
        if genomes.is_empty() {
            bail!(
                "no genome of {} is in the GTDB-Tk tables ({}): their column user_genome must hold the file names \
                 without extension (files ending in .fna, .fa or .fasta, plain or with .gz, are read; -x adds \
                 other extensions)",
                dir.display(),
                paths_in_words(&tables)
            );
        }
        let mut without_file = lineages
            .keys()
            .filter(|name| !found.contains(name.as_str()))
            .collect::<Vec<_>>();
        without_file.sort_unstable();
        for name in without_file {
            left_out.add(name, "in the GTDB-Tk tables, but without a file");
        }
        Ok(Self {
            dir: dir.to_path_buf(),
            genomes: genomes.into(),
            readers,
            left_out,
        })
    }

    /// Name the input and the genomes left out: the first of them on the
    /// screen, unless `quiet`, and all in `<output>.left_out.tsv`.
    pub(super) fn report(&self, output: &Path, quiet: bool) -> Result<()> {
        if !quiet {
            eprintln!(
                "[index] genomes of {} with a GTDB-Tk classification: {}",
                self.dir.display(),
                self.genomes.len()
            );
        }
        self.left_out.report(output, quiet)
    }

    /// The genomes as one FASTA with the headers `genome|contig|labels`.
    fn open(&self) -> Box<dyn BufRead + Send> {
        Box::new(FolderReader {
            genomes: Arc::clone(&self.genomes),
            readers: self.readers,
            next: 0,
            ahead: VecDeque::new(),
            block: Vec::new(),
            read: 0,
        })
    }

    /// `scan` of the FASTA of each genome, as [`Self::open`] gives it, in
    /// genome order, several genomes at a time; the first error in this order.
    pub(super) fn scan<T: Send>(
        &self,
        scan: impl Fn(GenomeReader) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        in_parallel(self.readers, &self.genomes, |genome| {
            scan(GenomeReader::new(genome)?)
        })?
        .into_iter()
        .collect()
    }
}

/// `work` on each of `items` on `threads` threads, in the order of the items.
fn in_parallel<I: Sync, T: Send>(
    threads: usize,
    items: &[I],
    work: impl Fn(&I) -> T + Sync,
) -> Result<Vec<T>> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("failed to start the threads that read the genomes")?;
    Ok(pool.install(|| items.par_iter().map(&work).collect()))
}

impl LeftOut {
    fn add(&mut self, genome: &str, reason: &str) {
        self.0.push((genome.to_string(), reason.to_string()));
    }

    /// See [`GenomeFolder::report`]; nothing when no genome is left out.
    fn report(&self, output: &Path, quiet: bool) -> Result<()> {
        if self.0.is_empty() {
            return Ok(());
        }
        // Without the '/' that may end the path.
        let mut path = output.components().collect::<PathBuf>().into_os_string();
        path.push(".left_out.tsv");
        let path = PathBuf::from(path);
        let mut table = String::from("genome\treason\n");
        for (genome, reason) in &self.0 {
            table.push_str(&format!("{genome}\t{reason}\n"));
        }
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent)
                .with_context(|| format!("failed to create {}", parent.display()))?;
        }
        fs::write(&path, table).with_context(|| format!("failed to write {}", path.display()))?;
        eprintln!(
            "[index] note: genomes left out: {}, listed with the reason in {}",
            self.0.len(),
            path.display()
        );
        if quiet {
            return Ok(());
        }
        for (genome, reason) in self.0.iter().take(NAMED_ON_SCREEN) {
            eprintln!("[index]   {genome}: {reason}");
        }
        if self.0.len() > NAMED_ON_SCREEN {
            eprintln!("[index]   ...");
        }
        Ok(())
    }
}

/// An extension of genome files as given on the command line: `fas` from `fas`,
/// `.fas` or `fas.gz`.
pub fn parse_extension(text: &str) -> Result<String, String> {
    let name = text.trim_start_matches('.');
    let name = name.strip_suffix(".gz").unwrap_or(name);
    if !name.is_empty() && name.chars().all(is_label_character) {
        Ok(name.to_string())
    } else {
        Err("give one extension per -x, such as -x fas -x contigs".to_string())
    }
}

/// The characters a label may hold.
fn is_label_character(c: char) -> bool {
    c.is_ascii_alphanumeric() || matches!(c, '_' | '.' | '-')
}

/// GTDB-Tk's summary tables among `given`: a file is a table, a folder is
/// searched for them, also in its `classify` folder, where GTDB-Tk writes them.
fn summary_tables(given: &[PathBuf]) -> Result<Vec<PathBuf>> {
    let mut tables = BTreeSet::new();
    for path in given {
        if !path.is_dir() {
            tables.insert(path.canonicalize().with_context(|| {
                format!("the GTDB-Tk result {} cannot be read", path.display())
            })?);
            continue;
        }
        let before = tables.len();
        let mut found = false;
        for dir in [path.clone(), path.join("classify")] {
            let Ok(entries) = fs::read_dir(&dir) else {
                continue;
            };
            for entry in entries {
                let file = entry
                    .with_context(|| format!("reading {}", dir.display()))?
                    .path();
                if file
                    .file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(is_summary)
                {
                    found = true;
                    tables.insert(
                        file.canonicalize()
                            .with_context(|| format!("{} cannot be read", file.display()))?,
                    );
                }
            }
        }
        if !found && tables.len() == before {
            bail!(
                "no GTDB-Tk summary table in {} or its folder classify (such as gtdbtk.bac120.summary.tsv or \
                 gtdbtk.ar53.summary.tsv, written by gtdbtk classify_wf)",
                path.display()
            );
        }
    }
    Ok(tables.into_iter().collect())
}

/// Whether `name` is a summary table of GTDB-Tk: `<prefix>.bac120.summary.tsv`,
/// or with another marker set, such as `ar53` (`ar122` before GTDB-Tk 2).
fn is_summary(name: &str) -> bool {
    let name = name.strip_suffix(".gz").unwrap_or(name);
    let Some(name) = name.strip_suffix(".summary.tsv") else {
        return false;
    };
    let markers = name.rsplit('.').next().unwrap_or(name);
    ["bac", "ar"].iter().any(|domain| {
        markers
            .strip_prefix(domain)
            .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
    })
}

/// The classification of each genome in GTDB-Tk's summary tables, by the
/// columns `user_genome` and `classification`.
fn read_tables(tables: &[PathBuf]) -> Result<HashMap<String, String>> {
    let mut lineages: HashMap<String, String> = HashMap::new();
    for path in tables {
        let mut lines = BufReader::new(open_text_reader(path)?).lines();
        let header = lines
            .next()
            .transpose()
            .with_context(|| format!("failed reading {}", path.display()))?
            .unwrap_or_default();
        let column = |wanted: &str| {
            header
                .trim_end()
                .split('\t')
                .position(|name| name == wanted)
                .with_context(|| {
                    format!(
                        "{} is not a GTDB-Tk summary table: it has no column {wanted}",
                        path.display()
                    )
                })
        };
        let (genome, classification) = (column("user_genome")?, column("classification")?);
        for (number, line) in lines.enumerate() {
            let line = line.with_context(|| format!("failed reading {}", path.display()))?;
            let line = line.trim_end_matches('\r');
            if line.is_empty() {
                continue;
            }
            let row = line.split('\t').collect::<Vec<_>>();
            let (Some(&genome), Some(&lineage)) = (row.get(genome), row.get(classification)) else {
                bail!("{} line {}: too few columns", path.display(), number + 2);
            };
            if let Some(other) = lineages.insert(genome.to_string(), lineage.to_string()) {
                if other != lineage {
                    bail!("genome {genome} has two classifications in the GTDB-Tk tables: {other} and {lineage}");
                }
            }
        }
    }
    if lineages.is_empty() {
        bail!(
            "the GTDB-Tk tables hold no genome ({})",
            paths_in_words(tables)
        );
    }
    Ok(lineages)
}

/// The genome files of the folder `dir`, each with the genome's name, by file
/// name: the name without `.gz` and extension, or without `.gz` alone when the
/// tables (`lineages`) know the genome so, as after `gtdbtk -x gz`.
fn genome_files(
    dir: &Path,
    lineages: &HashMap<String, String>,
    extensions: &[String],
) -> Result<Vec<(String, PathBuf)>> {
    let entries = fs::read_dir(dir)
        .with_context(|| format!("the genome folder {} cannot be read", dir.display()))?;
    let mut names = Vec::new();
    for entry in entries {
        let entry = entry.with_context(|| format!("reading {}", dir.display()))?;
        if let Ok(name) = entry.file_name().into_string() {
            names.push(name);
        }
    }
    names.sort_unstable();
    let extensions = extensions
        .iter()
        .map(String::as_str)
        .chain(EXTENSIONS)
        .collect::<Vec<_>>();
    let mut files = Vec::new();
    let mut file_of: HashMap<String, String> = HashMap::new();
    for file in names {
        let unpacked = file.strip_suffix(".gz").unwrap_or(&file);
        let stems = extensions
            .iter()
            .filter_map(|extension| unpacked.strip_suffix(extension)?.strip_suffix('.'))
            .collect::<Vec<_>>();
        let known = stems
            .iter()
            .chain(std::iter::once(&unpacked))
            .find(|name| lineages.contains_key(**name));
        let path = dir.join(&file);
        let Some(&name) = known.or(stems.first()) else {
            continue;
        };
        if !path.is_file() {
            continue;
        }
        if name.contains(|c: char| c == '|' || c.is_whitespace()) {
            bail!("the file name {file} holds a space or '|', which the name of a genome cannot; rename the file and the genome in the GTDB-Tk table");
        }
        if let Some(other) = file_of.insert(name.to_string(), file.clone()) {
            bail!("two files for genome {name}: {other} and {file}");
        }
        files.push((name.to_string(), path));
    }
    if files.is_empty() {
        bail!(
            "no genome files in {}: files ending in .{}, plain or with .gz, are read; -x adds other extensions",
            dir.display(),
            extensions.join(", .")
        );
    }
    Ok(files)
}

/// The labels of a GTDB `lineage`, `d:Bacteria;...;s:Escherichia_coli` for
/// `d__Bacteria;...;s__Escherichia coli`: ranks without a name are left out,
/// and every run of characters that a label cannot hold becomes `_`. A genome
/// that GTDB-Tk could place only in its domain keeps that; `None` for one
/// without a named rank (`Unclassified`, `N/A`). `names` keeps the name behind
/// each label over all genomes: two names with one label are an error.
fn labels_of(lineage: &str, names: &mut HashMap<String, String>) -> Result<Option<String>> {
    if let Some(domain) = lineage.strip_prefix("Unclassified ") {
        return Ok(matches!(domain, "Bacteria" | "Archaea").then(|| format!("d:{domain}")));
    }
    if !lineage.contains("__") {
        return Ok(None);
    }
    let mut labels = Vec::new();
    for rank in lineage.split(';') {
        let Some((prefix, name)) = rank.trim().split_once("__") else {
            bail!("'{lineage}' is not a GTDB lineage: '{rank}' has no rank such as g__");
        };
        let mut label = String::new();
        for c in name.chars() {
            if is_label_character(c) {
                label.push(c);
            } else if !label.ends_with('_') {
                label.push('_');
            }
        }
        let label = label.trim_matches('_');
        if label.is_empty() {
            continue;
        }
        let label = format!("{prefix}:{label}");
        let known = names
            .entry(label.clone())
            .or_insert_with(|| name.to_string());
        if known != name {
            bail!("the names '{known}' and '{name}' both become the label {label}; rename one in the GTDB-Tk table");
        }
        labels.push(label);
    }
    Ok((!labels.is_empty()).then(|| labels.join(";")))
}

/// The first byte of the file at `path` that is not white space.
fn first_byte(path: &Path) -> Result<Option<u8>> {
    for byte in BufReader::new(open_text_reader(path)?).bytes() {
        let byte = byte.with_context(|| format!("failed reading {}", path.display()))?;
        if !byte.is_ascii_whitespace() {
            return Ok(Some(byte));
        }
    }
    Ok(None)
}

fn paths_in_words(paths: &[PathBuf]) -> String {
    paths
        .iter()
        .map(|path| path.display().to_string())
        .collect::<Vec<_>>()
        .join(", ")
}

/// Reads one genome line by line, with Metax headers.
pub(super) struct GenomeReader {
    path: PathBuf,
    name: String,
    labels: String,
    file: BufReader<Box<dyn Read + Send>>,
    /// Records read.
    contigs: usize,
    /// The current line, of which `read` bytes are read.
    line: Vec<u8>,
    read: usize,
}

impl GenomeReader {
    fn new(genome: &Genome) -> Result<Self> {
        Ok(Self {
            path: genome.path.clone(),
            name: genome.name.clone(),
            labels: genome.labels.clone(),
            file: BufReader::with_capacity(1 << 17, open_text_reader(&genome.path)?),
            contigs: 0,
            line: Vec::new(),
            read: 0,
        })
    }

    /// `error` with the file it occurred in.
    fn in_file(&self, error: &io::Error) -> io::Error {
        io::Error::new(error.kind(), format!("{}: {error}", self.path.display()))
    }

    /// Read the next line into `line`; it stays empty at the end.
    fn next_line(&mut self) -> io::Result<()> {
        self.line.clear();
        self.read = 0;
        if let Err(error) = self.file.read_until(b'\n', &mut self.line) {
            return Err(self.in_file(&error));
        }
        if self.line.is_empty() {
            return Ok(());
        }
        let length = self.line.trim_ascii_end().len();
        self.line.truncate(length);
        if self.line.first() == Some(&b'>') {
            self.contigs += 1;
            let contig = match std::str::from_utf8(&self.line[1..]) {
                Ok(header) => match header.split_whitespace().next() {
                    Some(word) => word.replace('|', "_"),
                    None => format!("contig_{}", self.contigs),
                },
                Err(_) => {
                    let what = format!("the header of sequence {} is not UTF-8 text", self.contigs);
                    return Err(self.in_file(&io::Error::other(what)));
                }
            };
            self.line = format!(">{}|{contig}|{}", self.name, self.labels).into_bytes();
        }
        // The last line of a file may lack its line end.
        self.line.push(b'\n');
        Ok(())
    }
}

impl BufRead for GenomeReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.read == self.line.len() {
            self.next_line()?;
        }
        Ok(&self.line[self.read..])
    }

    fn consume(&mut self, amount: usize) {
        self.read += amount;
    }
}

impl Read for GenomeReader {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        read_buffered(self, buffer)
    }
}

/// Reads the genomes as one FASTA in their order. Each file is read, unpacked
/// and given its headers by a thread of its own, up to `readers` at a time;
/// the threads of the genomes ahead wait once [`BLOCKS_AHEAD`] blocks are read.
struct FolderReader {
    genomes: Arc<[Genome]>,
    readers: usize,
    /// The genome to open next.
    next: usize,
    /// The blocks of the genomes being read, the current genome first.
    ahead: VecDeque<Receiver<io::Result<Vec<u8>>>>,
    /// The current block, of which `read` bytes are read.
    block: Vec<u8>,
    read: usize,
}

impl FolderReader {
    /// Start reading genomes until `readers` of them are being read.
    fn read_ahead(&mut self) -> io::Result<()> {
        while self.ahead.len() < self.readers && self.next < self.genomes.len() {
            let (genomes, at) = (Arc::clone(&self.genomes), self.next);
            let (send, receive) = sync_channel(BLOCKS_AHEAD);
            std::thread::Builder::new()
                .name("genome reader".to_string())
                .spawn(move || {
                    let mut reader = match GenomeReader::new(&genomes[at]) {
                        Ok(reader) => reader,
                        Err(error) => {
                            let _ = send.send(Err(io::Error::other(format!("{error:#}"))));
                            return;
                        }
                    };
                    loop {
                        let mut block = Vec::with_capacity(BLOCK);
                        let result = (&mut reader).take(BLOCK as u64).read_to_end(&mut block);
                        let last = result.is_err() || block.is_empty();
                        // Without a receiver the genomes are no longer read.
                        if (block.is_empty() && result.is_ok())
                            || send.send(result.map(|_| block)).is_err()
                            || last
                        {
                            return;
                        }
                    }
                })?;
            self.ahead.push_back(receive);
            self.next += 1;
        }
        Ok(())
    }
}

impl BufRead for FolderReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        while self.read == self.block.len() {
            self.read_ahead()?;
            let Some(current) = self.ahead.front() else {
                return Ok(&[]);
            };
            match current.recv() {
                Ok(block) => {
                    self.block = block?;
                    self.read = 0;
                }
                Err(_) => {
                    self.ahead.pop_front();
                }
            }
        }
        Ok(&self.block[self.read..])
    }

    fn consume(&mut self, amount: usize) {
        self.read += amount;
    }
}

impl Read for FolderReader {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        read_buffered(self, buffer)
    }
}

/// [`Read::read`] from the buffer of `reader`.
fn read_buffered(reader: &mut impl BufRead, buffer: &mut [u8]) -> io::Result<usize> {
    let available = reader.fill_buf()?;
    let count = available.len().min(buffer.len());
    buffer[..count].copy_from_slice(&available[..count]);
    reader.consume(count);
    Ok(count)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    const ECOLI: &str = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli";
    const NEW_SPECIES: &str = "d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Streptococcaceae;g__Streptococcus;s__";

    /// A folder with the genome files `files` (plain, or gzipped by name) and GTDB-Tk's output folder with
    /// the tables `tables` (file name, rows of genome and classification).
    struct Input(tempfile::TempDir);

    impl Input {
        fn new(files: &[(&str, &str)], tables: &[(&str, &[(&str, &str)])]) -> Self {
            let dir = tempfile::TempDir::new().unwrap();
            for name in ["genomes", "gtdbtk_out/classify"] {
                fs::create_dir_all(dir.path().join(name)).unwrap();
            }
            for (name, text) in files {
                let file = fs::File::create(dir.path().join("genomes").join(name)).unwrap();
                if name.ends_with(".gz") {
                    let mut file = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
                    file.write_all(text.as_bytes()).unwrap();
                    file.finish().unwrap();
                } else {
                    (&file).write_all(text.as_bytes()).unwrap();
                }
            }
            for (name, rows) in tables {
                let mut text = String::from("user_genome\tclassification\twarnings\n");
                for (genome, lineage) in *rows {
                    text.push_str(&format!("{genome}\t{lineage}\tN/A\n"));
                }
                fs::write(dir.path().join("gtdbtk_out").join(name), text).unwrap();
            }
            Self(dir)
        }

        /// As the bacteria of GTDB-Tk 2 in its output folder.
        fn bacteria(files: &[(&str, &str)], rows: &[(&str, &str)]) -> Self {
            Self::new(files, &[("gtdbtk.bac120.summary.tsv", rows)])
        }

        fn read(&self, extensions: &[&str]) -> Result<GenomeFolder> {
            let extensions = extensions.iter().map(|e| e.to_string()).collect::<Vec<_>>();
            GenomeFolder::new(
                &self.0.path().join("genomes"),
                &[self.0.path().join("gtdbtk_out")],
                &extensions,
                3,
            )
        }

        fn fasta(&self, extensions: &[&str]) -> String {
            let mut text = String::new();
            self.read(extensions)
                .unwrap()
                .open()
                .read_to_string(&mut text)
                .unwrap();
            text
        }

        fn error(&self) -> String {
            format!("{:#}", self.read(&[]).unwrap_err())
        }
    }

    #[test]
    fn genomes_are_read_as_one_fasta_with_their_gtdb_lineage() {
        let input = Input::new(
            &[
                ("b.2.fa.gz", ">c1 first contig\r\nACGT\r\nAC\r\n>c|2\nGG"),
                ("a.1.fna", ">\nTTTT\n\n>x\nCC\n"),
                ("c.fasta", "\n>k\nAA\n"),
                ("notes.txt", "no genome"),
            ],
            &[
                (
                    "gtdbtk.bac120.summary.tsv",
                    &[("a.1", ECOLI), ("b.2", NEW_SPECIES)],
                ),
                ("gtdbtk.ar53.summary.tsv", &[("c", "Unclassified Archaea")]),
            ],
        );
        let ecoli = "d:Bacteria;p:Pseudomonadota;c:Gammaproteobacteria;o:Enterobacterales;f:Enterobacteriaceae;g:Escherichia;s:Escherichia_coli";
        let new =
            "d:Bacteria;p:Bacillota;c:Bacilli;o:Lactobacillales;f:Streptococcaceae;g:Streptococcus";
        // By file name; a header without a word is numbered, '|' in a contig's name replaced, and a file's missing
        // last line end added.
        assert_eq!(
            input.fasta(&[]),
            format!(
                ">a.1|contig_1|{ecoli}\nTTTT\n\n>a.1|x|{ecoli}\nCC\n\
                 >b.2|c1|{new}\nACGT\nAC\n>b.2|c_2|{new}\nGG\n\n>c|k|d:Archaea\nAA\n"
            )
        );
        assert!(input.read(&[]).unwrap().left_out.0.is_empty());
    }

    #[test]
    fn summary_tables_of_every_gtdbtk_version_are_found() {
        for name in [
            "gtdbtk.bac120.summary.tsv",
            "gtdbtk.ar53.summary.tsv",
            "gtdbtk.ar122.summary.tsv",
            "my.run.bac120.summary.tsv",
            "classify/gtdbtk.bac120.summary.tsv",
        ] {
            let input = Input::new(&[("a.fa", ">c\nAC\n")], &[(name, &[("a", ECOLI)])]);
            assert_eq!(input.read(&[]).unwrap().genomes.len(), 1, "{name}");
        }
        for name in [
            "gtdbtk.bac120.markers_summary.tsv",
            "gtdbtk.translation_table_summary.tsv",
            "gtdbtk.bac120.classify.tree",
            "bacteria.summary.tsv",
        ] {
            assert!(!is_summary(name), "{name}");
        }
        // The table in classify and a link to it above, as GTDB-Tk writes them, are one table; a table can be given
        // itself.
        let input = Input::new(
            &[("a.fa", ">c\nAC\n")],
            &[("classify/gtdbtk.bac120.summary.tsv", &[("a", ECOLI)])],
        );
        let out = input.0.path().join("gtdbtk_out");
        #[cfg(unix)]
        std::os::unix::fs::symlink(
            "classify/gtdbtk.bac120.summary.tsv",
            out.join("gtdbtk.bac120.summary.tsv"),
        )
        .unwrap();
        assert_eq!(summary_tables(std::slice::from_ref(&out)).unwrap().len(), 1);
        let table = out.join("classify/gtdbtk.bac120.summary.tsv");
        assert_eq!(summary_tables(&[table]).unwrap().len(), 1);
    }

    #[test]
    fn a_genome_is_found_by_its_name_in_the_tables() {
        let genome = ">c\nAC\n";
        let names = |files: &[(&str, &str)], rows: &[(&str, &str)], extensions: &[&str]| {
            let folder = Input::bacteria(files, rows).read(extensions).unwrap();
            let names = folder.genomes.iter().map(|g| g.name.clone());
            (names.collect::<Vec<_>>(), folder.left_out.0.len())
        };
        // After gtdbtk -x gz the tables hold the name without .gz only.
        let files = [("a.fa.gz", genome), ("b.contigs.fa", genome)];
        let rows = [("a.fa", ECOLI), ("b", ECOLI)];
        assert_eq!(
            names(&files, &rows, &["contigs.fa"]),
            (vec!["a.fa".to_string(), "b".to_string()], 0)
        );
        // Another extension is read when given, beside the usual ones.
        let files = [("a.fa", genome), ("b.fas", genome), ("c.fas.gz", genome)];
        let rows = [("a", ECOLI), ("b", ECOLI), ("c", ECOLI)];
        assert_eq!(names(&files, &rows, &["fas"]).0.len(), 3);
        assert_eq!(names(&files, &rows, &[]), (vec!["a".to_string()], 2));
        for given in ["fas", ".fas", "fas.gz"] {
            assert_eq!(parse_extension(given), Ok("fas".to_string()));
        }
        assert!(parse_extension("fas,contigs").is_err() && parse_extension(".").is_err());
    }

    #[test]
    fn genomes_that_cannot_be_used_are_left_out_with_the_reason() {
        let input = Input::bacteria(
            &[
                ("a.fa", ">c\nAC\n"),
                ("b.fa", ">c\nAC\n"),
                ("c.fa", " \n"),
                ("d.fa", ">c\nAC\n"),
            ],
            &[
                ("a", ECOLI),
                ("c", ECOLI),
                ("d", "Unclassified"),
                ("e", ECOLI),
            ],
        );
        let folder = input.read(&[]).unwrap();
        assert_eq!(folder.genomes.len(), 1);
        let reasons = [
            ("b", "not in the GTDB-Tk tables"),
            ("c", "its file holds no sequence"),
            ("d", "GTDB-Tk: Unclassified"),
            ("e", "in the GTDB-Tk tables, but without a file"),
        ]
        .map(|(genome, reason)| (genome.to_string(), reason.to_string()));
        assert_eq!(folder.left_out.0, reasons);
        // Beside the output folder, also when its path ends in '/' and the folder above is not there yet.
        folder
            .report(&input.0.path().join("new/db/"), true)
            .unwrap();
        let table = fs::read_to_string(input.0.path().join("new/db.left_out.tsv")).unwrap();
        assert_eq!(table.lines().count(), 5);
        assert!(table.starts_with("genome\treason\nb\tnot in the GTDB-Tk tables\n"));
    }

    #[test]
    fn inputs_that_contradict_themselves_are_errors() {
        let genome = ">c\nAC\n";
        let one = [("a.fa", genome)];
        // No genome in the tables, no genome files, no tables, a table without the columns.
        assert!(Input::bacteria(&one, &[("z", ECOLI)])
            .error()
            .contains("must hold the file names without extension"));
        assert!(Input::bacteria(&[("a.txt", genome)], &[("a", ECOLI)])
            .error()
            .contains("no genome files"));
        assert!(Input::new(&one, &[])
            .error()
            .contains("no GTDB-Tk summary table"));
        let input = Input::bacteria(&one, &[("a", ECOLI)]);
        let table = input.0.path().join("gtdbtk_out/gtdbtk.bac120.summary.tsv");
        fs::write(&table, "name\tclassification\na\tx\n").unwrap();
        assert!(input.error().contains("no column user_genome"));
        // Two files or two classifications of one genome.
        assert!(
            Input::bacteria(&[("a.fa", genome), ("a.fna.gz", genome)], &[("a", ECOLI)])
                .error()
                .contains("two files for genome a: a.fa and a.fna.gz")
        );
        let tables: [(&str, &[(&str, &str)]); 2] = [
            ("gtdbtk.bac120.summary.tsv", &[("a", ECOLI)]),
            ("gtdbtk.ar53.summary.tsv", &[("a", NEW_SPECIES)]),
        ];
        assert!(Input::new(&one, &tables)
            .error()
            .contains("two classifications"));
        // A name that a header cannot hold, a file that is no FASTA, and two names with one label.
        assert!(Input::bacteria(&[("a b.fa", genome)], &[("a b", ECOLI)])
            .error()
            .contains("holds a space or '|'"));
        assert!(Input::bacteria(&[("a.fa", "ACGT\n")], &[("a", ECOLI)])
            .error()
            .contains("is not a FASTA file"));
        let rows = [
            ("a", "d__Bacteria;g__Foo bar"),
            ("b", "d__Bacteria;g__Foo+bar"),
        ];
        assert!(
            Input::bacteria(&[("a.fa", genome), ("b.fa", genome)], &rows)
                .error()
                .contains("both become the label g:Foo_bar")
        );
        assert!(Input::bacteria(&one, &[("a", "d__Bacteria;Bacillota")])
            .error()
            .contains("not a GTDB lineage"));
    }

    #[test]
    fn a_damaged_file_is_named() {
        let input = Input::bacteria(
            &[("a.fa.gz", &format!(">c\n{}\n", "ACGT".repeat(50_000)))],
            &[("a", ECOLI)],
        );
        let path = input.0.path().join("genomes/a.fa.gz");
        let bytes = fs::read(&path).unwrap();
        fs::write(&path, &bytes[..bytes.len() / 2]).unwrap();
        let mut text = String::new();
        let error = input
            .read(&[])
            .and_then(|folder| Ok(folder.open().read_to_string(&mut text)?))
            .unwrap_err();
        assert!(format!("{error:#}").contains("a.fa.gz"), "{error:#}");
    }
}
