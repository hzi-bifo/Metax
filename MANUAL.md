# Metax Manual

This manual describes how to install Metax, prepare a reference database, run profiling, and interpret the output and the underlying method.

## 1. Installation

### 1.1 Install with Conda

```bash
conda create -n metax -c zldeng metax
conda activate metax
```

Packages are published for `linux-64`, `linux-aarch64`, and `osx-arm64`. The package contains a single self-contained executable. The Linux executables are statically linked with the musl C library and use the mimalloc allocator, so they run on any 64-bit Linux system, whatever C library it has.

### 1.2 Build from source

Install Rust 1.89 or later and a C compiler, then build:

```bash
cargo build --release
```

The executable is written to `target/release/metax`; on Linux it uses the system's C library. The static Linux executables of the releases are built with [cargo-zigbuild](https://github.com/rust-cross/cargo-zigbuild), for example `cargo zigbuild --release --target x86_64-unknown-linux-musl`. Add the executable to your `PATH` if desired:

```bash
export PATH="$PWD/target/release:$PATH"
```

Check the command-line interface:

```bash
metax --help
metax index --help
metax profile --help
metax profile --mapper-help
metax info --help
```

Run the unit tests and the end-to-end smoke tests:

```bash
cargo test
smoke_tests/run_smoke_tests.sh
```

## 2. Taxonomy Files

Metax needs NCBI-style taxonomy dump files, except for a database of catalogue labels, which takes its taxonomy from the labels (§3.4). `metax profile` takes the first of:

1. the directory given with `--dmp-dir`;
2. `taxdmp/` in the database directory, if present: a folder of dump files, for example the archive below unpacked by hand. If this folder lacks a dump file or cannot be read, Metax stops rather than use another taxonomy;
3. `taxdmp.tar.gz` in the database directory, the dump that `metax index` stores with the database (§4.1). Metax reads it on every run without unpacking it, so nothing is written for the taxonomy. If the archive is damaged, Metax stops;
4. the managed NCBI dump in `~/.metax/taxdmp` (section 2.1).

A database built by `metax index` (or given its dump with `metax attach-taxonomy`, §4.6) records the scientific name, rank and lineage of every reference taxid in the dump it was built with (`metax_taxonomy.tsv.gz`, §4.1). `metax profile` compares the dump it uses with this record; a dump other than the database's own is compared before mapping starts. When the dump merges database taxids into others, or gives them another name, rank or lineage, as a later NCBI dump can, Metax warns with the number of such taxa and profiles with the names and lineages of that dump. When database taxids are missing from the dump, Metax stops and lists up to ten of them: such a dump is usually not the taxonomy the database was built for, for example an NCBI dump with a GTDB database. Pass `--skip-missing-taxa` to continue anyway: the references whose taxonomy the dump cannot resolve are then ignored, as if they were not in the database, so reads that map only to them stay unassigned and reads of these organisms may be assigned to relatives. A database built without a record is not compared with the dump; a reference taxid missing from the dump then stops the run after mapping, unless `--skip-missing-taxa` is given.

### 2.1 Managed taxonomy

When neither `--dmp-dir` nor a dump stored with the database is available, Metax uses `~/.metax/taxdmp`. On the first run, or when that copy is missing or invalid, Metax downloads the official NCBI `taxdump.tar.gz`, validates it, and keeps `nodes.dmp`, `names.dmp`, `merged.dmp`, and `delnodes.dmp`. Concurrent Metax processes share an installation lock, so a partially written dump is never used.

### 2.2 Explicit taxonomy directory

```bash
mkdir -p taxonomy
curl -L -o taxdump.tar.gz https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
tar -xzf taxdump.tar.gz -C taxonomy
metax profile --dmp-dir taxonomy ...
```

An explicit directory, like a dump stored with a database, is never downloaded, repaired, or modified by Metax. Use it for offline installations, pinned taxonomy snapshots, or alternative taxonomies (e.g. GTDB or ICTV) converted to the same dump-file format. For a database that stores its own dump, `--dmp-dir` replaces that dump and is checked against the database's record before mapping (§2). The directory must contain `nodes.dmp`, `names.dmp`, `merged.dmp`, and `delnodes.dmp`; each may also be gzipped (`nodes.dmp.gz` and so on).

## 3. Reference Databases

### 3.1 Pre-built databases

Three databases are available, each as one archive:

| Database | Archive | Size | Index cache |
| --- | --- | --- | --- |
| RefSeq | [metax2.1_refseq_202607_k16w37.tar.gz](https://s3.bi.denbi.de/swift/v1/cami3/metax/metax2.1_refseq_202607_k16w37.tar.gz) | 40 GiB | about 42 GiB |
| GTDB marker genes | [metax2.1_gtdb_r232_reps_markers_k16w37.tar.gz](https://s3.bi.denbi.de/swift/v1/cami3/metax/metax2.1_gtdb_r232_reps_markers_k16w37.tar.gz) | 12 GiB | about 15 GiB |
| GTDB fractional | [metax2.1_gtdb_r232_reps_f010_k16w37.tar.gz](https://s3.bi.denbi.de/swift/v1/cami3/metax/metax2.1_gtdb_r232_reps_f010_k16w37.tar.gz) | 32 GiB | about 34 GiB |

- **RefSeq** is based on the July 2026 NCBI RefSeq snapshot and covers bacteria, archaea, viruses, fungi, protozoa and the human reference genome (GRCh38), with up to three genomes per species for bacteria and archaea. Unnamed "sp." isolates are included only where GTDB (release 232) places them in a species of their own. In total, it contains 29,112 genomes. Taxa are named by the NCBI taxonomy.
- **GTDB marker genes** holds the marker genes that GTDB builds its trees from, of the 199,923 species representatives of GTDB release 232: the bac120 genes of 189,801 bacteria and the ar53 genes of 10,122 archaea, 20,078,456 genes of 22.7 Gbp in total, one reference per gene (§4.3). Read counts are the reads on the marker genes, and depth is that of the whole genome. Species and the levels above them are reported (§7.8), but no genome rows (§7.9). Every genome declares its whole-genome size, so `--estimate-unclassified` is available (§7.12).
- **GTDB fractional** is a fractional index (§4.2) of the same 199,923 representative genomes: genomes of at least 500 kb are sampled to a tenth in segments of 50 kb, and smaller genomes are indexed whole, 69.1 of their 654.7 Gbp in total. Read counts are full-index equivalents. Reads not placed at a species are not reported above species, the identity rules of §7.10 apply, and per-read classification is not written.

Both GTDB databases name taxa by the GTDB taxonomy of release 232, converted to NCBI-style dump files with TaxonKit, so their taxids are not NCBI taxids. Each species is represented by one genome, its GTDB representative.

To use a database, download its archive, unpack it, and pass the unpacked folder to `-d`:

```bash
curl -LO https://s3.bi.denbi.de/swift/v1/cami3/metax/metax2.1_gtdb_r232_reps_markers_k16w37.tar.gz
tar -xzf metax2.1_gtdb_r232_reps_markers_k16w37.tar.gz
(cd metax2.1_gtdb_r232_reps_markers_k16w37 && md5sum -c md5sums.txt)
metax profile -d metax2.1_gtdb_r232_reps_markers_k16w37 \
  -i sample_R1.fastq.gz -I sample_R2.fastq.gz \
  -o sample_pe -t 32
```

Each archive unpacks into one folder of the same name that holds `metax_db.mxi`, `metax_db.tsv.gz`, `metax_taxonomy.tsv.gz`, the taxonomy dump `taxdmp.tar.gz` that the database was built with, and `md5sums.txt` with the checksums of these four files, which `md5sum -c` checks. Unpacking needs about as much space again as the archive, and the archive is not needed afterwards. Profiling reads the dump in place unless `--dmp-dir` is given, and checks the dump it uses against the database (§2). The first run writes the index cache into the unpacked folder, which must therefore be writable; to keep the folder read-only, place the cache elsewhere with the mapper option `--index-cache PATH`, given after `--` (§5.4).

Databases built by earlier Metax 2 releases are read as they are, and the log warns that their index format is older. Build such a database again with `metax index` for the current format, which keeps the same seeds in identical sequence of different genomes and so tells close genomes and strains apart more reliably. Databases of Metax 0.9 and earlier cannot be read; build them again with `metax index`.

### 3.2 Reference FASTA header format

Every sequence header in the FASTA used for indexing must follow:

```text
>genome_id|sequence_id|taxonomy[|genome_size]
```

Fields:

- `genome_id`: identifier of the genome or assembly. All contigs of one genome share this value.
- `sequence_id`: identifier of the contig or sequence, unique within the genome.
- `taxonomy`: one or more `prefix:taxid` pairs separated by `;`, naming the lowest confidently known rank(s). Each prefix names its rank, so the pairs may come in any order. A catalogue without NCBI taxids writes labels in place of the taxids (§3.4).
- `genome_size` (optional): total genome length in bases. When omitted it is computed from the summed contig lengths.

Supported taxonomy prefixes:

| prefix | rank |
| --- | --- |
| `t` | strain / subspecies |
| `s` | species |
| `g` | genus |
| `f` | family |
| `o` | order |
| `c` | class |
| `p` | phylum |
| `k` | kingdom |
| `d` | domain (superkingdom in dumps before 2025) |

Examples:

```text
>GCF_000001405.40|NC_000001.11|t:1234;s:9606|3200000000
>GCF_000005845.2|chromosome|s:562|4641652
>MAG_001|contig_42|g:561
```

Rules:

- If the strain or subspecies is known, include both `t:<strain_taxid>` and `s:<species_taxid>`.
- If only the species or a higher rank is known, include only that rank.
- The label must lead to a taxon that the dump ranks as species, genus, family, order, class, phylum, kingdom, domain or superkingdom, at the label or among its ancestors. A taxon without one, such as `cellular organisms` (rank `cellular root`), is accepted by `metax index` but stops `metax profile` after mapping, unless `--skip-missing-taxa` skips its references.
- The sequences of one genome do not need to be adjacent in the FASTA, but all of them must carry the same taxonomy and, when given, the same `genome_size`.
- Malformed headers, unsupported prefixes, duplicate contigs within a genome, and inconsistent taxonomies or genome sizes are rejected with an explanatory error.
- If a provided `genome_size` is larger than the summed contig lengths, indexing warns that only part of the genome is represented. If it is smaller, indexing fails.

Metax keeps the most specific supported `(rank, taxid)` of every genome as its reporting label. A genome labelled `t:1234;s:9606` is reported at species 9606 and, with `--strain`, can get a genome row with strain taxid 1234 (§7.9). A genome labelled `g:561` is reported at taxon 561, with the rank that the taxonomy dump gives it (§7.8).

### 3.3 Header rewriting workflow

Prepare a two-column mapping table with one row per source sequence:

```text
<original_header>	<target_header>
```

Rewrite the headers with `seqkit replace` or a similar tool, then validate the first few headers:

```bash
grep '^>' renamed_genomes.fa | head
```

### 3.4 Catalogues without NCBI taxids

Catalogues of species-level genome bins and metagenome-assembled genomes name their taxa by labels of their own, such as `SGB15091`, `MGYG000000001` or `sample1_bin.3`, sometimes with a lineage of labels above them. `metax index --no-taxdmp` (Metax 2.1.4 or later) indexes such a FASTA without a taxonomy dump: none is read, looked up or downloaded, and the database records that its taxa are labels. The headers have the shape of §3.2, with labels in place of taxids:

```text
>SGB15091_rep|ctg7|d:Bacteria;p:Firmicutes;o:Clostridiales;f:FGB1234;g:GGB9602;s:SGB15091
>SGB15091_rep|ctg8|d:Bacteria;p:Firmicutes;o:Clostridiales;f:FGB1234;g:GGB9602;s:SGB15091
>bin_77|ctg1|s:SGB15091
>bin_78|ctg1|g:GGB9602;s:SGB20001;t:bin_78
```

```bash
metax index catalogue.fa -o db_catalogue --no-taxdmp -t 20
metax profile -d db_catalogue -i R1.fastq.gz -I R2.fastq.gz -o sample -t 20
```

Rules:

- A label holds only letters, digits, `_`, `.` and `-`. Write the tokens from the highest rank down, as above; any order is read the same, and the database stores them in this order.
- A taxon is its rank and label: `o:Bacteria_unclassified` and `f:Bacteria_unclassified` are two taxa, so a placeholder may repeat down one lineage, as in `d:Bacteria;p:Bacteria_unclassified;c:Bacteria_unclassified;g:GGB1;s:SGB1`.
- Every token above a taxon in a header is its ancestor at that rank, over all genomes: `bin_77` above takes the lineage that the other genomes give `s:SGB15091`. A taxon has at most one ancestor at each rank, also through its descendants: when `s:S1` lies in `g:G1` in one genome and in `f:F2` in another, `g:G1` lies in `f:F2`, and a genome that puts `g:G1` in another family is an error. Ranks may be left out where they are not known.
- Lineages written as `x__Name`, as GTDB and other catalogues write them, are not read as they are: write each rank as `x:Name` (§3.5 converts GTDB-Tk output). A lineage that writes the domain as `k__` gives it as `d:` here (`k:` is the kingdom, a rank below the domain).
- Numbers alone are labels too, but a FASTA that mixes numbers and labels is rejected: NCBI taxids are indexed with their dump, without `--no-taxdmp`.

Problems stop the index before it is built: labels with other characters, with a replacement (each run of other characters as one `_`, none at the ends) and a note when the replacement is already a label of that rank or would also replace another; empty labels; numbers among labels; and taxa with two ancestors at one rank. The message lists up to 20 genomes of each kind with the problem and its fix, and `<output>.label_problems.tsv` beside the output folder lists every one, with the columns `kind`, `genome`, `token`, `problem` and `fix`. A `|` or `;` inside a label breaks the header or its tokens and is reported as such; a `|` in the last label of a header without a genome size reads as a genome size.

`metax profile` needs no option for such a database and takes no dump; `--dmp-dir` is an error, and so is `--host`, which needs NCBI taxids. Names are the labels, ranks those of the prefixes, and the rows above species (§7.8) follow the lineages. Every taxid column, the taxids in decision reasons and the `species_taxid` column of the base counts (§6.5) hold the taxon's token, such as `s:SGB15091`. The prophage check (§7.7) finds the viruses, bacteria and archaea by the domains `d:Viruses`, `d:Bacteria` and `d:Archaea`.

`metax profile --no-taxdmp` profiles a database of NCBI taxids without its dump, for example offline: each reference's terminal taxid is a taxon of the rank its prefix gives, and its strain taxid a strain below it. Names are the taxids, and merged and deleted taxids are not resolved. A reference labelled at genus or a higher rank is reported at that rank, and there are no common-ancestor rows above species. It does not go with `--dmp-dir`, `--skip-missing-taxa` or `--host`.

### 3.5 Genomes classified by GTDB-Tk, step by step

You have a folder of genomes, such as metagenome-assembled genomes or isolates, and GTDB-Tk has classified them. This walk-through makes a Metax database from them:

1. look at the classifications of GTDB-Tk;
2. run the script `gtdbtk_to_metax.py`, printed at the end of this section: it writes all genomes into one FASTA file and puts the GTDB lineage of each genome into its headers;
3. build the database from that FASTA with `metax index`;
4. profile samples with `metax profile`.

The GTDB names become labels (§3.4), so no taxonomy dump is needed. This needs Metax 2.1.4 or later; for an earlier version, see "GTDB taxids instead of labels" below.

**What you need**

- The folder of genomes that GTDB-Tk classified: one FASTA file per genome with all its contigs, plain or gzipped (`bin.1.fa`, `bin.2.fa.gz`, ...).
- The summary tables of that GTDB-Tk run. `gtdbtk classify_wf --genome_dir genomes --out_dir gtdbtk_out ...` writes them into its output folder: `gtdbtk_out/gtdbtk.bac120.summary.tsv` for bacteria and `gtdbtk_out/gtdbtk.ar53.summary.tsv` for archaea (`ar122` before GTDB-Tk 2). They come from your own run; nothing is downloaded from the GTDB website. A run without archaeal genomes may write no archaeal table. Two columns are used: `user_genome` and `classification`. The names in `user_genome` must be the names of the genome files without their extension; GTDB-Tk writes them so, unless a batch file gave other names.
- Nothing else: the genomes are indexed whole, with all their contigs (§4.1). Marker genes (§4.3) are not needed.

**Step 1. Look at the classifications**

```bash
cut -f 1,2 gtdbtk_out/gtdbtk.bac120.summary.tsv gtdbtk_out/gtdbtk.ar53.summary.tsv | grep -v '^user_genome'
```

```text
bin.1	d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli
bin.2	d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli
bin.3	d__Bacteria;p__Campylobacterota;c__Campylobacteria;o__Campylobacterales;f__Campylobacteraceae;g__Campylobacter_D;s__Campylobacter_D jejuni
bin.4	d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;f__Streptococcaceae;g__Streptococcus;s__
bin.5	d__Bacteria;p__Bacillota;c__Bacilli;o__Staphylococcales;f__Staphylococcaceae;g__;s__
bin.6	Unclassified Bacteria
bin.7	Unclassified
```

GTDB-Tk leaves a rank empty (`g__`, `s__`) where the genome is new at that rank. It writes `Unclassified Bacteria` or `Unclassified Archaea` for a genome with too few marker genes to be placed further, and `Unclassified` for one without marker genes or whose genes could not be called. Metax does not read these lineages as they are: a header with `d__Bacteria` stops `metax index` with "taxonomy token 'd__Bacteria' is missing ':'". Step 2 converts them.

**Step 2. Write one FASTA with Metax headers**

Save the script at the end of this section as `gtdbtk_to_metax.py`; it needs Python 3 and no packages. Give it the genome folder, the output file and the summaries (only `--bac` or only `--ar` when GTDB-Tk wrote one table):

```bash
python3 gtdbtk_to_metax.py genomes -o catalogue.fna.gz \
  --bac gtdbtk_out/gtdbtk.bac120.summary.tsv --ar gtdbtk_out/gtdbtk.ar53.summary.tsv
gzip -dc catalogue.fna.gz | grep '>' | head
```

```text
left out, Unclassified: bin.7
6 genomes written to catalogue.fna.gz
>bin.1|NC_000913.3|d:Bacteria;p:Pseudomonadota;c:Gammaproteobacteria;o:Enterobacterales;f:Enterobacteriaceae;g:Escherichia;s:Escherichia_coli
...
>bin.3|NC_002163.1|d:Bacteria;p:Campylobacterota;c:Campylobacteria;o:Campylobacterales;f:Campylobacteraceae;g:Campylobacter_D;s:Campylobacter_D_jejuni
>bin.4|NZ_CP008926.1|d:Bacteria;p:Bacillota;c:Bacilli;o:Lactobacillales;f:Streptococcaceae;g:Streptococcus
>bin.5|NZ_CP061029.1|d:Bacteria;p:Bacillota;c:Bacilli;o:Staphylococcales;f:Staphylococcaceae
>bin.6|NC_008229.1|d:Bacteria
>bin.6|NC_008230.1|d:Bacteria
```

The output is gzipped when its name ends in `.gz`. While the script runs, the file is called `catalogue.fna.gz.partial`; one left behind under that name is incomplete.

How the script makes the header `>genome|contig|lineage` (§3.2, §3.4) of every contig:

- `x__Name` becomes `x:Name`. A space, or any other character that is not a letter, a digit, `_`, `.` or `-`, becomes `_`: `s__Escherichia coli` becomes `s:Escherichia_coli`. GTDB suffixes such as `_D` stay part of the name.
- Empty ranks are left out, so a genome is labelled down to its lowest named rank.
- `Unclassified Bacteria` and `Unclassified Archaea` become `d:Bacteria` and `d:Archaea`. A genome that is `Unclassified`, missing from the summaries or without a sequence is left out and named on the screen.
- The contig is the first word of its FASTA header.
- The genome is its name in the summaries.

Which genome files the script reads:

| Option | Files read |
| --- | --- |
| none | `.fna`, `.fa` and `.fasta`, and each of them gzipped (`.fna.gz`, `.fa.gz`, `.fasta.gz`) |
| `-x fas` | all of these, and also `.fas` and `.fas.gz` |
| `-x fas -x contigs` | all of these, and also `.fas`, `.fas.gz`, `.contigs` and `.contigs.gz` |

`-x` adds an extension to those always read; give it once for each further one. Gzipped files need no option. Files with any other extension are skipped.

**Step 3. Build the index**

```bash
metax index catalogue.fna.gz -o db_catalogue --no-taxdmp -t 20
metax info --db db_catalogue
```

With `--no-taxdmp` the lineages are labels: no taxonomy dump is read or downloaded. `metax info` reports the line `taxonomy labels` and the number of label taxa, `label_taxa` (20 here). When a label breaks a rule of §3.4, for example a genus placed in two families, the index stops before it is built, and `db_catalogue.label_problems.tsv` lists every problem with its fix.

**Step 4. Profile**

```bash
metax profile -d db_catalogue -i sample_R1.fastq.gz -I sample_R2.fastq.gz -o sample -t 20
```

No taxonomy option is needed. Taxa are named by their labels, and the taxid column holds their tokens. The first six columns of the profile of a sample simulated from the six genomes:

```text
#name                   taxid                     rank     reads         depth    abundance
Escherichia_coli        s:Escherichia_coli        species  144310.00000  4.66312  39.98411
Campylobacter_D_jejuni  s:Campylobacter_D_jejuni  species  21886.00000   1.99983  17.14763
Streptococcus           g:Streptococcus           genus    24597.00000   1.99981  17.14742
Bacteria                d:Bacteria                domain   15575.00000   1.49985  12.86050
Staphylococcaceae       f:Staphylococcaceae       family   25215.00000   1.49983  12.86034
```

How the genomes become rows:

- `bin.1` and `bin.2` share a species label, so they are one species, `Escherichia_coli`, with one row. With `--strain`, genome rows take the place of the species row, one for each genome that the reads support (§7.9): named `Escherichia_coli bin.1` with the species token `s:Escherichia_coli` as its taxid, or by its `t:` label (name and taxid) when the header has one.
- A genome without a species is a unit of its lowest named rank: `bin.4` is reported at genus `Streptococcus`, `bin.5` at family `Staphylococcaceae` and `bin.6` at domain `Bacteria`; the decisions table (§6.2) says "its references are labelled only at genus" and so on. All genomes that end in the same label form one unit: two new species of one genus, both written `g:Streptococcus`, give one genus row. To report them apart, give each species cluster a label of its own, for example the clusters of a dereplication at 95 % ANI: `...;g:Streptococcus;s:Streptococcus_cluster_12`.
- Rows above species (§7.8) follow the lineages.

**Host reads.** `--host` needs NCBI taxids, so a database of labels cannot use it (§5.6). Remove the host reads before profiling, or add the host genome to the catalogue with a label of its own, for example `>GRCh38|chr1|d:Eukaryota;s:Homo_sapiens` for each chromosome, so that its reads have a genome to map to; a human genome adds about 3 Gbp to the index.

**GTDB taxids instead of labels.** The pre-built GTDB databases (§3.1) name taxa by taxids of a dump made from GTDB with TaxonKit. You need this only when a catalogue must have the same taxids. Use the dump of the GTDB release that GTDB-Tk's reference data comes from (for example from the gtdb-taxdump project, or made with `taxonkit create-taxdump --gtdb`), write each genome's lowest named rank as its taxid (`s:<taxid>`, or `g:<taxid>` for a genome without a species), and index with `--dmp-dir` set to that dump instead of `--no-taxdmp`. Each name must be in that dump: names of another GTDB release can be missing or different. This route also works before Metax 2.1.4; with 2.1.4 or later, labels need none of it.

**The script `gtdbtk_to_metax.py`**

```python
#!/usr/bin/env python3
"""Write genomes classified by GTDB-Tk as one FASTA with Metax label headers (Metax 2.1.4 or later).

Example:
  python3 gtdbtk_to_metax.py genomes -o catalogue.fna.gz \\
    --bac gtdbtk_out/gtdbtk.bac120.summary.tsv --ar gtdbtk_out/gtdbtk.ar53.summary.tsv
"""
import argparse
import gzip
import os
import re
import sys


def extension(text):
    """fas from fas, .fas or fas.gz."""
    name = re.sub(r"\.gz$", "", text.lstrip("."))
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", name):
        raise argparse.ArgumentTypeError(f"'{text}': give one extension per -x, such as -x fas -x contigs")
    return name


parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("genome_dir", help="folder with one FASTA file per genome, plain or gzipped")
parser.add_argument("-o", "--output", required=True, help="FASTA to write; gzipped when the name ends in .gz")
parser.add_argument("--bac", help="GTDB-Tk summary of the bacteria (gtdbtk.bac120.summary.tsv)")
parser.add_argument("--ar", help="GTDB-Tk summary of the archaea (gtdbtk.ar53.summary.tsv)")
parser.add_argument("-x", "--extension", action="append", default=[], type=extension,
                    help="also read files with this extension, besides fna, fa and fasta, which are always read, "
                         "plain or gzipped; repeat it for more (-x fas -x contigs)")
args = parser.parse_args()
if not (args.bac or args.ar):
    parser.error("give --bac, --ar or both")
extensions = args.extension + ["fna", "fa", "fasta"]

# GTDB-Tk names each genome by its file name without the extension.
lineage = {}
for path in filter(None, (args.bac, args.ar)):
    with open(path) as table:
        columns = table.readline().rstrip("\n").split("\t")
        genome, classification = columns.index("user_genome"), columns.index("classification")
        for line in table:
            row = line.rstrip("\n").split("\t")
            lineage[row[genome]] = row[classification]


def genome_id(file):
    """The genome's name in the summaries; GTDB-Tk run with -x gz cuts off only the .gz."""
    name = file[:-3] if file.endswith(".gz") else file
    names = [name[: -len(extension) - 1] for extension in extensions if name.endswith("." + extension)]
    return next((known for known in names + [name] if known in lineage), names[0] if names else None)


def tokens(classification):
    """d__Bacteria;...;s__Escherichia coli -> d:Bacteria;...;s:Escherichia_coli; None without a taxonomy."""
    if classification in ("Unclassified Bacteria", "Unclassified Archaea"):
        return "d:" + classification.split()[1]
    if "__" not in classification:  # Unclassified, N/A
        return None
    named = []
    for rank in classification.split(";"):
        prefix, name = rank.split("__", 1)
        name = re.sub(r"[^A-Za-z0-9_.-]+", "_", name).strip("_")
        if name:  # unassigned ranks (g__, s__) are left out
            named.append(f"{prefix}:{name}")
    return ";".join(named)


files = {}
for file in sorted(os.listdir(args.genome_dir)):
    genome = genome_id(file)
    if genome is None:
        continue
    if genome in files:
        sys.exit(f"two files for genome {genome}: {files[genome]} and {file}")
    files[genome] = file
missing = sorted(set(lineage) - set(files))
if missing:
    print(f"{len(missing)} genomes of the summaries have no file, for example {missing[0]}", file=sys.stderr)

written = 0
partial = args.output + ".partial"  # renamed once complete
with (gzip.open(partial, "wt", compresslevel=1) if args.output.endswith(".gz") else open(partial, "w")) as out:
    for genome, file in files.items():
        if genome not in lineage:
            print(f"left out, not in the summaries: {genome}", file=sys.stderr)
            continue
        taxonomy = tokens(lineage[genome])
        if taxonomy is None:
            print(f"left out, {lineage[genome]}: {genome}", file=sys.stderr)
            continue
        path = os.path.join(args.genome_dir, file)
        contigs = 0
        with (gzip.open(path, "rt") if file.endswith(".gz") else open(path)) as fasta:
            for line in fasta:
                if line.startswith(">"):
                    contigs += 1
                    contig = (line[1:].split() or [f"contig_{contigs}"])[0].replace("|", "_")
                    line = f">{genome}|{contig}|{taxonomy}"
                out.write(line.rstrip() + "\n")  # the last line of a file may lack its line end
        if contigs:
            written += 1
        else:
            print(f"left out, no sequence: {genome}", file=sys.stderr)
if not written:
    os.remove(partial)
    sys.exit("no genome written: do the file names match the user_genome column? (see -x)")
os.replace(partial, args.output)
print(f"{written} genomes written to {args.output}", file=sys.stderr)
```

## 4. Build an Index

### 4.1 Full reference index

The FASTA has the headers of §3.2. For a catalogue without NCBI taxids, such as genomes classified by GTDB-Tk, see §3.4 and the walk-through in §3.5.

```bash
metax index renamed_genomes.fa -o db -t 20
```

Gzip-compressed input is accepted. The output directory contains:

- `metax_db.tsv.gz`: compressed reference, genome, taxonomy, and size metadata;
- `metax_db.mxi`: the mapping index;
- `metax_reference.fasta.gz`: only for fractional indexes, the exact sampled FASTA used to build the index (not required for profiling);
- `taxdmp.tar.gz`: the taxonomy dump the database was built with, from `--dmp-dir` or, without it, from the managed NCBI dump (§2.1), as one archive. `metax profile` uses it when `--dmp-dir` is omitted;
- `metax_taxonomy.tsv.gz`: a hash of the scientific name, rank and lineage of every reference taxid in that dump, against which `metax profile` checks the dump it uses (§2).

A database of catalogue labels (§3.4) has neither of the last two files.

**`metax_db.tsv.gz`** opens with lines starting with `#`: `#metax_db_version`, the layout of the table (below); `#mapping_index`, the index file; `#fractional`, `true` or `false`; `#taxonomy`, `labels`, in a database of catalogue labels only (§3.4); `#reference_type`, `markers` or `mixed`, in layouts 3 and 4 only; and `#columns`, the column names. Then it has one row per indexed sequence, which is a contig, a marker gene or, in a fractional index, a sampled segment:

| Column | Meaning |
| --- | --- |
| `reference_name` | name of the sequence; the mapping file names references by it (§6.4) |
| `reference_length` | its length in bases |
| `full_genome_size` | size of its genome; for a marker genome, the summed length of its genes |
| `effective_indexed_size` | the indexed part of the genome, smaller than `full_genome_size` only in a fractional index |
| `genome` | genome identifier |
| `contig` | sequence identifier; in a fractional index, the contig and the coordinates of the segment |
| `taxonomy` | the taxonomy labels of the FASTA header (§3.2) |
| `reference_type` | `genome` or `markers`; layouts 3 and 4 only |
| `declared_genome_size` | whole-genome size that the FASTA header of a marker genome declares, `NA` without one; layout 4 only |

Layout 2 is written for databases of genomes only, so that earlier Metax 2 releases can read them; layout 3 when some genome is of type `markers`, and layout 4 when some marker genome declares its whole-genome size. The database fingerprint in the output files (§6) is a hash of these rows as read, so recompressing the file does not change it.

**`metax_taxonomy.tsv.gz`** opens with `#metax_taxonomy_version`; then, for a dump stored with the database, `#metax_version` and `#created`, the Metax version and UTC time that recorded it, and one `#dump_file` line per dump file with its size in bytes and SHA-256 checksum; then `#columns`. It has one row per taxid that the references name, their strain and reporting taxids, with `lineage_hash`, a 64-bit hash of the taxid, rank and name of every taxon in its lineage. It holds no names: these come from the dump, and the record only tells whether a dump gives these taxa the same names, ranks and lineages (§2).

**`metax_db.mxi`** is binary. Its header holds the index format, 9 for indexes built by this release, the seed settings (§4.4) and the numbers of references, bases and seeds; `metax info -i` prints them (§4.5).

**`metax_db.mxi.metamcache`**, the index cache, is written by `metax profile` beside the index on first use. It records the size and modification time of the index it was made from, and it is made again when these or its format no longer match.

The strain taxid and the reporting taxid of every reference must be in the taxonomy dump. `metax index` checks them before it builds the index and stops with the missing taxids otherwise, so index with the dump the FASTA headers were written for, for example a GTDB dump for GTDB taxids:

```bash
metax index gtdb_genomes.fa -o db_gtdb --dmp-dir gtdb_taxdump -t 20
```

A built database directory is complete: to publish it, share the directory as it is, without the index cache `metax_db.mxi.metamcache` that profiling writes beside the index on first use.

`metax index` refuses to overwrite an existing output path. The completed database is published by a same-filesystem rename, so an interrupted build never leaves a partial database in place.

Pass the database directory to `metax profile --db`.

### 4.2 Fractional index

A fractional index samples segments from each large genome before index construction. It reduces index size, peak memory, and runtime:

```bash
metax index renamed_genomes.fa -o db_frac_10 -f 0.10 -s 42 -l 50000 -m 3000 -t 20
```

Options:

- `-f, --fraction`: fraction of each eligible genome to index (0–1).
- `-s, --subsample-seed`: random seed for reproducible sampling. Default `42`.
- `-l, --segment-length`: target length of the uniformly distributed segments. Default `50000`.
- `-m, --min-segment-length`: discard shorter sampled segments for sufficiently large genomes. Default `3000`.

Behavior:

- Genomes smaller than 500 kb, and marker genomes (§4.3), are kept whole.
- Larger genomes are sampled reproducibly using genome-specific seeds, with segments distributed across contigs approximately uniformly. A genome whose contigs cannot supply the target from segments of `--segment-length` bases takes its longest contigs instead, from their start.
- The full genome size and the effective indexed size are stored separately.

During profiling with a fractional index, coverage and depth use the effective indexed sequence, and a taxon's reads (profile column 4) are the reads on the indexed segments of its genome. Only the unclassified estimate (§7.12) counts them as a full index would have: times `full_size / effective_size` of their genome, 1 for a genome kept whole. `metax_db.tsv.gz` lists both sizes for every genome. Per-read classification (§6.3) lists, like column 4, only the reads on the sampled part of each genome, and the log warns.

### 4.3 Marker-gene and mixed databases

A genome can be represented by its assembled sequences (reference type `genome`, the default) or by a set of marker genes with one FASTA record per gene (reference type `markers`), such as the single-copy genes that GTDB uses for its trees. Set the type of every genome with `--reference-type` (default `genome`), or of single genomes with a two-column table (`--reference-type-table`):

```bash
metax index marker_genes.fa -o db_markers --reference-type markers -t 20
metax index genomes_and_markers.fa -o db_mixed --reference-type-table types.tsv --dmp-dir taxonomy -t 20
```

`types.tsv` has one `genome_id<TAB>genome|markers` row per genome whose type differs from `--reference-type`; lines starting with `#` are ignored.

Marker genomes:

- are indexed whole, also with `--fraction`;
- have the summed marker length as genome size: read counts (profile column 4) are the reads mapped to the marker genes, not full-genome equivalents, and coverage refers to the marker genes. Depth (profile column 5) is that of the whole genome: a read on a marker gene adds its length, for a pair that of its first mate, over the placements that the genome's genes offer (§7.11). Marker genes are largely single-copy, so relative abundances of marker and genome taxa are comparable even though their read counts are not;
- keep a `genome_size` from the FASTA header that is larger than their summed marker length as the size of the whole genome. It is used only for the unclassified estimate (§7.12) and never scales read counts; `metax info` reports how many marker genomes have one;
- have as chunk breadth the share of their genes that reads hit (§7.4);
- take part in the levels above species, where a row whose reads fit a marker genome best is judged by the genes they hit (§7.8).

A read counts on a marker gene only when enough of it lies inside the gene; a long read also counts on a gene when it aligns to more than half of the gene (§7.4).

In a mixed database, reads from the part of a marker-only genome that is not indexed can map to the genomes of related species of type `genome`. `metax index` lists up to ten genera that hold species of both types; give the species of one genus the same type where possible.

### 4.4 Index options

Seed scheme:

- `-k, --seed-length`: length of each syncmer component. Default `16`.
- `-w, --seed-window`: seed density/window parameter; larger values produce fewer seeds and a smaller index. Default `37`.
- `--max-occ`: discard seed keys occurring at more than N reference positions. Default `500` for an index of marker genes only (`--reference-type markers` without `--reference-type-table` or `--fraction`), where conserved genes share many seeds, and `100` otherwise.
- `--seed-mode`: `randstrobe` (default) or `minimizer`.
- `--hash-bits`: high hash bits stored as the lookup key (24–64). Default `32`.
- `--strobe-start-dist-min` / `--strobe-start-dist-max`: start-to-start distance range between the two strobes. Defaults `30` and `90`.
- `--first-strobe-only`: compatibility mode that matches only the first strobe; more sensitive but less specific than the default full-pair verification.

Taxonomy:

- `--dmp-dir`: the taxonomy dump of the reference taxids (§4.1).
- `--no-taxdmp`: the taxonomy fields hold catalogue labels (§3.4); no dump is used.

Resources:

- `-t, --threads`: worker threads for sampling and parallel seed generation. Default `1`.
- `--seed-chunk-mib`: approximate reference bases held per parallel seeding batch. Default `1024`. A single record larger than this is kept intact.
- `--temp-dir`: existing directory for large temporary seed partitions and sort stores. Fast local scratch is recommended. Without it, temporaries are created inside the hidden staging area beside `--output`. They are removed after indexing.

Progress:

- `-q, --quiet` suppresses progress and summary messages; `--progress` forces live progress output; `--no-progress` disables it; `--progress-interval N` sets the reference records between count-based updates. Default `1000`.

### 4.5 Inspect a database

```bash
metax info -d db
metax info -i db/metax_db.mxi
```

`-d, --db` takes the database directory or its metadata file, and `-i, --index` a mapping index. `info -d` summarizes the database metadata, including its reference type, number of marker genomes, whether its taxonomy fields hold taxids or labels (`taxonomy`, with `label_taxa` for labels), whether it stores its taxonomy dump and how many taxa its taxonomy record holds, and, when the `.mxi` file is present, the mapping-index header. `info -i` inspects an index directly. Neither command loads the full index into memory.

### 4.6 Add the taxonomy dump to an existing database

A database built without a taxonomy dump can be given one without rebuilding the index:

```bash
metax attach-taxonomy -d db --dmp-dir taxonomy
```

Pass the dump the database was built with. Metax checks every reference taxid against it, as `metax index` does, and then adds `taxdmp.tar.gz` and `metax_taxonomy.tsv.gz` to the database (§4.1). Nothing is added when a taxid is missing, and files already in the database are never replaced. A database of catalogue labels (§3.4) takes no dump.

## 5. Run Profiling

### 5.1 Read types

```bash
# Illumina paired-end reads: two read files mean paired-end reads
metax profile -d db -i sample_R1.fastq.gz -I sample_R2.fastq.gz -o sample_pe -t 32

# Illumina single-end reads
metax profile -d db -i sample.fastq.gz -o sample_se -t 32

# Nanopore reads
metax profile -d db -i ont_reads.fastq.gz -s Nanopore -o sample_ont -t 32

# PacBio reads
metax profile -d db -i pacbio_reads.fastq.gz -s PacBio -o sample_pacbio -t 32
```

A *read* is a single-end or long read, or a read pair counted once; a *mate* is one read of a pair.

### 5.2 Profile modes and read-level gates

`--mode` selects an evidence preset: `default` (balanced), `recall` (more permissive), or `precision` (stricter). A mapping can support a species when it passes three read-level gates:

| Reads | Gate | Recall | Default | Precision |
| --- | --- | --- | --- | --- |
| Illumina | identity | 0.96 | 0.97 | 0.98 |
| Illumina | mapped bases **and** mapped fraction | 50; 0.60 | 50; 0.70 | 50; 0.80 |
| Nanopore, PacBio | identity | 0.90 | 0.92 | 0.94 |
| Nanopore, PacBio | mapped bases **or** mapped fraction | 300; 0.20 | 500; 0.20 | 500; 0.30 |

Set any of them with `--min-identity`, `--mapped-len` and `--min-mapped-fraction`:

```bash
metax profile -d db -i R1.fastq.gz -I R2.fastq.gz -o sample -t 32 --min-identity 0.95 --mapped-len 100 --min-mapped-fraction 0.65
```

A pair is judged by its identity over the bases of both mates, and each mate must pass the length and fraction gates. The gates decide whether a mapping can support a species. They do not discard mapper output: a read below them can still count above species (§7.8).

**Identity cutoff from the reads' quality.** Metax samples the first 10,000 reads of each input file (at most 250 million bases) and takes their mean base accuracy from the Phred scores, averaged over both files for pairs. Long reads are sampled in every run, because the accuracy decides whether they count as noisy; short reads are sampled only without `--min-identity`. Without `--min-identity` the accuracy sets the identity cutoff. The room left for divergence from the reference is `0.03` (default), `0.04` (recall) or `0.02` (precision):

- Illumina: the cutoff is `accuracy − room`, never below `0.95`.
- Nanopore and PacBio with an accuracy below `0.95` (*noisy long reads*): the cutoff is `accuracy − room`, never below `0.84`. Also with `--min-identity`, the mapper then looks up a seed by its first strobe alone (§5.4), and reads below the species gates can count for a kept species (§7.8).
- Nanopore and PacBio with an accuracy of at least `0.95`: the preset cutoff.
- FASTA input has no qualities and keeps the preset cutoff.

The accuracy is stored in a saved mapping: `--reuse-mapping` in the same mode applies the same cutoff, and in another mode applies that mode's room to the stored accuracy.

**Qualities that overstate accuracy.** For an automatic long-read cutoff, Metax takes each read's best alignment among those passing the length or fraction gate, and the upper quartile of their identities. When this quartile lies below the sampled accuracy, it replaces the accuracy for the identity cutoff; whether the reads count as noisy still follows the sampled accuracy. The cutoff is only ever lowered.

### 5.3 Profile options

Options before `--` configure the profiler. Rows without a default have none or are resolved as described.

| Option | Default | Meaning |
| --- | --- | --- |
| `-d, --db` | | Database directory, or its `metax_db.tsv.gz`. |
| `--dmp-dir` | | Taxonomy dump directory (§2). |
| `--skip-missing-taxa` | off | Skip references whose taxa the dump lacks (§2). |
| `--no-taxdmp` | off | Profile a database of taxids without a dump (§3.4). |
| `-i, --reads` | | Single-end or long-read file, or mate 1. |
| `-I, --reads2` | | Mate 2; gives paired-end mode. |
| `-o, --output` | | Output prefix. |
| `-s, --sequencer` | `Illumina` | `Illumina`, `Nanopore` or `PacBio`. |
| `--mode` | `default` | `default`, `recall` or `precision` (§5.2). |
| `-S, --strain` | off | Report genomes within each kept species (§7.9). |
| `-l, --low-biomass` | off | Shorthand for `--min-chunk-breadth 0` (§7.6). |
| `-t, --threads` | `20` | Worker threads for mapping and profiling. |
| `--min-identity` | §5.2 | Identity gate for species evidence. |
| `-m, --mapped-len` | §5.2 | Mapped-bases gate for species evidence. |
| `-f, --min-mapped-fraction` | §5.2 | Mapped-fraction gate for species evidence. |
| `--strict-coverage` | off | Report only species kept by the species tests (§7.8). |
| `--estimate-unclassified` | off | Estimate the share of the input reads that the profile does not explain, written on its first line (§6.1, §7.12). Not with `--host`. |
| `--identity-margin` | §7.10 | Identity margin on fractional databases; without a value `0.025`. |
| `--no-identity-margin` | off | Turn the identity margin off. |
| `--genus-identity` | `0.8` | Identity a read without a species-level match needs to count above species (§7.8). |
| `--low-map-rate-threshold` | `0.3` | Mapping rate of the low-map rule (§7.6). |
| `-b, --min-breadth` | | Drop a taxon below this breadth (§7.11). |
| `-c, --min-chunk-breadth` | automatic | Chunk-breadth cutoff of the amount test (§7.6). |
| `--chunk-breadth-scale` | `1.0` | Multiply the automatic cutoff (§7.6). |
| `--by-mapped` | off | Read the automatic cutoff at the mapped reads (§7.6). |
| `-n, --min-reads` | | Drop a taxon with fewer reads (§7.11). |
| `--min-oebr` | §7.5 | Lower OEBR bound of a species. |
| `--min-coebr` | §7.5 | Lower COEBR bound of a species. |
| `--pcr-amplified` | off | The library was amplified by PCR: measure evenness against the sample's coverage-to-GC curve (§7.5). Long reads only (Nanopore, PacBio); not on a fractional database. |
| `--min-marker-genes` | `3` | Marker genes a marker genome must hit (§7.5). |
| `--relative-identity-gap` | §7.10 | Identity gap to a deeper species of the genus. |
| `--no-relative-identity-gap` | off | Turn the relative identity gap off. |
| `--host` | | Host taxid (§5.6); not with a database of catalogue labels. |
| `--pathogen-table` | | Pathogen table for `--host` (§5.6). |
| `-r, --resume` | off | Reuse `<prefix>.mapping.tsv.gz` when present (§5.5). |
| `--reuse-mapping` | | Profile a saved mapping (§5.5). |
| `--save-mapping` | off | Write `<prefix>.mapping.tsv.gz`. |
| `-k, --save-decisions` | off | Write `<prefix>.decisions.tsv` (§6.2). |
| `--save-classification` | off | Write `<prefix>.classify.txt.gz` (§6.3). |
| `--stream-mappings` | off | Pass mappings to the profiler without a temporary file; can raise peak memory. Not with `--save-mapping` or `--temp-dir`. |
| `--temp-dir` | automatic | Directory of the temporary mapping file. Without it, Metax prefers suitable local temporary storage and falls back to network temporary storage or the output directory. Not with `--save-mapping`. |
| `--max-em-iterations` | `200` | Limit on the iterations of each EM. |
| `--lenient-mapping-input` | off | Skip malformed rows of a saved mapping with a warning instead of stopping. |
| `-v, --verbose` | off | Show resolved settings and progress. |
| `--very-verbose` | off | Also show the command and the complete mapper settings. |
| `--progress` | off | Force live progress displays. |
| `--no-progress` | off | Disable live progress and periodic mapper messages. |
| `--progress-interval` | `100000` | Records between progress refreshes. |
| `--mapper-help` | | Show every mapper option and exit (§5.4). |

### 5.4 Mapper options

Options before `--` configure the profiler; options after `--` configure the mapper, i.e. which candidate mappings reach the profiler. Show the complete reference with:

```bash
metax profile --mapper-help
```

Resolved mapper defaults:

| Input | top-n | score ratio | min seeds | mapper identity | mapper fraction |
| --- | ---: | ---: | ---: | ---: | ---: |
| Illumina single-end | 5 | 0.90 (0.80 in recall mode; 0.50 on a database with marker genes) | 2 | 0.80 | 0.50 |
| Illumina paired-end | 50 | 0.50 | 1 | 0.80 | 0.50 |
| Nanopore / PacBio | 10 | 0.70 | 3 | 0.80 | 0.30, or 300 mapped bases |

Near-identical marker genes of sister species share most seeds of a short read, and seed sampling can give the gene a read came from fewer seed hits than one of them, so on a database with marker genes an unpaired short read keeps candidates down to half of the best seed score, as a pair does, and alignment identity decides. Illumina reads and noisy long reads (§5.2) find a seed by its first strobe as well; accurate long reads require both strobes of the seed. A short gene holds few seeds, so on a database with marker genes long reads also find a seed by its first strobe, and on a marker gene a chain needs at most two seeds instead of `min seeds`. `--allow-single-strobe-matches` and `--match-both-strobes` override the seed lookup.

The paired-end candidate set is deliberately broad so that the profiler can see competing species and keep conserved regions ambiguous; the modes differ in the profiler's gates and tests (§5.2), not in candidate generation. Example overrides:

```bash
metax profile ... -- --top-n 20 --score-ratio 0.80
```

With `--strain`, `top-n` is at least 50, also when given. Faster paired-end mapping: `--top-n 10` retains at most ten placements per mate at the default score ratio, apart from mates recovered by mate rescue. It is faster, and can lose recall above species level in communities the database covers poorly.

```bash
metax profile ... -- --top-n 10
```

Index cache: the first run against a database writes a memory-mapped cache of the index beside it (`metax_db.mxi.metamcache`), which later runs open directly. `--index-cache PATH` places the cache at `PATH` instead, for example when the database directory is shared or read-only.

Note that `--min-identity` appears on both sides of `--` with different meanings: before it, the profiler's species/strain threshold; after it, the mapper's emission cutoff.

Paired-end emission: `--paired-emission concordant-only` (default) emits same-reference pairs and, for a read whose mates form no pair, its mates whose mate may lie beyond the end of their reference (§7.1); `concordant-first` emits same-reference pairs when present and otherwise discordant rows; `all` emits every mate mapping. The latter two are mainly useful together with `--save-mapping` for diagnostics. A pair is written once, also when mate rescue finds again a placement that a mate already has.

Mate rescue: a mate that seeding did not place is searched for in the insert window of its partner's placements. `--mate-rescue-taxa N` (default `8`) extends this search to reads that already have a proper pair: for up to `N` other taxa per mate placed on that mate only, the missing mate is searched for and kept when that pair matches at least as many bases as the best seeded pair (§7.1). `--mate-rescue-taxa 0` restricts mate rescue to reads whose mates form no proper pair.

### 5.5 Saved and reused data

Normal profiling writes the mappings to a temporary compressed file, releases the mapping index, profiles the records, and removes the file.

**Keep the mappings** with `--save-mapping`, which writes `<prefix>.mapping.tsv.gz` (§6.4):

```bash
metax profile -d db -i R1.fastq.gz -I R2.fastq.gz -o sample -t 20 --save-mapping
```

**Profile saved mappings again** with other profiler settings, without the reads. The same database must be given:

```bash
metax profile --reuse-mapping sample.mapping.tsv.gz -d db -o sample_again -t 20
```

The header of the mapping file supplies the platform, whether the reads are paired, the mapper mode and the read-level gates, so `--reads`, `--reads2`, `--sequencer`, `--resume`, `--save-mapping`, `--stream-mappings`, `--temp-dir` and mapper options after `--` cannot be given. Profiler options override the recorded gates. The recorded gates are used only when the run has the mode of the saved run and, without `--strain`, when the mapping was saved without `--strain`; otherwise the length and fraction gates are the presets of the run, and the identity cutoff is computed from the recorded accuracy with the room of the run's mode, or is the preset when no accuracy is recorded. A mapping saved without `--strain` keeps fewer genomes per read: profiling it with `--strain` gives a warning and can miss genome rows.

**Resume** with `--resume`: Metax profiles `<prefix>.mapping.tsv.gz` if it exists, and otherwise warns and maps the given reads.

```bash
metax profile -d db -i R1.fastq.gz -I R2.fastq.gz -o sample -t 20 --resume
```

### 5.6 Host filter

```bash
metax profile -d db -i R1.fastq.gz -I R2.fastq.gz -o sample -t 20 --host 9606 --pathogen-table pathogen_hosts.tsv
```

`--host` and `--pathogen-table` are given together. The table is tab-separated, has a header line, and has four columns; lists are separated by semicolons, and rows with fewer than four columns are skipped:

```text
pathogen_taxid	host_taxids	host_names	diseases
```

Each profile row is judged by its own taxid:

- A taxon the table lists for the given host, or for a host below it in the taxonomy, is kept and annotated with the table's values; an empty or `unknown` host name or disease field is written as `NA`.
- A taxon the table lists for other hosts only is dropped. Its reads go to no other taxon.
- A taxon the table does not list, or lists with an empty or `unknown` `host_taxids` field, is kept and annotated `unknown`.
- A strain row whose taxid is unlisted in this sense follows its species.

The filter runs before abundance is normalised. The profile and decisions files take the prefix `<prefix>.pathogen`, and the profile gains three columns (§6.1). `--host` turns off the low-map rule (§7.6).

### 5.7 Removed options

These options stop the run with a message that says what to use instead.

| Option | Use instead |
| --- | --- |
| `-p, --is-paired` | Nothing: two read files (`-i R1 -I R2`) mean paired reads, and a saved mapping records it. |
| `--exact-ties`, `--pe-exact-ties` | Nothing: the EM shares reads that align equally well to several species. |
| `-g, --genus-fallback` | Nothing: reads no kept species takes are placed above species (§7.8); `--genus-identity` sets their identity minimum and `--strict-coverage` turns this off. |
| `--strict` | Nothing: the species tests use no p-value (§7.5). |
| `--batch-size` | The mapper option `--batch-size` after `--`. |
| `--save-raw-profile`, `--keep-raw` | `--save-decisions`. |
| `--reuse-sam` | `--save-mapping`, then `--reuse-mapping`. |

## 6. Output Files

For an output prefix `sample`, Metax writes:

- `sample.profile.txt`: the taxonomic profile;
- `sample.log`: the run log;
- `sample.decisions.tsv`: how every judged taxon was decided, with `--save-decisions` (`-k`);
- `sample.classify.txt.gz`: per-read assignments, with `--save-classification`;
- `sample.mapping.tsv.gz`: the coordinate mappings, with `--save-mapping`;
- `sample.pileup.tsv`, `sample.alleles.tsv.gz`, `sample.depth.u16.gz` and `sample.depth.tsv`: the reads' base counts, with `--strain` on short reads (§6.5).

With `--host`, the profile and decisions files use the prefix `sample.pathogen`.

On a database of catalogue labels (§3.4), the taxid columns of these files name a taxon by its token, such as `s:SGB15091`, and names are the labels.

### 6.1 Profile

The profile is tab-separated. It opens with two lines starting with `#`: the run's metadata and the column names.

The first line starts with `#metax_profile` and holds these fields:

| Field | Meaning |
| --- | --- |
| `version` | Metax version |
| `database_fingerprint` | content fingerprint of the database, as in the mapping file |
| `sequencer` | `Illumina`, `Nanopore` or `PacBio` |
| `paired` | `true` or `false` |
| `host` | the `--host` taxid, only with `--host` |
| `pcr_amplified` | `true`, only with `--pcr-amplified` |
| `input_reads` | the input reads, a read pair counting once, only with `--estimate-unclassified` |
| `estimated_unclassified_percent` | the estimated share of the input reads that the profile does not explain, in percent, only with `--estimate-unclassified`; `NA` when it cannot be estimated (§7.12) |

Columns, with `NA` where a value does not apply. Numbers have five decimals, and p-values below `1e-4` are in scientific notation:

| Column | Name | Meaning |
| ---: | --- | --- |
| 1 | `name` | taxon name |
| 2 | `taxid` | taxid; a genome row without a strain taxid carries its species' taxid |
| 3 | `rank` | rank of the row |
| 4 | `reads` | reads resolved to the taxon, a read pair counting once, on its indexed sequence: on a fractional database the reads on the indexed segments of its genome (§4.2), for a marker genome the reads on its marker genes (§4.3) |
| 5 | `depth` | depth from abundance estimation, a read pair counted once (§7.11) |
| 6 | `abundance` | relative abundance in percent, over the rows of the profile |
| 7 | `breadth` | observed breadth on the row's genome |
| 8 | `expected_breadth` | breadth expected from the row's reads |
| 9 | `breadth_pvalue` | p-value of the breadth against its expectation |
| 10 | `fixed_chunk_breadth` | share of the genome within 1,000 bases of a read, or of the first mate of a pair; for a marker genome, the share of genes hit |
| 11 | `flex_chunk_breadth` | breadth in chunks scaled to the genome; for a marker genome, the share of genes hit |
| 12 | `expected_flex_chunk_breadth` | expected value of column 11 |
| 13 | `chunk_pvalue` | p-value of column 11 against column 12 |
| 14 | `evidence_depth` | depth of the coverage evidence on the row's genome, before abundance estimation |
| 15 | `best_fit_genome` | accession of the genome that columns 7 to 14 describe |
| 16 | `mean_identity` | mean identity of the taxon's reads to its best-fit genome (§7.9 says which reads count) |
| 17 | `estimated_ani` | estimated average nucleotide identity of the sample's strain to that genome, at most 1 (§7.9) |

Every profile has these 17 columns, whatever the reads, the database and the options; only `--host` adds columns. The options and the database change the rows instead: `--strain` reports a species on genome rows of rank `strain` instead of a row of its own (§7.9), `--estimate-unclassified` adds two fields to the first line, and on a marker-gene or fractional database columns 4, 10 and 11 count as stated above.

Column 4 counts only the reads on what the index holds of a genome, so read counts depend on genome size, on the share of a genome that a fractional index samples and on whether a genome is represented by marker genes; in a mixed database each row counts by its own genome's kind. Compare taxa by abundance (column 6), which allows for all of these.

What columns 7 to 17 describe depends on the row:

| Row | Columns 7 to 15 | Columns 16 and 17 |
| --- | --- | --- |
| species, or a unit labelled above species (§7.8) | its best-fit genome | its identity to that genome; `NA` when none of its reads has it as best match (§7.9) |
| genome row (rank `strain`) | the genome itself | its identity to the genome |
| row above species, built from the reads that no kept unit takes (§7.8), or a species reported at its genus (§7.10) | the genome its evidence is measured on | `NA` |

With `--host`, three columns follow:

| Column | Name | Meaning |
| ---: | --- | --- |
| 18 | `host_names` | host names from the pathogen table, `unknown` for an unlisted taxon |
| 19 | `host_taxids` | host taxids from the pathogen table, `unknown` for an unlisted taxon |
| 20 | `diseases` | diseases from the pathogen table, `unknown` for an unlisted taxon |

Rows are sorted by the depth of their taxon, a species with its genome rows, which follow one another from its first strain. Abundance is normalised once over all rows, not per rank, and a row above species does not include the species listed separately.

### 6.2 Decisions table

`<prefix>.decisions.tsv` (`--save-decisions`, `-k`) has one row per taxon judged at each rank, kept or not. It opens with a `#metax_decisions` line with the fields of §6.1 from `version` to `pcr_amplified`, then the column names.

Row kinds:

- `species`: one row per measured genome of every candidate species. A unit labelled above species has these rows at its rank.
- `strain` (with `--strain`): one row per strain the genome level found for a species, and one for its best-fit genome when that is not among them.
- `genus`: one row per kind of read (without a species-level match, or of species not kept) whose reads unique to the genus meet the amount of their evidence model (at least 200 reads on a genome reference, at least 10 genes hit on a marker genome, §7.8), and one for species reported at the genus when no such row holds the evidence of the genus row.
- `family`, `order`, `class`, `phylum`, `domain`: one row per taxon whose reads meet that amount.

Columns, with `NA` where a value does not apply:

| Column | Meaning |
| --- | --- |
| `rank`, `taxid`, `name` | the taxon; a strain row as in the profile |
| `parent_taxid` | the species of a strain, the genus of a species, the family of a genus |
| `genome` | the genome the row's evidence is measured on |
| `decided` | `true` on the row the taxon's decision rests on: for a species, the genome it is reported on when kept, otherwise its genome with most reads; for strains, each genome with a row in the profile; for a genus, the row whose evidence the profile shows, otherwise the one with most unique reads; `true` on rows above genus |
| `reads` | observed reads behind the evidence. A strain row counts the reads its genome explains (§7.9), and a row for species reported at the genus their summed EM reads |
| `depth`, `breadth`, `expected_breadth` | coverage on `genome` |
| `oebr` | observed over expected breadth |
| `fixed_chunk_breadth`, `flex_chunk_breadth`, `expected_flex_chunk_breadth` | chunk coverage on `genome` |
| `coebr` | observed over expected flexible chunk breadth |
| `chunk_cutoff` | chunk-breadth cutoff of the tests |
| `breadth_pvalue`, `chunk_pvalue` | p-values as in the profile |
| `candidate_reads` | reads whose read group in the first EM lists the species; for a genus, reads of the kind whose tie set lists it; above genus, reads reaching the taxon |
| `won_reads` | reads resolved to the species; for a genus, those unique to it |
| `second_look_reads` | reads the species would take on the second look (§7.7), whether or not it was then kept |
| `own_reads` | reads it won that list no kept species, counted for species that reach this step of the own-evidence look (§7.7), `0` for the others |
| `em_share` | a strain's share of its species' reads in the genome EM |
| `strain_identity_reads` | the reads a strain's genome explains at strain-level identity |
| `window_spread` | share of the genome's windows that the reads of a genus or higher row reach; on a marker genome the windows cut its genes laid end to end, and the share is shown but not tested |
| `genome_tests` | `passed`, each failed test with its value and bound, or why the row was not tested; a genus row names the kind of read first; `under the sample's GC curve` at the end when measured against that curve (`--pcr-amplified`, §7.5) |
| `decision` | `kept` when the taxon has rows of its own in the profile, otherwise `removed` |
| `reason` | the outcome in words; a genus or higher taxon gives its reads, their mean identity, genes hit on a marker genome, chunk ratio, window spread or block ratio against the bounds, the spill bound of kept units beneath it, and where the reads of a failed taxon went |
| `reported_as` | rank of the profile rows holding the taxon's reads, or `none` |
| `final_reads`, `final_abundance` | columns 4 and 6 of the taxon's profile row; for a species, with its genome rows; `NA` for a genus whose reads are in the row of a unit labelled at that genus |

Every decisions table has these 31 columns, whatever the reads, the database and the options. `--strain` adds rows of kind `strain`, and with `--host` the table is named `<prefix>.pathogen.decisions.tsv`.

### 6.3 Per-read classification

`<prefix>.classify.txt.gz` is gzip-compressed and tab-separated. It opens with a `#metax_classify` line with the fields of §6.1 from `version` to `host`, then the column names. It has one row per read and five columns: `read_id`; `taxid` and `rank` of its largest share; `taxids`, the taxids of its shares; and `shares`, in the same order, largest first, with five decimals. Several taxids or shares are separated by `;`, and a read with a single share has share `1`.

The shares are the ones the profile's rows count the read with. Shares on taxa without a profile row are dropped and the others renormalised, and a read without any share is not written. Like the profile's column 4, the file holds only the reads on what the index holds of a genome, and the log warns when that is only a part of the genome's reads: for a species represented by marker genes, the file lists only the reads placed on those genes (§4.3); on a fractional database, only the reads placed on the sampled part of each genome of at least 500 kb (§4.2). The reads from the rest of such a genome do not map to it, and some of them can be listed under related taxa whose sampled segments they reach. In a mixed database each kind of genome follows its own rule.

### 6.4 Mapping file

`<prefix>.mapping.tsv.gz` is tab-separated. It opens with three header lines, for the run, the database and the column names, then has one row per retained mapping and a final line of sample counts:

```text
#metax_mapping  version=5  sequencer=Illumina  paired=true  mapper_mode=default  strain=false  profiler_identity=0.97  profiler_mapped_len=50  profiler_fraction=0.7  sampled_mean_base_accuracy=NA
#metax_mapping_database  fractional=false  sequences=71442  genomes=33533  fingerprint=0123456789abcdef0123456789abcdef
#read_id  reference_name  start  end  identity  read_length  mapped_bases  mate_reference  mate  pair_id  candidate_boundary
S0R0  GCF_000001405.40|NC_000001.11|s:9606|3298430636  1872848  1872998  0.99333  150  150  =  1  1  0
#metax_mapping_sample  total_reads=33237808  mapped_reads=23098244  emitted_records=85758065
```

Mapping columns, eleven for every kind of read: `read_id`; `reference_name`, as in `metax_db.tsv.gz`; `start` and `end`; `identity`; `read_length`; `mapped_bases`; `mate_reference`, where the mate maps (`=` on the same reference, `>` possibly beyond the end of this reference, `*` unmapped, `NA` for a single read, or the mate's reference); `mate`, the mate number (`0`, `1` or `2`); `pair_id`, a pair id local to the read; and `candidate_boundary`, a mask (`0` to `3`) that shows, for single-end and long reads, whether further endpoints may have been omitted by the candidate cap, `0` for pairs. The profiler does not read the mask. Reference, genome, taxonomy and size tables are not copied into the file; they come from the database, whose fingerprint is checked on reuse. The first line records the run: `version`, the layout of the file; `sequencer` and `paired`; `mapper_mode`, the `--mode` the reads were mapped in (§5.2); `strain`, whether the run kept the extra mappings of `--strain` (§7.9); `profiler_identity`, `profiler_mapped_len` and `profiler_fraction`, the read-level gates of the run (§5.2); and `sampled_mean_base_accuracy`, the mean base accuracy measured from the reads' quality scores, `NA` when it was not measured. `--reuse-mapping` profiles with these settings unless the command line sets others; it warns when `--mode` differs, since the saved mappings cannot be made again, and when `--strain` is given for mappings made without it. The second line describes the database: whether it is fractional, its numbers of sequences and genomes, and its fingerprint, which must equal that of the database given with `--reuse-mapping`. The last line counts the input: `total_reads` and `mapped_reads` count every read as sequenced, both mates of a pair separately, unlike the profile, where a read pair counts once; `emitted_records` is the number of mapping rows.

A file without the run and database lines is rejected; a file without the line of column names, as written by earlier releases, is read as well.

### 6.5 Base counts

With `--strain` on short reads, the mapper counts the reads' bases on up to three genomes per species (§7.9) and writes them beside the profile. A later `--reuse-mapping` of `sample.mapping.tsv.gz` reads them from there.

`sample.pileup.tsv` opens with the line `#metax_pileup` `version=2` (tab-separated) and the column names, then summarises each counted genome by kind of position: `genome`, the accession; `species_taxid`; `sampled_reads`, the sampled reads that seed the genome best; `length`; `depth`, the reads with a base there; `off_consensus`, those that show another base than the commonest; `consensus_differs`, `1` when the commonest base is not the genome's; `near_stop`, `1` near a place where at least two reads stop on a run of mismatches (past an insertion or deletion); and `positions`, the number of positions of that kind.

`sample.alleles.tsv.gz` opens with the line `#metax_alleles` `version=1` and the column names, then has one row per position of a counted genome where at least one read shows another base than the genome: `genome`, `species_taxid`, `reference`, `position` (from 0), `genome_base`, `depth`, the reads with `A`, `C`, `G` and `T`, and `near_stop`.

`sample.depth.u16.gz` holds the depth of every position of the counted genomes, one little-endian 16-bit number per position, the reads with a base there (at most 32,767), with the highest bit set near a read stop; `sample.depth.tsv` gives where each reference starts in it (`genome`, `species_taxid`, `reference`, `length`, `offset`). Both gzip files are written as one gzip member per genome, and a member holds at most 1 GiB of text: a larger genome, such as the human genome, takes several, in the depth track one per 2^29 positions; any gzip reader reads them whole.

## 7. Method

### 7.1 Mapping and candidate generation

The built-in mapper indexes references with syncmer-based randstrobe seeds and retains up to `top-n` candidate mappings per read or mate whose seed score is at least `score-ratio` of the best. For long reads, when no mapping reaches a high identity, a rescue pass also evaluates candidates below the score ratio (`--no-long-read-rescue` turns it off). Candidates are refined to reference intervals with a per-base identity: an ungapped comparison when read and interval have the same length of at most 512 bases, otherwise a gapped identity computed by exact edit distance. Mapper-level acceptance requires identity of at least `0.80` and the platform's mapped-fraction gate (§5.4).

A long read on a marker gene is also accepted when it aligns to more than half of the gene. A long read can run over several genes of a genome, so when any of its candidates lies on a marker gene, candidates on different parts of the read (read intervals overlapping by less than half of the shorter one, directly or through other candidates) do not compete: the score ratio and `top-n` apply within each part. A candidate on a genome reference joins the parts it overlaps, so a read placed along a genome stays one part. Both strobes of a seed must lie inside a gene, so the seeds of a long read stop short of the gene ends; an alignment on a marker gene whose identity lies close to the cutoff is therefore extended into the gene with a banded x-drop alignment for as long as the read keeps matching, each flank being kept only when its own identity reaches the cutoff, and its identity, mapped bases and reference interval are those of the extended alignment.

Only the candidates with the highest seed scores are evaluated (`top-n` × 4, at least 16 for short reads). Before applying `top-n`, the mapper reserves the strongest accepted mapping for each represented profile endpoint (normally species) and each most-specific endpoint (strain when known), then fills the remaining slots with the next best mappings. Among the evaluated candidates, repeated placements from one taxon therefore do not hide another eligible taxon while slots remain. For single-end and long reads, a candidate-boundary mask in the mapping file records whether endpoints may have been omitted.

Paired-end mapping is pair-aware: mates are scored together, preferring pairs within the insert-size window, and by default only pairs on one reference are emitted, whatever their insert size or orientation. A mate without a seeded placement, or a read whose mates form no proper pair, triggers mate rescue: the mate is searched for in the insert window around its partner's placements. A placement found there is evaluated and accepted like a seeded one, so its identity and mapped bases describe the aligned interval. For a short-read mate without any placement of its own, a longer window in which it has no seed hit at all is scanned without gaps for its best position within the sample's species identity cutoff (§5.2), and that position is evaluated like a seeded one. When no placement is found, the mate is aligned as a whole at every position of a window of at most 256 bases.

A mate that remains without a mate on its reference after rescue is kept as a lone mate when the insert window on the side where its mate must lie (downstream of a forward mate, upstream of a reverse one) runs past the end of the reference: its mate may come from sequence that the reference does not contain. This applies to marker genes and to every reference of a fractional index, whose ends cut the sequence a pair came from; in a mixed database each reference follows its own type. On genome references of a full index no mate is kept this way, since the end of an assembled sequence mostly does not cut the sequence of a pair. Lone mates are emitted only for reads whose mates form no pair and are marked `>` in mapping files. Other lone mates are dropped.

A proper pair on one taxon does not end the search. Seeding can place a second taxon on one mate only, for example a close relative for which the other mate has too few seed hits, and concordant-only emission would then drop that taxon although it may explain the pair equally well or better. For each such taxon (profile endpoint, up to `--mate-rescue-taxa` per mate) the missing mate is searched for beside the taxon's best placement. The recovered pair is kept only if it matches at least as many bases as the best pair that seeding placed on one reference, so rescue can add an equally good or better explanation of the pair but never a worse one. Kept mates are appended after the `top-n` cut and therefore never take a `top-n` slot from a seeded placement.

### 7.2 Profiling workflow

1. **Candidates.** Each read gets its candidate units, with their errors (§7.3).
2. **First EM.** An EM over all candidates shares the reads. A read *resolves* to a unit when its posterior there is at least `0.9`, and then adds to the coverage of each genome of that unit it aligns to.
3. **Species tests.** A unit is kept when one of its genomes passes the tests of §7.5, or, at low abundance, covers it evenly with reads nearly all of which the unit wins.
4. **Second judgment.** Removed units are judged again and some kept units are checked on their own reads (§7.7).
5. **Even coverage.** A removed species that covers its genome evenly but too thinly for the amount test can be kept (§7.7).
6. **Second EM.** It shares the reads among the kept units.
7. **Rows above species.** The reads that no kept unit takes are placed at a genus or a higher rank (§7.8).
8. **Genomes.** The reads of each kept species are shared among its genomes. The genome with the largest share is its best-fit genome, and with `--strain` a genome can get a row of its own (§7.9).
9. **Identity rules.** On a fractional database, species whose reads are far less identical than expected are left out or reported at their genus (§7.10).
10. **Filters and abundance.** `--host`, `--min-reads` and `--min-breadth` drop rows, and abundance is normalised over the rows left (§7.11).
11. **Outputs.** The profile and the optional tables are written (§6).

### 7.3 Reads, candidates and the EM

A *unit* is a species, or one taxon above species holding the genomes whose references are labelled only at that taxon (§7.8). A read's candidates are the units whose genomes it aligns to within the read-level gates (§5.2).

The errors of a candidate are the estimated errors of its best placement, `(1 − identity) × mapped bases` over both mates of a pair, plus `0.5` for each base that this placement aligns less than the read's longest alignment. Candidates whose errors exceed the best by less than the tie margin count as tied and carry the best's errors. The tie margin is `0.5` errors for short reads and `0.5 %` of the best candidate's aligned bases for long reads.

The EM shares a read among its candidates in proportion to `share(u) × exp(−λ × errors(u))`, with `λ = ln((1 − e) / (e / 3))` for the sample's error rate `e`, measured on the three quarters of the reads that match their best candidate best. A candidate whose likelihood is below `1e-6` of the read's best is dropped. Reads with the same candidates and the same errors above their best, rounded to `0.5`, form one read group. The EM stops when the largest change of a single unit's weight is at most `1e-7` of the total weight, or at the limit of `--max-em-iterations`.

### 7.4 Coverage measures

Each genome is measured on its own; coordinates from different genomes are never combined. For a genome of size `G` with `n` reads, with `span_i` the bases of read `i`, for a pair those of its first mate, and `read_bases_i` the bases both mates cover, counted once where they overlap:

```text
observed_breadth   = merged bases of all reads, both mates of a pair / G
depth              = sum(span_i) / G
mean_span_fraction = clamp(sum(read_bases_i) / G / n, 0, 1)
expected_breadth   = 1 − (1 − mean_span_fraction)^n
OEBR               = observed_breadth / expected_breadth
```

**OEBR** is the observed over expected breadth: reads piled up in a few places give a value well below 1.

The *fixed chunk breadth* is the share of the genome within 1,000 bases of a read, or of the first mate of a pair. The *flexible chunk breadth* is the share within `√G` bases of the midpoint of that read or mate, clamped to its contig:

```text
expected_flex_chunk = 1 − (1 − 1 / ⌊√G / 2⌋)^n
COEBR               = flex_chunk_breadth / expected_flex_chunk
```

**COEBR** is the observed over expected flexible chunk breadth: it tests whether the reads spread over the genome as a whole.

For a fractional index, `G` is the indexed size of the genome.

The p-values of the profile test the breadth and the flexible chunk breadth against their expectation. A ratio within `[0.9, 1.2]` gives `1`; otherwise the deviation is tested one-sided with an exact occupancy model or its binomial or normal approximation, multiplied by the number of genomes tested and capped at 1. The species tests do not use them; only the even-coverage rule does (§7.7).

**Marker genomes.** Each reference sequence of a marker genome is one gene, and a read counts on a gene only when enough of it (of one of its mates, for a pair) lies inside the gene. Chunks of equal length would expect more coverage than reads can give, most of all for short genes, so the genes themselves serve as chunks. From the sample's mappings Metax takes the median read length `R`, the median template length `T` of the pairs, and the bases `a` that a read needs inside a gene to pass the mapped-length and mapped-fraction gates (both gates for short reads, either of them for long reads). A long read also counts on a gene when it aligns to more than half of the gene, so it needs `m = min(a, ⌊L/2⌋ + 1)` bases inside a gene of length `L`. A gene of length `L` then offers

```text
reads:                 c = L − 2a + R + 1
long reads:            c = L − 2m + R + 1
pairs:                 c = L − T + 1
pairs and lone mates:  c = min(L − 2a + T + 1, 2 × (L − 2a + R + 1))
```

placements (none when `L < a`; every gene offers placements to long reads). A long read can run over several genes of the genome, and the two mates of a pair can lie on two neighbouring genes; such a read counts on each gene it covers. With `n` gene hits (reads, counting every gene a read covers) on the genome and `p_i = c_i / Σc`:

```text
genes_hit                 = genes with at least one placed read
expected_genes_hit        = Σ_i 1 − (1 − p_i)^n
fixed and flex chunk      = genes_hit / genes
expected flex chunk       = expected_genes_hit / genes
COEBR                     = genes_hit / expected_genes_hit
expected_breadth          = Σ over marker bases of 1 − (1 − p_i × k_b / s_i)^n, divided by the marker length
```

where `k_b` is the number of the `s_i` possible read starts on gene `i` whose read covers base `b`, so bases near gene ends are expected to be covered less often. The p-value of the genes hit is `1.0` when COEBR lies within `[0.9, 1.2]`, as for the genome p-values (§7.4); outside it, it is the exact probability of hitting at most `genes_hit` genes (multiplied by the number of tests). The observed breadth of a marker genome merges each read, for a pair only its first mate. The breadth p-value is computed as for genomes. A marker species must hit at least `--min-marker-genes` genes (default `3`).

### 7.5 Species tests

A unit is kept when one of its genomes passes all of:

| Test | Rule | Default |
| --- | --- | --- |
| Amount | fixed chunk breadth above the cutoff | automatic (§7.6) |
| OEBR | between the lower bound and `1.50` | lower bound `0.60` |
| COEBR | between the lower bound and `1.50` | lower bound `0.75` for short reads, `0.70` for long reads |
| Won share | at least this share of the reads whose read group in the first EM lists the unit resolve to it | `0.30` |
| Marker genes | a marker genome hits at least this many genes | `3` |

`--min-oebr`, `--min-coebr` and `--min-marker-genes` set the bounds. A marker genome none of whose genes can hold a read of the sample's length is measured as one sequence, without the marker-gene test. The OEBR bound allows for amplified libraries, such as those made with PCR-based kits, which cover a genome unevenly base by base while their chunks stay evenly covered.

**PCR-amplified libraries (`--pcr-amplified`).** PCR copies fragments of low and of high GC content less often than the others. A genome's coverage then follows the GC content along its sequence, and a species that is present can fail the evenness test. With this option, Metax learns from the sample how its coverage depends on GC content, and measures the evenness of such a genome against that. Set it only for libraries made with PCR amplification.

*The curve.* After the first judgment, each species that passes the amount test and the won share teaches the curve with its genome of the most reads (ties: the smaller accession), evenly covered or not, when that genome holds at least `500` reads and passes the amount test. Each such genome is cut into the `K = max(1, ⌊√G / 2⌋)` bins of the chunk expectation, over its sequences in index order. Every read aligned to the species counts, at its placement on the genome, in the bin of its midpoint, whichever species the read goes to; a bin's GC content is that of its A, C, G and T bases in the index. The reads per bin follow a Poisson model with a level per genome and one curve of GC content shared by all genomes: a natural cubic spline with four degrees of freedom, knots at the 5, 27.5, 50, 72.5 and 95 % quantiles of the bins' GC content, GC content held within their 1st to 99th percentile, fitted by maximum likelihood. Runs of at least `3` bins without a read where the fit expects at least `9` reads are parts of the genome that the sample's strain lacks: they are left out and the curve is fitted again, until the bins left out no longer change (at most `10` fits).

*The expectations.* Under the curve, bin `k` takes the share `q_k` of a genome's reads in proportion to the curve at its GC content, and

```text
expected_breadth    = mean over bins of 1 − (1 − min(1, mean_span_fraction · K · q_k))^n
expected_flex_chunk = mean over bins of 1 − (1 − q_k)^n
```

which are those of §7.4 when `q_k = 1/K`.

*Which genomes are measured again.* In the first judgment and in the second look, a genome is measured against these expectations when all of these hold; the bounds and every other test stay the same:

- it holds at least `50` reads, is measured over its sequence, passes the amount test, and its unit wins its share;
- it falls below a lower evenness bound and above no upper one;
- its own reads follow the curve: over its bins, the quasi-Poisson regression of its reads on the logarithm of the curve's rate at the bin's GC content, `log E[y_k] = a + b log f_k`, has a slope `b` above 0 at a one-sided p of at most `0.01` (`b` at least `2.326` standard errors, the variance scaled by the Pearson chi-square over `K − 2`). Reads that a relative shares, and parts of the genome that the sample's strain lacks, also leave a genome uneven, but not in step with the GC content of its bins;
- the curve lowers the expectation of each ratio below its bound by at least `1 %` of its value for even coverage: a smaller correction is within the error of the fitted curve.

The curve lowers both expectations, so it never makes a genome fail, and a genome that passes without it is not measured again. A unit it keeps takes part in all later steps like any other: for example, a virus whose reads a newly kept bacterium explains is removed (§7.7). The decisions table and the profile show the curve's expectations for such a genome, its `genome_tests` end in `under the sample's GC curve`, and the log reports the curve and the species it kept. When no curve can be fitted, nothing changes and the log says so.

*Limits.* The option cannot bring back a species with too few reads left for the amount test. A species that is absent can be kept when its reads come from a close relative whose coverage follows the curve. The option is for long reads (Nanopore, PacBio) and refused on short reads: there more sister species fall just below the evenness bounds on the reads that relatives share, and the curve would let some of them through. It is also refused on a fractional database. It reads the genomes' sequences from the index cache, which the first mapping run against the database creates.

**Low abundance.** In this first judgment, a genome that passes every test but the amount test still keeps its unit when the unit wins at least `0.9` of the reads whose read group in the first EM lists it and the genome holds at least `5` reads, a depth of at least `0.001` and a COEBR of at least `0.85` (every read type). A species at low abundance has too few reads for the cutoff but wins nearly all of them, while reads that a relative in the database explains as well are shared with it. The two floors keep a few stray reads from naming a species, also on a large genome; the stricter COEBR bound catches the reads a relative's genome takes from an absent species, which fall where the two genomes share sequence. A unit judged again (§7.7) is not kept this way, as it counts the reads it takes as won. The rule is off on a fractional database and for a genome measured by its marker genes. The decisions table reports such a species as `kept at low abundance`.

A kept species is reported on its best-fit genome (§7.9). Its coverage columns describe that genome.

### 7.6 Chunk-breadth cutoff and the low-map rule

Without `--min-chunk-breadth`, the cutoff of the amount test is estimated from the read count. With `m` the basis in millions of reads:

| Reads | Cutoff |
| --- | --- |
| Illumina | `0.66·m/(m+1) + 0.24·m/(m+100)` |
| Nanopore, PacBio | `0.85·m/(m+0.78)` |

Both are capped at `0.95`. The basis is all input reads.

**Low-map rule.** A run is a low-map run when its genome-equivalent mapping rate is below `--low-map-rate-threshold` (default `0.30`). Each mapped read counts as the sampling scale of the genome of its first mapping record that is not on a marker genome (`1` for a genome indexed whole, `full size / indexed size` for a sampled one), reads placed only on marker genes are left out, and the sum over the input reads is capped at 1. On a low-map run the basis is the mapped reads, and on a database that is not fractional it is 1.5 times their number when no `--min-chunk-breadth` is given. `--host` turns this rule off.

- `--by-mapped` uses the mapped reads as the basis on every run.
- `--chunk-breadth-scale F` multiplies the automatic cutoff, capped at `1`. It cannot be combined with `--min-chunk-breadth` or `--low-biomass`.
- In `recall` mode, above one million reads in the basis, the automatic cutoff is also multiplied by `0.70 + 0.30/m` for Illumina (at least `0.70`) and by `0.80` for long reads.
- `-c, --min-chunk-breadth` sets the cutoff directly and is not scaled.
- `-l, --low-biomass` is the shorthand for `--min-chunk-breadth 0`, which removes the amount test's cutoff. It cannot be combined with `--min-chunk-breadth` or `--chunk-breadth-scale`.

### 7.7 Second judgment of the species

**Second look.** Sister species that tie on most reads can split them so that neither resolves them, and both are removed. Removed units are judged again, largest first-EM weight first, and named units before a unit labelled above species of their taxon. A removed unit takes the read groups on which no other removed unit is more likely and that it holds with a posterior of at least `0.9` against the kept units. It is kept if it then passes the tests, and competes with the units judged after it.

**Own-evidence look.** A removed unit that covers a genome well enough but wins too small a share is examined next. If the reads it shares with a kept species alone span one of its genomes above the cutoff, it stays removed. Otherwise it is kept when the reads it won with no kept species among their candidates pass the coverage tests on one of its genomes alone. It is reported at its genus when the reads where it ties with another species for the best match alone span one of its genomes.

**Prophage check.** A virus integrated in a host genome collects the reads of that region; viruses, bacteria and archaea are those under the NCBI domains, or under `d:Viruses`, `d:Bacteria` and `d:Archaea` in a database of catalogue labels (§3.4). A kept virus is removed when its own reads, those that list no kept bacterium or archaeon and no taxon labelled above species in their lineages, do not pass the coverage tests over the rest of its genome. Its reads go to the kept units in the second EM.

**Named units first.** A kept unit labelled above species is judged the same way beside the kept, more specific units of its lineage. A species missing from the database whose genomes are labelled only at the genus covers the rest of its genome and stays; an unnamed copy of a named species is removed, and its reads go to that species.

**Even coverage.** A removed species is kept at species when no taxon of its genus is kept and its reads on its strongest genome meet all of: at least `200` reads, OEBR and COEBR within `[0.9, 1.1]`, reads in at least `90 %` of the genome's windows, both p-values at least `1e-5`, and a fixed chunk breadth below the cutoff. The genome is cut into `min(100, n/5)` equal windows for its `n` reads; with fewer than 4 windows the rule does not apply. This keeps large genomes at low depth. Species represented only by marker genes do not take part. The rule is off with `--strict-coverage` and on a fractional database.

### 7.8 Levels above species

The reads that no kept unit takes, placed on genome references or on marker genomes, go to the lowest rank their matches and evidence support. `--strict-coverage` turns this off, and these reads are then dropped.

Two kinds of reads come here:

- **Without a species-level match.** They fail the species gates (§5.2) but pass the floor gates: identity of at least `--genus-identity` (default `0.80`), a mapped fraction of at least `0.60`, and at least 50 mapped bases on short reads. On long reads they need that fraction or the species length gate.
- **Of species not kept.** They pass the species gates, but none of their candidates is kept.

`--genus-identity` is a per-read minimum for reads without a species-level match; reads of species not kept have already passed the species gates. A genus row has its own, stricter tests on the mean of its reads.

A read's *tie set* holds the taxa whose placements lie within the tie margin of its best one.

A candidate row is measured on its *evidence genome*, the genome that most of its reads fit with their fewest errors. A read that fits several genomes equally well counts on each of them, so the result does not depend on how the taxa are numbered. When equally many reads fit several genomes so, the one with the nearest kept relative is taken, as related taxa tend to occur together: a genome whose own species is kept first, then one with a kept species in its genus, its family and so on up to its domain; then the first in the database. The row is measured with that genome's model (§7.4), and its tests depend on the model:

| Test | Evidence on a genome reference | Evidence on a marker genome |
| --- | --- | --- |
| Amount | at least `200` reads | at least `10` genes hit (a read counts on every gene it covers) |
| Genus row: mean identity | at least the species identity cutoff minus `0.09` | at least the species identity cutoff minus `0.09` |
| Genus row: COEBR | at least `0.40` | at least `0.40` over the genes |
| Row above genus: spread | reads in at least `50 %` of the genome's windows, and a block ratio of at least `0.30` | COEBR of at least `0.40` over the genes |

1. **Genus rows.** A read whose tie set lies in one genus is unique to it. The two kinds of reads unique to a genus are judged separately, never added together: the genus gets a row when its unique reads without a species-level match, or its unique reads of species not kept, pass the amount, mean identity and COEBR tests on their own, each on its own evidence genome. Once the genus has a row, its unique reads of both kinds join it, also those of a kind that failed or was too few to judge.
2. **Ties between genera.** A read tied across several genera, at least one with a genus row, is shared by an EM over the genera with a row among all its candidates.
3. **Lowest common ancestor rows.** The other reads go to the lowest common ancestor of their tie set, or the first taxon above it at family, order, class, phylum or domain rank. A taxon gets a row when the reads that reach it pass the amount and spread tests (on a genome reference the window spread and the block ratio). Otherwise they move up one of these ranks, and they stay unexplained above domain.

The *windows* of a genome are `min(100, n/5)` equal parts for its `n` reads; with fewer than 4 the spread is not measured and the row fails. The *block ratio* is the flexible chunk breadth (§7.4) with blocks 15 times as wide: the share of the genome within `15 √G` bases of the midpoint of each read, or of the first mate of a pair, clamped to its contig, over `1 − (1 − 1 / ⌊√G / 30⌋)^n`. A few scattered reads reach many windows, but reads piled in a few places of a large genome reach few blocks. Blocks end with their contig, so on a genome in contigs much shorter than `30 √G` bases, as many metagenome-assembled genomes are, a row above genus needs more reads.

**Kept species on marker genes.** The marker genes of a kept species miss most of its genome and clip reads at their ends, and those reads land on relatives. A taxon holding kept species represented by marker genes therefore gets a row only when its reads number at least `0.15` times the reads of those species; otherwise its reads move up like those of any taxon without a row. For a genus this counts its unique reads of both kinds together, unlike the other tests. When the row's evidence genome is a genome reference, each read of those species counts as `placements(G) / Σ placements(L_i)` whole-genome reads for the declared size `G` of the marker genome the species is reported on and its genes of lengths `L_i` (§7.12), or as one read when that genome declares no size. A kept unit labelled at a genus or higher taxon bounds the row of that taxon too.

A row's depth is that of its evidence genome; for a genus row, that genome comes from the unique reads of the kind its row shows, the passing kind with most of them. On a genome reference it is the bases of all its reads, for a pair those of the first mate, over the indexed length; on a marker genome each read adds its length, for a pair that of its first mate, on every gene it covers over the placements of the genes, as for a species (§7.11). Genomes that equally many of the reads fit share the depth: it is the mean over them.

**Noisy long reads.** A read without a species-level match whose best match, or one tied with it, is a kept species counts for that species and does not go above species. `--strict-coverage` turns this off.

**Limitation.** The reads of a genus missing from the database land on its closest genera. When a sister genus takes them as unique reads and passes the tests, the missing genus is reported as that sister genus. This holds for rows on marker genomes as for rows on genome references.

**References labelled above species.** A genome whose most specific label is a genus, family or higher taxon belongs to a unit of that taxon, judged like a species and reported at that rank and taxid. In a database of catalogue labels the ranks and lineages are those of the labels (§3.4); a taxon whose genomes give it no ancestor has no rows above it. It has no identity rules of §7.10. A row above species of the same taxon is merged with it. When the genomes of a species are only partly labelled at species, and the sample's strain is closest to a genome labelled only at the genus, its reads can be reported at the genus.

### 7.9 Genome level (`--strain`)

The reads the second EM gives to a species are shared among its genomes by the same EM, with a tie margin of `0.1 %` of the longest placement for long reads. The genome with the largest share is the species' best-fit genome. If that genome was not measured, the species is reported on its best-fit genome of the species level: columns 7 to 15 then describe that genome and columns 16 and 17 the genome EM's. The mean identity is taken over the reads whose best species match, within the tie margin, is this species, at any identity the mapper reports, and that align to the genome. The species' `estimated_ani` is `1 − 1.6 × (R − mean identity)`, at most 1, where `R`, the identity of reads on their own genome, is the larger of one minus the sample's error rate (§7.3) and the highest mean identity of a species with at least 1,000 such reads. Reads from the most divergent regions of the genome do not map or match another species better, so the reads show only part of the strain's divergence; the factor `1.6` allows for the rest. A species whose own genome is in the database reads close to 1, not always exactly 1.

**Mapping.** With `--strain`, the mapper keeps at least 50 mappings per read or mate, so that the genomes of a species can be compared. When more genomes match a read equally well than it keeps, the genomes are taken in an order drawn from a sample of the reads (up to 50,000 short or 10,000 long reads): first the genome that seeds most sampled reads best, then, setting aside the reads it explains, the genome that seeds most of the remaining reads best, and so on; a second strain of a species thus follows the first directly. The first four genomes of each species in this order keep their best mapping on every read they map to. Long reads are scored alike on genomes that are identical along them, so that one edit more is a real difference, as on short reads; the genome level then ties long reads as short ones, within `0.5` errors.

**Base counts.** On short reads the mapper also counts the reads' bases on up to three genomes per species: the genomes that seed most of the sampled reads best, each at least three of them. A base counts when its quality is at least 20. Where the two mates of a pair overlap, the position is counted once, with the mates' base where they agree and not at all where they differ. A read stretch that ends in a run of mismatches (past an insertion or deletion the rest of the read is compared out of frame) is cut back to its first mismatch within its last 50 bases. The counts are written beside the profile (§6.5).

**Species ANI.** A species whose reported genome was counted takes as `estimated_ani` its consensus ANI: the share of positions where the reads' consensus base is the genome's, over the positions that at least three reads cover with at least 80 % of them showing one base (or, with fewer than 10,000 such positions, the positions where two or more reads all show one base). Sequencing errors do not count, since the reads must agree. Positions are weighted by their local depth, the mean over 500 bases on each side: reads from stretches where the strain differs much from the genome often fail the mapper's identity cutoffs, so such stretches have fewer reads, and each class of local depth counts by its positions in the genome (a weight of at most 20). Positions whose local depth is below a quarter of the genome's median depth are left out, mostly stretches the strain lacks. A species whose reported genome was not counted takes the distance of its first strain (below) when it has one; with too few positions, and on long reads, which are not counted, the species keeps the `estimated_ani` above. At the genome level the error rate in `R` allows for its being measured on the reads that match best, which have fewer errors than a read has on average: it is the rate of the Poisson count of errors whose lowest three quarters have the mean measured.

**Strain rows.** Each species with a best-fit genome that is not a marker genome gets genome rows of rank `strain`. A read is explained by a genome when that genome has the fewest errors on it among the species' genomes, alone or tied. A set of genomes' *distance* from the sample is the errors its genomes have beyond the fewest any genome has, per aligned base, over the reads that list one of them; sequencing errors count against every genome alike and cancel.

1. The best-fit genome is the first strain. Genomes are added to it in turn, each the genome that explains most of the reads left, while it explains more than half of them, up to three genomes. If they leave no more reads unexplained than differences of 4 in 100,000 bases would, they are the sample's own strains and the first strain's distance is theirs; otherwise the sample holds a strain that is not in the database, and the first strain's distance is the best-fit genome's alone.
2. Up to two further strains follow. A read counts for a genome when the genome explains it with at least 2 errors fewer than every strain before it (reads that no strain before it aligns do not count). The genome with most such reads is a further strain when, if base counts exist for the species and it is the first further strain, the *same-base test* finds two strains: at the positions where it differs from the counted genome, the reads' bases fit two strains at least 500 log units better than one, at least 30 % of those positions show both bases, and positions showing both bases appear in at least 70 % of the windows of 10 kb where the fit expects them. Positions in 1-kb windows more than twice the genome's median window depth plus 2, or where the genomes differ at more than 30 bases, are left out: segments imported from other lineages, where reads of related species land. Without base counts, the genome needs at least 20 such reads and more than half of all reads that some genome outside the strains fits that much better; placed on the first strain's genome, its reads must reach at least half of the 10-kb windows they would reach if they fell into each window in proportion to the reads that fit the strains before it better; and where they lie, the reads that fit the strains before it better must be at least half as frequent among the reads that overlap them as everywhere, as two strains present together leave them. A strain that is not in the database and resembles one genome here and another there leaves reads that fit each genome better too, but never both at the same place. A further strain's distance is measured on the reads it fits better than the strains before it and that one of them also aligns.
3. The reads that match one of the rows' genomes at strain-level identity, the sample's identity to its own genomes (`R`) less `0.005`, are shared among those genomes by a genome EM. A genome with less than `0.1 %` of its species' reads is dropped, and the EM runs again over the rest. Reads of other samples of the same sequencing run reach a few hundredths of a percent of a sample's reads.

On long reads with a mean predicted base accuracy below `0.93`, each species gets its first strain only: sequencing errors hide the few differences of further strains.

A genome row's `estimated_ani` is one less its distance; the first strain's is the consensus ANI when its genome was counted. Its `mean_identity` is that of the reads the genome EM gives it. The decisions table reports each row's coverage, which does not decide it.

A genome row is named by its strain taxid. Without one, it is named `<species name> <accession>` and carries the species' taxid.

The rows of a species are exclusive: a genome row counts each of its reads by the species' share of it times the genome EM's posterior. **A species with genome rows has no row of its own**: the reads its rows do not hold, those that match no reported genome at strain-level identity (genes a strain's genome lacks, its most divergent stretches), go to its rows in proportion to their reads.

### 7.10 Identity rules on fractional databases

On a fractional database, the reads of a genome's unindexed part land on the indexed segments of its relatives, and such a relative can pass every coverage test. Two rules compare the mean identity of the kept species' reads to their best-fit genome. Units labelled above species are not judged.

**Identity margin** (`--identity-margin F`). The baseline is the median of the species' mean identities, weighted by their reads. A species more than `F` below the baseline is left out when a species of its genus within the margin is kept, and otherwise reported at its genus; a species without a genus stays. The rule needs at least 3 species with a measured identity. It applies only when some genome is indexed in part, and has no effect on a full database. The default is `0.025` for Illumina reads, paired or single-end; other inputs use it only when it is given. `--no-identity-margin` turns it off.

**Relative identity gap** (`--relative-identity-gap F`). A species is left out when a species of the same genus with more depth has a mean identity at least `F` higher. This also removes a species that is present but much less abundant than a close relative. It is off by default, except `0.01` for single-end Illumina reads on a fractional database; `--no-relative-identity-gap` turns it off. It can be given for any database.

On a fractional database, reads not placed at a species are not reported above species, and no species is kept for even coverage: the reads of a genome missing from the database land on the indexed segments of many relatives and cannot be counted as full-index equivalents.

### 7.11 Abundance and report filters

Each read adds depth to its candidates: its mapped bases, for a pair those of its first mate, over the genome size, which for a fractional index is the effective indexed size. For a taxon kept by the coverage evidence this is the size of its best-fit genome (§7.9), whichever of its genomes the read placed best on, so that its abundance comes from the genome its presence is reported on. A read on a marker gene adds its length, for a pair that of its first mate, also when it is clipped at the end of the gene, over `Σ placements(L_i)` for the genome's genes of lengths `L_i` (§7.4); for a long read these are the placements of its own length rather than of the median, since long reads differ widely in length, and a read adds this for every gene of the genome it covers. A genome of `G` bases offers about `G` placements, so this is the depth of the whole genome, comparable with the depth of a genome taxon. When no gene of a marker genome can hold a read of the sample's length, its reads add mapped bases over the summed gene length.

Abundance is the depth of each row, normalised over the rows left after the filters. Read counts are the reads on the indexed sequences (§6.1).

`--min-reads N` drops a taxon whose rows hold fewer than `N` reads (column 4), a species counted with its genome rows. `--min-breadth F` drops a taxon whose breadth is below `F`. The reads of a dropped taxon go to no other taxon.

### 7.12 Unclassified estimate

With `--estimate-unclassified`, Metax estimates how much of the input the profile does not explain. Every row explains the reads in its column 4; on a fractional database, those reads times `full_size / effective_size` of the row's genome, the reads a full index would have given it (§4.2). A species represented only by marker genomes explains more than its reads on the marker genes: a genome of declared size `G` offers `placements(G)` read placements against `Σ placements(L_i)` for its genes of lengths `L_i`, with the placements per sequence of §7.4. The placements of the genes count a read on every gene it covers, so the ratio is multiplied by the gene hits per read of the reads resolved to the genome (above 1 where the two mates of a pair lie on two genes). Its reads are multiplied by that ratio, averaged over its marker genomes. Long reads differ in length and can cover several genes, so for them the ratio is measured on the reads resolved to the species' marker genomes. Only genes that need all `a` bases from a read (`⌊L/2⌋ + 1 ≥ a`, §7.4) count: a read's hits on them are found reliably, while hits on shorter genes, which need only more than half of the gene, are often missed. Each hit of a read of length `R` on such a gene stands for `placements(G) / Σ placements(L_i)` whole-genome reads at that length, summed over these genes, and the ratio is their sum over the number of reads. A species that also has genome references counts its reads as they are. Then

```text
unclassified share = 1 − min(1, explained reads / input reads)
```

The estimate is taken over the rows of the profile, after every filter; a species counts once with its genome rows. Rows above species (§7.8) explain their reads, those on a marker evidence genome times that genome's whole-genome ratio, computed as for a species on it; other reads of removed species, reads of dropped rows, and reads that fail the read-level gates count as unexplained. For short reads the estimate is unavailable when any marker genome of a reported marker species has no declared size or no gene that can hold a read of the sample's length; for long reads, when one of its genomes with resolved reads has no declared size or no read is resolved to its marker genomes. It is also unavailable when the evidence genome of a row above species is a marker genome without a whole-genome ratio: it declares no size, no gene can hold a read of the sample's length, or, for long reads, no read placed there hits a gene that needs all `a` bases. The log names the taxon, and `estimated_unclassified_percent` is `NA`. The share is also written to the log. The option cannot be combined with `--host`.

### 7.13 Fixed values

| Value | Setting |
| --- | --- |
| posterior at which a read resolves to a unit | `0.9` |
| lowest won share of a kept unit | `0.3` |
| lowest won share of a unit kept at low abundance | `0.9` |
| fewest reads of a genome that keeps its unit at low abundance | `5` |
| lowest depth of a genome that keeps its unit at low abundance | `0.001` |
| lowest COEBR of a genome that keeps its unit at low abundance | `0.85` |
| fewest reads of a genome that teaches the GC curve (`--pcr-amplified`) | `500` |
| fewest reads of a genome measured against the GC curve | `50` |
| one-sided p at most for a genome's reads to follow the GC curve | `0.01` |
| smallest lowering of a failed ratio's expectation by the GC curve | `1 %` |
| shortest gap of the GC curve, in bins / its fewest expected reads | `3` / `9` |
| upper bound of OEBR and COEBR | `1.5` |
| lower OEBR bound of a species | `0.6` |
| lower COEBR bound, short reads | `0.75` |
| lower COEBR bound, long reads | `0.7` |
| tie margin, short reads, in errors | `0.5` |
| tie margin, long reads, share of aligned bases | `0.005` |
| fixed chunk radius in bases | `1000` |
| fewest reads of an even-coverage species | `200` |
| lowest window spread of an even-coverage species | `0.9` |
| fewest reads of a row above species on a genome reference | `200` |
| fewest genes hit of a row above species on a marker genome | `10` |
| distance of a genus row's mean identity below the species cutoff | `0.09` |
| lowest COEBR of a genus row | `0.4` |
| lowest window spread of a row above genus on a genome reference | `0.5` |
| lowest block ratio of a row above genus on a genome reference | `0.3` |
| block radius of the block ratio, in `√G` | `15` |
| lowest COEBR of a row above genus on a marker genome | `0.4` |
| share of the reads of kept species on marker genes that a row above them needs | `0.15` |
| floor mapped bases of a short read | `50` |
| floor mapped fraction | `0.6` |
| strain-level identity margin | `0.005` |
| species needed for the identity margin | `3` |
| default identity margin | `0.025` |
| relative identity gap, single-end reads on a fractional database | `0.01` |
| noisy long-read accuracy limit | `0.95` |
| lowest automatic long-read identity | `0.84` |
| lowest automatic short-read identity | `0.95` |

## 8. Common Recipes

### 8.1 High-sensitivity Illumina run

```bash
metax profile -d db -i R1.fastq.gz -I R2.fastq.gz -o sample_recall -t 32 --mode recall
```

### 8.2 Stricter reporting

```bash
metax profile -d db -i R1.fastq.gz -I R2.fastq.gz -o sample_strict -t 32 --min-reads 10 --min-oebr 0.85 --min-coebr 0.85
```

### 8.3 Fixed chunk-breadth cutoff and minimum reads

```bash
metax profile -d db -i R1.fastq.gz -I R2.fastq.gz -o sample_filtered -t 32 --min-reads 10 --min-chunk-breadth 0.20
```

### 8.4 Nanopore run with set thresholds

```bash
metax profile -d db -i ont.fastq.gz -s Nanopore -o ont_custom -t 32 --min-identity 0.92 --mapped-len 200 --min-mapped-fraction 0.55
```

### 8.5 Map once, profile several ways

```bash
metax profile -d db -i R1.fastq.gz -I R2.fastq.gz -o sample -t 32 --save-mapping
metax profile --reuse-mapping sample.mapping.tsv.gz -d db -o sample_precision --mode precision
metax profile --reuse-mapping sample.mapping.tsv.gz -d db -o sample_min10 --min-reads 10
```

### 8.6 Sample with few reads

```bash
metax profile -d db -i R1.fastq.gz -I R2.fastq.gz -o sample_lowbiomass -t 32 --low-biomass
```

### 8.7 Marker-gene database

```bash
metax index marker_genes.fa -o db_markers --reference-type markers -t 20
metax profile -d db_markers -i R1.fastq.gz -I R2.fastq.gz -o sample_markers -t 32
```

### 8.8 Genome rows and the decisions table

```bash
metax profile -d db -i R1.fastq.gz -I R2.fastq.gz -o sample_strain -t 32 --strain --save-decisions
```

### 8.9 Fractional database with the relative identity gap

Single-end Illumina reads on a fractional database use the gap by default (§7.10). For paired-end reads, add it for samples in which close relatives are not expected together:

```bash
metax profile -d db_frac_10 -i R1.fastq.gz -I R2.fastq.gz -o sample_frac -t 32 --relative-identity-gap 0.01
```

## 9. Limitations

- The built-in mapper is a coordinate mapper, not a full base-level aligner, and normal runs do not produce SAM. Metax profiles only its own coordinate mappings.
- On marker-gene and fractional databases, per-read classification lists only the reads on the indexed part of each genome (§6.3).
- A reference that consists mostly of foreign DNA can produce a false row above species (§7.8).
- A genus missing from the database can be reported as a close sister genus (§7.8).
- The identity margin also reports at genus, or leaves out, a species present only as a strain that has diverged clearly from every reference of its species (§7.10).
- The unclassified estimate counts reads failing the read-level gates, and reads of removed species that no row above species takes, as unexplained, so it errs high. For marker databases it depends on the genome sizes declared in the reference FASTA (§7.12).
- A database of catalogue labels knows only the lineages its headers give (§3.4), and takes no host filter.
- Windows is supported only through WSL.
