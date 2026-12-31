<div align="center">

# seqbelt

**A lightweight command-line toolkit that brings utilities for sequence, annotation, assembly, variant, and comparative-genomics data processing.**



## Requirements

- Python 3
- Python3 modules
  - pysam (optional; only needed when running `fasta seq-stat` on BAM files)

All remaining functionality uses only the Python standard library; no other third-party software or libraries are required.

## Installation

Clone or copy the `seqbelt/` directory, then either run the executable in place:

```bash
cd seqbelt
./seqbelt --help
```

or add it to your `PATH` once and call it from anywhere:

```bash
export PATH="/path/to/seqbelt:$PATH"   # add to ~/.zshrc or ~/.bashrc
seqbelt --help
```

Verify the installation:

```bash
seqbelt --version        # seqbelt 1.0.0
seqbelt fasta --help     # list all 17 fasta subcommands
```

## Quick Start

A few typical one-liners:

```bash
# Validate CDS records and summarize error types, in parallel
seqbelt fasta check-cds -i cds.fa --detail -j 8

# FASTA/FASTQ length statistics (N90/N80/.../N50, total size, counts)
seqbelt fasta seq-stat -i genome.fa.gz

# Genes overlapping BED regions by >= 50%
seqbelt gff genes-in-range -g genes.gff3 -b regions.bed -t 50 -o out.tsv -j 8

# Soft-mask genome regions as N (column 4 score > 150)
seqbelt fasta mask-genome -i genome.fa -b regions.bed -o masked.fa -t 150

# Simulate contigs with a target N50 of 500 kb
seqbelt simulate sim-contigs -i genome.fa -o contigs.fa -n 500k

# Subset VCF samples and drop records with missing rate > 40%
seqbelt vcf subset -i input.vcf.gz -l samples.txt -o subset.vcf.gz -m 0.4
```

Every command supports `--help` for its full option list:

```text
$ seqbelt fasta check-cds --help
usage: seqbelt fasta check-cds [-h] -i INPUT [--detail] [-o OUTPUT] [-j JOBS]

options:
  -i, --input INPUT    Input CDS FASTA file
  --detail             Show details for each invalid CDS
  -o, --output OUTPUT  Output file (default: stdout)
  -j, --jobs JOBS      Number of worker processes, default 1
```

## Command Reference

### fasta: sequence file tools (17)

| Subcommand | Description | Parallel |
|---|---|---|
| `chr-len` | Report sequence lengths; `--chr-only` keeps sequences whose ID starts with `chr` | |
| `gap-cnt` | Count contiguous N gaps per sequence | ✓ |
| `eval-filled-gaps` | Evaluate gap filling of a reference assembly in a query assembly | ✓ |
| `filter-cds` | Write CDS records failing length, start-codon, or stop-codon checks | ✓ |
| `check-cds` | Validate CDS records and summarize error categories | ✓ |
| `seq-stat` | FASTA/FASTQ length statistics, including N-thresholds and length counts (BAM via optional `pysam`) | |
| `extract-fastx` | Extract FASTA/FASTQ records by ID list (`.gz` supported) | |
| `extract-seq-bed` | Extract sequences with 4- or 5-column BED coordinates (1-based) | |
| `extract-seq-bed5` | Strand-aware extraction with 5-column BED coordinates (1-based) | |
| `subseq` | Extract subsequences from BED intervals (0-based, inclusive) | |
| `split-chr` | Split a FASTA file into one file per `chr` sequence | |
| `split-id` | Split a FASTA file into one file per sequence ID | |
| `split-count` | Split by sequence count (`-m S`) or output-file count (`-m F`) | |
| `mask-genome` | Mask BED intervals as N, selected by column-4 score threshold | ✓ |
| `gbff-to-fasta` | Convert NCBI GenBank files to FASTA | |
| `chr-to-ctg` | Reconstruct contig FASTA from chromosome FASTA via AGP | |
| `split-ctg-agp` | Group and split contig FASTA records by chromosome via AGP | |

### gff: GFF3 annotation tools (11)

| Subcommand | Description | Parallel |
|---|---|---|
| `extract-genes` | Extract gene intervals as BED by ID list (ID from the first attribute) | |
| `gene-regions` | Extract gene intervals as BED by ID list (ID from the second attribute) | |
| `filter-gff` | Filter GFF3 records by an ID/Name list | |
| `genes-in-range` | Find genes whose overlap with BED intervals meets a threshold | ✓ |
| `find-ovlp` | Find groups of overlapping genes on the same strand | |
| `sort-gff3` | Sort GFF3 by coordinates and rename gene/transcript/child IDs | |
| `rename-id` | Rename gene IDs and update matching FASTA sequence IDs | |
| `transfer-gff-agp` | Lift GFF3 coordinates between assemblies via old and new AGP files | |
| `gene-te-ovlp` | Percentage of each gene overlapping TE regions | ✓ |
| `vcf-exon-intron` | Classify VCF positions as exon or intron | ✓ |
| `snp-exon-intron` | Classify SNP positions as exon or intron, keeping the input line | ✓ |

### agp / bed / vcf (6)

| Subcommand | Description | Parallel |
|---|---|---|
| `agp stat` | Summarize haplotype chromosome lengths and unanchored contigs | |
| `agp stat-detail` | Summarize anchored/unanchored contigs and gaps as CSV | |
| `agp convert-qtl` | Convert contig-level QTL positions to chromosome coordinates | |
| `bed merge` | Merge BED intervals within a max distance and deduplicate names | |
| `vcf extract` | Extract VCF records overlapping BED intervals | |
| `vcf subset` | Select samples and filter records by missing-genotype rate | |

### synteny: comparative genomics tools (6)

| Subcommand | Description | Parallel |
|---|---|---|
| `anchorwave` | Convert AnchorWave MAF alignments to a SNP/INS/DEL interval table | ✓ |
| `mcscanx-circos` | Convert MCScanX collinearity output to Circos links | |
| `simple-circos` | Convert JCVI simple files to Circos links | |
| `remove-region-blast` | Compute remaining chromosome intervals after removing BLAST hits | |
| `modify-geno` | Replace a genotype column using MUMmer `show-snps` results | |
| `eval-synteny` | Evaluate synteny via longest increasing subsequence (LIS) over gene order | ✓ |

### simulate: simulation tools (3)

| Subcommand | Description | Parallel |
|---|---|---|
| `sim-sid` | Simulate SNPs, insertions, and deletions with variant tables and FASTA | |
| `sim-contigs` | Fragment a genome into contigs with target N50 and length ranges | |
| `sim-collapse` | Collapse homologous contig regions from BLAST alignments | |

> ✓ marks commands that accept `-j/--jobs` for multiprocessing (see below).

## Parallel Processing

Data-parallel commands accept `-j/--jobs N`. The default `N = 1` runs sequentially; with `N > 1`, independent records or intervals are distributed across a process pool while **output order and formatting stay identical** to a sequential run.

| Category | Commands |
|---|---|
| `fasta` | `gap-cnt`, `eval-filled-gaps`, `filter-cds`, `check-cds`, `mask-genome` |
| `gff` | `genes-in-range`, `gene-te-ovlp`, `vcf-exon-intron`, `snp-exon-intron` |
| `synteny` | `anchorwave`, `eval-synteny` |

```bash
seqbelt fasta filter-cds -i cds.fa -o invalid_cds.fa -j 8
seqbelt gff gene-te-ovlp -g genes.gff3 -t repeats.gff3 -o te_overlap.tsv -j 8
seqbelt synteny anchorwave -i alignment.maf -o variants.tsv -j 8
```

