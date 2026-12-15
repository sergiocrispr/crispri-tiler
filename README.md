# crispri-tiler

Design CRISPRi tiling guide RNA libraries for systematic interrogation of genomic regions.

Built on the methodology from [GuideScan2](https://doi.org/10.1186/s13059-025-03488-8) (Schmidt, Zhang et al., *Genome Biology* 2025) for guide enumeration and quality filtering.

## What it does

Given a genomic region, `crispri-tiler`:

1. **Enumerates** all 20-mer protospacers with an NGG (or NAG) PAM on both strands
2. **Filters** by GC content (20–80%), homopolymer runs (>4 nt), and optional minimum spacing
3. **Outputs** a ranked TSV or BED file of candidate guides ready for oligo ordering

Default target region: **STXBP1** (chr9:127,559,370–127,716,027, gene body ± 20 kb).

## Installation

```bash
# with uv (recommended)
uv pip install -e .

# or with pip
pip install -e .
```

### Dependencies

- Python ≥ 3.10
- pyfaidx (local FASTA access)
- pysam
- numpy, pandas
- click

## Usage

```bash
# Default: STXBP1 region, output to stdout
crispri-tiler

# Specify region and output file
crispri-tiler chr9:127559370-127716027 -o stxbp1_guides.tsv

# BED format output
crispri-tiler chr9:127559370-127716027 -o stxbp1_guides.bed

# Use local genome FASTA (faster for large regions)
crispri-tiler chr9:127559370-127716027 --fasta /path/to/hg38.fa -o guides.tsv

# Spaced tiling: one guide every ≥50 bp per strand
crispri-tiler chr9:127559370-127716027 --step-size 50 -o guides.tsv

# Custom GC and PAM
crispri-tiler chr2:100000-200000 --min-gc 0.30 --max-gc 0.70 --pam NAG
```

## Options

| Option | Default | Description |
|--------|---------|-------------|
| `REGION` | `chr9:127559370-127716027` | Genomic region (chrN:start-end) |
| `--fasta` | None | Indexed FASTA file; uses Ensembl REST API if omitted |
| `--pam` | `NGG` | PAM sequence (`NGG` or `NAG`) |
| `--guide-length` | `20` | Protospacer length |
| `--min-gc` | `0.20` | Minimum GC fraction |
| `--max-gc` | `0.80` | Maximum GC fraction |
| `--exclude-homopolymers` | `True` | Remove guides with >4-nt homopolymer runs |
| `--step-size` | None | Minimum bp between guides on the same strand |
| `-o / --output` | stdout | Output file (.tsv or .bed) |

## Output format

### TSV (default)

| Column | Description |
|--------|-------------|
| chrom | Chromosome |
| start | 0-based start position |
| end | End position (exclusive) |
| strand | + or - |
| sequence | 20-mer protospacer |
| pam | 3-nt PAM |
| gc_content | GC fraction (0–1) |
| has_homopolymer | Homopolymer flag |

### BED6

Standard BED6 with the protospacer as the name field and GC content × 1000 as the score.

## Methodology

Guide enumeration and filtering follows the GuideScan2 framework:

- **PAM recognition**: NGG (SpCas9) or NAG (alternative PAM)
- **GC filtering**: 20–80% (per Hanna & Doench 2020 guidelines)
- **Homopolymer exclusion**: Runs of >4 identical bases reduce cloning/synthesis efficiency
- **Specificity scoring**: CFD-based, defined as `1 / (1 + Σ CFD(o, g))` over all off-targets (requires GuideScan2 database integration — planned)

## References

- Schmidt H, Zhang M, et al. "Genome-wide CRISPR guide RNA design and specificity analysis with GuideScan2." *Genome Biology* 26, 41 (2025). [DOI](https://doi.org/10.1186/s13059-025-03488-8)
- Doench JG, et al. "Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9." *Nature Biotechnology* 34, 184–191 (2016).

## License

MIT
