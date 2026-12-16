<p align="center">
  <img src="assets/peaksig-logo-full.svg" alt="PeakSig" width="360">
</p>

# PeakSig command-line tool

> **Under development.** Features, defaults, and documentation may change.

PeakSig is a downstream genomic-region enrichment and annotation engine. It compares BED-like query regions with large collections of indexed genomic tracks and can also generate sparse locus-by-track overlap matrices.

This repository contains the standalone Rust engine, the BEDXP2 index builder, small query examples, and documentation suitable for a GitHub repository or GitHub Pages site. The Streamlit interface is maintained in the sibling [`peaksig_website`](../peaksig_website) repository.

> PeakSig expects already processed genomic regions. It does not perform sequencing QC, read alignment, normalization, peak calling, or differential-accessibility testing.

## Main capabilities

- Memory-mapped BEDXP2 databases for fast, low-copy access.
- Binned candidate discovery followed by exact interval refinement.
- Per-track enrichment, overlap, similarity, Fisher-test, odds-ratio, and GIGGLE-style scores.
- Sparse locus-by-track matrices in binary, Jaccard, coverage, or combined modes.
- BED, narrowPeak, and broadPeak inputs through their first three columns.
- Reproducible database construction from BED files and chromosome sizes.

## Quick start

### 1. Install and compile

Install [Rust](https://www.rust-lang.org/tools/install) 1.85 or newer, then run:

```bash
git clone https://github.com/HCEMM/PeakSig.git peaksig_tool
cd peaksig_tool
cargo build --release --locked
```

The compiled commands are written to `target/release/`:

- `peaksig` — enrichment and overlap statistics;
- `peaksig_matrix` — sparse locus-by-track matrices;
- `bedxp2_inspect` — database structure and integrity summary.

### 2. Build an example database

Download `sclc_cell_line.zip` from [Databases for PeakSig on Zenodo](https://doi.org/10.5281/zenodo.24687467) and build the SCLC reference index directly:

```bash
PEAKSIG_EXAMPLE_DATABASE=/absolute/path/to/zenodo-downloads ./scripts/build_example_database.sh sclc_cell_line
```

The script writes `results/sclc_cell_line.bedxp2`. All Zenodo examples use the same bundled 24-chromosome hg38 sizes. The script also accepts an unpacked `sclc_cell_line/` folder. If the downloads are in the sibling `example_database/` directory, omit `PEAKSIG_EXAMPLE_DATABASE`.

### 3. Run enrichment

```bash
./target/release/peaksig \
  results/sclc_cell_line.bedxp2 \
  examples/ascl1_sclc_h3k27ac.bed \
  > results/ascl1_sclc_enrichment.tsv
```

Or use the wrapper:

```bash
./scripts/run_enrichment_example.sh results/sclc_cell_line.bedxp2
```

### 4. Generate a sparse overlap matrix

```bash
./scripts/run_matrix_example.sh results/sclc_cell_line.bedxp2 binary
```

The matrix is written in coordinate form (`row_id`, `col_id`, `score`) together with row and column mapping tables.

## Input conventions

- Coordinates are **0-based, half-open** BED coordinates: `[start, end)`.
- Query and reference data must use the same genome assembly. The supplied examples are hg38.
- PeakSig reads the first three tab-separated columns. Extra narrowPeak/broadPeak fields are allowed and ignored by the command-line engine.
- Comment, `track`, and `browser` lines are skipped.
- Unknown chromosomes and invalid or zero-width intervals are skipped and reported through input/kept counts.
- Plain-text BED is accepted for query input. Reference BED files used by the builder may be plain text or gzip-compressed.

## Documentation

- [Installation](docs/installation.md)
- [Building BEDXP2 databases](docs/building-databases.md)
- [Command-line usage](docs/usage.md)
- [Worked examples](docs/examples.md)
- [Output columns and interpretation](docs/output-columns.md)
- [Reproducibility and limitations](docs/reproducibility-and-limitations.md)
- [Troubleshooting](docs/troubleshooting.md)

## Repository layout

```text
.
├── src/                         Rust search and matrix engine
├── scripts/build_bedxp2.py      BED/narrowPeak/broadPeak index builder
├── scripts/*.sh                 Reproducible example workflows
├── examples/                    Small hg38 query files and chromosome sizes
├── docs/                        GitHub Pages-ready documentation
├── CONTRIBUTING.md              Development and review expectations
└── .github/workflows/ci.yml     Build and formatting checks
```

## Scientific scope

PeakSig is intended for downstream interpretation of genomic interval sets. Enrichment depends on the selected reference collection, genome assembly, interval definitions, database composition, and multiple-testing strategy. GIGGLE-style scores are ranking scores rather than calibrated probabilities; report effect sizes and adjusted significance values where appropriate.

## Citation and license

PeakSig is licensed under the [GNU General Public License, version 3](LICENSE). Citation information will be added when the manuscript is released.
