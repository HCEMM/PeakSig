# Worked examples

The examples assume that this repository and `example_database/` share a parent directory:

```text
parent/
├── peaksig_tool/
└── example_database/
```

## Example 1: ASCL1-positive SCLC enhancer enrichment

**Aim:** identify transcription factors or regulatory contexts enriched in active enhancers from ASCL1-positive small-cell lung cancer.

Build the adjacent SCLC example collection:

```bash
cd peaksig_tool
./scripts/build_example_database.sh sclc_cell_line
```

Run the supplied 5,000-locus query:

```bash
./scripts/run_enrichment_example.sh results/sclc_cell_line.bedxp2
```

Inspect the highest GIGGLE-style scores:

```bash
head -n 11 results/ascl1_sclc_enrichment.tsv
```

The SCLC example database contains H3K27ac tracks. A transcription-factor enrichment example requires a transcription-factor reference collection such as Cistrome TF/Transfac in BEDXP2 format; the command itself is unchanged.

## Example 2: prostate risk loci matrix

```bash
./target/release/peaksig_matrix \
  /path/to/reference.bedxp2 \
  examples/prostate_risk_loci_hg38.bed \
  binary \
  results/prostate.matrix.tsv \
  results/prostate.rows.tsv \
  results/prostate.cols.tsv
```

Join the sparse entries to `rows.tsv` and `cols.tsv` before plotting or aggregation.

## Build another adjacent example collection

The builder wrapper accepts:

- `tcga_atac`
- `sclc_cell_line`
- `nci_60_cell_line`
- `fetal_lung`

For example:

```bash
./scripts/build_example_database.sh fetal_lung
```

These collections are hg38 and include track, metadata, and annotation tables beside the BED files.
