# Command-line usage

## Enrichment search

```text
peaksig <database.bedxp2> <query.bed>
```

The result table is written to standard output; progress summaries are written to standard error.

```bash
peaksig database.bedxp2 query.bed > enrichment.tsv
```

Only tracks touched by the query are emitted. Use the database track table or metadata file when a complete track universe is needed downstream.

## Sparse overlap matrix

```text
peaksig_matrix <database.bedxp2> <query.bed> <mode> \
  <matrix.tsv> <rows.tsv> <cols.tsv>
```

Modes:

- `binary` — 1 if the query locus overlaps the reference track;
- `jaccard` — intersection divided by union for that locus/track pair;
- `coverage` — fraction of the query locus covered by the reference track;
- `jaccard_x_coverage` — product of Jaccard and query coverage.

The sparse matrix contains only non-zero entries:

```text
row_id  col_id  score
```

`rows.tsv` maps row identifiers to genomic coordinates, and `cols.tsv` maps column identifiers to reference track names.

Append `--include-track-stats` to add `track_bins_total` and `is_candidate` to
`cols.tsv`. A candidate has at least one query bin in common with the track,
even when its intervals have no exact overlap. This is the same candidate
criterion used by the enrichment executable.

Set `RAYON_NUM_THREADS` to control the number of overlap-scoring workers. By
default, PeakSig keeps a bounded number of scored batches in memory and writes
them to the TSV in order as workers score the next batches. To use less batch
memory, set `PEAKSIG_MATRIX_OUTPUT_MODE=temp-files`. Workers then write
temporary batches alongside the matrix output, and PeakSig merges and removes
them as it goes. Both modes produce the same TSV and mapping files.

```bash
RAYON_NUM_THREADS=8 PEAKSIG_MATRIX_OUTPUT_MODE=temp-files \
  peaksig_matrix reference.bedxp2 query.bed binary matrix.tsv rows.tsv cols.tsv
```

## Database inspection

```text
bedxp2_inspect <database.bedxp2>
```

The inspector prints the format version, bin size, chromosome count, track count, index offsets, per-chromosome index statistics, and per-track interval counts.
