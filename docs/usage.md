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

## Database inspection

```text
bedxp2_inspect <database.bedxp2>
```

The inspector prints the format version, bin size, chromosome count, track count, index offsets, per-chromosome index statistics, and per-track interval counts.
