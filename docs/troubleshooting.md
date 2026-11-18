# Troubleshooting

## `Unsupported BEDXP2 version` or `Invalid BEDXP2 magic`

The selected file is not a compatible PeakSig BEDXP2 database. Rebuild it with the bundled builder and inspect it with `bedxp2_inspect`.

## Many query intervals are not retained

Confirm that query and database use the same genome assembly and chromosome naming convention (`chr1` versus `1`). Check for invalid, negative, reversed, or zero-width coordinates.

## Results are empty

Verify the database with `bedxp2_inspect`, confirm exact chromosome names, and test a known overlapping BED. PeakSig emits only touched tracks.

## Building the database is slow or fills temporary storage

Use a local scratch filesystem, reduce `--threads`, and ensure that free temporary space is larger than the input collection. Avoid network-mounted temporary directories for large builds.

## Search uses too many CPU cores

Set `RAYON_NUM_THREADS`, for example:

```bash
RAYON_NUM_THREADS=8 peaksig database.bedxp2 query.bed > results.tsv
```

## A large matrix exhausts memory downstream

The PeakSig output itself is sparse. Avoid pivoting it into a dense dataframe; filter, aggregate, or use a sparse matrix library first.
