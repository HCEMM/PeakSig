# Installation

## Requirements

- macOS or Linux on a 64-bit system, with Git;
- Rust 1.85 or newer (edition 2024 support);
- Python 3.9 or newer only when building BEDXP2 databases;
- sufficient free disk space for the database and temporary build files.

No Python packages are required by the index builder.

## Fresh install from source

```bash
git clone https://github.com/HCEMM/PeakSig.git peaksig_tool
cd peaksig_tool
cargo build --release --locked
```

Verify the installation:

```bash
./target/release/peaksig --version
./target/release/peaksig_matrix --help
./target/release/bedxp2_inspect --help
```

For system-wide access, copy the three binaries to a directory on `PATH`, for example `$HOME/.local/bin`.

## Build and run the Zenodo example

1. Download `sclc_cell_line.zip` from [Databases for PeakSig on Zenodo](https://doi.org/10.5281/zenodo.24687467). Save the unextracted ZIP in a directory called `example_database/` next to the `peaksig_tool/` checkout. You do not need a prebuilt BEDXP2 file or any of the other archives for this test.
2. From `peaksig_tool/`, build the reference and run enrichment:

   ```bash
   ./scripts/build_example_database.sh sclc_cell_line
   ./scripts/run_enrichment_example.sh results/sclc_cell_line.bedxp2
   ```

   Results are written to `results/ascl1_sclc_enrichment.tsv`. To inspect the index, run `./target/release/bedxp2_inspect results/sclc_cell_line.bedxp2`; it should report 24 chromosomes and 14 tracks.

If you downloaded the ZIP to a different directory, use `PEAKSIG_EXAMPLE_DATABASE=/absolute/path/to/zenodo-downloads ./scripts/build_example_database.sh sclc_cell_line`.

The same builder can install `tcga_atac.zip`, `nci_60_cell_line.zip`, and `fetal_lung.zip`. All four archives are built using the bundled `examples/hg38.main.chromsizes` (`chr1`–`chr22`, `chrX`, `chrY`). See [Building BEDXP2 databases](building-databases.md) for more examples. To test the binaries without downloading data, run `./scripts/smoke_test.sh`.

## Thread control

PeakSig uses Rayon for CPU-parallel search operations. Limit the thread pool with `RAYON_NUM_THREADS`:

```bash
RAYON_NUM_THREADS=8 ./target/release/peaksig database.bedxp2 query.bed > results.tsv
```

The database builder has a separate `--threads` option.

## Updating

After pulling new source code, rebuild with:

```bash
cargo build --release --locked
```

Keep the Cargo lock file under version control so release builds use the tested dependency versions.

If you previously built a demo index, rerun `build_example_database.sh` for that collection to rebuild it with the shared chromosome sizes.
