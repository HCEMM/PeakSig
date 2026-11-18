# Installation

## Requirements

- macOS or Linux on a 64-bit system;
- Rust 1.85 or newer (edition 2024 support);
- Python 3.9 or newer only when building BEDXP2 databases;
- sufficient free disk space for the database and temporary build files.

No Python packages are required by the index builder.

## Build from source

```bash
git clone <repository-url> peaksig
cd peaksig
cargo build --release --locked
```

Verify the installation:

```bash
./target/release/peaksig --version
./target/release/peaksig_matrix --help
./target/release/bedxp2_inspect --help
```

For system-wide access, copy the three binaries to a directory on `PATH`, for example `$HOME/.local/bin`.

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
