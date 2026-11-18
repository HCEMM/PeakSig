# Contributing

Contributions should preserve PeakSig's scope as a downstream genomic-region enrichment and annotation framework.

## Development checks

```bash
cargo fmt --all -- --check
cargo clippy --all-targets --locked
cargo test --locked
cargo build --release --locked
./scripts/smoke_test.sh
python3 -m py_compile scripts/build_bedxp2.py
```

## Pull requests

- Describe the scientific and software behavior being changed.
- Add or update a reproducible test when changing database parsing, interval semantics, statistics, or matrix scores.
- Preserve 0-based, half-open BED coordinate behavior unless a versioned format change is explicitly proposed.
- Document output-schema changes and provide a migration note.
- Do not silently change statistical definitions or result rankings.
- Keep upstream sequencing preprocessing, peak calling, and differential testing outside the command-line engine.

## Data and privacy

Do not commit controlled-access or identifiable data. Small synthetic or redistributable fixtures are preferred for tests.
