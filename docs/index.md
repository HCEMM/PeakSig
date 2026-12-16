<p align="center">
  <img src="assets/peaksig-logo-full.svg" alt="PeakSig" width="360">
</p>

# PeakSig

> **Under development.** Features, defaults, and documentation may change.

PeakSig is a fast genomic-region enrichment and annotation framework for comparing one or more BED-like query sets with indexed reference collections.

For the browser interface and its four redistributable demonstration collections, see the sibling [`peaksig_website`](../../peaksig_website) repository.

## Choose a task

| Goal | Command | Output |
|---|---|---|
| Rank reference tracks for one query BED | `peaksig` | One TSV row per overlapping reference track |
| Build a locus-by-track overlap matrix | `peaksig_matrix` | Sparse matrix plus row/column mappings |
| Build a reusable reference index | `scripts/build_bedxp2.py` | One memory-mappable `.bedxp2` file |
| Check an index | `bedxp2_inspect` | Database header, chromosomes, and track counts |

Start with the [installation guide](installation.md), then follow the [worked examples](examples.md).

## Core workflow

1. Prepare query intervals in BED coordinates.
2. Select or build a BEDXP2 reference collection using the same assembly.
3. Run enrichment or sparse-matrix generation.
4. Join track identifiers with collection metadata and annotations.
5. Interpret effect sizes, similarity metrics, and adjusted statistical results together.

PeakSig is a downstream analysis tool; upstream read processing and peak calling are outside its scope.
