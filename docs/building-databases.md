# Building BEDXP2 databases

BEDXP2 combines a binned candidate index with exact intervals for every reference track. PeakSig first finds candidate tracks through bins, then refines their overlaps using the stored intervals.

## Inputs

- BED, narrowPeak, or broadPeak files, optionally gzip-compressed;
- a text file listing one reference file per line, or one or more paths/globs;
- chromosome sizes for the intended genome assembly.

Track names are derived from input basenames after removing common BED/peak extensions. Use unique basenames because those names become the stable labels in PeakSig output.
If the intended track names differ from the filenames, supply `--bed-manifest` with `track_id`, `track_name`, and `bed_file` columns in the same order as the BED list.

## Build from a Zenodo example ZIP

The example wrapper supports `tcga_atac.zip`, `sclc_cell_line.zip`, `nci_60_cell_line.zip`, and `fetal_lung.zip` from [Databases for PeakSig on Zenodo](https://doi.org/10.5281/zenodo.24687467). For example:

```bash
PEAKSIG_EXAMPLE_DATABASE=/absolute/path/to/zenodo-downloads ./scripts/build_example_database.sh tcga_atac
./target/release/bedxp2_inspect results/tcga_atac.bedxp2
```

The wrapper extracts the archive as needed, checks that the BED tracks match the metadata and annotation tables, and builds all four examples against the same bundled 24-chromosome file, `examples/hg38.main.chromsizes`. This is identical to the sizes file in the TCGA ATAC archive. No prebuilt BEDXP2 is required. The general-purpose builder below still accepts a chromosome sizes file for any supported assembly or contig set.

## Build from a file list

Run the command from the directory against which paths in `bed_files.txt` are relative:

```bash
python3 /path/to/peaksig/scripts/build_bedxp2.py \
  --bed-list bed_files.txt \
  --chromsizes /path/to/peaksig/examples/hg38.fa.sizes \
  --bin-size 500 \
  --threads 8 \
  --out collection.hg38.500bp.bedxp2
```

## Build from files or a glob

```bash
python3 scripts/build_bedxp2.py \
  --beds 'reference_tracks/*.bed.gz' \
  --chromsizes examples/hg38.fa.sizes \
  --bin-size 500 \
  --threads 8 \
  --out collection.hg38.500bp.bedxp2
```

## Inspect the result

```bash
./target/release/bedxp2_inspect collection.hg38.500bp.bedxp2
```

## Recommended manifest

Record the assembly, chromosome-size checksum, build date, builder version/commit, bin size, ordered track list, input checksums, and output checksum. Keep metadata and annotation tables keyed by the same track identifiers used in the index.

## Resource notes

Database construction streams input but creates temporary per-track and per-chromosome files. Large collections require substantial temporary disk space. Use a local scratch filesystem where possible and set `--threads` according to both available memory and storage throughput.
