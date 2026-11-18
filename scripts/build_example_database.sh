#!/usr/bin/env bash
set -euo pipefail

dataset="${1:-sclc_cell_line}"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_dir="$(cd "${script_dir}/.." && pwd)"
example_root="${PEAKSIG_EXAMPLE_DATABASE:-${repo_dir}/../example_database}"
dataset_dir="${example_root}/${dataset}"
output_dir="${repo_dir}/results"

case "${dataset}" in
  tcga_atac|sclc_cell_line|nci_60_cell_line|fetal_lung) ;;
  *)
    echo "Unknown dataset: ${dataset}" >&2
    echo "Choose: tcga_atac, sclc_cell_line, nci_60_cell_line, or fetal_lung" >&2
    exit 2
    ;;
esac

if [[ ! -f "${dataset_dir}/bed_files.txt" ]]; then
  echo "Missing ${dataset_dir}/bed_files.txt" >&2
  echo "Place example_database beside this repository or set PEAKSIG_EXAMPLE_DATABASE." >&2
  exit 1
fi

mkdir -p "${output_dir}"
output_path="${output_dir}/${dataset}.bedxp2"

(
  cd "${dataset_dir}"
  python3 "${repo_dir}/scripts/build_bedxp2.py" \
    --bed-list bed_files.txt \
    --chromsizes "${repo_dir}/examples/hg38.fa.sizes" \
    --bin-size 500 \
    --threads "${PEAKSIG_BUILD_THREADS:-8}" \
    --out "${output_path}"
)

echo "Built ${output_path}"
