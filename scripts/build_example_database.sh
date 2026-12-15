#!/usr/bin/env bash
set -euo pipefail

dataset="${1:-sclc_cell_line}"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_dir="$(cd "${script_dir}/.." && pwd)"
example_root="${PEAKSIG_EXAMPLE_DATABASE:-${repo_dir}/../example_database}"
output_dir="${repo_dir}/results"

case "${dataset}" in
  tcga_atac|sclc_cell_line|nci_60_cell_line|fetal_lung) ;;
  *)
    echo "Unknown dataset: ${dataset}" >&2
    echo "Choose: tcga_atac, sclc_cell_line, nci_60_cell_line, or fetal_lung" >&2
    exit 2
    ;;
esac

mkdir -p "${output_dir}"
output_path="${output_dir}/${dataset}.bedxp2"
dataset_dir="$(python3 "${script_dir}/example_inputs.py" "${example_root}" "${dataset}" "${output_dir}/.datasets")"
chrom_sizes="${repo_dir}/examples/hg38.main.chromsizes"

(
  cd "${dataset_dir}"
  track_args=()
  if [[ -f bed_manifest.csv ]]; then
    track_args+=(--bed-manifest bed_manifest.csv)
  fi
  python3 "${repo_dir}/scripts/build_bedxp2.py" \
    --bed-list bed_files.txt \
    "${track_args[@]}" \
    --chromsizes "${chrom_sizes}" \
    --bin-size 500 \
    --threads "${PEAKSIG_BUILD_THREADS:-8}" \
    --out "${output_path}"
)

echo "Built ${output_path}"
