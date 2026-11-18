#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: $0 <database.bedxp2> [mode] [query.bed]" >&2
  exit 2
fi

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_dir="$(cd "${script_dir}/.." && pwd)"
database="$1"
mode="${2:-binary}"
query="${3:-${repo_dir}/examples/prostate_risk_loci_hg38.bed}"
binary="${repo_dir}/target/release/peaksig_matrix"
output_dir="${repo_dir}/results/matrix_example"

if [[ ! -x "${binary}" ]]; then
  echo "Missing ${binary}; run: cargo build --release --locked" >&2
  exit 1
fi

mkdir -p "${output_dir}"
"${binary}" "${database}" "${query}" "${mode}" \
  "${output_dir}/matrix.tsv" \
  "${output_dir}/rows.tsv" \
  "${output_dir}/cols.tsv"

echo "Wrote ${output_dir}/matrix.tsv"
echo "Wrote ${output_dir}/rows.tsv"
echo "Wrote ${output_dir}/cols.tsv"
