#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: $0 <database.bedxp2> [query.bed] [output.tsv]" >&2
  exit 2
fi

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_dir="$(cd "${script_dir}/.." && pwd)"
database="$1"
query="${2:-${repo_dir}/examples/ascl1_sclc_h3k27ac.bed}"
output="${3:-${repo_dir}/results/ascl1_sclc_enrichment.tsv}"
binary="${repo_dir}/target/release/peaksig"

if [[ ! -x "${binary}" ]]; then
  echo "Missing ${binary}; run: cargo build --release --locked" >&2
  exit 1
fi

mkdir -p "$(dirname "${output}")"
RAYON_NUM_THREADS="${RAYON_NUM_THREADS:-8}" "${binary}" "${database}" "${query}" > "${output}"
echo "Wrote ${output}"
