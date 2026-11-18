#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_dir="$(cd "${script_dir}/.." && pwd)"
tmp_dir="$(mktemp -d)"
trap 'rm -rf "${tmp_dir}"' EXIT

cat > "${tmp_dir}/chrom.sizes" <<'EOF'
chr1	10000
chr2	10000
EOF

cat > "${tmp_dir}/track_a.bed" <<'EOF'
chr1	100	200
chr1	500	700
EOF

cat > "${tmp_dir}/track_b.bed" <<'EOF'
chr1	150	250
chr2	1000	1200
EOF

cat > "${tmp_dir}/query.bed" <<'EOF'
chr1	175	225
chr2	1050	1100
EOF

python3 "${repo_dir}/scripts/build_bedxp2.py" \
  --beds "${tmp_dir}/track_a.bed" "${tmp_dir}/track_b.bed" \
  --chromsizes "${tmp_dir}/chrom.sizes" \
  --bin-size 100 \
  --threads 2 \
  --out "${tmp_dir}/fixture.bedxp2" >/dev/null

"${repo_dir}/target/release/bedxp2_inspect" "${tmp_dir}/fixture.bedxp2" >/dev/null
"${repo_dir}/target/release/peaksig" \
  "${tmp_dir}/fixture.bedxp2" "${tmp_dir}/query.bed" \
  > "${tmp_dir}/enrichment.tsv"
"${repo_dir}/target/release/peaksig_matrix" \
  "${tmp_dir}/fixture.bedxp2" "${tmp_dir}/query.bed" binary \
  "${tmp_dir}/matrix.tsv" "${tmp_dir}/rows.tsv" "${tmp_dir}/cols.tsv"

[[ "$(wc -l < "${tmp_dir}/enrichment.tsv")" -eq 3 ]]
[[ "$(wc -l < "${tmp_dir}/rows.tsv")" -eq 3 ]]
[[ "$(wc -l < "${tmp_dir}/cols.tsv")" -eq 3 ]]
grep -q $'^row_id\tcol_id\tscore$' "${tmp_dir}/matrix.tsv"

echo "PeakSig smoke test passed."
