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

# Exercise several batches and both chromosomes while preserving input row IDs.
awk 'BEGIN {
  for (i = 0; i < 5000; i++) {
    printf "chr2\t%d\t1100\n", 1050 + i % 20
    printf "chr1\t%d\t%d\n", 175 + i % 10, 225 + i % 10
  }
}' > "${tmp_dir}/batch_query.bed"

for score in binary jaccard coverage jaccard_x_coverage; do
  RAYON_NUM_THREADS=1 PEAKSIG_MATRIX_OUTPUT_MODE=buffered "${repo_dir}/target/release/peaksig_matrix" \
    "${tmp_dir}/fixture.bedxp2" "${tmp_dir}/batch_query.bed" "$score" \
    "${tmp_dir}/baseline_matrix.tsv" "${tmp_dir}/baseline_rows.tsv" "${tmp_dir}/baseline_cols.tsv" 2>/dev/null
  [[ "$(wc -l < "${tmp_dir}/baseline_matrix.tsv")" -eq 15001 ]]
  for output_mode in buffered temp-files; do
    RAYON_NUM_THREADS=8 PEAKSIG_MATRIX_OUTPUT_MODE="$output_mode" "${repo_dir}/target/release/peaksig_matrix" \
      "${tmp_dir}/fixture.bedxp2" "${tmp_dir}/batch_query.bed" "$score" \
      "${tmp_dir}/matrix.tsv" "${tmp_dir}/rows.tsv" "${tmp_dir}/cols.tsv" 2>/dev/null
    for file in matrix rows cols; do
      cmp "${tmp_dir}/baseline_${file}.tsv" "${tmp_dir}/${file}.tsv"
    done
  done
done

# A bin hit can qualify a track even when its exact intervals miss the query.
for query_start in 120 520; do
  printf 'chr1\t%d\t%d\n' "$query_start" "$((query_start + 5))" > "${tmp_dir}/candidate_query.bed"
  "${repo_dir}/target/release/peaksig" \
    "${tmp_dir}/fixture.bedxp2" "${tmp_dir}/candidate_query.bed" \
    > "${tmp_dir}/candidate_enrichment.tsv" 2>/dev/null
  for output_mode in buffered temp-files; do
    RAYON_NUM_THREADS=8 PEAKSIG_MATRIX_OUTPUT_MODE="$output_mode" "${repo_dir}/target/release/peaksig_matrix" \
      "${tmp_dir}/fixture.bedxp2" "${tmp_dir}/candidate_query.bed" binary \
      "${tmp_dir}/matrix.tsv" "${tmp_dir}/rows.tsv" "${tmp_dir}/cols.tsv" --include-track-stats 2>/dev/null
    [[ "$(wc -l < "${tmp_dir}/matrix.tsv")" -eq 2 ]]
    cmp <(awk 'NR > 1 {print $1, $2, $5}' "${tmp_dir}/candidate_enrichment.tsv" | sort) \
        <(awk 'NR > 1 && $4 == 1 {print $1, $2, $3}' "${tmp_dir}/cols.tsv" | sort)
    if [[ "$query_start" -eq 520 ]]; then
      [[ "$(awk 'NR > 1 && $4 == 0 {n++} END {print n+0}' "${tmp_dir}/cols.tsv")" -eq 1 ]]
    fi
  done
done

if PEAKSIG_MATRIX_OUTPUT_MODE=temp-files "${repo_dir}/target/release/peaksig_matrix" \
  "${tmp_dir}/fixture.bedxp2" "${tmp_dir}/query.bed" binary \
  "${tmp_dir}" "${tmp_dir}/rows.tsv" "${tmp_dir}/cols.tsv" 2>/dev/null; then
  echo "Expected writing the matrix to a directory to fail" >&2
  exit 1
fi
[[ -z "$(find "${tmp_dir}" -name '.peaksig-matrix-*' -print)" ]]

echo "PeakSig smoke test passed."
