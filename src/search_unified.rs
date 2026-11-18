use anyhow::{Context, Result};
use rayon::prelude::*;
use statrs::distribution::{DiscreteCDF, Hypergeometric};
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader};

use crate::bedxp2::{Bedxp2Reader, ChromBinIndex, Interval};

#[derive(Debug, Clone, Copy)]
pub struct BinRun {
    pub start_bin: u32,
    pub end_bin: u32,
}

#[derive(Debug, Clone, Copy)]
pub struct Window {
    pub start: u32,
    pub end: u32,
}

#[derive(Debug, Clone)]
pub struct QueryData {
    pub intervals_by_chrom: Vec<Vec<Interval>>,
    pub bins_by_chrom: Vec<Vec<u32>>,
    pub merged_intervals_by_chrom: Vec<Vec<Interval>>,
    pub total_unique_bins: u64,
    pub n_intervals_input: u64,
    pub n_intervals_kept: u64,
    pub query_bases_union_global: u64,
}

#[derive(Debug)]
pub struct SearchWorkspace {
    pub counts: Vec<u32>,
    pub seen_stamp: Vec<u32>,
    pub current_stamp: u32,
    pub touched: Vec<u32>,
    pub matched_bins_by_track: Vec<Vec<Vec<u32>>>, // [track][chrom] -> matched bins
}

impl SearchWorkspace {
    pub fn new(n_tracks: usize, n_chroms: usize) -> Self {
        Self {
            counts: vec![0; n_tracks],
            seen_stamp: vec![0; n_tracks],
            current_stamp: 1,
            touched: Vec::with_capacity(4096),
            matched_bins_by_track: (0..n_tracks).map(|_| vec![Vec::new(); n_chroms]).collect(),
        }
    }

    pub fn begin_query(&mut self) {
        for &tid in &self.touched {
            let tidx = tid as usize;
            for chrom_bins in self.matched_bins_by_track[tidx].iter_mut() {
                chrom_bins.clear();
            }
        }

        self.touched.clear();
        self.current_stamp = self.current_stamp.wrapping_add(1);

        if self.current_stamp == 0 {
            self.seen_stamp.fill(0);
            self.current_stamp = 1;
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct ChromOverlapMetrics {
    pub local_query_peaks: u32,
    pub local_track_peaks: u32,
    pub exact_overlap_pairs: u32,
    pub exact_overlap_query_peaks: u32,
    pub exact_overlap_track_peaks: u32,
    pub exact_overlap_bases_pairwise: u64,
    pub local_query_bases_union: u64,
    pub local_track_bases_union: u64,
}

#[derive(Debug, Clone)]
pub struct UnifiedSearchRow {
    pub track_id: u32,
    pub track_name: String,

    pub shared_bins: u32,
    pub query_bins_total: u64,
    pub track_bins_total: u64,

    pub query_peaks_total: u64,
    pub track_peaks_total: u64,

    pub local_query_peaks: u32,
    pub local_track_peaks: u32,
    pub exact_overlap_pairs: u32,
    pub exact_overlap_query_peaks: u32,
    pub exact_overlap_track_peaks: u32,
    pub exact_overlap_bases_pairwise: u64,

    pub local_union_bases: u64,
    pub local_jaccard: f64,
    pub local_query_peak_fraction: f64,
    pub local_track_peak_fraction: f64,

    pub global_query_peak_fraction: f64,
    pub global_track_peak_fraction: f64,
    pub global_overlap_bases: u64,
    pub global_union_bases: u64,
    pub global_jaccard: f64,

    pub fisher_pvalue: f64,
    pub neg_log10_fisher_pvalue: f64,
    pub odds_ratio: f64,
    pub giggle_score: f64,

    pub refined_log2_ratio: f64,
    pub refined_effect_score: f64,
}

#[derive(Debug, Clone)]
struct RefineMetrics {
    local_query_peaks: u32,
    local_track_peaks: u32,
    exact_overlap_pairs: u32,
    exact_overlap_query_peaks: u32,
    exact_overlap_track_peaks: u32,
    exact_overlap_bases_pairwise: u64,
    local_union_bases: u64,
    local_jaccard: f64,
    local_query_peak_fraction: f64,
    local_track_peak_fraction: f64,
}

#[derive(Debug, Clone)]
struct GlobalMetrics {
    global_query_peak_fraction: f64,
    global_track_peak_fraction: f64,
    global_overlap_bases: u64,
    global_union_bases: u64,
    global_jaccard: f64,
}

fn log_add_exp(x: f64, y: f64) -> f64 {
    if x.is_infinite() && x.is_sign_negative() {
        return y;
    }
    if y.is_infinite() && y.is_sign_negative() {
        return x;
    }
    let m = x.max(y);
    m + ((x - m).exp() + (y - m).exp()).ln()
}

fn log_choose(n: u64, k: u64) -> f64 {
    use statrs::function::gamma::ln_gamma;
    if k > n {
        return f64::NEG_INFINITY;
    }
    ln_gamma((n + 1) as f64) - ln_gamma((k + 1) as f64) - ln_gamma((n - k + 1) as f64)
}

fn hypergeom_log_pmf(k: u64, n: u64, k_success: u64, draws: u64) -> f64 {
    // Hypergeometric:
    // population size = n
    // number of successes in population = k_success
    // number of draws = draws
    // observed successes = k
    if k > k_success || k > draws || draws > n {
        return f64::NEG_INFINITY;
    }
    let failures = n - k_success;
    let draws_fail = draws - k;
    if draws_fail > failures {
        return f64::NEG_INFINITY;
    }

    log_choose(k_success, k) + log_choose(failures, draws_fail) - log_choose(n, draws)
}

fn fisher_right_tail_log10(a: u64, b: u64, c: u64, d: u64) -> f64 {
    let n = a + b + c + d;
    let row1 = a + b;
    let col1 = a + c;

    if n == 0 || row1 == 0 || col1 == 0 {
        return 0.0; // -log10(1)=0
    }

    let max_k = row1.min(col1);

    let mut log_tail = f64::NEG_INFINITY;
    for k in a..=max_k {
        let lp = hypergeom_log_pmf(k, n, col1, row1);
        log_tail = log_add_exp(log_tail, lp);
    }

    // convert natural log p to -log10(p)
    -log_tail / std::f64::consts::LN_10
}

fn fisher_right_tail_pvalue_from_log10(a: u64, b: u64, c: u64, d: u64) -> (f64, f64) {
    let neg_log10_p = fisher_right_tail_log10(a, b, c, d);

    // raw p may underflow if truly tiny, but that's okay
    let p = 10f64.powf(-neg_log10_p);

    (p, neg_log10_p)
}

fn total_genome_bins(reader: &Bedxp2Reader) -> u64 {
    reader.chroms.iter().map(|c| c.meta.n_bins_chr as u64).sum()
}

fn fisher_right_tail(a: u64, b: u64, c: u64, d: u64) -> f64 {
    let n = a + b + c + d;
    let row1 = a + b;
    let col1 = a + c;

    if n == 0 || row1 == 0 || col1 == 0 {
        return 1.0;
    }

    let hg = match Hypergeometric::new(n, col1, row1) {
        Ok(x) => x,
        Err(_) => return 1.0,
    };

    let p = if a == 0 { 1.0 } else { 1.0 - hg.cdf(a - 1) };

    p.max(0.0).min(1.0)
}

fn compute_odds_ratio(a: u64, b: u64, c: u64, d: u64) -> f64 {
    let a = a as f64;
    let b = b as f64;
    let c = c as f64;
    let d = d as f64;

    if b == 0.0 || c == 0.0 {
        if a == 0.0 || d == 0.0 {
            return f64::NAN;
        }
        return f64::INFINITY;
    }

    (a * d) / (b * c)
}

fn compute_odds_ratio_pseudocount(a: u64, b: u64, c: u64, d: u64) -> f64 {
    let a = a as f64 + 0.5;
    let b = b as f64 + 0.5;
    let c = c as f64 + 0.5;
    let d = d as f64 + 0.5;
    (a * d) / (b * c)
}

fn compute_giggle_score(pvalue: f64, odds_ratio: f64) -> f64 {
    let p = if pvalue <= 0.0 { 1e-300 } else { pvalue };

    if !odds_ratio.is_finite() || odds_ratio <= 0.0 {
        return f64::NAN;
    }

    -p.log10() * odds_ratio.log2()
}

fn compute_refined_log2_ratio(query_frac: f64, track_frac: f64) -> f64 {
    let eps = 1e-9;
    ((track_frac + eps) / (query_frac + eps)).log2()
}

fn compute_giggle_score_from_log10(neg_log10_pvalue: f64, odds_ratio: f64) -> f64 {
    if !odds_ratio.is_finite() || odds_ratio <= 0.0 {
        return f64::NAN;
    }
    neg_log10_pvalue * odds_ratio.log2()
}

pub fn build_query_data_from_bed(reader: &Bedxp2Reader, bed_path: &str) -> Result<QueryData> {
    let file =
        File::open(bed_path).with_context(|| format!("Failed to open query BED: {}", bed_path))?;
    let br = BufReader::new(file);

    let mut intervals_by_chrom: Vec<Vec<Interval>> = vec![Vec::new(); reader.n_chroms()];
    let mut bins_by_chrom: Vec<Vec<u32>> = vec![Vec::new(); reader.n_chroms()];

    let mut n_intervals_input = 0u64;
    let mut n_intervals_kept = 0u64;

    for line_res in br.lines() {
        let line = line_res?;
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track")
            || line.starts_with("browser")
        {
            continue;
        }

        let mut parts = line.split('\t');
        let chrom = match parts.next() {
            Some(x) => x,
            None => continue,
        };
        let start_s = match parts.next() {
            Some(x) => x,
            None => continue,
        };
        let end_s = match parts.next() {
            Some(x) => x,
            None => continue,
        };

        let mut start: i64 = match start_s.parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let mut end: i64 = match end_s.parse() {
            Ok(v) => v,
            Err(_) => continue,
        };

        n_intervals_input += 1;

        let chrom_id = match reader.chrom_id(chrom) {
            Some(id) => id,
            None => continue,
        };

        let chrom_len = reader.chroms[chrom_id].meta.chrom_len as i64;

        if end <= 0 || start >= chrom_len {
            continue;
        }

        if start < 0 {
            start = 0;
        }
        if end > chrom_len {
            end = chrom_len;
        }

        if end <= start {
            continue;
        }

        n_intervals_kept += 1;

        let start_u = start as u32;
        let end_u = end as u32;

        intervals_by_chrom[chrom_id].push(Interval {
            start: start_u,
            end: end_u,
        });

        let b0 = (start_u as u64 / reader.bin_size() as u64) as u32;
        let b1 = ((end_u as u64 - 1) / reader.bin_size() as u64) as u32;
        for b in b0..=b1 {
            bins_by_chrom[chrom_id].push(b);
        }
    }

    for ivs in intervals_by_chrom.iter_mut() {
        ivs.sort_by_key(|iv| (iv.start, iv.end));
    }

    let mut total_unique_bins = 0u64;
    for bins in bins_by_chrom.iter_mut() {
        bins.sort_unstable();
        bins.dedup();
        total_unique_bins += bins.len() as u64;
    }

    let mut merged_intervals_by_chrom = Vec::with_capacity(reader.n_chroms());
    let mut query_bases_union_global = 0u64;
    for ivs in &intervals_by_chrom {
        let merged = merge_intervals(ivs);
        query_bases_union_global += intervals_union_bases_from_merged(&merged);
        merged_intervals_by_chrom.push(merged);
    }

    Ok(QueryData {
        intervals_by_chrom,
        bins_by_chrom,
        merged_intervals_by_chrom,
        total_unique_bins,
        n_intervals_input,
        n_intervals_kept,
        query_bases_union_global,
    })
}

pub fn run_unified_search(
    reader: &Bedxp2Reader,
    query: &QueryData,
    ws: &mut SearchWorkspace,
    pad_bins: u32,
) -> Result<Vec<UnifiedSearchRow>> {
    ws.begin_query();

    for (chrom_id, qbins) in query.bins_by_chrom.iter().enumerate() {
        if qbins.is_empty() {
            continue;
        }

        let idx = reader.get_chrom_index(chrom_id)?;
        accumulate_chrom_hits_with_bins(chrom_id, &idx, qbins, ws);
    }

    let touched: Vec<u32> = ws.touched.clone();
    let genome_bins_total = total_genome_bins(reader);

    let mut rows: Vec<UnifiedSearchRow> = touched
        .par_iter()
        .map(|&track_id_u32| -> Result<UnifiedSearchRow> {
            let track_id = track_id_u32 as usize;
            let track = &reader.tracks[track_id];

            let local = refine_track_from_matched_bins(
                reader,
                query,
                &ws.matched_bins_by_track[track_id],
                track_id_u32,
                pad_bins,
            )?;

            let global = compute_global_metrics(reader, query, track_id_u32)?;

            let a = ws.counts[track_id] as u64;
            let b = query.total_unique_bins.saturating_sub(a);
            let c = track.meta.n_bins_total.saturating_sub(a);
            let d = genome_bins_total.saturating_sub(a + b + c);

            let neg_log10_fisher_pvalue = fisher_right_tail_log10(a, b, c, d);
            let fisher_pvalue = if neg_log10_fisher_pvalue > 300.0 {
                0.0
            } else {
                10f64.powf(-neg_log10_fisher_pvalue)
            };

            let odds_ratio = compute_odds_ratio(a, b, c, d);
            let odds_ratio_for_score = if !odds_ratio.is_finite() || odds_ratio <= 0.0 {
                compute_odds_ratio_pseudocount(a, b, c, d)
            } else {
                odds_ratio
            };

            let neg_log10_fisher_pvalue = neg_log10_fisher_pvalue;
            let giggle_score = neg_log10_fisher_pvalue * odds_ratio_for_score.log2();

            let refined_log2_ratio = compute_refined_log2_ratio(
                global.global_query_peak_fraction,
                global.global_track_peak_fraction,
            );

            let refined_effect_score = neg_log10_fisher_pvalue * refined_log2_ratio;

            Ok(UnifiedSearchRow {
                track_id: track_id_u32,
                track_name: track.name.clone(),

                shared_bins: ws.counts[track_id],
                query_bins_total: query.total_unique_bins,
                track_bins_total: track.meta.n_bins_total,

                query_peaks_total: query.n_intervals_kept,
                track_peaks_total: track.meta.n_intervals_kept,

                local_query_peaks: local.local_query_peaks,
                local_track_peaks: local.local_track_peaks,
                exact_overlap_pairs: local.exact_overlap_pairs,
                exact_overlap_query_peaks: local.exact_overlap_query_peaks,
                exact_overlap_track_peaks: local.exact_overlap_track_peaks,
                exact_overlap_bases_pairwise: local.exact_overlap_bases_pairwise,

                local_union_bases: local.local_union_bases,
                local_jaccard: local.local_jaccard,
                local_query_peak_fraction: local.local_query_peak_fraction,
                local_track_peak_fraction: local.local_track_peak_fraction,

                global_query_peak_fraction: global.global_query_peak_fraction,
                global_track_peak_fraction: global.global_track_peak_fraction,
                global_overlap_bases: global.global_overlap_bases,
                global_union_bases: global.global_union_bases,
                global_jaccard: global.global_jaccard,

                fisher_pvalue,
                neg_log10_fisher_pvalue,
                odds_ratio,
                giggle_score,

                refined_log2_ratio,
                refined_effect_score,
            })
        })
        .collect::<Result<Vec<_>>>()?;

    rows.sort_by(|a, b| {
        b.giggle_score
            .partial_cmp(&a.giggle_score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| b.shared_bins.cmp(&a.shared_bins))
            .then_with(|| a.track_name.cmp(&b.track_name))
    });

    Ok(rows)
}

fn accumulate_chrom_hits_with_bins(
    chrom_id: usize,
    idx: &ChromBinIndex<'_>,
    qbins: &[u32],
    ws: &mut SearchWorkspace,
) {
    if qbins.len() < 64 {
        accumulate_binary_search_with_bins(chrom_id, idx, qbins, ws);
    } else {
        accumulate_merge_with_bins(chrom_id, idx, qbins, ws);
    }
}

fn accumulate_binary_search_with_bins(
    chrom_id: usize,
    idx: &ChromBinIndex<'_>,
    qbins: &[u32],
    ws: &mut SearchWorkspace,
) {
    for &qb in qbins {
        if let Ok(pos) = idx.bin_keys.binary_search(&qb) {
            let start = idx.offsets[pos] as usize;
            let end = idx.offsets[pos + 1] as usize;

            for &tid_u32 in &idx.postings[start..end] {
                let tid = tid_u32 as usize;

                if ws.seen_stamp[tid] != ws.current_stamp {
                    ws.seen_stamp[tid] = ws.current_stamp;
                    ws.counts[tid] = 1;
                    ws.touched.push(tid_u32);
                } else {
                    ws.counts[tid] += 1;
                }

                ws.matched_bins_by_track[tid][chrom_id].push(qb);
            }
        }
    }
}

fn accumulate_merge_with_bins(
    chrom_id: usize,
    idx: &ChromBinIndex<'_>,
    qbins: &[u32],
    ws: &mut SearchWorkspace,
) {
    let mut i = 0usize;
    let mut j = 0usize;

    while i < qbins.len() && j < idx.bin_keys.len() {
        let qb = qbins[i];
        let db = idx.bin_keys[j];

        if qb < db {
            i += 1;
        } else if qb > db {
            j += 1;
        } else {
            let start = idx.offsets[j] as usize;
            let end = idx.offsets[j + 1] as usize;

            for &tid_u32 in &idx.postings[start..end] {
                let tid = tid_u32 as usize;

                if ws.seen_stamp[tid] != ws.current_stamp {
                    ws.seen_stamp[tid] = ws.current_stamp;
                    ws.counts[tid] = 1;
                    ws.touched.push(tid_u32);
                } else {
                    ws.counts[tid] += 1;
                }

                ws.matched_bins_by_track[tid][chrom_id].push(qb);
            }

            i += 1;
            j += 1;
        }
    }
}

fn merge_bins_to_runs(bins: &[u32], pad_bins: u32, max_bin_exclusive: u32) -> Vec<BinRun> {
    if bins.is_empty() {
        return Vec::new();
    }

    let mut uniq = bins.to_vec();
    uniq.sort_unstable();
    uniq.dedup();

    let mut runs = Vec::new();
    let mut run_start = uniq[0];
    let mut run_end = uniq[0];

    for &b in uniq.iter().skip(1) {
        if b == run_end + 1 {
            run_end = b;
        } else {
            let start_bin = run_start.saturating_sub(pad_bins);
            let end_bin = run_end
                .saturating_add(pad_bins)
                .min(max_bin_exclusive.saturating_sub(1));
            runs.push(BinRun { start_bin, end_bin });

            run_start = b;
            run_end = b;
        }
    }

    let start_bin = run_start.saturating_sub(pad_bins);
    let end_bin = run_end
        .saturating_add(pad_bins)
        .min(max_bin_exclusive.saturating_sub(1));
    runs.push(BinRun { start_bin, end_bin });

    runs
}

fn runs_to_windows(runs: &[BinRun], bin_size: u32, chrom_len: u32) -> Vec<Window> {
    let mut windows = Vec::with_capacity(runs.len());

    for run in runs {
        let start = run.start_bin.saturating_mul(bin_size);
        let mut end = run.end_bin.saturating_add(1).saturating_mul(bin_size);

        if end > chrom_len {
            end = chrom_len;
        }

        if start < end {
            windows.push(Window { start, end });
        }
    }

    windows
}

fn filter_intervals_to_windows_into(
    intervals: &[Interval],
    windows: &[Window],
    out: &mut Vec<Interval>,
) {
    out.clear();

    if intervals.is_empty() || windows.is_empty() {
        return;
    }

    let mut i = 0usize;
    let mut j = 0usize;

    while i < intervals.len() && j < windows.len() {
        let iv = intervals[i];
        let w = windows[j];

        if iv.end <= w.start {
            i += 1;
        } else if w.end <= iv.start {
            j += 1;
        } else {
            out.push(iv);
            i += 1;
        }
    }
}

fn merge_intervals(intervals: &[Interval]) -> Vec<Interval> {
    if intervals.is_empty() {
        return Vec::new();
    }

    let mut merged = Vec::with_capacity(intervals.len());
    let mut cur = intervals[0];

    for &iv in intervals.iter().skip(1) {
        if iv.start <= cur.end {
            if iv.end > cur.end {
                cur.end = iv.end;
            }
        } else {
            merged.push(cur);
            cur = iv;
        }
    }

    merged.push(cur);
    merged
}

fn intervals_union_bases_from_merged(intervals: &[Interval]) -> u64 {
    intervals.iter().map(|iv| (iv.end - iv.start) as u64).sum()
}

fn overlap_bases_between_merged(a: &[Interval], b: &[Interval]) -> u64 {
    let mut i = 0usize;
    let mut j = 0usize;
    let mut total = 0u64;

    while i < a.len() && j < b.len() {
        let x = a[i];
        let y = b[j];

        let ov_start = x.start.max(y.start);
        let ov_end = x.end.min(y.end);
        if ov_start < ov_end {
            total += (ov_end - ov_start) as u64;
        }

        if x.end <= y.end {
            i += 1;
        } else {
            j += 1;
        }
    }

    total
}

fn exact_overlap_peak_metrics(
    query_intervals: &[Interval],
    track_intervals: &[Interval],
) -> (u32, u32, u32, u64) {
    if query_intervals.is_empty() || track_intervals.is_empty() {
        return (0, 0, 0, 0);
    }

    let mut exact_overlap_pairs = 0u32;
    let mut exact_overlap_bases_pairwise = 0u64;

    let mut query_hit_indices: HashSet<usize> = HashSet::new();
    let mut track_hit_indices: HashSet<usize> = HashSet::new();

    let mut ti_start = 0usize;

    for (qi, q) in query_intervals.iter().enumerate() {
        while ti_start < track_intervals.len() && track_intervals[ti_start].end <= q.start {
            ti_start += 1;
        }

        let mut ti = ti_start;
        while ti < track_intervals.len() {
            let t = track_intervals[ti];
            if t.start >= q.end {
                break;
            }

            let ov_start = q.start.max(t.start);
            let ov_end = q.end.min(t.end);
            if ov_start < ov_end {
                exact_overlap_pairs += 1;
                exact_overlap_bases_pairwise += (ov_end - ov_start) as u64;
                query_hit_indices.insert(qi);
                track_hit_indices.insert(ti);
            }

            ti += 1;
        }
    }

    (
        query_hit_indices.len() as u32,
        track_hit_indices.len() as u32,
        exact_overlap_pairs,
        exact_overlap_bases_pairwise,
    )
}

fn exact_overlap_metrics_local(
    query_intervals: &[Interval],
    track_intervals: &[Interval],
) -> ChromOverlapMetrics {
    let local_query_peaks = query_intervals.len() as u32;
    let local_track_peaks = track_intervals.len() as u32;

    let query_merged = merge_intervals(query_intervals);
    let track_merged = merge_intervals(track_intervals);

    let local_query_bases_union = intervals_union_bases_from_merged(&query_merged);
    let local_track_bases_union = intervals_union_bases_from_merged(&track_merged);

    let (
        exact_overlap_query_peaks,
        exact_overlap_track_peaks,
        exact_overlap_pairs,
        exact_overlap_bases_pairwise,
    ) = exact_overlap_peak_metrics(query_intervals, track_intervals);

    ChromOverlapMetrics {
        local_query_peaks,
        local_track_peaks,
        exact_overlap_pairs,
        exact_overlap_query_peaks,
        exact_overlap_track_peaks,
        exact_overlap_bases_pairwise,
        local_query_bases_union,
        local_track_bases_union,
    }
}

fn refine_track_from_matched_bins(
    reader: &Bedxp2Reader,
    query: &QueryData,
    matched_bins_by_chrom: &[Vec<u32>],
    track_id: u32,
    pad_bins: u32,
) -> Result<RefineMetrics> {
    let tidx = track_id as usize;

    let mut total = ChromOverlapMetrics::default();
    let mut qbuf: Vec<Interval> = Vec::new();
    let mut tbuf: Vec<Interval> = Vec::new();

    for chrom_id in 0..reader.n_chroms() {
        let matched_bins = &matched_bins_by_chrom[chrom_id];
        if matched_bins.is_empty() {
            continue;
        }

        let chrom_len = reader.chroms[chrom_id].meta.chrom_len as u32;
        let max_bin_exclusive = reader.chroms[chrom_id].meta.n_bins_chr as u32;

        let runs = merge_bins_to_runs(matched_bins, pad_bins, max_bin_exclusive);
        let windows = runs_to_windows(&runs, reader.bin_size(), chrom_len);
        if windows.is_empty() {
            continue;
        }

        filter_intervals_to_windows_into(&query.intervals_by_chrom[chrom_id], &windows, &mut qbuf);
        if qbuf.is_empty() {
            continue;
        }

        let track_intervals = reader.get_track_exact_intervals_for_chrom(tidx, chrom_id)?;
        if track_intervals.is_empty() {
            continue;
        }

        filter_intervals_to_windows_into(track_intervals, &windows, &mut tbuf);
        if tbuf.is_empty() {
            continue;
        }

        let m = exact_overlap_metrics_local(&qbuf, &tbuf);

        total.local_query_peaks += m.local_query_peaks;
        total.local_track_peaks += m.local_track_peaks;
        total.exact_overlap_pairs += m.exact_overlap_pairs;
        total.exact_overlap_query_peaks += m.exact_overlap_query_peaks;
        total.exact_overlap_track_peaks += m.exact_overlap_track_peaks;
        total.exact_overlap_bases_pairwise += m.exact_overlap_bases_pairwise;
        total.local_query_bases_union += m.local_query_bases_union;
        total.local_track_bases_union += m.local_track_bases_union;
    }

    let local_union_bases = total
        .local_query_bases_union
        .saturating_add(total.local_track_bases_union)
        .saturating_sub(total.exact_overlap_bases_pairwise);

    let local_jaccard = if local_union_bases > 0 {
        total.exact_overlap_bases_pairwise as f64 / local_union_bases as f64
    } else {
        0.0
    };

    let local_query_peak_fraction = if total.local_query_peaks > 0 {
        total.exact_overlap_query_peaks as f64 / total.local_query_peaks as f64
    } else {
        0.0
    };

    let local_track_peak_fraction = if total.local_track_peaks > 0 {
        total.exact_overlap_track_peaks as f64 / total.local_track_peaks as f64
    } else {
        0.0
    };

    Ok(RefineMetrics {
        local_query_peaks: total.local_query_peaks,
        local_track_peaks: total.local_track_peaks,
        exact_overlap_pairs: total.exact_overlap_pairs,
        exact_overlap_query_peaks: total.exact_overlap_query_peaks,
        exact_overlap_track_peaks: total.exact_overlap_track_peaks,
        exact_overlap_bases_pairwise: total.exact_overlap_bases_pairwise,
        local_union_bases,
        local_jaccard,
        local_query_peak_fraction,
        local_track_peak_fraction,
    })
}

fn compute_global_metrics(
    reader: &Bedxp2Reader,
    query: &QueryData,
    track_id: u32,
) -> Result<GlobalMetrics> {
    let tidx = track_id as usize;

    let mut exact_overlap_query_peaks_global = 0u64;
    let mut exact_overlap_track_peaks_global = 0u64;
    let mut global_track_bases_union = 0u64;
    let mut global_overlap_bases = 0u64;

    for chrom_id in 0..reader.n_chroms() {
        let qivs = &query.intervals_by_chrom[chrom_id];
        let qmerged = &query.merged_intervals_by_chrom[chrom_id];
        let tivs = reader.get_track_exact_intervals_for_chrom(tidx, chrom_id)?;

        if tivs.is_empty() {
            continue;
        }

        let tmerged = merge_intervals(tivs);
        global_track_bases_union += intervals_union_bases_from_merged(&tmerged);

        if !qmerged.is_empty() {
            global_overlap_bases += overlap_bases_between_merged(qmerged, &tmerged);
        }

        if !qivs.is_empty() {
            let (q_hits, t_hits, _pairs, _pairwise_bases) = exact_overlap_peak_metrics(qivs, tivs);
            exact_overlap_query_peaks_global += q_hits as u64;
            exact_overlap_track_peaks_global += t_hits as u64;
        }
    }

    let query_peaks_total = query.n_intervals_kept.max(1);
    let track_peaks_total = reader.tracks[tidx].meta.n_intervals_kept.max(1);

    let global_union_bases = query
        .query_bases_union_global
        .saturating_add(global_track_bases_union)
        .saturating_sub(global_overlap_bases);

    let global_jaccard = if global_union_bases > 0 {
        global_overlap_bases as f64 / global_union_bases as f64
    } else {
        0.0
    };

    Ok(GlobalMetrics {
        global_query_peak_fraction: exact_overlap_query_peaks_global as f64
            / query_peaks_total as f64,
        global_track_peak_fraction: exact_overlap_track_peaks_global as f64
            / track_peaks_total as f64,
        global_overlap_bases,
        global_union_bases,
        global_jaccard,
    })
}

pub fn unified_tsv_header() -> &'static str {
    "track_id\ttrack_name\tshared_bins\tquery_bins_total\ttrack_bins_total\tquery_peaks_total\ttrack_peaks_total\tlocal_query_peaks\tlocal_track_peaks\texact_overlap_pairs\texact_overlap_query_peaks\texact_overlap_track_peaks\texact_overlap_bases_pairwise\tlocal_union_bases\tlocal_jaccard\tlocal_query_peak_fraction\tlocal_track_peak_fraction\tglobal_query_peak_fraction\tglobal_track_peak_fraction\tglobal_overlap_bases\tglobal_union_bases\tglobal_jaccard\tfisher_pvalue\tneg_log10_fisher_pvalue\todds_ratio\tgiggle_score\trefined_odds_ratio\tgiggle_score_refined"
}
