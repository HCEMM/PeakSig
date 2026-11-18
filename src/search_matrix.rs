use anyhow::{Context, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

use crate::bedxp2::{Bedxp2Reader, ChromBinIndex, Interval};

#[derive(Debug, Clone, Copy)]
pub struct QueryPeak {
    pub query_idx: u32,
    pub chrom_id: u32,
    pub start: u32,
    pub end: u32,
}

#[derive(Debug, Clone, Copy)]
pub enum MatrixScoreMode {
    Binary,
    Jaccard,
    Coverage,
    JaccardCoverage,
}

impl MatrixScoreMode {
    pub fn from_str(s: &str) -> Result<Self> {
        match s.to_ascii_lowercase().as_str() {
            "binary" => Ok(Self::Binary),
            "jaccard" => Ok(Self::Jaccard),
            "coverage" => Ok(Self::Coverage),
            "jaccard_x_coverage" | "jaccard*coverage" | "jaccardcoverage" => {
                Ok(Self::JaccardCoverage)
            }
            _ => anyhow::bail!(
                "Unknown matrix score mode '{}'. Expected one of: binary, jaccard, coverage, jaccard_x_coverage",
                s
            ),
        }
    }
}

#[derive(Debug, Clone)]
pub struct QueryPeaksByChrom {
    pub peaks_by_chrom: Vec<Vec<QueryPeak>>,
    pub total_peaks: usize,
    pub n_intervals_input: u64,
    pub n_intervals_kept: u64,
}

pub fn parse_query_peaks_from_bed(
    reader: &Bedxp2Reader,
    bed_path: &str,
) -> Result<QueryPeaksByChrom> {
    let file =
        File::open(bed_path).with_context(|| format!("Failed to open query BED: {}", bed_path))?;
    let br = BufReader::new(file);

    let mut peaks_by_chrom: Vec<Vec<QueryPeak>> = vec![Vec::new(); reader.n_chroms()];
    let mut next_idx: u32 = 0;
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

        let peak = QueryPeak {
            query_idx: next_idx,
            chrom_id: chrom_id as u32,
            start: start as u32,
            end: end as u32,
        };

        peaks_by_chrom[chrom_id].push(peak);
        next_idx += 1;
        n_intervals_kept += 1;
    }

    for peaks in peaks_by_chrom.iter_mut() {
        peaks.sort_by_key(|p| (p.start, p.end));
    }

    Ok(QueryPeaksByChrom {
        peaks_by_chrom,
        total_peaks: next_idx as usize,
        n_intervals_input,
        n_intervals_kept,
    })
}

pub fn write_row_mapping(
    reader: &Bedxp2Reader,
    query: &QueryPeaksByChrom,
    out_path: &str,
) -> Result<()> {
    let file = File::create(out_path)
        .with_context(|| format!("Failed to create row mapping file: {}", out_path))?;
    let mut w = BufWriter::new(file);

    writeln!(w, "row_id\tname")?;

    for peaks in &query.peaks_by_chrom {
        for p in peaks {
            let chrom_name = reader.chrom_name(p.chrom_id as usize).unwrap_or("NA");
            writeln!(w, "{}\t{}:{}-{}", p.query_idx, chrom_name, p.start, p.end)?;
        }
    }

    Ok(())
}

pub fn write_col_mapping(reader: &Bedxp2Reader, out_path: &str) -> Result<()> {
    let file = File::create(out_path)
        .with_context(|| format!("Failed to create column mapping file: {}", out_path))?;
    let mut w = BufWriter::new(file);

    writeln!(w, "col_id\ttrack_name")?;
    for (track_id, track) in reader.tracks.iter().enumerate() {
        writeln!(w, "{}\t{}", track_id, track.name)?;
    }

    Ok(())
}

pub fn write_sparse_matrix(
    reader: &Bedxp2Reader,
    query: &QueryPeaksByChrom,
    mode: MatrixScoreMode,
    matrix_out_path: &str,
    rows_out_path: &str,
    cols_out_path: &str,
) -> Result<()> {
    write_row_mapping(reader, query, rows_out_path)?;
    write_col_mapping(reader, cols_out_path)?;

    let file = File::create(matrix_out_path)
        .with_context(|| format!("Failed to create sparse matrix file: {}", matrix_out_path))?;
    let mut w = BufWriter::new(file);

    writeln!(w, "row_id\tcol_id\tscore")?;

    for chrom_id in 0..reader.n_chroms() {
        let peaks = &query.peaks_by_chrom[chrom_id];
        if peaks.is_empty() {
            continue;
        }

        let idx = reader.get_chrom_index(chrom_id)?;

        for peak in peaks {
            write_peak_sparse_entries(reader, &idx, *peak, mode, &mut w)?;
        }
    }

    Ok(())
}

fn write_peak_sparse_entries<W: Write>(
    reader: &Bedxp2Reader,
    idx: &ChromBinIndex<'_>,
    peak: QueryPeak,
    mode: MatrixScoreMode,
    w: &mut W,
) -> Result<()> {
    let qbins = peak_to_bins(peak, reader.bin_size());

    // Step 1: binned candidate discovery
    let candidate_track_ids = collect_candidate_tracks(idx, &qbins);

    if candidate_track_ids.is_empty() {
        return Ok(());
    }

    // Step 2: exact scoring only on candidates
    for track_id in candidate_track_ids {
        let intervals = reader
            .get_track_exact_intervals_for_chrom(track_id as usize, peak.chrom_id as usize)?;
        if intervals.is_empty() {
            continue;
        }

        if let Some(score) = score_peak_against_track(peak, intervals, mode) {
            writeln!(w, "{}\t{}\t{:.6}", peak.query_idx, track_id, score)?;
        }
    }

    Ok(())
}

fn peak_to_bins(peak: QueryPeak, bin_size: u32) -> Vec<u32> {
    let b0 = peak.start / bin_size;
    let b1 = (peak.end - 1) / bin_size;
    (b0..=b1).collect()
}

fn collect_candidate_tracks(idx: &ChromBinIndex<'_>, qbins: &[u32]) -> Vec<u32> {
    let mut counts: HashMap<u32, u32> = HashMap::new();

    if qbins.len() < 64 {
        for &qb in qbins {
            if let Ok(pos) = idx.bin_keys.binary_search(&qb) {
                let start = idx.offsets[pos] as usize;
                let end = idx.offsets[pos + 1] as usize;
                for &tid in &idx.postings[start..end] {
                    *counts.entry(tid).or_insert(0) += 1;
                }
            }
        }
    } else {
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
                for &tid in &idx.postings[start..end] {
                    *counts.entry(tid).or_insert(0) += 1;
                }
                i += 1;
                j += 1;
            }
        }
    }

    let mut tids: Vec<u32> = counts.into_keys().collect();
    tids.sort_unstable();
    tids
}

fn score_peak_against_track(
    peak: QueryPeak,
    track_intervals: &[Interval],
    mode: MatrixScoreMode,
) -> Option<f64> {
    let qstart = peak.start;
    let qend = peak.end;
    let qlen = (qend - qstart) as f64;

    let mut best_score: Option<f64> = None;

    // binary-search-ish early narrowing by end > qstart
    let mut left = 0usize;
    let mut right = track_intervals.len();
    while left < right {
        let mid = (left + right) / 2;
        if track_intervals[mid].end <= qstart {
            left = mid + 1;
        } else {
            right = mid;
        }
    }

    let mut i = left;
    while i < track_intervals.len() {
        let iv = track_intervals[i];
        if iv.start >= qend {
            break;
        }

        let ov_start = qstart.max(iv.start);
        let ov_end = qend.min(iv.end);

        if ov_start < ov_end {
            let overlap = (ov_end - ov_start) as f64;
            let tlen = (iv.end - iv.start) as f64;

            let score = match mode {
                MatrixScoreMode::Binary => 1.0,
                MatrixScoreMode::Coverage => overlap / qlen,
                MatrixScoreMode::Jaccard => overlap / (qlen + tlen - overlap),
                MatrixScoreMode::JaccardCoverage => {
                    let j = overlap / (qlen + tlen - overlap);
                    let c = overlap / qlen;
                    j * c
                }
            };

            match best_score {
                Some(prev) if score > prev => best_score = Some(score),
                None => best_score = Some(score),
                _ => {}
            }

            if matches!(mode, MatrixScoreMode::Binary) {
                return Some(1.0);
            }
        }

        i += 1;
    }

    best_score
}
