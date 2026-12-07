use anyhow::{Context, Result};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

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

#[derive(Debug, Clone, Copy)]
pub enum MatrixOutputMode {
    Buffered,
    TempFiles,
}

impl MatrixOutputMode {
    pub fn from_str(value: &str) -> Result<Self> {
        match value {
            "buffered" => Ok(Self::Buffered),
            "temp-files" => Ok(Self::TempFiles),
            _ => anyhow::bail!(
                "Unknown matrix output mode {value:?}. Expected buffered or temp-files."
            ),
        }
    }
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

    w.flush()?;
    Ok(())
}

fn write_col_mapping(
    reader: &Bedxp2Reader,
    out_path: &str,
    candidate_flags: Option<&[AtomicBool]>,
) -> Result<()> {
    let file = File::create(out_path)
        .with_context(|| format!("Failed to create column mapping file: {}", out_path))?;
    let mut w = BufWriter::new(file);

    if candidate_flags.is_some() {
        writeln!(w, "col_id\ttrack_name\ttrack_bins_total\tis_candidate")?;
    } else {
        writeln!(w, "col_id\ttrack_name")?;
    }
    for (track_id, track) in reader.tracks.iter().enumerate() {
        if let Some(flags) = candidate_flags {
            let is_candidate = u8::from(flags[track_id].load(Ordering::Relaxed));
            writeln!(
                w,
                "{track_id}\t{}\t{}\t{is_candidate}",
                track.name, track.meta.n_bins_total
            )?;
        } else {
            writeln!(w, "{track_id}\t{}", track.name)?;
        }
    }

    w.flush()?;
    Ok(())
}

pub fn write_sparse_matrix(
    reader: &Bedxp2Reader,
    query: &QueryPeaksByChrom,
    mode: MatrixScoreMode,
    output_mode: MatrixOutputMode,
    matrix_out_path: &str,
    rows_out_path: &str,
    cols_out_path: &str,
    include_track_stats: bool,
) -> Result<()> {
    write_row_mapping(reader, query, rows_out_path)?;
    let candidate_flags = include_track_stats.then(|| {
        (0..reader.tracks.len())
            .map(|_| AtomicBool::new(false))
            .collect::<Vec<_>>()
    });
    let candidate_flags = candidate_flags.as_deref();
    if candidate_flags.is_none() {
        write_col_mapping(reader, cols_out_path, None)?;
    }

    let temp_dir = match output_mode {
        MatrixOutputMode::Buffered => None,
        MatrixOutputMode::TempFiles => Some(MatrixTempDir::new(Path::new(matrix_out_path))?),
    };
    let file = File::create(matrix_out_path)
        .with_context(|| format!("Failed to create sparse matrix file: {}", matrix_out_path))?;
    let mut w = BufWriter::new(file);

    writeln!(w, "row_id\tcol_id\tscore")?;

    // At most one entry per track per locus. A TSV entry takes up to 31 bytes
    // (two u32 IDs, a six-decimal score in [0, 1], and separators).
    let max_row_bytes = reader.tracks.len().max(1).saturating_mul(32);
    let batch_size = ((1024 * 1024) / max_row_bytes).clamp(1, 1024);
    let batches_per_window = (2 * rayon::current_num_threads()).clamp(4, 32);
    let window_size = batch_size * batches_per_window;

    for chrom_id in 0..reader.n_chroms() {
        let peaks = &query.peaks_by_chrom[chrom_id];
        if peaks.is_empty() {
            continue;
        }

        let idx = reader.get_chrom_index(chrom_id)?;

        match &temp_dir {
            None => write_buffered_batches(
                reader,
                &idx,
                peaks,
                mode,
                batch_size,
                window_size,
                candidate_flags,
                &mut w,
            )?,
            Some(dir) => {
                for window in peaks.chunks(window_size) {
                    window.par_chunks(batch_size).enumerate().try_for_each(
                        |(batch_id, batch)| -> Result<()> {
                            let mut batch_file =
                                BufWriter::new(File::create(dir.batch_path(batch_id))?);
                            write_matrix_batch(
                                reader,
                                &idx,
                                batch,
                                mode,
                                candidate_flags,
                                &mut batch_file,
                            )?;
                            batch_file.flush()?;
                            Ok(())
                        },
                    )?;
                    for batch_id in 0..window.len().div_ceil(batch_size) {
                        let path = dir.batch_path(batch_id);
                        {
                            let mut batch_file = File::open(&path)?;
                            io::copy(&mut batch_file, &mut w)?;
                        }
                        fs::remove_file(path)?;
                    }
                }
            }
        }
    }

    w.flush()?;
    if let Some(flags) = candidate_flags {
        write_col_mapping(reader, cols_out_path, Some(flags))?;
    }
    Ok(())
}

fn write_buffered_batches(
    reader: &Bedxp2Reader,
    idx: &ChromBinIndex<'_>,
    peaks: &[QueryPeak],
    mode: MatrixScoreMode,
    batch_size: usize,
    window_size: usize,
    candidate_flags: Option<&[AtomicBool]>,
    output: &mut BufWriter<File>,
) -> Result<()> {
    // The writer holds one window at most. A zero-capacity channel lets
    // Rayon produce the next window concurrently without queuing more data.
    std::thread::scope(|scope| {
        let (sender, receiver) = std::sync::mpsc::sync_channel::<Vec<Vec<u8>>>(0);
        let writer = scope.spawn(move || -> io::Result<()> {
            for batches in receiver {
                for batch in batches {
                    output.write_all(&batch)?;
                }
            }
            Ok(())
        });

        let compute_result = (|| -> Result<()> {
            for window in peaks.chunks(window_size) {
                let batches: Vec<Result<Vec<u8>>> = window
                    .par_chunks(batch_size)
                    .map(|batch| {
                        let mut bytes = Vec::new();
                        write_matrix_batch(reader, idx, batch, mode, candidate_flags, &mut bytes)?;
                        Ok(bytes)
                    })
                    .collect();
                let batches = batches.into_iter().collect::<Result<Vec<_>>>()?;
                sender.send(batches).context("Matrix writer stopped")?;
            }
            Ok(())
        })();
        drop(sender);
        writer
            .join()
            .map_err(|_| anyhow::anyhow!("Matrix writer panicked"))??;
        compute_result
    })
}

fn write_matrix_batch<W: Write>(
    reader: &Bedxp2Reader,
    idx: &ChromBinIndex<'_>,
    peaks: &[QueryPeak],
    mode: MatrixScoreMode,
    candidate_flags: Option<&[AtomicBool]>,
    output: &mut W,
) -> Result<()> {
    for &peak in peaks {
        write_peak_sparse_entries(reader, idx, peak, mode, candidate_flags, output)?;
    }
    Ok(())
}

struct MatrixTempDir(PathBuf);

impl MatrixTempDir {
    fn new(matrix_path: &Path) -> Result<Self> {
        let parent = matrix_path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        let timestamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos();
        let path = parent.join(format!(
            ".peaksig-matrix-{}-{timestamp}",
            std::process::id()
        ));
        fs::create_dir(&path).with_context(|| {
            format!(
                "Failed to create matrix scratch directory {}",
                path.display()
            )
        })?;
        Ok(Self(path))
    }

    fn batch_path(&self, batch_id: usize) -> PathBuf {
        self.0.join(format!("{batch_id}.tsv"))
    }
}

impl Drop for MatrixTempDir {
    fn drop(&mut self) {
        if let Err(error) = fs::remove_dir_all(&self.0) {
            eprintln!("[WARN] Could not clean up {}: {error}", self.0.display());
        }
    }
}

fn write_peak_sparse_entries<W: Write>(
    reader: &Bedxp2Reader,
    idx: &ChromBinIndex<'_>,
    peak: QueryPeak,
    mode: MatrixScoreMode,
    candidate_flags: Option<&[AtomicBool]>,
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
        // Enrichment reports any track sharing an indexed bin, including
        // tracks with no exact interval overlap. Preserve that distinction.
        if let Some(flags) = candidate_flags {
            let flag = &flags[track_id as usize];
            if !flag.load(Ordering::Relaxed) {
                flag.store(true, Ordering::Relaxed);
            }
        }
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
