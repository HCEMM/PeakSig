use std::env;

#[path = "../bedxp2.rs"]
mod bedxp2;
#[path = "../search_matrix.rs"]
mod search_matrix;

use anyhow::Result;
use bedxp2::Bedxp2Reader;
use search_matrix::{
    MatrixOutputMode, MatrixScoreMode, parse_query_peaks_from_bed, write_sparse_matrix,
};

const USAGE: &str = "peaksig_matrix <db.bedxp2> <query.bed> <mode> <matrix.tsv> <rows.tsv> <cols.tsv> [--include-track-stats]";

fn main() -> Result<()> {
    let args: Vec<String> = env::args().collect();

    if args.len() == 2 && matches!(args[1].as_str(), "-h" | "--help") {
        println!("PeakSig sparse locus-by-track matrix generator");
        println!();
        println!("Usage:");
        println!("  {USAGE}");
        println!();
        println!("Modes: binary, jaccard, coverage, jaccard_x_coverage");
        println!("PEAKSIG_MATRIX_OUTPUT_MODE: buffered (default) or temp-files");
        println!("RAYON_NUM_THREADS: number of parallel scoring workers");
        println!("--include-track-stats: add track_bins_total and is_candidate to cols.tsv");
        return Ok(());
    }
    if args.len() == 2 && matches!(args[1].as_str(), "-V" | "--version") {
        println!("peaksig_matrix {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }

    let include_track_stats = args
        .get(7)
        .is_some_and(|arg| arg == "--include-track-stats");
    if args.len() != 7 && !(args.len() == 8 && include_track_stats) {
        eprintln!("Usage:");
        eprintln!("  {USAGE}");
        eprintln!("Modes: binary, jaccard, coverage, jaccard_x_coverage");
        std::process::exit(1);
    }

    let db_path = &args[1];
    let query_bed = &args[2];
    let mode = MatrixScoreMode::from_str(&args[3])?;
    let output_mode = match env::var("PEAKSIG_MATRIX_OUTPUT_MODE") {
        Ok(value) if !value.is_empty() => MatrixOutputMode::from_str(&value)?,
        Ok(_) | Err(env::VarError::NotPresent) => MatrixOutputMode::Buffered,
        Err(error) => return Err(error.into()),
    };
    let matrix_out = &args[4];
    let rows_out = &args[5];
    let cols_out = &args[6];

    let reader = Bedxp2Reader::open(db_path)?;
    let query = parse_query_peaks_from_bed(&reader, query_bed)?;

    eprintln!(
        "[INFO] query intervals input={}, kept={}; output mode={output_mode:?}; Rayon threads={}",
        query.n_intervals_input,
        query.n_intervals_kept,
        rayon::current_num_threads()
    );

    write_sparse_matrix(
        &reader,
        &query,
        mode,
        output_mode,
        matrix_out,
        rows_out,
        cols_out,
        include_track_stats,
    )?;

    eprintln!("[INFO] wrote {}", matrix_out);
    eprintln!("[INFO] wrote {}", rows_out);
    eprintln!("[INFO] wrote {}", cols_out);

    Ok(())
}
