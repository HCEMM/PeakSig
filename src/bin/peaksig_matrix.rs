use std::env;

#[path = "../bedxp2.rs"]
mod bedxp2;
#[path = "../search_matrix.rs"]
mod search_matrix;

use anyhow::Result;
use bedxp2::Bedxp2Reader;
use search_matrix::{MatrixScoreMode, parse_query_peaks_from_bed, write_sparse_matrix};

fn main() -> Result<()> {
    let args: Vec<String> = env::args().collect();

    if args.len() == 2 && matches!(args[1].as_str(), "-h" | "--help") {
        println!("PeakSig sparse locus-by-track matrix generator");
        println!();
        println!("Usage:");
        println!(
            "  peaksig_matrix <db.bedxp2> <query.bed> <mode> <matrix.tsv> <rows.tsv> <cols.tsv>"
        );
        println!();
        println!("Modes: binary, jaccard, coverage, jaccard_x_coverage");
        return Ok(());
    }
    if args.len() == 2 && matches!(args[1].as_str(), "-V" | "--version") {
        println!("peaksig_matrix {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }

    if args.len() != 7 {
        eprintln!("Usage:");
        eprintln!(
            "  peaksig_matrix <db.bedxp2> <query.bed> <mode> <matrix.tsv> <rows.tsv> <cols.tsv>"
        );
        eprintln!("Modes: binary, jaccard, coverage, jaccard_x_coverage");
        std::process::exit(1);
    }

    let db_path = &args[1];
    let query_bed = &args[2];
    let mode = MatrixScoreMode::from_str(&args[3])?;
    let matrix_out = &args[4];
    let rows_out = &args[5];
    let cols_out = &args[6];

    let reader = Bedxp2Reader::open(db_path)?;
    let query = parse_query_peaks_from_bed(&reader, query_bed)?;

    eprintln!(
        "[INFO] query intervals input={}, kept={}",
        query.n_intervals_input, query.n_intervals_kept
    );

    write_sparse_matrix(&reader, &query, mode, matrix_out, rows_out, cols_out)?;

    eprintln!("[INFO] wrote {}", matrix_out);
    eprintln!("[INFO] wrote {}", rows_out);
    eprintln!("[INFO] wrote {}", cols_out);

    Ok(())
}
