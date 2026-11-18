use std::env;

mod bedxp2;
mod search_unified;

use anyhow::Result;
use bedxp2::Bedxp2Reader;
use search_unified::{
    SearchWorkspace, build_query_data_from_bed, run_unified_search, unified_tsv_header,
};

fn main() -> Result<()> {
    let args: Vec<String> = env::args().collect();

    if args.len() == 2 && matches!(args[1].as_str(), "-h" | "--help") {
        println!("PeakSig genomic-region enrichment engine");
        println!();
        println!("Usage:");
        println!("  peaksig <database.bedxp2> <query.bed>");
        println!();
        println!("Writes a tab-separated enrichment table to standard output.");
        return Ok(());
    }
    if args.len() == 2 && matches!(args[1].as_str(), "-V" | "--version") {
        println!("peaksig {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }

    if args.len() != 3 {
        eprintln!("Usage:");
        eprintln!("  peaksig <database.bedxp2> <query.bed>");
        std::process::exit(1);
    }

    let db_path = &args[1];
    let query_bed = &args[2];

    let reader = Bedxp2Reader::open(db_path)?;
    let query = build_query_data_from_bed(&reader, query_bed)?;

    eprintln!(
        "[INFO] query intervals input={}, kept={}, unique bins={}",
        query.n_intervals_input, query.n_intervals_kept, query.total_unique_bins
    );

    let mut ws = SearchWorkspace::new(reader.n_tracks(), reader.n_chroms());
    let rows = run_unified_search(&reader, &query, &mut ws, 1)?;

    eprintln!("[INFO] touched tracks={}", rows.len());

    println!("{}", unified_tsv_header());

    for row in rows {
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{:.6}\t{:.6e}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}",
            row.track_id,
            row.track_name,
            row.shared_bins,
            row.query_bins_total,
            row.track_bins_total,
            row.query_peaks_total,
            row.track_peaks_total,
            row.local_query_peaks,
            row.local_track_peaks,
            row.exact_overlap_pairs,
            row.exact_overlap_query_peaks,
            row.exact_overlap_track_peaks,
            row.exact_overlap_bases_pairwise,
            row.local_union_bases,
            row.local_jaccard,
            row.local_query_peak_fraction,
            row.local_track_peak_fraction,
            row.global_query_peak_fraction,
            row.global_track_peak_fraction,
            row.global_overlap_bases,
            row.global_union_bases,
            row.global_jaccard,
            row.fisher_pvalue,
            row.neg_log10_fisher_pvalue,
            row.odds_ratio,
            row.giggle_score,
            row.refined_log2_ratio,
            row.refined_effect_score,
        );
    }

    Ok(())
}
