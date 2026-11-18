# Enrichment output columns

`peaksig` writes a tab-separated table with one row per overlapping reference track.

## Identity and scale

| Column | Meaning |
|---|---|
| `track_id` | Zero-based index of the reference track in the BEDXP2 database. |
| `track_name` | Track label stored in the database. |
| `shared_bins` | Genome bins occupied by both query and track. |
| `query_bins_total` | Unique bins occupied by the query. |
| `track_bins_total` | Unique bins occupied by the track. |
| `query_peaks_total` | Valid query intervals retained. |
| `track_peaks_total` | Valid reference intervals retained for the track. |

## Exact overlap counts

| Column | Meaning |
|---|---|
| `local_query_peaks` | Query intervals in the local candidate region. |
| `local_track_peaks` | Track intervals in the local candidate region. |
| `exact_overlap_pairs` | Number of overlapping query–track interval pairs. |
| `exact_overlap_query_peaks` | Distinct query intervals with at least one exact overlap. |
| `exact_overlap_track_peaks` | Distinct track intervals with at least one exact overlap. |
| `exact_overlap_bases_pairwise` | Sum of pairwise overlap lengths; overlapping pairs can count a base more than once. |
| `local_union_bases` | Local base-pair union used for similarity calculation. |

## Similarity and coverage

| Column | Meaning |
|---|---|
| `local_jaccard` | Local intersection-over-union similarity. |
| `local_query_peak_fraction` | Fraction of local query peaks overlapping the track. |
| `local_track_peak_fraction` | Fraction of local track peaks overlapping the query. |
| `global_query_peak_fraction` | Fraction of all query peaks overlapping the track. |
| `global_track_peak_fraction` | Fraction of all track peaks overlapping the query. |
| `global_overlap_bases` | Global covered-base intersection. |
| `global_union_bases` | Global covered-base union. |
| `global_jaccard` | Global covered-base Jaccard similarity. |

## Statistical and ranking fields

| Column | Meaning |
|---|---|
| `fisher_pvalue` | Right-tailed bin-based enrichment p-value. |
| `neg_log10_fisher_pvalue` | `-log10(fisher_pvalue)`. |
| `odds_ratio` | Odds ratio from the bin-level contingency table. |
| `giggle_score` | GIGGLE-style effect/significance ranking score. |
| `refined_odds_ratio` | Refined exact-overlap effect field emitted by the engine. |
| `giggle_score_refined` | Refined exact-overlap ranking field emitted by the engine. |

The last two historical column labels are retained for compatibility; the current engine implementation prints its refined log2-ratio and refined effect score in those positions. Treat them as versioned ranking fields, not as interchangeable with the bin-level odds ratio.

PeakSig does not apply multiple-testing correction in the Rust command. Apply Benjamini–Hochberg or another justified correction to the tested track family downstream.
