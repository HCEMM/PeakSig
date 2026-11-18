# Reproducibility and limitations

## Record for every run

- PeakSig version or Git commit;
- database identifier and SHA-256 checksum;
- database assembly, bin size, and build manifest;
- query-file checksum and validation summary;
- command line and `RAYON_NUM_THREADS` value;
- metadata/annotation versions;
- downstream filters and multiple-testing method.

## Interpretation limits

- Query and database coordinates must use the same assembly; this cannot be inferred reliably from BED content.
- The Fisher calculation uses genome bins as the contingency-table universe. Biological peaks and nearby bins are correlated, so the p-value is not an interval-independence test.
- GIGGLE-style scores combine effect and significance for ranking; they are not calibrated probabilities.
- Reference-database composition affects rankings. Similar tracks and unequal factor representation can alter apparent enrichment.
- Overlapping, duplicated, fragmented, extremely short, or unusually broad query intervals can materially change results.
- Metadata joins are external to the Rust engine and must be validated against `track_id`/`track_name`.
- The sparse matrix should remain sparse for large analyses. Converting a large locus-by-track matrix to a dense table can require many gigabytes of memory.

PeakSig intentionally does not perform upstream preprocessing or silently alter the submitted intervals.
