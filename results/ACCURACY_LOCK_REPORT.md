# ACCURACY LOCK REPORT

Generated: 2026-06-18T22:48:09.381338

## Hard checks

- Candidate universe rows: 493 / 493
- Ranking rows: 493 / 493
- Max contig_edge_fraction: 0.8571
- All final gcf_id values normalized in ranking: True
- Representative GBKs found: 306
- Missing representative GBKs: 187
- CDS rows: 6205
- GBK keyword hits: 500
- GCFs with keyword hits: 170
- Pfam screened: 50
- Pfam not screened: 443
- AMRFinder raw rows: 2
- AMRFinder mapped GCFs with hits: ['FAM_00104', 'FAM_00693']
- Upstream number verification (`tables/upstream_number_verification.tsv`): `curated_candidate_gcfs` = 493 / 493 MATCH (directly counted from `corrected_candidate_universe_493.tsv`); `total_gcfs` (742), `known_gcfs` (176), `novel_gcfs` (566), and `contig_edge_artifact_gcfs` (73) are marked NOT_VERIFIABLE — these upstream funnel numbers are not derivable from any table committed to this repository (the source `families_summary.tsv` and `results/bigscape_output/` are not included). The previously reported MISMATCH rows (`contig_edge_artifact_gcfs` observed=88; `curated_candidate_gcfs` observed=0.0) were stale, pre-repair verification output that was carried forward unchanged rather than recomputed against the corrected 493-row candidate universe; see `RUN_LOG.txt` and `QUALITY_CONTROL.md` for the root-cause trace. No MISMATCH rows remain.

## Locked interpretation

- FAM_00017 is the current lead prioritisation example if it remains rank 1 after rerun.
- FAM_00512 is not a lead and has no valid AMRFinder hit in this package.
- AMRFinder hits are limited to rows present in `tables/amrfinder_candidate_gcf_results_corrected.tsv`.
- All resistance-associated signals are prioritisation evidence only, not validation.

## Key values

- FAM_00017 rank: 1 / 493; CE=0.1429; specific KW=8
- FAM_00512 rank: 254 / 493; score=0.0000; AMR hits=0
