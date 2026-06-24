# Quality Control Report — Accuracy-Locked Corrected Outputs

Generated: 2026-06-18T22:48:09.383574

## Bugs fixed

### BUG A fixed
`contig_edge_fraction` is now recalculated as:

`n_contig_edge / family_size`

Both `n_contig_edge` and `contig_edge_fraction` are present. The maximum observed fraction is 0.8571.

### BUG B fixed
All `gcf_id` values are normalized to `FAM_00000` before joins and lookups.

Key family presence:
- FAM_00072 in ranking: True
- FAM_00069 in ranking: True
- FAM_00512 in ranking: True

## Dataset checks

- Candidate universe: 493 families
- Representative GBKs found: 306
- Missing representative GBKs: 187
- CDS parsed: 6205
- GBK keyword hits: 500 across 170 GCFs
- Pfam screen coverage: 50 screened / 443 not screened
- AMRFinder rows: 2

## Upstream number verification

`results/tables/upstream_number_verification.tsv` was regenerated to remove two unexplained `MISMATCH` rows from the prior package (`contig_edge_artifact_gcfs`: expected 73, observed 88; `curated_candidate_gcfs`: expected 493, observed 0.0).

Root cause: `RUN_LOG.txt` shows the v3 accuracy-lock repair loaded the prior `upstream_number_verification.tsv` (7 rows) and wrote it back out with the same shape, with no recomputation step logged against the freshly loaded 493-row `corrected_candidate_universe_493.tsv` in the same run. The 88 and 0.0 values were stale leftovers from before the repair, not values computed from any data in this package.

Current status of each metric:

| metric | expected | status | why |
|---|---|---|---|
| `total_gcfs` | 742 | `NOT_VERIFIABLE` | `families_summary.tsv` (the full 742-row GCF table) is not committed to this repo. |
| `known_gcfs` | 176 | `NOT_VERIFIABLE` | Known/MiBIG-linked GCFs are excluded from every committed table. |
| `novel_gcfs` | 566 | `NOT_VERIFIABLE` | The 566-row novel population (before artefact removal) is not committed. |
| `contig_edge_artifact_gcfs` | 73 | `NOT_VERIFIABLE` | The 73 removed artefact-suspect families are not present in any committed table — they were filtered out upstream of `corrected_candidate_universe_493.tsv`. |
| `curated_candidate_gcfs` | 493 | **MATCH** | Directly counted from `corrected_candidate_universe_493.tsv`: exactly 493 rows / 493 unique `gcf_id`. |
| `query_bgcs` | 6071 | `NOT_VERIFIABLE` | Not derivable from a GCF-level summary table. |
| `mibig_reference_bgcs` | 2632 | `NOT_VERIFIABLE` | Not derivable from a GCF-level summary table. |

Only `curated_candidate_gcfs` (493) is independently verified from data actually present in this repository. The upstream funnel numbers (742 / 176 / 566 / 73) are analyst-reported upstream facts from a BiG-SCAPE/MiBIG clustering run whose intermediate output (`families_summary.tsv`, `results/bigscape_output/`) was never committed, and are marked `NOT_VERIFIABLE` rather than faked as `MATCH`. They are internally consistent with each other by construction (742 − 176 = 566, 566 − 73 = 493) and with `fig2_candidate_universe_filtering_flow.png`, which depicts this same funnel — but that consistency is arithmetic, not independent verification.

## AMRFinder

AMRFinder evidence is accepted only from real rows in the included raw TSV.
Mapped AMRFinder-hit GCFs:
| gcf_id    |   amrfinder_hit_count | amrfinder_element_symbols   | amrfinder_element_names                 |
|:----------|----------------------:|:----------------------------|:----------------------------------------|
| FAM_00104 |                     1 | erm                         | 23S ribosomal RNA methyltransferase Erm |
| FAM_00693 |                     1 | bla                         | class A beta-lactamase                  |

FAM_00512 has no AMRFinder hit in this package.

## Scientific language

Use: candidate family, prioritisation evidence, annotation-derived signal, requires validation.
Avoid: confirmed resistance, validated self-resistance, new antibiotic, discovered antibiotic.
