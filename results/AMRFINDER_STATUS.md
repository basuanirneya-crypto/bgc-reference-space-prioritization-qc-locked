# AMRFinder Status

Generated: 2026-06-18T22:48:09.411098

Raw AMRFinder TSV rows: 2

Mapped AMRFinder-hit GCFs:
| gcf_id    |   amrfinder_hit_count | amrfinder_element_symbols   | amrfinder_element_names                 | amrfinder_classes   |
|:----------|----------------------:|:----------------------------|:----------------------------------------|:--------------------|
| FAM_00104 |                     1 | erm                         | 23S ribosomal RNA methyltransferase Erm | MACROLIDE           |
| FAM_00693 |                     1 | bla                         | class A beta-lactamase                  | BETA-LACTAM         |

Important:
- FAM_00512 has 0 AMRFinder hits.
- The class A beta-lactamase row, if present, maps to FAM_00693, not FAM_00512.
- Do not make AMRFinder claims beyond rows in `tables/amrfinder_candidate_gcf_results_corrected.tsv`.

Correction note: an earlier project document (`docs/interpretation_notes.md`) incorrectly described FAM_00512 as carrying the class A beta-lactamase AMRFinder hit. That statement has been removed and corrected; the hit belongs to FAM_00693 as shown above.
