# BGC Prioritisation Results

This directory contains the computational result set for the MSc thesis project on biosynthetic gene cluster family prioritisation.

The analysis combines BiG-SCAPE / MiBIG-derived gene cluster family definitions with downstream annotation evidence to prioritise candidate biosynthetic gene cluster families for follow-up investigation.

The results are intended as a genome-mining prioritisation framework, not as a claim of antibiotic discovery.

---

## Analysis summary

The workflow starts from BiG-SCAPE gene cluster family assignments and applies downstream evidence layers to candidate GCFs that are novel relative to MiBIG reference families.

The final prioritisation incorporates:

* candidate GCF universe definition
* representative GBK recovery
* CDS annotation parsing
* resistance-associated keyword screening
* Pfam-domain evidence where available
* AMRFinder annotation mapping
* ranked candidate-family scoring
* quality-control and figure generation

Steps 03 and 04 represent the final result-generation stages of the project.

---

## Key results

| Metric                                |     Value |
| ------------------------------------- | --------: |
| Candidate GCFs prioritised            |       493 |
| Representative GBKs recovered         |       306 |
| Representative GBKs unavailable       |       187 |
| CDS annotations parsed                |    ~6,205 |
| GBK keyword-screen hits               |       500 |
| GCFs with keyword-screen hits         |       170 |
| GCFs with Pfam screening available    |        50 |
| GCFs without Pfam screening available |       443 |
| Valid mapped AMRFinder rows           |         2 |
| GCFs with mapped AMRFinder hits       |         2 |
| Top-ranked candidate family           | FAM_00017 |

---

## Directory layout

```text
corrected_step03_step04_v3_accuracy_locked/
├── README.md
├── ACCURACY_LOCK_REPORT.md
├── QUALITY_CONTROL.md
├── AMRFINDER_STATUS.md
├── README_CORRECTED_OUTPUTS.md
├── RUN_LOG.txt
├── tables/
│   ├── corrected_candidate_universe_493.tsv
│   ├── corrected_candidate_ranking_all_493.tsv
│   ├── corrected_candidate_shortlist_top50.tsv
│   ├── key_candidate_family_evidence_table.tsv
│   ├── gbk_annotation_resistance_hits_corrected.tsv
│   ├── gbk_annotation_resistance_summary_by_gcf_corrected.tsv
│   ├── pfam_screen_coverage_corrected.tsv
│   ├── pfam_resistance_summary_by_gcf_corrected.tsv
│   ├── representative_gbk_manifest_corrected.tsv
│   ├── missing_representative_gbks_corrected.tsv
│   ├── candidate_gbk_cds_annotations_corrected.tsv
│   ├── amrfinder_candidate_gcf_results_corrected.tsv
│   ├── amrfinder_candidate_gcf_summary_by_gcf_corrected.tsv
│   └── upstream_number_verification.tsv
└── figures/
    ├── fig1_known_vs_novel_gcfs.png
    ├── fig1_known_vs_novel_gcfs.svg
    ├── fig2_candidate_universe_filtering_flow.png
    ├── fig2_candidate_universe_filtering_flow.svg
    ├── fig3_pfam_screen_coverage.png
    ├── fig3_pfam_screen_coverage.svg
    ├── fig4_top20_candidates_by_priority_score.png
    ├── fig4_top20_candidates_by_priority_score.svg
    ├── fig5_evidence_layer_heatmap_top20.png
    └── fig5_evidence_layer_heatmap_top20.svg
```

---

## Main result tables

### `corrected_candidate_universe_493.tsv`

Defines the 493 candidate GCFs carried forward for downstream prioritisation.

This is the candidate universe used for ranking, evidence integration, and figure generation.

---

### `corrected_candidate_ranking_all_493.tsv`

Primary result table for the project.

This file contains the ranked list of all candidate GCFs with family-level summary statistics and prioritisation scores.

Important columns include:

| Column                 | Description                                        |
| ---------------------- | -------------------------------------------------- |
| `rank`                 | Candidate-family rank                              |
| `gcf_id`               | Gene cluster family identifier                     |
| `family_size`          | Number of BGCs assigned to the family              |
| `n_contig_edge`        | Number of family members located at contig edges   |
| `contig_edge_fraction` | Fraction of family members located at contig edges |
| `total_priority_score` | Integrated prioritisation score                    |

GCF identifiers follow the format:

```text
FAM_00000
```

The `contig_edge_fraction` field is reported as a true fraction between 0 and 1.

---

### `corrected_candidate_shortlist_top50.tsv`

Top 50 candidate GCFs from the full ranked table.

This table is suitable for focused inspection, discussion, and selection of families for future genome-level or experimental follow-up.

---

### `key_candidate_family_evidence_table.tsv`

Evidence summary for selected candidate families.

This table is useful for examining individual families across multiple evidence layers, including annotation keywords, Pfam coverage, AMRFinder mapping, and ranking behaviour.

---

## GBK annotation layer

Representative GBK files were used to extract CDS-level annotations for candidate families where a representative record was available.

| File                                                     | Description                                             |
| -------------------------------------------------------- | ------------------------------------------------------- |
| `representative_gbk_manifest_corrected.tsv`              | Representative GBKs recovered for candidate GCFs        |
| `missing_representative_gbks_corrected.tsv`              | Candidate GCFs without available representative GBKs    |
| `candidate_gbk_cds_annotations_corrected.tsv`            | Parsed CDS-level annotation table                       |
| `gbk_annotation_resistance_hits_corrected.tsv`           | Resistance-associated keyword hits from GBK annotations |
| `gbk_annotation_resistance_summary_by_gcf_corrected.tsv` | Keyword-screen summary by GCF                           |

Summary:

| Metric                          |  Value |
| ------------------------------- | -----: |
| Representative GBKs recovered   |    306 |
| Representative GBKs unavailable |    187 |
| CDS annotations parsed          | ~6,205 |
| Keyword-screen hits             |    500 |
| GCFs with keyword-screen hits   |    170 |

GBK-level interpretation is limited to families with an available representative GBK record.

---

## Pfam evidence layer

Pfam-domain evidence was available for a subset of candidate GCFs.

| File                                           | Description                                       |
| ---------------------------------------------- | ------------------------------------------------- |
| `pfam_screen_coverage_corrected.tsv`           | Pfam screening coverage across candidate families |
| `pfam_resistance_summary_by_gcf_corrected.tsv` | Pfam-domain evidence summarised by GCF            |

Summary:

| Pfam status  | GCFs |
| ------------ | ---: |
| Screened     |   50 |
| Not screened |  443 |
| Total        |  493 |

Families without Pfam data should be interpreted as unscreened, not as negative for Pfam-domain evidence.

---

## AMRFinder evidence layer

AMRFinder annotations were mapped to candidate GCFs as an additional evidence layer.

| File                                                   | Description                             |
| ------------------------------------------------------ | --------------------------------------- |
| `amrfinder_candidate_gcf_results_corrected.tsv`        | AMRFinder rows mapped to candidate GCFs |
| `amrfinder_candidate_gcf_summary_by_gcf_corrected.tsv` | AMRFinder summary by GCF                |
| `AMRFINDER_STATUS.md`                                  | AMRFinder-specific run notes            |

Summary:

| Metric                          |                Value |
| ------------------------------- | -------------------: |
| Valid mapped AMRFinder rows     |                    2 |
| GCFs with mapped AMRFinder hits |                    2 |
| AMRFinder-positive GCFs         | FAM_00104, FAM_00693 |

`FAM_00512` is present in the candidate universe but has 0 mapped AMRFinder hits in the accuracy-locked results and is not treated as a lead. The class A beta-lactamase AMRFinder hit maps to `FAM_00693`, not `FAM_00512`. The other AMRFinder hit, an Erm-type 23S rRNA methyltransferase, maps to `FAM_00104`. AMRFinder is positive only for `FAM_00104` and `FAM_00693`.

AMRFinder results are used here as annotation-derived prioritisation evidence only, not wet-lab validation. They should be independently rerun before being used for publication-level biological interpretation.

---

## Correction notice

An earlier version of the project documentation incorrectly stated that `FAM_00512` had an AMRFinderPlus class A beta-lactamase-like hit. This was a documentation error and has been corrected throughout the repository.

FAM_00512 is present in the candidate universe but has 0 mapped AMRFinder hits in the accuracy-locked results and is not treated as a lead. The class A beta-lactamase AMRFinder hit maps to FAM_00693, not FAM_00512.

The accuracy-locked mapping used for this result package is:

* `FAM_00512` — 0 mapped AMRFinder hits; present in the 493-family candidate universe; not a lead (rank 254 / 493).
* `FAM_00693` — 1 mapped AMRFinder hit, class A beta-lactamase (`bla`).
* `FAM_00104` — 1 mapped AMRFinder hit, Erm-type 23S rRNA methyltransferase (`erm`).

The previous `FAM_00512` beta-lactamase interpretation was removed because the corrected AMRFinder mapping assigns that hit to `FAM_00693`, not `FAM_00512`.

---

## Figures

| Figure                                            | Description                                  |
| ------------------------------------------------- | -------------------------------------------- |
| `fig1_known_vs_novel_gcfs.png/svg`                | Known versus novel GCF summary               |
| `fig2_candidate_universe_filtering_flow.png/svg`  | Candidate-universe filtering flow            |
| `fig3_pfam_screen_coverage.png/svg`               | Pfam screening coverage                      |
| `fig4_top20_candidates_by_priority_score.png/svg` | Top 20 candidate GCFs by priority score      |
| `fig5_evidence_layer_heatmap_top20.png/svg`       | Evidence-layer heatmap for top 20 candidates |

PNG files are included for quick viewing. SVG files are included for editing and figure refinement.

---

## Quality control

Quality-control files are included with the result package:

| File                               | Description                                                      |
| ---------------------------------- | ---------------------------------------------------------------- |
| `QUALITY_CONTROL.md`               | General QC summary                                               |
| `ACCURACY_LOCK_REPORT.md`          | Internal consistency checks for the result set                   |
| `upstream_number_verification.tsv` | Verification of upstream numbers used by the downstream analysis |
| `RUN_LOG.txt`                      | Execution log                                                    |

`upstream_number_verification.tsv` status: only `curated_candidate_gcfs` (493) is independently verified, directly from the row count of `corrected_candidate_universe_493.tsv`. The upstream funnel numbers shown in Figures 1–2 (`total_gcfs`=742, `known_gcfs`=176, `novel_gcfs`=566, `contig_edge_artifact_gcfs`=73) are analyst-reported facts from an upstream BiG-SCAPE/MiBIG clustering run; the intermediate table that would let those be recomputed (`families_summary.tsv`) is not committed to this repository, so they are marked `NOT_VERIFIABLE` rather than asserted as confirmed matches. See `QUALITY_CONTROL.md` for the full breakdown and root-cause explanation of two prior unexplained `MISMATCH` rows, which have been corrected.

The validation script in `scripts/` can be used to check expected files, table structure, GCF formatting, candidate counts, and summary consistency. It is read-only, uses only the Python standard library and pandas, requires no internet access, and must be run from the repository root:

```bash
python scripts/validate_v3_accuracy_locked_results.py
```

On success it prints `v3 accuracy-locked results passed validation` and exits with status 0. On failure it prints a list of specific errors (file and row/column where applicable) and exits non-zero.

**Provenance of this `results/` folder:** this is the v3 accuracy-locked results package, not the direct output of running `scripts/01`–`04` as currently written. See `WORKFLOW.md`, section "Accuracy-locked results and repair pass," for the full explanation, the bugs that were fixed in producing this package, and `scripts/05_accuracy_lock_repair_results.py`, which recomputes and verifies the scoring formula used in `corrected_candidate_ranking_all_493.tsv` from columns already present in that table.

---

## Interpretation

These results support computational prioritisation of candidate biosynthetic gene cluster families.

A suitable interpretation is:

> The workflow prioritised 493 candidate GCFs using BiG-SCAPE / MiBIG-derived family definitions and downstream annotation evidence layers, including GBK keyword screening, Pfam-domain coverage assessment, and AMRFinder mapping.

The results should not be interpreted as evidence of:

* antibiotic discovery
* purified compound identity
* experimentally confirmed bioactivity
* experimentally confirmed resistance function
* experimentally validated self-resistance

Resistance-associated signals in this result set are annotation-derived and require independent validation.

---

## Project context

This result package was generated as part of an MSc thesis dry-lab project focused on genome-guided prioritisation of biosynthetic gene cluster families.

The output is a ranked computational shortlist for future follow-up, not a terminal biological claim.
