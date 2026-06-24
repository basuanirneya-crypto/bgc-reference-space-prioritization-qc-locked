# Scripts

This folder contains scripts and notebooks used for the BGC reference-space prioritization workflow.

The scripts are intended to make the workflow auditable and reproducible. They are not meant to prove chemical novelty or biological activity by themselves.

## Script order

The workflow is organized approximately as:

| Step | Script / notebook                               | Purpose                                                                |
| ----| -----------------------------------------        | ---------------------------------------------------------------------- |
| 1   | `01_antismash_accession_processing.py`           | Prepare or organize antiSMASH-derived input records                    |    
| 2   | `02_bigscape_mibig_batch_clustering.py`          | Run or process BiG-SCAPE 2 clustering with MiBIG 4.0 reference records |
| 3   | `03_gcf_novelty_scoring_and_prioritization.py`   | Explore resistance-associated prioritization logic                     |
| 4   | `04_candidate_gcf_amrfinder_screening.py`        | Screen candidate GCF proteins using AMRFinderPlus                      |
| —   | `05_accuracy_lock_repair_results.py`             | Recompute/verify the v3 scoring formula against committed results (see `WORKFLOW.md`) |
| —   | `validate_v3_accuracy_locked_results.py`         | Authoritative, read-only validation of the committed `results/tables/` (run this on a fresh clone; no pipeline execution required) |
| —   | `bgc_repro_utils.py`                             | Shared normalization + regression-guard helpers used by the scripts above (not run directly) |

## Shared regression-guard helpers (`bgc_repro_utils.py`)

This repository's history includes several bugs that were found and fixed in the committed data (see `WORKFLOW.md`, "Accuracy-locked results and repair pass"): a `contig_edge_fraction` raw-count bug, a family-ID normalization bug, and an AMRFinder GCF-mapping bug (the `FAM_00512` / class A beta-lactamase contradiction). `scripts/bgc_repro_utils.py` exists so none of these can be silently reintroduced by a future edit to any script. It provides:

* `normalise_family_id(x)` / `family_numeric(x)` — canonicalize any GCF/family identifier to `FAM_00000` form, or extract its bare integer, before any join/merge/lookup.
* `assert_normalized_gcf_ids(df, table_name)` — raises if a table's `gcf_id` column contains anything other than `FAM_00000`-form values.
* `assert_contig_edge_fraction_valid(df, table_name)` — raises if `n_contig_edge`/`contig_edge_fraction` are missing, out of `[0, 1]`, exceed `family_size`, or are mutually inconsistent.
* `assert_no_false_pfam_zero_evidence(df, table_name)` — raises if `pfam_screen_status` contains a value outside `{screened, not_screened, not_available}`, or if a `not_screened`/`not_available` row carries a concrete (non-null) resistance-signal value.
* `assert_amrfinder_mapping_valid(df)` — raises if any family outside the expected AMRFinder-positive set has a hit count > 0 (and specifically guards against `FAM_00512` ever being silently re-flagged as AMRFinder-positive).

Scripts 03, 04, and 05 import and call these functions on their own intermediate/output tables as they run. `validate_v3_accuracy_locked_results.py` also imports the same shared constants and re-runs the same assertions (wrapped so it can still report every failure in one pass) against the final committed tables, so the validator and the scripts cannot silently drift apart on what counts as valid.

## General workflow logic

The scripts support the following analysis path:

```text
antiSMASH region-level GenBank files
        │
        ▼
BiG-SCAPE 2 clustering with MiBIG 4.0
        │
        ▼
GCF summary table generation
        │
        ▼
MiBIG-linked vs putatively novel GCF classification
        │
        ▼
contig-edge artefact filtering
        │
        ▼
representative BGC and protein extraction
        │
        ▼
AMRFinderPlus resistance-associated feature screening
        │
        ▼
candidate GCF prioritization
```

## Important interpretation

These scripts produce a conservative candidate list for manual inspection.

They do not claim:

* new antibiotic discovery;
* new scaffold discovery;
* chemical novelty;
* validated bioactivity;
* confirmed resistance mechanism.

Any candidate family identified by these scripts requires downstream biological and chemical validation.

## Reproducibility note

Users should check and adjust local paths before running the scripts. Large raw input folders are not included in this repository.

Expected local inputs include:

1. antiSMASH region-level GenBank files;
2. MiBIG 4.0 reference files;
3. BiG-SCAPE 2 output folders;
4. candidate GCF summary tables;
5. representative BGC protein FASTA files.

## Dependency note

Python dependencies are listed in the top-level `requirements.txt` file where possible. External command-line tools such as BiG-SCAPE 2, antiSMASH, AMRFinderPlus, HMMER or BLAST-style tools may require separate installation.
