# Pipeline Workflow

## Overview

This pipeline has four sequential steps. Each step produces output files consumed by the next step. All configurable paths are at the top of each script/notebook.

**Important:** Steps 1–4 below describe the main analysis pipeline as currently scripted, and the filenames in each step's "Output" section are exactly what those scripts write. They do **not**, by themselves, reproduce the exact files committed under `results/tables/` in this repository. See [Accuracy-locked results and repair pass](#accuracy-locked-results-and-repair-pass) below for what the committed `results/` folder actually is and how to validate it.

---

## Step 1 — antiSMASH accession processing

**Script:** `scripts/01_antismash_accession_processing.py`

**Input:**
- `data/accessions.txt` — one NCBI genome accession per line (GCF_*, GCA_*, NZ_*, NC_*)
- `data/antismash_output/` — directory containing one antiSMASH run folder per accession

**What it does:**
1. Reads and deduplicates accession IDs from `accessions.txt`.
2. Scans `antismash_output/` for completed runs (checks for `index.html`, `.gbk`, or `.json`).
3. Produces a completion summary CSV and lists of completed/missing accessions.

**Output:**
- `results/antismash_completion_summary.csv`
- `results/completed_antismash_accessions.txt`
- `results/missing_antismash_accessions.txt`

**Key parameter:**
- `TOTAL_EXPECTED` — set to the number of accessions you expected to process (default: 500; user-configurable for a new run)

---

## Step 2 — BiG-SCAPE/MiBIG batch clustering

**Script:** `scripts/02_bigscape_mibig_batch_clustering.py`

**Prerequisites:**
- BiG-SCAPE 2 installed (clone from https://github.com/medema-group/BiG-SCAPE.git)
- Pfam-A.hmm downloaded from https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam35.0/Pfam-A.hmm.gz

**Input:**
- `data/clean_bgcs_regions/` — antiSMASH `.gbk` region files (one file per BGC region)

**What it does:**
1. Splits all `.gbk` files into batches of `BATCH_SIZE` (default: 500).
2. Runs BiG-SCAPE 2 on each batch sequentially with `--mix --mibig-version 4.0`.
3. Skips already-completed batches (checks for a `.db` file > 1 MB).
4. Logs stdout/stderr per batch to `logs/`.

**Output:**
- `results/bigscape_output/batch_NNN/` — BiG-SCAPE output per batch (contains `.db` SQLite)
- `logs/batch_NNN.log` — per-batch run log

**Key parameters (top of script):**
- `BGC_DIR` — path to your `.gbk` region files
- `BIGSCAPE_SCRIPT` — path to `bigscape.py`
- `PFAM_HMM` — path to `Pfam-A.hmm`
- `BATCH_SIZE` — number of GBKs per batch (default: 500)
- `START_BATCH`, `END_BATCH` — run only a subset of batches (set both to `None` to run all)
- `MIBIG_VERSION` — e.g. `"4.0"`

**Note on `pkill`:** The original notebook contained `os.system("pkill -f bigscape.py")` to kill stale processes. This has been removed from the clean script. If you need to kill a stale BiG-SCAPE run, do so manually: `pkill -f bigscape.py`

---

## Step 3 — GCF novelty scoring and prioritization

**Script:** `scripts/03_gcf_novelty_scoring_and_prioritization.py`

**Input** (produced by BiG-SCAPE or a separate analysis step):
- `families_summary.tsv` — BiG-SCAPE GCF families table (exact filename depends on the BiG-SCAPE version and post-processing)
- `novel_families_ranked.tsv` — filtered/annotated novel families table (required upstream input; filename may vary by run)
- `pfam_profiles_top_novel.tsv` — Pfam domain profiles per family (required upstream input; filename may vary by run)
- `strain_distribution.tsv` — strain membership per family (optional)
- `data/clean_bgcs_regions/` — `.gbk` files for representative BGC extraction
- BiG-SCAPE SQLite `.db` file (for CDS FASTA export)

**What it does:**
1. Filters GCFs to novel, non-artefact-suspect, non-all-contig-edge families.
2. Scores each family on biosynthetic class, completeness, size, and Pfam-level resistance signals.
3. Exports a ranked shortlist of up to 50 candidate GCFs.
4. Screens CDS product/gene annotations from representative GBK files for self-resistance keyword signals.
5. Exports CDS proteins as a FASTA file for AMRFinderPlus (Step 4).
6. Produces summary figures.

**Output (`results/gcf_prioritization/`):**
- `candidate_gcf_shortlist.tsv`
- `representative_bgcs_for_resistance_screen.tsv`
- `candidate_gcf_cds_proteins_from_gbk.faa` — protein FASTA for AMRFinderPlus
- `candidate_gbk_cds_annotations.tsv`
- `resistance_domain_screen.tsv`
- `resistance_database_hits.tsv`
- `biosynthetic_domain_summary.tsv`
- `self_resistance_summary_by_gcf.tsv`
- `self_resistance_summary_from_gbk_annotations.tsv`
- `final_candidate_gcf_ranking.tsv`
- `candidate_public_producer_strains.tsv`
- `fig_bioinformatics_workflow.png`
- `fig_known_vs_novel_gcf_barplot.png`
- `fig_candidate_gcf_heatmap.png`

---

## Step 4 — AMRFinderPlus screening

**Script:** `scripts/04_candidate_gcf_amrfinder_screening.py`

**Prerequisites:**
- ncbi-amrfinderplus installed (`conda install -c bioconda ncbi-amrfinderplus`)
- AMRFinder database updated (`amrfinder_update`)

**Input:**
- `results/gcf_prioritization/candidate_gcf_cds_proteins_from_gbk.faa` — from Step 3

**What it does:**
1. Verifies the input FASTA exists and is non-empty.
2. Runs `amrfinder -p` on the candidate GCF protein FASTA.
3. Parses results and exports a clean summary TSV.

**Output (`results/amrfinder/`):**
- `amrfinder_candidate_gcf_results.tsv` — raw AMRFinder output
- `amrfinder_candidate_gcf_summary.tsv` — cleaned summary columns

---

## Accuracy-locked results and repair pass

**Scripts 01–04 above describe the main pipeline workflow** — antiSMASH completion checking, BiG-SCAPE/MiBIG clustering, GCF novelty scoring, and AMRFinderPlus screening. Running them in order, against your own genome data, will produce a results package conceptually equivalent to what is documented here.

**However, the committed `results/` folder in this repository is not the direct output of running scripts 01–04 as currently written.** It is a separately produced, corrected downstream package — referred to throughout the repo as the "v3 accuracy-locked results" — and it should be treated as such, not as a script-01-through-04 output.

What actually happened, based on `results/RUN_LOG.txt`:

1. An earlier results package (`corrected_step03_step04_results_package.zip`) — itself already a corrected/intermediate output conceptually downstream of Steps 3–4 — was used as the input to a repair/accuracy-lock pass.
2. That repair pass loaded 9 tables from the input package and fixed known bugs, then wrote out the final, locked table set now committed under `results/tables/`.
3. The repair pass also newly derived several tables that did not exist in its input — notably `corrected_candidate_ranking_all_493.tsv`, `corrected_candidate_shortlist_top50.tsv`, `key_candidate_family_evidence_table.tsv`, `gbk_annotation_resistance_summary_by_gcf_corrected.tsv`, and `amrfinder_candidate_gcf_summary_by_gcf_corrected.tsv` — by joining and re-deriving evidence from the corrected base tables.

The specific bugs this pass fixed:

- **`contig_edge_fraction` raw-count bug** — a column named `contig_edge_fraction` in the input package actually contained raw contig-edge counts, not a fraction. The repair pass detected this, renamed the raw-count column to `n_contig_edge`, and recomputed a true `contig_edge_fraction = n_contig_edge / family_size`.
- **Family-ID normalization bug** — `gcf_id` values were inconsistently formatted across input tables. All values were normalized to the `FAM_00000` (`FAM_` + 5-digit zero-padded number) format before any join or lookup, so families could be matched correctly across tables.
- **Specific vs. generic keyword separation** — GBK annotation keyword hits were split into "specific" resistance-associated keyword categories (e.g. immunity/self-protection, target modification) versus "generic/broad" categories (e.g. transport, detoxification), rather than being collapsed into a single undifferentiated keyword-hit count.
- **AMRFinder GCF mapping** — AMRFinder hits were correctly mapped to the GCF that actually carries each hit. This is the fix that, among other things, keeps the class A beta-lactamase hit correctly attributed to `FAM_00693` and the Erm/23S rRNA methyltransferase hit attributed to `FAM_00104`, rather than to `FAM_00512`.

**Why a regeneration script for this repair pass is not included.** The repair pass's own input (`corrected_step03_step04_results_package.zip`) is not committed to this repository — only the repair pass's *output* (the current `results/tables/` files) is. Scripts 01–04 as currently written also do not write to `results/tables/` at all: Step 3 writes to `results/gcf_prioritization/` under different filenames (`final_candidate_gcf_ranking.tsv`, `candidate_gcf_shortlist.tsv`, ...) and does not produce an unranked 493-family "candidate universe" table; Step 4 writes to `results/amrfinder/`, also under different filenames. Because of this, there is no honest way to write a script that fully regenerates `results/tables/*_corrected.tsv` from raw genome data using only what is committed to this repository — doing so would require either the missing intermediate zip or a rewrite of Steps 3–4 to match the locked schema and filenames, neither of which has been done here.

**What `scripts/05_accuracy_lock_repair_results.py` does instead.** Rather than pretending to regenerate the whole repair pass, this script does the more limited, honest thing that committed data actually supports: it reverse-engineers and verifies the *scoring formula* the repair pass used to derive `gbk_keyword_score`, `contig_edge_penalty`, `total_priority_score`, and `priority_class` in `corrected_candidate_ranking_all_493.tsv`, using only columns already present in that same committed table. The formula (specific-keyword weight 2.0, generic-keyword weight 0.5, contig-edge penalty weight 3.0, a +5.0 bonus for any AMRFinder hit, and `priority_class` thresholds at 8/3/0) was determined empirically and matches all 493 committed rows exactly. It does **not** recompute or assert anything about the `rank` column itself — the tie-break rule used to order families with equal `total_priority_score` could not be reverse-engineered from the columns committed to this repository, and the script says so explicitly in its own output rather than guessing. Run it with:

```bash
python scripts/05_accuracy_lock_repair_results.py
```

It writes a small verification report to `results/tables/scoring_formula_recomputation_check.tsv` (this generated report is not itself committed, consistent with `results/` being treated as generated output elsewhere in this repo) and exits non-zero if any recomputed value disagrees with the committed table.

**What this means in practice:**

- Treat `results/` as a committed, accuracy-locked downstream result package, not as a guaranteed reproduction of scripts 01–04.
- The authoritative reproducibility check for the committed results is **not** "rerun scripts 01–04" — it is:

  ```bash
  python scripts/validate_v3_accuracy_locked_results.py
  ```

  This validates the structure, row counts, GCF-ID formatting, contig-edge consistency, key family values, and AMRFinder/Pfam mappings of the tables actually committed under `results/tables/`. It does not require internet access and does not modify any file.
- If you want a results package that is fully regenerated end-to-end from your own raw data, you would need to: (a) run scripts 01–04 against your own genomes, then (b) adapt their output filenames/locations and apply the same four bug fixes listed above before treating the result as equivalent to the locked package documented here.

**Files actually committed under `results/tables/`** (this is the real, current listing — not the Step 3/4 script output filenames above, which differ):

| File | Role |
|---|---|
| `corrected_candidate_universe_493.tsv` | The 493-family curated candidate universe (post known/MiBIG-match and contig-edge-artefact filtering) |
| `corrected_candidate_ranking_all_493.tsv` | All 493 candidate families with full scoring/ranking columns |
| `corrected_candidate_shortlist_top50.tsv` | Top 50 candidate families by priority score |
| `key_candidate_family_evidence_table.tsv` | Full evidence rows for specific families of interest (FAM_00069, FAM_00072, FAM_00512) |
| `representative_gbk_manifest_corrected.tsv` | Families with a representative GBK file located |
| `missing_representative_gbks_corrected.tsv` | Families with no representative GBK file located |
| `candidate_gbk_cds_annotations_corrected.tsv` | CDS-level annotations extracted from representative GBKs |
| `gbk_annotation_resistance_hits_corrected.tsv` | Individual GBK-keyword resistance-associated annotation hits |
| `gbk_annotation_resistance_summary_by_gcf_corrected.tsv` | GBK-keyword resistance hits summarized per GCF |
| `pfam_screen_coverage_corrected.tsv` | Per-GCF Pfam screening coverage/status |
| `pfam_resistance_summary_by_gcf_corrected.tsv` | Pfam-domain resistance-signal summary for screened GCFs |
| `amrfinder_candidate_gcf_results_corrected.tsv` | Raw AMRFinderPlus result rows, mapped to GCFs |
| `amrfinder_candidate_gcf_summary_by_gcf_corrected.tsv` | AMRFinder hit summary per GCF (all 493) |
| `upstream_number_verification.tsv` | Verification status of upstream funnel numbers (742/176/566/73) and the 493 final count |
| `candidate_gcf_cds_proteins_from_gbk_corrected.faa` | Protein FASTA used as AMRFinderPlus input |

---

## Validate locked results

**Script:** `scripts/validate_v3_accuracy_locked_results.py`

This is not a pipeline step; it is a read-only check of the accuracy-locked results already committed under `results/tables/`. It does not rerun BiG-SCAPE, AMRFinderPlus, or any upstream tool, and requires no internet access.

**Run from the repository root:**

```bash
python scripts/validate_v3_accuracy_locked_results.py
```

**What it checks:** required files exist; the ranking and candidate-universe tables have exactly 493 rows; `gcf_id` values match `FAM_#####`; contig-edge fraction columns are present, bounded, and internally consistent with `n_contig_edge` / `family_size`; spot-checks on `FAM_00017`, `FAM_00019`, `FAM_00481`, and `FAM_00512`; AMRFinder hits are limited to the expected families; Pfam screening status values are restricted to the allowed set and `not_screened` families are never represented as screened-negative; and, if present, `upstream_number_verification.tsv` contains no unexplained `MISMATCH` rows.

**This is the final authority for public result validation.** It imports its GCF-ID pattern, Pfam-status allow-list, and AMRFinder-mapping expectations from the same `scripts/bgc_repro_utils.py` module that scripts 03–05 use internally, and re-runs the same regression-guard assertions those scripts use (`assert_normalized_gcf_ids`, `assert_contig_edge_fraction_valid`, `assert_no_false_pfam_zero_evidence`, `assert_amrfinder_mapping_valid`) directly against the committed `results/tables/` files, so it cannot silently drift out of sync with what the pipeline scripts themselves enforce. If you trust one check in this repository, trust this one — run it on a fresh clone, with no other script execution required, before citing or relying on any number from `results/`.

**Output:** on success, prints `v3 accuracy-locked results passed validation` and exits 0. On failure, prints each specific failure (file and row/column where applicable) and exits non-zero.

---

## Data flow diagram

**As currently scripted (Steps 1–4, your own data):**

```
accessions.txt
      │
      ▼
[Step 1] antiSMASH completion check
      │
      ▼ completed_antismash_accessions.txt
      │
      │  (antiSMASH runs done externally)
      │
      ▼
clean_bgcs_regions/*.gbk
      │
      ▼
[Step 2] BiG-SCAPE batch clustering
      │
      ▼ bigscape_output/batch_NNN/*.db
      │
      │  (families_summary, novel_families_ranked, pfam_profiles — upstream filenames may vary by run)
      │
      ▼
[Step 3] GCF novelty scoring & prioritization
      │
      ▼ results/gcf_prioritization/candidate_gcf_cds_proteins_from_gbk.faa
      │
      ▼
[Step 4] AMRFinderPlus screening
      │
      ▼ results/amrfinder/amrfinder_candidate_gcf_summary.tsv
```

**What is actually committed in this repository (`results/tables/`):**

```
corrected_step03_step04_results_package.zip   (NOT committed to this repo —
      │                                         conceptually downstream of
      │                                         Steps 3-4, but not the
      │                                         literal output of the
      │                                         scripts above as written)
      ▼
[repair / accuracy-lock pass]   (see "Accuracy-locked results and repair
      │                          pass" above; not represented by any
      │                          committed script)
      ▼
results/tables/*_corrected.tsv, corrected_candidate_universe_493.tsv,
corrected_candidate_ranking_all_493.tsv, corrected_candidate_shortlist_top50.tsv,
key_candidate_family_evidence_table.tsv, upstream_number_verification.tsv, ...
      │
      ├──▶ python scripts/validate_v3_accuracy_locked_results.py   (structure/content checks)
      │
      └──▶ python scripts/05_accuracy_lock_repair_results.py       (scoring-formula recomputation check)
```

The two diagrams are deliberately kept separate: the top one is what Steps 1–4 produce if you run them; the bottom one is the actual provenance of the files currently committed under `results/tables/`. They are related in spirit but are not the same pipeline run.
