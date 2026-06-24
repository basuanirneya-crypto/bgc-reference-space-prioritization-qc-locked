# BGC Reference Space Prioritization

Bioinformatic pipeline for prioritizing novel biosynthetic gene clusters (BGCs) from actinobacterial genomes against the MiBIG reference space, with preliminary self-resistance and AMR screening.

## Project overview

This pipeline processes public antiSMASH genome mining results, runs BiG-SCAPE 2 clustering against MiBIG 4.0, identifies putatively novel gene cluster families (GCFs), filters assembly artefacts, scores candidate GCFs by biosynthetic and structural features, and screens representative BGC proteins for self-resistance signals using AMRFinderPlus.

The outputs are intended for thesis-level prioritization and hypothesis generation. They do **not** constitute proof of novel antibiotic scaffolds or confirmed self-resistance genes.

## Repository structure

```
bgc-reference-space-prioritization/
├── data/
│   ├── README.md                       # Input data documentation
│   ├── accessions.txt                  # One NCBI genome accession per line
│   ├── antismash_output/               # antiSMASH run directories (not tracked by git)
│   └── clean_bgcs_regions/             # Dereplicated antiSMASH .gbk region files (not tracked)
├── results/                            # Pipeline outputs (generated; not tracked by git)
├── scripts/
│   ├── 01_antismash_accession_processing.py
│   ├── 02_bigscape_mibig_batch_clustering.py
│   ├── 03_gcf_novelty_scoring_and_prioritization.py
│   ├── 04_candidate_gcf_amrfinder_screening.py
│   ├── 05_accuracy_lock_repair_results.py
│   ├── validate_v3_accuracy_locked_results.py
│   └── README.md
├── docs/
│   └── interpretation_notes.md
├── environment.yml
├── requirements.txt
├── WORKFLOW.md
├── METHODS.md
└── .gitignore
```

## Workflow steps

| Step | Script | Description |
|------|--------|-------------|
| 01 | `01_antismash_accession_processing.py` | Check completed antiSMASH runs against accession list |
| 02 | `02_bigscape_mibig_batch_clustering.py` | Batch BiG-SCAPE 2 clustering with MiBIG 4.0 in batches |
| 03 | `03_gcf_novelty_scoring_and_prioritization.py` | Score and rank novel GCFs; preliminary self-resistance screen |
| 04 | `04_candidate_gcf_amrfinder_screening.py` | AMRFinderPlus screen on candidate GCF proteins |
| — | `05_accuracy_lock_repair_results.py` | Recomputes and verifies the v3 scoring formula against the committed ranking table (does not regenerate the full repair pass — see `WORKFLOW.md`) |
| — | `validate_v3_accuracy_locked_results.py` | Read-only validation of the committed accuracy-locked results (see below) |

## Quick start

```bash
# 1. Clone the repository
git clone https://github.com/basuanirneya-crypto/bgc-reference-space-prioritization.git
cd bgc-reference-space-prioritization

# 2. Create the conda environment
conda env create -f environment.yml
conda activate bgc_priority

# 3. Place your data files (see data/ folder README comments in each script)

# 4. Run each script in order
python scripts/01_antismash_accession_processing.py
python scripts/02_bigscape_mibig_batch_clustering.py
python scripts/03_gcf_novelty_scoring_and_prioritization.py
python scripts/04_candidate_gcf_amrfinder_screening.py
```

## Validate locked results

The committed accuracy-locked results under `results/tables/` can be checked at any time, without rerunning the pipeline and without internet access:

```bash
python scripts/validate_v3_accuracy_locked_results.py
```

This script is read-only (it never modifies any result file), uses only the Python standard library and pandas, and must be run from the repository root. On success it prints `v3 accuracy-locked results passed validation` and exits 0; on failure it prints specific errors (file and row/column where applicable) and exits non-zero.

## Requirements

See `environment.yml` for the full conda environment. Key tools:

- Python ≥ 3.9
- BiG-SCAPE 2 (installed separately; see `WORKFLOW.md`)
- ncbi-amrfinderplus (conda: `bioconda::ncbi-amrfinderplus`)
- pandas, numpy, matplotlib, biopython

## Important caveats

- Results are **prioritization outputs**, not confirmed discoveries.
- Transporter/efflux Pfam hits are weak evidence alone.
- AMRFinder hits require manual validation against CARD/RGI.
- Wet-lab isolates must not be called novel producers without genome sequencing and BGC linkage.
- All contig-edge GCFs are flagged but not discarded by default; interpret with caution.

## Citation / acknowledgement

## References

antiSMASH: Blin et al. (2023) *Nucleic Acids Research*. doi:10.1093/nar/gkad344  
MIBiG 4.0: Zdouc et al. (2025) *Nucleic Acids Research*. doi:10.1093/nar/gkae1115  
BiG-SCAPE 1.0: Navarro-Muñoz et al. (2020) *Nature Chemical Biology*. doi:10.1038/s41589-019-0400-9  
BiG-SCAPE 2.0/BiG-SLiCE 2.0: Draisma et al. (2026) *Nature Communications* 17:2000.
