"""
04_candidate_gcf_amrfinder_screening.py

Run NCBI AMRFinderPlus on candidate GCF protein sequences exported in Step 3.
Parses results and produces a clean summary TSV.

Usage:
    python scripts/04_candidate_gcf_amrfinder_screening.py

Prerequisites:
    - ncbi-amrfinderplus installed: conda install -c bioconda ncbi-amrfinderplus
    - AMRFinder database updated: amrfinder_update

All paths and settings are configured in the CONFIG block below.
"""

import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bgc_repro_utils import (  # noqa: E402
    normalise_family_id,
    assert_normalized_gcf_ids,
    assert_amrfinder_mapping_valid,
)

# =============================================================================
# CONFIG — edit these paths for your environment
# =============================================================================

# Protein FASTA produced by Step 3.
INPUT_FASTA = Path("results/gcf_prioritization/candidate_gcf_cds_proteins_from_gbk.faa")

# Where to write AMRFinder output.
RESULTS_DIR = Path("results/amrfinder")

# Number of threads for AMRFinderPlus.
THREADS = 2

# Columns to include in the cleaned summary output.
# NOTE: AMRFinderPlus has used both "Protein identifier" (newer versions)
# and "Protein id" (older versions / some packages) for this column. Both
# are listed so the cleaned summary keeps whichever one is actually
# present; build_per_gcf_amrfinder_summary() also checks both explicitly
# when mapping hits to GCF IDs.
SUMMARY_COLUMNS = [
    "Protein identifier",
    "Protein id",
    "Element symbol",
    "Element name",
    "Scope",
    "Type",
    "Subtype",
    "Class",
    "Subclass",
    "Method",
    "% Coverage of reference",
    "% Identity to reference",
    "Alignment length",
    "Closest reference accession",
    "Closest reference name",
]

# =============================================================================
# END CONFIG
# =============================================================================


def count_sequences(fasta_path: Path) -> int:
    count = 0
    with open(fasta_path, "r") as f:
        for line in f:
            if line.startswith(">"):
                count += 1
    return count


def parse_gcf_id_from_protein_header(protein_id: str) -> str | None:
    """
    Safely extract a normalized GCF/family ID from an AMRFinderPlus
    'Protein identifier' (a.k.a. 'Protein id') value.

    AMRFinderPlus echoes back the FASTA header it was given (sometimes the
    full header, sometimes only the text up to the first whitespace,
    depending on version/options). The header format written by Step 3
    (export_protein_fasta) is pipe-delimited with the normalized family ID
    as the FIRST '|'-delimited token, e.g.:

        FAM_00104|gbk=<file>|cds=<n>|gene=<gene>|protein_id=<id>|product=<product>

    Some AMRFinder runs/packages instead carry a bare numeric family token
    in that first position (e.g. "104|NZ_BAFR01000104.1.region001|..."),
    which is the format actually observed in the committed
    results/tables/amrfinder_candidate_gcf_results_corrected.tsv in this
    repository. This function handles BOTH forms: it takes the text
    before the first '|' (or the whole string if there is no '|') and
    normalizes it. It does NOT guess at a GCF ID from anywhere else in the
    header (e.g. it does not search the gene/product fields for a family
    number) -- if the leading token contains no parseable integer, this
    returns None rather than fabricating an ID, so the caller can flag
    that row as unmapped instead of silently mis-assigning it to some
    other family.
    """
    if protein_id is None or (isinstance(protein_id, float) and pd.isna(protein_id)):
        return None
    leading_token = str(protein_id).split("|", 1)[0].strip()
    if not leading_token:
        return None
    normalized = normalise_family_id(leading_token)
    # normalise_family_id() returns the input unchanged if no integer could
    # be extracted -- detect that case explicitly rather than accepting a
    # garbage "FAM"-less value as if it were a real ID.
    if not normalized.startswith("FAM_"):
        return None
    return normalized


def build_per_gcf_amrfinder_summary(df: pd.DataFrame) -> pd.DataFrame:
    """
    Map raw AMRFinderPlus hit rows to GCF IDs using the protein-identifier
    column, and return a per-GCF hit-count summary.

    Returns a DataFrame with columns ['gcf_id', 'amrfinder_hit_count'] plus
    a parallel 'unmapped_hit_rows' count surfaced via a printed warning
    (not silently dropped) for any row whose protein identifier could not
    be parsed into a GCF ID at all.

    This is the fix for the missing AMRFinder-to-GCF mapping step: without
    it, AMRFinder hits exist only at the raw protein-row level and are
    never actually attributed to a specific candidate family, which is
    exactly the kind of gap that allowed the historical FAM_00512 /
    class A beta-lactamase mis-attribution to go undetected.
    """
    # AMRFinderPlus output has used both 'Protein identifier' (newer) and
    # 'Protein id' (older / some versions) for this column. Handle both
    # rather than assuming one.
    protein_id_col = None
    for candidate_col in ("Protein identifier", "Protein id"):
        if candidate_col in df.columns:
            protein_id_col = candidate_col
            break
    if protein_id_col is None:
        raise AssertionError(
            "build_per_gcf_amrfinder_summary: AMRFinder output has neither "
            "a 'Protein identifier' nor a 'Protein id' column; cannot map "
            f"hits to GCFs. Columns present: {list(df.columns)}"
        )

    mapped = df.copy()
    mapped["gcf_id"] = mapped[protein_id_col].apply(parse_gcf_id_from_protein_header)

    unmapped_mask = mapped["gcf_id"].isna()
    if unmapped_mask.any():
        print(
            f"WARNING: {int(unmapped_mask.sum())} AMRFinder hit row(s) could not "
            f"be mapped to a GCF ID from their '{protein_id_col}' value and are "
            f"EXCLUDED from the per-GCF summary below (not silently counted "
            f"as 0 hits for some other family). Example unmapped value(s): "
            f"{mapped.loc[unmapped_mask, protein_id_col].astype(str).head(3).tolist()}"
        )
    mapped = mapped[~unmapped_mask].copy()

    if mapped.empty:
        per_gcf = pd.DataFrame(columns=["gcf_id", "amrfinder_hit_count"])
    else:
        per_gcf = (
            mapped.groupby("gcf_id")
            .size()
            .reset_index(name="amrfinder_hit_count")
        )

    # Regression guard: gcf_id values here must already be normalized
    # (parse_gcf_id_from_protein_header guarantees this, but assert it
    # explicitly so a future change to that function cannot silently
    # reintroduce un-normalized IDs), and any family with a hit must be
    # one of the currently-expected AMRFinder-positive families. If a new,
    # genuinely different AMRFinder run produces a different real mapping,
    # this assertion is meant to force a deliberate, explicit update --
    # not to silently pass through a changed mapping.
    if not per_gcf.empty:
        assert_normalized_gcf_ids(per_gcf, "build_per_gcf_amrfinder_summary() output", column="gcf_id")
        assert_amrfinder_mapping_valid(per_gcf, "build_per_gcf_amrfinder_summary() output")

    return per_gcf


def run_amrfinder(fasta: Path, output_tsv: Path, threads: int) -> bool:
    """
    Run amrfinder. Returns True on success.
    amrfinder_update must have been run at least once to populate the database.
    """
    cmd = [
        "amrfinder",
        "-p", str(fasta),
        "-o", str(output_tsv),
        "--threads", str(threads),
    ]
    print(f"  Command: {' '.join(cmd)}")

    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        print("  ERROR: AMRFinderPlus exited with non-zero status.")
        print("  STDOUT:", result.stdout[-2000:])
        print("  STDERR:", result.stderr[-2000:])
        return False

    return True


def main():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # --- Input checks ---
    if not INPUT_FASTA.exists():
        raise FileNotFoundError(
            f"Input FASTA not found: {INPUT_FASTA}\n"
            "Run Step 3 (03_gcf_novelty_scoring_and_prioritization.py) first."
        )

    n_seqs = count_sequences(INPUT_FASTA)
    print(f"Input FASTA : {INPUT_FASTA}")
    print(f"Sequences   : {n_seqs}")

    if n_seqs == 0:
        print(
            "WARNING: Input FASTA is empty. No sequences to screen.\n"
            "Check that Step 3 produced protein sequences from your GBK files."
        )
        return

    # --- Run AMRFinderPlus ---
    raw_output = RESULTS_DIR / "amrfinder_candidate_gcf_results.tsv"
    print("\nRunning AMRFinderPlus...")
    success = run_amrfinder(INPUT_FASTA, raw_output, THREADS)

    if not success:
        print("\nAMRFinderPlus failed. Check that:")
        print("  - amrfinder is installed: conda install -c bioconda ncbi-amrfinderplus")
        print("  - Database is updated: amrfinder_update")
        sys.exit(1)

    # --- Output check ---
    if not raw_output.exists() or raw_output.stat().st_size == 0:
        print("WARNING: AMRFinder output file is empty or missing.")
        print(f"  Expected: {raw_output}")
        sys.exit(1)

    print(f"AMRFinderPlus finished. Output: {raw_output}")

    # --- Parse results ---
    df = pd.read_csv(raw_output, sep="\t")
    print(f"Hits found  : {len(df)}")

    if len(df) == 0:
        print("No AMRFinder hits in candidate GCF proteins.")
    else:
        print("\nPreview (first 5 rows):")
        print(df.head().to_string(index=False))

    # --- Clean summary ---
    existing_cols = [c for c in SUMMARY_COLUMNS if c in df.columns]
    missing_cols = [c for c in SUMMARY_COLUMNS if c not in df.columns]
    if missing_cols:
        print(f"\nNOTE: These expected columns were not in AMRFinder output: {missing_cols}")
        print("This may be normal depending on AMRFinder version.")

    summary = df[existing_cols].copy()
    summary_path = RESULTS_DIR / "amrfinder_candidate_gcf_summary.tsv"
    summary.to_csv(summary_path, sep="\t", index=False)

    # --- Map hits to GCF IDs and build per-GCF summary ---
    print("\nMapping AMRFinder hits to candidate GCF IDs...")
    per_gcf_summary = build_per_gcf_amrfinder_summary(df)
    per_gcf_path = RESULTS_DIR / "amrfinder_candidate_gcf_summary_by_gcf.tsv"
    per_gcf_summary.to_csv(per_gcf_path, sep="\t", index=False)
    if per_gcf_summary.empty:
        print("  No AMRFinder hits were mapped to any candidate GCF.")
    else:
        print(f"  AMRFinder-positive GCFs: {sorted(per_gcf_summary['gcf_id'].tolist())}")

    # --- Final output check ---
    print()
    for p in [raw_output, summary_path, per_gcf_path]:
        if p.exists() and p.stat().st_size > 0:
            print(f"Saved: {p}")
        else:
            print(f"WARNING: output missing or empty: {p}")

    print()
    print("Done.")
    print()
    print("Interpretation notes:")
    print("  - AMRFinder hits are preliminary resistance signals, not confirmed self-resistance.")
    print("  - Validate hits using CARD/RGI, Resfams, BacMet, ARTS, or targeted BLAST/HMMER.")
    print("  - Transporter hits alone are weak evidence.")


if __name__ == "__main__":
    main()
