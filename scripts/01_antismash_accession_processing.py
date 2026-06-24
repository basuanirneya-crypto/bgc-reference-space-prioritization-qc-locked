"""
01_antismash_accession_processing.py

Check which accessions in your list have completed antiSMASH runs.
Produces a completion summary and lists of completed/missing accessions.

Usage:
    python scripts/01_antismash_accession_processing.py

All paths and settings are configured in the CONFIG block below.
"""

import re
import csv
from pathlib import Path

import pandas as pd

# =============================================================================
# CONFIG — edit these paths for your environment
# =============================================================================

# Path to a text file with one genome accession per line.
# Supported formats: GCF_*, GCA_*, NZ_*, NC_* (version suffixes accepted).
ACCESSION_FILE = Path("data/accessions.txt")

# Directory containing one antiSMASH output folder per accession.
ANTISMASH_OUT = Path("data/antismash_output")

# How many accessions you expected to have completed.
# Used to compute a completion percentage in the summary.
# USER-CONFIGURABLE: set to your actual expected count.
TOTAL_EXPECTED = 500

# Where to write output files.
RESULTS_DIR = Path("results")

# =============================================================================
# END CONFIG
# =============================================================================


def read_accessions(accession_file: Path) -> list[str]:
    """Read and deduplicate accessions from a text file."""
    raw_lines = accession_file.read_text(errors="ignore").splitlines()
    accessions = []
    for line in raw_lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        # Try to extract a standard accession pattern first.
        match = re.search(
            r"(GCF_\d+\.\d+|GCA_\d+\.\d+|NZ_[A-Za-z0-9_]+\.\d+|NC_\d+\.\d+)",
            line,
        )
        if match:
            accessions.append(match.group(1))
        else:
            # Fall back to first whitespace-delimited token.
            accessions.append(line.split()[0])
    return sorted(set(accessions))


def check_antismash_completion(accessions: list[str], antismash_out: Path) -> tuple[set, list]:
    """
    For each accession, check whether an antiSMASH run looks complete.

    An output is considered complete if the accession's folder (or a file
    matching the accession name) contains at least one of:
        - index.html
        - a .gbk file
        - a .json file
    """
    completed = set()
    missing = []

    for acc in accessions:
        matching = list(antismash_out.rglob(f"*{acc}*"))
        is_done = False

        for item in matching:
            if item.is_dir():
                if (
                    (item / "index.html").exists()
                    or any(item.rglob("*.gbk"))
                    or any(item.rglob("*.json"))
                ):
                    is_done = True
                    break
            elif item.is_file():
                if item.name == "index.html" or item.suffix.lower() in {".gbk", ".json"}:
                    is_done = True
                    break

        if is_done:
            completed.add(acc)
        else:
            missing.append(acc)

    return completed, sorted(missing)


def main():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # --- Input checks ---
    if not ACCESSION_FILE.exists():
        raise FileNotFoundError(
            f"Accession file not found: {ACCESSION_FILE}\n"
            "Create data/accessions.txt with one accession per line."
        )
    if not ANTISMASH_OUT.exists():
        raise FileNotFoundError(
            f"antiSMASH output directory not found: {ANTISMASH_OUT}\n"
            "Create data/antismash_output/ and place your antiSMASH run folders inside."
        )

    print(f"Accession file : {ACCESSION_FILE}")
    print(f"antiSMASH dir  : {ANTISMASH_OUT}")
    print()

    # --- Read accessions ---
    accessions = read_accessions(ACCESSION_FILE)
    print(f"Accessions read from file : {len(accessions)}")

    # --- Check completion ---
    print("Scanning antiSMASH output folder...")
    completed, missing = check_antismash_completion(accessions, ANTISMASH_OUT)

    done_count = len(completed)
    missing_count = len(missing)
    percent_done = (done_count / TOTAL_EXPECTED) * 100 if TOTAL_EXPECTED > 0 else 0.0

    # --- Print summary ---
    print()
    print("antiSMASH completion summary")
    print("----------------------------")
    print(f"Total expected          : {TOTAL_EXPECTED}")
    print(f"Accessions in file      : {len(accessions)}")
    print(f"Completed antiSMASH     : {done_count}")
    print(f"Not completed / missing : {missing_count}")
    print(f"Completion percentage   : {percent_done:.2f}%")

    # --- Save outputs ---
    summary_file = RESULTS_DIR / "antismash_completion_summary.csv"
    done_file = RESULTS_DIR / "completed_antismash_accessions.txt"
    missing_file = RESULTS_DIR / "missing_antismash_accessions.txt"

    summary_df = pd.DataFrame(
        {
            "Metric": [
                "Total expected",
                "Accessions in text file",
                "Completed antiSMASH",
                "Missing antiSMASH",
                "Completion percentage",
            ],
            "Value": [
                TOTAL_EXPECTED,
                len(accessions),
                done_count,
                missing_count,
                round(percent_done, 2),
            ],
        }
    )
    summary_df.to_csv(summary_file, index=False)

    done_file.write_text("\n".join(sorted(completed)) + "\n")
    missing_file.write_text("\n".join(missing) + "\n")

    # --- Output checks ---
    for f in [summary_file, done_file, missing_file]:
        if not f.exists() or f.stat().st_size == 0:
            print(f"WARNING: Output file is empty or missing: {f}")
        else:
            print(f"Saved: {f}")

    print()
    print("Done.")


if __name__ == "__main__":
    main()
