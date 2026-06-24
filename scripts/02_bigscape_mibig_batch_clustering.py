"""
02_bigscape_mibig_batch_clustering.py

Split antiSMASH .gbk region files into batches and run BiG-SCAPE 2 on each
batch against MiBIG. Skips already-completed batches.

Usage:
    python scripts/02_bigscape_mibig_batch_clustering.py

All paths and settings are configured in the CONFIG block below.

Prerequisites:
    - BiG-SCAPE 2 cloned: git clone https://github.com/medema-group/BiG-SCAPE.git
    - Pfam-A.hmm downloaded and gunzipped from:
        https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam35.0/Pfam-A.hmm.gz
    - Run from the bgc_priority conda environment (see environment.yml)
"""

import glob
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

# =============================================================================
# CONFIG — edit these paths for your environment
# =============================================================================

# Directory containing all antiSMASH .gbk region files.
BGC_DIR = Path("data/clean_bgcs_regions")

# Where to write batch input folders.
BATCH_DIR = Path("data/batches")

# Where to write BiG-SCAPE output (one subfolder per batch).
OUTPUT_BASE = Path("results/bigscape_output")

# Where to write per-batch log files.
LOG_BASE = Path("logs")

# Path to Pfam-A.hmm (downloaded separately).
PFAM_HMM = Path("data/Pfam-A.hmm")

# Path to the BiG-SCAPE 2 bigscape.py script.
# USER-CONFIGURABLE: adjust to where you cloned BiG-SCAPE.
BIGSCAPE_SCRIPT = Path("BiG-SCAPE/bigscape.py")

# Number of GBK files per batch.
BATCH_SIZE = 500

# Number of threads per BiG-SCAPE run.
THREADS = 2

# MiBIG version to cluster against.
MIBIG_VERSION = "4.0"

# Run only a range of batch numbers (1-indexed, inclusive).
# Set both to None to run all batches.
START_BATCH = None  # e.g. 1
END_BATCH = None    # e.g. 5

# Minimum .db file size (bytes) to consider a batch complete.
MIN_DB_SIZE_BYTES = 1_000_000

# =============================================================================
# END CONFIG
# =============================================================================


def find_gbk_files(bgc_dir: Path) -> list[Path]:
    return sorted(bgc_dir.rglob("*.gbk"))


def create_batches(gbk_files: list[Path], batch_dir: Path, batch_size: int) -> list[Path]:
    """Split GBK files into batch directories. Returns list of batch dirs."""
    batch_dir.mkdir(parents=True, exist_ok=True)
    batch_dirs = []

    for i, start in enumerate(range(0, len(gbk_files), batch_size), start=1):
        chunk = gbk_files[start : start + batch_size]
        bdir = batch_dir / f"batch_{i:03d}"
        bdir.mkdir(exist_ok=True)

        for src in chunk:
            dst = bdir / src.name
            if not dst.exists():
                shutil.copy2(src, dst)

        batch_dirs.append(bdir)

    return batch_dirs


def batch_is_done(out_path: Path, min_size: int) -> bool:
    db_files = list(out_path.rglob("*.db"))
    return bool(db_files) and db_files[0].stat().st_size > min_size


def run_bigscape(bdir: Path, out_path: Path, log_path: Path) -> bool:
    """Run BiG-SCAPE on a single batch. Returns True on success."""
    cmd = [
        sys.executable,
        str(BIGSCAPE_SCRIPT),
        "cluster",
        "-i", str(bdir),
        "-o", str(out_path),
        "-p", str(PFAM_HMM),
        "--mix",
        "--mibig-version", MIBIG_VERSION,
        "-c", str(THREADS),
    ]

    print(f"  Command: {' '.join(cmd)}")

    with open(log_path, "w") as logf:
        proc = subprocess.run(cmd, stdout=logf, stderr=subprocess.STDOUT, text=True)

    db_files = list(out_path.rglob("*.db"))
    success = bool(db_files) and db_files[0].stat().st_size > MIN_DB_SIZE_BYTES
    return success


def main():
    OUTPUT_BASE.mkdir(parents=True, exist_ok=True)
    LOG_BASE.mkdir(parents=True, exist_ok=True)

    # --- Input checks ---
    if not BGC_DIR.exists():
        raise FileNotFoundError(
            f"BGC directory not found: {BGC_DIR}\n"
            "Place your antiSMASH .gbk region files in data/clean_bgcs_regions/"
        )
    if not PFAM_HMM.exists():
        raise FileNotFoundError(
            f"Pfam-A.hmm not found: {PFAM_HMM}\n"
            "Download from https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam35.0/Pfam-A.hmm.gz\n"
            "and gunzip it into the data/ directory."
        )
    if not BIGSCAPE_SCRIPT.exists():
        raise FileNotFoundError(
            f"BiG-SCAPE script not found: {BIGSCAPE_SCRIPT}\n"
            "Clone BiG-SCAPE: git clone https://github.com/medema-group/BiG-SCAPE.git"
        )

    # --- Find GBK files ---
    gbk_files = find_gbk_files(BGC_DIR)
    print(f"Total GBK files found: {len(gbk_files)}")
    if not gbk_files:
        raise RuntimeError(f"No .gbk files found in {BGC_DIR}")

    # --- Create/verify batches ---
    print(f"Creating batches of {BATCH_SIZE} in {BATCH_DIR}...")
    batch_dirs = create_batches(gbk_files, BATCH_DIR, BATCH_SIZE)
    print(f"Total batches available: {len(batch_dirs)}")

    # --- Select batch range ---
    if START_BATCH is not None and END_BATCH is not None:
        selected = [b for b in batch_dirs if START_BATCH <= int(b.name.split("_")[1]) <= END_BATCH]
        print(f"Running batches {START_BATCH}–{END_BATCH}: {[b.name for b in selected]}")
    else:
        selected = batch_dirs
        print(f"Running all {len(selected)} batches.")

    # --- Run BiG-SCAPE per batch ---
    results = []
    for bdir in selected:
        bname = bdir.name
        out_path = OUTPUT_BASE / bname
        log_path = LOG_BASE / f"{bname}.log"

        if batch_is_done(out_path, MIN_DB_SIZE_BYTES):
            db = next(out_path.rglob("*.db"))
            size_mb = round(db.stat().st_size / 1024 / 1024, 1)
            print(f"SKIP {bname} — already done ({size_mb} MB)")
            results.append((bname, "skipped"))
            continue

        # Clean any incomplete previous output.
        if out_path.exists():
            shutil.rmtree(out_path)
        out_path.mkdir(parents=True)

        n_gbks = len(list(bdir.iterdir()))
        print(f"\n[{time.strftime('%H:%M:%S')}] Running {bname} ({n_gbks} GBKs)...")

        start_t = time.time()
        success = run_bigscape(bdir, out_path, log_path)
        elapsed = round((time.time() - start_t) / 60, 1)

        if success:
            db = next(out_path.rglob("*.db"))
            size_mb = round(db.stat().st_size / 1024 / 1024, 1)
            print(f"  SUCCESS — {elapsed} min — DB: {size_mb} MB")
            results.append((bname, "success"))
        else:
            db_files = list(out_path.rglob("*.db"))
            db_size = db_files[0].stat().st_size if db_files else 0
            print(f"  FAILED  — {elapsed} min — DB size: {db_size} bytes")
            print(f"  Check log: {log_path}")
            results.append((bname, "failed"))

    # --- Final summary ---
    print()
    print("Batch run summary:")
    print(f"{'Batch':<15} {'Result'}")
    print("-" * 25)
    for bname, status in results:
        print(f"{bname:<15} {status}")

    failed = [b for b, s in results if s == "failed"]
    if failed:
        print(f"\nWARNING: {len(failed)} batch(es) failed: {failed}")
        print("Inspect log files in logs/ for details.")
    else:
        print("\nAll batches completed successfully.")


if __name__ == "__main__":
    main()
