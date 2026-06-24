#!/usr/bin/env python3
"""
validate_v3_accuracy_locked_results.py

Read-only validation of the v3 accuracy-locked BGC candidate results
committed under results/tables/.

Usage (run from the repository root):

    python scripts/validate_v3_accuracy_locked_results.py

Requirements:
    - Python standard library + pandas only.
    - No internet access required.
    - Reads only from results/tables/ (relative to the repository root).
    - Does NOT modify any file. This script is read-only.

Exit status:
    0  -> all checks passed; prints "v3 accuracy-locked results passed validation"
    1  -> one or more checks failed; prints a list of clear, specific errors
         (file, and row/column where applicable) and exits non-zero.

This script intentionally avoids any absolute/local paths. All paths are
resolved relative to the repository root, which is taken to be the parent
directory of this script's own location (repo_root/scripts/this_file.py).
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bgc_repro_utils import (  # noqa: E402
    GCF_ID_PATTERN,
    VALID_PFAM_STATUSES,
    EXPECTED_AMRFINDER_HIT_FAMILIES,
    FLOAT_TOLERANCE,
    assert_contig_edge_fraction_valid,
    assert_no_false_pfam_zero_evidence,
    assert_amrfinder_mapping_valid,
)

# ---------------------------------------------------------------------------
# Path setup (relative to repository root, no hardcoded absolute paths)
# ---------------------------------------------------------------------------

REPO_ROOT = Path(__file__).resolve().parent.parent
TABLES_DIR = REPO_ROOT / "results" / "tables"

# GCF_ID_PATTERN, VALID_PFAM_STATUSES, EXPECTED_AMRFINDER_HIT_FAMILIES, and
# FLOAT_TOLERANCE are now imported from bgc_repro_utils above, rather than
# duplicated here, so this validator and the assertion helpers used inside
# scripts 03-05 cannot silently drift out of sync with each other. This
# script remains the final, authoritative, end-user-facing check for the
# committed v3 results: scripts 03-05 raise on their own internal
# assumptions as they run; this script is the one to run on a freshly
# cloned copy of the repository, with no pipeline execution required, to
# confirm the committed results/tables/ files themselves are sound.

EXPECTED_RANKING_ROWS = 493
EXPECTED_UNIVERSE_ROWS = 493

EXPECTED_KEY_FAMILIES = {"FAM_00072", "FAM_00069", "FAM_00512"}

# Spot-check expectations for specific families in the ranking table.
FAM_00017_EXPECTED_RANK = 1
FAM_00017_EXPECTED_CONTIG_EDGE_FRACTION = 0.1429
FAM_00017_EXPECTED_SPECIFIC_KEYWORD_HITS = 8
FAM_00019_EXPECTED_CONTIG_EDGE_FRACTION = 0.8333
FAM_00481_EXPECTED_CONTIG_EDGE_FRACTION = 0.7143


# ---------------------------------------------------------------------------
# Small error-collection helper
# ---------------------------------------------------------------------------

class ValidationErrors:
    """Collects validation failures so the script can report everything
    that is wrong in one run, rather than stopping at the first failure."""

    def __init__(self) -> None:
        self.errors: list[str] = []

    def add(self, message: str) -> None:
        self.errors.append(message)

    @property
    def ok(self) -> bool:
        return len(self.errors) == 0

    def report_and_exit(self) -> None:
        if self.ok:
            print("v3 accuracy-locked results passed validation")
            sys.exit(0)
        else:
            print("v3 accuracy-locked results FAILED validation")
            print(f"\n{len(self.errors)} check(s) failed:\n")
            for i, msg in enumerate(self.errors, start=1):
                print(f"  [{i}] {msg}")
            sys.exit(1)


def require_file(path: Path, errors: ValidationErrors) -> bool:
    """Check 1-4: required file existence. Returns True if the file exists."""
    if not path.is_file():
        errors.add(f"Missing required file: {path.relative_to(REPO_ROOT)}")
        return False
    return True


def safe_read_tsv(path: Path, errors: ValidationErrors) -> pd.DataFrame | None:
    """Read a TSV, recording a clear error if it cannot be parsed."""
    try:
        return pd.read_csv(path, sep="\t")
    except Exception as exc:  # noqa: BLE001 - we want to report any parse failure
        errors.add(f"{path.relative_to(REPO_ROOT)}: could not be read as a TSV ({exc})")
        return None


def check_gcf_id_format(df: pd.DataFrame, file_label: str, errors: ValidationErrors) -> None:
    """Check 7: all gcf_id values match ^FAM_\\d{5}$."""
    if "gcf_id" not in df.columns:
        errors.add(f"{file_label}: missing expected 'gcf_id' column")
        return
    bad_mask = ~df["gcf_id"].astype(str).str.match(GCF_ID_PATTERN)
    if bad_mask.any():
        bad_rows = df.loc[bad_mask, "gcf_id"].astype(str).tolist()
        preview = ", ".join(bad_rows[:5])
        more = f" (+{len(bad_rows) - 5} more)" if len(bad_rows) > 5 else ""
        errors.add(
            f"{file_label}: column 'gcf_id' has {bad_mask.sum()} value(s) not matching "
            f"^FAM_\\d{{5}}$: {preview}{more}"
        )


def get_family_row(df: pd.DataFrame, gcf_id: str) -> pd.Series | None:
    matches = df.loc[df["gcf_id"] == gcf_id]
    if len(matches) == 0:
        return None
    return matches.iloc[0]


def main() -> None:
    errors = ValidationErrors()

    if not TABLES_DIR.is_dir():
        # Without this directory nothing else can be checked; fail fast but
        # still through the normal error-reporting path.
        errors.add(f"Required directory not found: {TABLES_DIR.relative_to(REPO_ROOT)}")
        errors.report_and_exit()
        return

    ranking_path = TABLES_DIR / "corrected_candidate_ranking_all_493.tsv"
    universe_path = TABLES_DIR / "corrected_candidate_universe_493.tsv"
    key_evidence_path = TABLES_DIR / "key_candidate_family_evidence_table.tsv"
    amrfinder_summary_path = TABLES_DIR / "amrfinder_candidate_gcf_summary_by_gcf_corrected.tsv"
    upstream_verification_path = TABLES_DIR / "upstream_number_verification.tsv"
    pfam_coverage_path = TABLES_DIR / "pfam_screen_coverage_corrected.tsv"

    # --- Checks 1-4: required files exist ---------------------------------
    ranking_exists = require_file(ranking_path, errors)
    universe_exists = require_file(universe_path, errors)
    key_evidence_exists = require_file(key_evidence_path, errors)
    amrfinder_summary_exists = require_file(amrfinder_summary_path, errors)

    ranking_df = safe_read_tsv(ranking_path, errors) if ranking_exists else None
    universe_df = safe_read_tsv(universe_path, errors) if universe_exists else None
    key_evidence_df = safe_read_tsv(key_evidence_path, errors) if key_evidence_exists else None
    amrfinder_summary_df = (
        safe_read_tsv(amrfinder_summary_path, errors) if amrfinder_summary_exists else None
    )

    # --- Check 5: ranking table has 493 rows -------------------------------
    if ranking_df is not None:
        if len(ranking_df) != EXPECTED_RANKING_ROWS:
            errors.add(
                f"{ranking_path.name}: expected {EXPECTED_RANKING_ROWS} rows, "
                f"found {len(ranking_df)}"
            )

    # --- Check 6: candidate universe table has 493 rows --------------------
    if universe_df is not None:
        if len(universe_df) != EXPECTED_UNIVERSE_ROWS:
            errors.add(
                f"{universe_path.name}: expected {EXPECTED_UNIVERSE_ROWS} rows, "
                f"found {len(universe_df)}"
            )

    # --- Check 7: gcf_id format in all final tables -------------------------
    for df, label in [
        (ranking_df, ranking_path.name),
        (universe_df, universe_path.name),
        (key_evidence_df, key_evidence_path.name),
        (amrfinder_summary_df, amrfinder_summary_path.name),
    ]:
        if df is not None:
            check_gcf_id_format(df, label, errors)

    # --- Checks 8-9: required columns in ranking table ----------------------
    if ranking_df is not None:
        for col in ("n_contig_edge", "contig_edge_fraction"):
            if col not in ranking_df.columns:
                errors.add(f"{ranking_path.name}: missing required column '{col}'")

    # --- Check 10: max contig_edge_fraction <= 1 ----------------------------
    if ranking_df is not None and "contig_edge_fraction" in ranking_df.columns:
        max_cef = pd.to_numeric(ranking_df["contig_edge_fraction"], errors="coerce").max()
        if pd.isna(max_cef):
            errors.add(f"{ranking_path.name}: column 'contig_edge_fraction' has no numeric values")
        elif max_cef > 1:
            errors.add(
                f"{ranking_path.name}: column 'contig_edge_fraction' has a max value of "
                f"{max_cef}, which exceeds 1"
            )

    # --- Check 11: contig_edge_fraction == n_contig_edge / family_size -----
    if (
        ranking_df is not None
        and {"n_contig_edge", "contig_edge_fraction", "family_size"}.issubset(ranking_df.columns)
    ):
        sample = ranking_df.sample(n=min(30, len(ranking_df)), random_state=42)
        n_contig_edge = pd.to_numeric(sample["n_contig_edge"], errors="coerce")
        family_size = pd.to_numeric(sample["family_size"], errors="coerce")
        recomputed = (n_contig_edge / family_size).round(4)
        reported = pd.to_numeric(sample["contig_edge_fraction"], errors="coerce").round(4)
        mismatch_mask = (recomputed - reported).abs() > FLOAT_TOLERANCE
        if mismatch_mask.any():
            bad = sample.loc[mismatch_mask, "gcf_id"].astype(str).tolist()
            errors.add(
                f"{ranking_path.name}: contig_edge_fraction does not match "
                f"n_contig_edge / family_size (within 4-decimal tolerance) for: "
                f"{', '.join(bad[:5])}"
            )

        # Cross-check against the shared bgc_repro_utils assertion, over
        # ALL 493 rows rather than just the 30-row sample above. This is
        # the same regression guard used inside scripts 03 and 05, run here
        # too so this validator and those scripts cannot silently drift
        # apart on what counts as a valid contig-edge fraction.
        try:
            assert_contig_edge_fraction_valid(ranking_df, ranking_path.name)
        except AssertionError as exc:
            errors.add(str(exc))

    # --- Checks 12-14: FAM_00017 spot-check ---------------------------------
    if ranking_df is not None:
        fam_00017 = get_family_row(ranking_df, "FAM_00017")
        if fam_00017 is None:
            errors.add(f"{ranking_path.name}: FAM_00017 not found")
        else:
            rank_val = fam_00017.get("rank")
            if pd.isna(rank_val) or int(rank_val) != FAM_00017_EXPECTED_RANK:
                errors.add(
                    f"{ranking_path.name}: FAM_00017 expected rank "
                    f"{FAM_00017_EXPECTED_RANK}, found {rank_val}"
                )

            cef_val = fam_00017.get("contig_edge_fraction")
            if pd.isna(cef_val) or abs(float(cef_val) - FAM_00017_EXPECTED_CONTIG_EDGE_FRACTION) > FLOAT_TOLERANCE:
                errors.add(
                    f"{ranking_path.name}: FAM_00017 expected contig_edge_fraction "
                    f"~{FAM_00017_EXPECTED_CONTIG_EDGE_FRACTION}, found {cef_val}"
                )

            if "gbk_specific_keyword_hit_count" in ranking_df.columns:
                kw_val = fam_00017.get("gbk_specific_keyword_hit_count")
                if pd.isna(kw_val) or int(kw_val) != FAM_00017_EXPECTED_SPECIFIC_KEYWORD_HITS:
                    errors.add(
                        f"{ranking_path.name}: FAM_00017 expected "
                        f"gbk_specific_keyword_hit_count == {FAM_00017_EXPECTED_SPECIFIC_KEYWORD_HITS}, "
                        f"found {kw_val}"
                    )
            # else: column does not exist in this package; check is skipped, per spec.

    # --- Check 15: FAM_00019 contig-edge fraction ---------------------------
    if ranking_df is not None:
        fam_00019 = get_family_row(ranking_df, "FAM_00019")
        if fam_00019 is None:
            errors.add(f"{ranking_path.name}: FAM_00019 not found")
        else:
            cef_val = fam_00019.get("contig_edge_fraction")
            if pd.isna(cef_val) or abs(float(cef_val) - FAM_00019_EXPECTED_CONTIG_EDGE_FRACTION) > FLOAT_TOLERANCE:
                errors.add(
                    f"{ranking_path.name}: FAM_00019 expected contig_edge_fraction "
                    f"~{FAM_00019_EXPECTED_CONTIG_EDGE_FRACTION}, found {cef_val}"
                )

    # --- Check 16: FAM_00481 contig-edge fraction, if present ---------------
    if ranking_df is not None:
        fam_00481 = get_family_row(ranking_df, "FAM_00481")
        if fam_00481 is not None:
            cef_val = fam_00481.get("contig_edge_fraction")
            if pd.isna(cef_val) or abs(float(cef_val) - FAM_00481_EXPECTED_CONTIG_EDGE_FRACTION) > FLOAT_TOLERANCE:
                errors.add(
                    f"{ranking_path.name}: FAM_00481 expected contig_edge_fraction "
                    f"~{FAM_00481_EXPECTED_CONTIG_EDGE_FRACTION}, found {cef_val}"
                )
        # else: FAM_00481 is not part of the 493-family candidate universe in
        # this package; check is skipped, per spec ("if present").

    # --- Checks 17-18: FAM_00512 exists, has 0 AMRFinder hits ---------------
    if amrfinder_summary_df is not None:
        fam_00512 = get_family_row(amrfinder_summary_df, "FAM_00512")
        if fam_00512 is None:
            errors.add(f"{amrfinder_summary_path.name}: FAM_00512 not found")
        else:
            hit_count = fam_00512.get("amrfinder_hit_count")
            if pd.isna(hit_count) or int(hit_count) != 0:
                errors.add(
                    f"{amrfinder_summary_path.name}: FAM_00512 expected "
                    f"amrfinder_hit_count == 0, found {hit_count}"
                )

    # --- Check 19: key_candidate_family_evidence_table has real rows -------
    if key_evidence_df is not None:
        present_ids = set(key_evidence_df.get("gcf_id", pd.Series(dtype=str)).astype(str))
        missing = EXPECTED_KEY_FAMILIES - present_ids
        if missing:
            errors.add(
                f"{key_evidence_path.name}: missing expected row(s) for: "
                f"{', '.join(sorted(missing))}"
            )

        # "Real rows" means the lookup actually resolved to data, not a
        # placeholder/not-found marker, where such a status column exists.
        if "key_family_lookup_status" in key_evidence_df.columns:
            for fam in sorted(EXPECTED_KEY_FAMILIES & present_ids):
                row = get_family_row(key_evidence_df, fam)
                status = str(row.get("key_family_lookup_status", "")).lower()
                if "not_found" in status or "missing" in status or "placeholder" in status:
                    errors.add(
                        f"{key_evidence_path.name}: {fam} has key_family_lookup_status "
                        f"'{row.get('key_family_lookup_status')}', which does not look like "
                        f"a real, resolved row"
                    )

    # --- Check 20: AMRFinder mapped hits only FAM_00104 / FAM_00693 ---------
    if amrfinder_summary_df is not None and "amrfinder_hit_count" in amrfinder_summary_df.columns:
        hit_count = pd.to_numeric(amrfinder_summary_df["amrfinder_hit_count"], errors="coerce")
        missing_hit_count_mask = hit_count.isna()
        if missing_hit_count_mask.any():
            bad_ids = amrfinder_summary_df.loc[missing_hit_count_mask, "gcf_id"].astype(str).tolist()
            errors.add(
                f"{amrfinder_summary_path.name}: {int(missing_hit_count_mask.sum())} row(s) "
                f"have a missing/non-numeric amrfinder_hit_count (e.g. {bad_ids[:5]}). "
                f"A missing hit count must not be silently treated as 0."
            )
        families_with_hits = set(amrfinder_summary_df.loc[hit_count.fillna(0) > 0, "gcf_id"].astype(str))
        unexpected = families_with_hits - EXPECTED_AMRFINDER_HIT_FAMILIES
        missing_expected = EXPECTED_AMRFINDER_HIT_FAMILIES - families_with_hits
        if unexpected:
            errors.add(
                f"{amrfinder_summary_path.name}: unexpected AMRFinder-positive family/families "
                f"(expected only {sorted(EXPECTED_AMRFINDER_HIT_FAMILIES)}): {sorted(unexpected)}"
            )
        if missing_expected:
            errors.add(
                f"{amrfinder_summary_path.name}: expected AMRFinder-positive family/families "
                f"not found with hits > 0: {sorted(missing_expected)}"
            )

        # Cross-check against the shared bgc_repro_utils assertion (which
        # also re-asserts GCF-ID normalization and specifically guards
        # against the historical FAM_00512 contradiction), so this
        # validator stays in sync with the same guard used inside script 04.
        try:
            assert_amrfinder_mapping_valid(amrfinder_summary_df, amrfinder_summary_path.name)
        except AssertionError as exc:
            errors.add(str(exc))

    # --- Check 21: Pfam status values are only the allowed set -------------
    for df, label, status_col in [
        (ranking_df, ranking_path.name, "pfam_screen_status"),
        (
            safe_read_tsv(pfam_coverage_path, errors) if pfam_coverage_path.is_file() else None,
            pfam_coverage_path.name,
            "pfam_screen_status",
        ),
    ]:
        if df is not None and status_col in df.columns:
            observed = set(df[status_col].dropna().astype(str).unique())
            invalid = observed - VALID_PFAM_STATUSES
            if invalid:
                errors.add(
                    f"{label}: column '{status_col}' has unexpected value(s) "
                    f"(allowed: {sorted(VALID_PFAM_STATUSES)}): {sorted(invalid)}"
                )

    # --- Check 22: no not_screened family is represented as ----------------
    # screened-negative evidence (i.e. pfam_resistance_signal_detected must
    # not be a concrete False/True for rows whose status is not_screened).
    if (
        ranking_df is not None
        and "pfam_screen_status" in ranking_df.columns
        and "pfam_resistance_signal_detected" in ranking_df.columns
    ):
        not_screened_mask = ranking_df["pfam_screen_status"].astype(str) == "not_screened"
        signal_col = ranking_df.loc[not_screened_mask, "pfam_resistance_signal_detected"]
        # A not_screened row must not carry a concrete boolean signal value;
        # it must be null/NaN (i.e. "unknown", not "screened and negative").
        concrete_mask = signal_col.notna()
        if concrete_mask.any():
            bad = ranking_df.loc[not_screened_mask].loc[concrete_mask, "gcf_id"].astype(str).tolist()
            errors.add(
                f"{ranking_path.name}: {len(bad)} family/families marked "
                f"pfam_screen_status == 'not_screened' but carry a concrete "
                f"pfam_resistance_signal_detected value (should be null/unknown), "
                f"e.g. {', '.join(bad[:5])}"
            )

    # Cross-check against the shared bgc_repro_utils assertion (also
    # validates that pfam_screen_status itself only contains allowed
    # values, and runs against pfam_screen_coverage_corrected.tsv too if
    # it exists), so this validator stays in sync with the same guard used
    # inside scripts 03 and 05.
    if ranking_df is not None:
        try:
            assert_no_false_pfam_zero_evidence(ranking_df, ranking_path.name)
        except AssertionError as exc:
            errors.add(str(exc))
    if pfam_coverage_path.is_file():
        pfam_coverage_df = safe_read_tsv(pfam_coverage_path, errors)
        if pfam_coverage_df is not None:
            try:
                assert_no_false_pfam_zero_evidence(pfam_coverage_df, pfam_coverage_path.name)
            except AssertionError as exc:
                errors.add(str(exc))

    # --- Check 23: upstream_number_verification.tsv, if present, must not --
    # contain unexplained MISMATCH rows.
    if upstream_verification_path.is_file():
        verification_df = safe_read_tsv(upstream_verification_path, errors)
        if verification_df is not None:
            if "status" not in verification_df.columns:
                errors.add(
                    f"{upstream_verification_path.name}: missing expected 'status' column"
                )
            else:
                mismatch_rows = verification_df[verification_df["status"].astype(str) == "MISMATCH"]
                if len(mismatch_rows) > 0:
                    metric_col = "metric" if "metric" in verification_df.columns else verification_df.columns[0]
                    bad_metrics = mismatch_rows[metric_col].astype(str).tolist()
                    errors.add(
                        f"{upstream_verification_path.name}: contains unexplained MISMATCH "
                        f"row(s) for metric(s): {', '.join(bad_metrics)}"
                    )
    # else: file does not exist in this package; check is skipped, per spec.

    errors.report_and_exit()


if __name__ == "__main__":
    main()
