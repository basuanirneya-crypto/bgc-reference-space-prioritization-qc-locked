"""
bgc_repro_utils.py

Shared helper functions for GCF/family-ID normalization and regression-guard
assertions, used across scripts/03, scripts/04, scripts/05, and
scripts/validate_v3_accuracy_locked_results.py.

This module exists so that the historical bugs documented in
WORKFLOW.md ("Accuracy-locked results and repair pass") --

    - the contig_edge_fraction raw-count bug
    - the family-ID normalization bug
    - mis-mapped AMRFinder hits (e.g. the FAM_00512 beta-lactamase
      contradiction fixed earlier in this repository's history)
    - Pfam "not_screened" being silently treated as "screened negative"

-- cannot be silently reintroduced by future edits to any script in this
repository. Each assertion function below raises a plain AssertionError
with a specific, actionable message identifying the offending table and
rows/columns; none of them coerce missing or ambiguous evidence to a
default value.

These functions are pure / read-only: they inspect a DataFrame and either
return a normalized value/Series or raise. They never write to disk and
never take an absolute path.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

# A locked, final-results gcf_id must look exactly like FAM_00017.
GCF_ID_PATTERN = re.compile(r"^FAM_\d{5}$")

# The only families in the current accuracy-locked results that are allowed
# to have AMRFinder hits. If this set ever needs to change, it should change
# here deliberately, with a comment explaining why -- not silently drift.
EXPECTED_AMRFINDER_HIT_FAMILIES = {"FAM_00104", "FAM_00693"}

# The only Pfam screening status values this pipeline produces. "screened"
# and "not_screened" are produced by the current scripts/tables;
# "not_available" is accepted for upstream tables that may not carry a
# Pfam screen at all (e.g. a table that predates Pfam screening).
VALID_PFAM_STATUSES = {"screened", "not_screened", "not_available"}

FLOAT_TOLERANCE = 1e-4


# ---------------------------------------------------------------------------
# ID normalization
# ---------------------------------------------------------------------------

def normalise_family_id(x) -> str:
    """
    Normalize any GCF/family identifier to the canonical FAM_00000 form
    (FAM_ + 5-digit zero-padded number).

    Accepts bare numbers, numeric strings, "FAM_17", "FAM_00017", "fam17",
    "17.0", etc. -- anything containing a single integer family number.

    Returns the input coerced to str, unchanged, if no integer can be
    extracted (so the caller can detect and handle a genuinely
    unparseable ID rather than have it silently disappear).

    This must be called on every gcf_id / family_id column BEFORE any
    join, merge, or lookup across tables, so that inconsistently formatted
    IDs from different upstream tables actually match each other. This is
    the fix for the family-ID normalization bug documented in WORKFLOW.md.
    """
    if pd.isna(x):
        return str(x)
    s = str(x).strip()
    match = re.search(r"(\d+)", s)
    if not match:
        return s
    return f"FAM_{int(match.group(1)):05d}"


def family_numeric(x) -> float:
    """
    Extract the bare integer family number from any GCF/family identifier
    (e.g. "FAM_00017" -> 17, "17" -> 17, 17.0 -> 17).

    Returns np.nan if no integer can be extracted, rather than raising,
    so it is safe to use inside a pandas .apply() over a mixed-quality
    column -- but the caller should check for nan afterward rather than
    assume every row parsed.
    """
    if pd.isna(x):
        return np.nan
    s = str(x).strip()
    match = re.search(r"(\d+)", s)
    return int(match.group(1)) if match else np.nan


# ---------------------------------------------------------------------------
# Regression-guard assertions
# ---------------------------------------------------------------------------

def assert_normalized_gcf_ids(df: pd.DataFrame, table_name: str, column: str = "gcf_id") -> None:
    """
    Assert that every value in `column` is already in the canonical
    FAM_00000 form. Raises AssertionError naming the table, column, and
    the first few offending values if not.

    This is the regression guard for the family-ID normalization bug: if
    a future script writes un-normalized IDs (e.g. "FAM_17", "17",
    "fam_017") into a table that is meant to hold final/locked GCF IDs,
    this assertion catches it immediately instead of letting a silent
    join failure or duplicate-family bug propagate downstream.
    """
    if column not in df.columns:
        raise AssertionError(
            f"{table_name}: expected a '{column}' column to validate GCF-ID "
            f"normalization, but it is missing. Columns present: "
            f"{list(df.columns)}"
        )

    values = df[column].astype(str)
    bad_mask = ~values.str.match(GCF_ID_PATTERN)
    if bad_mask.any():
        bad_values = values[bad_mask].unique().tolist()
        preview = ", ".join(bad_values[:5])
        more = f" (+{len(bad_values) - 5} more distinct value(s))" if len(bad_values) > 5 else ""
        raise AssertionError(
            f"{table_name}: column '{column}' has {int(bad_mask.sum())} row(s) with "
            f"non-normalized GCF ID(s) not matching ^FAM_\\d{{5}}$: {preview}{more}. "
            f"Call normalise_family_id() on this column before using it for any "
            f"join, merge, or lookup."
        )


def assert_contig_edge_fraction_valid(
    df: pd.DataFrame,
    table_name: str,
    n_contig_edge_col: str = "n_contig_edge",
    fraction_col: str = "contig_edge_fraction",
    family_size_col: str = "family_size",
) -> None:
    """
    Assert that a table computing contig-edge values keeps BOTH the raw
    count (`n_contig_edge_col`) and the derived fraction (`fraction_col`),
    and that the derived fraction is internally consistent and bounded:

        - both columns must exist (a table must never carry only the
          fraction and silently drop the raw count, or vice versa)
        - 0 <= contig_edge_fraction <= 1 for every row
        - n_contig_edge <= family_size for every row
        - contig_edge_fraction == n_contig_edge / family_size, within a
          4-decimal rounding tolerance, for every row where family_size > 0

    This is the regression guard for the contig_edge_fraction raw-count
    bug: an upstream table previously had a column literally named
    contig_edge_fraction that actually held raw counts (sometimes greater
    than 1), which silently broke any threshold logic downstream (e.g.
    "low contig-edge burden if fraction <= 0.25"). This assertion makes
    that class of bug impossible to reintroduce unnoticed.
    """
    for col in (n_contig_edge_col, fraction_col, family_size_col):
        if col not in df.columns:
            raise AssertionError(
                f"{table_name}: expected column '{col}' for contig-edge "
                f"validation, but it is missing. A table that computes "
                f"contig-edge values must keep both '{n_contig_edge_col}' "
                f"(raw count) and '{fraction_col}' (derived fraction) -- "
                f"never only one of them."
            )

    n_contig_edge = pd.to_numeric(df[n_contig_edge_col], errors="coerce")
    fraction = pd.to_numeric(df[fraction_col], errors="coerce")
    family_size = pd.to_numeric(df[family_size_col], errors="coerce")

    nan_mask = n_contig_edge.isna() | fraction.isna() | family_size.isna()
    if nan_mask.any():
        raise AssertionError(
            f"{table_name}: {int(nan_mask.sum())} row(s) have a non-numeric or "
            f"missing value in '{n_contig_edge_col}', '{fraction_col}', or "
            f"'{family_size_col}'. Missing contig-edge evidence must not be "
            f"silently coerced to 0 or dropped; investigate these rows."
        )

    out_of_range_mask = (fraction < 0) | (fraction > 1)
    if out_of_range_mask.any():
        bad_idx = df.index[out_of_range_mask][:5].tolist()
        raise AssertionError(
            f"{table_name}: column '{fraction_col}' has "
            f"{int(out_of_range_mask.sum())} row(s) outside the valid range "
            f"[0, 1] (e.g. row(s) {bad_idx}). This is the signature of the "
            f"raw-count-mislabeled-as-fraction bug -- check whether "
            f"'{fraction_col}' actually holds a raw count."
        )

    exceeds_size_mask = n_contig_edge > family_size
    if exceeds_size_mask.any():
        bad_idx = df.index[exceeds_size_mask][:5].tolist()
        raise AssertionError(
            f"{table_name}: column '{n_contig_edge_col}' exceeds "
            f"'{family_size_col}' for {int(exceeds_size_mask.sum())} row(s) "
            f"(e.g. row(s) {bad_idx}). A family cannot have more contig-edge "
            f"members than its total size."
        )

    nonzero_size_mask = family_size > 0
    expected_fraction = (n_contig_edge / family_size).round(4)
    actual_fraction = fraction.round(4)
    inconsistent_mask = nonzero_size_mask & (
        (expected_fraction - actual_fraction).abs() > FLOAT_TOLERANCE
    )
    if inconsistent_mask.any():
        bad_idx = df.index[inconsistent_mask][:5].tolist()
        raise AssertionError(
            f"{table_name}: '{fraction_col}' does not equal "
            f"'{n_contig_edge_col}' / '{family_size_col}' (within 4-decimal "
            f"tolerance) for {int(inconsistent_mask.sum())} row(s) "
            f"(e.g. row(s) {bad_idx})."
        )


def assert_no_false_pfam_zero_evidence(
    df: pd.DataFrame,
    table_name: str,
    status_col: str = "pfam_screen_status",
    signal_col: str = "pfam_resistance_signal_detected",
) -> None:
    """
    Assert that Pfam screening status values are restricted to the allowed
    set {"screened", "not_screened", "not_available"}, and that no row
    marked "not_screened" (or "not_available") carries a concrete
    resistance-signal value (e.g. False) in `signal_col` -- because a
    concrete False there would silently misrepresent "we never screened
    this family" as "we screened this family and found nothing."

    A "not_screened"/"not_available" row must have a null/NaN value in
    `signal_col`. Only "screened" rows may carry a concrete True/False.

    If `status_col` is missing entirely, this function does nothing (some
    older/simpler tables may not carry a Pfam screen at all); but if the
    column IS present, every value in it must be one of the allowed
    statuses and the screened/not-screened-vs-evidence rule must hold.
    """
    if status_col not in df.columns:
        return

    observed_statuses = set(df[status_col].dropna().astype(str).unique())
    invalid_statuses = observed_statuses - VALID_PFAM_STATUSES
    if invalid_statuses:
        raise AssertionError(
            f"{table_name}: column '{status_col}' contains value(s) outside "
            f"the allowed set {sorted(VALID_PFAM_STATUSES)}: "
            f"{sorted(invalid_statuses)}."
        )

    if signal_col not in df.columns:
        # No signal column to cross-check against; status values alone are
        # already validated above.
        return

    not_screened_mask = df[status_col].astype(str).isin({"not_screened", "not_available"})
    concrete_signal_mask = df[signal_col].notna()
    false_negative_mask = not_screened_mask & concrete_signal_mask
    if false_negative_mask.any():
        bad_ids = (
            df.loc[false_negative_mask, "gcf_id"].astype(str).tolist()
            if "gcf_id" in df.columns
            else df.index[false_negative_mask][:5].tolist()
        )
        raise AssertionError(
            f"{table_name}: {int(false_negative_mask.sum())} row(s) are marked "
            f"'{status_col}' in {{'not_screened', 'not_available'}} but carry a "
            f"concrete (non-null) value in '{signal_col}'. A family that was "
            f"never screened must not be represented as screened-negative. "
            f"Affected: {', '.join(bad_ids[:5])}"
        )


def assert_amrfinder_mapping_valid(
    df: pd.DataFrame,
    table_name: str = "amrfinder table",
    gcf_id_col: str = "gcf_id",
    hit_count_col: str = "amrfinder_hit_count",
    expected_hit_families: set[str] | None = None,
) -> None:
    """
    Assert that AMRFinder-positive families in a per-GCF summary table are
    exactly the expected set (default: {FAM_00104, FAM_00693}), and that
    GCF IDs are already normalized before this check runs.

    This is the regression guard for the historical AMRFinder GCF-mapping
    bug (the FAM_00512 / class A beta-lactamase contradiction): it ensures
    a future edit cannot silently reattach an AMRFinder hit to the wrong
    family without an explicit, deliberate update to
    `expected_hit_families`.

    Pass `expected_hit_families=None` to use the module default
    (EXPECTED_AMRFINDER_HIT_FAMILIES). If you are validating a table from
    a genuinely different AMRFinder run with different real hits, pass the
    correct set explicitly -- do not silently relax this check.
    """
    if expected_hit_families is None:
        expected_hit_families = EXPECTED_AMRFINDER_HIT_FAMILIES

    for col in (gcf_id_col, hit_count_col):
        if col not in df.columns:
            raise AssertionError(
                f"{table_name}: expected column '{col}' for AMRFinder mapping "
                f"validation, but it is missing."
            )

    # GCF IDs must already be normalized -- this check piggybacks on
    # assert_normalized_gcf_ids so the two bugs (ID drift and mis-mapping)
    # cannot mask each other.
    assert_normalized_gcf_ids(df, table_name, column=gcf_id_col)

    hit_count = pd.to_numeric(df[hit_count_col], errors="coerce")
    if hit_count.isna().any():
        bad_idx = df.index[hit_count.isna()][:5].tolist()
        raise AssertionError(
            f"{table_name}: column '{hit_count_col}' has non-numeric/missing "
            f"value(s) for row(s) {bad_idx}. A missing hit count must not be "
            f"silently coerced to 0 -- investigate before treating it as "
            f"AMRFinder-negative."
        )

    families_with_hits = set(df.loc[hit_count > 0, gcf_id_col].astype(str))
    unexpected = families_with_hits - expected_hit_families
    missing_expected = expected_hit_families - families_with_hits

    if unexpected:
        raise AssertionError(
            f"{table_name}: unexpected AMRFinder-positive family/families "
            f"{sorted(unexpected)} (expected only {sorted(expected_hit_families)}). "
            f"If this is a deliberate, real change in the underlying AMRFinder "
            f"run, update expected_hit_families explicitly; do not silently "
            f"accept a new mapping."
        )
    if missing_expected:
        raise AssertionError(
            f"{table_name}: expected AMRFinder-positive family/families "
            f"{sorted(missing_expected)} were not found with "
            f"{hit_count_col} > 0."
        )

    # Specifically guard against the historical contradiction: FAM_00512
    # must never carry the beta-lactamase / any AMRFinder hit unless a raw
    # AMRFinder TSV row directly supports it (i.e. unless FAM_00512 is
    # explicitly added to expected_hit_families by the caller).
    if "FAM_00512" not in expected_hit_families:
        fam_00512_rows = df.loc[df[gcf_id_col].astype(str) == "FAM_00512"]
        if not fam_00512_rows.empty:
            fam_00512_hits = pd.to_numeric(
                fam_00512_rows[hit_count_col], errors="coerce"
            )
            if (fam_00512_hits > 0).any():
                raise AssertionError(
                    f"{table_name}: FAM_00512 has {hit_count_col} > 0, but "
                    f"FAM_00512 is not in expected_hit_families. This is "
                    f"exactly the historical FAM_00512 beta-lactamase "
                    f"contradiction this assertion exists to prevent -- do "
                    f"not silently accept it; verify against the raw "
                    f"AMRFinder TSV before treating FAM_00512 as "
                    f"AMRFinder-positive."
                )
