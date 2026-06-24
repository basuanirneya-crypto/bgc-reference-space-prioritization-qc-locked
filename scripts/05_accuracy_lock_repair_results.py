#!/usr/bin/env python3
"""
05_accuracy_lock_repair_results.py

Recompute and verify the derived scoring columns of the v3 accuracy-locked
candidate ranking table (results/tables/corrected_candidate_ranking_all_493.tsv)
from its own base columns.

WHAT THIS SCRIPT IS, AND IS NOT
--------------------------------
This is NOT a from-scratch regeneration of the v3 accuracy-lock repair pass
described in WORKFLOW.md ("Accuracy-locked results and repair pass"). That
repair pass's original input package (corrected_step03_step04_results_package.zip)
is not committed to this repository, so a true end-to-end regeneration is not
possible from committed files alone.

What IS possible, and what this script does, is reverse-engineer and verify
the scoring formula that the repair pass used to derive `total_priority_score`,
`contig_edge_penalty`, `gbk_keyword_score`, and `priority_class` from columns
that are themselves already present in the committed, locked
corrected_candidate_ranking_all_493.tsv. This was determined empirically by
comparing committed column values against candidate formulas until an exact
match (zero residual) was found across all 493 rows:

    gbk_keyword_score    = gbk_specific_keyword_hit_count * 2.0
                          + gbk_generic_keyword_hit_count * 0.5

    contig_edge_penalty  = contig_edge_fraction * 3.0

    amrfinder_bonus       = 5.0 if amrfinder_hit_count > 0 else 0.0

    total_priority_score = pfam_score_used_for_ranking
                          + gbk_keyword_score
                          - contig_edge_penalty
                          + amrfinder_bonus

    priority_class        = "High"      if total_priority_score >= 8
                           = "Medium"    if 3 <= total_priority_score < 8
                           = "Low"       if 0 <= total_priority_score < 3
                           = "Penalised" if total_priority_score < 0

IMPORTANT LIMITATION — rank ordering is NOT reproduced here.
The exact tie-breaking rule used to assign `rank` among families with equal
`total_priority_score` could not be reverse-engineered from the columns
committed to this repository (multiple plausible tie-break rules — by
family_size, by family_numeric, by original row order — were tested and none
reproduced the committed `rank` column exactly). This script therefore
verifies the *scoring formula* only. It does not recompute or assert
anything about `rank`, and it does not claim the produced scores would sort
into the same order as the committed `rank` column for tied scores.

This script does not call BiG-SCAPE, AMRFinderPlus, or any external tool,
requires no internet access, and does not modify any committed file. It
reads results/tables/corrected_candidate_ranking_all_493.tsv, recomputes the
derived columns above into memory, compares them against the committed
values, and writes a verification report to
results/tables/scoring_formula_recomputation_check.tsv (a new file; existing
committed tables are never overwritten).

Usage (run from the repository root):

    python scripts/05_accuracy_lock_repair_results.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bgc_repro_utils import (  # noqa: E402
    assert_normalized_gcf_ids,
    assert_contig_edge_fraction_valid,
    assert_no_false_pfam_zero_evidence,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
TABLES_DIR = REPO_ROOT / "results" / "tables"
RANKING_PATH = TABLES_DIR / "corrected_candidate_ranking_all_493.tsv"
REPORT_PATH = TABLES_DIR / "scoring_formula_recomputation_check.tsv"

FLOAT_TOLERANCE = 0.0001

GBK_SPECIFIC_WEIGHT = 2.0
GBK_GENERIC_WEIGHT = 0.5
CONTIG_EDGE_PENALTY_WEIGHT = 3.0
AMRFINDER_BONUS = 5.0

HIGH_THRESHOLD = 8.0
MEDIUM_THRESHOLD = 3.0
LOW_THRESHOLD = 0.0


def classify_priority(score: float) -> str:
    if score >= HIGH_THRESHOLD:
        return "High"
    if score >= MEDIUM_THRESHOLD:
        return "Medium"
    if score >= LOW_THRESHOLD:
        return "Low"
    return "Penalised"


def main() -> int:
    if not RANKING_PATH.is_file():
        print(f"ERROR: required input not found: {RANKING_PATH.relative_to(REPO_ROOT)}")
        print("This script recomputes scoring columns from the committed ranking")
        print("table; it cannot run without it. See WORKFLOW.md, 'Accuracy-locked")
        print("results and repair pass', for why a full from-raw-data regeneration")
        print("script is not provided.")
        return 1

    df = pd.read_csv(RANKING_PATH, sep="\t")

    required_cols = [
        "gcf_id",
        "gbk_specific_keyword_hit_count",
        "gbk_generic_keyword_hit_count",
        "gbk_keyword_score",
        "contig_edge_fraction",
        "contig_edge_penalty",
        "amrfinder_hit_count",
        "pfam_score_used_for_ranking",
        "total_priority_score",
        "priority_class",
    ]
    missing_cols = [c for c in required_cols if c not in df.columns]
    if missing_cols:
        print(f"ERROR: {RANKING_PATH.name} is missing expected column(s): {missing_cols}")
        print("Cannot recompute the scoring formula without these columns.")
        return 1

    # --- Pre-flight regression guards -------------------------------------
    # Before recomputing anything, make sure the input table itself has not
    # regressed on the bugs this whole repository's history has already
    # fixed once. There is no point verifying a scoring formula built on
    # top of un-normalized IDs or an out-of-range contig-edge fraction.
    try:
        assert_normalized_gcf_ids(df, RANKING_PATH.name)
        assert_contig_edge_fraction_valid(df, RANKING_PATH.name)
        assert_no_false_pfam_zero_evidence(df, RANKING_PATH.name)
    except AssertionError as exc:
        print(f"ERROR: pre-flight regression check failed before scoring-formula "
              f"recomputation could even start: {exc}")
        return 1

    recomputed = pd.DataFrame()
    recomputed["gcf_id"] = df["gcf_id"]

    recomputed["gbk_keyword_score_recomputed"] = (
        df["gbk_specific_keyword_hit_count"] * GBK_SPECIFIC_WEIGHT
        + df["gbk_generic_keyword_hit_count"] * GBK_GENERIC_WEIGHT
    )
    recomputed["contig_edge_penalty_recomputed"] = (
        df["contig_edge_fraction"] * CONTIG_EDGE_PENALTY_WEIGHT
    )
    amrfinder_bonus = (df["amrfinder_hit_count"] > 0).astype(float) * AMRFINDER_BONUS
    recomputed["total_priority_score_recomputed"] = (
        df["pfam_score_used_for_ranking"]
        + recomputed["gbk_keyword_score_recomputed"]
        - recomputed["contig_edge_penalty_recomputed"]
        + amrfinder_bonus
    )
    recomputed["priority_class_recomputed"] = recomputed[
        "total_priority_score_recomputed"
    ].apply(classify_priority)

    # --- Compare recomputed values against committed values ---------------
    report_rows = []
    n_mismatches = 0

    comparisons = [
        ("gbk_keyword_score", "gbk_keyword_score_recomputed", "numeric"),
        ("contig_edge_penalty", "contig_edge_penalty_recomputed", "numeric"),
        ("total_priority_score", "total_priority_score_recomputed", "numeric"),
        ("priority_class", "priority_class_recomputed", "exact"),
    ]

    for committed_col, recomputed_col, kind in comparisons:
        committed_vals = df[committed_col]
        recomputed_vals = recomputed[recomputed_col]

        if kind == "numeric":
            mismatch_mask = (
                pd.to_numeric(committed_vals, errors="coerce").round(4)
                - pd.to_numeric(recomputed_vals, errors="coerce").round(4)
            ).abs() > FLOAT_TOLERANCE
        else:
            mismatch_mask = committed_vals.astype(str) != recomputed_vals.astype(str)

        n_col_mismatches = int(mismatch_mask.sum())
        n_mismatches += n_col_mismatches

        report_rows.append(
            {
                "column": committed_col,
                "n_rows_checked": len(df),
                "n_mismatches": n_col_mismatches,
                "status": "MATCH" if n_col_mismatches == 0 else "MISMATCH",
                "example_mismatched_gcf_ids": (
                    ", ".join(df.loc[mismatch_mask, "gcf_id"].astype(str).head(5).tolist())
                    if n_col_mismatches > 0
                    else ""
                ),
            }
        )

    report_rows.append(
        {
            "column": "rank",
            "n_rows_checked": len(df),
            "n_mismatches": -1,
            "status": "NOT_VERIFIABLE",
            "example_mismatched_gcf_ids": (
                "Tie-break rule for rank among equal total_priority_score values "
                "could not be reverse-engineered from committed columns; rank is "
                "not recomputed or asserted by this script."
            ),
        }
    )

    report_df = pd.DataFrame(report_rows)
    report_df.to_csv(REPORT_PATH, sep="\t", index=False)

    print(f"Recomputation source: {RANKING_PATH.relative_to(REPO_ROOT)}")
    print(f"Report written to:    {REPORT_PATH.relative_to(REPO_ROOT)}")
    print()
    print(report_df.to_string(index=False))
    print()

    if n_mismatches == 0:
        print(
            "All recomputed scoring columns (gbk_keyword_score, contig_edge_penalty, "
            "total_priority_score, priority_class) exactly match the committed "
            "values in corrected_candidate_ranking_all_493.tsv."
        )
        print(
            "NOTE: 'rank' is intentionally not verified here -- see the script "
            "docstring and WORKFLOW.md for why the tie-break rule is not "
            "reproducible from committed data alone."
        )
        return 0
    else:
        print(f"FAILED: {n_mismatches} recomputed value(s) did not match committed values.")
        return 1


if __name__ == "__main__":
    sys.exit(main())
