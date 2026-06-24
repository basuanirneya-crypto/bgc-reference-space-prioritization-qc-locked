"""
03_gcf_novelty_scoring_and_prioritization.py

Filter, score, and rank novel GCFs from BiG-SCAPE output.
Performs preliminary self-resistance screening at two levels:
  1. Pfam-domain level (from pfam_profiles TSV)
  2. GBK annotation keyword level (from representative antiSMASH GBK files)

Exports a candidate GCF protein FASTA for AMRFinderPlus (Step 4).

Usage:
    python scripts/03_gcf_novelty_scoring_and_prioritization.py

All paths and settings are configured in the CONFIG block below.

USER-CONFIGURABLE: the input TSV file names depend on your BiG-SCAPE
version and any prior post-processing. Adjust INPUT_FILES below if your
filenames differ.
"""

import glob
import re
import shutil
import sqlite3
import sys
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bgc_repro_utils import (  # noqa: E402
    normalise_family_id,
    family_numeric,
    assert_normalized_gcf_ids,
    assert_contig_edge_fraction_valid,
    assert_no_false_pfam_zero_evidence,
)

# =============================================================================
# CONFIG — edit these paths for your environment
# =============================================================================

# Directory to search for BiG-SCAPE output TSV files.
# USER-CONFIGURABLE: adjust to wherever your BiG-SCAPE TSV outputs live.
BIGSCAPE_TSV_DIR = Path("results/bigscape_output")

# Directory containing dereplicated antiSMASH .gbk region files
# (used for extracting CDS proteins and GBK keyword screening).
BGC_DIR = Path("data/clean_bgcs_regions")

# BiG-SCAPE SQLite .db file (for CDS FASTA export via SQL).
# Set to None to fall back to GBK file parsing.
# USER-CONFIGURABLE: set to the actual .db path if available.
BIGSCAPE_DB = None  # e.g. Path("results/bigscape_output/batch_001/bigscape.db")

# Where to write all outputs from this step.
RESULTS_DIR = Path("results/gcf_prioritization")

# Maximum number of candidate GCFs to shortlist.
TOP_N = 50

# Biosynthetic classes that earn the highest priority score.
HIGH_PRIORITY_CLASSES = ["nrps", "pks", "ripp"]

# =============================================================================
# Pfam resistance-associated domain definitions
# Add or remove entries as appropriate for your analysis.
# =============================================================================
PFAM_RESISTANCE_FLAGS = {
    "PF00005": ("ABC transporter ATP-binding domain", "export/efflux", 1.0,
                "Generic ABC transporter; weak alone"),
    "PF00664": ("ABC transporter transmembrane domain", "export/efflux", 1.0,
                "Generic ABC transporter; weak alone"),
    "PF00528": ("ABC transporter permease/substrate-binding transport component", "export/efflux", 1.0,
                "Generic transport feature; weak alone"),
    "PF01061": ("ABC-2 type transporter membrane domain", "export/efflux", 1.0,
                "Possible secondary-metabolite export; preliminary"),
    "PF07690": ("Major facilitator superfamily transporter", "export/efflux", 1.0,
                "Possible efflux transporter; preliminary"),
    "PF00892": ("EamA-like transporter domain", "export/efflux", 1.0,
                "Possible transporter/efflux feature; preliminary"),
    "PF00583": ("Acetyltransferase/GNAT-like domain", "drug modification/detoxification", 1.5,
                "Could represent compound modification; requires sequence validation"),
    "PF00561": ("Alpha/beta hydrolase", "drug inactivation/detoxification", 0.75,
                "Generic hydrolase; weak without database hit"),
    "PF00067": ("Cytochrome P450", "detoxification/tailoring", 0.75,
                "Tailoring/detox enzyme; not resistance by itself"),
    "PF00440": ("TetR-like HTH regulator", "resistance-associated regulation", 0.5,
                "Regulatory domain often near transport/resistance loci; weak alone"),
    "PF05147": ("Lanthipeptide cyclase LanC-like", "RiPP immunity/export context", 1.5,
                "RiPP-associated context; check for immunity/export genes"),
}

BIOSYNTHETIC_PFAMS = {
    "PF00501": "NRPS adenylation / AMP-binding",
    "PF00668": "NRPS condensation",
    "PF00550": "PCP/ACP carrier protein",
    "PF13193": "AMP-binding-like",
    "PF00109": "PKS ketosynthase",
    "PF02801": "PKS ketosynthase C-terminal",
    "PF00698": "PKS acyltransferase",
    "PF08240": "PKS ketoreductase-like",
    "PF00348": "terpene/polyprenyl synthase-related",
    "PF00494": "squalene/phytoene synthase-like terpene domain",
    "PF00403": "YcaO/RiPP azoline-forming domain",
    "PF05147": "LanC-like RiPP maturation",
}

# GBK annotation keyword screen — strong signals
STRONG_RESISTANCE_KEYWORDS = {
    "immunity_or_self_protection": [
        "immunity", "self-protection", "protection protein",
        "bacteriocin immunity", "lantibiotic immunity",
    ],
    "target_modification": [
        "rrna methyltransferase", "trna methyltransferase",
        "erm", "cfr", "methylase", "target modification",
    ],
    "duplicated_essential_target_candidate": [
        "dna gyrase", "topoisomerase", "rna polymerase",
        "dihydrofolate reductase", "dihydropteroate synthase",
        "fabI", "enoyl-acyl carrier protein reductase",
        "murA", "mur ligase", "d-alanine--d-alanine ligase",
        "isoleucyl-trna synthetase", "ileS",
    ],
}

# GBK annotation keyword screen — broad/weak signals
BROAD_RESISTANCE_KEYWORDS = {
    "export_efflux_transport": [
        "abc transporter", "abc-type", "atp-binding cassette",
        "atp-binding protein", "permease", "transporter",
        "efflux", "exporter", "mfs", "major facilitator",
        "rnd", "mate transporter", "membrane protein",
    ],
    "drug_or_scaffold_modification_enzyme": [
        "acetyltransferase", "phosphotransferase", "adenylyltransferase",
        "nucleotidyltransferase", "glycosyltransferase",
        "methyltransferase", "sulfotransferase", "acyltransferase",
    ],
    "detoxification_or_redox_context": [
        "oxidoreductase", "dehydrogenase", "monooxygenase",
        "dioxygenase", "cytochrome p450", "p450",
        "flavin", "fmn", "fad", "short-chain dehydrogenase",
    ],
    "hydrolysis_or_inactivation_context": [
        "hydrolase", "esterase", "beta-lactamase",
        "peptidase", "amidase", "lactonase",
    ],
    "resistance_associated_regulation": [
        "tetR", "marR", "luxR", "lysR", "araC",
        "transcriptional regulator", "response regulator",
        "two-component", "sensor kinase",
    ],
}

# =============================================================================
# END CONFIG
# =============================================================================


# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

def as_bool_series(s: pd.Series) -> pd.Series:
    return s.astype(str).str.lower().isin(["true", "1", "yes", "y"])


def safe_numeric(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce")


def clean_text(x) -> str:
    return "" if pd.isna(x) else str(x)


def fam_label(x) -> str:
    """Normalize a family identifier to FAM_00000 form.

    Thin wrapper around bgc_repro_utils.normalise_family_id, kept under
    this name because it is used as the canonical "family_label" column
    throughout this script. Any join, merge, or .isin() lookup on a
    family/GCF ID column in this script MUST go through this function (or
    normalise_family_id directly) first -- this is the fix for the
    historical family-ID normalization bug.
    """
    return normalise_family_id(x)


def fam_num(x):
    """Extract the bare integer family number. Thin wrapper around
    bgc_repro_utils.family_numeric, kept under this name for the existing
    'family_numeric' column-population call sites in this script."""
    return family_numeric(x)


def find_file(search_root: Path, pattern: str) -> Path | None:
    hits = [p for p in search_root.rglob(pattern) if not p.name.endswith(".ipynb")]
    if not hits:
        return None
    return sorted(hits, key=lambda p: (len(str(p)), str(p)))[0]


# ---------------------------------------------------------------------------
# Step A: Load and filter BiG-SCAPE GCF tables
# ---------------------------------------------------------------------------

def load_gcf_tables(tsv_dir: Path) -> dict:
    tables = {}
    search_root = tsv_dir if tsv_dir.exists() else Path(".")

    for key, pattern in [
        ("families", "families_summary*.tsv"),
        ("novel", "novel_families_ranked*.tsv"),
        ("pfam", "pfam_profiles_top_novel*.tsv"),
        ("strain", "strain_distribution*.tsv"),
    ]:
        p = find_file(search_root, pattern)
        tables[key] = pd.read_csv(p, sep="\t") if p else None
        print(f"  {key}: {p or 'NOT FOUND'}")

    return tables


def filter_novel_gcfs(novel: pd.DataFrame) -> pd.DataFrame:
    df = novel.copy()
    if "status" in df.columns:
        df = df[df["status"].astype(str).str.lower().eq("novel")]
    if "artifact_suspect" in df.columns:
        df = df[~as_bool_series(df["artifact_suspect"])]
    if "all_contig_edge" in df.columns:
        df = df[~as_bool_series(df["all_contig_edge"])]

    df["size"] = safe_numeric(df.get("size", np.nan))

    # Do NOT silently coerce a missing n_contig_edge to 0 -- a missing raw
    # count is different from a genuine 0, and treating it as 0 would
    # silently manufacture "non-contig-edge" evidence for a family that was
    # simply never reported. Flag rows where the source data is missing the
    # raw count entirely, and only fillna(0) for rows where the column
    # exists but a specific cell is NaN due to upstream sparsity that has
    # already been triaged (kept narrow and explicit, not blanket).
    if "n_contig_edge" not in df.columns:
        raise AssertionError(
            "filter_novel_gcfs: input table has no 'n_contig_edge' column at "
            "all. A contig-edge raw count must be present upstream before "
            "this function can compute contig_edge_fraction; refusing to "
            "manufacture it as all-zero."
        )
    df["n_contig_edge"] = safe_numeric(df["n_contig_edge"])
    missing_n_contig_edge = df["n_contig_edge"].isna() & df["size"].notna()
    if missing_n_contig_edge.any():
        raise AssertionError(
            f"filter_novel_gcfs: {int(missing_n_contig_edge.sum())} row(s) have "
            f"a missing/non-numeric n_contig_edge value despite a known "
            f"family size. Investigate these rows rather than silently "
            f"treating the missing count as 0."
        )

    df["contig_edge_fraction"] = df["n_contig_edge"] / df["size"].replace(0, np.nan)

    # Regression guard: keep both n_contig_edge and contig_edge_fraction,
    # and make sure the derived fraction is bounded and internally
    # consistent with n_contig_edge / size before this table is used
    # downstream. Rows with size == 0 (and therefore a NaN fraction) are
    # excluded from this check, since a zero-size family has no valid
    # contig-edge fraction to validate.
    checkable = df[df["size"].fillna(0) > 0].rename(columns={"size": "family_size"})
    if not checkable.empty:
        assert_contig_edge_fraction_valid(checkable, "filter_novel_gcfs() output (novel, non-artifact GCFs)")

    return df


def biosynthetic_interest_score(row) -> tuple[float, str]:
    txt = (
        clean_text(row.get("dominant_category", "")) + " " +
        clean_text(row.get("dominant_product", ""))
    ).lower()
    score = 0.0
    reasons = []

    if any(x in txt for x in HIGH_PRIORITY_CLASSES):
        score += 3
        reasons.append("NRPS/PKS/RiPP-like biosynthetic class")
    if "." in clean_text(row.get("dominant_category", "")) or "." in clean_text(row.get("dominant_product", "")):
        score += 1
        reasons.append("hybrid/mixed biosynthetic annotation")
    if "terpene" in txt:
        score += 1
        reasons.append("terpene-related BGC")
    if any(x in txt for x in ["ectoine", "siderophore", "metallophore"]):
        score += 0.5
        reasons.append("specialized metabolite/stress or metallophore class")

    cef = row.get("contig_edge_fraction", np.nan)
    try:
        cef = float(cef)
    except (TypeError, ValueError):
        cef = np.nan

    if pd.notna(cef):
        if cef == 0:
            score += 2
            reasons.append("complete/non-contig-edge family")
        elif cef <= 0.25:
            score += 1.5
            reasons.append("low contig-edge burden")
        elif cef <= 0.50:
            score += 1
            reasons.append("moderate contig-edge burden")
        else:
            reasons.append("high contig-edge caveat")

    if row.get("size", 0) >= 15:
        score += 1
        reasons.append("large recurrent family")

    return score, "; ".join(reasons)


def build_candidate_shortlist(short: pd.DataFrame) -> pd.DataFrame:
    candidate = pd.DataFrame({
        "family_id": short["family_label"],
        "family_numeric": short["family_numeric"],
        "family_size": short.get("size", ""),
        "n_strains": short.get("n_strains_query", short.get("strains", "")),
        "dominant_product": short.get("dominant_product", ""),
        "dominant_category": short.get("dominant_category", ""),
        "n_contig_edge": short.get("n_contig_edge", ""),
        "contig_edge_fraction": short.get("contig_edge_fraction", ""),
        "representative_gbk": short.get("representative_filename", ""),
        "representative_accession": short.get("representative_accession", ""),
        "representative_record_id": short.get("representative_record_id", ""),
        "priority_reason": short.get("priority_reason", ""),
        "initial_priority_score": short.get("initial_priority_score", ""),
    })
    # Regression guard: 'family_id' is the canonical join key every
    # downstream step (Pfam screen, GBK keyword screen, ranking) relies on.
    # It must already be normalized here, before any of those joins happen.
    assert_normalized_gcf_ids(candidate, "build_candidate_shortlist() output", column="family_id")
    return candidate


# ---------------------------------------------------------------------------
# Step B: Pfam-domain resistance screen
# ---------------------------------------------------------------------------

def pfam_resistance_screen(pfam: pd.DataFrame, candidate: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, set[str]]:
    """
    Returns (res_screen, biosyn, screened_family_ids).

    screened_family_ids is the set of candidate family_id values that were
    actually present in the Pfam profile table at all -- i.e. genuinely
    screened, regardless of whether a resistance-associated domain was
    found. This is required so that downstream code can distinguish
    "screened, no resistance domain found" from "never screened" rather
    than collapsing both into a resistance_signal_score of 0.0.
    """
    pf = pfam.copy()
    if "pfam_accession" not in pf.columns:
        if "accession" in pf.columns:
            pf = pf.rename(columns={"accession": "pfam_accession"})
        else:
            raise ValueError("Pfam file must contain a 'pfam_accession' column.")

    # Regression guard: normalize the join key on the Pfam side BEFORE
    # filtering against candidate['family_id'] -- candidate['family_id'] is
    # already asserted normalized in build_candidate_shortlist(). Joining
    # on un-normalized IDs is exactly how families can silently fail to
    # match (or worse, collide) across tables.
    pf["family_label"] = pf["family_id"].apply(fam_label)
    assert_normalized_gcf_ids(candidate, "pfam_resistance_screen() candidate input", column="family_id")

    screened_family_ids = set(pf["family_label"]) & set(candidate["family_id"])
    pf = pf[pf["family_label"].isin(candidate["family_id"])]

    res_rows = []
    bio_rows = []

    for _, row in pf.iterrows():
        acc = row["pfam_accession"]
        if acc in PFAM_RESISTANCE_FLAGS:
            name, rtype, score, comment = PFAM_RESISTANCE_FLAGS[acc]
            res_rows.append({
                "family_id": row["family_label"],
                "pfam_id": acc,
                "pfam_annotation": name,
                "total_hits": row.get("total_hits", ""),
                "family_size": row.get("family_size", ""),
                "avg_per_member": row.get("avg_per_member", ""),
                "possible_resistance_type": rtype,
                "resistance_feature_score": score,
                "evidence_strength": "Preliminary Pfam-level flag",
                "comment": comment,
            })
        if acc in BIOSYNTHETIC_PFAMS:
            bio_rows.append({
                "family_id": row["family_label"],
                "pfam_id": acc,
                "biosynthetic_feature": BIOSYNTHETIC_PFAMS[acc],
                "total_hits": row.get("total_hits", ""),
                "avg_per_member": row.get("avg_per_member", ""),
            })

    res_screen = pd.DataFrame(res_rows) if res_rows else pd.DataFrame(
        columns=["family_id", "pfam_id", "pfam_annotation", "total_hits", "family_size",
                 "avg_per_member", "possible_resistance_type", "resistance_feature_score",
                 "evidence_strength", "comment"]
    )
    biosyn = pd.DataFrame(bio_rows) if bio_rows else pd.DataFrame(
        columns=["family_id", "pfam_id", "biosynthetic_feature", "total_hits", "avg_per_member"]
    )

    return res_screen, biosyn, screened_family_ids


# ---------------------------------------------------------------------------
# Step C: Build self-resistance summary and final ranking
# ---------------------------------------------------------------------------

def build_self_resistance_summary(candidate: pd.DataFrame, res_screen: pd.DataFrame,
                                  biosyn: pd.DataFrame, screened_family_ids: set[str]) -> pd.DataFrame:
    """
    screened_family_ids must be the set of family_id values that were
    actually present in the Pfam profile table (see pfam_resistance_screen),
    so this function can distinguish three cases per family:
      1. screened, resistance-associated domain found  -> concrete score
      2. screened, no resistance-associated domain found -> concrete 0.0
      3. never screened (absent from the Pfam table)    -> NaN, not 0.0

    Case 3 must never be silently coerced into case 2's 0.0 -- that would
    misrepresent "we don't know" as "we checked and it's negative."
    """
    res_group = {}
    if not res_screen.empty:
        for fam, g in res_screen.groupby("family_id"):
            res_group[fam] = {
                "pfam_screen_status": "screened",
                "self_resistance_signal_present": "Yes - preliminary Pfam/domain-level signal",
                "self_resistance_type": "; ".join(sorted(g["possible_resistance_type"].dropna().unique())),
                "best_candidate_gene": "; ".join(sorted(g["pfam_id"].dropna().unique())),
                "evidence_source": "Pfam domain profile only; validate using CARD/AMRFinder/ARTS/BLAST",
                "evidence_strength": "Preliminary",
                "resistance_signal_score": float(g["resistance_feature_score"].sum()),
            }

    bio_group = {}
    if not biosyn.empty:
        for fam, g in biosyn.groupby("family_id"):
            bio_group[fam] = "; ".join(sorted(g["biosynthetic_feature"].dropna().unique()))

    screened_negative_default = {
        "pfam_screen_status": "screened",
        "self_resistance_signal_present": "No obvious Pfam-level resistance flag detected",
        "self_resistance_type": "Not detected in preliminary Pfam screen",
        "best_candidate_gene": "",
        "evidence_source": "Pfam screen only",
        "evidence_strength": "No preliminary resistance flag",
        "resistance_signal_score": 0.0,
    }
    not_screened_default = {
        "pfam_screen_status": "not_screened",
        "self_resistance_signal_present": "Not screened (family absent from Pfam profile table)",
        "self_resistance_type": "",
        "best_candidate_gene": "",
        "evidence_source": "Pfam screen not performed for this family",
        "evidence_strength": "",
        # NaN, not 0.0 -- "not screened" must not be representable as a
        # concrete negative score.
        "resistance_signal_score": np.nan,
    }

    rows = []
    for _, row in candidate.iterrows():
        fam = row["family_id"]
        if fam in res_group:
            res = res_group[fam]
        elif fam in screened_family_ids:
            res = screened_negative_default
        else:
            res = not_screened_default
        rows.append({
            "family_id": fam,
            "dominant_product": row["dominant_product"],
            "dominant_category": row["dominant_category"],
            "family_size": row["family_size"],
            "contig_edge_fraction": row["contig_edge_fraction"],
            "representative_gbk": row["representative_gbk"],
            "biosynthetic_domain_features": bio_group.get(fam, "No major anchor Pfam detected"),
            **res,
            "interpretation": (
                "Candidate GCF for prioritization only; "
                "not proof of antibiotic scaffold or self-resistance gene"
            ),
        })
    summary = pd.DataFrame(rows)

    # Regression guard: a not_screened family must never carry a concrete
    # resistance_signal_score. (pfam_resistance_signal_detected is not a
    # column produced by this script's summary table, so we check the
    # score column directly here instead of calling
    # assert_no_false_pfam_zero_evidence, which expects that column name.)
    not_screened_mask = summary["pfam_screen_status"] == "not_screened"
    concrete_score_mask = summary["resistance_signal_score"].notna()
    bad_mask = not_screened_mask & concrete_score_mask
    if bad_mask.any():
        bad_ids = summary.loc[bad_mask, "family_id"].tolist()
        raise AssertionError(
            f"build_self_resistance_summary: {len(bad_ids)} family/families "
            f"marked not_screened but carry a concrete resistance_signal_score: "
            f"{bad_ids[:5]}"
        )

    return summary


def compute_final_ranking(summary: pd.DataFrame) -> pd.DataFrame:
    def class_score(product, category):
        txt = (str(product) + " " + str(category)).lower()
        score = 0.0
        if any(x in txt for x in HIGH_PRIORITY_CLASSES):
            score += 2.5
        if "." in txt:
            score += 0.5
        if "terpene" in txt:
            score += 1.0
        if any(x in txt for x in ["ectoine", "siderophore", "metallophore"]):
            score += 0.5
        return score

    def completeness_score(x):
        try:
            x = float(x)
        except (TypeError, ValueError):
            return 0.0
        if x == 0:
            return 2.0
        if x <= 0.25:
            return 1.5
        if x <= 0.50:
            return 1.0
        return 0.25

    def size_score(x):
        try:
            x = float(x)
        except (TypeError, ValueError):
            return 0.0
        if x >= 30:
            return 1.5
        if x >= 15:
            return 1.0
        if x >= 10:
            return 0.5
        return 0.0

    rank = summary.copy()
    rank["novelty_score"] = 2.0
    rank["family_size_score"] = rank["family_size"].apply(size_score)
    rank["completeness_score"] = rank["contig_edge_fraction"].apply(completeness_score)
    rank["biosynthetic_class_score"] = rank.apply(
        lambda r: class_score(r["dominant_product"], r["dominant_category"]), axis=1
    )

    # Do NOT silently fillna(0) here -- a NaN resistance_signal_score means
    # "not screened," not "screened and scored zero." Keep the raw,
    # possibly-NaN score for transparency, and compute a SEPARATE, clearly
    # named column that is the actual numeric contribution used in the
    # total score, where not-screened families explicitly contribute 0.0
    # to the score (a deliberate, visible policy choice: "unknown" is
    # treated as "no boost" for ranking purposes) -- not an implicit one.
    rank["resistance_signal_score_raw"] = safe_numeric(rank["resistance_signal_score"])
    if "pfam_screen_status" in rank.columns:
        not_screened_mask = rank["pfam_screen_status"] == "not_screened"
        unexpected_concrete = not_screened_mask & rank["resistance_signal_score_raw"].notna()
        if unexpected_concrete.any():
            raise AssertionError(
                "compute_final_ranking: found not_screened family/families with a "
                "concrete resistance_signal_score_raw; this should have been "
                "caught in build_self_resistance_summary already."
            )
    rank["resistance_signal_score_used_for_ranking"] = (
        rank["resistance_signal_score_raw"].fillna(0.0).clip(upper=3)
    )
    rank["total_priority_score"] = (
        rank["novelty_score"] + rank["family_size_score"] +
        rank["completeness_score"] + rank["biosynthetic_class_score"] +
        rank["resistance_signal_score_used_for_ranking"]
    )

    def final_priority(score):
        if score >= 8:
            return "High"
        if score >= 6:
            return "Medium"
        return "Low"

    rank["final_priority"] = rank["total_priority_score"].apply(final_priority)
    rank = rank.sort_values("total_priority_score", ascending=False).reset_index(drop=True)
    rank.insert(0, "rank", np.arange(1, len(rank) + 1))
    rank["reason_for_rank"] = rank.apply(
        lambda r: (
            f"Novel non-artifact GCF; {r['dominant_product']} / {r['dominant_category']}; "
            f"contig-edge fraction={r['contig_edge_fraction']}; "
            f"resistance signal={r['self_resistance_type']}; "
            f"evidence={r['evidence_strength']}"
        ),
        axis=1,
    )
    return rank


# ---------------------------------------------------------------------------
# Step D: GBK annotation keyword screen
# ---------------------------------------------------------------------------

def parse_gbk_cds(gbk_path: Path) -> list[dict]:
    """Parse CDS features from an antiSMASH GenBank file using regex.

    NOTE on why this is regex-based rather than Biopython SeqIO:
    Biopython is already a declared dependency of this repository
    (requirements.txt / environment.yml) and SeqIO.parse(..., "genbank")
    would be the more standard, more robust way to read a GenBank file.
    This function is deliberately NOT refactored to SeqIO here, for two
    concrete reasons:

      1. Output stability. The exact strings this function extracts
         (locus, accession, organism, gene/product/protein_id qualifiers,
         translation) feed directly into gbk_annotation_resistance_hits.tsv
         and the AMRFinderPlus input FASTA. SeqIO's GenBank parser
         normalizes whitespace, qualifier formatting, and feature-location
         representation slightly differently than this regex extraction
         does. Swapping parsers here is a behavior change to every
         downstream table, not a pure refactor, and would need to be
         validated against the committed, accuracy-locked results before
         being trusted -- which is exactly the kind of un-validated change
         scripts/validate_v3_accuracy_locked_results.py and
         scripts/05_accuracy_lock_repair_results.py exist to catch, not to
         silently absorb.
      2. Malformed/non-standard GBKs. antiSMASH region GBKs occasionally
         have minor formatting quirks (truncated headers, non-standard
         line wrapping) that a hand-rolled, deliberately permissive regex
         tolerates by simply not matching (returning ""), whereas a strict
         parser may raise on the same file and abort the whole batch.

    If you do want to migrate to SeqIO, do it as its own change: parse
    with both methods side by side, diff the resulting tables on a known
    GBK set, and only switch over once the diff is understood and
    accepted (or the small number of changed fields is documented).
    """
    text = gbk_path.read_text(errors="ignore")

    locus = re.search(r"^LOCUS\s+(\S+)", text, re.M)
    accession = re.search(r"^ACCESSION\s+(\S+)", text, re.M)
    organism = re.search(r"^\s+ORGANISM\s+(.+)", text, re.M)

    locus_id = locus.group(1) if locus else gbk_path.name
    acc_id = accession.group(1) if accession else ""
    org = organism.group(1).strip() if organism else ""

    features_match = re.search(r"FEATURES\s+Location/Qualifiers(.+?)ORIGIN", text, re.S)
    if not features_match:
        return []

    cds_chunks = re.split(r"\n\s{5}CDS\s+", features_match.group(1))[1:]
    rows = []
    for i, chunk in enumerate(cds_chunks, start=1):
        location = chunk.split("\n", 1)[0].strip()

        def _qual(tag):
            m = re.search(rf'/{tag}="(.+?)"', chunk, re.S)
            return re.sub(r"\s+", " ", m.group(1)).strip() if m else ""

        translation = re.sub(r"\s+", "", _qual("translation"))
        rows.append({
            "gbk_file": gbk_path.name,
            "gbk_path": str(gbk_path),
            "locus": locus_id,
            "accession": acc_id,
            "organism": org,
            "cds_number": i,
            "location": location,
            "gene": _qual("gene"),
            "product": _qual("product"),
            "protein_id": _qual("protein_id"),
            "translation": translation,
            "aa_length": len(translation),
        })
    return rows


def match_resistance_keywords(row) -> pd.Series:
    text = (
        clean_text(row.get("gene", "")) + " " +
        clean_text(row.get("product", "")) + " " +
        clean_text(row.get("protein_id", ""))
    ).lower()

    categories, keywords, strengths = [], [], []

    for cat, pats in STRONG_RESISTANCE_KEYWORDS.items():
        for p in pats:
            if p.lower() in text:
                categories.append(cat)
                keywords.append(p)
                strengths.append("Moderate-to-strong preliminary")
                break

    for cat, pats in BROAD_RESISTANCE_KEYWORDS.items():
        for p in pats:
            if p.lower() in text:
                categories.append(cat)
                keywords.append(p)
                strengths.append(
                    "Weak-to-moderate preliminary"
                    if cat in ("export_efflux_transport", "resistance_associated_regulation")
                    else "Weak preliminary"
                )
                break

    return pd.Series({
        "self_resistance_feature_category": "; ".join(sorted(set(categories))),
        "matched_keyword": "; ".join(sorted(set(keywords))),
        "evidence_strength_kw": "; ".join(sorted(set(strengths))),
    })


def gbk_keyword_screen(selected: pd.DataFrame, bgc_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Extract CDS from representative GBK files and run keyword screen.
    Returns (cds_df, feature_hits_df).
    """
    # Build a lookup: filename -> path
    gbk_lookup = {p.name: p for p in bgc_dir.rglob("*.gbk")}
    gbk_lookup.update({p.name: p for p in bgc_dir.rglob("*.gb")})

    all_cds = []
    for _, r in selected.iterrows():
        gbk_name = Path(clean_text(r.get("representative_gbk", ""))).name
        gbk_path = gbk_lookup.get(gbk_name)
        if gbk_path is None:
            # Try stem match
            stem = Path(gbk_name).stem
            candidates = [v for k, v in gbk_lookup.items() if Path(k).stem == stem]
            gbk_path = candidates[0] if candidates else None

        if gbk_path is None:
            continue

        cds_rows = parse_gbk_cds(gbk_path)
        for c in cds_rows:
            c["family_id"] = clean_text(r.get("family_id", ""))
            c["representative_gbk"] = clean_text(r.get("representative_gbk", ""))
            c["dominant_product"] = clean_text(r.get("product", ""))
            c["dominant_category"] = clean_text(r.get("category", ""))
        all_cds.extend(cds_rows)

    if not all_cds:
        empty_cds = pd.DataFrame()
        empty_hits = pd.DataFrame()
        return empty_cds, empty_hits

    cds = pd.DataFrame(all_cds)
    kw_cols = cds.apply(match_resistance_keywords, axis=1)
    cds[["self_resistance_feature_category", "matched_keyword", "evidence_strength_kw"]] = kw_cols
    feature_hits = cds[cds["self_resistance_feature_category"].str.len() > 0].copy()

    return cds, feature_hits


# ---------------------------------------------------------------------------
# Step E: Export protein FASTA
# ---------------------------------------------------------------------------

def export_protein_fasta(selected: pd.DataFrame, cds: pd.DataFrame, faa_path: Path) -> int:
    """
    Write candidate CDS protein translations to a FASTA file for
    AMRFinderPlus (Step 4).

    Header format contract (Step 4 / any other consumer must parse this
    exactly): each header is pipe-delimited and starts with the
    normalized family ID, e.g.:

        >FAM_00104|gbk=<file>|cds=<n>|gene=<gene>|protein_id=<id>|product=<product>

    The family ID segment is always normalised_family_id()-clean (no raw
    bare numbers, no un-padded IDs) and never contains a literal '|'
    character, so a consumer can safely recover the GCF ID by taking the
    text before the first '|' and passing it through
    bgc_repro_utils.normalise_family_id() again as a defensive measure.
    """
    seq_count = 0
    with open(faa_path, "w") as fout:
        for _, r in cds.iterrows():
            aa = str(r.get("translation", "")).strip()
            if not aa or aa.lower() == "nan":
                continue
            fam = normalise_family_id(r.get("family_id", "UNKNOWN")).replace("|", "_")
            gene = str(r.get("gene", "")).replace(" ", "_").replace("|", "_")
            product = str(r.get("product", "")).replace(" ", "_").replace("|", "_")
            protein_id = str(r.get("protein_id", "")).replace(" ", "_").replace("|", "_")
            header = (
                f">{fam}|gbk={r['gbk_file']}|cds={r['cds_number']}|"
                f"gene={gene}|protein_id={protein_id}|product={product}"
            )
            fout.write(header + "\n")
            for i in range(0, len(aa), 60):
                fout.write(aa[i : i + 60] + "\n")
            seq_count += 1
    return seq_count


# ---------------------------------------------------------------------------
# Step F: Figures
# ---------------------------------------------------------------------------

def make_workflow_figure(out_path: Path):
    steps = [
        "Public antiSMASH / BGC GenBank files",
        "BiG-SCAPE 2 + MiBIG 4.0 clustering",
        "Known vs putatively novel GCF classification",
        "Remove all-contig-edge artefact-suspect families",
        "Rank novel non-artifact GCFs",
        "Pfam/domain profiling",
        "Preliminary self-resistance feature screen",
        "Final candidate antibiotic-like GCF prioritization",
    ]
    fig, ax = plt.subplots(figsize=(8, 10))
    ax.axis("off")
    ys = np.linspace(0.95, 0.08, len(steps))
    for i, (s, y) in enumerate(zip(steps, ys)):
        ax.text(0.5, y, s, ha="center", va="center", bbox=dict(boxstyle="round,pad=0.45"))
        if i < len(steps) - 1:
            ax.annotate(
                "", xy=(0.5, ys[i + 1] + 0.035), xytext=(0.5, y - 0.035),
                arrowprops=dict(arrowstyle="->"),
            )
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()


def make_gcf_barplot(families: pd.DataFrame | None, out_path: Path):
    if families is not None and "status" in families.columns:
        known_n = int((families["status"].astype(str).str.lower() == "known").sum())
        novel_n = int((families["status"].astype(str).str.lower() == "novel").sum())
        art_n = (
            int(((families["status"].astype(str).str.lower() == "novel") &
                 as_bool_series(families["artifact_suspect"])).sum())
            if "artifact_suspect" in families.columns else 0
        )
        nonart_n = novel_n - art_n
    else:
        # USER-CONFIGURABLE: replace these placeholder values with actual counts
        # from your BiG-SCAPE run if families_summary.tsv is not available.
        known_n, novel_n, art_n, nonart_n = 0, 0, 0, 0

    fig, ax = plt.subplots(figsize=(7, 5))
    labels = ["Known GCFs", "Novel GCFs", "Novel non-artifact", "Artifact-suspect novel"]
    vals = [known_n, novel_n, nonart_n, art_n]
    ax.bar(labels, vals)
    ax.set_ylabel("Number of GCFs")
    ax.set_title("BiG-SCAPE/MiBIG GCF classification")
    ax.tick_params(axis="x", rotation=25)
    for i, v in enumerate(vals):
        ax.text(i, v, str(v), ha="center", va="bottom")
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()


def make_candidate_heatmap(rank: pd.DataFrame, out_path: Path):
    top_heat = rank.head(20)["family_id"].tolist()
    feature_cols = [
        "NRPS", "PKS", "RiPP", "Terpene",
        "ABC/export", "drug_mod/detox", "regulatory",
        "low_contig_edge", "high_priority",
    ]
    matrix = []
    for fam in top_heat:
        r = rank[rank["family_id"] == fam].iloc[0]
        txt = (
            str(r["dominant_product"]) + " " +
            str(r["dominant_category"]) + " " +
            str(r.get("self_resistance_type", ""))
        ).lower()
        try:
            cef = float(r["contig_edge_fraction"])
        except (TypeError, ValueError):
            cef = 1.0
        matrix.append([
            1 if "nrps" in txt else 0,
            1 if "pks" in txt else 0,
            1 if "ripp" in txt else 0,
            1 if "terpene" in txt else 0,
            1 if any(x in txt for x in ["export", "efflux", "abc"]) else 0,
            1 if any(x in txt for x in ["modification", "detox", "inactivation"]) else 0,
            1 if any(x in txt for x in ["regulation", "regulatory"]) else 0,
            1 if cef <= 0.25 else 0,
            1 if r.get("final_priority") == "High" else 0,
        ])
    heat = np.array(matrix)
    fig, ax = plt.subplots(figsize=(10, max(5, len(top_heat) * 0.35)))
    ax.imshow(heat, aspect="auto")
    ax.set_xticks(np.arange(len(feature_cols)))
    ax.set_xticklabels(feature_cols, rotation=45, ha="right")
    ax.set_yticks(np.arange(len(top_heat)))
    ax.set_yticklabels(top_heat)
    ax.set_title("Candidate novel GCF feature matrix")
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading BiG-SCAPE GCF tables...")
    tables = load_gcf_tables(BIGSCAPE_TSV_DIR)
    novel = tables.get("novel")
    pfam = tables.get("pfam")
    families = tables.get("families")
    strain = tables.get("strain")

    if novel is None:
        raise FileNotFoundError(
            "novel_families_ranked.tsv not found.\n"
            "Place it in results/bigscape_output/ or adjust BIGSCAPE_TSV_DIR.\n"
            "USER-CONFIGURABLE: filename may differ in your BiG-SCAPE version."
        )
    if pfam is None:
        raise FileNotFoundError(
            "pfam_profiles_top_novel.tsv not found.\n"
            "USER-CONFIGURABLE: filename may differ in your BiG-SCAPE version."
        )

    # Add family labels
    for df in [novel, pfam, families, strain]:
        if df is not None and "family_id" in df.columns:
            df["family_label"] = df["family_id"].apply(fam_label)
            df["family_numeric"] = df["family_id"].apply(fam_num)

    # --- Filter novel GCFs ---
    print("Filtering novel GCFs...")
    short = filter_novel_gcfs(novel)

    # --- Score and shortlist ---
    scores = short.apply(biosynthetic_interest_score, axis=1)
    short = short.copy()
    short["initial_priority_score"] = [x[0] for x in scores]
    short["priority_reason"] = [x[1] for x in scores]
    short = short.sort_values(
        ["initial_priority_score", "size"], ascending=[False, False]
    ).head(TOP_N)
    print(f"  Novel non-artifact GCFs before filter: {len(filter_novel_gcfs(novel))}")
    print(f"  Shortlisted top {TOP_N}: {len(short)}")

    candidate = build_candidate_shortlist(short)
    candidate.to_csv(RESULTS_DIR / "candidate_gcf_shortlist.tsv", sep="\t", index=False)
    print(f"Saved: {RESULTS_DIR / 'candidate_gcf_shortlist.tsv'}")

    rep_table = pd.DataFrame({
        "family_id": candidate["family_id"],
        "representative_gbk": candidate["representative_gbk"],
        "representative_accession": candidate["representative_accession"],
        "representative_record_id": candidate["representative_record_id"],
        "organism": "",
        "taxonomy": "",
        "product": candidate["dominant_product"],
        "category": candidate["dominant_category"],
        "contig_edge": "",
        "nt_start": "",
        "nt_stop": "",
        "genome_accession": candidate["representative_accession"],
        "reason_for_selection": (
            "Representative BGC from top-ranked novel non-artifact GCF; "
            "selected for preliminary resistance-domain screening"
        ),
    })
    rep_table.to_csv(RESULTS_DIR / "representative_bgcs_for_resistance_screen.tsv", sep="\t", index=False)

    # --- Pfam resistance screen ---
    print("Running Pfam-level resistance screen...")
    res_screen, biosyn, screened_family_ids = pfam_resistance_screen(pfam, candidate)
    res_screen.to_csv(RESULTS_DIR / "resistance_domain_screen.tsv", sep="\t", index=False)
    biosyn.to_csv(RESULTS_DIR / "biosynthetic_domain_summary.tsv", sep="\t", index=False)
    print(f"  Resistance Pfam hits: {len(res_screen)}")
    print(f"  Families actually screened against Pfam table: {len(screened_family_ids)} / {len(candidate)}")

    # --- Self-resistance summary ---
    summary = build_self_resistance_summary(candidate, res_screen, biosyn, screened_family_ids)
    summary.to_csv(RESULTS_DIR / "self_resistance_summary_by_gcf.tsv", sep="\t", index=False)

    # --- Final ranking ---
    rank = compute_final_ranking(summary)
    rank_cols = [
        "rank", "family_id", "dominant_product", "dominant_category",
        "family_size_score", "completeness_score", "biosynthetic_class_score",
        "pfam_screen_status", "resistance_signal_score_raw",
        "resistance_signal_score_used_for_ranking", "novelty_score",
        "total_priority_score", "final_priority", "reason_for_rank",
    ]
    rank[rank_cols].to_csv(RESULTS_DIR / "final_candidate_gcf_ranking.tsv", sep="\t", index=False)
    print(f"Saved: {RESULTS_DIR / 'final_candidate_gcf_ranking.tsv'}")

    # --- GBK annotation keyword screen ---
    if BGC_DIR.exists():
        print("Running GBK annotation keyword screen...")
        cds, feature_hits = gbk_keyword_screen(rep_table, BGC_DIR)

        if not cds.empty:
            cds.to_csv(RESULTS_DIR / "candidate_gbk_cds_annotations.tsv", sep="\t", index=False)
            feature_hits.to_csv(RESULTS_DIR / "gbk_annotation_resistance_hits.tsv", sep="\t", index=False)
            print(f"  CDS extracted: {len(cds)}")
            print(f"  Resistance-like annotation hits: {len(feature_hits)}")

            # GBK-based self-resistance summary
            kw_summary_rows = []
            for fam, g in cds.groupby("family_id", dropna=False):
                gf = feature_hits[feature_hits["family_id"].astype(str) == str(fam)]
                first = g.iloc[0]
                if len(gf) > 0:
                    cats = "; ".join(sorted(set("; ".join(gf["self_resistance_feature_category"].dropna()).split("; "))))
                    kws = "; ".join(sorted(set("; ".join(gf["matched_keyword"].dropna()).split("; "))))
                    strength = "; ".join(sorted(set("; ".join(gf["evidence_strength_kw"].dropna()).split("; "))))
                    examples = "; ".join(sorted(set(
                        (gf["gene"].fillna("") + " / " + gf["product"].fillna("")).astype(str).head(10)
                    )))
                    status = "Yes - preliminary resistance-associated feature detected"
                else:
                    cats = kws = examples = ""
                    strength = "Negative annotation-level screen"
                    status = "No obvious annotation-level self-resistance feature detected"

                kw_summary_rows.append({
                    "family_id": str(fam),
                    "representative_gbk": first.get("representative_gbk", ""),
                    "dominant_product": first.get("dominant_product", ""),
                    "dominant_category": first.get("dominant_category", ""),
                    "n_cds_screened": len(g),
                    "n_broad_resistance_associated_features": len(gf),
                    "screen_result": status,
                    "possible_self_resistance_feature_type": cats,
                    "matched_keywords": kws,
                    "example_candidate_gene_or_product": examples,
                    "evidence_strength": strength,
                    "interpretation": (
                        "Preliminary annotation-level prioritization only; "
                        "validate with CARD/RGI, AMRFinderPlus, Resfams, BacMet, ARTS, or BLAST/HMMER."
                    ),
                })
            kw_summary = pd.DataFrame(kw_summary_rows)
            kw_summary.to_csv(RESULTS_DIR / "self_resistance_summary_from_gbk_annotations.tsv", sep="\t", index=False)

            # --- Export protein FASTA for AMRFinderPlus ---
            faa_path = RESULTS_DIR / "candidate_gcf_cds_proteins_from_gbk.faa"
            seq_count = export_protein_fasta(rep_table, cds, faa_path)
            print(f"  Protein sequences exported to FASTA: {seq_count}")
            if seq_count == 0:
                print("  WARNING: No protein sequences exported. Check that GBK files contain /translation qualifiers.")
        else:
            print("  WARNING: No CDS extracted from GBK files. Check BGC_DIR and GBK file format.")
            (RESULTS_DIR / "candidate_gcf_cds_proteins_from_gbk.faa").write_text("")
    else:
        print(f"WARNING: BGC_DIR not found ({BGC_DIR}). Skipping GBK extraction.")
        print("  Set BGC_DIR in the CONFIG block to your antiSMASH .gbk region files directory.")
        (RESULTS_DIR / "candidate_gcf_cds_proteins_from_gbk.faa").write_text("")

    # --- Figures ---
    print("Generating figures...")
    make_workflow_figure(RESULTS_DIR / "fig_bioinformatics_workflow.png")
    make_gcf_barplot(families, RESULTS_DIR / "fig_known_vs_novel_gcf_barplot.png")
    if len(rank) > 0:
        make_candidate_heatmap(rank, RESULTS_DIR / "fig_candidate_gcf_heatmap.png")

    # --- Output check ---
    key_outputs = [
        "candidate_gcf_shortlist.tsv",
        "final_candidate_gcf_ranking.tsv",
        "candidate_gcf_cds_proteins_from_gbk.faa",
    ]
    print()
    print("Output check:")
    for name in key_outputs:
        p = RESULTS_DIR / name
        if p.exists():
            print(f"  OK  {p}")
        else:
            print(f"  MISSING  {p}")

    print()
    print("Done.")
    print(f"All outputs in: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
