"""
pipeline/match_clinvar_and_gnomad.py  (Phase II)

Top-n mode only. Joins ClinVar P/LP variants to gnomAD on variant_key
(chromosome-position-ref-alt), ranks them, truncates to n, and saves the table.

match() returns (DataFrame, warnings). The ranking_basis column records, row
by row, which method placed each variant.
"""

import re

import numpy as np
import pandas as pd

import config

RANK_GNOMAD = "gnomAD allele frequency"
RANK_GNOMAD_ZERO = ("gnomAD allele frequency = 0 "
                    "(ties broken by ClinVar submitters)")
RANK_UNMATCHED = ("ClinVar submitters (not in gnomAD; appended to reach n)")
RANK_FALLBACK = "ClinVar submitters (gene not found in gnomAD)"

WARN_FALLBACK = (
    "Secondary ranking method used: variants were ranked by number of ClinVar "
    "submitters because the gene was not found in gnomAD.")
WARN_APPENDED = (
    "Only {matched} of the requested {n} variants were found in gnomAD. "
    "{k} ClinVar variant(s) with no gnomAD record were appended, ranked by "
    "ClinVar submitters (in_gnomad = False).")
WARN_ZERO_AF = (
    "{k} returned variant(s) are in gnomAD with allele count 0 and were "
    "ranked below all variants with a nonzero frequency.")
WARN_SHORT = ("Note: only {have} variant(s) available (requested {n}). "
              "All shown.")
WARN_HGVS = (
    "{k} matched variant(s) have a c. notation in gnomAD that differs from "
    "ClinVar (likely a different transcript; join is by genomic coordinates): "
    "{examples}")

SORT_COLUMNS = ["tier", "ranking_af", "num_submitters", "position"]
SORT_ASCENDING = [True, False, False, True]

def round_sig(values, sig=None):
    """Round each value to `sig` significant figures (NaN and 0 unchanged)."""
    sig = sig or config.AF_SIG_FIGS

    def one(x):
        if pd.isna(x) or x <= 0:
            return x
        return float(f"{x:.{sig - 1}e}")
    return values.map(one)

def match(clinvar_df, gnomad_df, n):
    """clinvar_df: output of clinvar_searcher (top-n mode).
    gnomad_df: output of gnomad_searcher, or None if gnomAD lacks the gene."""
    warnings = []
    df = clinvar_df.copy()

    if gnomad_df is None:
        df["allele_frequency"] = np.nan
        df["ac"] = np.nan
        df["an"] = np.nan
        df["gnomad_hgvs_c"] = None
        df["in_gnomad"] = False
        df["tier"] = 3
        df["ranking_basis"] = RANK_FALLBACK
        warnings.append(WARN_FALLBACK)
        print(f"Matching: {len(df)} ClinVar P/LP variants; gene not in gnomAD, "
              "ranking by ClinVar submitters.")
    else:
        extra = ["an_imputed"] if "an_imputed" in gnomad_df.columns else []
        g = gnomad_df[["variant_key", "allele_frequency", "ac", "an",
                       "hgvs_c"] + extra]
        g = g.rename(columns={"hgvs_c": "gnomad_hgvs_c"})
        df = df.merge(g, on="variant_key", how="left")
        df["in_gnomad"] = df["allele_frequency"].notna()
        df["tier"] = np.select(
            [df["in_gnomad"] & (df["allele_frequency"] > 0),
             df["in_gnomad"]],
            [1, 2], default=3)
        df["ranking_basis"] = df["tier"].map(
            {1: RANK_GNOMAD, 2: RANK_GNOMAD_ZERO, 3: RANK_UNMATCHED})
        print(f"Matching: {len(df)} ClinVar P/LP variants -> "
              f"{int((df['tier'] == 1).sum())} in gnomAD with AF > 0, "
              f"{int((df['tier'] == 2).sum())} in gnomAD with AF = 0, "
              f"{int((df['tier'] == 3).sum())} not in gnomAD.")

    # Sort on a rounded AF so near-ties (e.g., singletons that differ only in
    # sequencing coverage) fall through to ClinVar submitters.
    df["ranking_af"] = round_sig(df["allele_frequency"])

    df = df.sort_values(SORT_COLUMNS, ascending=SORT_ASCENDING,
                        na_position="last", kind="stable")
    out = df.head(n).drop(columns="tier").reset_index(drop=True)
    out.insert(0, "rank", range(1, len(out) + 1))

    if gnomad_df is not None:
        n_appended = int((~out["in_gnomad"]).sum())
        n_zero = int((out["ranking_basis"] == RANK_GNOMAD_ZERO).sum())
        if n_appended:
            warnings.append(WARN_APPENDED.format(
                matched=int(df["in_gnomad"].sum()), n=n, k=n_appended))
        if n_zero:
            warnings.append(WARN_ZERO_AF.format(k=n_zero))

        both = out[out["in_gnomad"] & out["gnomad_hgvs_c"].notna()]
        diff = both[both["gnomad_hgvs_c"] != both["hgvs_c"]]
        if len(diff):
            examples = "; ".join(f"{r.hgvs_c} vs {r.gnomad_hgvs_c}"
                                 for r in diff.head(3).itertuples())
            warnings.append(WARN_HGVS.format(k=len(diff), examples=examples))

    if len(out) < n:
        warnings.append(WARN_SHORT.format(have=len(out), n=n))
    return out, warnings

def save_table(df, inputs):
    """Writes the ranked variant table to OUTPUT_DIR; returns the path."""
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    def slug(text):
        return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")

    name = (f"{slug(inputs['gene_name'])}_{slug(inputs['disease_name'])}"
            f"_top{inputs['n']}_variants.csv")
    path = config.OUTPUT_DIR / name
    df.to_csv(path, index=False)
    return path