"""
pipeline/clinvar_searcher.py  (Phase II)

Keeps a local, slimmed copy of ClinVar's variant_summary file (refreshed when
NCBI's copy is newer), validates gene/disease names against it, and returns
either all P/LP missense/nonsense SNVs for a gene+disease (top-n mode) or the
single requested variant (variant mode).

User-input problems raise ValueError (message is user-facing).
Cache/network problems raise RuntimeError.
"""

import difflib
import json
import os
import re
import time
import urllib.error
import urllib.request
from collections import Counter
from dataclasses import dataclass
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import config

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
RAW_COLUMNS = [
    "Type", "Name", "GeneSymbol", "ClinicalSignificance", "PhenotypeList",
    "Assembly", "Chromosome", "ReviewStatus", "NumberSubmitters",
    "VariationID", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF",
]
SLIM_COLUMNS = [
    "variation_id", "gene", "transcript", "hgvs_c", "hgvs_p", "consequence",
    "classification", "review_status", "num_submitters", "conditions",
    "chromosome", "position", "ref", "alt", "strand",
]
OUTPUT_COLUMNS = [
    "variation_id", "gene", "transcript", "hgvs_c", "hgvs_p", "consequence",
    "classification", "review_status", "num_submitters", "disease",
    "chromosome", "position", "ref", "alt", "strand", "variant_key",
    "genome_build",
]

SNV_TYPE = "single nucleotide variant"
ASSEMBLY = "GRCh38"
GENE_DELIM = ";"
CONDITION_DELIM = ";"                      # VERIFY against real rows
IGNORED_CONDITIONS = {"not provided", "not specified"}
SCOPE_CONSEQUENCES = {"missense", "nonsense"}

# "NM_054012.4(ASS1):c.115G>C (p.Gly39Arg)"
NAME_RE = (r"^(?P<transcript>[^()\s]+)(?:\([^)]*\))?:"
           r"(?P<c>c\.\S+)(?:\s+\((?P<p>p\.[^)]*)\))?\s*$")
SNV_C_RE = r"c\.[1-9]\d*[ACGT]>[ACGT]"
PROTEIN_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*|=|\?)$")
COMPLEMENT = str.maketrans("ACGT", "TGCA")

# ---------------------------------------------------------------------------
# Messages
# ---------------------------------------------------------------------------
MSG_GENE_NOT_FOUND = ("Error! Gene '{gene}' does not match any gene symbol in "
                      "ClinVar.{hint}")
MSG_DISEASE_NOT_FOUND = (
    "Error! Disease name '{disease}' does not match any condition name in "
    "ClinVar. Matching ignores capitalization and extra spaces, but not "
    "spelling or roman numerals vs. digits.{hint}")
MSG_NO_PAIR = ("Error! ClinVar has no records linking gene {gene} and disease "
               "'{disease}'. Conditions ClinVar lists for {gene} include: "
               "{conditions}")
MSG_NO_VARIANTS = ("Error! ClinVar has no pathogenic/likely pathogenic "
                   "missense or nonsense SNVs for gene {gene} and disease "
                   "'{disease}'.")
MSG_VARIANT_NOT_FOUND = ("Error! Variant {variant} could not be found in "
                         "ClinVar for gene {gene} and disease '{disease}'.{hint}")
MSG_AMBIGUOUS = ("Error! {variant} matches more than one genomic location in "
                 "ClinVar for {gene} (transcripts: {transcripts}). Cannot "
                 "tell which was intended.")
MSG_SYNONYMOUS = ("Error! Variant {variant} ({protein}) does not change the "
                  "amino acid sequence (synonymous), which is outside this "
                  "pipeline's missense/nonsense scope.")
MSG_OUT_OF_SCOPE = ("Error! Variant {variant} is not a missense or nonsense "
                    "change in ClinVar (consequence: {consequence}), which is "
                    "outside this pipeline's scope.")
MSG_NO_CACHE = ("Error! Could not reach NCBI and no local ClinVar cache "
                "exists. Check your connection and try again.")
MSG_DOWNLOAD_FAILED = "Error! ClinVar download failed after {n} attempts: {err}"
WARN_CLASSIFICATION = ("Variant identified in ClinVar as {classification}, not "
                       "pathogenic and/or likely pathogenic.")


# ---------------------------------------------------------------------------
# Pure parsing helpers
# ---------------------------------------------------------------------------
def classify_protein_change(p):
    """Protein change string (e.g. 'p.Gly39Arg') -> consequence category."""
    if not isinstance(p, str) or not p.strip():
        return "no_protein_change"
    m = PROTEIN_RE.match(p.strip())
    if not m:
        return "other"                      # frameshifts, extensions, etc.
    ref, _, alt = m.groups()
    if alt == "=" or alt == ref:
        return "synonymous"
    if alt == "?":
        return "unknown_effect"
    if ref == "Ter":
        return "stop_lost"
    if alt in ("Ter", "*"):
        return "nonsense"
    return "missense"


def slim_from_chunk(chunk):
    """Raw variant_summary rows -> slim table: GRCh38 coding SNVs only, with
    parsed transcript / c. / p. / consequence / strand columns."""
    c = chunk[(chunk["Assembly"] == ASSEMBLY) & (chunk["Type"] == SNV_TYPE)]
    parts = c["Name"].str.extract(NAME_RE)
    out = pd.DataFrame({
        "variation_id": c["VariationID"],
        "gene": c["GeneSymbol"],
        "transcript": parts["transcript"],
        "hgvs_c": parts["c"],
        "hgvs_p": parts["p"],
        "classification": c["ClinicalSignificance"],
        "review_status": c["ReviewStatus"],
        "num_submitters": c["NumberSubmitters"],
        "conditions": c["PhenotypeList"],
        "chromosome": c["Chromosome"],
        "position": c["PositionVCF"],
        "ref": c["ReferenceAlleleVCF"],
        "alt": c["AlternateAlleleVCF"],
    })
    keep = (out["hgvs_c"].str.fullmatch(SNV_C_RE, na=False)   # drops intronic/UTR
            & out["ref"].str.fullmatch("[ACGT]", na=False)
            & out["alt"].str.fullmatch("[ACGT]", na=False)
            & out["position"].str.fullmatch(r"\d+", na=False)
            & (out["chromosome"] != ""))
    out = out[keep].copy()

    out["consequence"] = out["hgvs_p"].map(classify_protein_change)

    # c. notation follows the transcript; ref/alt follow the + genomic strand
    c_ref, c_alt = out["hgvs_c"].str[-3], out["hgvs_c"].str[-1]
    same = (c_ref == out["ref"]) & (c_alt == out["alt"])
    flipped = ((c_ref == out["ref"].str.translate(COMPLEMENT))
               & (c_alt == out["alt"].str.translate(COMPLEMENT)))
    out["strand"] = np.select([same, flipped], ["+", "-"], default="?")
    return out[SLIM_COLUMNS].reset_index(drop=True)


def _norm(text):
    return " ".join(str(text).lower().split())


def _split_conditions(value):
    return [c.strip() for c in value.split(CONDITION_DELIM) if c.strip()]


# ---------------------------------------------------------------------------
# Cache: freshness check, download, slim build
# ---------------------------------------------------------------------------
def _headers():
    return {"User-Agent": config.USER_AGENT}


def get_remote_last_modified():
    """One HEAD request; returns the Last-Modified header, or None if NCBI is
    unreachable."""
    req = urllib.request.Request(config.CLINVAR_URL, method="HEAD",
                                 headers=_headers())
    for attempt in range(1, config.MAX_RETRIES + 1):
        try:
            with urllib.request.urlopen(
                    req, timeout=config.REQUEST_TIMEOUT_SECONDS) as resp:
                return resp.headers.get("Last-Modified")
        except (urllib.error.URLError, TimeoutError, OSError):
            if attempt < config.MAX_RETRIES:
                time.sleep(2 ** attempt)
    return None


def _read_meta():
    try:
        with open(config.CLINVAR_META_PATH, encoding="utf-8") as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def _build_slim_cache(raw_path, remote_last_modified):
    reader = pd.read_csv(
        raw_path, sep="\t", dtype=str, keep_default_na=False,
        usecols=RAW_COLUMNS, chunksize=config.CLINVAR_CHUNK_ROWS,
        compression="gzip")
    slim = pd.concat((slim_from_chunk(chunk) for chunk in reader),
                     ignore_index=True)

    tmp = config.CLINVAR_SLIM_PATH.with_name(
        config.CLINVAR_SLIM_PATH.name + ".part")
    slim.to_csv(tmp, sep="\t", index=False, compression="gzip")
    os.replace(tmp, config.CLINVAR_SLIM_PATH)

    meta = {
        "source_url": config.CLINVAR_URL,
        "source_last_modified": remote_last_modified,
        "built_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "rows": int(len(slim)),
    }
    with open(config.CLINVAR_META_PATH, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2)     # written last: marks a complete cache
    return meta


def _download_and_build(remote_last_modified):
    config.CACHE_DIR.mkdir(parents=True, exist_ok=True)
    raw = config.CLINVAR_RAW_PATH
    tmp = raw.with_name(raw.name + ".part")
    req = urllib.request.Request(config.CLINVAR_URL, headers=_headers())

    print("Downloading ClinVar variant_summary (about 460 MB)...")
    for attempt in range(1, config.MAX_RETRIES + 1):
        try:
            with urllib.request.urlopen(
                    req, timeout=config.REQUEST_TIMEOUT_SECONDS) as resp, \
                    open(tmp, "wb") as f:
                total = int(resp.headers.get("Content-Length") or 0)
                done = 0
                while block := resp.read(1 << 20):
                    f.write(block)
                    done += len(block)
                    print(f"\r  {done / 1e6:.0f} / {total / 1e6:.0f} MB",
                          end="", flush=True)
            print()
            break
        except (urllib.error.URLError, TimeoutError, OSError) as err:
            print()
            if attempt == config.MAX_RETRIES:
                raise RuntimeError(MSG_DOWNLOAD_FAILED.format(
                    n=attempt, err=err)) from err
            time.sleep(2 ** attempt)
    os.replace(tmp, raw)

    print("Building slim ClinVar table (first run only; about 1-2 minutes)...")
    meta = _build_slim_cache(raw, remote_last_modified)
    if not config.CLINVAR_KEEP_RAW:
        raw.unlink()
    print(f"  kept {meta['rows']:,} GRCh38 coding SNV records.")
    return meta


def ensure_clinvar_cache():
    """Returns (meta, action); action is 'cache_current', 'rebuilt', or
    'cache_offline'. Makes one HEAD request per call."""
    meta = _read_meta()
    cache_ok = meta is not None and config.CLINVAR_SLIM_PATH.exists()
    remote = get_remote_last_modified()

    if remote is None:
        if cache_ok:
            print("Warning: could not reach NCBI to check for a newer ClinVar "
                  f"file. Using the local cache built {meta.get('built_utc')} "
                  f"(source dated {meta.get('source_last_modified')}).")
            return meta, "cache_offline"
        raise RuntimeError(MSG_NO_CACHE)

    if cache_ok and meta.get("source_last_modified") == remote:
        print(f"ClinVar cache is current (source dated {remote}).")
        return meta, "cache_current"

    return _download_and_build(remote), "rebuilt"


# ---------------------------------------------------------------------------
# Loaded data + indexes
# ---------------------------------------------------------------------------
@dataclass
class ClinVarData:
    df: pd.DataFrame
    genes: dict        # UPPER gene symbol -> set of raw 'gene' column values
    diseases: dict     # normalized name -> [display name, set of raw 'conditions' values]
    meta: dict

    @classmethod
    def from_slim(cls, df, meta=None):
        df = df.copy()
        df["position"] = pd.to_numeric(df["position"], errors="coerce").fillna(0).astype(int)
        df["num_submitters"] = pd.to_numeric(df["num_submitters"], errors="coerce").fillna(0).astype(int)

        genes = {}
        for value in df["gene"].unique():
            for symbol in value.split(GENE_DELIM):
                genes.setdefault(symbol.strip().upper(), set()).add(value)

        diseases = {}
        for value in df["conditions"].unique():
            for name in _split_conditions(value):
                key = _norm(name)
                if key in IGNORED_CONDITIONS:
                    continue
                diseases.setdefault(key, [name, set()])[1].add(value)
        return cls(df, genes, diseases, meta or {})


def load_clinvar():
    """Refresh the cache if needed, then load it."""
    meta, _ = ensure_clinvar_cache()
    df = pd.read_csv(config.CLINVAR_SLIM_PATH, sep="\t", dtype=str,
                     keep_default_na=False)
    return ClinVarData.from_slim(df, meta)


# ---------------------------------------------------------------------------
# Gene / disease validation
# ---------------------------------------------------------------------------
def _hint(query, candidates, k=5):
    """candidates: normalized -> display. Returns ' Did you mean: ...?' or ''."""
    names = list(candidates)
    close = difflib.get_close_matches(query, names, n=k, cutoff=0.6)
    contains = [n for n in names if query in n and n not in close]
    picks = (close + contains)[:k]
    if not picks:
        return ""
    return " Did you mean: " + "; ".join(candidates[p] for p in picks) + "?"


def _conditions_for(subset, k=10):
    counts = Counter()
    for raw, n in subset["conditions"].value_counts().items():
        for name in _split_conditions(raw):
            if _norm(name) not in IGNORED_CONDITIONS:
                counts[name] += n
    return "; ".join(name for name, _ in counts.most_common(k)) or "(none)"


def _select(data, gene, disease):
    """Runs the gene -> disease -> pair cascade. Returns
    (rows for gene, rows for gene+disease, ClinVar's spelling of disease)."""
    gene_key = gene.strip().upper()
    if gene_key not in data.genes:
        hint = _hint(gene_key, {g: g for g in data.genes})
        raise ValueError(MSG_GENE_NOT_FOUND.format(gene=gene, hint=hint))

    disease_key = _norm(disease)
    if disease_key not in data.diseases:
        hint = _hint(disease_key, {k: v[0] for k, v in data.diseases.items()})
        raise ValueError(MSG_DISEASE_NOT_FOUND.format(disease=disease, hint=hint))

    gene_df = data.df[data.df["gene"].isin(data.genes[gene_key])]
    display, raw_values = data.diseases[disease_key]
    pair_df = gene_df[gene_df["conditions"].isin(raw_values)]
    if pair_df.empty:
        raise ValueError(MSG_NO_PAIR.format(
            gene=gene_key, disease=display,
            conditions=_conditions_for(gene_df)))
    return gene_df, pair_df, display


def _format(df, disease):
    out = df.copy()
    out["disease"] = disease
    out["genome_build"] = config.GENOME_BUILD
    out["variant_key"] = (out["chromosome"] + "-" + out["position"].astype(str)
                          + "-" + out["ref"] + "-" + out["alt"])
    return out[OUTPUT_COLUMNS].reset_index(drop=True)


# ---------------------------------------------------------------------------
# Searches
# ---------------------------------------------------------------------------
def search_top_variants(inputs, data):
    """All P/LP missense/nonsense SNVs for gene+disease, ordered by number of
    ClinVar submitters (descending). Returns (DataFrame, warnings)."""
    gene_df, pair_df, disease = _select(data, inputs["gene_name"],
                                        inputs["disease_name"])
    p_lp = {c.lower() for c in config.CLINVAR_CLASSIFICATIONS}
    is_plp = pair_df["classification"].map(_norm).isin(p_lp)
    in_scope = pair_df["consequence"].isin(SCOPE_CONSEQUENCES)

    hits = _format(pair_df[is_plp & in_scope], disease)
    print(f"ClinVar: {len(pair_df)} coding SNV records for "
          f"{inputs['gene_name'].upper()} / '{disease}'; "
          f"{int(is_plp.sum())} are P/LP, of which {len(hits)} are "
          f"missense/nonsense.")
    if hits.empty:
        raise ValueError(MSG_NO_VARIANTS.format(
            gene=inputs["gene_name"].upper(), disease=disease))

    hits = (hits.sort_values(["num_submitters", "position"],
                             ascending=[False, True], kind="stable")
                .drop_duplicates("variant_key").reset_index(drop=True))
    return hits, []


def lookup_variant(inputs, data):
    """One user-specified variant. Returns (single-row DataFrame, warnings)."""
    variant = inputs["variant"]
    gene_df, pair_df, disease = _select(data, inputs["gene_name"],
                                        inputs["disease_name"])
    gene = inputs["gene_name"].upper()

    hits = pair_df[pair_df["hgvs_c"] == variant]
    if hits.empty:
        elsewhere = gene_df[gene_df["hgvs_c"] == variant]
        hint = ""
        if not elsewhere.empty:
            hint = (f" ClinVar does list this variant for {gene} under other "
                    f"condition(s): {_conditions_for(elsewhere)}")
        raise ValueError(MSG_VARIANT_NOT_FOUND.format(
            variant=variant, gene=gene, disease=disease, hint=hint))

    hits = _format(hits, disease).drop_duplicates("variant_key")
    if len(hits) > 1:
        raise ValueError(MSG_AMBIGUOUS.format(
            variant=variant, gene=gene,
            transcripts=", ".join(sorted(set(hits["transcript"])))))

    row = hits.iloc[0]
    if row["consequence"] == "synonymous":
        raise ValueError(MSG_SYNONYMOUS.format(variant=variant,
                                               protein=row["hgvs_p"]))
    if row["consequence"] not in SCOPE_CONSEQUENCES:
        raise ValueError(MSG_OUT_OF_SCOPE.format(
            variant=variant, consequence=row["consequence"]))

    warnings = []
    p_lp = {c.lower() for c in config.CLINVAR_CLASSIFICATIONS}
    if _norm(row["classification"]) not in p_lp:
        warnings.append(WARN_CLASSIFICATION.format(
            classification=row["classification"]))
    print(f"ClinVar: found {variant} ({row['hgvs_p']}) on transcript "
          f"{row['transcript']}, {row['classification']}.")
    return hits.reset_index(drop=True), warnings


def search(inputs, data=None):
    """Entry point used by editing_screen_designer.py. `data` can be supplied
    (e.g., by tests) to skip the cache check and loading."""
    if data is None:
        data = load_clinvar()
    if inputs.get("variant"):
        return lookup_variant(inputs, data)
    return search_top_variants(inputs, data)