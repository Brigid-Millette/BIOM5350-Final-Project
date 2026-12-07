"""
pipeline/gnomad_searcher.py

Fetches all gnomAD variants for one gene (one GraphQL request, cached as JSON)
and returns a table with combined exome+genome allele frequency.

search() returns (DataFrame, warnings), or (None, warnings) when gnomAD does
not know the gene (the caller then falls back to ClinVar-based ranking).
Network/response problems raise RuntimeError.
"""

import json
import os
import time
import urllib.error
import urllib.request

import pandas as pd

import config

OUTPUT_COLUMNS = [
    "variant_key", "chromosome", "position", "ref", "alt", "consequence",
    "hgvs_c", "hgvs_p", "transcript", "exome_ac", "exome_an", "genome_ac",
    "genome_an", "ac", "an", "allele_frequency",
]
RETRY_HTTP_CODES = {429, 500, 502, 503, 504}
NOT_FOUND_TEXT = "gene not found"

MSG_REQUEST_FAILED = "Error! gnomAD request failed after {n} attempt(s): {err}"
MSG_BAD_RESPONSE = "Error! Unexpected response from gnomAD: {detail}"
WARN_NOT_IN_GNOMAD = (
    "Gene {gene} was not found in gnomAD ({dataset}) under this symbol. "
    "Ranking will fall back to the number of ClinVar submitters instead of "
    "population allele frequency.")


# Request / cache
def build_query(symbol):
    return (
        "query { gene(gene_symbol: %s, reference_genome: %s) { gene_id symbol "
        "variants(dataset: %s) { variant_id chrom pos ref alt consequence "
        "hgvsc hgvsp transcript_id exome { ac an } genome { ac an } } } }"
        % (json.dumps(symbol), config.GENOME_BUILD, config.GNOMAD_DATASET))


def _post(symbol):
    """One GraphQL request with retry/backoff. Returns the parsed JSON."""
    body = json.dumps({"query": build_query(symbol)}).encode("utf-8")
    req = urllib.request.Request(
        config.GNOMAD_API_URL, data=body, method="POST",
        headers={"Content-Type": "application/json",
                 "User-Agent": config.USER_AGENT})
    last_err, attempt = None, 0
    for attempt in range(1, config.MAX_RETRIES + 1):
        try:
            with urllib.request.urlopen(
                    req, timeout=config.REQUEST_TIMEOUT_SECONDS) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as err:
            last_err = err
            if err.code not in RETRY_HTTP_CODES:
                break
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as err:
            last_err = err
        if attempt < config.MAX_RETRIES:
            time.sleep(2 ** attempt)
    raise RuntimeError(MSG_REQUEST_FAILED.format(n=attempt, err=last_err))


def cache_path(symbol):
    return config.CACHE_DIR / f"gnomad_{config.GNOMAD_DATASET}_{symbol}.json"


def _cache_is_fresh(path):
    if not path.exists():
        return False
    age_days = (time.time() - path.stat().st_mtime) / 86400
    return age_days <= config.CACHE_MAX_AGE_DAYS


def get_payload(symbol):
    """Cached payload if fresh, otherwise one request. Only responses that
    contain the gene are cached."""
    path = cache_path(symbol)
    if _cache_is_fresh(path):
        try:
            with open(path, encoding="utf-8") as f:
                payload = json.load(f)
            print(f"gnomAD: using cached response for {symbol} ({path.name}).")
            return payload
        except (OSError, ValueError):
            pass                              # unreadable cache: refetch
    print(f"gnomAD: requesting variants for {symbol} ({config.GNOMAD_DATASET})...")
    payload = _post(symbol)
    if ((payload or {}).get("data") or {}).get("gene"):
        config.CACHE_DIR.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + ".part")
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(payload, f)
        os.replace(tmp, path)
    return payload


# Pure parsing
def _counts(block):
    block = block or {}
    return int(block.get("ac") or 0), int(block.get("an") or 0)


def parse_response(payload):
    """GraphQL payload -> variant DataFrame, or None if gnomAD reports the
    gene as not found. Raises RuntimeError for any other problem."""
    payload = payload or {}
    gene = (payload.get("data") or {}).get("gene")
    if gene is None:
        messages = [e.get("message", "") for e in payload.get("errors") or []]
        if any(NOT_FOUND_TEXT in m.lower() for m in messages):
            return None
        raise RuntimeError(MSG_BAD_RESPONSE.format(
            detail="; ".join(messages) or "no gene data returned"))

    rows = []
    for v in gene.get("variants") or []:
        e_ac, e_an = _counts(v.get("exome"))
        g_ac, g_an = _counts(v.get("genome"))
        ac, an = e_ac + g_ac, e_an + g_an
        rows.append({
            "variant_key": v["variant_id"],
            "chromosome": str(v.get("chrom")),
            "position": int(v["pos"]),
            "ref": v.get("ref"), "alt": v.get("alt"),
            "consequence": v.get("consequence"),
            "hgvs_c": v.get("hgvsc"), "hgvs_p": v.get("hgvsp"),
            "transcript": v.get("transcript_id"),
            "exome_ac": e_ac, "exome_an": e_an,
            "genome_ac": g_ac, "genome_an": g_an,
            "ac": ac, "an": an,
            "allele_frequency": ac / an if an > 0 else 0.0,
        })
    df = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    return df.drop_duplicates("variant_key").reset_index(drop=True)


# Entry point
def search(inputs):
    """Returns (DataFrame, warnings), or (None, warnings) if the gene is not
    in gnomAD."""
    gene = inputs["gene_name"].upper()
    df = parse_response(get_payload(gene))
    if df is None:
        warning = WARN_NOT_IN_GNOMAD.format(
            gene=gene, dataset=config.GNOMAD_DATASET)
        return None, [warning]
    seen = int((df["ac"] > 0).sum())
    print(f"gnomAD: {len(df):,} variants for {gene} "
          f"({seen:,} with allele count > 0).")
    return df, []