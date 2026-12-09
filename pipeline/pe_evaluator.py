"""
pipeline/pe_evaluator.py  (Phase V)

Designs pegRNAs with a local copy of OptiPrime (external tool, run as a
subprocess in its own environment). No nicking guides (ngRNAs) are designed.

For each variant with a usable DNA context, every NGG protospacer (either
strand) that places the edit within config.PE_MIN/MAX_NICK_TO_EDIT bases
downstream of the nick becomes one OptiPrime job. The edit is the CORRECTION:
unedited = mutant sequence, edited = wild-type sequence.

evaluate(df) -> (variants_df, designs_df, warnings)
"""

import json
import re
import subprocess
import tempfile
import hashlib
from pathlib import Path

import pandas as pd

import config
from pipeline.dna_context_extractor import revcomp

STATUS_DESIGNED = "designed"
STATUS_NO_SITE = "no suitable protospacer"
STATUS_NO_RESULTS = "no pegRNAs returned"
STATUS_TOOL_FAILED = "failed (OptiPrime error)"
STATUS_CONTEXT_FAILED = "skipped (DNA context failed)"
STATUS_NO_CONTEXT = "skipped (no usable context)"
STATUS_CAPPED = "skipped (PE variant cap)"
STATUS_SKIPPED_FLAG = "skipped (--skip-pe)"

PE_COLUMNS = ["pe_status", "pe_n_protospacers", "pe_n_designs", "pe_messages"]
DESIGN_COLUMNS = [
    "variant_rank", "variant_key", "hgvs_c", "hgvs_p", "editor_type",
    "design_rank", "rank_in_protospacer", "pegRNA_name",
    "protospacer_strand_transcript", "protospacer_strand_genomic",
    "protospacer", "pam", "nick_to_edit_distance", "spacer", "RTT_len",
    "PBS_len", "RTT", "PBS", "extension_3prime", "OptiPrime_score",
]
RESULT_COLUMNS = ["pegRNA_name", "edit_name", "RTT_len", "PBS_len", "spacer",
                  "RTT", "PBS", "OptiPrime_score"]

CONTEXT_RE = re.compile(r"([ACGTN]*)\[([ACGT])\]([ACGTN]*)")
NICK_OFFSET = config.PROTOSPACER_LENGTH - 3     # nick is 3 bp before the PAM

MSG_NO_TOOL = ("Error! OptiPrime not found (looked for {py} and "
               "{src}/DESIGN_PE.py). See README for how to install it.")
MSG_TIMEOUT = "Error! OptiPrime did not finish within {s} seconds."
WARN_NO_SITE = ("{k} variant(s) have no NGG protospacer placing the edit "
                "{lo}-{hi} bases after the nick: {examples}")
WARN_FAILED = ("OptiPrime failed for {k} protospacer job(s); those sites have "
               "no designs: {examples}")
WARN_SPACER = ("{k} OptiPrime design(s) were dropped because their spacer did "
               "not match the expected protospacer.")
WARN_CAPPED = ("Prime editing was run for the first {k} variant(s) only "
               "(PE_MAX_VARIANTS); {m} lower-ranked variant(s) were not "
               "designed. Raise PE_MAX_VARIANTS in config.py to include them.")


def pam_matches(pam, pattern):
    return len(pam) == len(pattern) and all(
        p == "N" or p == c for p, c in zip(pattern, pam))


def parse_context(rec):
    """-> (unedited, edited, edit_index) in transcript-sense orientation, or
    None. unedited carries the mutant base, edited the wild-type base."""
    m = CONTEXT_RE.fullmatch(str(rec.get("context_transcript_sense")))
    wt = rec.get("wt_base_transcript_sense")
    mut = rec.get("mut_base_transcript_sense")
    if (not m or m.group(2) != mut or not isinstance(wt, str)
            or len(wt) != 1 or wt not in "ACGT"):
        return None
    left, _, right = m.groups()
    return left + mut + right, left + wt + right, len(left)


def candidate_jobs(unedited, edited, idx):
    """All qualifying protospacers on both strands, each with its job
    sequences. Coordinates in the dicts are relative to the strand searched."""
    pad, down = config.PE_PAD_UPSTREAM, config.PE_DOWNSTREAM_AFTER_PAM
    plen, pam_len = config.PROTOSPACER_LENGTH, config.PAM_LENGTH
    pattern = config.CAS_VARIANTS["SpCas9"]["pam"]
    jobs = []
    for strand in ("sense", "antisense"):
        u, e, i = unedited, edited, idx
        if strand == "antisense":
            u, e, i = revcomp(u), revcomp(e), len(u) - 1 - idx
        for s in range(pad, len(u)):
            end = s + plen + pam_len + down
            if end > len(u):
                break
            distance = i - (s + NICK_OFFSET) + 1
            if not config.PE_MIN_NICK_TO_EDIT <= distance <= config.PE_MAX_NICK_TO_EDIT:
                continue
            pam = u[s + plen: s + plen + pam_len]
            if not pam_matches(pam, pattern):
                continue
            start = s - pad
            ju, je = u[start:end], e[start:end]
            if set(ju) - set("ACGT"):
                continue
            k = i - start
            jobs.append({
                "strand": strand, "site": s, "protospacer": u[s: s + plen],
                "pam": pam, "distance": distance, "unedited": ju,
                "edit_segments": [[je[:k]], [je[k]], [je[k + 1:]]],
            })
    return jobs


def _genomic_strand(gene_strand, protospacer_strand):
    if gene_strand not in ("+", "-"):
        return None
    same = protospacer_strand == "sense"
    return gene_strand if same else ("-" if gene_strand == "+" else "+")


# Running the external tool (with a per-job cache)
def _call(job_list, tmp, out, tag):
    src = Path(config.OPTIPRIME_SRC)
    job_file = tmp / f"jobs_{tag}.json"
    job_file.write_text(json.dumps([
        {"name": j["name"], "unedited": j["unedited"],
         "edit_segments": j["edit_segments"]} for j in job_list]))
    weights = sorted(str(p) for p in (src / "weights").iterdir())
    cmd = [str(config.OPTIPRIME_PYTHON), "DESIGN_PE.py", "run",
           "--run_data", str(job_file),
           "--graph_rx", str(src / "graphs" / "pe_model.rx"),
           "--weight_dirs", *weights, "--out_path", str(out)]
    try:
        proc = subprocess.run(cmd, cwd=src, capture_output=True, text=True,
                              timeout=config.OPTIPRIME_TIMEOUT_SECONDS)
    except subprocess.TimeoutExpired as err:
        raise RuntimeError(MSG_TIMEOUT.format(
            s=config.OPTIPRIME_TIMEOUT_SECONDS)) from err
    return proc.returncode, (proc.stderr or "")[-300:].strip()


def _cache_key(job):
    payload = json.dumps([job["unedited"], job["edit_segments"],
                          config.OPTIPRIME_CACHE_TAG])
    return hashlib.sha256(payload.encode()).hexdigest()[:24]


def _cache_path(key):
    return Path(config.CACHE_DIR) / "optiprime" / f"{key}.tsv.gz"


def _run_uncached(jobs):
    """Runs the tool on jobs. -> ({name: DataFrame}, {name: error text})."""
    results, failed = {}, {}
    with tempfile.TemporaryDirectory(prefix="optiprime_") as tmp:
        tmp = Path(tmp)
        out = tmp / "out"

        def result_file(name):
            return out / name / "full_results.txt.gz"

        rc, err = _call(jobs, tmp, out, "all")
        missing = [j for j in jobs if not result_file(j["name"]).exists()]
        if missing and rc == 0:
            for j in missing:
                failed[j["name"]] = "no output written"
        elif missing:               # one bad job aborts the batch: retry singly
            for n, j in enumerate(missing):
                _call([j], tmp, out, f"retry{n}")
                if not result_file(j["name"]).exists():
                    failed[j["name"]] = err or "OptiPrime exited with an error"
        for j in jobs:
            if result_file(j["name"]).exists():
                results[j["name"]] = pd.read_csv(result_file(j["name"]), sep="\t")
    return results, failed


def run_optiprime(jobs):
    """-> ({job name: results DataFrame}, {job name: error text}).
    Identical jobs (same sequences) are run once; results are cached on disk."""
    src, py = Path(config.OPTIPRIME_SRC), Path(config.OPTIPRIME_PYTHON)
    if not py.exists() or not (src / "DESIGN_PE.py").exists():
        raise RuntimeError(MSG_NO_TOOL.format(py=py, src=src))

    keys = {j["name"]: _cache_key(j) for j in jobs}
    unique = {}
    for j in jobs:
        unique.setdefault(keys[j["name"]], j)

    have = {}
    for key in unique:
        path = _cache_path(key)
        if path.exists():
            try:
                have[key] = pd.read_csv(path, sep="\t")
            except (OSError, ValueError):
                pass                      # unreadable cache entry: recompute
    todo = [j for k, j in unique.items() if k not in have]
    print(f"OptiPrime: {len(jobs)} job(s), {len(unique)} unique, "
          f"{len(have)} cached, {len(todo)} to run"
          + (f" (about {len(todo) * config.PE_SECONDS_PER_JOB / 60:.0f} min)."
             if todo else "."))

    failed_by_key = {}
    if todo:
        res, fail = _run_uncached(todo)
        for j in todo:
            key = keys[j["name"]]
            if j["name"] in res:
                have[key] = res[j["name"]]
                _cache_path(key).parent.mkdir(parents=True, exist_ok=True)
                res[j["name"]].to_csv(_cache_path(key), sep="\t", index=False)
            else:
                failed_by_key[key] = fail.get(j["name"], "failed")

    results = {j["name"]: have[keys[j["name"]]] for j in jobs
               if keys[j["name"]] in have}
    failed = {j["name"]: failed_by_key[keys[j["name"]]] for j in jobs
              if keys[j["name"]] in failed_by_key}
    return results, failed


# Assembling the design table
def _designs_for(job, res, rec):
    d = res[RESULT_COLUMNS].copy()
    d["spacer"] = d["spacer"].str.upper()
    # the tool may add or swap the spacer's first base for U6 transcription
    ok = d["spacer"].str[-(config.PROTOSPACER_LENGTH - 1):] == job["protospacer"][1:]
    n_bad = int((~ok).sum())
    d = d[ok].copy()
    d["extension_3prime"] = d["RTT"] + d["PBS"]
    d["protospacer_strand_transcript"] = job["strand"]
    d["protospacer_strand_genomic"] = _genomic_strand(rec.get("strand"), job["strand"])
    d["protospacer"] = job["protospacer"]
    d["pam"] = job["pam"]
    d["nick_to_edit_distance"] = job["distance"]
    return d, n_bad

def _info(status, n_proto=0, n_designs=0, message=""):
    return {"pe_status": status, "pe_n_protospacers": n_proto,
            "pe_n_designs": n_designs, "pe_messages": message}


def evaluate(df, skip=False):
    df = df.reset_index(drop=True)
    recs = df.to_dict("records")

    if skip:
        out = pd.concat([df, pd.DataFrame(
            [_info(STATUS_SKIPPED_FLAG)] * len(df), columns=PE_COLUMNS)], axis=1)
        print("Prime editing: skipped (--skip-pe).")
        return out, pd.DataFrame(columns=DESIGN_COLUMNS), []

    infos, jobs, n_with_sites, n_capped = {}, [], 0, 0
    for vi, rec in enumerate(recs):
        if rec.get("context_status") == "error":
            infos[vi] = _info(STATUS_CONTEXT_FAILED)
            continue
        parsed = parse_context(rec)
        if parsed is None:
            infos[vi] = _info(STATUS_NO_CONTEXT,
                              message="context missing or bracketed base disagrees")
            continue
        cands = candidate_jobs(*parsed)
        if not cands:
            infos[vi] = _info(STATUS_NO_SITE)
            continue
        if n_with_sites >= config.PE_MAX_VARIANTS:
            infos[vi] = _info(STATUS_CAPPED, len(cands))
            n_capped += 1
            continue
        n_with_sites += 1
        for c in cands:
            c["name"] = f"v{vi}_{c['strand'][0]}{c['site']}"
            c["vi"] = vi
        jobs.extend(cands)

    if len(jobs) <= 12:                      # show the sites (small runs only)
        for j in jobs:
            print(f"  PE site: {j['strand']:9s} {j['protospacer']} "
                  f"{j['pam']}  nick-to-edit distance {j['distance']}")

    results, failed = run_optiprime(jobs) if jobs else ({}, {})

    designs, n_dropped = [], 0
    for vi, rec in enumerate(recs):
        if vi in infos:
            continue
        mine = [j for j in jobs if j["vi"] == vi]
        parts = []
        for j in mine:
            if j["name"] in results:
                d, bad = _designs_for(j, results[j["name"]], rec)
                n_dropped += bad
                if len(d):
                    d = (d.sort_values("OptiPrime_score", ascending=False,
                                       kind="stable")
                          .head(config.PE_MAX_PER_PROTOSPACER)
                          .reset_index(drop=True))
                    d.insert(0, "rank_in_protospacer", range(1, len(d) + 1))
                    parts.append(d)
        n_failed = sum(j["name"] in failed for j in mine)
        if not parts:
            status = STATUS_TOOL_FAILED if n_failed else STATUS_NO_RESULTS
            infos[vi] = _info(status, len(mine))
            continue
        d = (pd.concat(parts).sort_values("OptiPrime_score", ascending=False,
                                          kind="stable")
               .head(config.PE_MAX_OUTPUTS).reset_index(drop=True))
        d.insert(0, "design_rank", range(1, len(d) + 1))
        d["variant_rank"] = rec.get("rank")
        d["variant_key"] = rec.get("variant_key")
        d["hgvs_c"] = rec.get("hgvs_c")
        d["hgvs_p"] = rec.get("hgvs_p")
        d["editor_type"] = "PE"
        designs.append(d[DESIGN_COLUMNS])
        msg = f"{n_failed} protospacer job(s) failed" if n_failed else ""
        infos[vi] = _info(STATUS_DESIGNED, len(mine), len(d), msg)

    out = pd.concat([df, pd.DataFrame([infos[i] for i in range(len(df))],
                                      columns=PE_COLUMNS)], axis=1)
    design_df = (pd.concat(designs, ignore_index=True) if designs
                 else pd.DataFrame(columns=DESIGN_COLUMNS))

    warnings = []
    no_site = out[out["pe_status"] == STATUS_NO_SITE]
    if len(no_site):
        warnings.append(WARN_NO_SITE.format(
            k=len(no_site), lo=config.PE_MIN_NICK_TO_EDIT,
            hi=config.PE_MAX_NICK_TO_EDIT,
            examples=", ".join(no_site["hgvs_c"].head(3))))
    if n_capped:
        warnings.append(WARN_CAPPED.format(k=n_with_sites, m=n_capped))
    if failed:
        warnings.append(WARN_FAILED.format(
            k=len(failed), examples="; ".join(list(failed)[:3])))
    if n_dropped:
        warnings.append(WARN_SPACER.format(k=n_dropped))

    counts = out["pe_status"].value_counts()
    print(f"Prime editing: {len(out)} variant(s): "
          f"{counts.get(STATUS_DESIGNED, 0)} designed "
          f"({len(jobs)} protospacer job(s), {len(design_df)} pegRNA(s) kept), "
          f"{counts.get(STATUS_NO_SITE, 0)} without a usable protospacer, "
          f"{counts.get(STATUS_CAPPED, 0)} over the variant cap, "
          f"{counts.get(STATUS_TOOL_FAILED, 0) + counts.get(STATUS_NO_RESULTS, 0)} "
          f"failed, "
          f"{counts.get(STATUS_CONTEXT_FAILED, 0) + counts.get(STATUS_NO_CONTEXT, 0)} "
          f"skipped.")
    return out, design_df, warnings