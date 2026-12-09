"""
pipeline/be_evaluator.py

Decides whether each variant can be corrected by base editing and, if so,
extracts the candidate guides (protospacer + PAM) for positions in
config.GUIDE_POSITIONS.

The pathogenic change is the REVERSE of the edit the editor must make:
a pathogenic G>A (mutant A) is corrected by A>G (ABE).

Returns (variants_df, guides_df, warnings). Editor names (generations) are
NOT built here; output_writer crosses guides x compatible Cas9 variants x
config.EDITORS[editor_type]["generations"].
"""

import re

import pandas as pd

import config
from pipeline.dna_context_extractor import revcomp

#per-variant statuses on whether it is be ammenable
STATUS_OK = "amenable"
STATUS_NOT_BE = "not base-editable"
STATUS_CONTEXT_FAILED = "skipped (DNA context failed)"
STATUS_NO_CONTEXT = "skipped (no usable context)"

# (wild-type, mutant) in transcript-sense orientation ->
# (editor, strand edited, base that must sit at the target on the guide strand)
BE_RULES = {
    ("G", "A"): ("ABE", "sense", "A"),
    ("C", "T"): ("ABE", "antisense", "A"),
    ("T", "C"): ("CBE", "sense", "C"),
    ("A", "G"): ("CBE", "antisense", "C"),
}

#actual base edit of each ABE and CBE
GUIDE_EDIT = {"A": "A>G", "C": "C>T"}

#additional columns created during be screen
BE_COLUMNS = ["be_status", "be_editor", "be_edit_strand",
              "be_guide_strand_edit", "be_n_guides", "be_messages"]
GUIDE_COLUMNS = [
    "rank", "variant_key", "hgvs_c", "hgvs_p", "editor_type", "edit_strand",
    "guide_strand_edit", "guide_name", "guide_position", "protospacer",
    "protospacer_marked", "pam", "compatible_cas_variants",
]

#writes DNA context (left of variant, variant, right of variant) based on brackets
CONTEXT_RE = re.compile(r"([ACGTN]*)\[([ACGT])\]([ACGTN]*)")

#per-variant warnings
WARN_NO_GUIDES = ("{k} base-editable variant(s) have no guide that fits the "
                  "DNA window (check DNA_FLANK_BE / GUIDE_POSITIONS): {examples}")
WARN_INTERNAL = ("{k} variant(s) failed an internal strand consistency check "
                 "and were skipped: {examples}")

#returns True if a 3-nt PAM satisfies a pattern, where N matches any base
def pam_matches(pam, pattern):
    return len(pam) == len(pattern) and all(
        p == "N" or p == c for p, c in zip(pattern, pam))

#returns Cas9 variant matching the identified PAM
def compatible_cas(pam, editor_type):
    return [cas for cas in config.EDITORS[editor_type]["cas_variants"]
            if pam_matches(pam, config.CAS_VARIANTS[cas]["pam"])]

#result to fill for variants with no valid be
def _empty(status, message=""):
    return {"be_status": status, "be_editor": None, "be_edit_strand": None,
            "be_guide_strand_edit": None, "be_n_guides": 0,
            "be_messages": message}

#returns be information and candidate gRNAs per row
def _evaluate_row(rec):
    """Returns (be info dict, list of guide dicts)."""
    
    #skips rows that aren't verified
    if rec.get("context_status") == "error":
        return _empty(STATUS_CONTEXT_FAILED), []

    #determines compatible editor and appropriate strand using transcript-sense
    rule = BE_RULES.get((rec.get("wt_base_transcript_sense"),
                         rec.get("mut_base_transcript_sense")))
    if rule is None:
        return _empty(STATUS_NOT_BE, "prime editing only"), []
    editor, strand, target = rule

    #checks that expected mutant base is at bracketed position
    m = CONTEXT_RE.fullmatch(str(rec.get("context_transcript_sense")))
    if not m or m.group(2) != rec["mut_base_transcript_sense"]:
        return _empty(STATUS_NO_CONTEXT,
                      "context missing or bracketed base disagrees with the "
                      "mutant base"), []

    left, base, right = m.groups()
    plain = left + base + right
    idx = len(left)

    # trim to the user-configured base-editing window
    flank = config.DNA_FLANK_BE
    lo = max(0, idx - flank)
    plain, idx = plain[lo: idx + flank + 1], idx - lo

    # convert sequence to guide strand orientation: sense as-is, antisense = reverse complement
    if strand == "antisense":
        plain, idx = revcomp(plain), len(plain) - 1 - idx
    if plain[idx] != target:
        return _empty(STATUS_NO_CONTEXT,
                      f"internal: guide-strand base {plain[idx]} != {target}"), []

    guides = []
    
    #evaluates each editing window for protospacers and the corresponding guide position
    for p in config.GUIDE_POSITIONS:
        start = idx - (p - 1)
        end = start + config.PROTOSPACER_LENGTH
        
        #skip positions that would have protospacers cut off in the definied context window
        if start < 0 or end + config.PAM_LENGTH > len(plain):
            continue
        proto = plain[start:end]
        pam = plain[end: end + config.PAM_LENGTH]
        
        #only PAMs that have a corresponding editor assigned are kept
        cas = compatible_cas(pam, editor)
        if not cas:
            continue                      
        
        #stores guides, puts target in brackets, records Cas9 variants
        guides.append({
            "rank": rec.get("rank"), "variant_key": rec.get("variant_key"),
            "hgvs_c": rec.get("hgvs_c"), "hgvs_p": rec.get("hgvs_p"),
            "editor_type": editor, "edit_strand": strand,
            "guide_strand_edit": GUIDE_EDIT[target],
            "guide_name": f"g{p}", "guide_position": p,
            "protospacer": proto,
            "protospacer_marked": proto[:p - 1] + "[" + proto[p - 1] + "]" + proto[p:],
            "pam": pam, "compatible_cas_variants": ";".join(cas),
        })
    
    #summarize per variant the be screen results
    info = {"be_status": STATUS_OK, "be_editor": editor,
            "be_edit_strand": strand, "be_guide_strand_edit": GUIDE_EDIT[target],
            "be_n_guides": len(guides), "be_messages": ""}
    return info, guides

#evaluates all variants. input df is the variant table after dna_context_extractor.add_context
def evaluate(df):
    infos, guides = [], []
    for rec in df.to_dict("records"):
        info, g = _evaluate_row(rec)
        infos.append(info)
        guides.extend(g)

    out = pd.concat([df.reset_index(drop=True),
                     pd.DataFrame(infos, columns=BE_COLUMNS)], axis=1)
    guide_df = pd.DataFrame(guides, columns=GUIDE_COLUMNS)

    warnings = []
    ok = out[out["be_status"] == STATUS_OK]
    no_guides = ok[ok["be_n_guides"] == 0]
    if len(no_guides):
        warnings.append(WARN_NO_GUIDES.format(
            k=len(no_guides),
            examples=", ".join(no_guides["hgvs_c"].head(3))))
    internal = out[out["be_messages"].str.startswith("internal", na=False)]
    if len(internal):
        warnings.append(WARN_INTERNAL.format(
            k=len(internal), examples=", ".join(internal["hgvs_c"].head(3))))

    counts = out["be_status"].value_counts()
    print(f"Base editing: {len(out)} variant(s): {len(ok)} amenable "
          f"({int((ok['be_editor'] == 'ABE').sum())} ABE, "
          f"{int((ok['be_editor'] == 'CBE').sum())} CBE), "
          f"{counts.get(STATUS_NOT_BE, 0)} not base-editable, "
          f"{counts.get(STATUS_CONTEXT_FAILED, 0) + counts.get(STATUS_NO_CONTEXT, 0)} "
          f"skipped; {len(guide_df)} candidate guide(s).")
    return out, guide_df, warnings