"""
pipeline/dna_context_extractor.py  (Phase III)

For each variant row (from clinvar_searcher / match_clinvar_and_gnomad) this adds:
  - the DNA context around the variant with the PATHOGENIC allele in [brackets],
    both as on the genome's + strand and in the gene's transcript (sense)
    orientation,
  - exon number and a splice-adjacent flag (from the RefSeq annotation),
  - three verification checks, applied per variant:
        ref_check      genome base at ClinVar's position == ClinVar ref
        codon_check    the codon read from the genome, with the alt allele
                       applied, gives the amino acids named in hgvs_p
        position_check c. number maps (via exons) to ClinVar's position
  - context_status: ok / warning / error. Error rows get no context and are
    skipped downstream; they never stop the other rows.

Coordinates: ClinVar positions are 1-based; internal positions are 0-based.
"""

import re

import pandas as pd

import config

NEW_COLUMNS = [
    "context_genomic_plus", "context_transcript_sense",
    "wt_base_genomic_plus", "mut_base_genomic_plus",
    "wt_base_transcript_sense", "mut_base_transcript_sense",
    "annotation_transcript", "exon_number", "exon_boundary_distance",
    "splice_adjacent", "ref_check", "codon_check", "position_check",
    "context_status", "context_messages", "context_cds_frame_sense"
]

GENEPRED_COLUMNS = [
    "bin", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd",
    "exonCount", "exonStarts", "exonEnds", "score", "name2", "cdsStartStat",
    "cdsEndStat", "exonFrames",
]
GENEPRED_USE = ["name", "chrom", "strand", "cdsStart", "cdsEnd",
                "exonStarts", "exonEnds"]

C_RE = re.compile(r"^c\.(\d+)([ACGT])>([ACGT])$")
P_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*)$")

_COMP = str.maketrans("ACGTN", "TGCAN")
_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: _AAS[16 * i + 4 * j + k]
               for i, a in enumerate(_BASES)
               for j, b in enumerate(_BASES)
               for k, c in enumerate(_BASES)}
AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
       "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
       "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
       "Y": "Tyr", "V": "Val", "*": "Ter", "X": "???"}

MSG_NO_GENOME = (
    "Error! Reference genome not found at {path}. Build it with "
    "tools/make_bgzf_genome.py (see README).")

MSG_BAD_GENOME = (
    "Error! Could not read the reference genome at {path} ({err}). It must be "
    "BGZF-compressed (not plain gzip or unzipped); rebuild it with "
    "tools/make_bgzf_genome.py (see README).")

WARN_NO_ANNOTATION = (
    "RefSeq annotation not found at {path}; exon numbers, the splice-adjacent "
    "flag, and the codon/position checks were skipped (marked 'unverifiable').")
WARN_ERRORS = ("{k} variant(s) failed DNA-context verification and are "
               "excluded from downstream steps: {examples}")


# Pure helpers
def complement(seq):
    return seq.translate(_COMP)


def revcomp(seq):
    return seq.translate(_COMP)[::-1]


def to_ucsc_chrom(chromosome):
    c = str(chromosome)
    if c.startswith("chr"):
        return c
    return "chrM" if c in ("MT", "M") else f"chr{c}"


def translate_codon(codon):
    return CODON_TABLE.get(codon, "X")


def coding_segments(tx):
    """Coding stretches (0-based, half-open) in 
    order."""
    segs = []
    for s, e in tx["exons"]:
        s2, e2 = max(s, tx["cds_start"]), min(e, tx["cds_end"])
        if s2 < e2:
            segs.append((s2, e2))
    return segs[::-1] if tx["strand"] == "-" else segs


def c_to_genomic(c_pos, tx):
    """0-based genomic position of coding base c.<c_pos>, or None if beyond
    the annotated CDS."""
    remaining = c_pos - 1
    for s, e in coding_segments(tx):
        if remaining < e - s:
            return s + remaining if tx["strand"] == "+" else e - 1 - remaining
        remaining -= e - s
    return None

def c_position(g, tx):
    """1-based c. number of 0-based genomic position g, or None if not coding."""
    cum = 0
    for s, e in coding_segments(tx):
        if s <= g < e:
            return cum + (g - s if tx["strand"] == "+" else e - 1 - g) + 1
        cum += e - s
    return None


def frame_string(tx, start, end):
    """Codon position per base of genomic window [start, end), in sense order."""
    chars = []
    for g in range(start, end):
        c = c_position(g, tx)
        chars.append("." if c is None else str((c - 1) % 3 + 1))
    s = "".join(chars)
    return s[::-1] if tx["strand"] == "-" else s

def exon_info(pos0, tx):
    """(exon number in transcript order, distance to nearest exon-exon
    junction in bases (0 = the exon's first/last base), splice_adjacent), or
    None if pos0 is not inside an exon. The transcript's outer ends are not
    junctions."""
    exons = sorted(tx["exons"])
    n = len(exons)
    for i, (s, e) in enumerate(exons):
        if s <= pos0 < e:
            d_left = pos0 - s if i > 0 else float("inf")
            d_right = e - 1 - pos0 if i < n - 1 else float("inf")
            dist = min(d_left, d_right)
            number = i + 1 if tx["strand"] == "+" else n - i
            return (number,
                    None if dist == float("inf") else int(dist),
                    dist < config.SPLICE_WINDOW)
    return None


def _fetch(chrom_seq, start, end):
    return chrom_seq[start:end].seq.upper()


def find_transcript(transcripts, name, chrom):
    """(transcript dict or None, version_mismatch flag)."""
    for tx in transcripts.get(name, []):
        if tx["chrom"] == chrom:
            return dict(tx, name=name), False
    base = name.split(".")[0]
    for other, txs in transcripts.items():
        if other.split(".")[0] == base:
            for tx in txs:
                if tx["chrom"] == chrom:
                    return dict(tx, name=other), True
    return None, False


def check_codon(chrom_seq, c_pos, pos0, alt, tx, hgvs_p):
    """Returns (status, message). The codon's three bases are mapped one by
    one, so codons that span an intron are handled."""
    k = (c_pos - 1) // 3
    cds_pos = [c_to_genomic(3 * k + i, tx) for i in (1, 2, 3)]
    if None in cds_pos:
        return "unverifiable", "codon runs past the annotated CDS"
    if pos0 not in cds_pos:
        return "fail", (f"ClinVar position is not inside codon {k + 1} "
                        f"(the annotation puts c.{c_pos} at a different base)")
    m = P_RE.match(hgvs_p or "")
    if not m:
        return "unverifiable", "no usable protein change to compare against"

    bases = [_fetch(chrom_seq, p, p + 1) for p in cds_pos]
    alt_t = alt
    if tx["strand"] == "-":
        bases = [complement(b) for b in bases]
        alt_t = complement(alt)
    mutated = list(bases)
    mutated[cds_pos.index(pos0)] = alt_t
    wt_aa = AA3[translate_codon("".join(bases))]
    mut_aa = AA3[translate_codon("".join(mutated))]

    p_wt, p_num, p_mut = m.groups()
    p_mut = "Ter" if p_mut == "*" else p_mut
    if (wt_aa, mut_aa, int(p_num)) != (p_wt, p_mut, k + 1):
        return "fail", (f"genome gives {wt_aa}{k + 1}{mut_aa} but ClinVar says "
                        f"{p_wt}{p_num}{p_mut}")
    return "pass", ""


# Data loading
def load_genome():
    path = config.GENOME_FASTA
    if not path.exists():
        raise RuntimeError(MSG_NO_GENOME.format(path=path))
    from pyfaidx import Fasta        # imported here so tests need no pyfaidx
    try:
        return Fasta(str(path), sequence_always_upper=True)
    except Exception as err:         # pyfaidx raises several types for bad files
        raise RuntimeError(MSG_BAD_GENOME.format(path=path, err=err)) from err


def load_transcripts(names, path=None):
    """{transcript name: [tx dicts]} for the requested names (any version).
    Returns None if the annotation file is missing."""
    path = path or config.REFSEQ_ANNOTATION
    if not path.exists():
        return None
    wanted = {n.split(".")[0] for n in names}
    df = pd.read_csv(path, sep="\t", header=None, names=GENEPRED_COLUMNS,
                     usecols=GENEPRED_USE, dtype=str)
    df = df[df["name"].str.split(".").str[0].isin(wanted)]
    out = {}
    for r in df.itertuples():
        starts = [int(x) for x in r.exonStarts.strip(",").split(",")]
        ends = [int(x) for x in r.exonEnds.strip(",").split(",")]
        out.setdefault(r.name, []).append({
            "chrom": r.chrom, "strand": r.strand,
            "cds_start": int(r.cdsStart), "cds_end": int(r.cdsEnd),
            "exons": list(zip(starts, ends)),
        })
    return out


# Per-variant analysis
def analyze(row, genome, transcripts, flank):
    res = {c: None for c in NEW_COLUMNS}
    res["ref_check"] = res["codon_check"] = res["position_check"] = "unverifiable"
    errors, warns = [], []

    def finish():
        res["context_status"] = ("error" if errors
                                 else "warning" if warns else "ok")
        res["context_messages"] = "; ".join(errors + warns)
        if errors:        # never leave partial context on a failed variant
            for c in ("context_genomic_plus", "context_transcript_sense"):
                res[c] = None
        return res

    chrom = to_ucsc_chrom(row["chromosome"])
    pos0 = int(row["position"]) - 1
    ref, alt = row["ref"], row["alt"]

    try:
        chrom_seq = genome[chrom]
        chrom_len = len(chrom_seq)
    except (KeyError, ValueError):
        errors.append(f"chromosome {chrom} not found in reference genome")
        return finish()
    if not 0 <= pos0 < chrom_len:
        errors.append(f"position {row['position']} is outside {chrom}")
        return finish()

    # check 1: reference base
    base = _fetch(chrom_seq, pos0, pos0 + 1)
    res["ref_check"] = "pass" if base == ref else "fail"
    if base != ref:
        errors.append(f"genome base {base} at {chrom}:{row['position']} does "
                      f"not match ClinVar ref {ref}")
        return finish()

    # transcript and strand
    m = C_RE.match(str(row["hgvs_c"]))
    tx, version_mismatch = (None, False)
    if transcripts is not None:
        tx, version_mismatch = find_transcript(
            transcripts, str(row["transcript"]), chrom)
    strand = row.get("strand")
    if tx is not None:
        res["annotation_transcript"] = tx["name"]
        if version_mismatch:
            warns.append(f"annotation has {tx['name']}, not "
                         f"{row['transcript']}; checks are advisory")
        if strand in ("+", "-") and tx["strand"] != strand:
            errors.append("strand from ClinVar alleles disagrees with the "
                          "annotation")
            return finish()
        if strand not in ("+", "-"):
            strand = tx["strand"]
            warns.append("strand taken from annotation")
    if strand not in ("+", "-"):
        errors.append("could not determine the gene strand")
        return finish()

    wt_t = complement(ref) if strand == "-" else ref
    mut_t = complement(alt) if strand == "-" else alt
    if m and (m.group(2), m.group(3)) != (wt_t, mut_t):
        errors.append("c. alleles do not match ClinVar alleles in transcript "
                      "orientation")
        return finish()

    # checks 2 and 3, exon info
    if tx is None:
        warns.append("transcript not in annotation; codon/position checks "
                     "unverifiable")
    elif m:
        c_pos = int(m.group(1))
        mapped = c_to_genomic(c_pos, tx)
        if mapped is None:
            res["position_check"] = "unverifiable"
        elif mapped == pos0:
            res["position_check"] = "pass"
        else:
            res["position_check"] = "fail"
            warns.append(f"annotation maps c.{c_pos} {mapped - pos0:+d} base(s) "
                         "from ClinVar's position")
        status, msg = check_codon(chrom_seq, c_pos, pos0, alt, tx,
                                  row.get("hgvs_p"))
        res["codon_check"] = status
        if status == "fail":
            (warns if version_mismatch else errors).append(f"codon check: {msg}")
        elif status == "unverifiable":
            warns.append(f"codon check: {msg}")
        info = exon_info(pos0, tx)
        if info:
            res["exon_number"], res["exon_boundary_distance"], \
                res["splice_adjacent"] = info
        else:
            warns.append("variant is not inside an annotated exon")
    if errors:
        return finish()

    # context windows
    start, end = max(0, pos0 - flank), min(chrom_len, pos0 + 1 + flank)
    left, right = _fetch(chrom_seq, start, pos0), _fetch(chrom_seq, pos0 + 1, end)
    res["context_genomic_plus"] = f"{left}[{alt}]{right}"
    res["context_transcript_sense"] = (
        f"{revcomp(right)}[{mut_t}]{revcomp(left)}" if strand == "-"
        else res["context_genomic_plus"])
    res.update(wt_base_genomic_plus=ref, mut_base_genomic_plus=alt,
               wt_base_transcript_sense=wt_t, mut_base_transcript_sense=mut_t)
    res["context_cds_frame_sense"] = (frame_string(tx, start, end)
                                      if tx is not None else None)
    return finish()


# Entry point
def add_context(df, genome=None, transcripts="load"):
    """Returns (df with NEW_COLUMNS appended, warnings). Genome and
    transcripts can be supplied (tests); otherwise they are loaded."""
    warnings = []
    if genome is None:
        genome = load_genome()
    if isinstance(transcripts, str) and transcripts == "load":
        transcripts = load_transcripts(set(df["transcript"].dropna()))
        if transcripts is None:
            warnings.append(WARN_NO_ANNOTATION.format(
                path=config.REFSEQ_ANNOTATION))

    flank = config.DNA_FLANK_PE
    rows = [analyze(r, genome, transcripts, flank)
            for r in df.to_dict("records")]
    out = pd.concat([df.reset_index(drop=True),
                     pd.DataFrame(rows, columns=NEW_COLUMNS)], axis=1)

    counts = out["context_status"].value_counts()
    print(f"DNA context: {len(out)} variant(s): "
          f"{counts.get('ok', 0)} ok, {counts.get('warning', 0)} with "
          f"warnings, {counts.get('error', 0)} failed; "
          f"{int(out['splice_adjacent'].fillna(False).astype(bool).sum())} "
          f"splice-adjacent.")
    bad = out[out["context_status"] == "error"]
    if len(bad):
        examples = "; ".join(f"{r.hgvs_c}: {r.context_messages}"
                             for r in bad.head(3).itertuples())
        warnings.append(WARN_ERRORS.format(k=len(bad), examples=examples))
    return out, warnings


def usable(df):
    """Rows that passed verification (downstream stages use this)."""
    return df[df["context_status"] != "error"].reset_index(drop=True)