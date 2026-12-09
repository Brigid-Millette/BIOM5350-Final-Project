"""
pipeline/output_writer.py  (Phase VI)

Writes the screen-design workbook (.xlsx):
  Summary | <rank>_<variant>_BE | <rank>_<variant>_PE | ... | Run info
Sheets follow variant rank; a variant's PE sheet follows its BE sheet.
Variants that are not base-editable get only a PE sheet.
"""

import json
import re
from datetime import datetime

import pandas as pd

import config

SUMMARY_COLUMNS = [
    "rank", "hgvs_c", "hgvs_p", "classification", "allele_frequency",
    "ranking_basis", "strand", "splice_adjacent", "context_status",
    "be_status", "be_editor", "be_edit_strand", "be_n_guides",
    "pe_status", "pe_n_designs",
]
GUIDE_SHEET_COLUMNS = [
    ("guide_name", "Guide"), ("protospacer", "Protospacer (plain, 5'-3')"),
    ("protospacer_marked", "Protospacer (target base in [ ])"),
    ("pam", "PAM"), ("editor_type", "Editor type"),
    ("edit_strand", "Strand edited"), ("guide_strand_edit", "Edit"),
    ("compatible_cas_variants", "Compatible Cas9 variants"),
]
SCREEN_COLUMNS = ["Editor", "Guide", "Protospacer (plain, 5'-3')", "PAM"]
PE_SHEET_COLUMNS = [
    ("design_rank", "Rank"), ("rank_in_protospacer", "Rank in protospacer"),
    ("pegRNA_name", "pegRNA"), ("protospacer", "Protospacer (plain, 5'-3')"),
    ("pam", "PAM"), ("protospacer_strand_transcript", "Strand (transcript)"),
    ("protospacer_strand_genomic", "Strand (genomic)"),
    ("nick_to_edit_distance", "Nick-to-edit distance"),
    ("spacer", "Spacer"), ("PBS_len", "PBS length"), ("PBS", "PBS"),
    ("RTT_len", "RTT length"), ("RTT", "RTT"),
    ("extension_3prime", "3' extension (RTT+PBS)"),
    ("edit_name", "Edit option"), ("n_silent_edits", "Silent edits (n)"),
    ("silent_edits", "Silent edits (+pos from nick)"),
    ("OptiPrime_score", "OptiPrime score"),
]


# Editor names
def editor_names(editing_type, cas_variant):
    """Full editor names for one editing type + Cas9 variant, one per generation.
    editor_names("ABE", "SpRY")   -> ["SpRY-ABE8e-V106W", "SpRY-ABE8.8"]
    editor_names("ABE", "SpCas9") -> ["ABE8e-V106W", "ABE8.8"]"""
    prefix = config.CAS_VARIANTS[cas_variant]["prefix"]
    return [f"{prefix}-{gen}" if prefix else gen
            for gen in config.EDITORS[editing_type]["generations"]]


def screen_table(guides):
    """guides: be_evaluator guide table for ONE variant. One row per
    guide x compatible Cas9 variant x editor generation."""
    rows = []
    for g in guides.to_dict("records"):
        for cas in str(g["compatible_cas_variants"]).split(";"):
            for name in editor_names(g["editor_type"], cas):
                rows.append({"Editor": name, "Guide": g["guide_name"],
                             "Protospacer (plain, 5'-3')": g["protospacer"],
                             "PAM": g["pam"], "_pos": g["guide_position"],
                             "_cas": list(config.CAS_VARIANTS).index(cas)})
    if not rows:
        return pd.DataFrame(columns=SCREEN_COLUMNS)
    df = pd.DataFrame(rows).sort_values(["_pos", "_cas"], kind="stable")
    return df[SCREEN_COLUMNS].reset_index(drop=True)


# Sheet names and layout
def _short(text, n):
    return re.sub(r"[^A-Za-z0-9]+", "", str(text))[:n]


def sheet_name(rank, hgvs_p, kind, used):
    label = _short(str(hgvs_p).replace("p.", ""), 14) or "var"
    base = f"{int(rank):02d}_{label}_{kind}"[:31]
    name, i = base, 2
    while name in used:
        name = f"{base[:28]}_{i}"
        i += 1
    used.add(name)
    return name


def _write_block(writer, sheet, title_rows, table, startrow):
    width = max((len(r) for r in title_rows), default=1)
    padded = [list(r) + [None] * (width - len(r)) for r in title_rows]
    pd.DataFrame(padded).to_excel(writer, sheet_name=sheet, header=False,
                                  index=False, startrow=0)
    table.to_excel(writer, sheet_name=sheet, index=False, startrow=startrow)


def _variant_header(rec, extra):
    return [["Variant", rec.get("hgvs_c"), rec.get("hgvs_p"), rec.get("variant_key")],
            ["Gene / disease", rec.get("gene"), rec.get("disease")],
            ["Transcript", rec.get("transcript"), "strand", rec.get("strand")]] + extra


def _autosize(ws):
    for col in ws.columns:
        width = max((len(str(c.value)) for c in col if c.value is not None),
                    default=8)
        ws.column_dimensions[col[0].column_letter].width = min(width + 2, 60)


def _run_info(inputs, warnings, meta):
    silent = inputs.get("silent_edits")
    if silent is None:
        silent = config.PE_SILENT_EDITS
    rows = [("Generated", datetime.now().isoformat(timespec="seconds")),
            
            ("Mode", inputs["mode"]), ("Gene", inputs["gene_name"]),
            ("Disease", inputs["disease_name"]),
            ("n / variant", inputs["n"] or inputs["variant"]),
            ("Genome build", config.GENOME_BUILD),
            ("gnomAD dataset", config.GNOMAD_DATASET),
            ("ClinVar source file date", meta.get("source_last_modified", "unknown")),
            ("OptiPrime cache tag", config.OPTIPRIME_CACHE_TAG),
            ("PE model note", "OptiPrime PE2-based model; no ngRNAs designed"),
            ("Allele frequency", "(exome+genome AC)/(exome+genome AN); missing "
                                 "callset AN filled with gene median"),
            ("Guide positions", ",".join(map(str, config.GUIDE_POSITIONS))),
            ("Editors", json.dumps(config.EDITORS)),
            ("Silent edits in PE jobs", "on" if inputs.get("silent_edits") or config.PE_SILENT_EDITS else "off"),]
    rows += [("Warning", w) for w in warnings]
    return pd.DataFrame(rows, columns=["Item", "Value"])


# Entry point
def output_path(inputs):
    def slug(t):
        return re.sub(r"[^A-Za-z0-9]+", "_", str(t)).strip("_")
    tag = (f"top{inputs['n']}" if inputs["mode"] == "top_n"
           else slug(inputs["variant"]))
    return (config.OUTPUT_DIR /
            f"{slug(inputs['gene_name'])}_{slug(inputs['disease_name'])}_{tag}_screen.xlsx")


def write_workbook(variants, be_guides, pe_designs, inputs, warnings=(), meta=None):
    """Returns the path of the written workbook."""
    if "rank" not in variants.columns:
        variants = variants.copy()
        variants.insert(0, "rank", range(1, len(variants) + 1))
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    path = output_path(inputs)
    used = {config.SUMMARY_SHEET, config.RUN_INFO_SHEET}
    cols = [c for c in SUMMARY_COLUMNS if c in variants.columns]

    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        variants[cols].to_excel(writer, sheet_name=config.SUMMARY_SHEET, index=False)

        for rec in variants.sort_values("rank").to_dict("records"):
            if rec.get("context_status") == "error":
                continue
            rank, hp = rec["rank"], rec.get("hgvs_p")

            g = be_guides[be_guides["variant_key"] == rec["variant_key"]]
            if rec.get("be_status") == "amenable" and len(g):
                name = sheet_name(rank, hp, "BE", used)
                head = _variant_header(rec, [
                    ["Editor type", rec.get("be_editor"), "strand edited",
                     rec.get("be_edit_strand"), "edit", rec.get("be_guide_strand_edit")],
                    [],
                    ["SCREEN TABLE (guide x Cas9 variant x editor generation)"]])
                screen = screen_table(g)
                _write_block(writer, name, head, screen, len(head))
                start = len(head) + len(screen) + 3
                pd.DataFrame([["GUIDES g3-g9"]]).to_excel(
                    writer, sheet_name=name, header=False, index=False, startrow=start - 1)
                gt = g[[c for c, _ in GUIDE_SHEET_COLUMNS]].rename(
                    columns=dict(GUIDE_SHEET_COLUMNS))
                gt.to_excel(writer, sheet_name=name, index=False, startrow=start)

            d = pe_designs[pe_designs["variant_key"] == rec["variant_key"]]
            if len(d):
                name = sheet_name(rank, hp, "PE", used)
                head = _variant_header(rec, [
                    ["Editor", ", ".join(config.EDITORS["PE"]["generations"]),
                     "model", "OptiPrime (PE2-based); no ngRNAs"], []])
                pt = d[[c for c, _ in PE_SHEET_COLUMNS if c in d.columns]].rename(
                    columns=dict(PE_SHEET_COLUMNS))
                _write_block(writer, name, head, pt, len(head))

        _run_info(inputs, list(warnings), meta or {}).to_excel(
            writer, sheet_name=config.RUN_INFO_SHEET, index=False)
        for ws in writer.book.worksheets:
            _autosize(ws)
    return path