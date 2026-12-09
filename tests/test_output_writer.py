"""Run:  python3 -m pytest -v -k output"""

import pandas as pd
import pytest
from openpyxl import load_workbook

import config
from pipeline import output_writer as ow


def guides():
    return pd.DataFrame([
        {"variant_key": "k1", "hgvs_c": "c.1G>A", "hgvs_p": "p.Gly1Arg", "editor_type": "ABE",
         "edit_strand": "sense", "guide_strand_edit": "A>G", "guide_name": "g4", "guide_position": 4,
         "protospacer": "ACCAGGTTCATCAACATCAA", "protospacer_marked": "ACC[A]GGTTCATCAACATCAA",
         "pam": "GGA", "compatible_cas_variants": "SpG;SpRY"},
        {"variant_key": "k1", "hgvs_c": "c.1G>A", "hgvs_p": "p.Gly1Arg", "editor_type": "ABE",
         "edit_strand": "sense", "guide_strand_edit": "A>G", "guide_name": "g5", "guide_position": 5,
         "protospacer": "AACCAGGTTCATCAACATCA", "protospacer_marked": "AACC[A]GGTTCATCAACATCA",
         "pam": "AGG", "compatible_cas_variants": "SpCas9;SpG;SpRY"}])


def test_output_editor_names():
    assert ow.editor_names("ABE", "SpCas9") == ["ABE8e-V106W", "ABE8.8"]
    assert ow.editor_names("ABE", "SpG") == ["SpG-ABE8e-V106W", "SpG-ABE8.8"]
    assert ow.editor_names("ABE", "SpRY") == ["SpRY-ABE8e-V106W", "SpRY-ABE8.8"]
    assert ow.editor_names("CBE", "SpRY") == ["SpRY-CBE"]


def test_output_screen_table_counts_and_order():
    t = ow.screen_table(guides())
    assert len(t) == (2 + 2) + (2 + 2 + 2)          # g4: SpG,SpRY; g5: SpCas9,SpG,SpRY; x2 generations
    assert list(t["Guide"][:4]) == ["g4"] * 4
    assert list(t["Editor"][:4]) == ["SpG-ABE8e-V106W", "SpG-ABE8.8",
                                     "SpRY-ABE8e-V106W", "SpRY-ABE8.8"]
    assert set(t[t.Guide == "g5"]["Editor"]) >= {"ABE8e-V106W", "ABE8.8"}
    assert not t["Protospacer (plain, 5'-3')"].str.contains(r"\[").any()


def test_output_sheet_names_unique_and_short():
    used = set()
    names = [ow.sheet_name(1, "p.Gly390Arg", "BE", used) for _ in range(3)]
    assert len(set(names)) == 3 and all(len(n) <= 31 for n in names)
    assert ow.sheet_name(12, "p.Arg408Trp", "PE", used).startswith("12_Arg408Trp")


def test_output_workbook_layout(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "OUTPUT_DIR", tmp_path)
    variants = pd.DataFrame([
        {"rank": 1, "variant_key": "k1", "hgvs_c": "c.1G>A", "hgvs_p": "p.Gly1Arg",
         "context_status": "ok", "be_status": "amenable", "be_editor": "ABE",
         "pe_status": "designed", "gene": "G", "disease": "D", "strand": "+"},
        {"rank": 2, "variant_key": "k2", "hgvs_c": "c.2G>T", "hgvs_p": "p.Gly2Cys",
         "context_status": "ok", "be_status": "not base-editable", "be_editor": None,
         "pe_status": "designed", "gene": "G", "disease": "D", "strand": "+"}])
    pe = pd.DataFrame([{"variant_key": k, "design_rank": 1, "pegRNA_name": "p", "protospacer": "A" * 20,
                        "pam": "AGG", "OptiPrime_score": 0.5} for k in ("k1", "k2")])
    inputs = {"mode": "top_n", "n": 2, "variant": None, "gene_name": "G", "disease_name": "D"}
    path = ow.write_workbook(variants, guides(), pe, inputs, ["a warning"])
    wb = load_workbook(path)
    assert wb.sheetnames == ["Summary", "01_Gly1Arg_BE", "01_Gly1Arg_PE",
                             "02_Gly2Cys_PE", "Run info"]
    assert any("a warning" in str(c.value) for row in wb["Run info"].iter_rows() for c in row)
    values = [c.value for row in wb["01_Gly1Arg_BE"].iter_rows() for c in row]
    assert "SpG-ABE8e-V106W" in values and "ACC[A]GGTTCATCAACATCAA" in values
    assert "ACCAGGTTCATCAACATCAA" in values


def test_output_skips_context_failed_variants(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "OUTPUT_DIR", tmp_path)
    variants = pd.DataFrame([{"rank": 1, "variant_key": "k1", "hgvs_c": "c.1G>A",
                              "hgvs_p": "p.Gly1Arg", "context_status": "error",
                              "be_status": "skipped", "pe_status": "skipped"}])
    inputs = {"mode": "specific_variant", "n": None, "variant": "c.1G>A",
              "gene_name": "G", "disease_name": "D"}
    wb = load_workbook(ow.write_workbook(variants, guides().iloc[0:0],
                                         pd.DataFrame(columns=["variant_key"]), inputs))
    assert wb.sheetnames == ["Summary", "Run info"]
    
def test_output_variant_mode_without_rank(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "OUTPUT_DIR", tmp_path)
    variants = pd.DataFrame([{"variant_key": "k1", "hgvs_c": "c.1G>A", "hgvs_p": "p.Gly1Arg",
                              "context_status": "ok", "be_status": "amenable", "be_editor": "ABE",
                              "pe_status": "skipped (--skip-pe)", "gene": "G", "disease": "D",
                              "strand": "+"}])
    inputs = {"mode": "specific_variant", "n": None, "variant": "c.1G>A",
              "gene_name": "G", "disease_name": "D"}
    wb = load_workbook(ow.write_workbook(variants, guides(),
                                         pd.DataFrame(columns=["variant_key"]), inputs))
    assert wb.sheetnames == ["Summary", "01_Gly1Arg_BE", "Run info"]