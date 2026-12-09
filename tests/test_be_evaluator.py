"""Run:  python3 -m pytest -v -k be_
Data: tests/cases/be_cases.json (hand-verified synthetic contexts)."""

import json
from pathlib import Path

import pandas as pd
import pytest

import config
from pipeline import be_evaluator as be

CASES = json.load(open(Path(__file__).parent / "cases" / "be_cases.json",
                       encoding="utf-8"))


@pytest.mark.parametrize("case", CASES["variants"], ids=[c["id"] for c in CASES["variants"]])
def test_be_variant(case, monkeypatch):
    for key, val in case.get("config", {}).items():
        monkeypatch.setattr(config, key, val)
    out, guides, warnings = be.evaluate(pd.DataFrame([case["row"]]))
    r = out.iloc[0]
    for col, val in case["expect"].items():
        got = r[col]
        assert (pd.isna(got) if val is None else got == val), f"{col}: {got!r}"

    by_name = {g["guide_name"]: g for g in guides.to_dict("records")}
    for g in guides.to_dict("records"):
        marked, plain, p = g["protospacer_marked"], g["protospacer"], g["guide_position"]
        assert marked.replace("[", "").replace("]", "") == plain
        assert marked.count("[") == 1 and marked.count("]") == 1
        assert marked.index("[") == p - 1
        assert marked[p] == plain[p - 1] and marked[p + 1] == "]"
        assert len(plain) == config.PROTOSPACER_LENGTH
        assert plain == plain.upper()
    if "only_guides" in case:
        assert list(guides["guide_name"]) == case["only_guides"]
    for name, exp in case.get("guides", {}).items():
        for col, val in exp.items():
            assert by_name[name][col] == val, f"{name}.{col}"
    for s in case.get("warnings_contain", []):
        assert any(s in w for w in warnings)


@pytest.mark.parametrize("pam,pattern,expect", [
    ("AGG", "NGG", True), ("AGA", "NGG", False), ("AGA", "NGN", True),
    ("CAT", "NGN", False), ("CAT", "NNN", True)])
def test_be_pam_matches(pam, pattern, expect):
    assert be.pam_matches(pam, pattern) is expect


def test_be_every_rule_targets_a_or_c_and_matches_diagram():
    # corrections allowed by the lab's editors: A>G, T>C (ABE); C>T, G>A (CBE)
    assert set(be.BE_RULES) == {("G", "A"), ("C", "T"), ("T", "C"), ("A", "G")}
    for (wt, mut), (editor, strand, target) in be.BE_RULES.items():
        sense_base = mut                       # base present in the patient's sense strand
        guide_base = sense_base if strand == "sense" else {"A": "T", "C": "G", "G": "C", "T": "A"}[sense_base]
        assert guide_base == target
        assert (editor == "ABE") == (target == "A")