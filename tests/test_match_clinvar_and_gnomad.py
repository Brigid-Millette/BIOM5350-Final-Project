"""Run:  python3 -m pytest -v -k match
Test data lives in tests/cases/match_data.json and match_cases.json."""

import json
from pathlib import Path

import pandas as pd
import pytest

import config
from pipeline import match_clinvar_and_gnomad as m

CASES_DIR = Path(__file__).parent / "cases"


def load(name):
    with open(CASES_DIR / name, encoding="utf-8") as f:
        return json.load(f)


DATA = load("match_data.json")
CASES = load("match_cases.json")


def clinvar_df():
    return pd.DataFrame(DATA["clinvar"])


def gnomad_df(override=None):
    df = pd.DataFrame(DATA["gnomad"])
    df["allele_frequency"] = df["ac"] / df["an"]
    return df


@pytest.mark.parametrize("case", CASES["match"], ids=[c["id"] for c in CASES["match"]])
def test_match(case):
    g = None if case.get("gnomad") is False else gnomad_df()
    out, warnings = m.match(clinvar_df(), g, case["n"])

    assert list(out["variant_key"]) == case["order"]
    assert list(out["rank"]) == list(range(1, len(case["order"]) + 1))
    assert out.columns[0] == "rank"
    assert list(out["ranking_basis"]) == [getattr(m, b) for b in case["basis"]]
    assert list(out["in_gnomad"]) == case["in_gnomad"]
    for s in case.get("warnings_contain", []):
        assert any(s in w for w in warnings), f"missing warning: {s}"
    for s in case.get("warnings_exclude", []):
        assert not any(s in w for w in warnings), f"unexpected warning: {s}"


def test_match_gnomad_only_variant_dropped():
    out, _ = m.match(clinvar_df(), gnomad_df(), 10)
    assert "9-999-G-A" not in set(out["variant_key"])


def test_match_does_not_modify_inputs():
    cv, g = clinvar_df(), gnomad_df()
    cv_before, g_before = cv.copy(), g.copy()
    m.match(cv, g, 3)
    pd.testing.assert_frame_equal(cv, cv_before)
    pd.testing.assert_frame_equal(g, g_before)


def test_save_table(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "OUTPUT_DIR", tmp_path / "out")
    out, _ = m.match(clinvar_df(), gnomad_df(), 3)
    path = m.save_table(out, {"gene_name": "ASS1",
                              "disease_name": "citrullinemia type I", "n": 3})
    assert path.name == "ASS1_citrullinemia_type_I_top3_variants.csv"
    saved = pd.read_csv(path)
    assert len(saved) == 3 and "ranking_basis" in saved.columns

ROUNDING = load("match_rounding.json")


@pytest.mark.parametrize("case", ROUNDING["round_sig"],
                         ids=[str(c["input"]) for c in ROUNDING["round_sig"]])
def test_round_sig(case):
    out = m.round_sig(pd.Series([case["input"]]), case.get("sig", 2)).iloc[0]
    assert out == pytest.approx(case["expect"], rel=1e-12)

def test_near_tie_falls_to_submitters():
    cv = pd.DataFrame(ROUNDING["clinvar"])
    g = pd.DataFrame(ROUNDING["gnomad"])
    g["allele_frequency"] = g["ac"] / g["an"]
    out, _ = m.match(cv, g, 10)
    assert list(out["variant_key"]) == ROUNDING["order"]
    # the unrounded AF would have ranked the other variant first
    assert g.sort_values("allele_frequency", ascending=False)["variant_key"].iloc[0] \
        == ROUNDING["unrounded_first"]    