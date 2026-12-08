"""Run:  python3 -m pytest -v -k gnomad
Test data lives in tests/cases/gnomad_response.json and gnomad_cases.json."""

import json
import os
import time
from pathlib import Path

import pytest

import config
from pipeline import gnomad_searcher as gn

CASES_DIR = Path(__file__).parent / "cases"


def load(name):
    with open(CASES_DIR / name, encoding="utf-8") as f:
        return json.load(f)


PAYLOAD = load("gnomad_response.json")
CASES = load("gnomad_cases.json")


@pytest.fixture(scope="module")
def table():
    return gn.parse_response(PAYLOAD, fill_missing_an=False)


def test_gnomad_columns(table):
    assert list(table.columns) == gn.OUTPUT_COLUMNS
    assert len(table) == CASES["n_variants"]


@pytest.mark.parametrize("case", CASES["variants"],
                         ids=[c["variant_key"] for c in CASES["variants"]])
def test_gnomad_counts(case, table):
    rows = table[table["variant_key"] == case["variant_key"]]
    assert len(rows) == 1
    r = rows.iloc[0]
    assert r["ac"] == case["ac"] and r["an"] == case["an"]
    expected_af = case["ac"] / case["an"] if case["an"] else 0.0
    assert r["allele_frequency"] == pytest.approx(expected_af)
    for col, val in case.get("fields", {}).items():
        assert r[col] == val


@pytest.mark.parametrize("case", CASES["responses"], ids=[c["id"] for c in CASES["responses"]])
def test_gnomad_parse_responses(case):
    if case["expect"] == "none":
        assert gn.parse_response(case["payload"]) is None
    elif case["expect"] == "error":
        with pytest.raises(RuntimeError) as exc:
            gn.parse_response(case["payload"])
        assert case["error_contains"] in str(exc.value)
    else:
        assert len(gn.parse_response(case["payload"])) == case["rows"]


@pytest.mark.parametrize("case", CASES["cache"], ids=[c["id"] for c in CASES["cache"]])
def test_gnomad_cache(case, monkeypatch, tmp_path):
    monkeypatch.setattr(config, "CACHE_DIR", tmp_path)
    calls = []
    monkeypatch.setattr(gn, "_post", lambda sym: calls.append(sym) or PAYLOAD)
    path = gn.cache_path("ASS1")
    if case["age_days"] is not None:
        path.write_text(json.dumps(PAYLOAD))
        old = time.time() - case["age_days"] * 86400
        os.utime(path, (old, old))
    gn.get_payload("ASS1")
    assert (len(calls) == 1) == case["expect_request"]


def test_gnomad_not_found_is_not_cached(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "CACHE_DIR", tmp_path)
    not_found = CASES["responses"][0]["payload"]
    monkeypatch.setattr(gn, "_post", lambda sym: not_found)
    gn.get_payload("NOTAGENE1")
    assert not gn.cache_path("NOTAGENE1").exists()


def test_gnomad_search_not_found_returns_none(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "CACHE_DIR", tmp_path)
    monkeypatch.setattr(gn, "_post", lambda sym: CASES["responses"][0]["payload"])
    df, warnings = gn.search({"gene_name": "notagene1"})
    assert df is None and "fall back" in warnings[0]
    
@pytest.mark.parametrize("case", CASES["fill"], ids=[c["id"] for c in CASES["fill"]])
def test_gnomad_fill_missing_an(case):
    filled = gn.parse_response(case["payload"], fill_missing_an=True)
    unfilled = gn.parse_response(case["payload"], fill_missing_an=False)
    for exp in case["expect"]:
        r = filled[filled["variant_key"] == exp["variant_key"]].iloc[0]
        assert r["ac"] == exp["ac"] and r["an"] == exp["an"]
        assert bool(r["an_imputed"]) == exp["an_imputed"]
        assert r["allele_frequency"] == pytest.approx(exp["ac"] / exp["an"])
        u = unfilled[unfilled["variant_key"] == exp["variant_key"]].iloc[0]
        assert u["an"] == exp["an_unfilled"] and not u["an_imputed"]
        # raw callset columns are never modified by the fill
        assert (r["exome_an"], r["genome_an"]) == (u["exome_an"], u["genome_an"])