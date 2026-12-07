"""Run from the project root:  python3 -m pytest -v -k clinvar
All test data lives in tests/cases/clinvar_rows.json and clinvar_cases.json."""

import json
from pathlib import Path

import pandas as pd
import pytest

import config
from pipeline import clinvar_searcher as cv

CASES_DIR = Path(__file__).parent / "cases"


def load(name):
    with open(CASES_DIR / name, encoding="utf-8") as f:
        return json.load(f)


ROWS = load("clinvar_rows.json")
CASES = load("clinvar_cases.json")


def raw_frame():
    return pd.DataFrame(ROWS).reindex(columns=cv.RAW_COLUMNS, fill_value="")


@pytest.fixture(scope="module")
def clinvar_data():
    return cv.ClinVarData.from_slim(cv.slim_from_chunk(raw_frame()))


@pytest.mark.parametrize("case", CASES["classify"],
                         ids=[repr(c["input"]) for c in CASES["classify"]])
def test_classify(case):
    assert cv.classify_protein_change(case["input"]) == case["expect"]


def test_slim_filtering():
    slim = cv.slim_from_chunk(raw_frame())
    assert sorted(slim["variation_id"]) == sorted(CASES["slim"]["variation_ids"])


@pytest.mark.parametrize("case", CASES["search"], ids=[c["id"] for c in CASES["search"]])
def test_search(case, clinvar_data):
    inputs = {
        "disease_name": case["disease"], "gene_name": case["gene"],
        "mode": "specific_variant" if "variant" in case else "top_n",
        "n": case.get("n"), "variant": case.get("variant"),
    }
    if "error" in case:
        with pytest.raises(ValueError) as exc:
            cv.search(inputs, data=clinvar_data)
        for s in case["error"]:
            assert s in str(exc.value)
        return

    df, warnings = cv.search(inputs, data=clinvar_data)
    if "hgvs_c" in case:
        assert list(df["hgvs_c"]) == case["hgvs_c"]
    for col, val in case.get("first_row", {}).items():
        assert df.iloc[0][col] == val
    for s in case.get("warnings_contain", []):
        assert any(s in w for w in warnings)
    if not case.get("warnings_contain"):
        assert warnings == []


@pytest.mark.parametrize("case", CASES["cache"], ids=[c["id"] for c in CASES["cache"]])
def test_cache_logic(case, monkeypatch, tmp_path):
    monkeypatch.setattr(config, "CLINVAR_META_PATH", tmp_path / "meta.json")
    monkeypatch.setattr(config, "CLINVAR_SLIM_PATH", tmp_path / "slim.tsv.gz")
    if case["cached"] is not None:
        (tmp_path / "slim.tsv.gz").write_text("placeholder")
        (tmp_path / "meta.json").write_text(
            json.dumps({"source_last_modified": case["cached"]}))
    monkeypatch.setattr(cv, "get_remote_last_modified", lambda: case["remote"])
    monkeypatch.setattr(cv, "_download_and_build",
                        lambda lm: {"source_last_modified": lm})

    if case["expect"] == "error":
        with pytest.raises(RuntimeError):
            cv.ensure_clinvar_cache()
    else:
        _, action = cv.ensure_clinvar_cache()
        assert action == case["expect"]