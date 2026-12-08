"""Run:  python3 -m pytest -v -k context
Data: tests/cases/dna_context_data.json (synthetic 60-base chromosomes,
hand-verified) and dna_context_cases.json."""

import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

import config
from pipeline import dna_context_extractor as dx

CASES_DIR = Path(__file__).parent / "cases"


def load(name):
    with open(CASES_DIR / name, encoding="utf-8") as f:
        return json.load(f)


DATA = load("dna_context_data.json")
CASES = load("dna_context_cases.json")


class FakeChrom:
    def __init__(self, seq):
        self.seq = seq

    def __len__(self):
        return len(self.seq)

    def __getitem__(self, sl):
        return SimpleNamespace(seq=self.seq[sl])


def make_genome():
    seqs = {}
    for name, spec in DATA["genomes"].items():
        seqs[name] = (dx.revcomp(seqs[spec["revcomp_of"]])
                      if isinstance(spec, dict) else spec)
    return {name: FakeChrom(s) for name, s in seqs.items()}


def make_transcripts():
    return {name: [dict(tx, exons=[tuple(e) for e in tx["exons"]]) for tx in txs]
            for name, txs in DATA["transcripts"].items()}


@pytest.fixture(autouse=True)
def small_flank(monkeypatch):
    monkeypatch.setattr(config, "DNA_FLANK_PE", 5)


def test_context_synthetic_genome_sizes():
    assert all(len(c) == 60 for c in make_genome().values())


@pytest.mark.parametrize("case", CASES["helpers"], ids=[c["id"] for c in CASES["helpers"]])
def test_context_helpers(case):
    tx = make_transcripts()[case.get("tx", "NM_TEST.1")][0] if "tx" in case or case["fn"] in ("c_to_genomic", "exon_info") else None
    fn = case["fn"]
    if fn == "revcomp":
        assert dx.revcomp(case["input"]) == case["expect"]
    elif fn == "translate":
        assert dx.translate_codon(case["input"]) == case["expect"]
    elif fn == "c_to_genomic":
        assert dx.c_to_genomic(case["c"], tx) == case["expect"]
    elif fn == "exon_info":
        got = dx.exon_info(case["pos0"], tx)
        assert (list(got) if got else None) == case["expect"]


@pytest.mark.parametrize("case", CASES["variants"], ids=[c["id"] for c in CASES["variants"]])
def test_context_variant(case):
    df = pd.DataFrame([case["row"]])
    out, warnings = dx.add_context(df, genome=make_genome(),
                                   transcripts=make_transcripts())
    r = out.iloc[0]
    for col, val in case["expect"].items():
        got = r[col]
        if val is None:
            assert pd.isna(got), f"{col}: expected blank, got {got!r}"
        else:
            assert got == val, f"{col}: expected {val!r}, got {got!r}"
    for s in case.get("messages_contain", []):
        assert s in (r["context_messages"] or "")
    if case["expect"].get("context_status") == "error":
        assert any("failed DNA-context" in w for w in warnings)


def test_context_error_does_not_stop_other_rows():
    by_id = {c["id"]: c["row"] for c in CASES["variants"]}
    order = ["plus_missense_ok", "ref_mismatch", "minus_missense_ok"]
    out, _ = dx.add_context(pd.DataFrame([by_id[i] for i in order]),
                            genome=make_genome(), transcripts=make_transcripts())
    assert list(out["context_status"]) == ["ok", "error", "ok"]
    assert len(dx.usable(out)) == 2


def test_context_missing_annotation_is_warning_not_error():
    row = CASES["variants"][0]["row"]
    out, warnings = dx.add_context(pd.DataFrame([row]), genome=make_genome(),
                                   transcripts=None)
    r = out.iloc[0]
    assert r["ref_check"] == "pass" and r["codon_check"] == "unverifiable"
    assert r["context_status"] == "warning" and r["context_genomic_plus"]