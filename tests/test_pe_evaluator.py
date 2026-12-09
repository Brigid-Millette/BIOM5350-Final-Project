"""Run:  python3 -m pytest -v -k pe_   (OptiPrime itself is never called)"""

import json
from pathlib import Path

import pandas as pd
import pytest

import config
from pipeline import pe_evaluator as pe
from pipeline.dna_context_extractor import revcomp

EX = json.load(open(Path(__file__).parent / "cases" / "pe_cases.json",
                    encoding="utf-8"))["example"]


@pytest.fixture(autouse=True)
def example_window(monkeypatch):
    # the bundled example is 75 nt: 4 + 20 + 3 + 48
    monkeypatch.setattr(config, "PE_DOWNSTREAM_AFTER_PAM", 48)


def example_row(**extra):
    u, i = EX["unedited"], EX["edit_index"]
    row = {"rank": 1, "variant_key": "k", "hgvs_c": "c.1G>A", "hgvs_p": "p.X1Y",
           "strand": "+", "context_status": "ok",
           "wt_base_transcript_sense": EX["wt"], "mut_base_transcript_sense": EX["mut"],
           "context_transcript_sense": f"{u[:i]}[{u[i]}]{u[i + 1:]}"}
    row.update(extra)
    return row


def test_pe_parse_context():
    u, e, i = pe.parse_context(example_row())
    assert u == EX["unedited"] and i == EX["edit_index"]
    assert e == u[:i] + EX["wt"] + u[i + 1:]
    assert pe.parse_context(example_row(mut_base_transcript_sense="C")) is None
    assert pe.parse_context(example_row(wt_base_transcript_sense=None)) is None


def test_pe_job_reproduces_bundled_example():
    u, e, i = pe.parse_context(example_row())
    sense = [j for j in pe.candidate_jobs(u, e, i) if j["strand"] == "sense"]
    assert len(sense) == 1
    j = sense[0]
    assert j["unedited"] == EX["unedited"]
    assert (j["protospacer"], j["pam"], j["distance"]) == (
        EX["protospacer"], EX["pam"], EX["distance"])
    assert "".join(s[0] for s in j["edit_segments"]) == e
    assert j["edit_segments"][1] == [EX["wt"]]


def test_pe_antisense_site_gives_identical_job():
    u, e, i = pe.parse_context(example_row())
    jobs = pe.candidate_jobs(revcomp(u), revcomp(e), len(u) - 1 - i)
    anti = [j for j in jobs if j["strand"] == "antisense"]
    assert [j["unedited"] for j in anti] == [EX["unedited"]]


@pytest.mark.parametrize("lo,hi,expect", [(1, 30, 1), (14, 30, 0), (1, 12, 0)])
def test_pe_distance_limits(monkeypatch, lo, hi, expect):
    monkeypatch.setattr(config, "PE_MIN_NICK_TO_EDIT", lo)
    monkeypatch.setattr(config, "PE_MAX_NICK_TO_EDIT", hi)
    u, e, i = pe.parse_context(example_row())
    sense = [j for j in pe.candidate_jobs(u, e, i) if j["strand"] == "sense"]
    assert len(sense) == expect


def fake_runner(jobs):
    return {j["name"]: pd.DataFrame(EX["results"]) for j in jobs
            if j["strand"] == "sense" and j["unedited"] == EX["unedited"]}, {}


def test_pe_evaluate_ranks_and_builds_extension(monkeypatch):
    monkeypatch.setattr(pe, "run_optiprime", fake_runner)
    out, designs, warnings = pe.evaluate(pd.DataFrame([example_row()]))
    assert out.iloc[0]["pe_status"] == "designed" and out.iloc[0]["pe_n_designs"] == 5
    assert list(designs["design_rank"]) == [1, 2, 3, 4, 5]
    top = designs.iloc[0]
    assert top["pegRNA_name"] == "PE_R26_P13"
    assert top["extension_3prime"] == top["RTT"] + top["PBS"]
    assert top["protospacer_strand_genomic"] == "+" and top["pam"] == "AGG"
    assert list(designs["OptiPrime_score"]) == sorted(designs["OptiPrime_score"], reverse=True)


def test_pe_output_cap(monkeypatch):
    monkeypatch.setattr(config, "PE_MAX_OUTPUTS", 2)
    monkeypatch.setattr(pe, "run_optiprime", fake_runner)
    _, designs, _ = pe.evaluate(pd.DataFrame([example_row()]))
    assert list(designs["pegRNA_name"]) == ["PE_R26_P13", "PE_R21_P8"]


def test_pe_mismatched_spacer_dropped(monkeypatch):
    def bad(jobs):
        res = pd.DataFrame(EX["results"]).assign(spacer="CCCCCCCCCCCCCCCCCCCC")
        return {jobs[0]["name"]: res}, {}
    monkeypatch.setattr(pe, "run_optiprime", bad)
    out, designs, warnings = pe.evaluate(pd.DataFrame([example_row()]))
    assert len(designs) == 0 and out.iloc[0]["pe_status"] == "no pegRNAs returned"
    assert any("did not match" in w for w in warnings)


def test_pe_tool_failure_is_per_variant(monkeypatch):
    monkeypatch.setattr(pe, "run_optiprime",
                        lambda jobs: ({}, {j["name"]: "boom" for j in jobs}))
    out, _, warnings = pe.evaluate(pd.DataFrame([example_row()]))
    assert out.iloc[0]["pe_status"] == "failed (OptiPrime error)"
    assert any("OptiPrime failed" in w for w in warnings)


def test_pe_skips_failed_context_without_calling_tool(monkeypatch):
    def boom(jobs):
        raise AssertionError("tool should not run")
    monkeypatch.setattr(pe, "run_optiprime", boom)
    out, designs, _ = pe.evaluate(pd.DataFrame([example_row(context_status="error")]))
    assert out.iloc[0]["pe_status"] == "skipped (DNA context failed)" and len(designs) == 0