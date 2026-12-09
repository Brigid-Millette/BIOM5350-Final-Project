"""Run:  python3 -m pytest -v -k pe_   (OptiPrime itself is never called)"""

import json
from pathlib import Path

import pandas as pd
import pytest

import config
from pipeline import pe_evaluator as pe
from pipeline.dna_context_extractor import revcomp, translate_codon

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


def test_pe_per_protospacer_cap(monkeypatch):
    monkeypatch.setattr(config, "PE_MAX_PER_PROTOSPACER", 2)
    monkeypatch.setattr(pe, "run_optiprime", fake_runner)
    _, designs, _ = pe.evaluate(pd.DataFrame([example_row()]))
    assert list(designs["pegRNA_name"]) == ["PE_R26_P13", "PE_R21_P8"]
    assert list(designs["rank_in_protospacer"]) == [1, 2]


def test_pe_variant_cap(monkeypatch):
    monkeypatch.setattr(config, "PE_MAX_VARIANTS", 1)
    monkeypatch.setattr(pe, "run_optiprime", fake_runner)
    out, designs, warnings = pe.evaluate(
        pd.DataFrame([example_row(), example_row(rank=2)]))
    assert list(out["pe_status"]) == ["designed", "skipped (PE variant cap)"]
    assert set(designs["variant_rank"]) == {1}
    assert any("first 1 variant" in w for w in warnings)


def test_pe_skip_flag_never_calls_tool(monkeypatch):
    def boom(jobs):
        raise AssertionError("tool should not run")
    monkeypatch.setattr(pe, "run_optiprime", boom)
    out, designs, _ = pe.evaluate(pd.DataFrame([example_row()]), skip=True)
    assert out.iloc[0]["pe_status"] == "skipped (--skip-pe)" and len(designs) == 0


def test_pe_cache_and_dedup(monkeypatch, tmp_path):
    src = tmp_path / "src"
    src.mkdir()
    (src / "DESIGN_PE.py").write_text("")
    (tmp_path / "python").write_text("")
    monkeypatch.setattr(config, "OPTIPRIME_SRC", src)
    monkeypatch.setattr(config, "OPTIPRIME_PYTHON", tmp_path / "python")
    monkeypatch.setattr(config, "CACHE_DIR", tmp_path / "cache")
    calls = []

    def fake_call(job_list, tmp, out, tag):
        calls.append([j["name"] for j in job_list])
        for j in job_list:
            d = out / j["name"]
            d.mkdir(parents=True)
            pd.DataFrame(EX["results"]).to_csv(
                d / "full_results.txt.gz", sep="\t", index=False, compression="gzip")
        return 0, ""
    monkeypatch.setattr(pe, "_call", fake_call)

    def job(name, seq):
        return {"name": name, "unedited": seq,
                "edit_segments": [[seq[:2]], ["G"], [seq[3:]]]}

    r1, f1 = pe.run_optiprime([job("a", "ACGTAC"), job("b", "ACGTAC")])
    assert calls == [["a"]] and set(r1) == {"a", "b"} and not f1   # deduplicated
    pe.run_optiprime([job("a", "ACGTAC")])
    assert len(calls) == 1                                          # served from cache
    pe.run_optiprime([job("c", "ACGTAG")])
    assert len(calls) == 2                                          # new sequence runs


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
    
def example_frame():
    # codons start at index 21 (the first base after the nick)
    return "".join(str((k - 21) % 3 + 1) for k in range(len(EX["unedited"])))


def test_pe_silent_pam_codon_first(monkeypatch):
    monkeypatch.setattr(config, "PE_SILENT_MAX_CODONS", 1)
    monkeypatch.setattr(config, "PE_SILENT_MAX_OPTIONS", 4)
    u, e, i = pe.parse_context(example_row())
    j = [x for x in pe.candidate_jobs(u, e, i, frame=example_frame(), silent=True)
         if x["strand"] == "sense"][0]
    segs = j["edit_segments"]
    assert segs[0] == [e[:24]] and segs[2] == [e[27:]]
    assert segs[1] == ["AGG", "AGA", "CGA", "CGC"]    # PAM-disrupting options first
    assert "".join(s[0] for s in segs) == e
    assert j["silent"] is True


def test_pe_silent_off_gives_plain_segments():
    u, e, i = pe.parse_context(example_row())
    j = [x for x in pe.candidate_jobs(u, e, i, frame=example_frame(), silent=False)
         if x["strand"] == "sense"][0]
    assert len(j["edit_segments"]) == 3 and not j["silent"]


def test_pe_silent_codons_synonymous_downstream_both_strands():
    u, e, i = pe.parse_context(example_row())
    ru, re_, ri = revcomp(u), revcomp(e), len(u) - 1 - i
    seen = set()
    for j in pe.candidate_jobs(ru, re_, ri, frame=example_frame(), silent=True):
        pos = 0
        for seg in j["edit_segments"]:
            if len(seg) > 1:
                assert pos >= config.PE_PAD_UPSTREAM + pe.NICK_OFFSET
                sense = [o if j["strand"] == "sense" else revcomp(o) for o in seg]
                assert len({translate_codon(o) for o in sense}) == 1
                seen.add(j["strand"])
            pos += len(seg[0])
    assert "antisense" in seen


def test_pe_silent_edits_reported():
    job = {"protospacer": "GAAGTCACTGGTGGGCTGTG", "strand": "sense", "pam": "AGG",
           "distance": 4, "edited_plain": "ACGTACGT", "nick_rel": 2}
    res = pd.DataFrame(EX["results"][:2])
    res["edited_seq"] = ["ACGTACGT", "ACATACGA"]
    d, _ = pe._designs_for(job, res, {"strand": "+"})
    assert list(d["silent_edits"]) == ["", "+1:G>A; +6:T>A"]
    assert list(d["n_silent_edits"]) == [0, 2]