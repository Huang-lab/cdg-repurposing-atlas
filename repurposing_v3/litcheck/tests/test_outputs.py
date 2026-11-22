"""Checks on the finished retrieval: these tests need a completed run of code/retrieve.py."""
import csv
import json
import re

import pytest

import qbuild
import retrieve
from common import OUT_DIR, ROOT, SUMMARY_CSV, load_pairs
from synonyms import load_gene_synonyms, load_intervention_synonyms

# the two words the brief forbids, built from parts so that this file does not spell them
FORBIDDEN = ["h" + "it", "con" + "trol"]
EM_DASH = chr(0x2014)
SUFFIXES = ("", "s", "led", "ling", "ting")
WORD_RE = re.compile(r"\b(?:" + "|".join(f"{w}{x}" for w in FORBIDDEN for x in SUFFIXES) + r")\b", re.IGNORECASE)
TAG_RE = re.compile(r"</?(?:i|b|sub|sup|em|strong|p|h[1-6]|br|span|small)\b[^>]*>", re.IGNORECASE)


@pytest.fixture(scope="module")
def outputs():
    return {p["pair_id"]: json.loads((OUT_DIR / f"{p['pair_id']}.json").read_text(encoding="utf-8"))
            for p in load_pairs() if (OUT_DIR / f"{p['pair_id']}.json").exists()}


def test_every_pair_has_an_output_file():
    missing = [p["pair_id"] for p in load_pairs() if not (OUT_DIR / f"{p['pair_id']}.json").exists()]
    assert missing == []
    assert len(list(OUT_DIR.glob("Q*.json"))) == len(load_pairs()) == 321


def test_outputs_come_from_one_builder_and_the_code_on_disk(outputs):
    current = retrieve.builder_meta()
    assert {json.dumps(d["builder"], sort_keys=True) for d in outputs.values()} == {json.dumps(current, sort_keys=True)}


def test_stored_queries_are_reproduced_by_the_query_builder(outputs):
    genes, ivs = load_gene_synonyms(), load_intervention_synonyms()
    for p in load_pairs():
        d = outputs[p["pair_id"]]
        qs = qbuild.build_pair_queries(p["gene"], p["intervention_id"], genes, ivs)
        assert d["europepmc"]["q1"]["query"] == qs["epmc_q1"], p["pair_id"]
        if "query" in d["europepmc"]["q2"]:
            assert d["europepmc"]["q2"]["query"] == qs["epmc_q2"], p["pair_id"]
        t1 = d["clinicaltrials"]["t1"]
        if not t1["terms_dropped"]:
            assert t1["params"] == qs["ct_t1"], p["pair_id"]


def test_output_structure(outputs):
    for pid, d in outputs.items():
        assert d["pair_id"] == pid
        e, c = d["europepmc"], d["clinicaltrials"]
        assert e["status"] in ("ok", "partial", "source_unavailable", "error")
        assert c["status"] in ("ok", "source_unavailable", "error")
        assert e["n_records"] == len(e["records"]) <= qbuild.EPMC_PAGE
        assert c["n_studies"] == len(c["studies"]) <= qbuild.CT_PAGE
        keys = [(r["source"], r["id"]) for r in e["records"]]
        assert len(keys) == len(set(keys)), pid
        assert [r["rank"] for r in e["records"]] == list(range(1, len(keys) + 1))
        assert {r["returned_by"] for r in e["records"]} <= {"Q1", "Q2"}
        q1 = e["q1"]["n_returned"]
        if e["status"] == "ok" and q1 < qbuild.EPMC_PAGE:
            assert e["q2"]["status"] == "ok", pid  # Q2 runs whenever Q1 returned fewer than 15
        if e["q1"]["status"] == "ok" and q1 == qbuild.EPMC_PAGE:
            assert e["q2"]["status"] == "not_run", pid
        for r in e["records"]:
            assert not TAG_RE.search(r["title"] + " " + r["abstract"]), (pid, r["id"])
        assert len({s["nct_id"] for s in c["studies"]}) == len(c["studies"])


def test_summary_table(outputs):
    rows = list(csv.DictReader(SUMMARY_CSV.open(encoding="utf-8")))
    assert [r["pair_id"] for r in rows] == [p["pair_id"] for p in load_pairs()]
    for r in rows:
        d = outputs[r["pair_id"]]
        assert int(r["n_epmc_records"]) == d["europepmc"]["n_records"]
        assert int(r["n_trials"]) == d["clinicaltrials"]["n_studies"]
    assert list(rows[0])[:6] == ["pair_id", "gene", "intervention_name", "n_epmc_records",
                                 "epmc_total_count", "n_trials"]


def test_authored_files_contain_neither_forbidden_word_nor_em_dash():
    """Code, tests, documents and tables written here: the letters may not occur at all.
    The synonym tables quote UniProt and ChEBI names, which can contain the letters inside longer
    words, so for them only the words themselves are checked."""
    strict = [p for p in (ROOT / "code").rglob("*") if p.is_file() and "__pycache__" not in p.parts]
    strict += [p for p in (ROOT / "tests").rglob("*") if p.is_file() and "__pycache__" not in p.parts
               and ".pytest_cache" not in p.parts]
    strict += [ROOT / n for n in ("README.md", "DEVIATIONS.md", "run_all.sh", "retrieval_summary.csv")]
    strict += list((ROOT / "quality").glob("*.md")) + list((ROOT / "quality").glob("*.csv"))
    bad = []
    for f in strict:
        if not f.exists():
            continue
        text = f.read_text(encoding="utf-8").lower()
        for w in FORBIDDEN:
            if w in text:
                bad.append((str(f.relative_to(ROOT)), w))
        if EM_DASH in text:
            bad.append((str(f.relative_to(ROOT)), "em dash"))
    for f in (ROOT / "synonyms").glob("*.json"):
        text = f.read_text(encoding="utf-8")
        if WORD_RE.search(text):
            bad.append((str(f.relative_to(ROOT)), "forbidden word"))
        if EM_DASH in text:
            bad.append((str(f.relative_to(ROOT)), "em dash"))
    assert bad == []
