"""Tests of the Confidence data: the ladder, the sealed-test numbers behind the charts, the published benchmarks and the weighing of the compounds of a gene.

Run from the atlas folder: python -I -m pytest -q tests/
The tests are skipped when data/confidence.json has not been built.
"""
import csv
import io
import json
import re
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "code"))
CONF = ROOT / "data" / "confidence.json"
DIST = ROOT / "dist"
EM_DASH = chr(0x2014)
built = pytest.mark.skipif(not CONF.exists(), reason="data/confidence.json not built")


@pytest.fixture(scope="module")
def C():
    return json.loads(CONF.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def RES():
    """The folder of the scorer summaries: the package layout or the build tree."""
    for p in (ROOT.parent / "benchmark" / "results", ROOT.parent / "benchmark_v2" / "results"):
        if (p / "stack_v2_N1_nutr_primary_sealedB_summary.json").exists():
            return p
    pytest.skip("scorer summaries not found")


def M(C, key):
    return next(m for m in C["methods"] if m["key"] == key)


@built
def test_rungs_follow_the_gates_of_the_sealed_test(C):
    seen = {}
    for m in C["methods"]:
        s = m["sealed"]
        if s:
            g = s["gates"]
            assert m["rung"] == (4 if g["G2"] else (3 if g["G4"] else 2)), m["key"]
        seen[m["key"]] = m["rung"]
    assert seen["n1"] == 4 and all(seen[k] == 3 for k in ("d2", "d1", "matrix", "targets")) and all(seen[k] == 2 for k in ("flux", "accumulation", "txgnn"))
    assert all(seen[k] == 1 for k in ("l1000", "reversal", "orevid")) and all(seen[k] == 0 for k in ("pmm2", "glm101"))
    assert [r["n"] for r in C["rungs"]] == [5, 4, 3, 2, 1, 0] and not [m for m in C["methods"] if m["rung"] == 5]


@built
def test_the_numbers_of_the_charts_are_those_of_the_scorer_summaries(C, RES):
    for m in C["methods"]:
        s = m["sealed"]
        if not s:
            continue
        d = json.loads((RES / f"{s['name']}_summary.json").read_text(encoding="utf-8"))
        sk = d["skill"]
        assert s["covered"] == d["coverage"]["positives_covered"] and s["total"] == d["coverage"]["positives_total"] and s["genes"] == sk["n_genes"] and s["clusters"] == sk["n_clusters"]
        for k, t in sk["topk"].items():
            assert abs(s["topk"][k]["r"] - t["recall"]) < 1e-3 and abs(s["topk"][k]["lo"] - t["ci"][0]) < 1e-3 and abs(s["topk"][k]["hi"] - t["ci"][1]) < 1e-3, (m["key"], k)
            assert s["topk"][k]["lo"] <= s["topk"][k]["r"] <= s["topk"][k]["hi"]
        assert abs(s["mpr"] - sk["mpr"]) < 1e-3 and abs(s["null"] - sk["gene_shuffle"]["null_mean"]) < 1e-3 and abs(s["gain"] - sk["gain_vs_gene_shuffle_null"]) < 1e-3
        assert abs(s["jack"] - sk["gain_jackknife_min"]) < 1e-3 and abs(s["top2"] - sk["gain_drop_top2_clusters"]) < 1e-3
        gate = d["gate"]
        assert s["gates"] == {"G1": gate["G1_power"], "G2": gate["G2_skill"], "G3": gate["G3_beats_baselines"], "G4": gate["G4_enrichment"], "G5": gate["G5_safety"]}
        assert s["verdict"] == gate["verdict"]


@built
def test_pair_files_give_the_scorers_recall_and_the_gene_level_share(C, RES):
    import pandas as pd
    for key in ("n1", "d2", "matrix"):
        s = M(C, key)["sealed"]
        p = pd.read_csv(RES / f"{s['name']}_pairs.csv")
        p = p[(p["covered"] == True) & p["label"].isin(["positive_strict", "positive_weak"])]   # noqa: E712
        rank = p["n_gt"] + p["n_eq"]
        assert len(p) == s["covered"]
        for k in ("1", "10", "100"):
            assert abs(float((rank <= int(k)).mean()) - s["topk"][k]["r"]) < 1e-3
            share = float((p.assign(r=rank).groupby("gene")["r"].min() <= int(k)).mean())
            g = s["gene"][k]
            assert abs(share - g["s"]) < 1e-3 and g["lo"] <= g["s"] <= g["hi"] and 0 <= g["lo"] and g["hi"] <= 1


@built
def test_every_file_named_on_the_confidence_tab_is_in_the_package_or_says_it_is_not(C):
    """The Files lines name paths relative to the package folder; the one method whose files stay in the authors' archive (TxGNN) says so."""
    pkg = ROOT.parent
    if not (pkg / "methods").is_dir():
        pytest.skip("not the package layout")
    for m in C["methods"]:
        for f in m["files"]:
            assert (pkg / f).exists() or f.startswith("not in this repository"), (m["key"], f)
    assert [m["key"] for m in C["methods"] if any(f.startswith("not in this repository") for f in m["files"])] == ["txgnn"]


@built
def test_the_nutrient_ranker_numbers_quoted_in_the_text(C):
    s = M(C, "n1")["sealed"]
    assert s["block"] == "B" and s["covered"] == 88 and abs(s["topk"]["10"]["r"] - 0.3636) < 1e-3 and s["top10_hits"] == 32 and s["top10_only"] == 21
    assert not s["gates"]["G5"] and s["gates"]["G2"] and s["verdict"] == "partly validated"
    text = M(C, "n1")["means"]
    assert "36%" in text and "21 of the 32" in text


@built
def test_published_benchmarks_name_a_source_that_exists_and_say_who_tested(C):
    refs = json.loads((ROOT / "data" / "references.json").read_text(encoding="utf-8"))
    ids = {r["id"] for r in refs["refs"]} | {f"pmid:{x['pmid']}" for x in refs["lit"] if x.get("pmid")}
    assert len(C["published"]) >= 15
    for p in C["published"]:
        assert p["source"] in ids, p["claim_id"]
        assert p["who_tested"] in ("authors", "third party") and p["method"] in {m["key"] for m in C["methods"]}
        assert p["result"].strip() and p["limits"].strip() and p["short"].strip() and p["read_from"].strip()
        assert not any(EM_DASH in v for v in p.values())
    claims = [p["claim_id"] for p in C["published"]]
    assert len(claims) == len(set(claims))
    third = {p["method"] for p in C["published"] if p["who_tested"] == "third party"}
    assert {"txgnn", "l1000"} <= third


@built
def test_published_numbers_are_those_of_the_sources_read(C):
    """The figures that the page and the deck quote from the papers (read on 22 Nov 2026) are in the rows of the table."""
    by = {p["claim_id"]: p["result"] for p in C["published"]}
    assert all(v in by["tx_zero"] for v in ("19.0%", "23.9%")) and "59.3%" in by["tx_areas"] and "107%" in by["tx_emr"] and "0.913" in by["tx_random"]
    assert all(v in by["or_zero"] for v in ("0.812", "0.412", "0.358")) and "12.6%" in by["or_precision"] and "4.4%" in by["or_precision"] and "0.283" in by["or_temporal"]
    assert all(v in by["tx_third"] for v in ("0.412", "0.358", "0.117", "0.181"))
    assert "17%" in by["l1000_repro"] and "81%" in by["l1000_platform"]


@built
def test_the_weighing_follows_its_rule(C):
    W = C["weigh"]
    assert set(W) == {g["g"] for g in json.loads((ROOT / "data" / "atlas.json").read_text(encoding="utf-8"))["genes"]}
    for g, w in W.items():
        seen = set()
        last = 0
        for e in w["e"]:
            assert e["g"] >= last, f"{g}: entries are not in the order of their groups"
            last = e["g"]
            key = re.sub(r"[^a-z0-9]+", " ", e["n"].lower()).strip()
            assert key not in seen, f"{g}: {e['n']} is listed twice"
            seen.add(key)
            if e["g"] == 1:
                assert e["ev"] in ("established", "reported") or (e["t"] in ("A", "B") and any(s[0] == "n1" for s in e["src"])), (g, e["n"])
            if e["g"] == 4:
                assert e["ev"] == "against"
            if e["ev"] == "against":
                assert e["g"] == 4
            if e["menu"]:
                assert e["g"] in (3, 4) or e["ev"] in ("established", "reported", "weak", "symptomatic"), (g, e["n"])
            if e["part"] and e["ev"] not in ("established", "reported", "against"):
                assert e["g"] >= 2, (g, e["n"])
            if e["g"] == 2 and e["ev"] not in ("weak", "symptomatic"):
                assert e["part"] or e["t"] in ("A", "B") or any(s[0] in ("d1", "d2", "targets") for s in e["src"]), (g, e["n"])


@built
def test_patient_evidence_outranks_the_rankers_own_order(C):
    mpi = C["weigh"]["MPI"]["e"]
    assert mpi[0]["n"] == "mannose" and mpi[0]["ev"] == "established" and mpi[0]["r"] > 50 and mpi[1]["n"] == "zinc" and mpi[1]["r"] == 1
    g6 = C["weigh"]["G6PC3"]["e"]
    assert g6[0]["n"] == "empagliflozin" and g6[0]["ev"] == "established" and g6[0]["g"] == 1
    assert all(e["g"] != 1 for e in C["weigh"]["PMM2"]["e"]), "PMM2 has no compound with patient evidence or a mechanism from the tested ranker"
    assert {e["n"] for e in C["weigh"]["PMM2"]["e"] if e["g"] == 4} >= {"epalrestat", "D-mannose"}
    assert {e["n"] for e in C["weigh"]["GALE"]["e"] if e["g"] == 4} == {"galactose", "lactose"}
    s35 = C["weigh"]["SLC35A2"]["e"]
    assert s35[0]["n"] == "galactose" and s35[0]["g"] == 1


@built
def test_a_pair_whose_level_does_not_apply_to_the_item_gives_no_evidence(C):
    """P15 (PMM2 and ADP-mannose): the E5 of the shortlist is the level of the mannose-1-phosphate concept, not of ADP-mannose (note on the pair)."""
    e = next(x for x in C["weigh"]["PMM2"]["e"] if x["n"] == "ADP-mannose")
    assert e["ev"] == "" and e["g"] == 3


@built
def test_matrix_alone_never_lifts_an_entry_above_the_last_group(C):
    for g, w in C["weigh"].items():
        for e in w["e"]:
            if e["g"] == 2 and not e["ev"] and not e["part"] and e["t"] not in ("A", "B"):
                assert any(s[0] in ("targets", "d1", "d2") for s in e["src"]), (g, e["n"])


@built
def test_no_em_dash_and_no_nan_in_the_confidence_text(C):
    txt = json.dumps(C, ensure_ascii=False)
    assert EM_DASH not in txt and not re.search(r"\bnan\b", txt)


def csv_text(rows):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerows(rows)
    return buf.getvalue()


@built
@pytest.mark.skipif(not (DIST / "cdg_method_confidence.csv").exists(), reason="tables not built")
def test_the_tables_next_to_the_page_hold_what_the_page_shows(C):
    assert (DIST / "cdg_method_confidence.csv").read_text(encoding="utf-8") == csv_text([C["table"]["cols"]] + C["table"]["rows"])
    rows = [C["wcols"]]
    GN = C["meta"]["groups"]
    genes = [g["g"] for g in json.loads((ROOT / "data" / "atlas.json").read_text(encoding="utf-8"))["genes"]]
    for g in genes:
        w = C["weigh"][g]
        for e in w["e"]:
            rows.append([g, e["n"], GN[str(e["g"])], e["ev"], e["evt"], e["t"] or "", "" if e["r"] is None else str(e["r"]), "" if e["sr"] is None else str(e["sr"]), "; ".join(f"{s[0]}: {s[1]}" for s in e["src"]), "yes" if e["menu"] else "", "yes" if e["ul"] else ""])
        rows += [[g, n, GN["3"], "", "", "E", "", "", "n1: generic base-rate list", "", ""] for n in w["generic"]]
        rows += [[g, n, GN["3"], "", "", "", "", "", "menu drug of the drug stacks", "yes", ""] for n in w["menu"]]
        for o in w["others"]:
            rows += [[g, n, GN["3"], "", "", "", "", "", f"{o['m']}: listed, method not scored on the sealed test", "", ""] for n in o["n"]]
    assert (DIST / "cdg_compound_weights.csv").read_text(encoding="utf-8") == csv_text(rows)
    assert len(rows) - 1 == C["meta"]["weights_rows"]


@built
@pytest.mark.skipif(not (DIST / "CDG_treatment_hypothesis_atlas.html").exists(), reason="pages not built")
def test_the_atlas_page_has_the_confidence_tab_and_the_weighing_card():
    s = (DIST / "CDG_treatment_hypothesis_atlas.html").read_text(encoding="utf-8")
    assert 'id="p-confidence"' in s and '"conf":{"meta"' in s and "function weighCard" in s and "Which compound to weigh first" in s
    assert "['confidence', 'Confidence']" in s and 'id="conf-methods"' in s and 'id="conf-papers"' in s and 'id="conf-weigh"' in s


@built
def test_the_deck_has_the_confidence_section():
    d = json.loads((ROOT / "deck" / "deck.json").read_text(encoding="utf-8"))
    ids = [i for i in d["order"] if i.startswith("conf-")]
    assert ids == ["conf-ladder", "conf-recall", "conf-gene", "conf-papers", "conf-txgnn", "conf-weigh"]
    assert d["order"].index("conf-ladder") == d["order"].index("om-reading") + 1 and d["sections"]["confidence"]["start"] == "conf-ladder"
    for i in ids:
        h = (ROOT / "deck" / "slides" / f"{i}.html").read_text(encoding="utf-8")
        assert EM_DASH not in h and "nan" not in re.sub(r"[^a-z]", " ", h.lower()).split()
