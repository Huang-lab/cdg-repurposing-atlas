"""Invariant checks on the pipeline outputs (hits and gene table). Never reads the truth set.

Run after run_pipeline.py:  .venv/bin/python -I -m pytest -q code/test_outputs.py
"""

from __future__ import annotations

import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import RESULTS, read_gene_map  # noqa: E402

from build import HIT_COLUMNS, TABLE_COLUMNS  # noqa: E402

HIT_CLASSES = {"nutrient", "cofactor", "approved_drug", "clinical_candidate", "preclinical", "other"}
STAGES = {"approved", "phase3", "phase2", "phase1", "preclinical", "nutrient_supplement", "unknown"}
MECHS = {
    "bypass_supplementation",
    "enzyme_inhibition_substrate_redirect",
    "activator_or_chaperone",
    "transcriptional_upregulation",
    "cofactor_replacement",
    "metabolite_lowering",
    "other",
}


def _read(name):
    with open(RESULTS / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_hits_schema_and_vocabularies():
    rows = _read("hits.csv")
    assert rows
    assert list(rows[0].keys()) == HIT_COLUMNS
    for r in rows:
        assert r["method"] == "cofactor_sweep"
        assert r["intervention_class"] in HIT_CLASSES
        assert r["max_clinical_stage"] in STAGES
        assert r["mechanism_class"] in MECHS
        assert r["direction_compatible"] in {"yes", "no", "unresolved"}
        assert r["intervention"] and r["rank_within_gene"]
        assert chr(0x2014) not in "".join(r.values())


def test_ranks_are_contiguous_and_follow_direction_then_score():
    rows = _read("hits.csv")
    by_row: dict[tuple, list[dict]] = {}
    for r in rows:
        by_row.setdefault((r["gene"], r["mechanism_label"]), []).append(r)
    order = {"yes": 0, "unresolved": 1, "no": 2}
    for key, rs in by_row.items():
        rs.sort(key=lambda r: int(r["rank_within_gene"]))
        assert [int(r["rank_within_gene"]) for r in rs] == list(range(1, len(rs) + 1)), key
        dirs = [order[r["direction_compatible"]] for r in rs]
        assert dirs == sorted(dirs), key
        # score never increases down the ranking within a direction class
        for a, b in zip(rs, rs[1:], strict=False):
            if a["direction_compatible"] == b["direction_compatible"]:
                assert float(a["score_value"]) >= float(b["score_value"]), (key, a["intervention"], b["intervention"])


def test_no_duplicate_gene_intervention_pairs_and_all_rows_known():
    rows = _read("hits.csv")
    seen = set()
    for r in rows:
        k = (r["gene"], r["mechanism_label"], r["intervention"])
        assert k not in seen, k
        seen.add(k)
    known = {(g["gene"], g["mechanism_label"]) for g in read_gene_map()}
    assert {(r["gene"], r["mechanism_label"]) for r in rows} <= known


def test_unresolved_rows_have_only_unresolved_hits():
    unresolved = {
        (r["gene"], r["mechanism_label"]) for r in _read("direction_mapping.csv") if r["row_class"] == "unresolved"
    }
    assert len(unresolved) == 15
    for r in _read("hits.csv"):
        if (r["gene"], r["mechanism_label"]) in unresolved:
            assert r["direction_compatible"] == "unresolved", r


def test_ubiquitous_chemicals_are_excluded_unless_transported_ion():
    table = _read("gene_cofactor_table.csv")
    assert list(table[0].keys()) == TABLE_COLUMNS
    hits = {(r["gene"], r["intervention"]) for r in _read("hits.csv")}
    for t in table:
        if t["class"] == "ubiquitous":
            assert t["excluded_from_hits"] == "yes" or "transported_substance" in t["evidence_kinds"], t
            if t["excluded_from_hits"] == "yes":
                assert (t["gene"], t["candidate"]) not in hits


def test_table_has_one_row_per_gene_and_candidate():
    table = _read("gene_cofactor_table.csv")
    keys = [(t["gene"], t["candidate_id"], t["candidate"]) for t in table]
    assert len(keys) == len(set(keys))
    assert {t["gene"] for t in table} <= {g["gene"] for g in read_gene_map()}
