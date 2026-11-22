"""Integrity of the deliverables and an independent recomputation of scores from the original MATRIX shards."""
import csv
import glob
import gzip
import json
import os
import pathlib
import random

import duckdb
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
REPO = pathlib.Path(os.environ.get("REPURPOSING_ROOT", str(ROOT.parent.parent)))
RES = ROOT / "results"
WORK = ROOT / "work"
SHARDS = sorted(glob.glob(str(REPO / "kg_controls" / "data" / "matrix_scores" / "*.parquet")))


@pytest.fixture(scope="module")
def scores():
    with gzip.open(RES / "scores_long.csv.gz", "rt", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_scores_long_integrity(scores):
    assert {"gene", "intervention_id", "score", "direction_ok"} <= set(scores[0])
    keys = [(r["gene"], r["intervention_id"]) for r in scores]
    assert len(keys) == len(set(keys)), "duplicate (gene, intervention) rows"
    libs = {}
    for lib in ("L_drug", "L_nutr"):
        for r in csv.DictReader(open(REPO / "shared" / "library_v2" / f"{lib}.csv", newline="", encoding="utf-8")):
            libs[r["intervention_id"]] = lib
    assert all(r["intervention_id"] in libs and libs[r["intervention_id"]] == r["library"] for r in scores)
    assert min(float(r["score"]) for r in scores) > 3.0 and max(float(r["score"]) for r in scores) < 5.2
    genes = {l.strip() for l in (RES / "universe_genes.txt").read_text().splitlines() if l.strip()}
    assert {r["gene"] for r in scores} == genes
    assert {r["direction_ok"] for r in scores} <= {"no", "unresolved"}


def test_scope_files():
    scope = json.loads((RES / "scope.json").read_text())
    assert scope["genes_file"] == "universe_genes.txt" and scope["libraries"] == ["L_drug"]
    assert json.loads((RES / "scope_with_L_nutr.json").read_text())["libraries"] == ["L_drug", "L_nutr"]


def test_scores_equal_an_independent_recomputation(scores):
    """Re-derive 40 randomly chosen scores (seeded) from the original shards, with plain Python dictionaries and one SQL query."""
    gene_nodes, ec_of_item = {}, {}
    for r in csv.DictReader(open(WORK / "gene_disease_map.csv", newline="", encoding="utf-8")):
        if r["matrix_scored"] == "true":
            gene_nodes.setdefault(r["hgnc_symbol"], set()).add(r["mondo_id"])
    for r in csv.DictReader(open(WORK / "drug_to_library.csv", newline="", encoding="utf-8")):
        if int(r["matrix_rows_scored"]) > 0:
            ec_of_item.setdefault(r["intervention_id"], set()).add(r["matrix_ec_id"])
    sample = random.Random(20261119).sample(scores, 40)
    diseases = sorted({d for r in sample for d in gene_nodes[r["gene"]]})
    ecs = sorted({e for r in sample for e in ec_of_item[r["intervention_id"]]})
    con = duckdb.connect()
    con.execute("PRAGMA threads=2")
    con.execute("PRAGMA memory_limit='3GB'")
    flist = ", ".join("'" + f + "'" for f in SHARDS)
    dis = ", ".join("'" + d + "'" for d in diseases)
    drg = ", ".join("'" + e + "'" for e in ecs)
    rows = con.execute(f"select target, source_ec_id, transformed_treat_score from read_parquet([{flist}]) where target in ({dis}) and source_ec_id in ({drg})").fetchall()
    t = {(a, b): c for a, b, c in rows}
    for r in sample:
        expected = max(t[(d, e)] for d in gene_nodes[r["gene"]] for e in ec_of_item[r["intervention_id"]] if (d, e) in t)
        assert float(r["score"]) == pytest.approx(expected, rel=0, abs=1e-9), (r["gene"], r["intervention_id"])


def test_known_answer_pmm2_top_drug(scores):
    """The top-scored library drug of PMM2 is the best transformed score of the PMM2-CDG node among the mapped drugs."""
    pm = [r for r in scores if r["gene"] == "PMM2" and r["library"] == "L_drug"]
    top = max(pm, key=lambda r: float(r["score"]))
    con = duckdb.connect()
    con.execute("PRAGMA threads=2")
    flist = ", ".join("'" + f + "'" for f in SHARDS)
    best = con.execute(f"select max(transformed_treat_score) from read_parquet([{flist}]) where target = 'MONDO:0008907' and source_ec_id = '{top['best_matrix_drug']}'").fetchone()[0]
    assert float(top["score"]) == pytest.approx(best, abs=1e-9)
    assert top["best_disease"] == "MONDO:0008907"


def test_hits_csv_schema_and_size():
    rows = list(csv.DictReader(open(RES / "hits.csv", newline="", encoding="utf-8")))
    assert list(rows[0].keys()) == ["method", "gene", "mechanism_label", "intervention", "intervention_id", "intervention_class", "max_clinical_stage",
                                    "mechanism_class", "direction_compatible", "score_name", "score_value", "rank_within_gene", "evidence_note", "caveats", "source"]
    by = {}
    for r in rows:
        by.setdefault((r["gene"], r["mechanism_label"]), []).append(int(r["rank_within_gene"]))
    assert all(sorted(v) == list(range(1, 21)) for v in by.values())
    cdg = {r["gene"] for r in csv.DictReader(open(REPO / "shared" / "cdg_gene_rescue_map.csv", newline="", encoding="utf-8"))}
    assert {g for g, _ in by} <= cdg
