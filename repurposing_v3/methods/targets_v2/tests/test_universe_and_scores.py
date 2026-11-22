"""Universe inputs, library mapping and the integrity of the deliverable files."""
import collections
import csv
import gzip
import json
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
RES = ROOT / "results"


@pytest.fixture(scope="module")
def shared():
    import u_boot
    return u_boot.SHARED_REAL


def test_default_direction_classes_cover_the_universe(shared):
    import u_universe as U
    import protocol as P
    universe = U.load_universe()
    rows, mapping = U.default_rows(universe)
    assert len(rows) == 3395
    cnt = collections.Counter(m["direction_class"] for m in mapping.values())
    d = collections.Counter(u["default_direction"] for u in universe)
    assert cnt[P.RESTORE] == d["LoF"] == 3336
    assert cnt[P.REDUCE] == d["GoF"] == 13
    assert cnt[P.UNRESOLVED] == d["mixed"] + d["unresolved"] == 46


def test_known_answer_library_mapping(shared):
    import u_boot  # noqa: F401
    from u_library_map import LibraryIndex
    lib = LibraryIndex(shared / "library_v2" / "L_drug.csv")
    ids, route = lib.map_agent("CHEMBL20", "ACETAZOLAMIDE")
    assert route == "chembl_id" and "D:168" in ids
    ids, route = lib.map_agent("", "Carglumic acid")
    assert route == "name_key" and "D:1907" in ids
    ids, route = lib.map_agent("CHEMBL_NOT_IN_LIBRARY", "Empagliflozin")
    assert route == "name_key" and "D:3602" in ids
    # a salt-form id points at its parent molecule (ChEMBL hierarchy), here a synthetic pointer to the acetazolamide parent
    ids, route = lib.map_agent("CHEMBLX1", "NOT A NAME IN THE LIBRARY", {"CHEMBLX1": "CHEMBL20"})
    assert route == "chembl_parent" and "D:168" in ids
    ids, route = lib.map_agent("CHEMBL4297774", "AMIVANTAMAB")
    assert ids == [] and route == ""   # a biologic is outside L_drug


def test_score_construction_keeps_the_frozen_ordering(shared):
    import u_run
    from u_library_map import LibraryIndex
    lib = LibraryIndex(shared / "library_v2" / "L_drug.csv")
    hit = {"gene": "G1", "intervention_id": "CHEMBL20", "intervention": "ACETAZOLAMIDE", "tier": "T1_direct_single_protein",
           "score_value": 4.0, "direction_compatible": "yes", "max_clinical_stage": "approved", "source": "x", "target_gene": "G1"}
    hits = [hit, dict(hit, gene="G2", direction_compatible="no", score_value=0.0), dict(hit, gene="G3", direction_compatible="unresolved", score_value=1.0)]
    best_a, _ = u_run.build_scores(hits, lib, include_incompatible=False, parent_of={})
    assert {k[0] for k in best_a} == {"G1", "G3"}                       # the incompatible agent is not listed
    assert best_a[("G1", "D:168")]["score"] == pytest.approx(4.0 + 0.005)  # stage 'approved' is index 5
    assert best_a[("G1", "D:168")]["score"] > best_a[("G3", "D:168")]["score"]
    best_b, _ = u_run.build_scores(hits, lib, include_incompatible=True, parent_of={})
    assert best_b[("G2", "D:168")]["score"] < 0.1 < best_a[("G3", "D:168")]["score"]   # incompatible ranks below unlisted_score 0.1, unresolved above


def read_scores(path):
    with gzip.open(path, "rt", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_scores_long_integrity(shared):
    rows = read_scores(RES / "scores_long.csv.gz")
    assert rows and {"gene", "intervention_id", "score", "direction_ok"} <= set(rows[0])
    keys = [(r["gene"], r["intervention_id"]) for r in rows]
    assert len(keys) == len(set(keys)), "duplicate (gene, intervention) rows"
    lib = {r["intervention_id"] for r in csv.DictReader(open(shared / "library_v2" / "L_drug.csv", newline="", encoding="utf-8"))}
    assert all(r["intervention_id"] in lib for r in rows)
    assert all(r["direction_ok"] in ("yes", "unresolved") for r in rows), "direction-incompatible agents must not be listed"
    assert all(float(r["score"]) > 0 for r in rows)
    genes = {l.strip() for l in (RES / "universe_genes.txt").read_text().splitlines() if l.strip()}
    universe = {r["hgnc_symbol"] for r in csv.DictReader(open(shared / "library_v2" / "gene_universe.csv", newline="", encoding="utf-8"))}
    assert genes <= universe and {r["gene"] for r in rows} <= genes


def test_variant_file_lists_incompatible_agents_below_the_unlisted_score():
    rows = read_scores(RES / "scores_long_incompatible_below_unlisted.csv.gz")
    scope = json.loads((RES / "scope_incompatible_below_unlisted.json").read_text())
    assert scope["unlisted_score"] == 0.1
    for r in rows:
        if r["direction_ok"] == "no":
            assert float(r["score"]) < scope["unlisted_score"]
        else:
            assert float(r["score"]) > scope["unlisted_score"]


def test_scope_files_follow_the_brief():
    scope = json.loads((RES / "scope.json").read_text())
    assert scope["genes_file"] == "universe_genes.txt" and scope["libraries"] == ["L_drug"] and "unlisted_score" not in scope
    assert (RES / scope["genes_file"]).exists()
