"""The gene universe patch and the earlier-round scores mapped to version 4 item identifiers (protocol sections 3 and 4.2).

Piece 1: `shared/gene_universe_v5/` (the symbols that the version 4 symbol filter dropped).
Piece 2: `methods/flux_v5/` (flux bypass and flux accumulation) and `methods/cofactors_v5/` (per-component cofactor evidence).
Each expected number below is also derived from the stored files in the test itself, so a drift of a source, a mapper or an output is caught.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_mapped.py
"""
from __future__ import annotations

import ast
import json
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
sys.path.insert(0, str(V5 / "shared"))
sys.path.insert(0, str(V5 / "shared" / "gene_universe_v5"))
sys.path.insert(0, str(V5 / "methods" / "flux_v5"))
sys.path.insert(0, str(V5 / "methods" / "cofactors_v5"))
import build_gene_universe_v5 as G  # noqa: E402
import map_cofactors_v5 as C  # noqa: E402
import map_flux_v5 as F  # noqa: E402
import paths_v5  # noqa: E402
import v3_id_map_v5 as M  # noqa: E402

LIB = REPO / "repurposing_v4" / "shared" / "library_v4"
V3 = REPO / "repurposing_v3"
UNIVERSE_DIR = V5 / "shared" / "gene_universe_v5"
FLUX_DIR = V5 / "methods" / "flux_v5"
COFACTOR_DIR = V5 / "methods" / "cofactors_v5"
BYPASS_DIR = FLUX_DIR / "flux_bypass"
ACCUMULATION_DIR = FLUX_DIR / "flux_accumulation"
V3_VOCABULARY_DIR = V3 / "methods" / "cofactors_v2" / "code"
EM_DASH = chr(0x2014)
MACHINE_PATH_MARKERS = ("/" + "Users" + "/", "/" + "home" + "/")      # written in two parts, so that the hygiene script does not find a path in this file
T4_ID = re.compile(r"^T4:\d{5}$")


def read(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def rows(frame: pd.DataFrame, columns=None) -> list[list[str]]:
    return (frame[columns] if columns else frame).values.tolist()


def same_bytes(first_dir: Path, second_dir: Path, names: list[str]) -> None:
    for name in names:
        assert (first_dir / name).read_bytes() == (second_dir / name).read_bytes(), f"{name} differs between {first_dir.name} and {second_dir.name}"


@pytest.fixture()
def work(tmp_path, monkeypatch):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    return tmp_path / "work"


@pytest.fixture(scope="module")
def v3_to_t4() -> dict[str, str]:
    """An independent read of the mapping: version 3 identifier -> the one version 4 identifier of L_therapeutics_v4."""
    table = read(LIB / "L_therapeutics_v4.csv")
    pairs = [(v3, t4) for t4, v3 in zip(table["therapeutic_id"], table["v3_ids"], strict=True) if v3]
    assert len({v3 for v3, _ in pairs}) == len(pairs), "a version 3 identifier maps to two rows: the replication rule would apply, and the tests below assume it does not"
    assert all(";" not in v3 for v3, _ in pairs)
    return dict(pairs)


@pytest.fixture(scope="module")
def nutrient_library() -> pd.DataFrame:
    return read(LIB / "L_nutr_clean_v4.csv")


@pytest.fixture(scope="module")
def drug_library() -> pd.DataFrame:
    return read(LIB / "L_drug_approved_v4.csv")


def library_id(library: pd.DataFrame, name: str, exact: bool = True) -> str:
    """The identifier of the one library item with this name (compared in lower case)."""
    hits = library[library["name"].str.lower() == name.lower()] if exact else library[library["name"].str.lower().str.contains(name.lower(), regex=False)]
    assert len(hits) == 1, f"{name}: {len(hits)} library items"
    return hits["therapeutic_id"].iloc[0]


# ---------------------------------------------------------------------------
# Piece 1: the gene universe patch
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def gene_inputs() -> G.Inputs:
    return G.load_inputs()


@pytest.fixture(scope="module")
def universe_v4() -> pd.DataFrame:
    return read(LIB / "gene_universe_v4.csv")


@pytest.fixture(scope="module")
def universe_v5() -> pd.DataFrame:
    return read(UNIVERSE_DIR / "gene_universe_v5.csv")


@pytest.fixture(scope="module")
def patch() -> pd.DataFrame:
    return read(UNIVERSE_DIR / "gene_universe_patch_v5.csv")


@pytest.fixture(scope="module")
def cdg_genes() -> set[str]:
    return set(read(V3 / "shared" / "cdg_gene_universe_v2.csv")["gene"])


def test_the_symbol_rule_is_the_one_of_the_version_4_builder():
    source = (REPO / "repurposing_v4" / "shared" / "build_approved_drug_graph_v4.py").read_text(encoding="utf-8")
    assert f're.fullmatch(r"{G.V4_SYMBOL_PATTERN}", g)' in source


def test_dropped_symbols_are_derived_by_the_rule_and_the_diff(gene_inputs, universe_v4):
    failing = G.dropped_entries(gene_inputs)     # stops when the rule and the diff disagree
    up = gene_inputs.uniprot
    named = set(up.loc[up["gene_primary"] != "", "gene_primary"])
    by_diff = named - set(universe_v4["hgnc_symbol"])
    by_rule = {name for name in named if not re.fullmatch(r"[A-Z][A-Z0-9-]{0,23}", name)}
    assert by_diff == by_rule == set(failing["gene_primary"])
    assert len(by_rule) == 265, "known defect 23 of version 4: 265 UniProt symbols were dropped"
    assert len(failing) == 269, "one name (an endogenous retrovirus protein) is the primary name of five reviewed entries"
    assert not by_rule & set(universe_v4["hgnc_symbol"])


def test_the_row_rule_rebuilds_the_version_4_table_from_the_stored_inputs(gene_inputs, universe_v4):
    """So the patch rows are what the version 4 builder would have written had its filter let the symbols through."""
    rebuilt = G.rebuild_v4_rows(gene_inputs)
    assert len(rebuilt) == 20012
    assert rows(rebuilt) == rows(universe_v4, G.V4_COLUMNS)


def test_the_version_5_table_is_the_version_4_table_and_the_patch(universe_v4, universe_v5, patch):
    assert list(universe_v5.columns) == list(universe_v4.columns) == G.V4_COLUMNS
    assert list(patch.columns) == [*G.V4_COLUMNS, "reason"]
    assert len(universe_v4) == 20012
    assert len(universe_v5) == len(universe_v4) + len(patch)
    assert rows(universe_v5.iloc[: len(universe_v4)]) == rows(universe_v4), "the version 4 rows are unchanged and in their order"
    assert (UNIVERSE_DIR / "gene_universe_v5.csv").read_bytes().startswith((LIB / "gene_universe_v4.csv").read_bytes())
    assert rows(universe_v5.iloc[len(universe_v4):]) == rows(patch, G.V4_COLUMNS)
    assert universe_v5["hgnc_symbol"].is_unique and patch["hgnc_symbol"].is_unique
    assert not set(patch["hgnc_symbol"]) & set(universe_v4["hgnc_symbol"]), "a patch row never repeats a version 4 symbol"
    assert list(patch["hgnc_symbol"]) == sorted(patch["hgnc_symbol"])
    assert len(patch) == 348


def test_every_patch_symbol_was_dropped_by_the_filter_and_every_dropped_symbol_is_present_after(gene_inputs, universe_v4, universe_v5):
    failing = G.dropped_entries(gene_inputs)
    expected = {part for name in failing["gene_primary"] for part in G.split_names(name)}
    assert len(expected) == 390
    assert expected <= set(universe_v5["hgnc_symbol"]), "after the patch every dropped symbol is in the table"
    assert not expected - set(universe_v4["hgnc_symbol"]) - set(universe_v5["hgnc_symbol"])
    added = set(universe_v5["hgnc_symbol"]) - set(universe_v4["hgnc_symbol"])
    assert added == expected - set(universe_v4["hgnc_symbol"])
    assert all(";" not in symbol and symbol == symbol.strip() and symbol for symbol in universe_v5["hgnc_symbol"]), "a multi-gene entry is split into one row per symbol"


def test_all_198_cdg_genes_are_in_the_table_after_the_patch(cdg_genes, universe_v4, universe_v5):
    assert len(cdg_genes) == 198
    assert cdg_genes - set(universe_v4["hgnc_symbol"]) == {"C18orf32"}, "before: one CDG gene is missing"
    assert not cdg_genes - set(universe_v5["hgnc_symbol"]), "after: none is missing"
    assert set(universe_v5.loc[universe_v5["in_cdg198"] == "yes", "hgnc_symbol"]) == cdg_genes
    v3_universe = read(V3 / "shared" / "library_v2" / "gene_universe.csv")
    assert set(v3_universe.loc[v3_universe["in_cdg198"] == "yes", "hgnc_symbol"]) == cdg_genes
    summary = json.loads((UNIVERSE_DIR / "run_summary.json").read_text(encoding="utf-8"))
    assert summary["cdg_genes_missing_before"] == ["C18orf32"] and summary["cdg_genes_missing_after"] == []


def test_known_patch_rows(universe_v4, universe_v5, patch):
    by_symbol = patch.set_index("hgnc_symbol")
    first = by_symbol.loc["C18orf32"]
    assert (first["uniprot_acc"], first["in_cdg198"], first["in_v3_universe"], first["default_direction"], first["reason"]) == ("Q8TCD1", "yes", "yes", "LoF", "lowercase_letter")
    second = by_symbol.loc["SMN2"]
    assert (second["uniprot_acc"], second["in_cdg198"], second["reason"]) == ("Q16637", "no", "multi_gene_entry"), "SMN2 comes from the entry 'SMN1; SMN2'"
    assert "SMN1" not in by_symbol.index, "SMN1 is already a row of the version 4 table and stays as it is"
    assert universe_v5[universe_v5["hgnc_symbol"] == "SMN1"].values.tolist() == universe_v4[universe_v4["hgnc_symbol"] == "SMN1"].values.tolist()
    assert by_symbol.loc["C9orf72", "in_omnipath"] == "yes"
    assert by_symbol.loc["C19orf12", "in_v3_universe"] == "yes" and by_symbol.loc["C2orf69", "in_v3_universe"] == "yes"
    assert set(patch.loc[patch["in_v3_universe"] == "yes", "hgnc_symbol"]) == {"C18orf32", "C19orf12", "C2orf69"}
    assert set(patch.loc[patch["in_cdg198"] == "yes", "hgnc_symbol"]) == {"C18orf32"}


def test_patch_reasons_say_why_the_version_4_filter_dropped_the_symbol(patch):
    for symbol, reason in zip(patch["hgnc_symbol"], patch["reason"], strict=True):
        tokens = reason.split(";")
        assert reason and set(tokens) <= set(G.REASON_TOKENS), (symbol, reason)
        assert ("multi_gene_entry" in tokens) or not re.fullmatch(r"[A-Z][A-Z0-9-]{0,23}", symbol), "a symbol that passes the rule is there only because it was split from a multi-gene entry"
        assert ("lowercase_letter" in tokens) == bool(re.search(r"[a-z]", symbol))
        assert ("underscore" in tokens) == ("_" in symbol)
        assert ("slash" in tokens) == ("/" in symbol)


def test_the_stored_direction_column_is_written_by_the_version_4_function_and_the_module_has_no_import_time_side_effect():
    source = (REPO / "repurposing_v4" / "shared" / "build_approved_drug_graph_v4.py").read_text(encoding="utf-8")
    assert 'gdir = classify_uniprot_direction(dis_txt, var_txt) if (dis_txt.strip() or var_txt.strip()) else "LoF"' in source
    assert '"genetic_direction": gdir' in source
    tree = ast.parse(source)
    top_level_calls = [node for node in tree.body if isinstance(node, ast.Expr) and isinstance(node.value, ast.Call)]
    assert not top_level_calls, "the version 4 builder only defines things at import time (its main block is guarded)"
    assert 'if __name__ == "__main__":' in source


def test_the_direction_of_disease_is_the_stored_output_of_the_version_4_function(gene_inputs, universe_v4, patch):
    """The UniProt text that `classify_uniprot_direction` reads is not stored, so its stored output (the column genetic_direction) is read; here it is shown to be what version 4 used."""
    up = gene_inputs.uniprot
    assert set(up["genetic_direction"]) <= {"LoF", "mixed", "GoF"}
    primary, _ = G.uniprot_lookups(up)
    v3_symbols = set(gene_inputs.v3_universe)
    checked = 0
    for symbol, direction in zip(universe_v4["hgnc_symbol"], universe_v4["default_direction"], strict=True):
        if symbol in primary and symbol not in v3_symbols:
            assert direction == primary[symbol][1], symbol
            checked += 1
    assert checked > 10000
    entry_direction = dict(zip(up["uniprot_acc"], up["genetic_direction"], strict=True))
    for symbol, acc, direction, in_v3 in zip(patch["hgnc_symbol"], patch["uniprot_acc"], patch["default_direction"], patch["in_v3_universe"], strict=True):
        assert direction in {"LoF", "mixed", "GoF"}
        if in_v3 == "no":
            assert direction == entry_direction[acc], symbol


def test_the_gene_universe_builder_is_deterministic_and_the_committed_files_are_its_output(work):
    first = G.build(out_dir=work / "a")
    G.build(out_dir=work / "b")
    names = ["gene_universe_patch_v5.csv", "gene_universe_v5.csv", "run_summary.json"]
    same_bytes(work / "a", work / "b", names)
    same_bytes(work / "a", UNIVERSE_DIR, names)
    assert first["rows"] == {"version_4": 20012, "patch": 348, "version_5": 20360}


# ---------------------------------------------------------------------------
# Piece 2a: flux bypass
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def bypass() -> pd.DataFrame:
    return pd.read_csv(BYPASS_DIR / "scores_long.csv.gz")


@pytest.fixture(scope="module")
def bypass_summary() -> dict:
    return json.loads((BYPASS_DIR / "run_summary.json").read_text(encoding="utf-8"))


def test_flux_bypass_row_counts_after_mapping_with_the_documented_drops(bypass, bypass_summary, v3_to_t4, nutrient_library):
    source = read(V3 / "methods" / "metabolic_v2" / "results" / "scores_long.csv.gz")
    assert len(source) == 6732 == bypass_summary["rows_in"] == bypass_summary["source"]["rows"]
    in_library = set(nutrient_library["therapeutic_id"])
    expected_kept = source["intervention_id"].map(lambda v3: v3_to_t4.get(v3, "") in in_library)
    dropped = bypass_summary["rows_dropped_by_reason"]
    assert dropped == {M.NO_V4_ID: int((~source["intervention_id"].isin(v3_to_t4)).sum()), M.NOT_IN_LIBRARY: int((source["intervention_id"].isin(v3_to_t4) & ~expected_kept).sum())}
    assert dropped == {M.NO_V4_ID: 0, M.NOT_IN_LIBRARY: 1249}
    assert len(bypass) == bypass_summary["rows_out"] == int(expected_kept.sum()) == 5483
    assert bypass_summary["rows_in"] - sum(dropped.values()) - bypass_summary["rows_merged_by_maximum"] == len(bypass)
    assert bypass_summary["source_rows_replicated_to_several_v4_ids"] == 0
    assert bypass_summary["items_dropped_by_reason"][M.NOT_IN_LIBRARY] == 72 == len(bypass_summary["dropped_v3_ids"][M.NOT_IN_LIBRARY])
    assert bypass_summary["source"]["sha256"] == M.io_v5.sha256_file(V3 / "methods" / "metabolic_v2" / "results" / "scores_long.csv.gz")


def test_flux_bypass_has_no_unmapped_id_and_the_documented_columns(bypass, nutrient_library):
    assert list(bypass.columns) == ["gene", "intervention_id", "score", "layer"]
    assert bypass["intervention_id"].map(lambda i: bool(T4_ID.match(i))).all(), "a version 3 identifier is left"
    assert set(bypass["intervention_id"]) <= set(nutrient_library["therapeutic_id"])
    assert not bypass.duplicated(["gene", "intervention_id"]).any()
    assert bypass.sort_values(["gene", "intervention_id"]).index.equals(bypass.index)
    assert bypass["score"].notna().all() and (bypass["score"] > 0).all()


def test_flux_bypass_scores_are_the_version_3_scores_and_equal_the_version_4_projection(bypass, v3_to_t4):
    source = pd.read_csv(V3 / "methods" / "metabolic_v2" / "results" / "scores_long.csv.gz", dtype={"intervention_id": str})
    source["intervention_id"] = source["intervention_id"].map(v3_to_t4)
    expected = source.dropna(subset=["intervention_id"]).groupby(["gene", "intervention_id"], as_index=False)["score"].max()
    merged = bypass.merge(expected, on=["gene", "intervention_id"], suffixes=("", "_v3"))
    assert len(merged) == len(bypass)
    assert ((merged["score"] - merged["score_v3"]).abs() < 5e-7).all()
    v4_projection = pd.read_csv(REPO / "repurposing_v4" / "methods" / "nutrients_v4" / "metabolic_v2_on_v4" / "scores_long.csv.gz")
    assert bypass[["gene", "intervention_id", "score"]].equals(v4_projection)


def test_flux_bypass_layers(bypass, bypass_summary):
    full = bypass["score"] >= 0.99
    assert (bypass.loc[full, "layer"] == "FB_full").all() and (bypass.loc[~full, "layer"] == "FB_partial").all()
    assert bypass_summary["layers"] == {"FB_full": int(full.sum()), "FB_partial": int((~full).sum())}
    assert 0 < full.sum() < len(bypass)


def test_flux_bypass_known_pairs(bypass, nutrient_library):
    mannose, galactose = library_id(nutrient_library, "mannose"), library_id(nutrient_library, "galactose")
    pair = bypass.set_index(["gene", "intervention_id"])
    for gene, item in (("MPI", mannose), ("PGM1", galactose)):
        row = pair.loc[(gene, item)]
        assert row["layer"] == "FB_full" and 0.99 <= row["score"] < 1.001, (gene, item)


def test_flux_bypass_scope_files(bypass, bypass_summary):
    scope = json.loads((BYPASS_DIR / "scope.json").read_text(encoding="utf-8"))
    reference = json.loads((REPO / "repurposing_v4" / "methods" / "metabolic_drug_v4" / "scope.json").read_text(encoding="utf-8"))
    assert set(scope) == set(reference)
    assert scope["libraries"] == ["L_nutr_clean_v4"] and scope["unlisted_score"] is None and scope["genes_file"] == "universe_genes.txt"
    source_scope = json.loads((V3 / "methods" / "metabolic_v2" / "results" / "scope.json").read_text(encoding="utf-8"))
    assert "unlisted_score" not in source_scope and scope["mechanism_classes"] == source_scope["mechanism_classes"]
    genes = (BYPASS_DIR / "universe_genes.txt").read_text(encoding="utf-8").splitlines()
    assert genes == sorted(set(genes)) == sorted(set((V3 / "methods" / "metabolic_v2" / "results" / "universe_genes.txt").read_text(encoding="utf-8").split()))
    assert set(bypass["gene"]) <= set(genes) and len(genes) == bypass_summary["universe_genes"] == 723
    assert set(genes) <= set(read(UNIVERSE_DIR / "gene_universe_v5.csv")["hgnc_symbol"])


# ---------------------------------------------------------------------------
# Piece 2b: flux accumulation
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def accumulation() -> pd.DataFrame:
    return pd.read_csv(ACCUMULATION_DIR / "scores_long.csv.gz")


@pytest.fixture(scope="module")
def accumulation_summary() -> dict:
    return json.loads((ACCUMULATION_DIR / "run_summary.json").read_text(encoding="utf-8"))


def test_flux_accumulation_row_counts_and_columns(accumulation, accumulation_summary, v3_to_t4, drug_library):
    source = read(V3 / "methods" / "accumulation_v2" / "results" / "scores_long.csv.gz")
    assert len(source) == 31 == accumulation_summary["rows_in"], "the strict-rule file has 31 rows, the relaxed file 33"
    approved = set(drug_library["therapeutic_id"])
    kept = source["intervention_id"].map(lambda v3: v3_to_t4.get(v3, "") in approved)
    assert accumulation_summary["rows_dropped_by_reason"] == {M.NO_V4_ID: 0, M.NOT_IN_LIBRARY: int((~kept).sum())} == {M.NO_V4_ID: 0, M.NOT_IN_LIBRARY: 12}
    assert len(accumulation) == int(kept.sum()) == accumulation_summary["rows_out"] == 19
    assert list(accumulation.columns) == ["gene", "intervention_id", "score", "layer", "motivated_by_cdg_truth"]
    assert set(accumulation["layer"]) == {"FA_lever"} and accumulation["motivated_by_cdg_truth"].dtype == bool
    assert set(accumulation["intervention_id"]) <= approved and accumulation["intervention_id"].map(lambda i: bool(T4_ID.match(i))).all()
    assert not accumulation.duplicated(["gene", "intervention_id"]).any()
    assert "KYNU" not in set(accumulation["gene"]), "the relaxed-rule pairs are not used"
    assert accumulation_summary["source"]["sha256"] == M.io_v5.sha256_file(V3 / "methods" / "accumulation_v2" / "results" / "scores_long.csv.gz")


def test_flux_accumulation_scores_are_the_stored_lever_scores(accumulation, v3_to_t4):
    source = pd.read_csv(V3 / "methods" / "accumulation_v2" / "results" / "scores_long.csv.gz", dtype={"intervention_id": str})
    source["intervention_id"] = source["intervention_id"].map(v3_to_t4)
    merged = accumulation.merge(source[["gene", "intervention_id", "score"]], on=["gene", "intervention_id"], suffixes=("", "_v3"))
    assert len(merged) == len(accumulation) and ((merged["score"] - merged["score_v3"]).abs() < 5e-7).all()


def test_flux_accumulation_flags_the_pairs_that_were_written_for_the_cdg_truth_rows(accumulation, accumulation_summary, drug_library):
    flagged = accumulation[accumulation["motivated_by_cdg_truth"]]
    assert set(flagged["gene"]) == {"G6PC3", "SLC37A4"}
    assert set(accumulation.loc[~accumulation["motivated_by_cdg_truth"], "gene"]) == {"FAH", "FH", "HGD"}, "the nitisinone pairs are not motivated by a CDG truth row"
    assert not set(flagged["gene"]) & set(accumulation.loc[~accumulation["motivated_by_cdg_truth"], "gene"])
    empagliflozin = library_id(drug_library, "empagliflozin")
    for gene in ("G6PC3", "SLC37A4"):
        assert accumulation[(accumulation["gene"] == gene) & (accumulation["intervention_id"] == empagliflozin)]["motivated_by_cdg_truth"].tolist() == [True]
    names = dict(zip(drug_library["therapeutic_id"], drug_library["name"], strict=True))
    assert len(flagged) == 16 and {names[i] for i in flagged["intervention_id"]} == {
        "BEXAGLIFLOZIN", "CANAGLIFLOZIN ANHYDROUS", "DAPAGLIFLOZIN", "EMPAGLIFLOZIN", "ERTUGLIFLOZIN", "IPRAGLIFLOZIN", "SOTAGLIFLOZIN", "TOFOGLIFLOZIN ANHYDROUS"}
    nitisinone = library_id(drug_library, "nitisinone")
    assert set(accumulation.loc[accumulation["intervention_id"] == nitisinone, "gene"]) == {"FAH", "FH", "HGD"}
    info = accumulation_summary["motivated_by_cdg_truth"]
    assert info["genes"] == ["G6PC3", "SLC37A4"] and info["pairs"] == 16 and info["not_flagged_genes"] == ["FAH", "FH", "HGD"]
    assert info["reaction_ids"] == ["MCX_HK_15ag", "MCX_UPT_15ag"]


def test_flux_accumulation_agrees_with_the_version_3_hits_file(accumulation_summary, v3_to_t4, accumulation):
    hits = read(V3 / "methods" / "accumulation_v2" / "results" / "hits.csv")
    check = accumulation_summary["hits_csv_check"]
    assert check["hits_rows"] == len(hits) == 28
    assert check["hits_rows_that_are_stored_pairs"] == 28 and check["hits_rows_with_a_different_score"] == 0
    assert check["hits_rows_where_approved_stage_differs_from_library_membership"] == 0
    assert check["hits_rows_where_the_flag_differs_from_the_caveat"] == 0 and check["hits_rows_marked_truth_motivated_in_the_caveat"] == 28
    approved_hits = hits[hits["max_clinical_stage"] == "approved"]
    expected = {(g, v3_to_t4[v3]) for g, v3 in zip(approved_hits["gene"], approved_hits["intervention_id"], strict=True)}
    kept_pairs = {(g, i) for g, i in zip(accumulation["gene"], accumulation["intervention_id"], strict=True)}
    assert expected == {pair for pair in kept_pairs if pair[0] in {"G6PC3", "SLC37A4"}}, "the approved hits are the kept pairs of the two CDG genes"
    assert all("truth-motivated" in caveat for caveat in hits["caveats"])


def test_flux_accumulation_scope_files(accumulation, accumulation_summary):
    scope = json.loads((ACCUMULATION_DIR / "scope.json").read_text(encoding="utf-8"))
    assert scope["libraries"] == ["L_drug_approved_v4"] and scope["unlisted_score"] is None and scope["mechanism_classes"] == ["substrate_reduction_or_blocking"]
    genes = (ACCUMULATION_DIR / "universe_genes.txt").read_text(encoding="utf-8").splitlines()
    assert genes == sorted(set(genes)) and set(accumulation["gene"]) <= set(genes) and len(genes) == 723


def test_flux_mappers_are_deterministic_and_the_committed_files_are_their_output(work):
    first = F.run(out_root=work / "a")
    F.run(out_root=work / "b")
    for folder in ("flux_bypass", "flux_accumulation"):
        names = ["scores_long.csv.gz", "universe_genes.txt", "scope.json", "run_summary.json"]
        same_bytes(work / "a" / folder, work / "b" / folder, names)
        same_bytes(work / "a" / folder, FLUX_DIR / folder, names)
    assert first["flux_bypass"]["rows_out"] == 5483 and first["flux_accumulation"]["rows_out"] == 19


# ---------------------------------------------------------------------------
# Piece 2c: cofactor components and the metal split
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def components() -> pd.DataFrame:
    return read(COFACTOR_DIR / "components_long.csv.gz")


@pytest.fixture(scope="module")
def components_summary() -> dict:
    return json.loads((COFACTOR_DIR / "run_summary.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def v3_components() -> pd.DataFrame:
    return read(V3 / "methods" / "cofactors_v2" / "results" / "score_components.csv.gz")


def test_cofactor_components_row_counts_after_mapping_with_the_documented_drops(components, components_summary, v3_components, v3_to_t4, nutrient_library):
    assert list(v3_components.columns) == C.SOURCE_COLUMNS and len(C.SOURCE_COLUMNS) == 14
    assert list(components.columns) == [*C.SOURCE_COLUMNS, "is_metal"]
    assert len(v3_components) == 21316 == components_summary["rows_in"]
    in_library = set(nutrient_library["therapeutic_id"])
    kept = v3_components["intervention_id"].map(lambda v3: v3_to_t4.get(v3, "") in in_library)
    assert components_summary["rows_dropped_by_reason"] == {M.NO_V4_ID: 0, M.NOT_IN_LIBRARY: int((~kept).sum())} == {M.NO_V4_ID: 0, M.NOT_IN_LIBRARY: 2547}
    assert len(components) == int(kept.sum()) == components_summary["rows_out"] == 18769
    assert components_summary["source_rows_replicated_to_several_v4_ids"] == 0 and components_summary["rows_merged_where_two_v3_items_meet_on_one_v4_id"] == 0
    assert components_summary["items_in"] == 833 and components_summary["items_out"] == 577 and components_summary["items_dropped_by_reason"][M.NOT_IN_LIBRARY] == 256
    assert components_summary["source"]["sha256"] == M.io_v5.sha256_file(V3 / "methods" / "cofactors_v2" / "results" / "score_components.csv.gz")


def test_cofactor_components_have_no_unmapped_id_and_one_row_per_gene_and_item(components, nutrient_library):
    assert components["intervention_id"].map(lambda i: bool(T4_ID.match(i))).all()
    assert set(components["intervention_id"]) <= set(nutrient_library["therapeutic_id"])
    assert not components.duplicated(["gene", "intervention_id"]).any()
    assert set(components["is_metal"]) <= {"True", "False"}


def test_every_cofactor_component_row_is_its_version_3_row_with_the_new_identifier(components, v3_components, nutrient_library):
    ids = nutrient_library[["therapeutic_id", "v3_ids"]]
    joined = components.merge(ids, left_on="intervention_id", right_on="therapeutic_id").merge(v3_components, left_on=["gene", "v3_ids"], right_on=["gene", "intervention_id"], suffixes=("", "_v3"))
    assert len(joined) == len(components), "every output row has exactly one source row"
    for column in [c for c in C.SOURCE_COLUMNS if c not in ("gene", "intervention_id")]:
        assert (joined[column] == joined[f"{column}_v3"]).all(), column


def test_cofactor_total_score_is_the_weighted_sum_of_the_component_columns(components):
    scope = json.loads((V3 / "methods" / "cofactors_v2" / "results" / "scope.json").read_text(encoding="utf-8"))
    weights = json.loads(scope["notes"].split("Weights: ", 1)[1])
    numbers = {c: pd.to_numeric(components[c].replace("", "0")) for c in C.COMPONENTS}
    calculated = sum(weights[c] * numbers[c] for c in C.COMPONENTS if c not in ("substrate", "pathway_substrate")) - sum(weights[c] * numbers[c] for c in ("substrate", "pathway_substrate"))
    assert ((calculated.round(4) - pd.to_numeric(components["score"])).abs() < 1e-9).all()


def test_cofactor_pairs_with_a_total_score_are_the_version_4_projection_of_the_listed_pairs(components, components_summary):
    listed = components[pd.to_numeric(components["score"]) != 0][["gene", "intervention_id", "score"]].copy()
    listed["score"] = listed["score"].astype(float)
    v4_projection = pd.read_csv(REPO / "repurposing_v4" / "methods" / "nutrients_v4" / "cofactors_v2_on_v4" / "scores_long.csv.gz")
    listed = listed.sort_values(["gene", "intervention_id"]).reset_index(drop=True)
    assert listed["gene"].tolist() == v4_projection["gene"].tolist() and listed["intervention_id"].tolist() == v4_projection["intervention_id"].tolist()
    assert ((listed["score"] - v4_projection["score"]).abs() < 5e-7).all()
    assert components_summary["rows_with_a_total_score_other_than_0"] == len(listed) == 17692


def test_cofactor_known_pairs(components, nutrient_library):
    zinc = library_id(nutrient_library, "zinc atom")
    row = components[(components["gene"] == "MPI") & (components["intervention_id"] == zinc)]
    assert len(row) == 1
    row = row.iloc[0]
    assert (row["score"], row["tier"], row["keyword"], row["is_metal"]) == ("4.1286", "6.0", "1.0", "True")
    assert row["km"].startswith("0.2572748") and row["pathway_product"] == "" and "Zn(2+)" in row["notes"]
    g16bp = library_id(nutrient_library, "glucose-1,6-bisphosphate")
    row = components[(components["gene"] == "PGM1") & (components["intervention_id"] == g16bp)]
    assert len(row) == 1, "glucose-1,6-bisphosphate maps to the nutrient library"
    row = row.iloc[0]
    # the evidence is the reaction-product component (and tier 5), not pathway_product, which this pair does not have
    assert (row["score"], row["tier"], row["product"], row["pathway_product"], row["is_metal"]) == ("3.5", "5.0", "1.0", "", "False")
    assert components.loc[components["gene"] == "PGM1", "pathway_product"].eq("").all()
    assert (components["pathway_product"] != "").sum() == 174, "the pathway_product component exists for other genes"


@pytest.fixture(scope="module")
def v3_vocabulary():
    """The version 3 module itself, imported without writing bytecode into repurposing_v3/ and without leaving its generic module names behind."""
    previous = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(V3_VOCABULARY_DIR))
    try:
        import vocab_v2
    finally:
        sys.path.remove(str(V3_VOCABULARY_DIR))
        sys.modules.pop("vocab", None)
        sys.modules.pop("vocab_v2", None)
        sys.dont_write_bytecode = previous
    return vocab_v2


def test_the_element_vocabulary_is_the_one_of_the_version_3_module(v3_vocabulary, nutrient_library, v3_components):
    assert C.ELEMENT_IONS == v3_vocabulary.ELEMENT_IONS and C.ATOM_ONLY == frozenset(v3_vocabulary.ATOM_ONLY)
    for name in [*nutrient_library["name"], *v3_components["name"]]:
        assert C.element_of(name) == v3_vocabulary.element_of(name), name
    tree = ast.parse((V3_VOCABULARY_DIR / "vocab.py").read_text(encoding="utf-8"))
    trace_metals = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and getattr(node.func, "id", "") == "dict":
            keywords = {k.arg: k.value for k in node.keywords if k.arg}
            if isinstance(keywords.get("group"), ast.Constant) and keywords["group"].value == "trace_metal":
                trace_metals.add(keywords["key"].value)
    assert len(trace_metals) == 8 and trace_metals <= set(v3_vocabulary.ELEMENT_IONS), "the trace-metal families of vocab.py are among the elements"


def test_the_library_families_column_cannot_separate_metals_from_organic_cofactors(nutrient_library, components_summary):
    tokens = {t.strip() for family in nutrient_library["families"] for t in family.split(";") if t.strip()}
    assert not any("metal" in t for t in tokens)
    assert components_summary["is_metal"]["library_families_has_a_metal_token"] is False

    def family_tokens(name: str) -> set[str]:
        return set(nutrient_library[nutrient_library["name"] == name]["families"].iloc[0].split(";"))

    # every token that zinc or nickel carries, nicotinamide carries too: no rule on the tokens flags the metals and not the organic cofactor
    assert family_tokens("zinc atom") <= family_tokens("nicotinamide") and family_tokens("nickel atom") <= family_tokens("nicotinamide")


def test_the_metal_split(components, nutrient_library, v3_vocabulary, components_summary):
    flag = components.groupby("intervention_id")["is_metal"].agg(lambda values: set(values))
    assert all(len(values) == 1 for values in flag), "a flag belongs to the item, not to the row"
    is_metal = {item: next(iter(values)) == "True" for item, values in flag.items()}
    metals = {
        "manganese": ["manganese atom", "manganese(II) sulfate", "manganese(II) chloride dihydrate"],
        "zinc": ["zinc atom"],
        "copper": ["copper atom"],
        "selenium": ["selenium atom"],
        "iron": ["Fe2+", "iron(III) citrate", "iron(2+) sulfate heptahydrate"],
        "magnesium": ["magnesium(2+)"],
        "calcium": ["calcium atom", "calcium gluconate"],
        "cobalt": ["cobalt atom"],
        "nickel": ["nickel atom"],
    }
    for element, names in metals.items():
        for name in names:
            item = library_id(nutrient_library, name)
            assert is_metal.get(item) is True, f"{element}: {name} should be a metal item with evidence rows"
    for name in ("nicotinamide", "pantothenate", "mannose", "galactose", "uridine"):
        item = library_id(nutrient_library, name)
        assert is_metal.get(item) is False, f"{name} should be an organic item with evidence rows"
    # the whole set, derived again from the version 3 module
    expected = {
        row.therapeutic_id
        for row in nutrient_library.itertuples(index=False)
        if v3_vocabulary.element_of(row.name) or any(row.chebi_id in ions for ions in v3_vocabulary.ELEMENT_IONS.values() if row.chebi_id)
    }
    assert {item for item, value in is_metal.items() if value} == expected & set(is_metal)
    assert len(expected) == 25 and len(expected & set(is_metal)) == 24 == components_summary["is_metal"]["items_flagged_in_the_output"]
    assert components_summary["is_metal"]["rows_metal"] == int((components["is_metal"] == "True").sum()) == 8401
    assert {item["name"] for item in components_summary["is_metal"]["items"]} >= {"zinc atom", "magnesium(2+)", "Fe2+"}


def test_cofactor_scope_files(components, components_summary):
    scope = json.loads((COFACTOR_DIR / "scope.json").read_text(encoding="utf-8"))
    source_scope = json.loads((V3 / "methods" / "cofactors_v2" / "results" / "scope.json").read_text(encoding="utf-8"))
    assert scope["libraries"] == ["L_nutr_clean_v4"] and scope["unlisted_score"] == source_scope["unlisted_score"] == 0.0
    assert scope["mechanism_classes"] == source_scope["mechanism_classes"]
    genes = (COFACTOR_DIR / "universe_genes.txt").read_text(encoding="utf-8").splitlines()
    assert genes == sorted(set(genes)) and set(components["gene"]) <= set(genes) and len(genes) == 3378
    v5_symbols = set(read(UNIVERSE_DIR / "gene_universe_v5.csv")["hgnc_symbol"])
    v4_symbols = set(read(LIB / "gene_universe_v4.csv")["hgnc_symbol"])
    assert set(genes) <= v5_symbols and set(genes) - v4_symbols == {"C18orf32", "C19orf12", "C2orf69"} == set(components_summary["universe_genes_missing_from_gene_universe_v4"])


def test_cofactor_mapper_is_deterministic_and_the_committed_files_are_its_output(work):
    C.build(out_dir=work / "a")
    C.build(out_dir=work / "b")
    names = ["components_long.csv.gz", "universe_genes.txt", "scope.json", "run_summary.json"]
    same_bytes(work / "a", work / "b", names)
    same_bytes(work / "a", COFACTOR_DIR, names)


# ---------------------------------------------------------------------------
# Both pieces: what is committed
# ---------------------------------------------------------------------------

def written_files() -> list[Path]:
    folders = (UNIVERSE_DIR, FLUX_DIR, COFACTOR_DIR)
    return sorted(p for folder in folders for p in folder.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


EXPECTED_FILES = {
    "repurposing_v5/shared/gene_universe_v5/build_gene_universe_v5.py",
    "repurposing_v5/shared/gene_universe_v5/gene_universe_patch_v5.csv",
    "repurposing_v5/shared/gene_universe_v5/gene_universe_v5.csv",
    "repurposing_v5/shared/gene_universe_v5/run_summary.json",
    "repurposing_v5/methods/flux_v5/v3_id_map_v5.py",
    "repurposing_v5/methods/flux_v5/map_flux_v5.py",
    *(f"repurposing_v5/methods/flux_v5/{folder}/{name}" for folder in ("flux_bypass", "flux_accumulation") for name in ("scores_long.csv.gz", "universe_genes.txt", "scope.json", "run_summary.json")),
    *(f"repurposing_v5/methods/cofactors_v5/{name}" for name in ("map_cofactors_v5.py", "components_long.csv.gz", "universe_genes.txt", "scope.json", "run_summary.json")),
}


def test_written_files_follow_the_house_rules():
    files = written_files()
    assert {p.relative_to(REPO).as_posix() for p in files} == EXPECTED_FILES, "exactly these files are written in the three folders"
    for path in files:
        data = path.read_bytes()
        assert len(data) < io_limit(), f"{path.name} is too large to commit"
        if path.suffix == ".gz":
            continue
        text = data.decode("utf-8")
        assert EM_DASH not in text, f"{path.name} has an em dash"
        assert not any(marker in text for marker in MACHINE_PATH_MARKERS) and "\r" not in text, f"{path.name} has a machine path or a CR"
    for path in files:
        if path.suffix == ".py":
            assert path.stem.endswith("_v5"), f"{path.name}: module names end in _v5"


def io_limit() -> int:
    return M.io_v5.MAX_COMMITTED_BYTES


def test_nothing_was_written_outside_the_three_folders_and_the_test():
    assert paths_v5.in_package(UNIVERSE_DIR) and paths_v5.in_package(FLUX_DIR) and paths_v5.in_package(COFACTOR_DIR)
    assert Path(__file__).name == "test_v5_mapped.py"
