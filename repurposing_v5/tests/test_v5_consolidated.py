"""Tests of the consolidation of the version 3 treatment records into one table (protocol section 8.1, the curated part of the evidence layer).

The checks read the five sources again by themselves and do not reuse the loaders of the script, so a wrong mapping cannot hide behind its own reader.
Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_consolidated.py
"""
from __future__ import annotations

import ast
import glob
import itertools
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
EVIDENCE = V5 / "evidence"
for _folder in (V5 / "shared", EVIDENCE):
    sys.path.insert(0, str(_folder))

import consolidate_v3_records_v5 as cons  # noqa: E402
import io_v5  # noqa: E402
import paths_v5  # noqa: E402

REPO = paths_v5.REPO
V3, V4 = paths_v5.V3, paths_v5.V4
TABLE = EVIDENCE / "evidence_v3_consolidated_v5.csv.gz"
NOTES = EVIDENCE / "CONSOLIDATION_NOTES_V5.md"
SCRIPT = EVIDENCE / "consolidate_v3_records_v5.py"
EM_DASH = chr(0x2014)
RETIRED = ("23887874", "32040548", "22460903", "28530672", "29066510")

# the five sources, named here again: file, column of the row identifier, of the gene, of the intervention
SOURCES = {
    "truth_set": (V3 / "shared" / "truth_set.csv", "truth_id", "gene", "intervention"),
    "cdg_benchmarks": (V3 / "shared" / "cdg_benchmarks.csv", "benchmark_id", "genes", "intervention"),
    "cdg_candidates_ranked": (V3 / "shared" / "cdg_candidates_ranked.csv", "id", "genes", "drug"),
    "shortlist": (V3 / "validation_package" / "inputs" / "shortlist.csv", "pair_id", "gene", "intervention"),
    "litcheck_v3_pairs": (V3 / "benchmark" / "results" / "litcheck_v3_pairs.csv", "pair_id", "gene", "intervention_name"),
}
LIB = V4 / "shared" / "library_v4"


def read(path) -> pd.DataFrame:
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def rel(path: Path) -> str:
    return path.resolve().relative_to(REPO.resolve()).as_posix()


@pytest.fixture()
def work(tmp_path, monkeypatch):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    return tmp_path / "work"


@pytest.fixture(scope="module")
def table() -> pd.DataFrame:
    assert TABLE.exists(), "run repurposing_v5/evidence/consolidate_v3_records_v5.py first"
    return read(TABLE)


@pytest.fixture(scope="module")
def built() -> pd.DataFrame:
    return cons.build_table()


@pytest.fixture(scope="module")
def sources() -> dict[str, pd.DataFrame]:
    return {key: read(spec[0]) for key, spec in SOURCES.items()}


@pytest.fixture(scope="module")
def universe() -> pd.DataFrame:
    return read(V3 / "shared" / "cdg_gene_universe_v2.csv")


@pytest.fixture(scope="module")
def rescue_map() -> pd.DataFrame:
    return read(V3 / "shared" / "cdg_gene_rescue_map.csv")


@pytest.fixture(scope="module")
def cells(sources) -> dict[str, dict[str, str]]:
    """Every cell of every source row, by row identifier (identifiers are unique across the five sources)."""
    out = {}
    for key, (path, id_col, _g, _i) in SOURCES.items():
        for rec in sources[key].to_dict("records"):
            assert rec[id_col] not in out, rec[id_col]
            out[rec[id_col]] = rec
    return out


# ---------------------------------------------------------------------------------------------
# determinism, completeness
# ---------------------------------------------------------------------------------------------
def test_two_runs_give_the_same_bytes_and_the_committed_file_is_one_of_them(work, built):
    first = io_v5.write_csv(work / "a.csv.gz", built).read_bytes()
    second = io_v5.write_csv(work / "b.csv.gz", cons.build_table()).read_bytes()
    assert first == second, "the same inputs must give the same bytes"
    assert first[4:8] == b"\x00\x00\x00\x00", "a gzip file carries no time stamp"
    assert TABLE.read_bytes() == first, "the committed table is not what the script builds now; run the script again"
    assert TABLE.stat().st_size < io_v5.MAX_COMMITTED_BYTES


def test_the_script_refuses_to_write_outside_the_package_and_the_work_folder(work, tmp_path):
    with pytest.raises(PermissionError):
        cons.main(["--out", str(tmp_path / "elsewhere" / "t.csv.gz")])
    with pytest.raises(PermissionError):
        cons.main(["--out", str(REPO / "repurposing_v4" / "t.csv.gz")])
    assert cons.main(["--out", str(work / "t.csv.gz")]) == 0 and (work / "t.csv.gz").exists()


def test_no_row_is_dropped(table, sources, universe):
    """One table row per gene of every source row: the row count is the sum over the sources, and every (source, row, gene) is there exactly once."""
    genes = set(universe["gene"])
    expected = []
    for key, (path, id_col, gene_col, _item) in SOURCES.items():
        for rid, cell in zip(sources[key][id_col], sources[key][gene_col]):
            tokens = [t.strip() for t in cell.split(";") if t.strip()]
            assert tokens, (key, rid)
            expected += [(rel(path), rid, t if t in genes else "") for t in tokens]
    assert len(table) == len(expected) == 436
    assert sorted(expected) == sorted(zip(table["source_file"], table["source_row_id"], table["gene"]))
    assert table["consolidated_row_id"].is_unique
    per_source = table.groupby("source_file").size().to_dict()
    assert per_source == {rel(SOURCES["truth_set"][0]): 33, rel(SOURCES["cdg_benchmarks"][0]): 11, rel(SOURCES["cdg_candidates_ranked"][0]): 26, rel(SOURCES["shortlist"][0]): 45, rel(SOURCES["litcheck_v3_pairs"][0]): 321}
    # a source row that names several genes gives a row per gene, with the written list kept
    multi = table[table["source_row_id"] == "C15"]
    assert list(multi["gene"]) == ["GFPT1", "DPAGT1", "ALG2", "ALG14", "GMPPB"] and set(multi["gene_as_written"]) == {"GFPT1;DPAGT1;ALG2;ALG14;GMPPB"}
    group = table[table["source_row_id"] == "B10"]
    assert len(group) == 1 and group.iloc[0]["gene"] == "" and group.iloc[0]["gene_as_written"] == "GPI-anchor disorders", "a group of genes is kept as one row and no gene is guessed"


def test_the_columns_are_the_documented_ones_and_no_model_column_is_in_the_table(table):
    assert tuple(table.columns) == cons.COLUMNS
    for name in ("score", "rank", "matched_to", "stratum", "is_hit", "in_S", "in_G", "bulk", "source_method", "numerical_score", "txgnn_support", "network_support"):
        assert name not in table.columns, name
    assert set(table["source_subset"]) == {"", "pair", "calibration_positive", "calibration_negative"}, "hit and control are merged: how a pair was proposed is not carried"


# ---------------------------------------------------------------------------------------------
# nothing invented
# ---------------------------------------------------------------------------------------------
BASIS_RE = re.compile(r"^(?P<field>[a-z_]+)<-(?P<row>[A-Z][0-9]+)\.(?P<col>[a-z_]+): (?P<phrase>.+)$")


def test_every_mapped_value_rests_on_a_phrase_of_its_source_cell(table, cells):
    """`mapping_basis` lists `field<-row.column: phrase` for every mapped value, and each phrase must be in that cell of that source row."""
    checked_fields = set()
    for row in table.itertuples(index=False):
        entries = row.mapping_basis.split(" || ") if row.mapping_basis else []
        for entry in entries:
            m = BASIS_RE.match(entry)
            assert m, f"{row.consolidated_row_id}: unreadable basis {entry!r}"
            assert m["phrase"] in cells[m["row"]][m["col"]], f"{row.consolidated_row_id}: {entry!r} is not in the source cell"
            checked_fields.add(m["field"])
        # a row that carries a design says where it comes from
        if row.design:
            assert any(e.startswith("design<-") for e in entries), row.consolidated_row_id
    assert {"design", "direction", "scope", "form", "negative_evidence_type", "n_treated", "variants_concerned", "kind", "outcome_kind", "combination_components"} <= checked_fields


def test_the_values_that_a_source_writes_are_carried_unchanged(table, cells):
    for row in table.itertuples(index=False):
        src = cells[row.source_row_id]
        key = [k for k, spec in SOURCES.items() if rel(spec[0]) == row.source_file][0]
        _path, _id, gene_col, item_col = SOURCES[key]
        assert row.intervention_as_written == src[item_col]
        assert row.gene_as_written == src[gene_col] and (row.gene == "" or row.gene in src[gene_col].split(";"))
        assert row.from_curated_truth_set == str(key == "truth_set")
        if key == "litcheck_v3_pairs":
            assert row.e_level_source == src["level"] and row.contra_as_written == src["contra"]
            assert row.record_ids == ";".join(x for x in (re.sub(r"^(\d+)\.0$", r"\1", src["best_pmid"]), src["best_nct"]) if x)
            expected_subset = src["kind"] if src["kind"].startswith("calibration") else "pair"
            assert row.source_subset == expected_subset
            assert row.library_basis == "v3_id_link"
        elif key == "shortlist":
            assert row.e_level_source == src["evidence_level"]
            assert row.record_ids == ";".join([x.strip() for x in src["pmids"].split(";") if x.strip()] + [x.strip() for x in src["nct_ids"].split(";") if x.strip()])
            assert row.contra_as_written == ("strong" if "strong:" in src["contra_evidence"] else "weak" if "weak:" in src["contra_evidence"] else "none")
        elif key in ("cdg_benchmarks", "cdg_candidates_ranked"):
            assert row.ledger_indices == (src["source_indices"] if key == "cdg_benchmarks" else src["refs"])
            assert row.e_level_source == "" and row.contra_as_written == ""
        else:
            assert row.e_level_source == "" and row.ledger_indices == ""
            assert row.kind == {"nutrient": "nutrient", "cofactor": "nutrient", "repurposed_drug": "approved drug", "investigational_nutrient": "investigational", "investigational_drug": "investigational"}[src["intervention_class"]] or row.kind == "combination"
        assert row.record_ids == "" or key in ("shortlist", "litcheck_v3_pairs") or row.source_row_id in ("B11", "C12")


def test_a_sample_of_source_rows_equals_the_new_rows_field_by_field(table):
    """The values that the sources state outright, for chosen rows (the first of each family and the ones with a special reading)."""
    def one(row_id, gene=None):
        rows = table[(table["source_row_id"] == row_id) & ((table["gene"] == gene) if gene else True)]
        assert len(rows) == 1, (row_id, gene)
        return rows.iloc[0]

    r = one("Q0043")
    assert (r.gene, r.intervention_as_written, r.library_id, r.e_level_source, r.contra_as_written, r.record_ids, r.n_treated, r.design, r.direction, r.negative_evidence_type, r.e_level_derived) == \
        ("SLC35A2", "galactose", "T4:11906", "E5", "strong", "42927181", "9", "cohort of 5 or more", "benefit", "non-response in some patients", "E5")
    assert r.quote.startswith("Our index patient demonstrated significantly clinical and biochemical improvements")
    r = one("Q0060")
    assert (r.design, r.direction, r.outcome_kind, r.e_level_derived, r.record_ids, r.negative_evidence_type) == ("mechanism only", "not stated", "", "E2", "33897873", "none")
    r = one("P13")
    assert (r.design, r.direction, r.e_level_source, r.e_level_derived, r.record_ids) == ("guideline or consensus", "benefit", "E5", "E5", "32681750;34043239;37181075;40242152;36873091;NCT03404856;NCT05402332")
    r = one("P15")
    assert (r.e_level_source, r.design, r.design_basis, r.e_level_derived, r.regrade_reasons) == ("E5", "review or hypothesis", "override_by_caveat", "E1", "source_level_mismatch;v3_audit_note")
    r = one("P02")
    assert (r.e_level_source, r.design, r.e_level_derived) == ("E3", "mechanism only", "E2")
    r = one("P05")
    assert (r.e_level_source, r.design, r.negative_evidence_type, r.record_marks) == ("E0", "none", "harm", "21290786=checked")
    r = one("T29")
    assert (r.design, r.direction, r.negative_evidence_type, r.e_level_derived, r.from_curated_truth_set) == ("trial without results", "no benefit", "futility in a controlled trial", "E4", "True")
    r = one("T10")
    assert (r.form, r.form_label, r.form_basis, r.design, r.design_basis, r.e_level_derived) == ("recessive", "SLC37A4-CDG(ar)", "named_in_source_row", "cohort of 5 or more", "stated_in_linked_row", "E5")
    r = one("T33")
    assert (r.design, r.design_basis, r.direction, r.negative_evidence_type, r.e_level_derived, r.record_ids, r.needs_regrade, r.regrade_reasons) == ("", "not_stated", "no benefit", "documented mechanistic reason", "", "", "True", "no_design")
    r = one("C03")
    assert (r.variants_concerned, r.form_label, r.design, r.outcome_kind) == ("p.Arg205Gln;p.Arg37His", "DHDDS-CDG(ad)", "patient cells or disease model", "cellular")
    r = one("B11")
    assert (r.record_ids, r.design, r.direction, r.outcome_kind, r.form_label, r.e_level_derived) == ("NCT07572825", "trial without results", "not stated", "none", "DHDDS-CDG(ad)", "E4")
    r = one("C12")
    assert (r.record_ids, r.negative_evidence_type, r.e_level_derived) == ("NCT04925960", "futility in a controlled trial", "E4")
    assert (one("C14", "EXT2").form_label, one("C14", "EXT1").form_label, one("C14", "EXT1").n_treated) == ("EXT2-CDG(ad)", "EXT1-CDG", ""), "193 treated covers both genes, so it is not written per gene"
    assert one("C01", "G6PC3").design == "case report or small series" and one("C01", "SLC37A4").design == "cohort of 5 or more"
    assert one("B06").kind == "combination" and one("B06").combination_components == "EQ4:EQ:metal:manganese;EQ4:EQ:sugar:D-galactose;T4:02088"


def test_quotes_are_short_verbatim_quotes_of_the_graders(table, cells):
    grades = pd.concat([read(p) for p in sorted(glob.glob(str(V3 / "litcheck" / "grading" / "grades_*.csv")))])
    quoted = table[table["quote"] != ""]
    assert len(quoted) == 25 and set(quoted["source_file"]) == {rel(SOURCES["litcheck_v3_pairs"][0])}
    for row in quoted.itertuples(index=False):
        assert len(row.quote.split()) <= 25
        src = cells[row.source_row_id]
        mine = grades[(grades["pair_id"] == row.source_row_id) & (grades["level"] == src["level"]) & (grades["justification"] == src["justification"])]
        assert len(mine) >= 1 and row.quote in set(mine["quote"]), row.source_row_id
    assert (table.loc[table["source_file"] != rel(SOURCES["litcheck_v3_pairs"][0]), "quote"] == "").all(), "the other sources hold no quote"


# ---------------------------------------------------------------------------------------------
# the derived level
# ---------------------------------------------------------------------------------------------
def oracle_level(design: str, direction: str, outcome: str) -> str:
    """The rule of the notes, written again: levels E0 to E3 name their design, E4 is any outcome in patients, E5 is a benefit reported by a guideline, a trial with results or a cohort."""
    if not design:
        return ""
    fixed = {"none": "E0", "review or hypothesis": "E1", "mechanism only": "E2", "patient cells or disease model": "E3", "trial without results": "E4", "case report or small series": "E4"}
    if design in fixed:
        return fixed[design]
    assert design in ("guideline or consensus", "trial with results", "cohort of 5 or more")
    return "E5" if direction == "benefit" and outcome not in ("cellular", "none") else "E4"


def test_every_derived_level_follows_from_design_direction_and_outcome(table):
    for row in table.itertuples(index=False):
        assert row.e_level_derived == oracle_level(row.design, row.direction, row.outcome_kind), row.consolidated_row_id
    for design, direction, outcome in itertools.product(("",) + cons.DESIGNS, cons.DIRECTIONS, ("",) + cons.OUTCOMES):
        assert cons.derive_e_level(design, direction, outcome) == oracle_level(design, direction, outcome), (design, direction, outcome)


def test_the_rule_matches_the_wording_of_the_rubric():
    rubric = (V3 / "litcheck" / "RUBRIC.md").read_text(encoding="utf-8")
    for needle in ("a guideline or consensus recommendation", "an interventional clinical trial with reported results", "(at least 5 patients treated and followed with outcome reporting)", "reporting benefit",
                   "A registered interventional trial in the disorder without reported results also counts as E4", "with any outcome (benefit, no benefit or harm)", "Benefit means that the authors report a clinical or biochemical improvement, even partial",
                   "patient-derived cells or a disease model", "without a disease model of that gene", "a review or hypothesis statement"):
        assert needle in rubric, needle
    anchors = [("guideline or consensus", "benefit", "", "E5"), ("trial with results", "benefit", "clinical", "E5"), ("cohort of 5 or more", "benefit", "biochemical", "E5"), ("cohort of 5 or more", "no benefit", "clinical", "E4"),
               ("trial with results", "harm", "clinical", "E4"), ("guideline or consensus", "mixed", "", "E4"), ("cohort of 5 or more", "not stated", "", "E4"), ("trial without results", "not stated", "none", "E4"),
               ("case report or small series", "harm", "clinical", "E4"), ("patient cells or disease model", "benefit", "cellular", "E3"), ("mechanism only", "not stated", "", "E2"),
               ("review or hypothesis", "not stated", "none", "E1"), ("none", "not stated", "none", "E0"), ("", "benefit", "clinical", "")]
    for design, direction, outcome, level in anchors:
        assert cons.derive_e_level(design, direction, outcome) == level


def test_a_row_with_no_design_has_no_level_and_goes_to_regrade(table):
    none = table[table["design"] == ""]
    assert len(none) == 18 and set(none["design_basis"]) == {"not_stated"}
    assert (none["e_level_derived"] == "").all() and (none["needs_regrade"] == "True").all() and none["regrade_reasons"].str.contains("no_design").all()
    assert set(none["source_row_id"]) == {"T22", "T23", "T24", "T25", "T26", "T27", "T28", "T33", "C15", "C16"}, "symptom rows of the CMS phenotype and the PMM2 knowledge row"
    assert ((table["design"] != "") == (table["design_basis"] != "not_stated")).all()
    assert set(table["design_basis"]) <= set(cons.DESIGN_BASES)


def test_the_sources_own_level_names_the_design_for_the_levels_that_name_one(table):
    for row in table[table["e_level_source"].isin(["E0", "E1", "E2"])].itertuples(index=False):
        assert row.design == {"E0": "none", "E1": "review or hypothesis", "E2": "mechanism only"}[row.e_level_source] and row.design_basis == "source_level_map", row.consolidated_row_id
    for row in table[table["e_level_source"].isin(["E3", "E4", "E5"])].itertuples(index=False):
        assert row.design_basis != "source_level_map", f"{row.consolidated_row_id}: a level that can mean several designs must be curated"
    # the two caps that the sources state themselves
    capped = table[table["design_basis"] == "override_by_caveat"]
    assert set(capped["source_row_id"]) == {"P02", "P15"} and (capped["e_level_derived"] < capped["e_level_source"]).all()


def test_vocabularies(table):
    assert cons.DESIGNS == ("guideline or consensus", "trial with results", "trial without results", "cohort of 5 or more", "case report or small series", "patient cells or disease model", "mechanism only", "review or hypothesis", "none"), \
        "the eight designs of the brief and a ninth, the registered trial without results that the rubric puts at E4"
    assert cons.DIRECTIONS == ("benefit", "no benefit", "harm", "mixed", "not stated") and cons.OUTCOMES == ("clinical", "biochemical", "cellular", "none")
    assert cons.SCOPES == ("cause", "symptom", "general care") and cons.KINDS == ("approved drug", "investigational", "nutrient", "diet", "biologic", "combination")
    assert cons.NEGATIVE_TYPES == ("harm", "futility in a controlled trial", "documented mechanistic reason", "non-response in some patients", "no effect on one organ", "none", "conflicting")
    assert cons.FORMS == ("recessive", "dominant", "somatic", "X-linked", "not_resolved")
    assert set(table["design"]) <= set(cons.DESIGNS) | {""} and set(table["direction"]) <= set(cons.DIRECTIONS) and set(table["outcome_kind"]) <= set(cons.OUTCOMES) | {""}
    assert set(table["scope"]) <= set(cons.SCOPES) | {""} and set(table["kind"]) <= set(cons.KINDS) | {""} and set(table["negative_evidence_type"]) <= set(cons.NEGATIVE_TYPES) and set(table["form"]) <= set(cons.FORMS)
    assert set(table["e_level_derived"]) <= set(cons.E_LEVELS) | {""} and set(table["needs_regrade"]) == {"True", "False"}
    assert all(table["n_treated"].map(lambda x: x == "" or x.isdigit() and int(x) >= 1))
    # a cohort of five or more never states fewer than five treated, and a small series never claims a cohort
    cohort = table[table["design"] == "cohort of 5 or more"]
    assert all(cohort["n_treated"].map(lambda x: x == "" or int(x) >= 5))
    # the direction of a mechanism-only, review or no-evidence row is not a result
    assert set(table.loc[table["design"].isin(["mechanism only", "review or hypothesis", "none"]), "direction"]) == {"not stated"}


# ---------------------------------------------------------------------------------------------
# genes, forms
# ---------------------------------------------------------------------------------------------
def test_the_status_of_the_gene_comes_from_the_gene_table(table, universe):
    status = universe.set_index("gene")
    for row in table.itertuples(index=False):
        if row.gene:
            assert row.cdg_status_of_gene == status.loc[row.gene, "evidence_tier"] and row.cdg_scope_of_gene == status.loc[row.gene, "scope_boundary"]
        else:
            assert row.cdg_status_of_gene == "" and row.cdg_scope_of_gene == ""
    assert set(table.loc[table["gene"] != "", "gene"]) <= set(status.index)


def test_forms_follow_the_rescue_map_and_are_never_guessed(table, rescue_map):
    by_gene = rescue_map.groupby("gene", sort=False)
    labels = {g: list(d["mechanism_label"]) for g, d in by_gene}
    raw = {g: list(d["inheritance"]) for g, d in by_gene}
    assert len(rescue_map) == 209 and len(labels) == 198
    for row in table[table["gene"] != ""].itertuples(index=False):
        listed = [x.split(":")[0] for x in row.forms_of_gene.split(";")]
        assert listed == labels[row.gene], row.consolidated_row_id
        if row.form_basis in ("named_in_source_row", "named_in_linked_source_row"):
            assert row.form_label in labels[row.gene] and len(labels[row.gene]) > 1, row.consolidated_row_id
        elif len(labels[row.gene]) == 1:
            assert row.form_label == labels[row.gene][0] and row.form_basis in ("only_form_in_rescue_map", "not_resolved_in_rescue_map")
        else:
            assert row.form == "not_resolved" and row.form_label == "" and row.form_basis == "several_forms_none_named", row.consolidated_row_id
    # anchors of the classification, read from the raw text of the map
    def klass(gene, label=None):
        i = labels[gene].index(label) if label else 0
        text = raw[gene][i]
        return "X-linked" if text.startswith("X-LINKED") else "dominant" if text.startswith("MONOALLELIC") or text == "ad" else "recessive" if text.startswith("BIALLELIC") or text == "ar" else "not_resolved"
    expected = {"MPI": "recessive", "SLC35A2": "X-linked", "GFUS": "not_resolved", "EXT1": "dominant", "B4GALT1": "recessive", "PIGA": "X-linked", "GALE": "not_resolved", "C1GALT1C1": "not_resolved"}
    for gene, form in expected.items():
        assert cons.inheritance_class(raw[gene][0]) == form, gene
        assert {r.form for r in table[table["gene"] == gene].itertuples()} <= {form} or gene not in set(table["gene"])
    assert cons.inheritance_class("BIALLELIC, autosomal or pseudoautosomal | X-LINKED: hemizygous mutation in males, biallelic mutations in females") == "not_resolved", "two classes in one row are not resolved"
    assert cons.inheritance_class("BIALLELIC, autosomal or pseudoautosomal | Unknown") == "recessive" and cons.inheritance_class("Unknown") == "not_resolved" and cons.inheritance_class("") == "not_resolved"
    assert klass("DHDDS", "DHDDS-CDG(ad)") == "dominant" and klass("DHDDS", "DHDDS-CDG(ar)") == "recessive"
    assert "somatic" not in set(table["form"]), "no form of the rescue map is somatic, and none is guessed"


def test_a_form_is_named_only_where_the_source_says_it_and_only_for_genes_with_several_forms(table):
    named = table[table["form_basis"].isin(["named_in_source_row", "named_in_linked_source_row"])]
    got = {(r.source_row_id, r.gene): (r.form_label, r.form_basis) for r in named.itertuples()}
    assert got == {("T10", "SLC37A4"): ("SLC37A4-CDG(ar)", "named_in_source_row"), ("T12", "DHDDS"): ("DHDDS-CDG(ad)", "named_in_linked_source_row"), ("T20", "NUS1"): ("NUS1-CDG(ad)", "named_in_linked_source_row"),
                   ("T32", "EXT2"): ("EXT2-CDG(ad)", "named_in_linked_source_row"), ("B11", "DHDDS"): ("DHDDS-CDG(ad)", "named_in_source_row"), ("C01", "SLC37A4"): ("SLC37A4-CDG(ar)", "named_in_source_row"),
                   ("C03", "DHDDS"): ("DHDDS-CDG(ad)", "named_in_source_row"), ("C10", "NUS1"): ("NUS1-CDG(ad)", "named_in_source_row"), ("C14", "EXT2"): ("EXT2-CDG(ad)", "named_in_source_row")}
    open_forms = table[table["form_basis"] == "several_forms_none_named"]
    assert set(open_forms["gene"]) <= {"ALG8", "ALG9", "COG4", "DHDDS", "EXT2", "GNE", "NUS1", "POFUT1", "POGLUT1", "SLC37A4", "STT3A"} and len(open_forms) == 5
    assert (open_forms["form_label"] == "").all() and (open_forms["form"] == "not_resolved").all()


# ---------------------------------------------------------------------------------------------
# items
# ---------------------------------------------------------------------------------------------
def test_every_library_id_exists_in_the_libraries(table, cells):
    master = read(LIB / "L_therapeutics_v4.csv")
    drug, nutr = set(read(LIB / "L_drug_approved_v4.csv")["therapeutic_id"]), set(read(LIB / "L_nutr_clean_v4.csv")["therapeutic_id"])
    ids = set(master["therapeutic_id"])
    link = {v: t for t, v in zip(master["therapeutic_id"], master["v3_ids"]) if v}
    names = dict(zip(master["therapeutic_id"], master["name"]))
    assert drug <= ids and nutr <= ids, "the master table holds both scored libraries"
    for row in table.itertuples(index=False):
        if row.library_id:
            assert row.library_id in ids, row.consolidated_row_id
            assert row.library_name == re.sub(r"<[^>]+>", "", names[row.library_id])
            assert row.library_track == ("both" if row.library_id in drug and row.library_id in nutr else "drug" if row.library_id in drug else "nutrient" if row.library_id in nutr else "none")
            assert row.unmapped_id == "" and row.library_basis in ("v3_id_link", "exact_name", "exact_alias")
            if row.library_basis == "v3_id_link":
                assert link[cells[row.source_row_id]["intervention_id"]] == row.library_id
        else:
            assert row.unmapped_id != "" and row.library_track == "" and row.library_name == "", "an item that does not map keeps its own identifier and is never dropped"
            assert row.unmapped_id.startswith(("name:", "combo:")) and row.item_key
    mapped = (table["library_id"] != "").sum()
    assert mapped == 401 and round(100 * mapped / len(table), 2) == 91.97


def test_the_link_is_by_the_v3_id_or_by_an_exact_name_or_an_exact_alias_and_never_fuzzy(table):
    master = read(LIB / "L_therapeutics_v4.csv")
    by_name: dict[str, list[str]] = {}
    for t4, name in zip(master["therapeutic_id"], master["name"]):
        by_name.setdefault(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", name)).strip().casefold(), []).append(t4)
    truth = read(SOURCES["truth_set"][0])
    alias = {r.intervention.casefold(): [a.strip() for a in r.aliases.split(";") if a.strip()] for r in truth.itertuples()}
    for row in table[table["library_basis"].isin(["exact_name", "exact_alias"])].itertuples(index=False):
        candidates = [row.intervention_as_written] + (alias.get(row.intervention_as_written.casefold(), []) if row.library_basis == "exact_alias" else [])
        found = {t for c in candidates for t in by_name.get(c.casefold(), [])}
        assert row.library_id in found and len(by_name[re.sub(r"<[^>]+>", "", row.library_name).casefold()]) == 1, row.consolidated_row_id
    # near misses stay unmapped: no stereo prefix is stripped and no word is matched in part
    for name, near in (("D-glucosamine", "glucosamine"), ("N-acetyl-D-glucosamine", "N-acetylglucosamine"), ("zinc", "zinc atom")):
        assert near.casefold() in by_name and name.casefold() not in by_name
        rows = table[table["intervention_as_written"] == name]
        assert len(rows) >= 1 and (rows["library_id"] == "").all(), name
    assert set(table.loc[table["library_basis"] == "combination", "source_row_id"]) == {"T07", "B06", "B07"}
    # items named like an equivalence group share the key of the group
    members = {t for t in read(LIB / "equivalence_v4.csv").query("group_id == 'EQ4:EQ:metal:manganese'")["therapeutic_id"]}
    manganese = table[(table["intervention_as_written"].isin(["manganese", "manganese atom"]))]
    assert len(manganese) > 5 and set(manganese["item_key"]) == {"EQ4:EQ:metal:manganese"} and set(manganese["equivalence_group"]) == {"EQ4:EQ:metal:manganese"}
    assert set(manganese.loc[manganese["library_id"] != "", "library_id"]) <= members


def test_the_kind_of_an_item_follows_its_source_class_then_the_flags_of_the_library(table):
    assert set(table.loc[table["kind"] == "combination", "source_row_id"]) == {"T07", "B06", "B07"}
    assert set(table.loc[table["kind"] == "investigational", "source_row_id"]) == {"T13", "T21", "B09", "C10", "C11"}
    assert (table.loc[table["source_file"] == rel(SOURCES["litcheck_v3_pairs"][0]), "kind"] == "nutrient").all()
    assert set(table.loc[table["kind"] == "", "source_row_id"]) == {"B10", "B11", "P06", "P07", "P08", "P10", "P11", "P19", "P20", "P21", "P22", "P23", "P24", "P25", "P26", "P27", "P28", "P43"}, "unmapped names with no class of their own"
    assert not table["kind"].isin(["diet", "biologic"]).any(), "no source row names a diet or a biologic as its intervention"


# ---------------------------------------------------------------------------------------------
# identifiers and marks
# ---------------------------------------------------------------------------------------------
def test_the_retired_identifiers_are_the_five_of_the_owner_and_are_flagged():
    assert cons.RETIRED_PMIDS == RETIRED and cons.load_retired() == RETIRED
    checked = {("PMID", "34655400"): "2026-11-30", ("NCT", "NCT02496676"): "2026-11-30"}
    assert cons.mark_records(list(RETIRED) + ["34655400", "NCT02496676", "12345678"], checked, RETIRED) == ";".join([f"{r}=retired_do_not_cite" for r in RETIRED] + ["34655400=checked", "NCT02496676=checked"])
    assert cons.mark_records(["23887874"], {("PMID", "23887874"): "x"}, RETIRED) == "23887874=retired_do_not_cite", "retired wins over checked"
    assert cons.canonical_id("22460903.0") == "22460903" and cons.canonical_id("PMC6898207") == "PMC6898207" and cons.canonical_id(" NCT05549219 ") == "NCT05549219"
    assert cons.retired_in_cells(["see PMID 28530672 and 1234567", "none"], RETIRED) == ["28530672"] and cons.retired_in_cells(["128530672"], RETIRED) == []
    # a synthetic table: a retired identifier in a record list needs regrade, whatever else is true
    synthetic = pd.DataFrame([dict(consolidated_row_id="a", source_file="x.csv", source_row_id="X1", gene="MPI", item_key="T4:1", form_label="MPI-CDG", direction="benefit", e_level_derived="E5", e_level_source="",
                                   design="case report or small series", record_marks="29066510=retired_do_not_cite"),
                              dict(consolidated_row_id="b", source_file="x.csv", source_row_id="X2", gene="MPI", item_key="T4:2", form_label="MPI-CDG", direction="benefit", e_level_derived="E4", e_level_source="",
                                   design="case report or small series", record_marks="")])
    flagged = cons.add_regrade(synthetic, set())
    assert list(flagged["needs_regrade"]) == ["True", "False"] and list(flagged["regrade_reasons"]) == ["retired_record", ""]


def test_no_retired_identifier_is_in_the_table_unflagged_and_checked_ones_are_marked(table):
    checked = read(V4 / "methods" / "curation_v4" / "checked_sources_v4.csv")
    checked_ids = set(zip(checked["id_type"], checked["id"]))
    for row in table.itertuples(index=False):
        ids = [x for x in row.record_ids.split(";") if x]
        marks = dict(m.split("=") for m in row.record_marks.split(";") if m)
        for identifier in ids:
            if identifier in RETIRED:
                assert marks.get(identifier) == "retired_do_not_cite" and row.needs_regrade == "True" and "retired_record" in row.regrade_reasons
            kind = "NCT" if identifier.startswith("NCT") else "PMID" if identifier.isdigit() else "OTHER"
            if (kind, identifier) in checked_ids:
                assert marks.get(identifier) == "checked", (row.consolidated_row_id, identifier)
        assert set(marks) <= set(ids) | set(RETIRED)
        assert not any(RETIRED_ID in row.mapping_basis for RETIRED_ID in RETIRED)
    for row_id, ids in (("P04", "21290786"), ("P05", "21290786"), ("P45", "21290786")):
        assert table[table["source_row_id"] == row_id].iloc[0].record_marks == f"{ids}=checked"
    assert (table["record_marks"] != "").sum() == 3
    # the sources themselves hold none of the five, so no row is retired
    for key, (path, *_rest) in SOURCES.items():
        text = path.read_text(encoding="utf-8")
        assert not any(re.search(rf"(?<!\d){r}(?!\d)", text) for r in RETIRED), key
    assert not table["regrade_reasons"].str.contains("retired_record").any()


def test_a_number_that_an_export_turned_into_a_decimal_is_restored_and_the_count_is_known(table, sources):
    lc = sources["litcheck_v3_pairs"]
    dotted = lc["best_pmid"].str.fullmatch(r"\d+\.0")
    assert dotted.sum() == 17 and not table["record_ids"].str.contains(r"\.0(?:;|$)").any()
    assert (lc["best_pmid"].str.startswith("PMC")).sum() == 1 and "PMC6898207" in set(table["record_ids"])


# ---------------------------------------------------------------------------------------------
# curated rows, conflicts, regrade
# ---------------------------------------------------------------------------------------------
def test_the_33_curated_rows_are_flagged_and_so_are_the_rows_that_describe_the_same_pairs(table, sources):
    truth = sources["truth_set"]
    flagged = table[table["from_curated_truth_set"] == "True"]
    assert len(flagged) == 33 and list(flagged["source_row_id"]) == list(truth["truth_id"]) and (flagged["matches_curated_truth_pair"] == "True").all()
    parents = set(zip(truth["source_table_id"], truth["gene"]))
    for row in table.itertuples(index=False):
        if (row.source_row_id, row.gene) in parents:
            assert row.matches_curated_truth_pair == "True", row.consolidated_row_id
    other = table[(table["from_curated_truth_set"] == "False") & (table["matches_curated_truth_pair"] == "True")]
    assert len(other) == 48 and len(table[table["matches_curated_truth_pair"] == "True"]) == 81
    assert {"P13", "P36", "Q0043", "Q0273", "B01", "C15"} <= set(other["source_row_id"]), "rows of the same gene and item as a curated treatment are flagged too, so that they can be left out of a test"
    assert not set(other["source_row_id"]) & {"P15", "P14", "P02", "B10", "B11"}, "other items of the same gene are not flagged"
    comb = table[table["source_row_id"].isin(["P35", "Q0253", "Q0306"])]
    assert (comb["matches_curated_truth_pair"] == "True").all(), "the components of the curated combination for TMEM165"


def expected_conflicts(table: pd.DataFrame) -> dict[str, set[str]]:
    """Two rows of different sources, the same gene and item (and a compatible form), whose stated directions differ or whose derived levels are two or more apart."""
    out: dict[str, set[str]] = {}
    rows = table.to_dict("records")
    for a, b in itertools.combinations(rows, 2):
        if not a["gene"] or a["gene"] != b["gene"] or a["item_key"] != b["item_key"] or a["source_file"] == b["source_file"]:
            continue
        if a["form_label"] and b["form_label"] and a["form_label"] != b["form_label"]:
            continue
        direction = a["direction"] != "not stated" and b["direction"] != "not stated" and a["direction"] != b["direction"]
        level = a["e_level_derived"] != "" and b["e_level_derived"] != "" and abs(int(a["e_level_derived"][1]) - int(b["e_level_derived"][1])) >= 2
        if direction or level:
            out.setdefault(a["consolidated_row_id"], set()).add(b["consolidated_row_id"])
            out.setdefault(b["consolidated_row_id"], set()).add(a["consolidated_row_id"])
    return out


def test_conflicts_are_found_by_the_stated_criteria_and_are_symmetric(table):
    expected = expected_conflicts(table)
    got = {r.consolidated_row_id: set(r.conflict_partners.split(";")) for r in table.itertuples(index=False) if r.conflict_partners}
    assert got == expected and len(got) == 4
    for a, partners in got.items():
        assert all(a in got[b] for b in partners)
    assert set(got) == {"truth_set:T19:PIGA", "cdg_candidates_ranked:C09:PIGA", "truth_set:T30:PMM2", "cdg_candidates_ranked:C13:PMM2"}
    for row in table[table["conflict_partners"] != ""].itertuples(index=False):
        assert "direction_conflict" in row.regrade_reasons and row.needs_regrade == "True"
    assert not table["regrade_reasons"].str.contains("e_level_conflict").any(), "no pair of sources is two or more levels apart"


def test_the_regrade_flag_has_exactly_the_stated_reasons(table, sources):
    audit = set(read(V3 / "atlas" / "inputs" / "sources" / "pair_notes.csv")["pair"])
    assert audit == {"P34", "P36", "P38", "P44", "P15"}
    conflicts = expected_conflicts(table)
    for row in table.itertuples(index=False):
        reasons = set()
        if row.consolidated_row_id in conflicts:
            reasons.add("direction_conflict")
        if "retired_do_not_cite" in row.record_marks:
            reasons.add("retired_record")
        if not row.design:
            reasons.add("no_design")
        if row.e_level_source and row.e_level_derived and abs(int(row.e_level_source[1]) - int(row.e_level_derived[1])) >= 2:
            reasons.add("source_level_mismatch")
        if row.source_file == rel(SOURCES["shortlist"][0]) and row.source_row_id in audit:
            reasons.add("v3_audit_note")
        assert set(filter(None, row.regrade_reasons.split(";"))) == reasons, row.consolidated_row_id
        assert row.needs_regrade == str(bool(reasons))
        assert row.regrade_reasons == ";".join(sorted(reasons, key=cons.REGRADE_REASONS.index))
    assert set(cons.REGRADE_REASONS) >= {"direction_conflict", "e_level_conflict", "retired_record", "no_design"}


def test_the_negative_evidence_follows_the_protocol_and_conflicting_is_its_own_state(table):
    typed = table[table["negative_evidence_type"] != "none"]
    assert set(typed["negative_evidence_type"]) == {"futility in a controlled trial", "non-response in some patients", "no effect on one organ", "conflicting", "harm", "documented mechanistic reason"}
    assert set(table.loc[table["negative_evidence_type"] == "conflicting", "direction"]) == {"mixed"}
    assert set(table.loc[table["direction"] == "mixed", "negative_evidence_type"]) == {"conflicting"}
    assert set(table.loc[table["negative_evidence_type"] == "futility in a controlled trial", "direction"]) == {"no benefit"}
    # a weak grade of a source (general concerns) is not typed: only a finding about the disorder is
    weak = table[table["contra_as_written"] == "weak"]
    assert set(weak["source_row_id"]) >= {"Q0080", "Q0193", "Q0253", "P12", "P34", "P35"} and set(weak.loc[weak["source_row_id"].isin(["Q0193", "Q0253", "P12", "P34", "P35"]), "negative_evidence_type"]) == {"none"}


# ---------------------------------------------------------------------------------------------
# independence from the models, and the style of the files
# ---------------------------------------------------------------------------------------------
def test_only_the_named_columns_are_read_and_no_model_column_is_among_them():
    banned = {
        "cdg_candidates_ranked": {"research_priority_order", "numerical_score", "txgnn_support", "txgnn_interpretation", "network_support", "network_interpretation", "direction_gate", "breadth", "molecular_direction_evidence", "next"},
        "shortlist": {"tier", "tier_label", "source_method", "source_note", "next_experiment", "novelty_verdict"},
        "litcheck_v3_pairs": {"rank", "score", "matched_to", "stratum", "stratum_of_matched_hit", "match", "prominence_decile", "prominence_decile_of_matched_hit", "control_type", "set", "sets", "is_hit", "in_S", "in_G", "bulk", "level_n"},
    }
    for key, names in banned.items():
        assert not set(cons.READ_COLUMNS[key]) & names, key
    assert cons.READ_COLUMNS["truth_set"] is None and cons.READ_COLUMNS["cdg_benchmarks"] is None
    assert {k: rel(v["path"]) for k, v in cons.SOURCES.items()} == {k: rel(spec[0]) for k, spec in SOURCES.items()}
    side = {rel(p) for p in (cons.RESCUE_MAP, cons.UNIVERSE, cons.LIB_MASTER, cons.LIB_DRUG, cons.LIB_NUTR, cons.LIB_EQUIV, cons.CHECKED, cons.RULES_V4, cons.PAIR_NOTES)}
    assert side == {"repurposing_v3/shared/cdg_gene_rescue_map.csv", "repurposing_v3/shared/cdg_gene_universe_v2.csv", "repurposing_v4/shared/library_v4/L_therapeutics_v4.csv", "repurposing_v4/shared/library_v4/L_drug_approved_v4.csv",
                    "repurposing_v4/shared/library_v4/L_nutr_clean_v4.csv", "repurposing_v4/shared/library_v4/equivalence_v4.csv", "repurposing_v4/methods/curation_v4/checked_sources_v4.csv",
                    "repurposing_v4/methods/curation_v4/biochemical_rules_v4.py", "repurposing_v3/atlas/inputs/sources/pair_notes.csv"}
    assert rel(Path(cons.GRADES_GLOB)) == "repurposing_v3/litcheck/grading/grades_*.csv"


def test_the_script_names_no_harvest_model_or_label_block_input():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    docstrings = {id(n.body[0].value) for n in ast.walk(tree) if isinstance(n, (ast.Module, ast.FunctionDef, ast.ClassDef)) and n.body and isinstance(n.body[0], ast.Expr) and isinstance(n.body[0].value, ast.Constant)}
    strings = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in docstrings]
    forbidden = ("harvest", "sealed", "scores_long", "truth_v5", "truth_v4", "block_d", "predictions", "cdg198_hits", "stack_v5", "methods_v5", "atlas_v5", "safety_v5", "benchmark_v2", "/users/", "tmp.")
    for text in strings:
        assert not any(f in text.lower() for f in forbidden), text[:80]
    imports = {a.name.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names} | {n.module.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.ImportFrom) and n.module}
    assert imports <= {"argparse", "ast", "glob", "re", "sys", "dataclasses", "pathlib", "pandas", "io_v5", "paths_v5", "__future__"}, imports
    assert SCRIPT.name.endswith("_v5.py") and Path(__file__).name == "test_v5_consolidated.py"


def test_no_file_of_this_step_holds_an_em_dash(table):
    for path in (SCRIPT, Path(__file__), NOTES):
        assert path.exists(), path
        assert EM_DASH not in path.read_text(encoding="utf-8"), path.name
    for column in table.columns:
        assert not table[column].str.contains(EM_DASH).any(), column


def test_the_notes_follow_the_house_style():
    text = NOTES.read_text(encoding="utf-8")
    assert "This work is for non-commercial research use only." in text
    in_code = False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code or not line.strip() or line.lstrip().startswith(("|", "#")):
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        assert not re.search(r"[a-z)%0-9][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"
    for needle in ("truth_set.csv", "cdg_benchmarks.csv", "cdg_candidates_ranked.csv", "shortlist.csv", "litcheck_v3_pairs.csv", "DESCRIPTION", "from_curated_truth_set=True", "trial without results", "e_level_derived", "needs_regrade",
                   "checked_sources_v4.csv", "retired_do_not_cite", "pair_notes.csv", "grades_", "equivalence group", "never a recommendation"):
        assert needle in text, needle


# ---------------------------------------------------------------------------------------------
# the counts of the notes
# ---------------------------------------------------------------------------------------------
def count_lines(t: pd.DataFrame, sources: dict[str, pd.DataFrame]) -> list[str]:
    """Every count that the notes quote, as the text that the notes carry; the notes are written from these lines."""
    out = []
    files = {k: Path(spec[0]).name for k, spec in SOURCES.items()}
    out.append(f"The table has {len(t)} rows.")
    for key, spec in SOURCES.items():
        out.append(f"| `{files[key]}` | {len(sources[key])} | {int((t['source_file'] == rel(spec[0])).sum())} |")
    out.append(f"| Total | {sum(len(s) for s in sources.values())} | {len(t)} |")
    cand = sources["cdg_candidates_ranked"]
    several = int(cand["genes"].str.contains(";").sum())
    out.append(f"The {len(cand)} rows of `cdg_candidates_ranked.csv` give {int((t['source_file'] == rel(SOURCES['cdg_candidates_ranked'][0])).sum())} rows because {several} of them name several genes.")
    lc = t[t["source_file"] == rel(SOURCES["litcheck_v3_pairs"][0])]
    out.append(f"The {len(lc)} rows of `litcheck_v3_pairs.csv` are {int((lc['source_subset'] == 'pair').sum())} ordinary pairs, {int((lc['source_subset'] == 'calibration_positive').sum())} calibration positives and {int((lc['source_subset'] == 'calibration_negative').sum())} calibration negatives.")
    out.append(f"{int((t['from_curated_truth_set'] == 'True').sum())} rows are flagged `from_curated_truth_set=True` and {int((t['matches_curated_truth_pair'] == 'True').sum())} rows are flagged `matches_curated_truth_pair`.")
    genes, forms = t.loc[t["gene"] != "", "gene"].nunique(), t.loc[t["form_label"] != "", "form_label"].nunique()
    out.append(f"The table covers {genes} of the 198 genes and {forms} of the 209 forms of the rescue map.")
    out.append(f"{int((t['gene'] == '').sum())} row names a group of genes and no single gene (`B10`).")
    rescue = read(V3 / "shared" / "cdg_gene_rescue_map.csv")
    classes = rescue["inheritance"].map(cons.inheritance_class).value_counts()
    out.append(f"The {len(rescue)} forms of the rescue map are {classes['recessive']} recessive, {classes['dominant']} dominant, {classes['X-linked']} X-linked and {classes['not_resolved']} not resolved, and {int((rescue.groupby('gene').size() > 1).sum())} genes have two forms.")
    for label, column in (("form", "form"), ("form basis", "form_basis"), ("library basis", "library_basis"), ("library track", "library_track"), ("design", "design"), ("design basis", "design_basis"), ("direction", "direction"),
                          ("kind of outcome", "outcome_kind"), ("scope", "scope"), ("kind", "kind"), ("negative evidence", "negative_evidence_type"), ("derived level", "e_level_derived"), ("source level", "e_level_source")):
        for value, n in t[column].replace("", "(empty)").value_counts().sort_index().items():
            out.append(f"| {label} | {value} | {n} |")
    mapped = int((t["library_id"] != "").sum())
    out.append(f"{mapped} of {len(t)} rows ({100 * mapped / len(t):.2f} percent) carry a version 4 identifier.")
    out.append(f"The rows carry {t.loc[t['library_id'] != '', 'library_id'].nunique()} distinct version 4 identifiers and {t.loc[t['equivalence_group'] != '', 'equivalence_group'].nunique()} equivalence groups.")
    out.append(f"{int((t['library_id'] == '').sum())} rows have no version 4 identifier and keep their own identifier in `unmapped_id`; {int(((t['library_id'] == '') & (t['equivalence_group'] != '')).sum())} of them name an equivalence group.")
    out.append(f"{int((t['needs_regrade'] == 'True').sum())} rows need regrade.")
    for reason in cons.REGRADE_REASONS:
        out.append(f"| regrade reason | {reason} | {int(t['regrade_reasons'].str.split(';').map(lambda x, r=reason: r in x).sum())} |")
    out.append(f"{int((t['conflict_partners'] != '').sum())} rows are in a conflict between two sources, in {int((t['conflict_partners'] != '').sum()) // 2} pairs.")
    out.append(f"{int((t['record_ids'] != '').sum())} rows carry a record identifier.")
    out.append(f"{int((t['record_marks'].str.contains('=checked')).sum())} rows carry the mark `checked` and {int((t['record_marks'].str.contains('retired_do_not_cite')).sum())} rows carry the mark `retired_do_not_cite`.")
    out.append(f"{int(sources['litcheck_v3_pairs']['best_pmid'].str.fullmatch(r'[0-9]+[.]0').sum())} identifiers of `litcheck_v3_pairs.csv` had a trailing `.0`, which was removed.")
    out.append(f"{int((t['quote'] != '').sum())} rows carry a quote.")
    return out


def test_the_notes_quote_the_counts_of_the_table(table, sources):
    notes = NOTES.read_text(encoding="utf-8")
    for line in count_lines(table, sources):
        assert line in notes, f"the notes do not quote: {line}"
    conflict_ids = sorted(table.loc[table["conflict_partners"] != "", "consolidated_row_id"])
    assert all(x in notes for x in conflict_ids)
    for row_id in sorted(table.loc[table["design"] == "", "source_row_id"].unique()):
        assert row_id in notes, row_id
    for gene in ("PMM2", "PIGA"):
        assert gene in notes
