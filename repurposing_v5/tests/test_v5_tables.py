"""The public tables of version 5: the contract of the spec, determinism, the known answers, the safety grades and the loader of the graded harvest.

The committed tables are checked against `TABLES_SPEC_V5.md` and against the explorer; the known answers are those of the brief of the builder (curated treatments in group 1 or 2,
no tried-or-avoid pair in a main list, no by-product, waste or non-absorbed item, no evidence across forms); small synthetic tables test every choice of the builder where the real data
do not reach it.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import re
import subprocess
import sys
from collections import Counter
from dataclasses import replace
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
ATLAS = V5 / "atlas_v5"
sys.path.insert(0, str(ATLAS))
sys.path.insert(0, str(V5 / "shared"))
import build_atlas_v5 as B  # noqa: E402  (it puts the other folders of the package on the path)
import consolidate_v3_records_v5 as C  # noqa: E402
import grade_v5  # noqa: E402
import groups_v5 as G  # noqa: E402
import io_v5  # noqa: E402
import ordering_v5 as O  # noqa: E402
import render_explorer_v5 as R  # noqa: E402
import rules_v5 as curated  # noqa: E402

SPEC = ATLAS / "TABLES_SPEC_V5.md"
TRUTH = REPO / "repurposing_v3" / "shared" / "truth_set.csv"
ADDITIONS = V5 / "evidence" / "curated_additions_v5.csv"
N_CONSOLIDATED, N_ADDITIONS = 436, 12      # the eight rows of the brief of 30 Nov 2026 and the four rows of the second reading of 1 Dec 2026
EM_DASH = chr(0x2014)
TABLE_KEYS = {"lists": B.LISTS_FILE, "avoid": B.AVOID_FILE, "genes": B.GENES_FILE, "scorecard": B.SCORECARD_OUT, "sources": B.SOURCES_FILE}
SPEC_HEADINGS = {"lists": B.LISTS_FILE, "avoid": B.AVOID_FILE, "genes": B.GENES_FILE, "scorecard": B.SCORECARD_OUT, "sources": "cdg_v5_evidence_sources.csv"}


def read_table(name: str) -> pd.DataFrame:
    return pd.read_csv(ATLAS / name, dtype=str, keep_default_na=False)


@pytest.fixture(scope="module")
def tables() -> dict[str, pd.DataFrame]:
    return {key: read_table(name) for key, name in TABLE_KEYS.items()}


@pytest.fixture(scope="module")
def facts() -> dict:
    return json.loads((ATLAS / B.FACTS_FILE).read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def ctx() -> B.Context:
    return B.load_context()


@pytest.fixture(scope="module")
def built(ctx) -> tuple[B.Result, pd.DataFrame]:
    evidence, used = B.load_evidence(B.CONSOLIDATED, B.GRADED)
    return B.build_tables(ctx, evidence, used), evidence


def spec_rows() -> dict[str, list[tuple[list[str], str]]]:
    """For each table of the spec: its rows as (the columns named in the first cell, the meaning cell)."""
    out: dict[str, list] = {}
    current = None
    for line in SPEC.read_text(encoding="utf-8").splitlines():
        heading = re.match(r"^## `([^`]+)`", line)
        if heading:
            current = heading.group(1)
            out[current] = []
        elif line.startswith("## "):
            current = None
        elif current and line.startswith("| `"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            out[current].append((re.findall(r"`([^`]+)`", cells[0]), cells[1]))
    return out


def spec_columns(key: str) -> list[str]:
    return [c for columns, _ in spec_rows()[SPEC_HEADINGS[key]] for c in columns]


def spec_words(key: str, column: str) -> list[str]:
    """The words that the spec gives for a column: the quoted words of its meaning cell."""
    for columns, meaning in spec_rows()[SPEC_HEADINGS[key]]:
        if column in columns:
            return re.findall(r"`([^`]+)`", meaning)
    raise AssertionError(f"{column} is not in the spec of {key}")


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------------------------------------------- the contract
def test_the_columns_of_every_table_are_those_of_the_spec_in_its_order(tables):
    for key in TABLE_KEYS:
        assert list(tables[key].columns) == spec_columns(key), key
    assert B.LISTS_COLUMNS == spec_columns("lists") and B.AVOID_COLUMNS == spec_columns("avoid") and B.GENES_COLUMNS == spec_columns("genes")
    assert B.SCORECARD_COLUMNS == spec_columns("scorecard") and B.SOURCES_COLUMNS == spec_columns("sources")


def test_the_columns_and_words_are_those_of_the_explorer():
    for key, name in TABLE_KEYS.items():
        assert spec_columns(key) == R.COLUMNS[key] and R.FILES[key] == name, "the explorer loads the files under the names of this builder"
    assert B.HYPOTHESIS == R.HYPOTHESIS and B.NON_COMMERCIAL == R.NON_COMMERCIAL and B.MAX_QUOTE_WORDS == R.MAX_QUOTE_WORDS and B.TABLE_FILES == tuple(TABLE_KEYS.values())
    assert tuple(B.INHERITANCE_WORDS.values()) == R.ENUMS["lists"]["inheritance"]
    assert (B.APPROVAL_PHASE4, B.APPROVAL_UNCONFIRMED, B.APPROVAL_SUPPLEMENT, B.APPROVAL_INVESTIGATIONAL, B.APPROVAL_NOT_MEDICINE) == R.ENUMS["lists"]["approval_status"]
    assert set(B.KIND_WORDS) == set(R.ENUMS["lists"]["intervention_kind"]) and set(B.REASON_PRECEDENCE) <= set(R.ENUMS["avoid"]["reason_type"])
    assert (B.BASIS_GRADED, B.BASIS_CURATED, B.BASIS_UNCONFIRMED, B.BASIS_BOTH) == R.ENUMS["lists"]["evidence_basis"]
    assert set(B.CHECK_WORDS) == set(R.ENUMS["sources"]["check_result"])


def test_every_enumerated_value_is_one_of_the_words_of_the_spec(tables):
    lists, avoid, scorecard, sources = tables["lists"], tables["avoid"], tables["scorecard"], tables["sources"]
    for column in ("inheritance", "intervention_kind", "approval_status", "study_design", "direction", "outcome_kind", "scope", "evidence_basis", "rule_family", "rule_tested", "safety_grade"):
        used = set(lists[column]) - {""}
        assert used <= set(spec_words("lists", column)), (column, sorted(used - set(spec_words("lists", column))))
    assert spec_words("lists", "evidence_level") == ["E0", "E5"] and set(lists["evidence_level"]) - {""} <= {f"E{n}" for n in range(6)}
    assert set(lists["group"]) <= {"1", "2", "3", "4"} and set(lists["conflicting_evidence"]) <= {"True", "False"}
    assert set(avoid["reason_type"]) <= set(spec_words("avoid", "reason_type"))
    assert set(sources["record_type"]) <= set(spec_words("sources", "record_type"))
    assert set(sources["check_result"]) <= set(spec_words("sources", "check_result")) and B.CHECK_NOT_YET in spec_words("sources", "check_result"), "the fifth word of the spec: a record that no script checked"
    assert set(scorecard["block_role"]) <= set(spec_words("scorecard", "block_role")) and set(scorecard["power_class"]) - {""} <= set(spec_words("scorecard", "power_class"))
    for column in ("evidence_level", "study_design", "direction", "outcome_kind", "scope", "evidence_basis"):
        assert (lists[lists["group"].isin(["1", "2", "4"])][column] != "").all(), f"a row of group 1, 2 or 4 says what its evidence is: {column}"
    assert (lists[lists["group"] == "3"]["evidence_level"] == "").all()


def test_every_row_says_it_is_a_hypothesis_and_carries_the_approval_status_and_the_cdg_status(tables):
    lists = tables["lists"]
    assert (lists["hypothesis_statement"] == "A hypothesis for laboratory testing, not a recommendation.").all()
    assert (lists["approval_status"] != "").all() and (lists["cdg_status_of_gene"] != "").all() and set(lists["cdg_status_of_gene"]) <= {"established", "candidate"}
    assert (lists["group_label"] != "").all() and len(lists) == len(lists.drop_duplicates(["gene", "disease_form", "intervention"])), "one row per gene, form and intervention"
    assert lists.groupby("group")["group_label"].nunique().max() == 1


def test_no_text_of_any_table_holds_an_em_dash_or_stray_blanks_and_every_file_is_small(tables, facts):
    for key, frame in tables.items():
        for column in frame.columns:
            assert not frame[column].str.contains(EM_DASH).any(), (key, column)
            assert (frame[column] == frame[column].str.strip()).all() and not frame[column].str.contains("\n").any(), (key, column)
    assert EM_DASH not in json.dumps(facts, ensure_ascii=False) and EM_DASH not in (ATLAS / B.NOTES_FILE).read_text(encoding="utf-8")
    for name in (*TABLE_KEYS.values(), B.FACTS_FILE, B.NOTES_FILE):
        data = (ATLAS / name).read_bytes()
        assert b"\r" not in data and not data.startswith(b"\xef\xbb\xbf") and len(data) < io_v5.MAX_COMMITTED_BYTES, name


def test_the_sources_table_is_named_as_in_the_spec_and_the_explorer():
    assert (ATLAS / "cdg_v5_evidence_sources.csv").exists() and not (ATLAS / "cdg_v5_evidence_sources_v5.csv").exists()
    assert B.SOURCES_FILE == R.FILES["sources"] == SPEC_HEADINGS["sources"]


def test_the_explorer_accepts_the_committed_tables_as_they_are_and_renders_them(tables, tmp_path):
    """The explorer renderer checks every column, word, rank, count and cited record; it needs no mapping of any word, and it accepts a scorecard that has its header and no row."""
    loaded = R.load_tables(ATLAS)
    assert {key: len(t.rows) for key, t in loaded.tables.items()} == {key: len(tables[key]) for key in TABLE_KEYS}
    assert not loaded.fixture
    assert set(R.ENUMS["sources"]["check_result"]) == {"checked", "title mismatch", "not found", "retracted", "not yet checked"}
    out = tmp_path / "page"
    assert R.main(["--tables", str(ATLAS), "--out", str(out)]) == 0
    data = json.loads(re.search(r'<script id="v5data" type="application/json">(.*?)</script>', (out / R.OUTPUT_NAME).read_text(encoding="utf-8"), re.S).group(1))
    assert data["meta"]["fixture"] is False and len(data["rows"]) == len(tables["lists"]) and len(data["sources"]) == len(tables["sources"])
    assert len(data["scorecard"]) == len(tables["scorecard"])


def test_the_scorecard_has_its_header_and_no_row_until_the_scorer_has_run_and_the_scorer_output_after(tables):
    card = tables["scorecard"]
    if B.SCORECARD_FILE.exists():
        assert card.equals(B.load_scorecard().astype(str).reset_index(drop=True)), "after the one-shot run the scorecard is its output"
        return
    assert len(card) == 0 and list(card.columns) == B.SCORECARD_COLUMNS
    assert (ATLAS / B.SCORECARD_OUT).read_bytes() == (",".join(B.SCORECARD_COLUMNS) + "\n").encode("utf-8"), "the header and nothing else"
    assert "no row" in SPEC.read_text(encoding="utf-8") and B.block_d_state(card) == B.NOT_SCORED_YET


# ---------------------------------------------------------------------------------------------------------------------------------- units, groups and order
def test_the_units_are_the_209_forms_of_the_198_genes_with_the_inheritance_and_the_status_of_the_catalog(ctx, tables):
    units = ctx.units
    assert len(units) == 209 and len({u.gene for u in units}) == 198 and len({u.form for u in units}) == 209
    assert Counter(u.cls for u in units) == {"recessive": 133, "dominant": 13, "X-linked": 9, "not_resolved": 54}, "the counts of the consolidation notes"
    genes = tables["genes"]
    assert len(genes) == 198 and genes["gene"].is_unique and list(genes["gene"]) == sorted(genes["gene"])
    assert dict(Counter(genes["cdg_status_of_gene"])) == {"established": 118, "candidate": 80}
    assert sum(len(f.split(";")) for f in genes["disease_forms"]) == 209


def test_every_form_in_a_table_is_a_form_of_the_catalog_and_the_inheritance_follows_it(ctx, tables):
    by_form = {(u.gene, u.form): u for u in ctx.units}
    for frame in (tables["lists"], tables["avoid"]):
        for gene, form in zip(frame["gene"], frame["disease_form"]):
            assert (gene, form) in by_form, (gene, form)
    for r in tables["lists"].to_dict("records"):
        unit = by_form[(r["gene"], r["disease_form"])]
        assert r["inheritance"] == unit.inheritance and r["cdg_status_of_gene"] == unit.status


def test_the_ranks_run_from_one_and_the_order_is_that_of_the_ordering_module(tables):
    lists = tables["lists"]
    for (gene, form), part in lists.groupby(["gene", "disease_form"]):
        keyed = [{"group": int(r["group"]), "evidence_level": int(r["evidence_level"][1:] or 0), "design": r["study_design"] if r["group"] != "3" else "none", "k1_score": float(r["k1_score"] or 0),
                  "name": r["intervention"], "safety_grade": r["safety_grade"], "boxed_warning": False, "organ_match": False, "rank": r["rank_in_group"]} for r in part.to_dict("records")]
        assert [k["rank"] for k in O.order_list(keyed)] == [k["rank"] for k in keyed], (gene, form)
        for group, sub in part.groupby("group"):
            assert sorted(sub["rank_in_group"].astype(int)) == list(range(1, len(sub) + 1)), (gene, form, group)


def test_a_predicted_row_never_sits_above_an_evidence_row_and_the_symptom_block_is_apart(tables):
    lists = tables["lists"]
    for _, part in lists.groupby(["gene", "disease_form"]):
        assert list(part["group"]) == sorted(part["group"]), "groups 1, 2 and 3 in order, and the symptom block last"
    assert (lists[lists["group"] == "4"]["scope"] == B.SYMPTOM).all() and not (lists[lists["group"].isin(["1", "2", "3"])]["scope"] == B.SYMPTOM).any()
    assert (lists[lists["group"].isin(["1", "2"])]["scope"] == B.CAUSE).all()


def test_group_3_rows_carry_their_rule_its_record_the_score_and_the_donor_note(tables, ctx):
    group3 = tables["lists"][tables["lists"]["group"] == "3"]
    assert len(group3) > 0
    for r in group3.to_dict("records"):
        assert r["rule"] and r["rule_family"] in ("supply", "reduce", "direct", "indirect", "donor loading") and r["k1_score"] != ""
        if r["rule_family"] == "donor loading":
            assert r["donor_loading_note"] == B.DONOR_NOTE and r["rule_track_record"] == "" and r["rule_tested"] == "untested" and r["rule"] == B.DONOR_RULE_NAME
        else:
            assert r["rule_tested"] == "tested", "a lead above the bar comes from a tested rule"
            assert "not the chance that this lead works in CDG" in r["rule_track_record"] and r["donor_loading_note"] == ""
            assert ctx.rule_table.family(r["rule"]) == r["rule_family"]
        assert "Predictions are made for the gene as a whole" in r["caveats"]


def test_groups_1_2_and_4_and_the_evidence_avoid_pairs_are_those_of_the_pure_function_of_the_groups_module(built, ctx):
    result, evidence = built
    rows, _ = B.prepare_rows(evidence, ctx.units, ctx.catalog)
    out = G.assign(rows)
    expected = {1: out["group1"], 2: out["group2"], 4: out["block4"]}
    for group, entries in expected.items():
        assert {(p["gene"], p["form"], p["key"]) for p in result.pairs if p["group"] == group} == {(e["gene"], e["form"], e["intervention_key"]) for e in entries}, group
        table = result.lists[result.lists["group"] == str(group)]
        assert len(table) == len(entries)
        for e in entries:
            row = table[(table["gene"] == e["gene"]) & (table["disease_form"] == e["form"])]
            assert f"E{e['e_level']}" in set(row["evidence_level"]) and e["design"] in set(row["study_design"])
            assert set(B.split_cell(e["record_ids"])) <= {t for cell in row["evidence_records"] for t in B.split_cell(cell)}
    keys = {(a["gene"], a["form"], a["intervention_key"]) for a in out["avoid"]}
    in_table = {(g, f, ctx.catalog.key_of(i)) for g, f, i in zip(result.avoid["gene"], result.avoid["disease_form"], result.avoid["library_id"])}
    assert len(out["avoid"]) > 0 and all(any(k[:2] == t[:2] and (k[2] == t[2] or k[2].startswith(("name:", "combo:", "EQ4:"))) for t in in_table) for k in keys)


def test_the_donor_loading_rows_of_the_predictions_are_the_shown_pairs_of_the_donor_module(ctx):
    predicted = ctx.predictions[ctx.predictions["donor_loading"] == "True"]
    donor = ctx.donor_pairs[ctx.donor_pairs["shown_in_main_list"] == "True"]
    assert set(zip(predicted["gene"], predicted["therapeutic_id"])) == set(zip(donor["gene"], donor["therapeutic_id"])) and len(predicted) > 0
    assert (donor["status"] == "candidate").all() and (donor["class"] == "transporter").all()


def test_group_3_holds_only_leads_that_the_ranker_shows_and_donor_loading_of_transporters(tables, ctx):
    shown = B.shown_predictions(ctx.predictions)
    allowed = {(r["gene"], r["therapeutic_id"]) for r in shown.to_dict("records")}
    for r in tables["lists"][tables["lists"]["group"] == "3"].to_dict("records"):
        assert (r["gene"], r["library_id"]) in allowed, (r["gene"], r["intervention"])
    assert shown[shown["donor_loading"] == "True"]["gene"].isin(["SLC35A2", "SLC35A3", "SLC35C1", "SLC35D1"]).all(), "only transporters"
    assert ((shown["above_the_bar"] == "True") & (shown["negative_rule"] == "") & (shown["generic_metabolite"] == "False")).all()


# ---------------------------------------------------------------------------------------------------------------------------------- the known answers
KNOWN = {
    "T01": ("MPI", "MPI-CDG", "mannose"), "T02": ("PGM1", "PGM1-CDG", "D-galactose"), "T03": ("SLC35A2", "SLC35A2-CDG", "D-galactose"), "T04": ("SLC35C1", "SLC35C1-CDG", "L-fucose"),
    "T05": ("GFUS", "GFUS-CDG", "L-fucose"), "T06": ("SLC39A8", "SLC39A8-CDG", "manganese"), "T07": ("TMEM165", "TMEM165-CDG", "manganese plus D-galactose"),
    "T08": ("CAD", "CAD-CDG", "uridine"), "T09": ("G6PC3", "G6PC3-CDG", "empagliflozin"), "T10": ("SLC37A4", "SLC37A4-CDG(ar)", "empagliflozin"),
    "T11": ("PIGM", "PIGM-CDG", "sodium phenylbutyrate"), "T12": ("DHDDS", "DHDDS-CDG(ad)", "miglustat"),
}


def test_the_twelve_curated_positive_strict_treatments_are_in_group_1_or_2_at_rank_3_or_better(tables):
    truth = pd.read_csv(TRUTH, dtype=str, keep_default_na=False).set_index("truth_id")
    assert [t for t in truth.index if truth.loc[t, "label"] == "positive_strict"] == list(KNOWN), "the twelve of the brief are the positive_strict rows"
    lists = tables["lists"]
    problems = []
    for truth_id, (gene, form, name) in KNOWN.items():
        assert truth.loc[truth_id, "gene"] == gene
        part = lists[(lists["gene"] == gene) & (lists["disease_form"] == form) & (lists["group"].isin(["1", "2"]))]
        hit = part[part["intervention"].str.casefold() == name.casefold()]
        if hit.empty:
            problems.append(f"{truth_id} {name} for {gene} {form} is in no evidence group; the groups of that form hold {sorted(part['intervention'])}")
        elif int(hit.iloc[0]["rank_in_group"]) > 3:
            problems.append(f"{truth_id} {name} for {gene} {form} has rank {hit.iloc[0]['rank_in_group']}")
    assert not problems, "; ".join(problems)


SEEDS = {"PMM2": ("epalrestat", "mannose"), "EXT1": ("palovarotene",), "EXT2": ("palovarotene",), "MAGT1": ("magnesium",), "GALT": ("galactose", "lactose"), "GALK1": ("galactose", "lactose"),
         "GALE": ("galactose", "lactose"), "GALM": ("galactose", "lactose"), "FCSK": ("fucose",)}
SEED_WORDS = {"mannose": ["mannose"], "galactose": ["galactose"], "lactose": ["lactose"], "fucose": ["fucose", "6-deoxy-l-galactose"], "epalrestat": ["epalrestat"], "palovarotene": ["palovarotene"],
              "magnesium": ["magnesium"]}
# the seeds that an input names: the evidence tables, the curated additions of version 5 and the donor module. Lactose for GALK1 is named by no input of this builder; it reaches the
# tried-or-avoid table only through the graded harvest.
SEEDS_WITH_A_SOURCE = {("PMM2", "epalrestat"), ("PMM2", "mannose"), ("EXT1", "palovarotene"), ("EXT2", "palovarotene"), ("GALT", "galactose"), ("GALK1", "galactose"), ("GALE", "galactose"),
                       ("GALM", "galactose"), ("GALE", "lactose"), ("FCSK", "fucose"), ("MAGT1", "magnesium"), ("GALT", "lactose"), ("GALM", "lactose")}


RESTRICTION_MARKERS = ("restrict", "free", "eliminat", "exclu", "avoid", "reduc", "without", "remov", "limit")


def supplies(name: str, words) -> bool:
    """True when the name of an item gives the substance and does not take it away: a restriction diet is the treatment of galactosemia, and the seed of the avoid table is the supply."""
    n = name.casefold()
    activated_donor = n.startswith(("gdp-", "udp-", "cmp-"))   # the product that the precursor is turned into: giving it bypasses the block and is not the seed
    return any(w in n for w in words) and not any(m in n for m in RESTRICTION_MARKERS) and not activated_donor


def test_no_seed_of_the_tried_or_avoid_table_is_in_a_main_list(tables):
    lists, avoid = tables["lists"], tables["avoid"]
    assert supplies("galactose supplementation", ("galactose",)) and supplies("D-galactose", ("galactose",)) and supplies("lactose-rich diet", ("lactose",))
    assert not supplies("GDP-L-fucose", ("fucose",)) and supplies("L-fucose", ("fucose",)) and not supplies("galactose-restricted diet", ("galactose",)) and not supplies("lactose-free powdered milk", ("lactose",)) and not supplies("foods that contain galactose should be eliminated", ("galactose",))
    for gene, items in SEEDS.items():
        names = [n.casefold() for n in lists[lists["gene"] == gene]["intervention"]]
        for item in items:
            assert not any(supplies(n, SEED_WORDS[item]) for n in names), (gene, item, names)
    for gene, item in sorted(SEEDS_WITH_A_SOURCE):
        names = [n.casefold() for n in avoid[avoid["gene"] == gene]["intervention"]]
        assert any(w in n for n in names for w in SEED_WORDS[item]), f"{item} for {gene} is not in the tried-or-avoid table although an input names it"


def test_no_row_has_a_substrate_lowering_rule_as_its_only_support(tables, ctx):
    lowering = {"M1_humangem", "M1_reactome", "M2_humangem", "FA_lever"}
    assert {r for r, v in ctx.rule_table.rules.items() if v["family"] == "reduce"} >= lowering
    lists = tables["lists"]
    group3 = lists[lists["group"] == "3"]
    assert not set(group3["rule"]) & lowering and "reduce" not in set(group3["rule_family"])
    for r in B.shown_predictions(ctx.predictions).to_dict("records"):
        if r["donor_loading"] != "True":
            assert not (set(r["rules_above_the_bar"].split(";")) - {""}) <= lowering, r
    universe = pd.read_csv(B.UNIVERSE, dtype=str, keep_default_na=False, usecols=["gene", "categories"])
    gpi = set(universe[universe["categories"].str.lower().str.contains("glycosylphosphatidylinositol")]["gene"])
    assert len(gpi) == 25 and not lists[lists["gene"].isin(gpi)]["intervention"].str.casefold().str.contains("lithium").any(), "lithium for the GPI-anchor genes cannot appear"
    mpi = " ".join(lists[lists["gene"] == "MPI"]["intervention"]).casefold()
    assert "metformin" not in mpi and "acarbose" not in mpi


def test_no_by_product_waste_or_non_absorbed_item_is_in_a_main_list_and_no_product_row_for_a_degradative_gene(tables, ctx):
    lists = tables["lists"]
    catalog = ctx.catalog
    waste = {k.casefold() for k in curated.TOXIC_OR_WASTE} | {k.casefold() for k in curated.NOT_ABSORBED}
    for r in lists.to_dict("records"):
        assert r["intervention"].casefold() not in waste, (r["gene"], r["intervention"])
        for tid in r["library_id"].split("+"):
            chebi = catalog.drug_chebi.get(tid) or catalog.nutrient_chebi.get(tid, "")
            assert not curated.is_by_product(chebi) and (catalog.library_name(tid) or "x").casefold() not in waste, (r["gene"], r["intervention"])
    names = lists["intervention"].str.casefold()
    assert not names.str.contains(r"(?:^|[\s-])acetate\b|\bacetic acid\b|hydrogen peroxide|^urea$").any(), "no leaving group or waste anywhere (the drug uridine triacetate is not the leaving group)"
    assert not ((lists["gene"] == "G6PC3") & names.str.contains("glucose")).any() and not ((lists["gene"] == "MAN2B2") & names.str.contains("mannose")).any()
    degradative = lists[(lists["gene"].isin(curated.DEGRADATIVE_GENES)) & (lists["group"] == "3")]
    assert "supply" not in set(degradative["rule_family"]), "no product row for a gene whose enzyme degrades its substrate"


def test_a_non_absorbed_item_is_not_a_lead_but_stays_in_the_tried_or_avoid_table_where_the_evidence_names_it(tables):
    avoid = tables["avoid"]
    lactose = avoid[(avoid["gene"] == "GALE") & (avoid["intervention"] == "lactose")]
    assert len(lactose) == 1 and lactose.iloc[0]["reason_type"] == "harm" and "PMID:21290786" in lactose.iloc[0]["evidence_records"]


def test_no_evidence_crosses_forms(tables, built, ctx):
    result, evidence = built
    spots = tables["lists"][(tables["lists"]["gene"] == "SLC37A4") & (tables["lists"]["intervention"] == "empagliflozin")]
    assert list(spots["disease_form"]) == ["SLC37A4-CDG(ar)"], "empagliflozin only under the recessive form of SLC37A4"
    by_row = {r["consolidated_row_id"]: r for r in evidence.to_dict("records")}
    cls_of = {u.form: u.cls for u in ctx.units}
    forms_of = Counter(u.gene for u in ctx.units)
    rows, _ = B.prepare_rows(evidence, ctx.units, ctx.catalog)
    for r in rows:
        source = by_row[r["row_id"]]
        if source["form_label"]:
            assert r["form"] == source["form_label"], "a row that names its form attaches to that form only"
        elif forms_of[r["gene"]] > 1 and source["form"] in ("recessive", "dominant", "X-linked") and r["form_caveat"] == "":
            assert cls_of[r["form"]] == source["form"], "a row that names a class attaches to the form of that class"
    for pair in result.pairs:
        for row_id in pair["rows"]:
            assert not by_row[row_id]["form_label"] or by_row[row_id]["form_label"] == pair["form"], (pair["gene"], pair["form"], row_id)


def test_a_form_without_a_name_in_the_source_gets_the_evidence_with_a_caveat_and_never_the_other_form_without_one():
    forms = [B.Unit("G", "G-CDG(ad)", "dominant", "established"), B.Unit("G", "G-CDG(ar)", "recessive", "established")]
    base = {"form_label": "", "form": ""}
    assert B.target_forms({**base, "form": "recessive"}, forms) == ([forms[1]], "")
    assert B.target_forms({**base, "form": "dominant"}, forms) == ([forms[0]], "")
    assert B.target_forms({**base, "form": "not_resolved"}, forms) == (forms, "form_unresolved")
    assert B.target_forms({**base, "form": "X-linked"}, forms) == (forms, "form_unmatched")
    assert B.target_forms({"form_label": "G-CDG(ar)", "form": "not_resolved"}, forms) == ([forms[1]], ""), "a form named by its label wins"
    assert B.target_forms({**base, "form": "G-CDG(ad)"}, forms) == ([forms[0]], ""), "a label written in the form column is a label"
    one = [B.Unit("H", "H-CDG", "not_resolved", "candidate")]
    assert B.target_forms({**base, "form": "not_resolved"}, one) == (one, ""), "a gene with one form needs no caveat about which form"
    assert B.target_forms({**base, "form": "dominant"}, one) == (one, "form_unmatched")
    two_recessive = [B.Unit("K", "K-CDG(1)", "recessive", "candidate"), B.Unit("K", "K-CDG(2)", "recessive", "candidate")]
    assert B.target_forms({**base, "form": "recessive"}, two_recessive) == (two_recessive, "form_ambiguous")


def test_every_cited_record_is_in_the_sources_table_with_the_result_of_its_check_and_every_quote_is_short(tables, ctx):
    lists, avoid, sources = tables["lists"], tables["avoid"], tables["sources"]
    checked = B.load_checked_sources()
    cited = {t for frame in (lists, avoid) for cell in frame["evidence_records"] for t in B.split_cell(cell)}
    listed = {f"{t}:{i}": (res, y, title) for i, t, res, y, title in zip(sources["record_id"], sources["record_type"], sources["check_result"], sources["year"], sources["title"])}
    assert cited == set(listed), "the sources table lists every record that a table cites and nothing else"
    for token, (result, year, title) in listed.items():
        kind, ident = token.split(":", 1)
        assert re.fullmatch(r"PMID:[1-9][0-9]{0,8}|NCT:NCT[0-9]{8}", token), token
        assert result in B.CHECK_WORDS, token
        found = ctx.verification.records.get(token, {})
        assert title == (found.get("title") or checked.get((kind, ident), ("", ""))[1]) and year == (found.get("year") or checked.get((kind, ident), ("", ""))[0]), "the file first, the lists second"
        if (kind, ident) not in checked and token not in ctx.verification.records:
            assert result == B.CHECK_NOT_YET and title == "" and year == "", token
    assert not ({"PMID:" + i for i in C.RETIRED_PMIDS} & cited), "a retired identifier is never cited"
    for frame in (lists, avoid):
        assert frame["evidence_quote"].map(lambda q: len(q.split())).max() <= 25
    count = {t: sum(1 for frame in (lists, avoid) for cell in frame["evidence_records"] if t in B.split_cell(cell)) for t in cited}
    assert all(int(n) == count[f"{t}:{i}"] for i, t, n in zip(sources["record_id"], sources["record_type"], sources["rows_citing"])), "rows_citing counts the rows of both tables"
    assert (sources["check_result"] == "checked").sum() >= 1, "the GeneReviews chapter of the epimerase deficiency is cited and was checked"


def test_the_sources_table_follows_the_verification_files_and_the_checked_lists_and_only_a_checked_record_is_checked(built):
    result, _ = built
    checked = B.load_checked_sources()
    file_rows = pd.read_csv(B.CITED_ROWS, dtype=str, keep_default_na=False)
    verdict = {(r, t): v for r, t, v in zip(file_rows["row_id"], file_rows["record_id"], file_rows["check_result"])}
    for rec in result.sources.to_dict("records"):
        token = f"{rec['record_type']}:{rec['record_id']}"
        seen = {verdict[(r, token)] for r in result.citations.rows[token] if (r, token) in verdict}
        listed = (rec["record_type"], rec["record_id"]) in checked
        expected = ("retracted" if "retracted" in seen else "not found" if "not found" in seen else "checked" if "checked" in seen or listed
                    else "title mismatch" if "title mismatch" in seen else B.CHECK_NOT_YET)
        assert rec["check_result"] == expected, token
        if rec["check_result"] == "checked":
            assert "checked" in seen or listed, f"{token} is shown as checked, but no script passed it for a shown row and no list has it"
    assert len(result.sources) > 0 and set(result.sources["check_result"]) <= set(B.CHECK_WORDS)


def test_the_verification_file_has_every_cited_record_of_every_row_of_the_evidence_tables_under_the_identifier_of_the_builder():
    """The builder and the verification script give a row the same identifier; a row that the script has not seen would show its records as not yet checked."""
    evidence, _ = B.load_evidence(B.CONSOLIDATED, None)
    verification = B.load_verification()
    missing = [(row_id, token) for row_id, cell in zip(evidence["consolidated_row_id"], evidence["record_ids"]) for token in B.typed_record_ids(cell)[0] if (row_id, token) not in verification.rows]
    assert not missing, f"run evidence/verify_cited_records_v5.py again: {missing[:5]}"
    assert {r for r, _ in verification.rows} >= {f"curated:{n}" for n in range(1, N_ADDITIONS + 1)}, "the curated additions are in the file under their own identifiers"
    assert {t for _, t in verification.rows if t.startswith(("PMID:", "NCT:"))} <= set(verification.records)
    assert set(verification.rows.values()) <= set(B.CHECK_WORDS)


def verified(ctx, rows: list[dict], records: dict | None = None, checks: dict | None = None, checked: dict | None = None) -> B.Result:
    """A synthetic build with a verification of its own: `checks` maps (row identifier, typed record) to the result for that row."""
    return build_from(replace(ctx, verification=B.Verification(records=records or {}, rows=checks or {}), checked=ctx.checked if checked is None else checked), rows)


def test_a_record_that_fails_the_script_check_stays_in_its_row_which_says_so_and_a_flagged_record_is_never_called_checked(ctx):
    rows = [
        ev("A1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", record_ids="111;222"),
        ev("B1", "PGM1", "metformin", library_id="T4:12723", form_label="PGM1-CDG", form="recessive", design="patient cells or disease model", e_level_derived="E3", outcome_kind="cellular", record_ids="333;444"),
        ev("C1", "CAD", "pyridostigmine", library_id="T4:09562", form_label="CAD-CDG", form="recessive", record_ids="555;666"),
        ev("D1", "ALG14", "albuterol", library_id="T4:06882", form_label="ALG14-CDG", form="recessive", record_ids="777"),
        ev("D2", "ALG2", "albuterol", library_id="T4:06882", form_label="ALG2-CDG", form="recessive", record_ids="777"),
        ev("F1", "GALK1", "magnesium", unmapped_id="name:magnesium", item_key="name:magnesium", form_label="GALK1-CDG", form="not_resolved", design="trial with results", direction="no benefit",
           negative_evidence_type="futility in a controlled trial", record_ids="888")]
    checks = {("A1", "PMID:111"): "title mismatch", ("A1", "PMID:222"): "checked", ("B1", "PMID:333"): "title mismatch", ("B1", "PMID:444"): "not found", ("C1", "PMID:555"): "retracted",
              ("D1", "PMID:777"): "title mismatch", ("D2", "PMID:777"): "checked", ("F1", "PMID:888"): "title mismatch"}
    result = verified(ctx, rows, checks=checks)
    flagged, missing, retracted, failed, unchecked = (B.CAVEATS[k] for k in ("flagged_record", "record_not_found", "record_retracted", "records_failed", "unchecked_records"))
    assert flagged == "A record that an earlier round cited for this item does not name this gene or its disorder in its title or abstract (a script check); it may use another name."
    one = table_row(result, "MPI", "MPI-CDG", "empagliflozin")
    assert one["group"] == "1" and one["evidence_records"] == "PMID:111;PMID:222", "the flagged record stays in the row"
    assert flagged in one["caveats"] and failed not in one["caveats"] and one["evidence_basis"] == B.BASIS_CURATED
    assert f"{flagged} Records flagged: PMID:111." in one["caveats"], "the sentence names the record that failed for this row, not the one that passed"
    allfail = table_row(result, "PGM1", "PGM1-CDG", "metformin")
    assert allfail["group"] == "2" and allfail["evidence_records"] == "PMID:333;PMID:444", "a row whose records all fail keeps its place and its records"
    assert flagged in allfail["caveats"] and missing in allfail["caveats"] and failed in allfail["caveats"] and allfail["evidence_basis"] == B.BASIS_UNCONFIRMED, "and says so in its caveats and in its basis"
    assert "Records flagged: PMID:333." in allfail["caveats"] and f"{missing} Records not found: PMID:444." in allfail["caveats"]
    mixed = table_row(result, "CAD", "CAD-CDG", "pyridostigmine")
    assert retracted in mixed["caveats"] and unchecked in mixed["caveats"] and failed not in mixed["caveats"] and mixed["evidence_basis"] == B.BASIS_CURATED, "a record that nothing checked has not failed"
    assert f"{retracted} Records retracted: PMID:555." in mixed["caveats"] and "PMID:666" not in mixed["caveats"]
    same_record = table_row(result, "ALG14", "ALG14-CDG", "albuterol"), table_row(result, "ALG2", "ALG2-CDG", "albuterol")
    assert flagged in same_record[0]["caveats"] and flagged not in same_record[1]["caveats"], "one record, flagged for one gene and passed for another"
    assert "Records flagged: PMID:777." in same_record[0]["caveats"] and "Records flagged" not in same_record[1]["caveats"]
    assert same_record[0]["evidence_basis"] == B.BASIS_UNCONFIRMED and same_record[1]["evidence_basis"] == B.BASIS_CURATED, "the row whose only record fails says so in its basis"
    avoid = result.avoid[(result.avoid["gene"] == "GALK1") & (result.avoid["intervention"] == "magnesium")].iloc[0]
    assert avoid["evidence_records"] == "PMID:888" and flagged in avoid["note"] and avoid["note"].startswith("A clinical trial of magnesium in GALK1-CDG found no benefit."), "an avoid row says so in its note"
    assert avoid["note"].endswith(f"{flagged} Records flagged: PMID:888.")
    states = dict(zip(result.sources["record_id"], result.sources["check_result"]))
    assert states == {"111": "title mismatch", "222": "checked", "333": "title mismatch", "444": "not found", "555": "retracted", "666": B.CHECK_NOT_YET, "777": "checked", "888": "title mismatch"}, (
        "checked only when a shown row passes, and a flagged record is never called checked")
    counts = result.facts["counts"]
    assert counts["record_checks"]["value"] == {"records_checked": 2, "records_flagged": 3, "records_not_found": 1, "records_retracted": 1, "records_not_yet_checked": 1, "rows_with_a_flagged_record": 4}
    assert counts["rows_whose_records_all_fail_the_check"]["value"] == ["ALG14|ALG14-CDG|albuterol", "PGM1|PGM1-CDG|metformin"] and counts["record_checks"]["limit"]


def test_the_manual_lists_count_as_checked_for_a_record_but_never_for_a_retracted_or_missing_one_and_the_row_keeps_the_flag_of_the_script(ctx):
    rows = [ev("L1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", record_ids="111;222;333"),
            ev("L2", "PGM1", "metformin", library_id="T4:12723", form_label="PGM1-CDG", form="recessive", record_ids="444")]
    checked = {("PMID", "111"): ("2001", "A title of the list"), ("PMID", "222"): ("2002", "Another title of the list"), ("PMID", "333"): ("2003", "A third title"), ("PMID", "999"): ("2009", "Never cited")}
    records = {"PMID:111": {"title": "A title of the file", "year": "2010", "check_result": "title mismatch"}, "PMID:333": {"title": "", "year": "", "check_result": "not found"}}
    checks = {("L1", "PMID:111"): "title mismatch", ("L1", "PMID:333"): "not found", ("L2", "PMID:444"): "title mismatch"}
    result = verified(ctx, rows, records=records, checks=checks, checked=checked)
    sources = result.sources.set_index("record_id")
    assert sources.loc["111", "check_result"] == "checked", "a record on a checked list counts as checked, although the script flags it for its only row"
    assert B.CAVEATS["flagged_record"] in table_row(result, "MPI", "MPI-CDG", "empagliflozin")["caveats"], "and the row still says that the script flagged a record"
    assert "Records flagged: PMID:111." in table_row(result, "MPI", "MPI-CDG", "empagliflozin")["caveats"] and "Records not found: PMID:333." in table_row(result, "MPI", "MPI-CDG", "empagliflozin")["caveats"]
    assert sources.loc["333", "check_result"] == "not found" and sources.loc["444", "check_result"] == "title mismatch", "a missing record is never rescued by a list; a flagged one that is on no list is flagged"
    assert sources.loc["222", "check_result"] == "checked", "on a list and not seen by the script"
    assert (sources.loc["111", "title"], sources.loc["111", "year"]) == ("A title of the file", "2010"), "the title and year of the file come first"
    assert (sources.loc["222", "title"], sources.loc["222", "year"]) == ("Another title of the list", "2002"), "and those of the lists second"
    assert (sources.loc["333", "title"], sources.loc["333", "year"]) == ("A third title", "2003"), "an empty title of the file is filled from the list"
    assert (sources.loc["444", "title"], sources.loc["444", "year"]) == ("", ""), "a record in neither has no title"
    assert "999" not in sources.index, "a record on a list that no row cites is not a row of the table"
    assert B.record_state("PMID:5", "", {}, ["title mismatch", "checked", None]) == "checked" and B.record_state("PMID:5", "", {}, ["title mismatch", None]) == "title mismatch"
    assert B.record_state("PMID:5", "", {}, ["retracted", "checked"]) == "retracted" and B.record_state("PMID:5", "", {("PMID", "5"): ("", "")}, ["not found"]) == "not found"
    assert B.row_state("PMID:5", ["title mismatch"], "checked", {("PMID", "5"): ("", "")}) == "title mismatch", "the script knows the gene: its verdict wins over a mark or a list that goes by the identifier"
    assert B.row_state("PMID:5", [None], "checked", {}) == "checked" and B.row_state("PMID:5", [], "", {("PMID", "5"): ("", "")}) == "checked" and B.row_state("PMID:5", [], "", {}) == B.CHECK_NOT_YET


def test_the_verification_files_are_read_with_their_titles_years_and_results_and_a_word_outside_the_spec_is_refused(tmp_path):
    records, rows = tmp_path / "records.csv", tmp_path / "rows.csv"
    pd.DataFrame([{"record_id": "PMID:1", "title": "A <i>title</i>\u2014with a dash", "year": "2003.0", "check_result": "checked"},
                  {"record_id": "NCT:NCT01234567", "title": "", "year": "", "check_result": "not found"}]).to_csv(records, index=False)
    pd.DataFrame([{"row_id": "r1", "record_id": "PMID:1", "check_result": "checked"}]).to_csv(rows, index=False)
    out = B.load_verification(records, rows)
    assert out.records["PMID:1"] == {"title": "A title-with a dash", "year": "2003", "check_result": "checked"} and out.records["NCT:NCT01234567"]["year"] == "" and out.rows == {("r1", "PMID:1"): "checked"}
    assert B.load_verification(tmp_path / "none.csv", tmp_path / "none2.csv").records == {} and B.year_text("1999") == "1999" and B.year_text("abc") == ""
    pd.DataFrame([{"row_id": "r1", "record_id": "PMID:1", "check_result": "fine"}]).to_csv(rows, index=False)
    with pytest.raises(ValueError, match="not words of the spec"):
        B.load_verification(records, rows)


def test_the_facts_count_the_records_by_result_and_the_rows_with_a_flagged_record(tables, facts):
    lists, avoid, sources = tables["lists"], tables["avoid"], tables["sources"]
    c = {k: v["value"] for k, v in facts["counts"].items()}
    flagged = B.CAVEATS["flagged_record"]
    assert c["record_checks"] == {"records_checked": int((sources["check_result"] == "checked").sum()), "records_flagged": int((sources["check_result"] == "title mismatch").sum()),
                                  "records_not_found": int((sources["check_result"] == "not found").sum()), "records_retracted": int((sources["check_result"] == "retracted").sum()),
                                  "records_not_yet_checked": int((sources["check_result"] == B.CHECK_NOT_YET).sum()),
                                  "rows_with_a_flagged_record": int(lists["caveats"].str.contains(flagged, regex=False).sum() + avoid["note"].str.contains(flagged, regex=False).sum())}
    assert sum(v for k, v in c["record_checks"].items() if k.startswith("records_")) == len(sources) == c["sources_cited"]
    failing = lists[lists["evidence_basis"] == B.BASIS_UNCONFIRMED]
    assert c["rows_whose_records_all_fail_the_check"] == sorted(f"{g}|{f}|{i}" for g, f, i in zip(failing["gene"], failing["disease_form"], failing["intervention"]))
    for r in failing.to_dict("records"):
        assert B.CAVEATS["records_failed"] in r["caveats"] and r["group"] in ("1", "2", "4"), "a row that says so in its basis says so in its caveats and keeps its group"


def test_every_committed_row_with_the_flagged_sentence_cites_a_record_that_the_script_flagged_for_its_gene(tables):
    file_rows = pd.read_csv(B.CITED_ROWS, dtype=str, keep_default_na=False)
    flagged_pairs = {(g, t) for g, t, v in zip(file_rows["gene"], file_rows["record_id"], file_rows["check_result"]) if v == "title mismatch"}
    sentence = B.CAVEATS["flagged_record"]
    lists, avoid = tables["lists"], tables["avoid"]
    carried = [(r["gene"], r["intervention"], B.split_cell(r["evidence_records"])) for r in lists.to_dict("records") if sentence in r["caveats"]]
    carried += [(r["gene"], r["intervention"], B.split_cell(r["evidence_records"])) for r in avoid.to_dict("records") if sentence in r["note"]]
    for gene, name, tokens in carried:
        assert any((gene, t) in flagged_pairs for t in tokens), (gene, name)
    for r in lists.to_dict("records") + avoid.to_dict("records"):
        text = r.get("caveats", r.get("note", ""))
        named = re.findall(r"Records flagged: ([^.]*)\.", text)
        assert bool(named) == (sentence in text), (r["gene"], r["intervention"], "the sentence and the list of records come together")
        for ids in named:
            assert all(t in B.split_cell(r["evidence_records"]) and (r["gene"], t) in flagged_pairs for t in ids.split(", ")), (r["gene"], r["intervention"], ids)
    added: dict[tuple, set] = {}
    for n in B.read_audit_notes(B.AUDIT_NOTES):
        if n["table"] == "lists":
            added.setdefault((n["gene"], n["disease_form"], B.fold_name(n["intervention"])), set()).update(n["record_list"])
    for r in lists[lists["group"] == "3"].to_dict("records"):
        own = added.get((r["gene"], r["disease_form"], B.fold_name(r["intervention"])), set())
        assert set(B.split_cell(r["evidence_records"])) == own and sentence not in r["caveats"], (
            "a predicted row cites no record of its own: only the records of a sentence of the second reading that was added to it, and it has no sentence about a flagged record")



# ---------------------------------------------------------------------------------------------------------------------------------- safety
def test_every_row_has_a_safety_grade_with_its_sentence_every_metal_its_hazard_and_every_boxed_warning_drug_s3(tables, ctx):
    lists = tables["lists"]
    sentences, nutrients, drugs = ctx.safety.tables.sentences, ctx.safety.tables.nutrients, ctx.safety.tables.drugs
    assert set(lists["safety_grade"]) <= {"S1", "S2", "S3"}, "an S4 row is a predicted row that left the main list, and it is not a row of the table"
    for r in lists.to_dict("records"):
        assert r["safety_grade"] and r["safety_sentences"] and r["label_ids"]
        reasons = B.split_cell(r["safety_reasons"])
        assert reasons or r["safety_grade"] in ("S1", "S2"), "a caution names its reasons"
        for code in reasons:
            assert code == B.NOT_GRADED_CODE or sentences[code] in r["safety_sentences"]
        if B.NOT_GRADED_CODE in reasons:
            assert B.NOT_GRADED_SENTENCE in r["safety_sentences"] and r["safety_grade"] == "S3"
        for tid in r["library_id"].split("+"):
            if tid in nutrients and nutrients[tid].is_metal:
                hazard = [sentences[f"NUTRIENT_HAZARD:{k}"] for k in nutrients[tid].hazard_keys] or [sentences["METAL_NO_NOTE"]]
                assert all(h in r["safety_sentences"] for h in hazard), (r["gene"], r["intervention"], tid)
            record = drugs.get(tid)
            if record is not None and r["intervention_kind"] == "approved drug" and (record.chembl_boxed or "BOXED_WARNING_LABEL" in record.label_flags or record.boxed_other_label):
                assert r["safety_grade"] == "S3" and any(c.startswith("BOXED_WARNING") for c in reasons), (r["gene"], r["intervention"])
    assert (lists["safety_grade"] == "S3").any() and (lists["safety_grade"] == "S2").any()


def test_the_grade_of_a_row_is_the_grade_of_the_safety_layer_for_the_track_of_its_item_or_more_cautious(tables, ctx):
    lists = tables["lists"]
    drugs, nutrients = ctx.safety.tables.drugs, ctx.safety.tables.nutrients
    checked = 0
    for r in lists.to_dict("records"):
        tid = r["library_id"]
        if "+" in tid or not tid.startswith("T4:") or tid in ctx.catalog.group_of:
            continue
        if tid not in drugs and tid not in nutrients:
            assert r["safety_reasons"] == B.NOT_GRADED_CODE, (r["gene"], r["intervention"])
            continue
        preferred = {"approved drug": "drug", "nutrient": "nutrient"}.get(r["intervention_kind"])
        if (preferred == "drug" and tid in drugs) or (preferred == "nutrient" and tid in nutrients):
            track = preferred
        else:
            track = None if (tid in drugs and tid in nutrients) else ("drug" if tid in drugs else "nutrient")
        group = "symptom" if r["group"] == "4" else int(r["group"])
        g = grade_v5.grade(tid, r["gene"], r["disease_form"], group, "predicted" if r["group"] == "3" else "evidence", track=track, tables=ctx.safety.tables)
        assert r["safety_grade"] >= g.grade and set(g.reasons) <= set(B.split_cell(r["safety_reasons"])), (r["gene"], r["intervention"])
        checked += 1
    assert checked > 20


def test_a_grade_never_removes_or_reorders_an_evidence_row_and_a_class_rule_keeps_an_excluded_item_as_evidence(ctx):
    drugs, nutrients = ctx.safety.tables.drugs, ctx.safety.tables.nutrients
    excluded = next(t for t, d in sorted(drugs.items()) if d.excluded_reasons and ctx.catalog.in_drug(t))
    s1 = next(t for t, n in sorted(nutrients.items()) if not n.excluded_reasons and not n.is_metal and grade_v5.grade(t, "MPI", "MPI-CDG", 1, "evidence", track="nutrient", tables=ctx.safety.tables).grade == "S1")
    s3 = "T4:02088"       # uridine: no intake reference, so a caution
    rows = [ev("E1", "MPI", ctx.catalog.library_name(s1) or "x", library_id=s1, form_label="MPI-CDG", form="recessive", kind="nutrient"),
            ev("E2", "MPI", "uridine", library_id=s3, form_label="MPI-CDG", form="recessive", kind="nutrient"),
            ev("E3", "MPI", ctx.catalog.library_name(excluded), library_id=excluded, form_label="MPI-CDG", form="recessive", kind="approved drug")]
    result = build_from(ctx, rows)
    mpi = result.lists[(result.lists["gene"] == "MPI") & (result.lists["group"] == "1")]
    assert len(mpi) == 3, "no evidence row is removed by a grade or by a class rule"
    by_name = {r["library_id"]: r for r in mpi.to_dict("records")}
    assert by_name[s1]["safety_grade"] == "S1" and by_name[s3]["safety_grade"] == "S3"
    names = [r["intervention"].casefold() for r in mpi.to_dict("records")]
    assert names == sorted(names), "the same level and design: the order is the name, whatever the grade"
    assert by_name[excluded]["safety_grade"] == "S3" and "EXCLUDED_CLASS_EVIDENCE" in by_name[excluded]["safety_reasons"]
    assert not (result.lists["safety_grade"] == "S4").any()


def test_a_predicted_row_that_leaves_the_main_list_is_counted_and_is_not_a_row(built, ctx, monkeypatch):
    result, _ = built
    stages = result.facts["counts"]["predicted_stages"]["value"]
    left = result.facts["counts"]["predicted_left_out_of_main_list"]["value"]
    assert len(left) == stages.get("left the main list: boxed warning with a matching organ", 0) + stages.get("left the main list: excluded class (S4)", 0)
    assert left == [], "the one lead that used to leave the main list, progesterone for SRD5A3, is a hormone and is now excluded before it is graded"
    kept = len(result.lists[result.lists["group"] == "3"])
    removed = sum(n for key, n in stages.items() if key.startswith(("dropped", "collapsed", "left the main list")))
    assert stages["candidates (gene, form, track, item)"] - removed == kept, "every candidate is a row or has a reason for leaving"
    assert not result.lists["safety_reasons"].str.contains("LEAVES_MAIN_LIST").any()
    # the mechanism itself, with the hormone exclusion switched off: that lead has a boxed warning and a label warning for an organ of the condition, so it is graded out of the main list
    monkeypatch.setattr(curated, "is_hormone", lambda names, codes: False)
    accounting: Counter = Counter()
    gone: list = []
    items = B.predicted_group_rows(ctx, B.predicted_candidates(ctx, accounting), [], set(), accounting, gone)
    assert [(e["gene"], e["item"], e["reason"]) for e in gone] == [("SRD5A3", "progesterone", "boxed warning with a matching organ")]
    assert any(code.startswith("BOXED_WARNING") for code in gone[0]["codes"]) and accounting["left the main list: boxed warning with a matching organ"] == 1
    assert "progesterone" not in {i["row"]["intervention"] for i in items} and "testosterone" in {i["row"]["intervention"] for i in items}
    assert accounting["candidates (gene, form, track, item)"] - sum(n for key, n in accounting.items() if key.startswith(("dropped", "collapsed", "left the main list"))) == len(items)



def test_nothing_is_repeated_between_groups_or_between_a_group_and_the_avoid_table(tables):
    lists, avoid = tables["lists"], tables["avoid"]
    assert not set(zip(lists["gene"], lists["disease_form"], lists["intervention"])) & set(zip(avoid["gene"], avoid["disease_form"], avoid["intervention"]))
    assert len(avoid) == len(avoid.drop_duplicates(["gene", "disease_form", "intervention"]))
    evidence, group3 = lists[lists["group"].isin(["1", "2", "4"])], lists[lists["group"] == "3"]
    assert not set(zip(evidence["gene"], evidence["disease_form"], evidence["library_id"])) & set(zip(group3["gene"], group3["disease_form"], group3["library_id"]))


def test_a_donor_disqualified_pair_is_an_avoid_row_with_its_own_note_and_never_a_predicted_lead(tables, ctx):
    avoid, lists = tables["avoid"], tables["lists"]
    disqualified = ctx.donor_pairs[ctx.donor_pairs["status"] == "disqualified"]
    assert len(disqualified) > 0
    keys = {(r["gene"], r["form"], ctx.catalog.key_of(r["therapeutic_id"])) for r in disqualified.to_dict("records")}
    in_avoid = {(g, f, ctx.catalog.key_of(i)) for g, f, i in zip(avoid["gene"], avoid["disease_form"], avoid["library_id"])}
    evidence_groups = lists[lists["group"].isin(["1", "2", "4"])]
    in_evidence = {(g, f, ctx.catalog.key_of(i)) for g, f, i in zip(evidence_groups["gene"], evidence_groups["disease_form"], evidence_groups["library_id"])}
    withdrawn = {(w["gene"], w["form"], w["intervention_key"]) for w in B.withdraw_donor_avoids(B.donor_avoid_entries(ctx))[1]}
    assert withdrawn and withdrawn <= keys and not withdrawn & (in_avoid | in_evidence), "the pair that the second reading withdrew is in no avoid row and has no evidence row"
    assert keys - withdrawn <= in_avoid | in_evidence, "a disqualified pair is an avoid row, or it has an evidence row of its own, which a class rule never deletes"
    group3 = lists[lists["group"] == "3"]
    predicted = {(g, f, ctx.catalog.key_of(i)) for g, f, i in zip(group3["gene"], group3["disease_form"], group3["library_id"])}
    assert not predicted & (in_avoid | keys), "a disqualified pair is never a predicted lead"
    for r in disqualified[disqualified["reasons"] == "dominant_or_gain_of_function"].to_dict("records"):
        if (r["gene"], r["form"], ctx.catalog.key_of(r["therapeutic_id"])) in in_evidence:
            continue
        row = avoid[(avoid["gene"] == r["gene"]) & (avoid["disease_form"] == r["form"]) & (avoid["library_id"] == r["therapeutic_id"])]
        assert len(row) == 1 and "dominant or gain-of-function" in row.iloc[0]["note"] and row.iloc[0]["reason_type"] == "documented mechanistic reason"
    for r in disqualified[disqualified["reasons"] == "regulator_of_donor_pathway"].to_dict("records"):
        row = avoid[(avoid["gene"] == r["gene"]) & (avoid["disease_form"] == r["form"])]
        if (r["gene"], r["form"], ctx.catalog.key_of(r["therapeutic_id"])) not in in_evidence:
            assert curated.DONOR_REGULATOR_GENES[r["gene"]][1] in " ".join(row["note"])


# ---------------------------------------------------------------------------------------------------------------------------------- facts, notes and the other tables
def test_the_counts_of_the_facts_file_are_the_counts_of_the_tables(tables, facts):
    lists, avoid, genes, sources = tables["lists"], tables["avoid"], tables["genes"], tables["sources"]
    c = {k: v["value"] for k, v in facts["counts"].items()}
    assert all(v["limit"] and EM_DASH not in v["limit"] for v in facts["counts"].values()), "every count says what limits it"
    assert c["genes"] == len(genes) == 198 and c["forms"] == 209
    assert c["rows_by_group"] == {g: int((lists["group"] == g).sum()) for g in "1234"}
    assert c["genes_by_group"] == {g: lists[lists["group"] == g]["gene"].nunique() for g in "1234"}
    assert c["forms_by_group"] == {g: len(lists[lists["group"] == g][["gene", "disease_form"]].drop_duplicates()) for g in "1234"}
    assert c["genes_without_any_row"] == 198 - lists["gene"].nunique() and c["genes_without_group3"] == 198 - lists[lists["group"] == "3"]["gene"].nunique()
    assert c["forms_without_any_row"] == 209 - len(lists[["gene", "disease_form"]].drop_duplicates())
    assert c["genes_group2_without_group1"] == len(set(lists[lists["group"] == "2"]["gene"]) - set(lists[lists["group"] == "1"]["gene"]))
    assert c["avoid_rows"] == len(avoid) and c["avoid_rows_by_reason"] == avoid["reason_type"].value_counts().to_dict() and c["genes_with_avoid_rows"] == avoid["gene"].nunique()
    assert c["safety_grades_by_group"] == {g: lists[lists["group"] == g]["safety_grade"].value_counts().to_dict() for g in "1234"}
    assert c["group3_by_rule_family"] == lists[lists["group"] == "3"]["rule_family"].value_counts().to_dict()
    assert c["group3_donor_loading_rows"] == int((lists["rule_family"] == "donor loading").sum()) and c["sources_cited"] == len(sources)
    assert c["sources_by_check_result"] == sources["check_result"].value_counts().to_dict()
    assert c["rows_by_table"] == {name: len(tables[key]) for key, name in TABLE_KEYS.items()}
    assert c["genes_by_status"] == genes["cdg_status_of_gene"].value_counts().to_dict()
    for name, entry in facts["tables"].items():
        assert entry["rows"] == len(read_table(name)) and entry["sha256"] == digest(ATLAS / name), name
    assert facts["version"] == "5" and facts["non_commercial_notice"] == B.NON_COMMERCIAL and facts["hypothesis_statement"] == B.HYPOTHESIS
    assert facts["built_utc"] is None or re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ", facts["built_utc"]), "the only time stamp is the one that SOURCE_DATE_EPOCH sets"
    assert [s["name"] for s in facts["evidence_sources_used"]] == [B.CONSOLIDATED.name, B.CURATED_ADDITIONS.name] + ([B.GRADED.name] if B.GRADED.exists() else [])
    assert facts["evidence_sources_used"][0]["sha256"] == digest(B.CONSOLIDATED) and facts["evidence_sources_used"][1]["sha256"] == digest(ADDITIONS) and facts["graded_harvest"]["used"] is B.GRADED.exists()
    assert [s["rows"] for s in facts["evidence_sources_used"][:2]] == [N_CONSOLIDATED, N_ADDITIONS] and c["evidence_rows_read"] == N_CONSOLIDATED + N_ADDITIONS + (len(pd.read_csv(B.GRADED)) if B.GRADED.exists() else 0)
    assert facts["block_d"]["scored"] is B.SCORECARD_FILE.exists() and (B.SCORECARD_FILE.exists() or facts["block_d"]["state"] == B.NOT_SCORED_YET)


def test_the_per_gene_summary_agrees_with_the_lists_and_says_what_it_found(tables):
    lists, avoid, genes = tables["lists"], tables["avoid"], tables["genes"]
    for r in genes.to_dict("records"):
        mine = lists[lists["gene"] == r["gene"]]
        for column, group in (("n_group1", "1"), ("n_group2", "2"), ("n_group3", "3"), ("n_symptom", "4")):
            assert int(r[column]) == int((mine["group"] == group).sum()), (r["gene"], column)
        assert int(r["n_avoid"]) == int((avoid["gene"] == r["gene"]).sum())
        for column, group in (("first_group1", "1"), ("first_group2", "2"), ("first_group3", "3")):
            names = set(mine[mine["group"] == group]["intervention"])
            assert (r[column] in names) if names else r[column] == ""
        key = "group1" if int(r["n_group1"]) else "group2" if int(r["n_group2"]) else "group3" if int(r["n_group3"]) else "symptom" if int(r["n_symptom"]) else "none"
        assert r["status_statement"].startswith(B.STATUS_STATEMENTS[key])
        assert r["status_statement"].endswith(B.AVOID_SUFFIX) == (int(r["n_avoid"]) > 0)
        assert r["disease_forms"].split(";") == sorted(r["disease_forms"].split(";"))


def test_every_sentence_of_a_row_comes_from_a_fixed_table_or_template(tables, ctx):
    """No sentence is written per row: what is left of a caveat, a note or a safety sentence after the fixed sentences are taken out is nothing."""
    fixed = [v for v in B.CAVEATS.values() if "{" not in v] + list(B.NEGATIVE_NOTES.values()) + [B.DONOR_NOTE, B.NOT_GRADED_SENTENCE]
    fixed += [note for note, _ in curated.GENE_ITEM_NOTES.values()] + list(curated.UPTAKE_NOTES.values()) + [n for n in ctx.donor_pairs["note"] if n]
    fixed += [n["text"] for n in B.read_audit_notes(B.AUDIT_NOTES, ctx.checked)]       # the sentences of the second reading are fixed texts of a committed file, each checked by `read_audit_notes`
    patterns = [re.escape(B.CAVEATS["regrade"]).replace(r"\{reasons\}", r"[^)]*"), re.escape(B.CAVEATS["donor_override"]).replace(r"\{note\}", r".*")]
    patterns += [re.escape(listing).replace(r"\{ids\}", r"(?:PMID|NCT):[A-Za-z0-9]+(?:, (?:PMID|NCT):[A-Za-z0-9]+)*") for _, _, listing in B.RECORD_SENTENCES]
    known = sorted(set(ctx.safety.tables.sentences.values()) | {B.NOT_GRADED_SENTENCE}, key=len, reverse=True)
    for r in tables["lists"].to_dict("records"):
        rest = r["caveats"]
        for sentence in sorted(fixed, key=len, reverse=True):
            rest = rest.replace(sentence, "")
        for pattern in patterns:
            rest = re.sub(pattern, "", rest)
        assert rest.strip() == "", (r["gene"], r["intervention"], rest)
        rest = r["negative_note"]
        for sentence in B.NEGATIVE_NOTES.values():
            rest = rest.replace(sentence, "")
        assert rest.strip() == ""
        rest = r["safety_sentences"]
        for sentence in known:
            rest = rest.replace(sentence, "")
        assert rest.strip() == "", (r["gene"], r["intervention"], rest)
        if r["group"] == "3" and r["rule_family"] != "donor loading":
            assert r["rule_track_record"] == ctx.rule_sentences[("drug" if r["intervention_kind"] == "approved drug" else "nutrient", r["rule"])]
    for r in tables["avoid"].to_dict("records"):
        assert r["note"][:1].isupper() and r["reason_type"] in B.REASON_PRECEDENCE, r["note"]
        assert "{" not in r["note"] and "}" not in r["note"]


def test_the_notes_follow_the_house_style_and_say_what_was_chosen():
    text = (ATLAS / B.NOTES_FILE).read_text(encoding="utf-8")
    assert B.NON_COMMERCIAL in text and EM_DASH not in text
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        assert not re.search(r"[a-z)%0-9][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"
    assert "cdg_v5_evidence_sources.csv" in text and "not yet checked" in text and "holds its header and no row" in text
    rows = json.loads((ATLAS / B.FACTS_FILE).read_text(encoding="utf-8"))["counts"]["rows_by_group"]["value"]
    assert f"Group 1 has {rows['1']} rows, group 2 has {rows['2']}, group 3 has {rows['3']} and the symptom block has {rows['4']}." in text


# ---------------------------------------------------------------------------------------------------------------------------------- determinism
def run_builder(out: Path, env_extra: dict, isolated: bool) -> None:
    env = {**{k: v for k, v in os.environ.items() if k not in ("PYTHONHASHSEED", "SOURCE_DATE_EPOCH")}, "CDG_V5_WORK": str(out.parent), **env_extra}
    command = [sys.executable, "-I" if isolated else "-s", str(ATLAS / "build_atlas_v5.py"), "--out", str(out)]
    done = subprocess.run(command, env=env, capture_output=True, text=True, cwd=REPO)
    assert done.returncode == 0, done.stderr[-800:]


def facts_without_the_stamp(path: Path) -> dict:
    return {**json.loads(path.read_text(encoding="utf-8")), "built_utc": None}


def test_the_committed_files_are_what_the_builder_writes_under_any_hash_seed(tmp_path):
    names = (*TABLE_KEYS.values(), B.NOTES_FILE)
    runs = []
    for number, (seed, isolated) in enumerate((("1", False), ("2", False), ("", True))):
        out = tmp_path / f"run{number}"
        run_builder(out, {"PYTHONHASHSEED": seed} if seed else {}, isolated)
        runs.append({name: digest(out / name) for name in (*names, B.FACTS_FILE)})
    assert runs[0] == runs[1] == runs[2], "two hash seeds, with and without -I, give the same bytes"
    assert {k: v for k, v in runs[0].items() if k != B.FACTS_FILE} == {name: digest(ATLAS / name) for name in names}, "the committed files are the output of the builder"
    assert facts_without_the_stamp(tmp_path / "run0" / B.FACTS_FILE) == facts_without_the_stamp(ATLAS / B.FACTS_FILE), "and so are the committed facts, but for the time stamp"
    assert json.loads((tmp_path / "run0" / B.FACTS_FILE).read_text(encoding="utf-8"))["built_utc"] is None, "without SOURCE_DATE_EPOCH there is no time stamp, so the bytes do not depend on the clock"


def test_the_time_stamp_is_the_only_thing_that_source_date_epoch_changes(tmp_path):
    epoch = 1795824000
    run_builder(tmp_path / "a", {"SOURCE_DATE_EPOCH": str(epoch)}, True)
    run_builder(tmp_path / "b", {"SOURCE_DATE_EPOCH": str(epoch)}, True)
    for name in (*TABLE_KEYS.values(), B.NOTES_FILE):
        assert digest(tmp_path / "a" / name) == digest(ATLAS / name) == digest(tmp_path / "b" / name), name
    stamped = json.loads((tmp_path / "a" / B.FACTS_FILE).read_text(encoding="utf-8"))
    assert stamped["built_utc"] == dt.datetime.fromtimestamp(epoch, tz=dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ") and digest(tmp_path / "a" / B.FACTS_FILE) == digest(tmp_path / "b" / B.FACTS_FILE)
    stamped["built_utc"] = None
    assert stamped == facts_without_the_stamp(ATLAS / B.FACTS_FILE)


def test_importing_the_builder_changes_nothing_in_versions_3_and_4():
    def snapshot() -> dict:
        return {str(p): p.stat().st_mtime_ns for root in (REPO / "repurposing_v3", REPO / "repurposing_v4") for p in root.rglob("*") if p.is_file() and ".venv" not in p.parts}
    before = snapshot()
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONHASHSEED", "PYTHONDONTWRITEBYTECODE")}
    code = f"import sys; sys.path.insert(0, {str(ATLAS)!r}); import build_atlas_v5; print(len(build_atlas_v5.LISTS_COLUMNS))"
    done = subprocess.run([sys.executable, "-I", "-c", code], env=env, capture_output=True, text=True, cwd=REPO)
    assert done.returncode == 0 and done.stdout.strip() == "36", done.stderr[-500:]
    after = snapshot()
    assert before == after, sorted(set(after) ^ set(before))[:5] or [p for p in before if before[p] != after[p]][:5]


# ---------------------------------------------------------------------------------------------------------------------------------- the choices of the builder, on small synthetic tables
def synthetic(rows: list[dict], basis: str = B.BASIS_CURATED) -> pd.DataFrame:
    frame = pd.DataFrame([{**{c: "" for c in C.COLUMNS}, **r} for r in rows], columns=list(C.COLUMNS))
    frame["evidence_basis_of_row"] = basis
    return frame


def ev(row_id: str, gene: str, item: str, **kw) -> dict:
    base = {"consolidated_row_id": row_id, "gene": gene, "intervention_as_written": item, "design": "case report or small series", "direction": "benefit", "scope": "cause", "kind": "approved drug",
            "negative_evidence_type": "none", "e_level_derived": "E4", "outcome_kind": "clinical", "from_curated_truth_set": "False", "matches_curated_truth_pair": "False", "needs_regrade": "False"}
    return {**base, **kw}


def build_from(ctx, rows: list[dict], basis: str = B.BASIS_CURATED, graded_rows: list[dict] | None = None) -> B.Result:
    frames = [synthetic(rows, basis)] + ([synthetic(graded_rows, B.BASIS_GRADED)] if graded_rows else [])
    used = [{"name": "synthetic", "path": "synthetic", "basis": basis, "rows": len(rows), "sha256": ""}]
    return B.build_tables(ctx, pd.concat(frames, ignore_index=True), used, scorecard=B.load_scorecard(path=Path("no_such_file"), marker=Path("no_such_marker")))


def table_row(result: B.Result, gene: str, form: str, name: str, group: str | None = None) -> dict | None:
    part = result.lists[(result.lists["gene"] == gene) & (result.lists["disease_form"] == form) & (result.lists["intervention"] == name)]
    if group:
        part = part[part["group"] == group]
    return part.iloc[0].to_dict() if len(part) else None


def test_evidence_of_one_form_never_appears_under_the_other_form_of_the_gene(ctx):
    forms = {u.form for u in ctx.units if u.gene == "ALG8"}
    assert forms == {"ALG8-CDG(ar)", "ALG8-CDG(ad)"}
    result = build_from(ctx, [
        ev("S1", "ALG8", "empagliflozin", library_id="T4:07432", form="recessive", form_label="ALG8-CDG(ar)", record_ids="12345678", library_track="drug"),
        ev("S2", "ALG8", "metformin", library_id="T4:12723", form="dominant", form_label=""),
        ev("S3", "ALG8", "pyridostigmine", library_id="T4:09562", form="not_resolved", form_label="")])
    assert table_row(result, "ALG8", "ALG8-CDG(ar)", "empagliflozin") and not table_row(result, "ALG8", "ALG8-CDG(ad)", "empagliflozin")
    assert table_row(result, "ALG8", "ALG8-CDG(ad)", "metformin") and not table_row(result, "ALG8", "ALG8-CDG(ar)", "metformin"), "a class without a label goes to the form of that class"
    both = [table_row(result, "ALG8", f, "pyridostigmine") for f in sorted(forms)]
    assert all(both) and all(B.CAVEATS["form_unresolved"] in r["caveats"] for r in both), "a row that names no form goes to every form, with the caveat"
    assert B.CAVEATS["form_unresolved"] not in table_row(result, "ALG8", "ALG8-CDG(ar)", "empagliflozin")["caveats"]


def test_a_gene_with_one_form_takes_evidence_with_an_unresolved_or_a_mismatched_class_and_says_so_only_for_a_mismatch(ctx):
    result = build_from(ctx, [ev("S1", "MPI", "empagliflozin", library_id="T4:07432", form="not_resolved", form_label=""), ev("S2", "MPI", "metformin", library_id="T4:12723", form="dominant", form_label="")])
    assert B.CAVEATS["form_unresolved"] not in table_row(result, "MPI", "MPI-CDG", "empagliflozin")["caveats"]
    assert B.CAVEATS["form_unmatched"] in table_row(result, "MPI", "MPI-CDG", "metformin")["caveats"]


def test_an_open_scope_is_read_from_the_pair_or_from_the_model_and_a_patient_row_with_none_reaches_no_group(ctx):
    rows = [
        ev("A1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", scope="cause", record_ids="11111111"),
        ev("A2", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", scope="", design="cohort of 5 or more", e_level_derived="E5", record_ids="22222222"),
        ev("B1", "PGM1", "metformin", library_id="T4:12723", form_label="PGM1-CDG", form="recessive", scope="", design="patient cells or disease model", e_level_derived="E3", outcome_kind="cellular"),
        ev("C1", "CAD", "pyridostigmine", library_id="T4:09562", form_label="CAD-CDG", form="recessive", scope="", record_ids="33333333"),
        ev("D1", "GALE", "albuterol", library_id="T4:06882", form_label="GALE-CDG", form="not_resolved", scope="symptom", design="", e_level_derived="")]
    result = build_from(ctx, rows)
    inherited = table_row(result, "MPI", "MPI-CDG", "empagliflozin")
    assert inherited["group"] == "1" and inherited["evidence_level"] == "E5" and inherited["study_design"] == "cohort of 5 or more" and inherited["evidence_records"] == "PMID:11111111;PMID:22222222"
    model = table_row(result, "PGM1", "PGM1-CDG", "metformin")
    assert model["group"] == "2" and model["scope"] == B.CAUSE and B.CAVEATS["scope_model_read"] in model["caveats"]
    assert result.lists[result.lists["gene"].isin(["CAD", "GALE"]) & result.lists["group"].isin(["1", "2", "4"])].empty, "no evidence group holds them"
    unplaced = result.facts["counts"]["evidence_pairs_not_placed"]["value"]
    assert any(t.startswith("CAD|CAD-CDG|") for t in unplaced["patient evidence with an open scope"]) and any(t.startswith("GALE|GALE-CDG|") for t in unplaced["symptom evidence with no study design"])


def test_a_row_of_group_2_whose_outcome_is_clinical_says_that_the_outcome_was_measured_in_an_animal_model_and_no_other_row_says_it(ctx):
    sentence = B.CAVEATS["animal_model"]
    assert sentence == "The clinical outcome was measured in an animal model, not in people."

    def model(row_id, outcome, record="11111111", **kw):
        return ev(row_id, "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", design="patient cells or disease model", e_level_derived="E3",
                  outcome_kind=outcome, record_ids=record, **{"scope": "cause", **kw})
    for outcome in ("clinical", "cellular", "biochemical", "none"):
        row = table_row(build_from(ctx, [model("A1", outcome)]), "MPI", "MPI-CDG", "empagliflozin")
        assert row["group"] == "2" and row["outcome_kind"] == outcome and (sentence in row["caveats"]) == (outcome == "clinical"), outcome
        assert row["caveats"].count(sentence) <= 1
    # the sentence comes after the one about the scope of a model row, and before the sentence about a record that no script checked
    open_scope = table_row(build_from(ctx, [model("A1", "clinical", scope="")]), "MPI", "MPI-CDG", "empagliflozin")
    assert open_scope["caveats"].index(B.CAVEATS["scope_model_read"]) < open_scope["caveats"].index(sentence)
    # the outcome kind of the row is the one that the row shows: a pair whose first row is a cell experiment and whose second row is an animal one is a cell row
    pair = build_from(ctx, [model("A1", "cellular"), model("A2", "clinical", record="22222222")])
    assert table_row(pair, "MPI", "MPI-CDG", "empagliflozin")["outcome_kind"] == "cellular" and sentence not in table_row(pair, "MPI", "MPI-CDG", "empagliflozin")["caveats"]
    # a row in patients with a clinical outcome, in the symptom block or in group 1, is not an animal row, and the function keeps its old call
    patients = [ev("P1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", scope="cause", record_ids="11111111"),
                ev("P2", "MPI", "metformin", library_id="T4:12723", form_label="MPI-CDG", form="recessive", scope="symptom", record_ids="22222222")]
    built = build_from(ctx, patients)
    assert {table_row(built, "MPI", "MPI-CDG", n)["group"] for n in ("empagliflozin", "metformin")} == {"1", "4"}
    assert all(sentence not in table_row(built, "MPI", "MPI-CDG", n)["caveats"] for n in ("empagliflozin", "metformin"))
    support = [{"form_caveat": "", "scope_basis": "stated", "design_basis": "", "regrade": []}]
    assert sentence not in B.evidence_caveats(support, 2, ["PMID:1"], {"PMID:1": "checked"}, "", [])
    assert sentence in B.evidence_caveats(support, 2, ["PMID:1"], {"PMID:1": "checked"}, "", [], outcome_kind="clinical")
    assert sentence not in B.evidence_caveats(support, 1, ["PMID:1"], {"PMID:1": "checked"}, "", [], outcome_kind="clinical")


ANIMALS = re.compile(r"\b(mouse|mice|rat|rats|zebrafish|drosophila|fly|flies|worm|worms|elegans|chicken|chickens|broiler|broilers)\b", re.IGNORECASE)
PATIENT_CELLS = re.compile(r"patient|fibroblast|ipsc|organoid|lymphoblast|myoblast|biops", re.IGNORECASE)


def test_the_ten_rows_of_group_2_with_a_clinical_outcome_are_animal_models_and_carry_the_sentence_and_no_other_row_does(tables):
    lists = tables["lists"]
    sentence = B.CAVEATS["animal_model"]
    flagged = lists[lists["caveats"].str.contains(sentence, regex=False)]
    clinical = lists[(lists["group"] == "2") & (lists["outcome_kind"] == "clinical")]
    assert set(flagged.index) == set(clinical.index) and len(flagged) == 10 and set(flagged["group"]) == {"2"}, "the sentence is on the rows of group 2 whose outcome is clinical, and on no other row"
    assert all(cell.count(sentence) == 1 for cell in flagged["caveats"])
    assert sorted(zip(flagged["gene"], flagged["intervention"])) == [
        ("FCSK", "GDP-L-fucose"), ("FCSK", "human FCSK gene"), ("FKRP", "engineered satellite cells"), ("GMPPA", "dietary mannose restriction"), ("GMPPB", "AAV-mediated GMPPB gene replacement"),
        ("GNPTAB", "AAV2/8-GNPTAB"), ("GNPTAB", "zoledronic acid"), ("NGLY1", "GS-100"), ("OGT", "GlcNAc supplementation"), ("PIGO", "AAV-based gene therapy")]
    # the check that the rule is right for the real rows: nine of them name an animal in the variants or in the quote of the row, none names patient cells, and the tenth (GS-100 for NGLY1,
    # `Ngly1 -/-`) names the animal in its record only (PMID 40687377: Ngly1 -/- rats), which the builder does not hold
    names_animal = flagged[[bool(ANIMALS.search(v + " " + q)) for v, q in zip(flagged["variants_concerned"], flagged["evidence_quote"])]]
    assert len(names_animal) == 9 and set(flagged["intervention"]) - set(names_animal["intervention"]) == {"GS-100"}
    assert not [r for r in flagged.to_dict("records") if PATIENT_CELLS.search(r["variants_concerned"])], "no flagged row names patient cells"
    assert flagged[flagged["intervention"] == "GS-100"].iloc[0]["variants_concerned"] == "Ngly1 -/-"
    # the other 87 rows of group 2 have a biochemical or a cellular outcome, and the sentence is not about them
    others = lists[(lists["group"] == "2") & (lists["outcome_kind"] != "clinical")]
    assert len(others) == 87 and set(others["outcome_kind"]) == {"biochemical", "cellular"}


def test_a_symptom_treatment_in_genotyped_patients_is_a_separate_block_that_comes_last_and_is_graded_as_a_symptom_row(ctx):
    result = build_from(ctx, [ev("S1", "GFPT1", "pyridostigmine", library_id="T4:09562", form_label="GFPT1-CDG", form="recessive", scope="symptom", record_ids="31415926"),
                              ev("S2", "ALG14", "albuterol", library_id="T4:06882", form_label="ALG14-CDG", form="recessive", scope="symptom")])
    row = table_row(result, "GFPT1", "GFPT1-CDG", "pyridostigmine")
    assert row["group"] == "4" and row["scope"] == B.SYMPTOM and row["group_label"] == B.GROUP_LABELS[4] and row["evidence_level"] == "E4" and row["rank_in_group"] == "1"
    gfpt1 = result.lists[(result.lists["gene"] == "GFPT1") & (result.lists["disease_form"] == "GFPT1-CDG")]
    assert list(gfpt1["group"]) == sorted(gfpt1["group"]) and gfpt1.iloc[-1]["group"] == "4" and (gfpt1["group"] == "3").any(), "the block comes after the predicted leads and is never mixed into them"
    expected = grade_v5.grade("T4:09562", "GFPT1", "GFPT1-CDG", "symptom", "evidence", track="drug", tables=ctx.safety.tables)
    assert row["safety_grade"] == expected.grade and set(expected.reasons) <= set(B.split_cell(row["safety_reasons"]))
    genes = result.genes.set_index("gene")
    assert genes.loc["ALG14", "n_symptom"] == "1" and genes.loc["ALG14", "status_statement"] == B.STATUS_STATEMENTS["symptom"]
    assert genes.loc["GFPT1", "n_symptom"] == "1" and genes.loc["GFPT1", "status_statement"].startswith(B.STATUS_STATEMENTS["group3"]), "the symptom block never counts as a treatment of the cause"
    assert genes.loc["ALG14", "first_group1"] == genes.loc["ALG14", "first_group2"] == genes.loc["ALG14", "first_group3"] == ""


def test_evidence_that_the_groups_module_leaves_out_is_listed_in_the_facts_by_its_reason(ctx):
    result = build_from(ctx, [
        ev("M1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", direction="mixed", scope=""),
        ev("N1", "PGM1", "metformin", library_id="T4:12723", form_label="PGM1-CDG", form="recessive", direction="no benefit", design="trial with results"),
        ev("R1", "CAD", "pyridostigmine", library_id="T4:09562", form_label="CAD-CDG", form="recessive", design="trial without results", direction="not stated", scope="", e_level_derived="E4")])
    unplaced = result.facts["counts"]["evidence_pairs_not_placed"]["value"]
    assert list(unplaced) == sorted(B.NOT_PLACED_KINDS, key=list(unplaced).index) and set(unplaced) == set(B.NOT_PLACED_KINDS)
    no_benefit = unplaced["no-benefit evidence without a typed negative reason"]
    assert any(t.startswith("PGM1|PGM1-CDG|") for t in no_benefit) and not any(t.startswith("MPI|") for t in no_benefit), "mixed counts as benefit and is not listed as no benefit"
    assert any(t.startswith("MPI|MPI-CDG|") for t in unplaced["patient evidence with an open scope"]), "a mixed patient row waits for its scope like a benefit row"
    assert any(t.startswith("CAD|CAD-CDG|") for t in unplaced["registered trial without results"])
    assert result.lists[result.lists["gene"].isin(["MPI", "PGM1", "CAD"]) & result.lists["group"].isin(["1", "2", "4"])].empty


def test_a_mixed_direction_earns_its_group_with_a_note_and_the_negative_type_conflicting_is_an_avoid_row_in_no_group(ctx):
    result = build_from(ctx, [
        ev("X1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", direction="mixed", record_ids="11111111"),
        ev("X2", "PGM1", "metformin", library_id="T4:12723", form_label="PGM1-CDG", form="recessive", direction="mixed", record_ids="22222222"),
        ev("X3", "PGM1", "metformin", library_id="T4:12723", form_label="PGM1-CDG", form="recessive", direction="benefit", record_ids="33333333"),
        ev("X4", "CAD", "pyridostigmine", library_id="T4:09562", form_label="CAD-CDG", form="recessive", direction="mixed", negative_evidence_type="conflicting", record_ids="44444444"),
        ev("X5", "ALG14", "albuterol", library_id="T4:06882", form_label="ALG14-CDG", form="recessive", design="patient cells or disease model", direction="mixed", e_level_derived="E3", outcome_kind="cellular"),
        ev("X6", "GALE", "albuterol", library_id="T4:06882", form_label="GALE-CDG", form="not_resolved", direction="benefit", negative_evidence_type="conflicting", record_ids="55555555")])
    note = B.NEGATIVE_NOTES["mixed results"]
    only_mixed = table_row(result, "MPI", "MPI-CDG", "empagliflozin")
    assert only_mixed["group"] == "1" and only_mixed["direction"] == "mixed" and only_mixed["negative_note"] == note and only_mixed["conflicting_evidence"] == "False"
    partly = table_row(result, "PGM1", "PGM1-CDG", "metformin")
    assert partly["group"] == "1" and partly["direction"] == "benefit" and partly["negative_note"] == note and partly["evidence_records"] == "PMID:22222222;PMID:33333333"
    model = table_row(result, "ALG14", "ALG14-CDG", "albuterol")
    assert model["group"] == "2" and model["direction"] == "mixed" and model["negative_note"] == note
    for gene, item in (("CAD", "pyridostigmine"), ("GALE", "albuterol")):
        conflict = result.avoid[(result.avoid["gene"] == gene) & (result.avoid["intervention"] == item)]
        assert list(conflict["reason_type"]) == ["conflicting evidence"] and conflict.iloc[0]["note"].startswith("Sources disagree about"), gene
        assert result.lists[(result.lists["gene"] == gene) & (result.lists["intervention"] == item) & result.lists["group"].isin(["1", "2", "4"])].empty, "a conflict is in no group"
    assert list(result.avoid[result.avoid["gene"] == "CAD"]["evidence_records"]) == ["PMID:44444444"]
    assert B.NEGATIVE_NOTES["mixed results"] in B.NEGATIVE_NOTES.values() and EM_DASH not in note


def test_an_avoid_row_cites_the_records_of_the_rows_of_its_pair_that_found_no_benefit_or_harm(ctx):
    result = build_from(ctx, [
        ev("F1", "MAGT1", "magnesium", unmapped_id="name:magnesium", item_key="name:magnesium", form_label="MAGT1-CDG", form="X-linked", kind="nutrient", design="trial with results", direction="no benefit",
           negative_evidence_type="futility in a controlled trial", record_ids="55555555;NCT01234567"),
        ev("F2", "MAGT1", "magnesium", unmapped_id="name:magnesium", item_key="name:magnesium", form_label="MAGT1-CDG", form="X-linked", kind="nutrient", design="patient cells or disease model", direction="no benefit",
           e_level_derived="E3", record_ids="66666666"),
        ev("F3", "MAGT1", "magnesium", unmapped_id="name:magnesium", item_key="name:magnesium", form_label="MAGT1-CDG", form="X-linked", kind="nutrient", design="mechanism only", direction="no benefit",
           e_level_derived="E2", record_ids="77777777")])
    avoid = result.avoid[result.avoid["gene"] == "MAGT1"]
    assert len(avoid) == 1 and avoid.iloc[0]["reason_type"] == "futility in a controlled trial"
    assert avoid.iloc[0]["evidence_records"] == "NCT:NCT01234567;PMID:55555555;PMID:66666666", "the trial, and the record of the model row; a mechanism-only row is not a result"
    assert result.lists[result.lists["gene"] == "MAGT1"][lambda f: f["group"].isin(["1", "2", "4"])].empty


def test_typed_negative_evidence_makes_an_avoid_pair_and_with_benefit_a_conflict_and_notes_stay_notes(ctx):
    result = build_from(ctx, [
        ev("H1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", direction="no benefit", negative_evidence_type="harm", record_ids="44444444"),
        ev("F1", "PGM1", "metformin", library_id="T4:12723", form_label="PGM1-CDG", form="recessive", design="trial with results", direction="no benefit", negative_evidence_type="futility in a controlled trial",
           record_ids="55555555", quote="A short quote that a script found in the record."),
        ev("X1", "CAD", "pyridostigmine", library_id="T4:09562", form_label="CAD-CDG", form="recessive"),
        ev("X2", "CAD", "pyridostigmine", library_id="T4:09562", form_label="CAD-CDG", form="recessive", direction="harm", negative_evidence_type="harm", record_ids="66666666"),
        ev("N1", "GALE", "albuterol", library_id="T4:06882", form_label="GALE-CDG", form="not_resolved", negative_evidence_type="non-response in some patients")])
    avoid = result.avoid[result.avoid["gene"].isin(["MPI", "PGM1", "CAD"])]
    assert {(r.gene, r.reason_type) for r in avoid.itertuples()} == {("MPI", "harm"), ("PGM1", "futility in a controlled trial"), ("CAD", "conflicting evidence")}
    assert avoid[avoid["gene"] == "PGM1"].iloc[0]["evidence_quote"] == "A short quote that a script found in the record."
    assert avoid[avoid["gene"] == "MPI"].iloc[0]["evidence_records"] == "PMID:44444444"
    assert result.lists[result.lists["gene"].isin(["MPI", "PGM1", "CAD"]) & result.lists["group"].isin(["1", "2", "4"])].empty, "a pair that is an avoid pair or a conflict is in no group"
    kept = table_row(result, "GALE", "GALE-CDG", "albuterol")
    assert kept["group"] == "1" and kept["negative_note"] == B.NEGATIVE_NOTES["non-response in some patients"]


def test_aliases_pool_under_one_key_and_a_pair_is_one_row(ctx):
    drug_groups: dict = {}
    for tid, meta in ctx.catalog.drug_meta.items():
        if meta["eligible"] and tid not in ctx.catalog.group_of:
            drug_groups.setdefault(meta["group_key"], []).append(tid)
    salts = next(sorted(ids) for _, ids in sorted(drug_groups.items()) if len(ids) >= 2 and len({ctx.catalog.library_name(i) for i in ids}) >= 2)
    result = build_from(ctx, [ev("P1", "MPI", ctx.catalog.library_name(salts[0]), library_id=salts[0], form_label="MPI-CDG", form="recessive", record_ids="11111111"),
                              ev("P2", "MPI", ctx.catalog.library_name(salts[1]), library_id=salts[1], form_label="MPI-CDG", form="recessive", record_ids="22222222")])
    mpi = result.lists[result.lists["gene"] == "MPI"]
    assert len(mpi) == 1 and mpi.iloc[0]["evidence_records"] == "PMID:11111111;PMID:22222222", "two forms of one drug are one pair"
    sugar = "EQ4:EQ:sugar:D-galactose"
    rows = [ev("G1", "PGM1", "galactose", library_id="T4:11906", form_label="PGM1-CDG", form="recessive", kind="nutrient"),
            ev("G2", "PGM1", "D-galactose", library_id="T4:11904", equivalence_group=sugar, form_label="PGM1-CDG", form="recessive", kind="nutrient"),
            ev("G3", "PGM1", "D-galactose", library_id="", equivalence_group=sugar, form_label="PGM1-CDG", form="recessive", kind="nutrient")]
    pgm1 = build_from(ctx, rows).lists
    pgm1 = pgm1[pgm1["gene"] == "PGM1"]
    assert list(pgm1["intervention"]) == ["D-galactose"] and pgm1.iloc[0]["library_id"] == "T4:11906" or len(pgm1) == 1, "an equivalence group is one item with a name that a reader knows"
    assert ctx.catalog.key_of("T4:11906") == ctx.catalog.key_of("T4:11904") == sugar


def test_two_different_items_with_one_name_are_told_apart_so_that_a_gene_and_form_has_one_row_per_name(ctx):
    by_name: dict = {}
    for tid in list(ctx.catalog.drug_name) + list(ctx.catalog.nutrient_name):
        by_name.setdefault(B.reader_name(ctx.catalog.name_of(tid)), {}).setdefault(ctx.catalog.key_of(tid), tid)
    name, ids = next((n, sorted(v.values())) for n, v in sorted(by_name.items()) if len(v) > 1)
    result = build_from(ctx, [ev("T1", "MPI", name, library_id=ids[0], form_label="MPI-CDG", form="recessive"), ev("T2", "MPI", name, library_id=ids[1], form_label="MPI-CDG", form="recessive")])
    mpi = result.lists[(result.lists["gene"] == "MPI") & (result.lists["group"] == "1")]
    assert len(mpi) == 2 and mpi["intervention"].str.casefold().is_unique and result.lists.duplicated(["gene", "disease_form", "intervention"]).sum() == 0
    assert sorted(mpi["intervention"]) == sorted([name, f"{name} ({ids[1]})"]) or sorted(mpi["intervention"]) == sorted([name, f"{name} ({ids[0]})"])
    assert result.facts["counts"]["names_made_distinct"]["value"] == 1
    assert B.name_the_pairs_apart([{"g": "A", "f": "B", "n": "x", "i": "1"}, {"g": "A", "f": "B", "n": "X", "i": "2"}, {"g": "A", "f": "C", "n": "x", "i": "3"}], "n", "i", ("g", "f")) == 1


def test_a_donor_disqualified_pair_with_evidence_stays_in_its_group_with_a_note_and_makes_no_avoid_row(ctx):
    result = build_from(ctx, [ev("D1", "GALK1", "D-galactose", library_id="T4:11906", equivalence_group="EQ4:EQ:sugar:D-galactose", form_label="GALK1-CDG", form="not_resolved", kind="nutrient")])
    row = table_row(result, "GALK1", "GALK1-CDG", "D-galactose")
    assert row and row["group"] == "1" and B.CAVEATS["donor_override"].split("{")[0] in row["caveats"]
    assert result.avoid[result.avoid["gene"] == "GALK1"].empty
    assert result.facts["counts"]["predicted_stages"]["value"]["donor-disqualified pairs that stay in an evidence group (noted on the row)"] == 1


def test_an_item_outside_the_libraries_is_s3_with_the_fixed_sentence_and_a_combination_takes_the_worst_grade(ctx):
    result = build_from(ctx, [ev("O1", "MPI", "lithium", library_id="T4:11708", form_label="MPI-CDG", form="recessive"),
                              ev("O2", "PGM1", "something unmapped", unmapped_id="name:something unmapped", item_key="name:something unmapped", form_label="PGM1-CDG", form="recessive", kind="nutrient"),
                              ev("C1", "CAD", "manganese;D-galactose", item_key="combo:EQ4:EQ:metal:manganese+EQ4:EQ:sugar:D-galactose", combination_components="EQ4:EQ:metal:manganese;EQ4:EQ:sugar:D-galactose",
                                 kind="combination", form_label="CAD-CDG", form="recessive")])
    for gene, form, name in (("MPI", "MPI-CDG", "lithium"), ("PGM1", "PGM1-CDG", "something unmapped")):
        row = table_row(result, gene, form, name)
        assert row["safety_grade"] == "S3" and row["safety_reasons"] == B.NOT_GRADED_CODE and row["safety_sentences"] == B.NOT_GRADED_SENTENCE
        assert row["label_ids"] == B.NOT_GRADED_STATE == "not graded", "the state of an item that was not graded"
    combo = table_row(result, "CAD", "CAD-CDG", "manganese plus D-galactose")
    assert combo["safety_grade"] == "S3" and curated.HAZARD["manganese"] in combo["safety_sentences"] and combo["intervention_kind"] == "combination"
    assert "EXCL_SKELETON_ONLY" not in combo["safety_reasons"], "the components of a combination of nutrients are graded as nutrients"
    assert combo["library_id"] == "T4:08450+T4:11906"


def test_the_number_treated_comes_from_the_strongest_records_only(ctx):
    strong = dict(design="guideline or consensus", e_level_derived="E5", library_id="T4:07432", form_label="MPI-CDG", form="recessive")
    weak = dict(design="case report or small series", e_level_derived="E4", library_id="T4:07432", form_label="MPI-CDG", form="recessive")
    none_stated = build_from(ctx, [ev("N1", "MPI", "empagliflozin", **strong), ev("N2", "MPI", "empagliflozin", n_treated="1", **weak)])
    assert table_row(none_stated, "MPI", "MPI-CDG", "empagliflozin")["number_treated"] == "", "a number from a weaker record describes another study"
    stated = build_from(ctx, [ev("N1", "MPI", "empagliflozin", n_treated="7", **strong), ev("N2", "MPI", "empagliflozin", n_treated="1", **weak)])
    assert table_row(stated, "MPI", "MPI-CDG", "empagliflozin")["number_treated"] == "7"


def test_the_kind_of_an_item_is_the_least_approved_reading_and_an_unknown_kind_is_said_so(ctx):
    result = build_from(ctx, [ev("K1", "MPI", "hydroxypropyl-beta-cyclodextrin", library_id="T4:07487", form_label="MPI-CDG", form="recessive", kind="approved drug"),
                              ev("K2", "MPI", "hydroxypropyl-beta-cyclodextrin", library_id="T4:07487", form_label="MPI-CDG", form="recessive", kind="investigational"),
                              ev("K3", "PGM1", "unlisted thing", unmapped_id="name:unlisted thing", item_key="name:unlisted thing", form_label="PGM1-CDG", form="recessive", kind="")])
    known = table_row(result, "MPI", "MPI-CDG", "hydroxypropyl-beta-cyclodextrin")
    assert known["intervention_kind"] == "investigational" and known["approval_status"] == B.APPROVAL_INVESTIGATIONAL
    unknown = table_row(result, "PGM1", "PGM1-CDG", "unlisted thing")
    assert unknown["intervention_kind"] == B.UNKNOWN_KIND and B.CAVEATS["kind_unknown"] in unknown["caveats"]


def test_a_quote_over_25_words_a_retired_identifier_and_an_identifier_of_another_kind_are_not_cited(ctx):
    result = build_from(ctx, [ev("Q1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", quote=" ".join(["word"] * 26), record_ids="23887874;PMC6898207;PPR123;NCT01234567;98765"),
                              ev("Q2", "PGM1", "metformin", library_id="T4:12723", form_label="PGM1-CDG", form="recessive", quote=" ".join(["word"] * 25), record_ids="PMID:42;NCT:NCT07654321")])
    first, second = table_row(result, "MPI", "MPI-CDG", "empagliflozin"), table_row(result, "PGM1", "PGM1-CDG", "metformin")
    assert first["evidence_quote"] == "" and first["evidence_records"] == "NCT:NCT01234567;PMID:98765"
    assert second["evidence_quote"] == " ".join(["word"] * 25) and second["evidence_records"] == "NCT:NCT07654321;PMID:42"
    assert result.facts["counts"]["evidence_rows_set_aside"]["value"]["identifiers that are neither PMID nor NCT, or are retired (not cited)"] == 3
    assert B.typed_record_ids("PMID:0123;1234567890;12345") == (["PMID:12345"], ["PMID:0123", "1234567890"])


def test_a_record_is_checked_only_when_a_script_says_so_and_the_worst_mark_wins(ctx):
    checked = {("PMID", "21290786"): ("2011", "A title")}
    assert B.record_state("PMID:21290786", "", checked) == "checked" and B.record_state("PMID:1", "", checked) == B.CHECK_NOT_YET and B.record_state("PMID:1", "checked", checked) == "checked"
    assert B.record_state("PMID:21290786", "not found", checked) == "not found" and B.record_state("NCT:NCT01234567", "retracted", checked) == "retracted"
    assert B.record_state("PMID:1", "title mismatch", checked) == "title mismatch"
    marks: dict = {}
    for new in ({"PMID:1": "checked"}, {"PMID:1": "title mismatch"}, {"PMID:1": "not found"}, {"PMID:2": "checked"}):
        B.merge_marks(marks, new)
    assert marks == {"PMID:1": "not found", "PMID:2": "checked"}
    assert B.record_marks("21290786=checked;NCT01234567=retracted;PMC1=checked;99=") == {"PMID:21290786": "checked", "NCT:NCT01234567": "retracted"}
    result = build_from(ctx, [ev("M1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", record_ids="21290786;777", record_marks="21290786=checked")])
    assert B.CAVEATS["unchecked_records"] in table_row(result, "MPI", "MPI-CDG", "empagliflozin")["caveats"]
    assert dict(zip(result.sources["record_id"], result.sources["check_result"])) == {"21290786": "checked", "777": B.CHECK_NOT_YET}
    only = build_from(ctx, [ev("M2", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", record_ids="21290786", record_marks="21290786=checked")])
    assert B.CAVEATS["unchecked_records"] not in table_row(only, "MPI", "MPI-CDG", "empagliflozin")["caveats"]


def test_the_graded_harvest_is_used_when_its_file_exists_and_the_facts_say_which_sources_were_used(ctx, tmp_path):
    # the loader is tested on synthetic tables and explicit paths, so it does not matter whether the real graded harvest exists
    curated_rows = [ev("C1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", record_ids="11111111")]
    graded_rows = [ev("G1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", record_ids="22222222", design="cohort of 5 or more", e_level_derived="E5"),
                   ev("G2", "MAGT1", "magnesium(2+)", library_id="T4:04846", form_label="MAGT1-CDG", form="X-linked", kind="nutrient", design="trial with results", direction="no benefit",
                      negative_evidence_type="futility in a controlled trial", record_ids="NCT01234567", e_level_derived="E4")]
    path = tmp_path / "evidence_graded_v5.csv.gz"
    synthetic(graded_rows, "x").drop(columns=["evidence_basis_of_row"]).to_csv(path, index=False, compression="gzip")
    frame, used = B.load_evidence(B.CONSOLIDATED, path)
    assert [u["name"] for u in used] == [B.CONSOLIDATED.name, B.CURATED_ADDITIONS.name, path.name] and [u["basis"] for u in used] == [B.BASIS_CURATED, B.BASIS_CURATED, B.BASIS_GRADED]
    assert used[2]["rows"] == 2 and used[2]["sha256"] == digest(path) and used[1]["sha256"] == digest(ADDITIONS)
    assert set(frame["evidence_basis_of_row"]) == {B.BASIS_CURATED, B.BASIS_GRADED} and len(frame) == N_CONSOLIDATED + N_ADDITIONS + 2
    again, only = B.load_evidence(B.CONSOLIDATED, tmp_path / "missing.csv.gz")
    assert len(only) == 2 and len(again) == N_CONSOLIDATED + N_ADDITIONS, "no graded file: the curated records and the curated additions only"
    bare, one = B.load_evidence(B.CONSOLIDATED, None, additions=None)
    assert len(one) == 1 and len(bare) == N_CONSOLIDATED, "no additions and no graded file: the curated records of version 3 only"
    result = build_from(ctx, curated_rows, graded_rows=graded_rows)
    row = table_row(result, "MPI", "MPI-CDG", "empagliflozin")
    assert row["evidence_basis"] == B.BASIS_BOTH and row["evidence_level"] == "E5" and row["study_design"] == "cohort of 5 or more" and row["evidence_records"] == "PMID:11111111;PMID:22222222"
    magnesium = result.avoid[result.avoid["gene"] == "MAGT1"]
    assert len(magnesium) == 1 and magnesium.iloc[0]["reason_type"] == "futility in a controlled trial" and magnesium.iloc[0]["evidence_records"] == "NCT:NCT01234567"
    graded_only = build_from(ctx, [], graded_rows=graded_rows[:1])
    assert table_row(graded_only, "MPI", "MPI-CDG", "empagliflozin")["evidence_basis"] == B.BASIS_GRADED
    broken = tmp_path / "broken.csv.gz"
    synthetic(graded_rows, "x").drop(columns=["evidence_basis_of_row", "quote"]).to_csv(broken, index=False, compression="gzip")
    with pytest.raises(ValueError, match="lacks the columns"):
        B.load_evidence(B.CONSOLIDATED, broken)
    stamped = B.build_facts(ctx, result, [{"name": "a", "path": "a", "basis": B.BASIS_CURATED, "rows": 1, "sha256": ""}, {"name": "b", "path": "b", "basis": B.BASIS_GRADED, "rows": 2, "sha256": ""}], Counter(), {}, {})
    assert stamped["graded_harvest"]["used"] is True and [s["name"] for s in stamped["evidence_sources_used"]] == ["a", "b"]


# the eight rows that the brief of 30 Nov 2026 names, and no other: (gene, item, design, direction, outcome kind, negative type, records)
BRIEF = [
    ("MAGT1", "magnesium", "trial with results", "no benefit", "biochemical", "futility in a controlled trial", "34655400;NCT02496676"),
    ("MAGT1", "magnesium", "patient cells or disease model", "no benefit", "", "none", "35182234"),
    ("GALE", "galactose", "guideline or consensus", "harm", "", "documented mechanistic reason", "21290786"),
    ("GALE", "lactose", "guideline or consensus", "harm", "", "documented mechanistic reason", "21290786"),
    ("GALM", "lactose", "case report or small series", "harm", "", "harm", "38762772"),
    ("GALM", "galactose", "case report or small series", "harm", "", "harm", "38762772"),
    ("GALT", "galactose", "guideline or consensus", "harm", "", "documented mechanistic reason", "20301691"),
    ("GALT", "lactose", "guideline or consensus", "harm", "", "documented mechanistic reason", "20301691"),
]
# the four rows that the second reading of 1 Dec 2026 added after reading the records: the phase 3 trial of aceneuramic acid, the registered trial of palovarotene (one row for each form that cites
# it) and the registered trial of acetazolamide, which the registry does not call futile and which therefore has the negative type none
SECOND_READING = [
    ("GNE", "aceneuramic acid", "trial with results", "no benefit", "clinical", "futility in a controlled trial", "31036580"),
    ("EXT1", "palovarotene", "trial with results", "no benefit", "clinical", "futility in a controlled trial", "NCT03442985"),
    ("EXT2", "palovarotene", "trial with results", "no benefit", "clinical", "futility in a controlled trial", "NCT03442985"),
    ("PMM2", "acetazolamide", "trial with results", "no benefit", "clinical", "none", "NCT04679389"),
]
SECOND_READING_SCOPES = ["cause", "", "", "symptom"]      # the registry says nothing of the aim of palovarotene (the curated rows of version 3 leave it open); acetazolamide is aimed at ataxia, a symptom


def test_the_curated_additions_file_holds_the_eight_rows_of_the_brief_and_the_four_rows_of_the_second_reading_in_the_columns_of_the_evidence_table(ctx):
    frame = pd.read_csv(ADDITIONS, dtype=str, keep_default_na=False)
    assert list(frame.columns) == list(C.COLUMNS) and len(frame) == N_ADDITIONS == len(BRIEF) + len(SECOND_READING)
    assert list(zip(frame["gene"], frame["intervention_as_written"], frame["design"], frame["direction"], frame["outcome_kind"], frame["negative_evidence_type"], frame["record_ids"])) == BRIEF + SECOND_READING
    assert set(frame["source_file"]) == {"curated_additions_v5.csv"} and list(frame["scope"]) == ["cause"] * len(BRIEF) + SECOND_READING_SCOPES, "the scope of each row"
    assert set(frame["quote"][:len(BRIEF)]) == {""}, "the brief gave no quote, and no quote that the sources do not hold was written"
    for quote in frame["quote"][len(BRIEF):]:
        assert quote and len(quote.split()) <= B.MAX_QUOTE_WORDS and EM_DASH not in quote, "a row of the second reading has a quote of at most 25 words (the verification script finds it in the record)"
    assert set(frame["from_curated_truth_set"]) == {"False"} and set(frame["needs_regrade"]) == {"False"} and set(frame["design_basis"]) == {"stated_in_row"}
    checked = B.load_checked_sources()
    for r in frame.to_dict("records"):
        ids = r["record_ids"].split(";")
        assert r["record_marks"] == ";".join(f"{i}=checked" for i in ids), "every record is marked checked"
        assert all((("NCT" if i.startswith("NCT") else "PMID"), i) in checked for i in ids), "and is on one of the two checked lists"
        assert r["e_level_derived"] == C.derive_e_level(r["design"], r["direction"], r["outcome_kind"]), "the level of the consolidation rule"
    assert list(frame["e_level_derived"]) == ["E4", "E3", "E4", "E4", "E4", "E4", "E4", "E4", "E4", "E4", "E4", "E4"]
    lib = C.Library()
    for r in frame.to_dict("records"):
        item = C.map_item(r["intervention_as_written"], "", [], lib)
        assert (r["library_id"], r["library_name"], r["library_basis"], r["equivalence_group"], r["unmapped_id"], r["item_key"]) == (item.library_id, item.library_name, item.library_basis, item.equivalence_group,
                                                                                                                                  item.unmapped_id, item.item_key), "an item maps to the libraries by its exact name"
    assert list(frame["consolidated_row_id"]) == [f"curated:{n}" for n in range(1, N_ADDITIONS + 1)], "the identifier that the verification script of the cited records gives a row without one"
    assert not set(frame["consolidated_row_id"]) & set(pd.read_csv(B.CONSOLIDATED, dtype=str, keep_default_na=False, usecols=["consolidated_row_id"])["consolidated_row_id"])
    assert {(g, f) for g, f in zip(frame["gene"], frame["form_label"])} <= {(u.gene, u.form) for u in ctx.units}, "every row names a form of the catalog"
    truth_pairs = {(g, k) for g, k in zip(*(pd.read_csv(B.CONSOLIDATED, dtype=str, keep_default_na=False).query("from_curated_truth_set == 'True'")[c] for c in ("gene", "item_key")))}
    assert [r["matches_curated_truth_pair"] == "True" for r in frame.to_dict("records")] == [(r["gene"], r["item_key"]) in truth_pairs for r in frame.to_dict("records")], (
        "a row of a curated pair (palovarotene, acetazolamide for PMM2) carries the flag, so that no test of a model can use it")


def test_the_builder_reads_both_checked_lists_and_the_additions_with_the_identifier_of_their_position(tmp_path):
    assert B.CHECKED_LISTS == (B.CHECKED_SOURCES, B.CHECKED_SOURCES_V5) and B.CHECKED_SOURCES_V5.name == "checked_sources_v5.csv" and B.CURATED_ADDITIONS == ADDITIONS
    both = B.load_checked_sources()
    assert ("PMID", "20301691") in both and both[("PMID", "20301691")][0] == "1993", "the second list adds the GeneReviews chapter of classic galactosemia"
    v4 = B.load_checked_sources(B.CHECKED_SOURCES)
    assert ("PMID", "20301691") not in v4 and ("PMID", "34655400") in v4 and set(v4) < set(both)
    # a record that the two lists describe differently is an error, and one that both list the same way is fine
    first = tmp_path / "one.csv"
    second = tmp_path / "two.csv"
    header = "id_type,id,year,title,checked_utc,what_it_supports\n"
    first.write_text(header + "PMID,1,2000,A title,2026-11-30,x\n", encoding="utf-8")
    second.write_text(header + "PMID,1,2000,A title,2026-11-30,x\nPMID,2,2001,Another title,2026-11-30,y\n", encoding="utf-8")
    assert set(B.load_checked_sources((first, second))) == {("PMID", "1"), ("PMID", "2")}
    second.write_text(header + "PMID,1,2000,A different title,2026-11-30,x\n", encoding="utf-8")
    with pytest.raises(ValueError, match="two different titles"):
        B.load_checked_sources((first, second))
    # the identifier of a row without one is `curated:<n>`, and an identifier used twice is refused
    frame = B.read_evidence(ADDITIONS, B.BASIS_CURATED, ids_from_position=True)
    assert list(frame["consolidated_row_id"]) == [f"curated:{n}" for n in range(1, N_ADDITIONS + 1)]
    blank = pd.read_csv(ADDITIONS, dtype=str, keep_default_na=False)
    blank["consolidated_row_id"] = ""
    path = tmp_path / "blank.csv"
    blank.to_csv(path, index=False)
    assert list(B.read_evidence(path, B.BASIS_CURATED, ids_from_position=True)["consolidated_row_id"]) == [f"curated:{n}" for n in range(1, N_ADDITIONS + 1)]
    twice = tmp_path / "twice.csv"
    blank.assign(consolidated_row_id=[f"x{n}" for n in range(N_ADDITIONS)]).to_csv(twice, index=False)
    with pytest.raises(ValueError, match="used twice"):
        B.load_evidence(twice, None, additions=twice)


# the pairs of the curated additions, with the reason that the tried-or-avoid table gives them and the records of the brief that its row must cite;
# the curated entry of magnesium for MAGT1 is a trial that found no benefit, and the graded rows add a rescue in cells and a patient report with mixed results to the same pair
# (every salt of magnesium is one item), so the pair is a conflict whose strongest record against it is that trial
ADDED_PAIRS = {
    ("MAGT1", "MAGT1-CDG", "magnesium"): ("conflicting evidence", {"PMID:34655400", "NCT:NCT02496676", "PMID:35182234"}),
    ("GALE", "GALE-CDG", "D-galactose"): ("documented mechanistic reason", {"PMID:21290786"}),
    ("GALE", "GALE-CDG", "lactose"): ("harm", {"PMID:21290786"}),
    ("GALM", "GALM-CDG", "D-galactose"): ("harm", {"PMID:38762772"}),
    ("GALM", "GALM-CDG", "lactose"): ("harm", {"PMID:38762772"}),
    ("GALT", "GALT-CDG", "D-galactose"): ("documented mechanistic reason", {"PMID:20301691"}),
    ("GALT", "GALT-CDG", "lactose"): ("documented mechanistic reason", {"PMID:20301691"}),
    # the phase 3 trial of aceneuramic acid is as strong as the two small Japanese trials that found a benefit, so the pair is a conflict whose strongest record against it is a trial
    ("GNE", "GNE-CDG(ar)", "aceneuramic acid"): ("conflicting evidence", {"PMID:31036580", "PMID:37125562", "PMID:37568154"}),
    # the registered trial of palovarotene is the record of the two curated entries of version 3 that cited none
    ("EXT1", "EXT1-CDG", "palovarotene"): ("futility in a controlled trial", {"NCT:NCT03442985"}),
    ("EXT2", "EXT2-CDG(ad)", "palovarotene"): ("futility in a controlled trial", {"NCT:NCT03442985"}),
}


def test_the_curated_pairs_are_in_the_tried_or_avoid_table_and_in_no_main_list_and_magnesium_for_magt1_has_no_group_row(tables):
    lists, avoid = tables["lists"], tables["avoid"]
    for (gene, form, item), (reason, records) in ADDED_PAIRS.items():
        row = avoid[(avoid["gene"] == gene) & (avoid["disease_form"] == form) & (avoid["intervention"] == item)]
        assert len(row) == 1, (gene, item)
        assert row.iloc[0]["reason_type"] == reason and records <= set(B.split_cell(row.iloc[0]["evidence_records"])), (gene, item, row.iloc[0]["reason_type"])
        if reason == "conflicting evidence":
            assert "The strongest record against it is a clinical trial, which found no benefit." in row.iloc[0]["note"], "a conflict says what its strongest negative record is"
        mine = lists[(lists["gene"] == gene) & (lists["disease_form"] == form)]
        assert not (mine["library_id"] == row.iloc[0]["library_id"]).any() and not mine["intervention"].str.casefold().eq(item.casefold()).any(), f"{item} is in a main list of {gene}"
    magt1 = lists[lists["gene"] == "MAGT1"]
    assert not magt1["intervention"].str.casefold().str.contains("magnesium").any(), "magnesium for MAGT1 has no row in any group, the predicted one included"
    for gene in ("GALE", "GALM", "GALT"):
        assert not any(supplies(n, ("galactose", "lactose")) for n in lists[lists["gene"] == gene]["intervention"]), f"{gene}: no row gives galactose or lactose"
        assert lists[(lists["gene"] == gene) & lists["intervention"].str.casefold().str.contains("restrict|reduced|eliminat")]["group"].isin(["1", "2"]).any(), f"{gene}: the restriction diet is a treatment"


def test_the_registered_trial_of_acetazolamide_is_cited_as_what_it_is_and_the_registered_trial_of_palovarotene_replaces_the_missing_record(tables):
    avoid = tables["avoid"]
    acetazolamide = avoid[(avoid["gene"] == "PMM2") & (avoid["intervention"] == "acetazolamide")]
    assert len(acetazolamide) == 1 and acetazolamide.iloc[0]["reason_type"] == "conflicting evidence", "the registered trial was stopped for lack of funding and is not called futile, so the pair stays a conflict of the curated entry and the study"
    assert set(B.split_cell(acetazolamide.iloc[0]["evidence_records"])) == {"PMID:30873657", "NCT:NCT04679389"}
    for gene, form in (("EXT1", "EXT1-CDG"), ("EXT2", "EXT2-CDG(ad)")):
        row = avoid[(avoid["gene"] == gene) & (avoid["disease_form"] == form) & (avoid["intervention"] == "palovarotene")].iloc[0]
        assert row["evidence_records"] == "NCT:NCT03442985" and "No PubMed or trial number is stored" not in row["note"], "the row has a record now"
        assert row["evidence_quote"].startswith("Trial was terminated early") and len(row["evidence_quote"].split()) <= B.MAX_QUOTE_WORDS
    frame = pd.read_csv(ADDITIONS, dtype=str, keep_default_na=False)
    registry = frame[frame["record_ids"].str.startswith("NCT03442985") | frame["record_ids"].str.startswith("NCT04679389")]
    assert len(registry) == 3 and set(registry["design"]) == {"trial with results"}, "both registry records have posted results"
    assert list(registry[registry["record_ids"] == "NCT04679389"]["negative_evidence_type"]) == ["none"], "the registry does not say futility for the trial that ended for lack of funding"


def test_a_tried_or_avoid_row_that_cites_no_record_rests_on_the_donor_module_or_says_that_no_record_is_stored(tables):
    avoid = tables["avoid"]
    none = avoid[avoid["evidence_records"] == ""]
    donor_phrases = ("donor-loading idea", "lies on the route", "is a catalytically inactive paralog", "is restricted in this deficiency", "is not expected to help",
                     "is not applied to a gain-of-function form")      # the last is the display rule for a supply lead in a gain-of-function form
    for row in none.itertuples(index=False):
        assert "No PubMed or trial number is stored" in row.note or any(p in row.note for p in donor_phrases), f"{row.gene} {row.intervention}: no record and no reason"
    piga = avoid[(avoid["gene"] == "PIGA") & (avoid["intervention"] == "quetiapine")]
    assert len(piga) == 1 and "No PubMed or trial number is stored" in piga.iloc[0]["note"], "a conflict between two curated entries of version 3 says that no record is stored"


def test_a_negative_note_says_whether_the_strongest_negative_record_is_from_patients_or_from_a_model(tables):
    assert B.negative_level("trial with results") == B.negative_level("case report or small series") == "patients"
    assert B.negative_level("patient cells or disease model") == "model" and B.negative_level("mechanism only") == B.negative_level("review or hypothesis") == B.negative_level("") == "weak"
    rows = [{"design": "patient cells or disease model", "negative_evidence_type": "harm", "direction": "harm"}, {"design": "mechanism only", "negative_evidence_type": "documented mechanistic reason", "direction": "no benefit"}]
    assert B.strongest_negative(rows)["design"] == "patient cells or disease model" and B.strongest_negative([{"design": "trial with results", "negative_evidence_type": "none", "direction": "benefit"}]) is None
    tie = [{"design": "case report or small series", "negative_evidence_type": "documented mechanistic reason", "direction": "no benefit"}, {"design": "case report or small series", "negative_evidence_type": "harm", "direction": "harm"}]
    assert B.strongest_negative(tie)["negative_evidence_type"] == "harm", "the more serious kind wins a tie"
    assert B.strongest_against(rows) == "The strongest record against it is a laboratory model, which reports harm." and B.strongest_against([]) == ""
    avoid = tables["avoid"]
    tamoxifen = avoid[(avoid["gene"] == "FKRP") & (avoid["intervention"] == "tamoxifen")].iloc[0]
    assert tamoxifen["note"].startswith("A record reports harm from tamoxifen in a laboratory model of FKRP-CDG."), "harm seen in a model is not worded as harm in patients (a sentence of the second reading follows)"
    mpi = avoid[(avoid["gene"] == "MPI") & (avoid["intervention"] == "intravenous mannose")].iloc[0]
    assert mpi["note"] == "A record reports harm from intravenous mannose in patients with MPI-CDG."


# ---------------------------------------------------------------------------------------------------------------------------------- the quote and the sentences of a tried-or-avoid row
def conflict_rows(benefit_quote="the benefit half", negative_quote_text="the negative half", negative_records="22222222", **negative) -> list[dict]:
    """A pair of one gene and item with a benefit row and a typed negative row of the same design, so that the pair is a conflict and its avoid row has a quote to choose."""
    base = dict(library_id="T4:07432", form_label="MPI-CDG", form="recessive", design="case report or small series")
    return [ev("B1", "MPI", "empagliflozin", direction="benefit", quote=benefit_quote, record_ids="11111111", **base),
            ev("N1", "MPI", "empagliflozin", direction="no benefit", negative_evidence_type="harm", quote=negative_quote_text, record_ids=negative_records, **{**base, **negative})]


def test_the_quote_of_an_avoid_row_comes_from_its_strongest_typed_negative_row_and_the_old_choice_is_the_fallback(ctx):
    avoid = lambda rows: build_from(ctx, rows).avoid.query("gene == 'MPI'").iloc[0]   # noqa: E731
    first = avoid(conflict_rows())
    assert first["reason_type"] == "conflicting evidence" and first["evidence_quote"] == "the negative half", "the quote of the typed negative row, not of the half that reports a benefit"
    assert avoid(conflict_rows(negative_quote_text=""))["evidence_quote"] == "the benefit half", "the old choice, the first row that the pair rests on, when the negative row has no quote"
    # a trial with results is stronger than a report of patients: its quote wins whatever the order of the rows
    rows = conflict_rows() + [ev("N2", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", design="trial with results", direction="no benefit",
                                 negative_evidence_type="futility in a controlled trial", quote="the trial half", record_ids="NCT01234567", e_level_derived="E4")]
    assert avoid(rows)["evidence_quote"] == "the trial half" and avoid(rows[::-1])["evidence_quote"] == "the trial half"
    # two typed rows that tie: the one that has a quote, and the one of the higher level when both have one
    tie = conflict_rows(negative_quote_text="") + [ev("N3", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", direction="harm", negative_evidence_type="harm",
                                                      quote="the second harm row", record_ids="33333333")]
    assert avoid(tie)["evidence_quote"] == "the second harm row"
    both = conflict_rows(e_level_derived="E3") + tie[2:]
    assert avoid(both)["evidence_quote"] == "the second harm row", "of the strongest rows, the one of the highest level that has a quote"
    rows = [{"design": "case report or small series", "direction": "harm", "negative_evidence_type": "harm", "quote": "", "e_level": "E4", "row_id": "a"},
            {"design": "case report or small series", "direction": "harm", "negative_evidence_type": "harm", "quote": "q2", "e_level": "E4", "row_id": "b"}]
    assert B.negative_quote(rows) == "q2" and B.negative_quote(rows[:1]) == "" and B.negative_quote([]) == ""
    assert [r["row_id"] for r in B.strongest_negative_rows(rows)] == ["a", "b"] and B.strongest_negative(rows)["row_id"] == "a" and B.strongest_negative_rows([]) == []


def test_the_quote_of_each_avoid_row_of_the_real_table_is_that_of_its_strongest_typed_negative_row_when_that_row_has_one(built, ctx):
    result, evidence = built
    rows, _ = B.prepare_rows(evidence, ctx.units, ctx.catalog)
    pooled = G.pool(rows)
    checked = 0
    for r in result.avoid.to_dict("records"):
        pair = pooled.get((r["gene"], r["disease_form"], ctx.catalog.key_of(r["library_id"])))
        if not pair or not B.strongest_negative_rows(pair):
            continue
        quotes = [x["quote"] for x in B.strongest_first(B.strongest_negative_rows(pair)) if x["quote"]]
        if quotes:
            assert r["evidence_quote"] == quotes[0], (r["gene"], r["intervention"])
            checked += 1
    assert checked >= 20, "most of the avoid rows have a typed negative row with a quote"
    table = result.avoid.set_index(["gene", "intervention"])
    assert table.loc[("GNE", "aceneuramic acid"), "evidence_quote"] == "Ace-ER was not superior to placebo in improving muscle strength and function in patients with GNE myopathy.", "the phase 3 trial, not the objective of a small trial"
    assert table.loc[("DPM1", "mannose"), "evidence_quote"].startswith("mannose supplementation failed to improve the glycosylation status"), "the half that failed"
    assert not table.loc[("NANS", "aceneuramic acid"), "evidence_quote"].startswith("In this open-label observational study"), "the quote of the cohort that was negative, not the first row"


def test_a_strongest_negative_row_that_cites_no_record_is_called_an_entry_of_the_curated_record_of_version_3_that_cites_no_record(ctx):
    assert B.AGAINST_NO_RECORD == "an entry of the curated record of version 3 that cites no record"
    with_record = [{"design": "trial with results", "negative_evidence_type": "futility in a controlled trial", "direction": "no benefit", "record_ids": "NCT:NCT01234567"}]
    without = [{**with_record[0], "record_ids": ""}]
    assert B.strongest_against(with_record) == "The strongest record against it is a clinical trial, which found no benefit."
    assert B.strongest_against(without) == "The strongest record against it is an entry of the curated record of version 3 that cites no record, which found no benefit."
    assert B.cites_no_record(without[0]) and not B.cites_no_record(with_record[0]) and not B.cites_no_record({"design": "mechanism only"}), "a row without the field is not read as a row without a record"
    # in a build: the strongest typed row has no record, and a weaker row of the same pair cites one
    rows = [ev("B1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", direction="benefit", record_ids="11111111"),
            ev("N1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", design="trial with results", direction="no benefit",
               negative_evidence_type="futility in a controlled trial", record_ids=""),
            ev("N2", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", design="case report or small series", direction="harm", negative_evidence_type="harm",
               record_ids="22222222")]
    note = build_from(ctx, rows).avoid.query("gene == 'MPI'").iloc[0]["note"]
    assert "The strongest record against it is an entry of the curated record of version 3 that cites no record, which found no benefit." in note
    assert "a clinical trial" not in note.split("The strongest record against it")[1]


def test_every_conflict_of_the_real_table_says_what_its_strongest_negative_row_is_and_a_row_without_a_record_says_so(built, ctx):
    result, evidence = built
    rows, _ = B.prepare_rows(evidence, ctx.units, ctx.catalog)
    pooled = G.pool(rows)
    said = 0
    for r in result.avoid.to_dict("records"):
        pair = pooled.get((r["gene"], r["disease_form"], ctx.catalog.key_of(r["library_id"])))
        if r["reason_type"] != "conflicting evidence" or not pair:
            continue
        sentence = B.strongest_against(pair)
        assert sentence and sentence in r["note"], (r["gene"], r["intervention"])
        best = B.strongest_negative(pair)
        assert (B.AGAINST_NO_RECORD in sentence) == (best["record_ids"] == ""), (r["gene"], r["intervention"])
        said += 1
    assert said >= 10
    table = result.avoid.set_index(["gene", "intervention"])
    for key in (("PMM2", "acetazolamide"), ("PIGA", "quetiapine")):
        assert f"The strongest record against it is {B.AGAINST_NO_RECORD}, which" in table.loc[key, "note"], key
    assert "The strongest record against it is a clinical trial, which found no benefit." in table.loc[("MAGT1", "magnesium"), "note"], "a conflict whose strongest row cites a trial says so"


def test_a_tried_or_avoid_row_of_the_donor_module_says_that_it_is_a_rule_of_this_project_after_its_note_and_a_row_with_a_record_does_not(tables, ctx):
    assert B.RULE_OF_THIS_PROJECT == "This is a rule of this project and not a published report."
    avoid = tables["avoid"]
    donor_only = avoid[(avoid["evidence_records"] == "") & ~avoid["note"].str.contains("No PubMed or trial number is stored")]
    assert len(donor_only) >= 9, "the pairs that only the donor module disqualifies"
    for r in donor_only.to_dict("records"):
        assert r["reason_type"] == "documented mechanistic reason" and r["note"].endswith(B.RULE_OF_THIS_PROJECT), (r["gene"], r["intervention"])
        assert r["note"].count(B.RULE_OF_THIS_PROJECT) == 1 and not r["note"].startswith(B.RULE_OF_THIS_PROJECT)
    for gene, item in (("EXT2", "N-acetylglucosamine"), ("GNE", "N-acetylglucosamine"), ("POFUT1", "L-fucose"), ("POGLUT1", "D-xylose"), ("FCSK", "L-fucose"), ("GALK1", "D-galactose"), ("GMPPA", "mannose"),
                       ("GMPPB", "mannose"), ("PGM3", "N-acetylglucosamine")):
        assert ((donor_only["gene"] == gene) & (donor_only["intervention"] == item)).any(), (gene, item)
    with_record = avoid[avoid["evidence_records"] != ""]
    assert not with_record["note"].str.contains(B.RULE_OF_THIS_PROJECT, regex=False).any(), "a row that cites a record is not a rule of this project alone"
    # on synthetic evidence: the donor row alone says it, and a pair that the evidence also makes an avoid pair does not
    plain = build_from(ctx, []).avoid
    galk1 = plain[(plain["gene"] == "GALK1") & (plain["intervention"] == "D-galactose")].iloc[0]
    assert galk1["note"] == "D-galactose is restricted in this deficiency: the gene lies on the route that handles D-galactose. " + B.RULE_OF_THIS_PROJECT
    merged = build_from(ctx, [ev("D1", "GALK1", "D-galactose", library_id="T4:11906", equivalence_group="EQ4:EQ:sugar:D-galactose", form_label="GALK1-CDG", form="not_resolved", kind="nutrient",
                                 direction="harm", negative_evidence_type="harm", record_ids="12345678")]).avoid
    row = merged[(merged["gene"] == "GALK1") & (merged["intervention"] == "D-galactose")].iloc[0]
    assert row["evidence_records"] == "PMID:12345678" and B.RULE_OF_THIS_PROJECT not in row["note"] and row["note"].startswith("D-galactose is restricted in this deficiency")


# ---------------------------------------------------------------------------------------------------------------------------------- the second reading: audit notes and exclusions
AUDIT_NOTES_FILE, AUDIT_EXCLUSIONS_FILE = V5 / "evidence" / "audit_notes_v5.csv", V5 / "evidence" / "audit_exclusions_v5.csv"
MACHINE_PATH_MARKERS = ("/" "Users" "/", "/" "home" "/", "C:" "\\", "/private" "/tmp", "~" "/")      # written in parts, so that the hygiene script does not find a path in this file


def audit_note(**kw) -> dict:
    base = dict(table="lists", gene="MPI", disease_form="MPI-CDG", intervention="empagliflozin", text="A fact of the record (PMID 111).", records="PMID:111", quote="a quote", found_by=B.AUDIT_FOUND_BY)
    note = {**base, **kw}
    return {**note, "record_list": B.split_cell(note["records"])}


def build_audited(ctx, rows: list[dict], notes=(), exclusions=()) -> B.Result:
    used = [{"name": "synthetic", "path": "synthetic", "basis": B.BASIS_CURATED, "rows": len(rows), "sha256": ""}]
    return B.build_tables(ctx, synthetic(rows), used, scorecard=B.load_scorecard(path=Path("no_such_file"), marker=Path("no_such_marker")), audit=B.Audit(notes=list(notes), exclusions=list(exclusions)))


def write_notes(tmp_path: Path, rows: list[dict]) -> Path:
    path = tmp_path / "notes.csv"
    pd.DataFrame([{k: v for k, v in r.items() if k != "record_list"} for r in rows], columns=B.AUDIT_NOTE_COLUMNS).to_csv(path, index=False)
    return path


@pytest.fixture(scope="module")
def audited(ctx) -> tuple[B.Result, pd.DataFrame, B.Audit]:
    evidence, used = B.load_evidence(B.CONSOLIDATED, B.GRADED)
    audit = B.load_audit(ctx.checked)
    return B.build_tables(ctx, evidence, used, audit=audit), evidence, audit


def test_the_audit_files_follow_the_house_rules_and_every_note_passes_the_checks_of_the_reader(ctx):
    for path in (AUDIT_NOTES_FILE, AUDIT_EXCLUSIONS_FILE):
        data = path.read_bytes()
        content = data.decode("utf-8")
        assert content.isascii() and EM_DASH not in content and "\r" not in content and not any(m in content for m in MACHINE_PATH_MARKERS), path.name
        assert len(data) < io_v5.MAX_COMMITTED_BYTES and data.endswith(b"\n")
    notes = B.read_audit_notes(AUDIT_NOTES_FILE, ctx.checked)
    assert len(notes) >= 38 and {n["table"] for n in notes} == {"lists", "avoid"} and {n["found_by"] for n in notes} == {"second reader, 1 Dec 2026"}
    for n in notes:
        assert B.words(n["text"]) <= 45 and B.words(n["quote"]) <= B.MAX_QUOTE_WORDS and n["text"].endswith(").") and B.bracket_records(n["text"]) == set(n["record_list"]), (n["gene"], n["intervention"])
    exclusions = B.read_audit_exclusions(AUDIT_EXCLUSIONS_FILE)
    assert all(e["record_id"].startswith("PMID:") for e in exclusions) and len(exclusions) >= 29 and {e["gene"] for e in exclusions} >= {"PIGT", "B3GLCT", "GFPT1", "NUS1", "VMA12"}
    assert {e["reason_type"] for e in exclusions} == set(B.AUDIT_REASON_TYPES), "each of the five reasons is used"
    assert B.AUDIT_REASON_TYPES == ("another disease", "no gene test", "not a model of this condition", "effect not shown", "item names no drug")
    for e in exclusions:
        assert B.words(e["reason"]) <= B.MAX_NOTE_WORDS and e["reason"].endswith(".") and B.words(e["quote"]) <= B.MAX_QUOTE_WORDS, (e["gene"], e["record_id"], e["intervention"])
    assert list(pd.read_csv(AUDIT_NOTES_FILE, dtype=str).columns) == B.AUDIT_NOTE_COLUMNS == ["table", "gene", "disease_form", "intervention", "text", "records", "quote", "found_by"]
    assert list(pd.read_csv(AUDIT_EXCLUSIONS_FILE, dtype=str).columns) == B.AUDIT_EXCLUSION_COLUMNS == ["gene", "record_id", "intervention", "reason_type", "reason", "quote"]


def test_every_audit_note_matches_exactly_one_row_and_its_records_are_in_the_checked_sources_and_marked_checked(tables, ctx):
    notes = B.read_audit_notes(AUDIT_NOTES_FILE, ctx.checked)
    on_the_list = pd.read_csv(B.CHECKED_SOURCES_V5, dtype=str, keep_default_na=False)
    listed = {(t, i) for t, i in zip(on_the_list["id_type"], on_the_list["id"])}
    sources = {f"{t}:{i}": r for i, t, r in zip(tables["sources"]["record_id"], tables["sources"]["record_type"], tables["sources"]["check_result"])}
    frames = {"lists": (tables["lists"], "caveats"), "avoid": (tables["avoid"], "note")}
    for n in notes:
        frame, column = frames[n["table"]]
        hits = frame[(frame["gene"] == n["gene"]) & (frame["disease_form"] == n["disease_form"]) & (frame["intervention"].map(B.fold_name) == B.fold_name(n["intervention"]))]
        assert len(hits) == 1, (n["table"], n["gene"], n["intervention"], len(hits))
        row = hits.iloc[0]
        assert row[column].count(n["text"]) == 1, "the sentence of the note is in its row once"
        for token in n["record_list"]:
            kind, ident = token.split(":", 1)
            assert (kind, ident) in listed, f"{token} is on the checked list of version 5"
            assert token in B.split_cell(row["evidence_records"]), f"{token} is a record of the row that its note is on"
            assert sources[token] == "checked", f"{token} is marked checked in the sources table"


def test_no_note_repeats_a_sentence_that_its_row_already_carries_and_no_row_repeats_a_sentence(tables, ctx):
    notes = B.read_audit_notes(AUDIT_NOTES_FILE, ctx.checked)
    for n in notes:
        frame, column = {"lists": (tables["lists"], "caveats"), "avoid": (tables["avoid"], "note")}[n["table"]]
        row = frame[(frame["gene"] == n["gene"]) & (frame["disease_form"] == n["disease_form"]) & (frame["intervention"].map(B.fold_name) == B.fold_name(n["intervention"]))].iloc[0]
        rest = row[column].replace(n["text"], "")
        assert n["text"] not in rest and n["text"] not in B.CAVEATS.values() and n["text"] not in ctx.safety.tables.sentences.values()
    for frame, column in ((tables["lists"], "caveats"), (tables["avoid"], "note")):
        for r in frame.to_dict("records"):
            sentences = re.split(r"(?<=[.!?])\s+(?=[A-Z])", r[column])
            assert len(sentences) == len(set(sentences)), (r["gene"], r["intervention"])


def test_the_second_reading_only_adds_sentences_and_records_and_changes_no_group_level_design_direction_or_order_of_a_row_that_stays(built, tables, ctx):
    plain, _ = built                      # the build without the audit files
    notes = B.read_audit_notes(AUDIT_NOTES_FILE, ctx.checked)
    exclusions = B.read_audit_exclusions(AUDIT_EXCLUSIONS_FILE)
    keys = ["gene", "disease_form", "intervention"]
    named = {(e["gene"], B.fold_name(e["intervention"])): {x["record_id"] for x in exclusions if (x["gene"], B.fold_name(x["intervention"])) == (e["gene"], B.fold_name(e["intervention"]))} for e in exclusions}
    for table, column in (("lists", "caveats"), ("avoid", "note")):
        before, after = getattr(plain, table).set_index(keys), tables[table].set_index(keys)
        gone = set(before.index) - set(after.index)
        assert set(after.index) <= set(before.index), "the audit files add no row"
        assert {(g, B.fold_name(i)) for g, _, i in gone} <= set(named), "only the rows of the exclusions leave"
        common = list(after.index)
        touched = [i for i in common if (i[0], B.fold_name(i[2])) in named]      # a row that stays although one of its records is set aside: another record still bears it out
        for name in after.columns:
            if name in (column, "evidence_records", "rank_in_group"):
                continue
            rows = [i for i in common if i not in touched] if name in ("variants_concerned", "evidence_quote") else common
            assert (after.loc[rows, name] == before.loc[rows, name]).all(), (table, name)
        if table == "lists":
            kept = set(common)

            def order(frame):
                """The interventions of each gene, form and group that stay, in the order of their ranks."""
                found: dict[tuple, list] = {}
                for r in frame.reset_index().to_dict("records"):
                    if (r["gene"], r["disease_form"], r["intervention"]) in kept:
                        found.setdefault((r["gene"], r["disease_form"], r["group"]), []).append((int(r["rank_in_group"]), r["intervention"]))
                return {k: [name for _, name in sorted(v)] for k, v in found.items()}
            assert order(before) == order(after), "the rows that stay keep their order, and the ranks are numbered again without the rows that left"
        mine = [n for n in notes if n["table"] == table]
        for index in common:
            row_notes = [n for n in mine if (n["gene"], n["disease_form"], B.fold_name(n["intervention"])) == (index[0], index[1], B.fold_name(index[2]))]
            expected, records = before.loc[index, column], set(B.split_cell(before.loc[index, "evidence_records"]))
            if index in touched:
                records -= named[(index[0], B.fold_name(index[2]))]
            had_none = not records
            for n in row_notes:
                expected = " ".join(p for p in (expected, n["text"]) if p)
                records |= set(n["record_list"])
            if row_notes and had_none:
                expected = expected.replace(B.CAVEATS["no_records"], B.CAVEATS["no_records_added"])
            assert after.loc[index, column] == expected, (table, index)
            assert after.loc[index, "evidence_records"] == ";".join(sorted(records)), (table, index)
    left = {(g, B.fold_name(i)) for g, _, i in set(plain.lists.set_index(keys).index) - set(tables["lists"].set_index(keys).index)}
    assert left <= set(named) and set(named) - left == {("B4GALNT1", "liga-20")}, "every pair of an exclusion has left, except the one that another record still bears out (LIGA-20 for B4GALNT1: PMID 25448159)"
    assert len(plain.lists) - len(tables["lists"]) == 26 and len(plain.avoid) == len(tables["avoid"]), "26 rows of the lists leave (2 of PIGT, 7 of the symptom block and 17 of group 2), and no row of the avoid table"


def test_a_note_is_added_to_the_caveats_or_the_note_of_its_row_with_its_records_and_the_sentence_that_says_no_record_is_stored_stays_true(ctx):
    rows = [ev("A1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", record_ids="11111111"),
            ev("A2", "PGM1", "metformin", library_id="T4:12723", form_label="PGM1-CDG", form="recessive")]
    first = audit_note(text="First (PMID 111).", records="PMID:111")
    second = audit_note(text="Second (NCT01234567).", records="NCT:NCT01234567")
    third = audit_note(gene="PGM1", disease_form="PGM1-CDG", intervention="metformin", text="Third (PMID 333).", records="PMID:333")
    result = build_audited(ctx, rows, [first, second, third])
    one = table_row(result, "MPI", "MPI-CDG", "empagliflozin")
    assert one["caveats"].endswith("First (PMID 111). Second (NCT01234567).") and one["evidence_records"] == "NCT:NCT01234567;PMID:111;PMID:11111111", "in the order of the file, records sorted"
    none = table_row(result, "PGM1", "PGM1-CDG", "metformin")
    assert B.CAVEATS["no_records"] not in none["caveats"] and B.CAVEATS["no_records_added"] in none["caveats"] and none["caveats"].endswith("Third (PMID 333).") and none["evidence_records"] == "PMID:333"
    assert B.CAVEATS["no_records_added"].startswith("No PubMed or trial number is stored"), "the sentence that a document counts still starts as before"
    assert result.facts["counts"]["audit_notes_applied"]["value"] == {"lists": 3}
    plain = table_row(build_from(ctx, rows), "MPI", "MPI-CDG", "empagliflozin")
    assert {k: v for k, v in plain.items() if k not in ("caveats", "evidence_records")} == {k: v for k, v in one.items() if k not in ("caveats", "evidence_records")}, "a note changes nothing else"
    pair = conflict_rows()
    avoid_note = audit_note(table="avoid", text="A second reading (PMID 333).", records="PMID:333")
    out = build_audited(ctx, pair, [avoid_note]).avoid.query("gene == 'MPI'").iloc[0]
    assert out["note"].endswith("A second reading (PMID 333).") and out["evidence_records"] == "PMID:11111111;PMID:22222222;PMID:333" and out["reason_type"] == "conflicting evidence"


def test_the_greek_letters_of_a_name_are_spelled_out_so_that_a_note_finds_its_row_in_an_ascii_file(ctx):
    assert B.fold_name("\u03b2-galactosidase") == "beta-galactosidase" == B.fold_name("Beta-Galactosidase") and B.fold_name("<i>a</i>  B") == "a b"
    rows = [ev("A1", "GALM", "\u03b2-galactosidase", unmapped_id="name:\u03b2-galactosidase", item_key="name:\u03b2-galactosidase", form_label="GALM-CDG", form="not_resolved", kind="biologic")]
    result = build_audited(ctx, rows, [audit_note(gene="GALM", disease_form="GALM-CDG", intervention="beta-galactosidase", text="Enzyme (PMID 111).")])
    assert table_row(result, "GALM", "GALM-CDG", "\u03b2-galactosidase")["caveats"].endswith("Enzyme (PMID 111).")


def test_a_note_that_matches_no_row_or_one_that_repeats_a_sentence_of_its_row_stops_the_build(ctx):
    rows = [ev("A1", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", record_ids="11111111")]
    with pytest.raises(ValueError, match="matches 0 rows"):
        build_audited(ctx, rows, [audit_note(intervention="metformin")])
    with pytest.raises(ValueError, match="matches 0 rows"):
        build_audited(ctx, rows, [audit_note(table="avoid")])
    with pytest.raises(ValueError, match="matches 0 rows"):
        build_audited(ctx, rows, [audit_note(disease_form="MPI-CDG(ad)")])
    rows_dicts = {"lists": [{"gene": "MPI", "disease_form": "MPI-CDG", "intervention": "empagliflozin", "caveats": "Earlier. Same (PMID 111).", "evidence_records": ""}], "avoid": []}
    with pytest.raises(ValueError, match="already carries the sentence"):
        B.apply_audit_notes([audit_note(text="Same (PMID 111).")], rows_dicts)
    twice = {"lists": [{"gene": "MPI", "disease_form": "MPI-CDG", "intervention": "a", "caveats": "", "evidence_records": ""}, {"gene": "MPI", "disease_form": "MPI-CDG", "intervention": "A", "caveats": "", "evidence_records": ""}],
             "avoid": []}
    with pytest.raises(ValueError, match="matches 2 rows"):
        B.apply_audit_notes([audit_note(intervention="a")], twice)


def test_the_reader_of_the_notes_refuses_each_thing_that_would_make_a_note_unsafe_to_print(tmp_path, ctx):
    good = audit_note(text="A fact (PMID 21290786).", records="PMID:21290786")
    assert B.read_audit_notes(write_notes(tmp_path, [good]), ctx.checked)[0]["record_list"] == ["PMID:21290786"]
    cases = [
        (dict(table="other"), "`table` must be one of"),
        (dict(found_by="a model"), "`found_by` must be"),
        (dict(text="A fact (PMID 21290786)"), "must be one sentence that ends"),
        (dict(text="One fact (PMID 21290786). Two facts (PMID 21290786)."), "must be one sentence"),
        (dict(text="a fact (PMID 21290786)."), "must be one sentence"),
        (dict(text=" ".join(["word"] * 45) + " (PMID 21290786)."), "words, at most 45"),
        (dict(text="A fact (PMID 38762772)."), "are not the records"),
        (dict(text="A fact with a dash " + EM_DASH + " here (PMID 21290786)."), "em dash or a character that is not ASCII"),
        (dict(text="A fact with a caf\u00e9 (PMID 21290786)."), "em dash or a character that is not ASCII"),
        (dict(records="21290786"), "PMID:digits or NCT:NCTdigits"),
        (dict(records="PMID:21290786;PMID:21290786"), "once each"),
        (dict(records="PMID:23887874", text="A fact (PMID 23887874)."), "PMID:digits or NCT:NCTdigits"),
        (dict(records="PMID:99999991", text="A fact (PMID 99999991)."), "is not on a list of checked sources"),
        (dict(quote=" ".join(["word"] * 26)), "the quote has 26 words"),
        (dict(quote=""), "`quote` is empty"),
        (dict(intervention="in /" + "Users/someone/x"), "machine path"),
    ]
    for change, message in cases:
        with pytest.raises(ValueError, match=message):
            B.read_audit_notes(write_notes(tmp_path, [{**good, **change}]), ctx.checked)
    with pytest.raises(ValueError, match="written twice"):
        B.read_audit_notes(write_notes(tmp_path, [good, good]), ctx.checked)
    broken = tmp_path / "broken.csv"
    pd.DataFrame([good]).drop(columns=["record_list", "quote"]).to_csv(broken, index=False)
    with pytest.raises(ValueError, match="must have the columns"):
        B.read_audit_notes(broken, ctx.checked)


def test_an_evidence_row_that_an_exclusion_names_is_set_aside_and_counted_and_an_exclusion_that_names_no_row_stops_the_build(ctx):
    def rows():
        return [ev("P1", "PIGT", "allogeneic stem cell transplantation", library_name="hematopoietic stem cell transplantation", library_basis="concept", unmapped_id="name:hematopoietic stem cell transplantation",
                   item_key="name:hematopoietic stem cell transplantation", form_label="PIGT-CDG", form="recessive", kind="gene or cell therapy", record_ids="PMID:35979111"),
                ev("P2", "PIGT", "hematopoietic stem cell transplantation", unmapped_id="name:hematopoietic stem cell transplantation", item_key="name:hematopoietic stem cell transplantation", form_label="PIGT-CDG",
                   form="recessive", kind="gene or cell therapy", record_ids="PMID:42"),
                ev("P3", "PIGT", "eculizumab", unmapped_id="name:eculizumab", item_key="name:eculizumab", form_label="PIGT-CDG", form="recessive", kind="biologic", record_ids="PMID:35979111")]
    exclusion = {"gene": "PIGT", "record_id": "PMID:35979111", "intervention": "hematopoietic stem cell transplantation", "reason_type": "another disease", "reason": "Another disease.", "quote": "a quote"}
    plain = build_from(ctx, rows())
    assert len(plain.lists[(plain.lists["gene"] == "PIGT") & plain.lists["group"].isin(["1", "2", "4"])]) == 2, "the pair of the record and the pair of the other record, and the eculizumab pair"
    result = build_audited(ctx, rows(), exclusions=[exclusion])
    kept = result.lists[(result.lists["gene"] == "PIGT") & (result.lists["group"] == "1")]
    assert set(kept["intervention"]) == {"eculizumab", "hematopoietic stem cell transplantation"}
    stem = kept[kept["intervention"] == "hematopoietic stem cell transplantation"].iloc[0]
    assert stem["evidence_records"] == "PMID:42", "only the row of the record that the exclusion names is set aside; another record of the same item stays"
    assert result.facts["counts"]["evidence_rows_set_aside"]["value"][B.EXCLUDED_AFTER_AUDIT] == 1
    both = build_audited(ctx, rows(), exclusions=[exclusion, {**exclusion, "intervention": "eculizumab", "reason_type": "no gene test"}])
    assert set(both.lists[(both.lists["gene"] == "PIGT") & (both.lists["group"] == "1")]["intervention"]) == {"hematopoietic stem cell transplantation"}
    counts = both.facts["counts"]
    assert counts["evidence_rows_set_aside"]["value"][B.EXCLUDED_AFTER_AUDIT] == 2
    assert counts["audit_exclusions"]["value"][0] == {"gene": "PIGT", "record_id": "PMID:35979111", "intervention": "hematopoietic stem cell transplantation", "reason_type": "another disease"}
    assert counts["audit_exclusions_by_reason"]["value"] == {"another disease": 1, "no gene test": 1} and counts["audit_exclusions_by_reason"]["limit"] and EM_DASH not in counts["audit_exclusions_by_reason"]["limit"]
    for bad in ({**exclusion, "gene": "MPI"}, {**exclusion, "record_id": "PMID:1"}, {**exclusion, "intervention": "metformin"}):
        with pytest.raises(ValueError, match="names no evidence row"):
            build_audited(ctx, rows(), exclusions=[bad])


def test_an_evidence_row_that_cites_several_records_is_set_aside_only_when_an_exclusion_names_each_of_them_and_it_counts_once(ctx):
    def row(row_id, records):
        return ev(row_id, "GFPT1", "D-glucosamine", unmapped_id="name:d-glucosamine", item_key="name:d-glucosamine", form_label="GFPT1-CDG", form="recessive", kind="nutrient", design="patient cells or disease model",
                  outcome_kind="cellular", record_ids=records)

    def line(record, reason_type):
        return {"gene": "GFPT1", "record_id": record, "intervention": "D-glucosamine", "reason_type": reason_type, "reason": "A reason.", "quote": "a quote"}
    first, second = line("PMID:36456551", "not a model of this condition"), line("PMID:32615907", "effect not shown")
    rows = [row("Q1", "PMID:36456551;32615907"), row("Q2", "PMID:7")]
    with pytest.raises(ValueError, match="cites a record that no exclusion names"):
        build_audited(ctx, rows, exclusions=[first])
    with pytest.raises(ValueError, match="cites a record that no exclusion names"):
        build_audited(ctx, rows, exclusions=[second])
    result = build_audited(ctx, rows, exclusions=[first, second])
    mine = result.lists[(result.lists["gene"] == "GFPT1") & (result.lists["intervention"] == "D-glucosamine")]
    assert len(mine) == 1 and mine.iloc[0]["evidence_records"] == "PMID:7", "the row of the two records is gone and the row of the third record keeps the pair"
    counts = result.facts["counts"]
    assert counts["evidence_rows_set_aside"]["value"][B.EXCLUDED_AFTER_AUDIT] == 1, "one row, however many exclusions name it"
    assert len(counts["audit_exclusions"]["value"]) == 2 and counts["audit_exclusions_by_reason"]["value"] == {"effect not shown": 1, "not a model of this condition": 1}
    gone = build_audited(ctx, [row("Q1", "PMID:36456551;32615907")], exclusions=[first, second])
    assert not ((gone.lists["gene"] == "GFPT1") & (gone.lists["group"] == "2")).any(), "nothing is left of a pair whose only row is set aside"
    raw = {"gene": "GFPT1", "intervention_as_written": "D-glucosamine", "library_name": "", "item_key": "name:d-glucosamine"}
    assert B.excluded_by_audit(raw, ["PMID:36456551", "PMID:32615907"], [first, second]) == [0, 1] and B.excluded_by_audit(raw, ["PMID:1"], [first, second]) == []
    assert B.excluded_by_audit({**raw, "gene": "MPI"}, ["PMID:36456551"], [first, second]) == [] and B.excluded_by_audit({**raw, "intervention_as_written": "metformin", "item_key": ""}, ["PMID:36456551"], [first]) == []


def write_exclusions(tmp_path: Path, rows: list[dict]) -> Path:
    path = tmp_path / "exclusions.csv"
    pd.DataFrame(rows, columns=B.AUDIT_EXCLUSION_COLUMNS).to_csv(path, index=False)
    return path


def test_the_reader_of_the_exclusions_refuses_each_thing_that_would_make_an_exclusion_unsafe_to_print(tmp_path):
    good = {"gene": "PIGT", "record_id": "PMID:35979111", "intervention": "eculizumab", "reason_type": "another disease", "reason": "The record describes a blood disease and not PIGT-CDG.", "quote": "a quote of the record"}
    assert B.read_audit_exclusions(write_exclusions(tmp_path, [good])) == [good]
    assert len(B.read_audit_exclusions(write_exclusions(tmp_path, [good, {**good, "record_id": "PMID:30262533"}, {**good, "intervention": "other"}]))) == 3, "another record or another item is another line"
    for kind in B.AUDIT_REASON_TYPES:
        assert B.read_audit_exclusions(write_exclusions(tmp_path, [{**good, "reason_type": kind}]))[0]["reason_type"] == kind
    cases = [
        (dict(reason_type="a blood disease"), "`reason_type` must be one of"),
        (dict(reason_type=""), "`reason_type` is empty"),
        (dict(reason=""), "`reason` is empty"),
        (dict(reason="the record describes a blood disease."), "`reason` must be one sentence"),
        (dict(reason="The record describes a blood disease"), "`reason` must be one sentence"),
        (dict(reason="The record describes a blood disease. It is not PIGT-CDG."), "`reason` must be one sentence"),
        (dict(reason="The " + " ".join(["word"] * 45) + "."), "`reason` must be one sentence of at most 45 words"),
        (dict(reason="The record is about a caf\u00e9."), "em dash or a character that is not ASCII"),
        (dict(reason="The record " + EM_DASH + " is about a blood disease."), "em dash or a character that is not ASCII"),
        (dict(quote=" ".join(["word"] * 26)), "the quote has 26 words"),
        (dict(quote=""), "`quote` is empty"),
        (dict(record_id="35979111"), "`record_id` must be PMID:digits or NCT:NCTdigits"),
        (dict(record_id="PMID:0"), "`record_id` must be PMID:digits or NCT:NCTdigits"),
        (dict(intervention="eculizumab "), "stray blank"),
        (dict(intervention="in /" + "Users/someone/x"), "machine path"),
    ]
    for change, message in cases:
        with pytest.raises(ValueError, match=message):
            B.read_audit_exclusions(write_exclusions(tmp_path, [{**good, **change}]))
    with pytest.raises(ValueError, match="written twice"):
        B.read_audit_exclusions(write_exclusions(tmp_path, [good, {**good, "intervention": "Eculizumab", "reason": "Another sentence."}]))
    old = tmp_path / "old.csv"
    pd.DataFrame([good]).drop(columns=["reason_type"]).to_csv(old, index=False)
    with pytest.raises(ValueError, match="must have the columns"):
        B.read_audit_exclusions(old)


def test_the_exclusions_of_the_real_tables_name_rows_of_the_evidence_and_set_them_aside_and_no_group_holds_the_pairs_of_another_disease_or_a_model_of_another_condition(audited, tables, ctx):
    result, evidence, audit = audited
    assert len(audit.exclusions) == 29
    rows, aside = B.prepare_rows(evidence, ctx.units, ctx.catalog, audit.exclusions)
    assert aside[B.EXCLUDED_AFTER_AUDIT] == 26 == result.facts["counts"]["evidence_rows_set_aside"]["value"][B.EXCLUDED_AFTER_AUDIT], (
        "29 exclusions set aside 26 evidence rows: the four records of the one curated row of D-glucosamine for GFPT1 name one row, and each of the three records of eculizumab for PIGT names a row of its own")
    by_reason = result.facts["counts"]["audit_exclusions_by_reason"]["value"]
    assert by_reason == dict(sorted(Counter(e["reason_type"] for e in audit.exclusions).items())) and sum(by_reason.values()) == 29 and set(by_reason) == set(B.AUDIT_REASON_TYPES)
    lists, avoid = tables["lists"], tables["avoid"]
    assert not (lists["gene"] == "PIGT").any() and not (avoid["gene"] == "PIGT").any(), "PIGT has no row: its three records are about paroxysmal nocturnal hemoglobinuria"
    for e in audit.exclusions:
        mine = lists[(lists["gene"] == e["gene"]) & (lists["intervention"].map(B.fold_name) == B.fold_name(e["intervention"]))]
        assert not mine["evidence_records"].map(lambda cell: e["record_id"] in B.split_cell(cell)).any(), (e["gene"], e["intervention"], e["record_id"], "the row of its pair does not cite a record that an exclusion names")
    genes = tables["genes"].set_index("gene")
    for gene in ("PIGT", "B3GLCT", "CHST11", "VMA12"):
        assert genes.loc[gene, "status_statement"] == B.STATUS_STATEMENTS["none"] and genes.loc[gene, ["n_group1", "n_group2", "n_group3", "n_symptom"]].tolist() == ["0"] * 4, f"{gene} has no row left"
    nus1 = lists[(lists["gene"] == "NUS1") & (lists["group"] == "2")]
    assert list(nus1["intervention"]) == ["hydroxypropyl-beta-cyclodextrin"] and list(nus1["disease_form"]) == ["NUS1-CDG(ad)"], "the one record of NUS1 that models the disorder stays, and only for the form that its patients had"
    b4 = lists[(lists["gene"] == "B4GALNT1") & (lists["group"] == "2")]
    assert list(b4["intervention"]) == ["LIGA-20"] and list(b4["evidence_records"]) == ["PMID:25448159"], "the record of the heterozygous mice is set aside and the record of mice that are wholly or partly deficient stays"


# the rows that a reader of groups 2, 3 and 4 found not fully borne out by their records and that stay: (group, gene, item) and a phrase of the sentence that says what the record shows
THIRD_READING = {
    ("4", "PIGL", "pyridoxine"): "five had an unknown gene", ("4", "PIGO", "pyridoxine"): "five had an unknown gene",
    ("4", "SLC37A4", "granulocyte colony-stimulating factor"): "neither is a guideline", ("4", "DHDDS", "nicotinamide mononucleotide"): "This record is a preprint",
    ("4", "FKTN", "prednisolone"): "no number of patients in the abstract", ("4", "GMPPB", "albuterol"): "both a CHRNE and a GMPPB variant",
    ("4", "TREX1", "crizanlizumab"): "no control group described", ("4", "TREX1", "baricitinib"): "three single-patient reports",
    ("4", "TREX1", "intravenous immunoglobulin (IVIG)"): "flared up several months later", ("4", "TREX1", "ruxolitinib"): "two single-patient reports",
    ("4", "PGM3", "azathioprine plus methylprednisolone"): "died of fulminant sepsis", ("4", "PGM3", "intravenous immunoglobulin (IVIG)"): "for his sister only",
    ("4", "PMM2", "regular albumin infusions plus diuretics"): "resolved only temporarily", ("4", "SEC23B", "iron chelation therapy"): "stop variant in the HFE gene",
    ("4", "ALG14", "pyridostigmine"): "only to temporary improvement in 2 of 5 patients", ("4", "SLC35A2", "adrenocorticotropic hormone (ACTH)"): "the effect is usually temporary",
    ("4", "ALG13", "adrenocorticotropic hormone (ACTH)"): "best available data and expert opinion", ("4", "ALG13", "prednisolone"): "best available data and expert opinion",
    ("4", "ALG13", "vigabatrin"): "best available data and expert opinion", ("4", "ALG13", "ketogenic diet"): "three of four patients",
    ("4", "EXT1", "bisphosphonates"): "Langer-Giedion and Cornelia de Lange", ("4", "MPI", "intravenous bolus of glucose"): "treated a complication of that therapy",
    ("2", "DPAGT1", "BV6"): "several cancer types", ("2", "NDST1", "exogenous sulfated heparan sulfate glycosaminoglycans"): "zebrafish embryos",
    ("2", "NDST1", "FGF4 plus heparin"): "mouse embryonic stem cells", ("2", "NDST1", "HS presented in trans"): "embryonic stem cells in which NDST1 and NDST2 were targeted",
    ("2", "NDST1", "soluble heparin"): "embryonic stem cells in which NDST1 and NDST2 were targeted", ("2", "MPI", "Inhibiting the HBP"): "names no compound",
    ("2", "GALE", "monosaccharides"): "names no sugar", ("2", "G6PC3", "fructose"): "not sustained long enough for functional improvement",
    ("2", "CRPPA", "ribitol"): "restored CDP-ribitol concentrations", ("2", "SEC63", "4-phenylbutyrate"): "changed the appearance of the endoplasmic reticulum",
    ("2", "FKRP", "ribitol"): "registry posts no results (NCT05775848)", ("2", "NGLY1", "GS-100"): "registry posts no results (NCT06199531)",
    ("2", "B4GALNT1", "LIGA-20"): "does not say which of them were given LIGA20",
    ("3", "CAD", "orotate"): "1 percent orotic acid induced non-alcoholic fatty liver disease",
}


def test_the_rows_that_the_third_reading_found_not_fully_borne_out_by_their_records_carry_a_sentence_that_says_what_the_record_shows(tables, ctx):
    lists = tables["lists"]
    notes = B.read_audit_notes(AUDIT_NOTES_FILE, ctx.checked)
    assert len(THIRD_READING) == 36 and len(notes) == 39 + 36, "38 sentences of the third reading, and the two of calcium and calcium gluconate for TMEM165 left with the rows that the owner withdrew"
    for (group, gene, item), phrase in THIRD_READING.items():
        row = lists[(lists["gene"] == gene) & (lists["intervention"] == item) & (lists["group"] == group)]
        assert len(row) >= 1, (gene, item)
        assert all(phrase in cell for cell in row["caveats"]), (gene, item, phrase)
        assert any(n["table"] == "lists" and n["gene"] == gene and B.fold_name(n["intervention"]) == B.fold_name(item) and phrase in n["text"] for n in notes), (gene, item, "the sentence is a note of the file")
    # a sentence about a trial that has no posted result says only what the registry states (design, status, enrollment) and never a result
    for gene, item in (("FKRP", "ribitol"), ("NGLY1", "GS-100")):
        text = next(n["text"] for n in notes if n["gene"] == gene and B.fold_name(n["intervention"]) == B.fold_name(item))
        assert "is registered as active and not recruiting" in text and re.search(r"the registry posts no results \(NCT\d{8}\)\.$", text), text
        assert not re.search(r"\b(improv|reduc|effective|efficacy of|significant|benefit)", text), text


# ---------------------------------------------------------------------------------------------------------------------------------- donor avoids that the second reading withdrew
def test_the_donor_avoid_that_the_second_reading_withdrew_has_its_finding_and_its_records_and_is_in_no_table_and_is_no_lead_and_is_counted(tables, ctx, facts):
    assert [(w["gene"], w["family"], w["item"], w["reason"]) for w in B.DONOR_AVOIDS_WITHDRAWN] == [("GNPNAT1", "n_acetylglucosamine", "N-acetylglucosamine", "own_activation_route")]
    withdrawn = B.DONOR_AVOIDS_WITHDRAWN[0]
    assert withdrawn["withdrawn"] == "1 Dec 2026, second reader" and withdrawn["finding"].isascii() and EM_DASH not in withdrawn["finding"] and "NAGK" in withdrawn["finding"] and "PGM3" in withdrawn["finding"]
    assert [r.split(" ")[1] for r in withdrawn["records_checked"]] == ["Q96EK6", "Q9UJ70", "O95394"], "GNPNAT1, the kinase that phosphorylates the sugar (NAGK) and PGM3, the next step"
    assert all(r.isascii() and EM_DASH not in r for r in withdrawn["records_checked"])
    pairs = ctx.donor_pairs[(ctx.donor_pairs["gene"] == "GNPNAT1") & (ctx.donor_pairs["status"] == "disqualified")]
    assert len(pairs) >= 1 and set(pairs["reasons"]) == {"own_activation_route"}, "the donor module, which is frozen, still disqualifies the pair: the withdrawal is made in the builder"
    avoid, lists = tables["avoid"], tables["lists"]
    assert not ((avoid["gene"] == "GNPNAT1")).any(), "the pair appears in no tried-or-avoid row"
    mine = lists[lists["gene"] == "GNPNAT1"]
    assert not (mine["library_id"] == "T4:07891").any() and not mine["intervention"].str.contains("acetylglucosamine", case=False).any(), "and is not promoted to a lead of group 3 either"
    assert ((avoid["gene"] == "PGM3") & (avoid["intervention"] == "N-acetylglucosamine")).any(), "the step that the sugar cannot bypass keeps its row"
    stages = facts["counts"]["predicted_stages"]["value"]
    assert stages["donor-disqualified pairs withdrawn after the second reading (in no table)"] == 1
    assert stages["dropped: the pair is a donor avoid pair that was withdrawn after the second reading, and a withdrawn pair is not promoted to a lead"] == 1
    assert facts["counts"]["donor_avoids_withdrawn"]["value"][0]["gene"] == "GNPNAT1" and facts["counts"]["donor_avoids_withdrawn"]["limit"]
    genes = tables["genes"].set_index("gene")
    assert genes.loc["GNPNAT1", "n_avoid"] == "0" and not genes.loc["GNPNAT1", "status_statement"].endswith(B.AVOID_SUFFIX)


def test_every_pair_that_the_donor_module_disqualifies_for_lying_on_a_route_or_regulating_one_is_withdrawn_or_was_checked_and_kept(ctx):
    pairs = ctx.donor_pairs[ctx.donor_pairs["status"] == "disqualified"]
    route = pairs[pairs["reasons"].str.contains("own_activation_route|regulator_of_donor_pathway")]
    found = {(g, f) for g, f in zip(route["gene"], route["donor_family"])}
    withdrawn = {(w["gene"], w["family"]) for w in B.DONOR_AVOIDS_WITHDRAWN}
    checked = set(B.DONOR_ROUTE_PAIRS_CHECKED)
    assert found == withdrawn | checked, f"a pair of the module that nobody checked, or a check of a pair that the module no longer has: {sorted(found ^ (withdrawn | checked))}"
    assert not withdrawn & checked and len(checked) == 10 and all(v.startswith("UniProt ") and v.isascii() for v in B.DONOR_ROUTE_PAIRS_CHECKED.values())


def test_a_withdrawn_donor_avoid_is_dropped_from_the_entries_and_its_lead_is_dropped_from_group_3_and_would_be_promoted_without_the_drop(ctx):
    entry = lambda gene, family, reason="own_activation_route": {"gene": gene, "form": f"{gene}-CDG", "intervention_key": "T4:07891", "ids": ["T4:07891"], "donor_reasons": [reason], "main_reason": reason, "family": family}   # noqa: E731
    kept, gone = B.withdraw_donor_avoids([entry("GNPNAT1", "n_acetylglucosamine"), entry("PGM3", "n_acetylglucosamine"), entry("GNPNAT1", "n_acetylglucosamine", "dominant_or_gain_of_function"),
                                          entry("GNPNAT1", "mannose")])
    assert [(e["gene"], e["family"], e["main_reason"]) for e in gone] == [("GNPNAT1", "n_acetylglucosamine", "own_activation_route")]
    assert [(e["gene"], e["family"]) for e in kept] == [("PGM3", "n_acetylglucosamine"), ("GNPNAT1", "n_acetylglucosamine"), ("GNPNAT1", "mannose")], "only the pair, the reason and the sugar that were checked"
    candidates = B.predicted_candidates(ctx, Counter())
    assert any(c["gene"] == "GNPNAT1" and c["tid"] == "T4:07891" for c in candidates), "the frozen ranker lists the sugar for GNPNAT1"
    _, withdrawn = B.withdraw_donor_avoids(B.donor_avoid_entries(ctx))
    assert [(w["gene"], w["family"]) for w in withdrawn] == [("GNPNAT1", "n_acetylglucosamine")]
    names = lambda items: {(i["gene"], i["row"]["intervention"]) for i in items}   # noqa: E731
    counted: Counter = Counter()
    with_drop = names(B.predicted_group_rows(ctx, candidates, [], set(), counted, [], withdrawn))
    without = names(B.predicted_group_rows(ctx, candidates, [], set(), Counter(), [], None))
    assert ("GNPNAT1", "N-acetylglucosamine") not in with_drop and ("GNPNAT1", "N-acetylglucosamine") in without, "without the drop, taking the avoid row away would promote the lead"
    assert with_drop == without - {("GNPNAT1", "N-acetylglucosamine")} and counted["dropped: the pair is a donor avoid pair that was withdrawn after the second reading, and a withdrawn pair is not promoted to a lead"] == 1


# ---------------------------------------------------------------------------------------------------------------------------------- the approval of an item
def test_the_approval_of_an_item_is_phase_4_when_a_library_drug_has_it_and_otherwise_says_whether_the_item_was_not_looked_up_or_not_confirmed(ctx):
    catalog = ctx.catalog
    phase4 = "T4:07432"
    nutrient_only = next(t for t in sorted(catalog.nutrient_name) if not catalog.in_drug(t))
    not_phase_4 = next(t for t, m in sorted(catalog.drug_meta.items()) if m["approval_basis"] != "chembl_35_max_phase_4")
    assert catalog.in_drug(phase4) and catalog.approval_of(phase4) == B.APPROVAL_PHASE4 and catalog.approval_of(not_phase_4) == B.APPROVAL_UNCONFIRMED and not catalog.in_drug("T4:11708")
    one = lambda kind, ids: B.approval_and_note(kind, catalog, ids)   # noqa: E731
    assert one("approved drug", [phase4]) == (B.APPROVAL_PHASE4, "")
    assert one("approved drug", ["name:heparin"]) == (B.APPROVAL_UNCONFIRMED, "approval_not_looked_up"), "an item that no library holds cannot have a ChEMBL phase"
    assert one("approved drug", []) == (B.APPROVAL_UNCONFIRMED, "approval_not_looked_up")
    assert one("approved drug", ["T4:11708"]) == (B.APPROVAL_UNCONFIRMED, "approval_not_looked_up"), "an identifier of the master library that is in neither scored library"
    assert one("approved drug", [nutrient_only]) == (B.APPROVAL_UNCONFIRMED, "approval_not_looked_up"), "an item that only the nutrient library holds has no drug record"
    assert one("approved drug", [not_phase_4]) == (B.APPROVAL_UNCONFIRMED, "approval_unconfirmed"), "a library drug whose record does not show phase 4"
    assert one("approved drug", ["name:heparin", phase4]) == (B.APPROVAL_PHASE4, "")
    assert [one(k, ["name:x"]) for k in ("nutrient", "diet", "biologic", "investigational", "gene or cell therapy")] == [
        (B.APPROVAL_SUPPLEMENT, ""), (B.APPROVAL_NOT_MEDICINE, ""), (B.APPROVAL_INVESTIGATIONAL, ""), (B.APPROVAL_INVESTIGATIONAL, ""), (B.APPROVAL_INVESTIGATIONAL, "")]
    p4, sup, unc, inv = B.APPROVAL_PHASE4, B.APPROVAL_SUPPLEMENT, B.APPROVAL_UNCONFIRMED, B.APPROVAL_INVESTIGATIONAL
    combo = lambda status, unknown=False: B.approval_and_note("combination", catalog, [], status, unknown)   # noqa: E731
    assert combo([p4, p4]) == (p4, "") and combo([p4, sup]) == (p4, "") and combo([sup, sup]) == (sup, ""), "every medicine of a combination is phase 4, and a supplement is a supplement"
    assert combo([p4, p4], True) == (unc, "approval_not_looked_up") and combo([sup], True) == (unc, "approval_not_looked_up") and combo([]) == (unc, "approval_not_looked_up")
    assert combo([unc, p4]) == (unc, "approval_unconfirmed") and combo([inv, p4]) == (inv, "") and combo([inv, p4], True) == (inv, "")
    assert B.approval_for("approved drug", catalog, [phase4]) == p4 and B.CAVEATS["approval_not_looked_up"] != B.CAVEATS["approval_unconfirmed"]
    assert B.CAVEATS["approval_not_looked_up"] == "This project did not look up the approval of this item, or of a part of it, because it is not in its drug library; check that a human product exists."


def test_a_row_says_in_its_caveats_why_its_approval_is_not_confirmed_and_a_combination_of_phase_4_medicines_has_phase_4(ctx):
    rows = [ev("A1", "GALNT3", "heparin", unmapped_id="name:heparin", item_key="name:heparin", form_label="GALNT3-CDG", form="recessive", kind="approved drug"),
            ev("A2", "GALNT3", "denosumab", unmapped_id="name:denosumab", item_key="name:denosumab", form_label="GALNT3-CDG", form="recessive", kind="approved drug"),
            ev("A3", "GFPT1", "albuterol plus pyridostigmine bromide", item_key="combo:T4:06882+T4:11236", combination_components="T4:06882;T4:11236", kind="combination", form_label="GFPT1-CDG", form="recessive"),
            ev("A4", "PIGA", "carbamazepine plus ketogenic diet", item_key="combo:T4:02371+name:ketogenic diet", combination_components="T4:02371;ketogenic diet", kind="combination", form_label="PIGA-CDG", form="recessive"),
            ev("A5", "MPI", "empagliflozin", library_id="T4:07432", form_label="MPI-CDG", form="recessive", kind="approved drug")]
    result = build_from(ctx, rows)
    heparin, denosumab = table_row(result, "GALNT3", "GALNT3-CDG", "heparin"), table_row(result, "GALNT3", "GALNT3-CDG", "denosumab")
    assert heparin["approval_status"] == B.APPROVAL_UNCONFIRMED and B.CAVEATS["approval_not_looked_up"] in heparin["caveats"] and B.CAVEATS["approval_unconfirmed"] not in heparin["caveats"]
    assert denosumab["approval_status"] == B.APPROVAL_PHASE4 and "did not look up" not in denosumab["caveats"], "denosumab was looked up by hand in ChEMBL"
    both = table_row(result, "GFPT1", "GFPT1-CDG", "albuterol plus pyridostigmine bromide")
    assert both["approval_status"] == B.APPROVAL_PHASE4 and "approval" not in both["caveats"].casefold() and both["intervention_kind"] == "combination"
    part = table_row(result, "PIGA", "PIGA-CDG", "carbamazepine plus ketogenic diet")
    assert part["approval_status"] == B.APPROVAL_UNCONFIRMED and B.CAVEATS["approval_not_looked_up"] in part["caveats"], "a part that no library holds"
    assert table_row(result, "MPI", "MPI-CDG", "empagliflozin")["approval_status"] == B.APPROVAL_PHASE4


def test_the_items_whose_approval_was_looked_up_by_hand_are_named_with_their_chembl_record(facts):
    assert set(B.APPROVALS_LOOKED_UP) == {"name:denosumab"}
    for key, entry in B.APPROVALS_LOOKED_UP.items():
        assert key.startswith("name:") and re.fullmatch(r"CHEMBL[0-9]+", entry["chembl_id"]) and entry["max_phase"] == 4 and entry["looked_up"] == "1 Dec 2026, second reader"
    assert B.APPROVALS_LOOKED_UP["name:denosumab"]["chembl_id"] == "CHEMBL1237023"
    value = facts["counts"]["approval_looked_up_by_hand"]
    assert value["value"] == [{"item": "name:denosumab", **B.APPROVALS_LOOKED_UP["name:denosumab"]}] and value["limit"]


def test_every_row_of_the_real_table_with_an_unconfirmed_approval_says_why_and_no_row_with_phase_4_or_another_status_carries_the_sentence(tables, ctx):
    lists = tables["lists"]
    old, new = B.CAVEATS["approval_unconfirmed"], B.CAVEATS["approval_not_looked_up"]
    unconfirmed = lists[lists["approval_status"] == B.APPROVAL_UNCONFIRMED]
    assert len(unconfirmed) >= 30
    for r in unconfirmed.to_dict("records"):
        parts = [i for i in r["library_id"].split("+") if i]
        in_library = [i for i in parts if ctx.catalog.in_drug(i)]
        if len(in_library) == len(parts) and parts:
            assert old in r["caveats"] and new not in r["caveats"], (r["gene"], r["intervention"], "every part is a library drug whose record does not show phase 4")
        else:
            assert new in r["caveats"] and old not in r["caveats"], (r["gene"], r["intervention"], "an item or a part that no drug library holds was not looked up")
    others = lists[lists["approval_status"] != B.APPROVAL_UNCONFIRMED]
    assert not others["caveats"].str.contains(old, regex=False).any() and not others["caveats"].str.contains(new, regex=False).any()
    combinations = lists[(lists["approval_status"] == B.APPROVAL_PHASE4) & (lists["intervention_kind"] == "combination")]
    assert len(combinations) >= 8, "the combinations of library medicines that all have phase 4"
    for r in combinations.to_dict("records"):
        parts = r["library_id"].split("+")
        assert all(p.startswith("T4:") for p in parts) and all(ctx.catalog.in_nutrient(p) or (ctx.catalog.in_drug(p) and ctx.catalog.approval_of(p) == B.APPROVAL_PHASE4) for p in parts), (r["gene"], r["intervention"])
    assert not (lists["caveats"].str.contains(old, regex=False) & lists["caveats"].str.contains(new, regex=False)).any(), "a row says one thing about its approval"
    assert (lists[(lists["gene"] == "GALNT3") & (lists["intervention"] == "denosumab")]["approval_status"] == B.APPROVAL_PHASE4).all()
    named = lists[lists["intervention"].isin(["corticosteroids", "heparin", "Eculizumab", "ixekizumab", "romiplostim"])]
    assert len(named) >= 5 and set(named["approval_status"]) == {B.APPROVAL_UNCONFIRMED} and named["caveats"].str.contains(new, regex=False).all(), "plainly approved medicines that no library holds say that they were not looked up"


# ---------------------------------------------------------------------------------------------------------------------------------- a supply lead for a gain-of-function form
def test_the_display_rule_names_the_one_form_that_the_rescue_map_calls_a_gain_of_function_and_the_family_that_it_hides(ctx):
    assert B.GAIN_OF_FUNCTION_FAMILIES == ("supply",) and set(B.GAIN_OF_FUNCTION_FORMS) == {("GNE", "GNE-CDG(ad)")}
    entry = B.GAIN_OF_FUNCTION_FORMS[("GNE", "GNE-CDG(ad)")]
    assert entry["decided"] == "1 Dec 2026, second reader" and "sialuria" in entry["why"] and any("Q9Y223" in r for r in entry["records_checked"]) and all(r.isascii() and EM_DASH not in r for r in entry["records_checked"])
    rescue = pd.read_csv(REPO / "repurposing_v3" / "shared" / "cdg_gene_rescue_map.csv", dtype=str, keep_default_na=False)
    dominant = rescue[rescue["inheritance"].str.contains("ad|MONOALLELIC", case=False, regex=True) & ~rescue["inheritance"].str.contains("X-LINKED")]
    gain = {(g, f) for g, f, mechanism in zip(dominant["gene"], dominant["mechanism_label"], dominant["disease_mechanism_assessment"]) if re.search(r"superactivity|gain.of.function", mechanism, re.I)}
    assert len(dominant) == 13 and gain == set(B.GAIN_OF_FUNCTION_FORMS), "the rule names the forms that the catalog calls a gain of function, and a new one in the catalog fails here until it is read"
    forms = {(u.gene, u.form): u.cls for u in ctx.units}
    assert forms[("GNE", "GNE-CDG(ad)")] == "dominant" and forms[("GNE", "GNE-CDG(ar)")] == "recessive"


def test_a_supply_lead_for_a_gain_of_function_form_is_not_in_group_3_and_is_a_tried_or_avoid_row_that_says_it_is_a_rule_of_this_project(tables, facts):
    lists, avoid = tables["lists"], tables["avoid"]
    dominant3 = lists[(lists["inheritance"] == "dominant") & (lists["group"] == "3")]
    assert dominant3.empty, "before the rule the one group 3 row of a dominant form was N-acetyl-D-mannosamine for GNE-CDG(ad); no dominant form has a predicted lead now"
    assert not ((lists["disease_form"] == "GNE-CDG(ad)") & (lists["intervention"] == "N-acetyl-D-mannosamine")).any()
    row = avoid[(avoid["gene"] == "GNE") & (avoid["disease_form"] == "GNE-CDG(ad)") & (avoid["intervention"] == "N-acetyl-D-mannosamine")]
    assert len(row) == 1
    row = row.iloc[0]
    assert row["reason_type"] == "documented mechanistic reason" and row["evidence_records"] == "" and row["evidence_quote"] == "" and row["library_id"] == "T4:06265"
    assert row["note"].startswith("N-acetyl-D-mannosamine is not offered for GNE-CDG(ad): it was predicted as a supply of the product of GNE")
    assert "gain-of-function form" in row["note"] and "sialuria" in row["note"] and "lacks feedback inhibition" in row["note"] and row["note"].endswith(B.RULE_OF_THIS_PROJECT)
    recessive = lists[(lists["disease_form"] == "GNE-CDG(ar)") & (lists["intervention"] == "N-acetyl-D-mannosamine")]
    assert list(recessive["group"]) == ["1"], "the recessive form keeps its evidence row: the rule touches no evidence"
    stages = facts["counts"]["predicted_stages"]["value"]
    assert stages["dropped: a supply lead for a gain-of-function form is not shown in group 3 (a display rule of the second reading) and the pair is a tried-or-avoid row"] == 1
    assert facts["counts"]["predicted_leads_hidden_for_gain_of_function_forms"]["value"] == [{"gene": "GNE", "form": "GNE-CDG(ad)", "item": "N-acetyl-D-mannosamine"}]
    assert facts["counts"]["gain_of_function_forms"]["value"][0]["form"] == "GNE-CDG(ad)" and facts["counts"]["gain_of_function_forms"]["limit"]
    genes = tables["genes"].set_index("gene")
    assert genes.loc["GNE", "n_group3"] == "0" and genes.loc["GNE", "n_avoid"] == "3" and genes.loc["GNE", "first_group3"] == ""


def test_the_display_rule_is_what_hides_the_lead_it_hides_only_the_family_and_the_form_that_it_names_and_it_counts_each_candidate_once(ctx, monkeypatch):
    def run():
        accounting: Counter = Counter()
        hidden: list = []
        items = B.predicted_group_rows(ctx, B.predicted_candidates(ctx, accounting), [], set(), accounting, [], None, hidden)
        return {(i["gene"], i["form"], i["row"]["intervention"]) for i in items}, hidden, accounting, len(items)
    shown, hidden, accounting, n_items = run()
    key = ("GNE", "GNE-CDG(ad)", "N-acetyl-D-mannosamine")
    assert key not in shown and [(c["gene"], c["form"], c["tid"]) for c in hidden] == [("GNE", "GNE-CDG(ad)", "T4:06265")]
    stage = "dropped: a supply lead for a gain-of-function form is not shown in group 3 (a display rule of the second reading) and the pair is a tried-or-avoid row"
    assert accounting[stage] == 1 and accounting["candidates (gene, form, track, item)"] - sum(n for k, n in accounting.items() if k.startswith(("dropped", "collapsed", "left the main list"))) == n_items
    rows = B.gain_of_function_avoid_rows(ctx, hidden + hidden)
    assert len(rows) == 1 and rows[0]["intervention"] == "N-acetyl-D-mannosamine", "a pair predicted in two tracks is one row"
    monkeypatch.setattr(B, "GAIN_OF_FUNCTION_FORMS", {})
    without, none, counted, _ = run()
    assert key in without and none == [] and counted[stage] == 0, "without the rule the lead is shown"
    assert without - {key} == shown, "and the rule changes nothing else"
    monkeypatch.undo()
    monkeypatch.setattr(B, "GAIN_OF_FUNCTION_FAMILIES", ("reduce",))
    other_family, _, _, _ = run()
    assert key in other_family, "a lead of another family is not hidden: the rule names the family supply"
    monkeypatch.undo()
    monkeypatch.setattr(B, "GAIN_OF_FUNCTION_FORMS", {("GNE", "GNE-CDG(ar)"): B.GAIN_OF_FUNCTION_FORMS[("GNE", "GNE-CDG(ad)")]})
    other_form, _, _, _ = run()
    assert key in other_form, "a lead of another form is not hidden: the rule names the form"


def test_a_build_without_evidence_makes_the_avoid_row_of_the_hidden_lead_and_the_row_is_not_repeated_in_a_group(ctx):
    result = build_from(ctx, [])
    row = result.avoid[(result.avoid["gene"] == "GNE") & (result.avoid["disease_form"] == "GNE-CDG(ad)") & (result.avoid["intervention"] == "N-acetyl-D-mannosamine")]
    assert len(row) == 1 and row.iloc[0]["note"].endswith(B.RULE_OF_THIS_PROJECT)
    assert not ((result.lists["disease_form"] == "GNE-CDG(ad)") & (result.lists["group"] == "3")).any(), "the gain-of-function form has no predicted lead left"
    assert ((result.lists["disease_form"] == "GNE-CDG(ar)") & (result.lists["group"] == "3") & (result.lists["intervention"] == "N-acetyl-D-mannosamine")).any(), "the recessive form keeps the lead when no evidence row replaces it"
    assert result.facts["counts"]["predicted_leads_hidden_for_gain_of_function_forms"]["value"] == [{"gene": "GNE", "form": "GNE-CDG(ad)", "item": "N-acetyl-D-mannosamine"}]
    evidence = build_from(ctx, [ev("G1", "GNE", "N-acetyl-D-mannosamine", library_id="T4:06265", form_label="GNE-CDG(ad)", form="dominant", kind="nutrient", record_ids="12345678")])
    kept = table_row(evidence, "GNE", "GNE-CDG(ad)", "N-acetyl-D-mannosamine")
    assert kept and kept["group"] == "1", "evidence is never touched by the display rule: a pair with an evidence row stays in its group"
    assert evidence.avoid[(evidence.avoid["gene"] == "GNE") & (evidence.avoid["intervention"] == "N-acetyl-D-mannosamine")].empty


WITHDRAWN_BY_THE_OWNER = {("B4GALT1", "T4:07891"), ("GALE", "T4:01535"), ("SLC26A2", "T4:12392"), ("SRD5A3", "T4:00686"), ("TMEM165", "T4:07952"), ("TMEM165", "T4:06900")}
WITHDRAWN_STAGE = "dropped: the lead was withdrawn by the owner after the third reading (a display rule of 1 Dec 2026), and the pair is in no table"


def test_the_list_of_withdrawn_predictions_names_the_five_leads_that_the_owner_withdrew_each_with_the_entries_that_were_checked():
    assert {(w["gene"], w["library_id"]) for w in B.PREDICTIONS_WITHDRAWN} == WITHDRAWN_BY_THE_OWNER and len(B.PREDICTIONS_WITHDRAWN) == 6
    for w in B.PREDICTIONS_WITHDRAWN:
        assert w["decided"] == "1 Dec 2026, owner" and w["finding"].endswith(".") and w["records_checked"], w
        assert all(r.isascii() and EM_DASH not in r for r in w["records_checked"]) and EM_DASH not in w["finding"], w
        assert all(r.startswith(("UniProt ", "ChEMBL", "PMID ")) for r in w["records_checked"]), "each entry that was read is named by its source"


def test_a_withdrawn_prediction_is_in_no_table_and_the_facts_name_it(tables, facts):
    lists, avoid = tables["lists"], tables["avoid"]
    for gene, library_id in WITHDRAWN_BY_THE_OWNER:
        assert not ((lists["gene"] == gene) & (lists["library_id"] == library_id)).any(), (gene, library_id, "the lead is in no group")
        assert not ((avoid["gene"] == gene) & (avoid["library_id"] == library_id)).any(), (gene, library_id, "and it is no tried-or-avoid row either")
    assert lists[lists["group"] == "3"].shape[0] == 15 and lists[lists["group"] == "3"]["gene"].nunique() == 8
    genes = tables["genes"].set_index("gene")
    for gene in ("B4GALT1", "GALE", "SRD5A3", "TMEM165"):
        assert genes.loc[gene, "n_group3"] == "0" and genes.loc[gene, "first_group3"] == "", gene
    named = facts["counts"]["predicted_leads_withdrawn"]
    assert {(w["gene"], w["library_id"]) for w in named["value"]} == WITHDRAWN_BY_THE_OWNER and named["limit"] and all(w["records_checked"] and w["finding"] for w in named["value"])
    assert facts["counts"]["predicted_stages"]["value"][WITHDRAWN_STAGE] >= 6


def test_the_withdrawal_drops_exactly_the_named_leads_and_counts_each_candidate_and_without_it_they_are_shown_again(ctx, monkeypatch):
    def run():
        accounting: Counter = Counter()
        items = B.predicted_group_rows(ctx, B.predicted_candidates(ctx, accounting), [], set(), accounting, [], None, [])
        return {(i["gene"], i["row"]["library_id"]) for i in items}, accounting, len(items)
    shown, accounting, n_items = run()
    assert not shown & WITHDRAWN_BY_THE_OWNER and accounting[WITHDRAWN_STAGE] >= 6
    assert accounting["candidates (gene, form, track, item)"] - sum(n for k, n in accounting.items() if k.startswith(("dropped", "collapsed", "left the main list"))) == n_items
    monkeypatch.setattr(B, "PREDICTIONS_WITHDRAWN", ())
    without, counted, _ = run()
    assert WITHDRAWN_BY_THE_OWNER <= without and counted[WITHDRAWN_STAGE] == 0, "without the rule the six leads are shown"
    assert without - WITHDRAWN_BY_THE_OWNER == shown, "and the rule changes nothing else"


HORMONE_LEADS = {"dehydroepiandrosterone", "progesterone", "4-androstene-3,17-dione", "5-alpha-dihydrotestosterone", "5alpha-androstane-3,17-dione", "testosterone"}


def test_a_hormone_is_found_by_the_atc_class_of_its_library_row_or_by_the_name_of_a_steroid_hormone():
    assert curated.HORMONE_ATC_PREFIXES == ("G03", "H01", "H02", "H03") and curated.HORMONE_REASON == "hormone: not a supplement, and its effects reach far beyond the gene"
    for name in ("androstenedione", "4-androstene-3,17-dione", "testosterone", "5-alpha-dihydrotestosterone", "estrone", "estriol", "estradiol", "estradiol valerate", "progesterone", "17-hydroxyprogesterone",
                 "pregnenolone", "cortisol", "hydrocortisone", "cortisone", "corticosterone", "dehydroepiandrosterone", "ANDROSTERONE"):
        assert curated.is_hormone([name], []), name
    for name in ("azelaic acid", "mannose", "D-galactose", "metformin", "manganese", "estramustine", "cholecalciferol", "ergocalciferol", "atorvastatin", ""):
        assert not curated.is_hormone([name], []), name
    for code in ("G03AA07", "H01BA02", "H02AB02", "H03AA01", "H03BB01"):
        assert curated.is_hormone(["a name that matches nothing"], [code]), code
    for code in ("A11CC05", "G04BE03", "H05BX01", "L01EB02", "R06AX29"):
        assert not curated.is_hormone(["a name that matches nothing"], [code]), code
    assert curated.atc_codes("R06AX29;S01GX13; ") == ["R06AX29", "S01GX13"] and curated.atc_codes("") == []
    assert curated.is_hormone(["azelaic acid"], ["D01AE23", "H03AA01"]), "one code of several is enough"


def test_the_atc_class_alone_excludes_a_lead_in_either_track_and_an_ordinary_lead_stays(ctx):
    catalog = ctx.catalog
    by_atc = [t for t, codes in sorted(catalog.atc.items()) if any(c.startswith(curated.HORMONE_ATC_PREFIXES) for c in codes) and catalog.in_drug(t)
              and not any(curated.HORMONE_NAME_PATTERN.search(catalog.library_name(m)) for m in catalog.same_item(t))]
    assert len(by_atc) > 20, "many hormones are known by their ATC class only (thyroid hormones, corticosteroids, gonadotropins)"
    for tid in by_atc[:25]:
        assert catalog.exclusion_reason(tid, "drug", "SRD5A3", "supply") == curated.HORMONE_REASON, tid
    nutrient_side = [t for t in by_atc if catalog.in_nutrient(t)]
    for tid in nutrient_side[:5]:
        assert catalog.exclusion_reason(tid, "nutrient", "SRD5A3", "supply") == curated.HORMONE_REASON, tid
    by_name = [t for t in sorted(catalog.nutrient_name) if curated.HORMONE_NAME_PATTERN.search(catalog.nutrient_name[t]) and not catalog.atc.get(t)]
    assert by_name and all(catalog.exclusion_reason(t, "nutrient", "SRD5A3", "supply") == curated.HORMONE_REASON for t in by_name[:10]), "a steroid known by its name only, in the nutrient track"
    assert catalog.exclusion_reason("T4:00686", "drug", "SRD5A3", "supply") is None and not catalog.is_hormone("T4:00686"), "azelaic acid is no hormone"
    assert catalog.exclusion_reason("T4:11906", "nutrient", "PGM1", "donor loading") is None, "the sugar that a donor-loading lead gives is no hormone"


def test_the_hormones_leave_group_3_in_both_tracks_and_are_counted_and_listed_under_their_own_reason(built, ctx, tables, facts):
    result, _ = built
    key = f"excluded: {curated.HORMONE_REASON}"
    gone = [e for e in result.excluded if e["reason"] == curated.HORMONE_REASON]
    assert result.facts["counts"]["predicted_stages"]["value"][key] == len(gone) == 6
    assert {e["item"] for e in gone} == HORMONE_LEADS and {e["gene"] for e in gone} == {"SRD5A3"} and {e["track"] for e in gone} == {"drug", "nutrient"}, "both tracks"
    lists = tables["lists"]
    srd = lists[(lists["gene"] == "SRD5A3") & (lists["group"] == "3")]
    assert list(srd["intervention"]) == [], "the steroid leads of SRD5A3 leave group 3, and azelaic acid, which is no hormone, is a lead that the owner withdrew"
    assert not lists["intervention"].str.casefold().isin(HORMONE_LEADS).any()
    for r in lists[lists["group"] == "3"].to_dict("records"):
        assert not ctx.catalog.is_hormone(r["library_id"]), (r["gene"], r["intervention"])
    listed = facts["counts"]["predicted_leads_excluded"]["value"]
    assert [e for e in listed if e["reason"] == curated.HORMONE_REASON] == [e for e in result.excluded if e["reason"] == curated.HORMONE_REASON] and len(listed) == len(result.excluded)
    assert listed == sorted(listed, key=lambda e: (e["reason"], e["gene"], e["track"], e["item"], e["library_id"])) and all(set(e) == {"gene", "track", "item", "library_id", "reason"} for e in listed)
    assert facts["counts"]["predicted_leads_excluded"]["limit"] and EM_DASH not in facts["counts"]["predicted_leads_excluded"]["limit"]
    notes = (ATLAS / B.NOTES_FILE).read_text(encoding="utf-8")
    assert "Hormones are not supplements (decision of 30 Nov 2026)." in notes and curated.HORMONE_REASON in notes and "6 predicted leads left under it" in notes


def test_an_evidence_row_of_a_hormone_is_never_touched_by_the_exclusion_of_hormones(ctx, monkeypatch):
    monkeypatch.setattr(B, "PREDICTIONS_WITHDRAWN", ())      # the owner withdrew azelaic acid for SRD5A3; without that rule it is the one lead that stays
    result = build_from(ctx, [ev("H1", "SRD5A3", "testosterone", library_id="T4:06691", form_label="SRD5A3-CDG", form="recessive", kind="nutrient", record_ids="12345678"),
                              ev("H2", "SRD5A3", "progesterone", library_id="T4:09320", form_label="SRD5A3-CDG", form="recessive", kind="approved drug", design="patient cells or disease model",
                                 e_level_derived="E3", outcome_kind="cellular")])
    kept = {r["intervention"]: r for r in result.lists[result.lists["gene"] == "SRD5A3"].to_dict("records")}
    assert kept["testosterone"]["group"] == "1" and kept["testosterone"]["evidence_records"] == "PMID:12345678" and kept["progesterone"]["group"] == "2", "evidence rows of hormones stay in their groups"
    group3 = {name for name, r in kept.items() if r["group"] == "3"}
    assert group3 == {"azelaic acid"} and not group3 & HORMONE_LEADS, "and the predicted leads of the same hormones stay out of group 3"
    stages = result.facts["counts"]["predicted_stages"]["value"]
    assert stages[f"excluded: {curated.HORMONE_REASON}"] == 6, "an evidence row is not counted as an excluded lead"
    assert {e["item"] for e in result.excluded if e["reason"] == curated.HORMONE_REASON} == HORMONE_LEADS


def test_the_record_of_a_rule_comes_from_the_release_file_when_it_exists_and_otherwise_from_the_training_labels(tmp_path):
    training = B.load_rule_sentences(record_file=None)
    limit = "this is the rule's past record, not the chance that this lead works in CDG"
    assert ("drug", "M3_approved") in training and all(limit in s or s.startswith("This rule listed no lead") for s in training.values())
    assert all("never seen" not in s for s in training.values()), "no blind part before block D is scored"
    release_file = tmp_path / "rule_track_record_v5.csv"
    pd.DataFrame([{"track": "drug", "rule": "M3_approved", "sentence": "A sentence of the release."}]).to_csv(release_file, index=False)
    replaced = B.load_rule_sentences(record_file=release_file)
    assert replaced[("drug", "M3_approved")] == "A sentence of the release." and replaced[("drug", "T1a")] == training[("drug", "T1a")]


def test_the_scorecard_is_read_from_the_scorer_output_and_each_block_gets_its_role(tmp_path):
    scorer = pd.DataFrame([
        {"track": "drug", "block": "D", "model": "P1", "covered": 77, "top10_hits": 11, "mpr": 0.111, "mrr": 0.222, "verdict": "validated", "clusters": 30, "gene_shuffle_p": 0.001, "power_class": "confirmatory",
         "registered_test_passed": True, "registered_test_reasons": ""},
        {"track": "drug", "block": "C", "model": "P2", "covered": 44, "top10_hits": 5, "mpr": 0.333, "mrr": 0.077, "verdict": "not validated", "clusters": 24, "gene_shuffle_p": 0.11, "power_class": "confirmatory",
         "registered_test_passed": "", "registered_test_reasons": ""}])
    path = tmp_path / "scorecard.csv"
    scorer.to_csv(path, index=False)
    card = B.load_scorecard(path=path, marker=tmp_path / "none.json")
    assert list(card.columns) == B.SCORECARD_COLUMNS and list(card["block_role"]) == ["blind", "used before"]
    assert card.iloc[0]["mean_percentile_rank"] == "0.111" and card.iloc[0]["reciprocal_rank"] == "0.222" and card.iloc[0]["registered_test_passed"] == "True" and card.iloc[1]["registered_test_passed"] == ""
    assert {k: B.BLOCK_ROLES[k] for k in ("dev_v4", "v3_B_regression", "C", "D")} == {"dev_v4": "training", "v3_B_regression": "used before", "C": "used before", "D": "blind"}
    scorer.assign(block=["D", "E"]).to_csv(path, index=False)
    with pytest.raises(ValueError, match="no role"):
        B.load_scorecard(path=path, marker=tmp_path / "none.json")
    marker = tmp_path / "marker.json"
    marker.write_text(json.dumps({"result": "block D could not be built"}), encoding="utf-8")
    not_built = B.load_scorecard(path=tmp_path / "absent.csv", marker=marker)
    assert list(not_built["verdict"]) == [B.COULD_NOT_BE_BUILT] * 2 and list(not_built["track"]) == ["drug", "nutrient"]
    header_only = B.load_scorecard(path=tmp_path / "absent.csv", marker=tmp_path / "absent.json")
    assert len(header_only) == 0 and list(header_only.columns) == B.SCORECARD_COLUMNS and B.block_d_state(header_only) == B.NOT_SCORED_YET, "no run, no row: the scorecard has no placeholder"
    assert B.block_d_state(not_built) == B.COULD_NOT_BE_BUILT and B.block_d_state(card) == "scored"


def test_the_curated_rows_are_flagged_so_that_no_test_of_a_model_can_use_them(built):
    result, evidence = built
    flagged = [p for p in result.pairs if p["any_flagged"]]
    only = set(result.facts["counts"]["pairs_resting_only_on_flagged_curated_rows"]["value"])
    assert len(flagged) >= 20 and only, "the known treatments are shown and flagged"
    matches = int((evidence["matches_curated_truth_pair"] == "True").sum())
    assert (evidence["from_curated_truth_set"] == "True").sum() == 33 and matches >= 81, "the 33 curated rows, and at least the 81 rows of the curated records and additions that match a curated pair"
    assert result.facts["counts"]["evidence_rows_flagged_curated"]["value"] == {"from_curated_truth_set": 33, "matches_curated_truth_pair": matches}
    for p in result.pairs:
        assert (f"{p['gene']}|{p['form']}|{p['library_id']}" in only) == p["only_flagged"]


def test_the_evidence_that_reaches_no_group_is_listed_with_its_reason_and_nothing_is_lost_silently(built):
    result, evidence = built
    aside = result.facts["counts"]["evidence_rows_set_aside"]["value"]
    assert aside["rows without a single gene of the 198"] == int((evidence["gene"] == "").sum()) == 1
    unplaced = result.facts["counts"]["evidence_pairs_not_placed"]["value"]
    assert all(unplaced[k] == sorted(unplaced[k]) for k in unplaced)
    assert any("pyridostigmine" in t for t in unplaced["symptom evidence with no study design"]), "the symptom rows of the congenital myasthenic syndrome wait for a study design"
    symptom = result.lists[result.lists["group"] == "4"]
    if B.GRADED.exists():
        assert len(symptom) > 0 and set(symptom["scope"]) == {"aimed at a symptom in genotyped patients"} and (symptom["study_design"] != "").all(), "the symptom block holds graded rows, each with a design"
    else:
        assert len(symptom) == 0
    placed = {(p["gene"], p["form"], p["key"]) for p in result.pairs}
    for text in unplaced["patient evidence with an open scope"]:
        gene, form, name, _ = text.split("|")
        assert not ((result.lists["gene"] == gene) & (result.lists["disease_form"] == form) & (result.lists["intervention"] == name)).any() and gene
    assert len(placed) == len(result.pairs)


def test_a_name_that_no_library_holds_keeps_its_acronym_and_a_name_with_a_long_word_in_capitals_is_set_in_lower_case():
    for acronym in ("ACTH", "IVIG", "NMN", "G-CSF", "L-DOPA", "GLM101", "ZX-4410", "AAV-FKRP", "AAV2/8-GNPTAB", "AAV9-LARGE", "GM-CSF"):
        assert B.source_name(acronym) == acronym, acronym
    assert B.source_name("PYRIDOSTIGMINE BROMIDE") == "pyridostigmine bromide" and B.source_name("N-ACETYLMANNOSAMINE") == "n-acetylmannosamine"
    assert B.source_name("ManNAc") == "ManNAc" and B.source_name("granulocyte colony-stimulating factor") == "granulocyte colony-stimulating factor"
    assert B.source_name("<i>Zinc</i>  sulfate") == "Zinc sulfate" and "\u2014" not in B.source_name("a \u2014 b")
    assert B.reader_name("BIOTIN") == "biotin", "a library name in capitals is still set in lower case"
