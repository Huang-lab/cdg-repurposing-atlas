"""The CDG literature test, the retrodiction of the curated treatments and the two descriptive analyses (protocol section 8.3).

The statistics are checked on a tiny example whose numbers are computed by hand here, the definitions on synthetic tables, the refits against the frozen functions of the ranker,
and the committed tables against independent recounts of the frozen table of leads.
Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_cdg_literature_test.py
"""
from __future__ import annotations

import ast
import json
import math
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
BENCH = V5 / "benchmark"
sys.path.insert(0, str(V5 / "shared"))
sys.path.insert(0, str(BENCH))
sys.path.insert(0, str(BENCH / "stack_v5"))
sys.path.insert(0, str(V5 / "evidence"))

import cdg_literature_test_v5 as M  # noqa: E402

EM_DASH = chr(0x2014)
TABLE = M.stack.RuleTable()


# ---------------------------------------------------------------------------------------------------------------------------------- synthetic tables
def row(gene, tid, rules, above=(), negative="", donor=False, generic=False, track="drug", parent=None, k1=0.1, name=None):
    """A row of the table of leads."""
    return {"gene": gene, "track": track, "parent": parent or tid, "therapeutic_id": tid, "name": name or tid, "k1_score": k1, "best_rule": rules[0] if rules else "", "best_record": 0.1,
            "best_rule_tested": True, "above_the_bar": bool(above), "rules_that_fire": ";".join(rules), "rules_above_the_bar": ";".join(above), "negative_rule": negative,
            "donor_loading": donor, "above_the_bar_breadth": 0, "generic_metabolite": generic}


def typed(rows):
    return M.typed_predictions(pd.DataFrame(rows))


def listing_of(rows, motivated=frozenset(), forms=None):
    return M.build_listing(typed(rows), TABLE, lambda t: t, forms or (lambda track, parent, tid: frozenset({tid})), motivated)


def graded_frame(rows):
    """Rows (gene, item_key, level, direction, scope, from_curated_truth_set, matches_curated_truth_pair) of the graded literature."""
    return pd.DataFrame(rows, columns=["gene", "item_key", "e_level_derived", "direction", "scope", "from_curated_truth_set", "matches_curated_truth_pair"])


def curated_frame(rows):
    return pd.DataFrame(rows, columns=["gene", "item_key", "combination_components"])


def numeric(frame: pd.DataFrame) -> pd.DataFrame:
    """A table read back from a CSV file with its numeric columns as numbers (a column with blank cells is read as text)."""
    out = frame.copy()
    for column in out.columns:
        values = out[column].replace("", np.nan) if out[column].dtype == object else out[column]
        try:
            out[column] = pd.to_numeric(values)
        except (ValueError, TypeError):
            pass
    return out


HARVESTED = ("G1", "G2", "G3", "G4", "G5", "G6")           # G9 carries a lead and was not harvested
EXAMPLE_ROWS = [row("G1", "X", ["M3_approved"]), row("G2", "X", ["M3_approved"]), row("G9", "X", ["M3_approved"]), row("G3", "Y", ["M3_approved"]), row("G6", "W", ["M3_approved"]),
                row("G5", "Z", ["M1_humangem"])]
EXAMPLE_GRADED = graded_frame([
    ("G1", "X", "E4", "benefit", "cause", "False", "False"),          # evidence for the lead (G1, X)
    ("G3", "Y", "E3", "mixed", "symptom", "False", "False"),          # evidence for the lead (G3, Y): E3 and mixed count
    ("G4", "X", "E5", "benefit", "cause", "False", "False"),          # evidence for a control of X
    ("G2", "X", "E2", "benefit", "cause", "False", "False"),          # a mechanism only: below the level
    ("G5", "X", "E4", "no benefit", "cause", "False", "False"),       # a trial that found no benefit: not evidence
    ("G3", "X", "E4", "benefit", "cause", "True", "False"),           # a row flagged as a curated row: never evidence
    ("G6", "W", "E4", "benefit", "cause", "False", "True"),           # a row about a curated pair: never evidence
    ("G5", "Z", "E3", "benefit", "cause", "False", "False"),          # evidence for the reduce lead
])
EXAMPLE_CURATED = curated_frame([("G6", "W", ""), ("G4", "Y", "")])       # (G6, W) is a lead and (G4, Y) would be a control: both are dropped


def run_example(variant=M.PRIMARY, families=("supply", "reduce"), rows=None, graded=None, curated=None, draws=300, forms=None):
    listing = listing_of(rows or EXAMPLE_ROWS, forms=forms)
    return M.family_tests(listing, None, variant, families, graded=EXAMPLE_GRADED if graded is None else graded, curated=EXAMPLE_CURATED if curated is None else curated, harvested=HARVESTED, draws=draws)


def hypergeometric_tail(a, n_leads, c, n_controls):
    """P(X >= a) when n_leads pairs are drawn from all pairs and (a + c) of all pairs have evidence, by hand."""
    total, evidence = n_leads + n_controls, a + c
    return sum(math.comb(evidence, k) * math.comb(total - evidence, n_leads - k) for k in range(a, min(evidence, n_leads) + 1)) / math.comb(total, n_leads)


# ---------------------------------------------------------------------------------------------------------------------------------- the statistic, by hand
def test_the_risk_difference_and_the_fisher_p_of_a_tiny_example_are_the_numbers_computed_by_hand():
    rows, _ = run_example()
    supply, reduce = rows
    # supply lists X on G1, G2 and (not harvested) G9, Y on G3, W on G6; (G6, W) is curated: 3 leads, of which (G1, X) and (G3, Y) have evidence
    assert (supply["leads_on_harvested_genes"], supply["curated_pairs_dropped"], supply["leads"], supply["leads_with_evidence"], supply["items"]) == (4, 1, 3, 2, 2)
    # controls: X on G3, G4, G5, G6 (4 pairs) and Y on G1, G2, G5, G6 ((G4, Y) is curated: 4 pairs); only (G4, X) has evidence
    assert (supply["controls"], supply["controls_with_evidence"]) == (8, 1)
    assert supply["risk_difference"] == round(2 / 3 - 1 / 8, 4) == round(13 / 24, 4)
    # one-sided Fisher p of the table [[2, 1], [1, 7]]: P(a >= 2) = (C(3,2) C(8,1) + C(3,3) C(8,0)) / C(11,3) = 25 / 165
    assert hypergeometric_tail(2, 3, 1, 8) == pytest.approx(25 / 165) == pytest.approx(5 / 33)
    assert supply["fisher_p_one_sided"] == float(f"{5 / 33:.4g}")
    assert M.fisher_greater(2, 3, 1, 8) == pytest.approx(5 / 33, abs=1e-12)
    # the family `reduce` has one lead (G5, Z) with evidence and five controls with none: p = C(1,1) C(5,0) / C(6,1) = 1 / 6
    assert (reduce["leads"], reduce["leads_with_evidence"], reduce["controls"], reduce["controls_with_evidence"]) == (1, 1, 5, 0)
    assert reduce["risk_difference"] == 1.0 and reduce["fisher_p_one_sided"] == float(f"{1 / 6:.4g}") and M.fisher_greater(1, 1, 0, 5) == pytest.approx(1 / 6)
    assert M.risk_difference(1, 1, 0, 5) == 1.0 and math.isnan(M.risk_difference(0, 0, 1, 5)) and math.isnan(M.fisher_greater(0, 0, 1, 5))


def test_the_fisher_test_is_one_sided_in_favour_of_the_leads():
    assert M.fisher_greater(5, 5, 0, 20) < 0.001
    assert M.fisher_greater(0, 5, 5, 20) > 0.99, "leads with less evidence than the controls give a p close to 1"
    assert M.fisher_greater(1, 4, 5, 20) == pytest.approx(hypergeometric_tail(1, 4, 5, 20))


def test_controls_are_the_other_genes_for_the_items_of_the_leads_and_exclude_the_leads_and_the_curated_pairs():
    _, counted = run_example()
    supply = counted["supply"]
    expected = {("G3", "X"), ("G4", "X"), ("G5", "X"), ("G6", "X"), ("G1", "Y"), ("G2", "Y"), ("G5", "Y"), ("G6", "Y")}
    assert set(supply["control_pairs"]) == expected and len(supply["control_pairs"]) == len(expected)
    assert not set(supply["control_pairs"]) & set(supply["lead_pairs"]), "a lead is never its own control"
    assert ("G4", "Y") not in supply["control_pairs"], "a curated pair is dropped from the controls"
    assert ("G9", "X") not in supply["control_pairs"] and ("G9", "X") not in supply["lead_pairs"], "a gene that was not harvested is neither a lead nor a control"
    assert ("G6", "W") not in supply["lead_pairs"] and all(item != "W" for _, item in supply["control_pairs"]), "an item whose only lead is curated brings no controls"
    assert ("G1", "X") not in supply["control_pairs"] and ("G2", "X") not in supply["control_pairs"], "a gene where the family lists the item is no control for it"


def test_a_control_gene_must_differ_from_every_gene_where_the_family_lists_the_item_even_below_the_bar():
    rows = [row("G1", "X", ["M3_approved"]), row("G2", "X", ["M3_approved"])]
    _, counted = run_example(rows=rows, graded=graded_frame([]), curated=curated_frame([]))
    assert {g for g, _ in counted["supply"]["control_pairs"]} == {"G3", "G4", "G5", "G6"}
    rows = [row("G1", "X", ["M3_approved"], above=["M3_approved"]), row("G2", "X", ["M3_approved"])]
    _, counted = run_example(M.Variant("bar", bar_only=True), rows=rows, graded=graded_frame([]), curated=curated_frame([]))
    assert {g for g, _ in counted["supply"]["lead_pairs"]} == {"G1"}
    assert {g for g, _ in counted["supply"]["control_pairs"]} == {"G2", "G3", "G4", "G5", "G6"}, "a pair that the family lists below the bar is a control when only leads above the bar count"


def test_curated_pairs_and_rows_are_not_evidence_and_the_levels_and_directions_are_those_of_the_definition():
    primary = M.evidence_index(EXAMPLE_GRADED, M.PRIMARY)
    assert primary == {("G1", "X"), ("G3", "Y"), ("G4", "X"), ("G5", "Z")}
    assert ("G6", "W") not in primary and ("G3", "X") not in primary, "rows that match a curated pair or are curated rows never count"
    assert M.evidence_index(EXAMPLE_GRADED, M.Variant("e4", levels=("E4", "E5"))) == {("G1", "X"), ("G4", "X")}
    assert M.evidence_index(EXAMPLE_GRADED, M.Variant("any", directions=None)) == primary | {("G5", "X")}, "any direction adds the trial that found no benefit"
    assert M.evidence_index(EXAMPLE_GRADED, M.Variant("cause", scopes=("cause",))) == primary - {("G3", "Y")}
    assert M.evidence_index(EXAMPLE_GRADED, M.PRIMARY, exclude_curated=False) == primary | {("G6", "W"), ("G3", "X")}
    assert M.EVIDENCE_LEVELS == ("E3", "E4", "E5") and M.EVIDENCE_DIRECTIONS == ("benefit", "mixed")


def test_the_curated_pairs_include_the_components_of_a_combination():
    index = M.curated_index(curated_frame([("TMEM165", "combo:A+B", "A;B"), ("MPI", "C", "")]))
    assert index == {("TMEM165", "combo:A+B"), ("TMEM165", "A"), ("TMEM165", "B"), ("MPI", "C")}


def test_the_bootstrap_resamples_whole_genes_and_is_reproducible():
    by_gene = np.array([[2, 1, 3, 0], [0, 0, 4, 1], [1, 0, 0, 0], [3, 2, 5, 1], [0, 0, 2, 0], [1, 1, 1, 0]])      # leads, leads with evidence, controls, controls with evidence
    first, again = M.bootstrap_interval(by_gene, 400, 11), M.bootstrap_interval(by_gene, 400, 11)
    assert first == again
    assert M.bootstrap_interval(by_gene, 400, 12) != first, "another seed gives another interval"
    low, high, skipped = first
    assert low <= high and -1 <= low and high <= 1
    # the same draws, made by hand: a gene brings its leads and its controls together, and a resample without a lead or without a control is skipped and counted
    rng = np.random.default_rng(11)
    values, expected_skipped = [], 0
    for _ in range(400):
        picked = rng.integers(0, len(by_gene), len(by_gene))
        n1, a, n0, c = by_gene[picked].sum(axis=0)
        if n1 == 0 or n0 == 0:
            expected_skipped += 1
        else:
            values.append(a / n1 - c / n0)
    assert skipped == expected_skipped
    assert (low, high) == pytest.approx(tuple(np.percentile(values, [2.5, 97.5])))
    same = np.tile(np.array([[1, 1, 1, 0]]), (8, 1))
    assert M.bootstrap_interval(same, 100, 3) == (1.0, 1.0, 0), "when every gene is alike every resample gives the same risk difference"
    lonely = np.array([[3, 3, 0, 0], [0, 0, 3, 0], [0, 0, 0, 0], [0, 0, 0, 0]])
    assert M.bootstrap_interval(lonely, 200, 5)[2] > 0, "a resample that misses the only gene with leads cannot give a difference"
    assert math.isnan(M.bootstrap_interval(np.zeros((4, 4), dtype=int), 50, 1)[0])


def test_the_defaults_of_the_registered_test_are_the_ones_of_the_brief():
    assert (M.SEED, M.BOOTSTRAP_DRAWS, M.STABILITY_DRAWS, M.MIN_RISK_DIFFERENCE, M.ALPHA, M.INTERVAL) == (20261130, 2000, 1000, 0.10, 0.05, (2.5, 97.5))
    assert M.TESTED_FAMILIES == ("supply", "reduce", "direct", "indirect") and M.NEGATIVE_FAMILY not in M.TESTED_FAMILIES
    assert set(M.TESTED_FAMILIES) | {M.NEGATIVE_FAMILY} == set(TABLE.rules[r]["family"] for r in TABLE.rules)


def test_the_verdict_needs_a_risk_difference_of_at_least_one_tenth_and_a_p_value_below_one_in_twenty():
    def verdict(rd, p, registered=True):
        return M.verdict_of({"risk_difference": rd, "fisher_p_one_sided": p}, registered)
    assert verdict(0.10, 0.0499) == "confirmed" and verdict(0.35, 0.001) == "confirmed"
    assert verdict(0.0999, 0.001) == "not confirmed", "a risk difference below 0.10 is not enough"
    assert verdict(0.30, 0.05) == "not confirmed", "a p value of exactly 0.05 is not below 0.05"
    assert verdict("", "") == "not confirmed" and verdict(-0.2, 1.0) == "not confirmed"
    assert verdict(0.9, 0.0001, registered=False) == "described only", "a layer that is no family of the table never gets a verdict"


def test_the_table_of_the_test_says_not_applicable_for_the_negative_family_and_describes_the_donor_layer():
    listing = listing_of(EXAMPLE_ROWS + [row("G4", "D", ["DONOR_LOADING_TRANSPORTER"], above=["DONOR_LOADING_TRANSPORTER"], donor=True)])
    inputs = SimpleNamespace(graded=EXAMPLE_GRADED, curated=EXAMPLE_CURATED, harvested=HARVESTED)
    table, _ = M.family_table(listing, inputs, draws=50)
    by_family = table.set_index("family")
    assert list(table["family"]) == ["supply", "reduce", "direct", "indirect", "negative", "donor_loading"]
    assert by_family.loc["negative", "verdict"] == "not applicable" and by_family.loc["negative", "leads"] == ""
    assert by_family.loc["donor_loading", "verdict"] == "described only" and by_family.loc["donor_loading", "leads"] == 1
    assert by_family.loc["direct", "leads"] == 0 and by_family.loc["direct", "verdict"] == "not confirmed", "a family with no lead is not confirmed"


# ---------------------------------------------------------------------------------------------------------------------------------- what a lead is
def test_a_lead_of_a_family_is_a_row_that_a_positive_rule_of_the_family_reaches():
    rows = [row("G1", "A", ["M3_approved", "T1a"], above=["T1a"]), row("G1", "B", [], negative="M3_contra", k1=-2.5), row("G2", "C", ["M1_humangem"], negative="T1b", k1=-4.6),
            row("G3", "D", ["DONOR_LOADING_TRANSPORTER"], above=["DONOR_LOADING_TRANSPORTER"], donor=True)]
    listing = listing_of(rows).set_index(["gene", "tid"])
    assert ("G1", "B") not in listing.index, "a row that only a negative rule reaches is no treatment lead"
    assert listing.loc[("G1", "A"), "families"] == frozenset({"supply", "direct"}) and listing.loc[("G1", "A"), "above_families"] == frozenset({"direct"})
    assert listing.loc[("G2", "C"), "families"] == frozenset({"reduce"}), "a row with a positive and a negative rule is a lead of the positive family, as the definition says"
    assert listing.loc[("G3", "D"), "families"] == frozenset({"donor_loading"}) and bool(listing.loc[("G3", "D"), "donor"])
    clean = listing_of(rows, motivated=frozenset({"T1a"})).set_index(["gene", "tid"])
    assert clean.loc[("G1", "A"), "clean_families"] == frozenset({"supply"}) and clean.loc[("G1", "A"), "clean_above_families"] == frozenset()


def test_the_sensitivity_variants_change_one_reading_each():
    rows = [row("G1", "X", ["M3_approved"], above=["M3_approved"], track="drug"), row("G2", "X", ["M3_approved"], track="nutrient"), row("G3", "Y", ["M3_approved", "T1a"], above=["T1a"], track="drug"),
            row("G4", "Z", ["M3_approved"], above=["M3_approved"], generic=True, track="drug")]
    listing = listing_of(rows, motivated=frozenset({"T1a"}), forms=lambda track, parent, tid: frozenset({tid, tid + "-salt"}))

    def lead_pairs(variant, family="supply"):
        genes, keys = M.listed_by_family(listing, family, variant)
        return {(g, i) for i, gs in genes.items() for g in gs}, keys
    assert lead_pairs(M.PRIMARY)[0] == {("G1", "X"), ("G2", "X"), ("G3", "Y"), ("G4", "Z")}
    assert lead_pairs(M.Variant("d", tracks=("drug",)))[0] == {("G1", "X"), ("G3", "Y"), ("G4", "Z")}
    assert lead_pairs(M.Variant("n", tracks=("nutrient",)))[0] == {("G2", "X")}
    assert lead_pairs(M.Variant("g", drop_generic=True))[0] == {("G1", "X"), ("G2", "X"), ("G3", "Y")}
    assert lead_pairs(M.Variant("b", bar_only=True))[0] == {("G1", "X"), ("G4", "Z")}, "above the bar only: the pair needs a rule of the family above the bar, and G3 is above the bar through T1a only"
    assert lead_pairs(M.Variant("m", drop_motivated=True), "direct")[0] == set() and lead_pairs(M.PRIMARY, "direct")[0] == {("G3", "Y")}
    assert lead_pairs(M.PRIMARY)[1]["X"] == {"X"} and lead_pairs(M.Variant("p", identity="parent"))[1]["X"] == {"X", "X-salt"}, "the identity by parent lets every form of the parent count"


def test_the_identity_by_parent_lets_evidence_for_another_form_count_and_the_registered_identity_does_not():
    rows = [row("G1", "T4:11905", ["M3_approved"], name="glucose"), row("G2", "T4:11905", ["M3_approved"], name="glucose")]
    forms = lambda track, parent, tid: frozenset({"T4:11905", "T4:11907"})      # noqa: E731  (glucose and mannose share a parent)
    graded = graded_frame([("G1", "T4:11907", "E4", "benefit", "cause", "False", "False")])
    registered, _ = run_example(M.PRIMARY, ("supply",), rows=rows, graded=graded, curated=curated_frame([]), forms=forms)
    parent, _ = run_example(M.Variant("p", identity="parent"), ("supply",), rows=rows, graded=graded, curated=curated_frame([]), forms=forms)
    assert registered[0]["leads_with_evidence"] == 0 and parent[0]["leads_with_evidence"] == 1
    dropped, _ = run_example(M.Variant("p", identity="parent"), ("supply",), rows=rows, graded=graded, curated=curated_frame([("G2", "T4:11907", "")]), forms=forms)
    assert dropped[0]["curated_pairs_dropped"] == 1 and dropped[0]["leads"] == 1, "a lead for the glucose parent is the curated mannose pair when every form counts"


# ---------------------------------------------------------------------------------------------------------------------------------- the rules that were written after a known answer
def test_the_rows_of_the_file_of_motivated_rules_are_each_a_rule_or_a_filter():
    motivated = pd.read_csv(M.MOTIVATED_FILE, dtype=str, keep_default_na=False)
    table = M.motivated_rule_table(motivated)
    assert set(table) == {"M1_reactome", "T2", "FA_lever", "DONOR_LOADING_TRANSPORTER"}
    assert table["FA_lever"][1] == ("T09", "T10") and table["DONOR_LOADING_TRANSPORTER"][1] == ("T03", "T04", "T05")
    assert table["M1_reactome"][1] == () and table["T2"][1] == (), "a row that names no curated treatment names none, whatever its prose says"
    assert set(table) - {M.DONOR_RULE} <= set(TABLE.rules)
    with pytest.raises(AssertionError):
        M.motivated_rule_table(pd.concat([motivated, pd.DataFrame([{"item": "A new rule that this module does not know"}])], ignore_index=True).fillna(""))


def test_the_curated_identifiers_of_a_cell_are_read_from_its_start_only():
    assert M.truth_ids_of_cell("T09;T10 (empagliflozin for G6PC3 and SLC37A4)") == ("T09", "T10")
    assert M.truth_ids_of_cell("none (T08 is uridine for CAD, which this rule did not produce)") == ()
    assert M.truth_ids_of_cell("none of the 33 (G6PC3 is the gene of T09, whose treatment is not a product lead)") == ()
    assert M.truth_ids_of_cell("T03;T04;T05 (galactose for SLC35A2)") == ("T03", "T04", "T05") and M.truth_ids_of_cell("") == ()


# ---------------------------------------------------------------------------------------------------------------------------------- what the table of leads says about a curated item
def test_the_view_of_a_curated_item_reads_rank_bar_display_rule_and_donor_loading_from_the_table():
    table = typed([row("G", "T4:1", ["M3_approved"], above=["M3_approved"], k1=0.3), row("G", "T4:2", ["M1_humangem"], k1=0.3), row("G", "T4:3", ["T1a"], k1=0.1, generic=True),
                   row("G", "T4:4", ["DONOR_LOADING_TRANSPORTER"], above=["DONOR_LOADING_TRANSPORTER"], donor=True, k1=0.0), row("G", "T4:5", ["M3_approved"], negative="M3_contra", k1=-2.5),
                   row("G", "T4:6", [], negative="M3_contra", k1=-1.5), row("H", "T4:1", ["M3_approved"], k1=0.9), row("G", "T4:1", ["M3_approved"], track="nutrient", k1=0.2)])
    motivated = {"T1a": ("a row", ("T99",))}
    third = M.pair_view(table, "G", "drug", ("T4:3",), {"T4:3"}, motivated, TABLE)
    assert third["lead"] and third["rank"] == 3 and third["leads_in_track"] == 3 and third["tied_at_rank"] == 1 and third["k1_score"] == 0.1
    assert not third["above_the_bar"] and not third["shown"] and third["generic_metabolite"] is True and third["motivated_rules_that_fire"] == "T1a"
    assert third["families_that_fire"] == "direct" and M.pair_view(table, "G", "drug", ("T4:2",), {"T4:2"}, motivated, TABLE)["families_that_fire"] == "reduce"
    first = M.pair_view(table, "G", "drug", ("T4:1",), {"T4:1"}, motivated, TABLE)
    assert first["rank"] == 1 and first["tied_at_rank"] == 2 and first["above_the_bar"] and first["shown"] and first["shown_through"] == "rule" and first["rules_above_the_bar"] == "M3_approved"
    second = M.pair_view(table, "G", "drug", ("T4:2",), {"T4:2"}, motivated, TABLE)
    assert second["rank"] == 1 and second["tied_at_rank"] == 2, "tied scores share the best place"
    donor = M.pair_view(table, "G", "drug", ("T4:4",), set(), motivated, TABLE)
    assert donor["families_that_fire"] == "donor_loading"
    assert donor["lead"] and donor["donor_loading_row"] and donor["shown"] and donor["shown_through"] == "donor_loading" and donor["k1_score"] == "" and not donor["above_the_bar"]
    negative = M.pair_view(table, "G", "drug", ("T4:5",), {"T4:5"}, motivated, TABLE)
    assert not negative["lead"] and negative["negative_rule"] == "M3_contra", "an item that a negative rule also reaches is ordered below every unlisted item: no lead"
    assert not M.pair_view(table, "G", "drug", ("T4:6",), {"T4:6"}, motivated, TABLE)["lead"]
    other_track = M.pair_view(table, "G", "nutrient", ("T4:1",), {"T4:1"}, motivated, TABLE)
    assert other_track["rank"] == 1 and other_track["leads_in_track"] == 1, "a rank is the place among the leads of the same gene and track"
    assert not M.pair_view(table, "G", "drug", ("T4:9",), {"T4:9"}, motivated, TABLE)["lead"]


# ---------------------------------------------------------------------------------------------------------------------------------- the inputs of the real run
@pytest.fixture(scope="module")
def inputs():
    return M.load_inputs()


@pytest.fixture(scope="module")
def bases():
    return {track: M.stack.Ranker(track) for track in M.TRACKS}


@pytest.fixture(scope="module")
def committed():
    return M.read_frames(M.OUT_DIR)


def independent_recount(inputs):
    """The leads of each family on harvested genes, counted again from the committed table of leads and the rule table with no code of the module:
    (pairs listed on harvested genes, of them curated, of them curated positive treatments)."""
    rules = json.loads(M.stack.RULE_TABLE.read_text(encoding="utf-8"))["rules"]
    family_of = {r["id"]: r["family"] for r in rules}
    equivalence = pd.read_csv(M.paths_v5.V4 / "shared" / "library_v4" / "equivalence_v4.csv", dtype=str)
    group = dict(zip(equivalence["therapeutic_id"], equivalence["group_id"]))
    table = pd.read_csv(M.PREDICTIONS_FILE, dtype=str).fillna("")
    harvested = set(pd.read_csv(M.HARVEST_FILE, dtype=str)["gene"])
    curated = pd.read_csv(M.CONSOLIDATED_FILE, dtype=str).fillna("")
    curated = curated[curated["from_curated_truth_set"] == "True"]
    truth = pd.read_csv(M.TRUTH_FILE, dtype=str)
    positive_ids = set(truth[truth["label"].str.startswith("positive")]["truth_id"])

    def pairs_of(frame):
        out = set()
        for gene, key, components in zip(frame["gene"], frame["item_key"], frame["combination_components"]):
            out |= {(gene, key)} | {(gene, c) for c in components.split(";") if c}
        return out
    every, positives = pairs_of(curated), pairs_of(curated[curated["source_row_id"].isin(positive_ids)])
    out = {}
    for family in (*M.TESTED_FAMILIES, M.DONOR_FAMILY):
        hits = table[[any((family_of.get(r, M.DONOR_FAMILY) == family) for r in cell.split(";") if r) for cell in table["rules_that_fire"]]]
        listed = {(g, group.get(t, t)) for g, t in zip(hits["gene"], hits["therapeutic_id"]) if g in harvested}
        out[family] = (len(listed), len(listed & every), len(listed & positives))
    return out


def test_the_committed_counts_of_leads_equal_a_recount_from_the_table_of_leads(inputs, committed):
    recount = independent_recount(inputs)
    family = numeric(committed["family"]).set_index("family")
    per_success = numeric(committed["per_success"]).set_index("family")
    for name, (listed, curated, positives) in recount.items():
        assert (family.loc[name, "leads_on_harvested_genes"], family.loc[name, "curated_pairs_dropped"], family.loc[name, "leads"]) == (listed, curated, listed - curated), name
        assert (per_success.loc[name, "leads_on_harvested_genes"], per_success.loc[name, "curated_pairs_among_leads"], per_success.loc[name, "leads_not_curated"],
                per_success.loc[name, "curated_positives_among_leads"]) == (listed, curated, listed - curated, positives), name
    assert list(family.index) == ["supply", "reduce", "direct", "indirect", "negative", "donor_loading"]
    assert family.loc["negative", "verdict"] == "not applicable" and family.loc["donor_loading", "verdict"] == "described only"
    assert per_success["leads_with_evidence_counting_curated"].ge(per_success["leads_with_evidence"]).all() and per_success["curated_positives_among_leads_by_parent"].ge(per_success["curated_positives_among_leads"]).all()


def test_the_committed_family_table_follows_the_rule_of_the_verdict_and_its_own_counts(committed):
    family = numeric(committed["family"])
    for r in family[family["registered_family"].astype(str) == "True"].to_dict("records"):
        assert r["leads_with_evidence"] <= r["leads"] and r["controls_with_evidence"] <= r["controls"]
        assert r["leads"] == r["leads_on_harvested_genes"] - r["curated_pairs_dropped"]
        assert r["risk_difference"] == pytest.approx(r["leads_with_evidence"] / r["leads"] - r["controls_with_evidence"] / r["controls"], abs=1e-4)
        assert r["interval_low"] <= r["interval_high"] and r["draws"] == M.BOOTSTRAP_DRAWS
        assert r["fisher_p_one_sided"] == pytest.approx(M.fisher_greater(r["leads_with_evidence"], r["leads"], r["controls_with_evidence"], r["controls"]), rel=1e-3)
        assert r["verdict"] == ("confirmed" if r["risk_difference"] >= 0.10 and r["fisher_p_one_sided"] < 0.05 else "not confirmed")
    sens = committed["sensitivity"]
    assert set(sens["family"]) == set(M.TESTED_FAMILIES) and list(dict.fromkeys(sens["variant"])) == [v.name for v in M.SENSITIVITY]
    assert set(sens["variant"]) <= set(M.VARIANT_LABELS) and "verdict" not in sens.columns, "a sensitivity row carries no verdict"


def test_the_primary_test_is_the_registered_definition_run_on_the_real_inputs(inputs):
    listing = M.build_listing(inputs.predictions, inputs.table, lambda t: M.key_of(inputs.library, t), lambda track, parent, tid: M.forms_keys(inputs, track, parent, tid), frozenset(M.motivated_rule_table(inputs.motivated)))
    table, counted = M.family_table(listing, inputs)
    assert table.to_csv(index=False, lineterminator="\n") == (M.OUT_DIR / M.FILES["family"]).read_text(encoding="utf-8")
    curated = M.curated_index(inputs.curated)
    for family in M.TESTED_FAMILIES:
        leads, controls = set(counted[family]["lead_pairs"]), set(counted[family]["control_pairs"])
        assert not leads & controls
        assert not any(pair in curated for pair in leads | controls), "no curated pair is a lead or a control"
        assert {g for g, _ in leads | controls} <= set(inputs.harvested)
        assert {item for _, item in controls} == {item for _, item in leads}, "the controls are made of the items of the leads"


# ---------------------------------------------------------------------------------------------------------------------------------- B: the curated treatments
def test_every_curated_row_is_in_the_retrodiction_and_the_items_that_no_library_holds_say_so(inputs, committed):
    retro = committed["retrodiction"]
    assert list(dict.fromkeys(retro["truth_id"])) == [f"T{n:02d}" for n in range(1, 34)]
    assert set(retro[retro["positive_treatment"].astype(str) == "True"]["truth_id"]) == {f"T{n:02d}" for n in range(1, 22)}
    assert (retro[retro["truth_id"] == "T07"]["item"].tolist().count("manganese"), retro[retro["truth_id"] == "T07"]["item"].tolist().count("D-galactose")) == (1, 2), "a combination has a row for each component"
    assert (retro[retro["positive_treatment"].astype(str) == "True"]["treatment_family"] != "").all(), "every curated positive treatment belongs to a treatment family"
    leads = retro[retro["lead"].astype(str) == "True"]
    assert (leads["families_that_fire"] != "").all() and set(leads["families_that_fire"].str.split(";").explode()) <= {*M.TESTED_FAMILIES, M.DONOR_FAMILY}
    none = retro[retro["track"] == "none"]
    assert set(none["truth_id"]) == {"T16", "T20", "T21"} and (none["covered_by_library"].astype(str) == "False").all() and (none["lead"].astype(str) == "False").all()
    for r in retro[retro["track"] != "none"].to_dict("records"):
        assert r["track"] in M.TRACKS and str(r["covered_by_library"]) == "True"
    assert M.retrodiction(inputs).to_csv(index=False, lineterminator="\n") == (M.OUT_DIR / M.FILES["retrodiction"]).read_text(encoding="utf-8"), "the committed table is what the module builds"


def test_the_retrodiction_agrees_with_the_table_of_leads_for_every_lead(inputs, committed):
    retro = numeric(committed["retrodiction"])
    table = pd.read_csv(M.PREDICTIONS_FILE, dtype=str).fillna("")
    for r in retro[retro["lead"].astype(str) == "True"].to_dict("records"):
        rows = table[(table["gene"] == r["gene"]) & (table["track"] == r["track"]) & (table["rules_that_fire"] != "") & (table["negative_rule"] == "")]
        library = inputs.tracks[r["track"]]
        ids = tuple(t for t in M.ids_of_key(inputs.library, r["item_key"]) if t in library.parent)
        mine = rows[rows["parent"].isin({library.parent[t] for t in ids}) | rows["therapeutic_id"].isin(ids)]
        assert len(mine) == r["rows"] and len(mine) > 0, (r["truth_id"], r["track"])
        scored = mine[mine["donor_loading"] != "True"]
        if len(scored):
            assert float(scored["k1_score"].astype(float).max()) == pytest.approx(float(r["k1_score"]), abs=1e-6)
        if str(r["above_the_bar"]) == "True":
            assert (scored["above_the_bar"] == "True").any(), (r["truth_id"], r["track"])


def test_what_the_frozen_model_does_with_the_sugars_the_donor_layer_and_the_flagged_rules(committed):
    retro = committed["retrodiction"]

    def view(truth_id, item=None, track=None):
        sub = retro[(retro["truth_id"] == truth_id) & ((retro["item"] == item) if item else True) & ((retro["track"] == track) if track else True)]
        return sub.to_dict("records")
    for truth_id in ("T01", "T02"):
        for r in view(truth_id):
            assert str(r["lead"]) == "True" and str(r["listed_under_own_name"]) == "False" and r["lead_name"] == "glucose", "mannose and galactose are leads through the parent that they share with glucose"
            assert str(r["generic_metabolite"]) == "True" and str(r["shown"]) == "False"
    assert all(str(r["motivated_for_this_treatment"]) == "True" and r["motivated_rules_that_fire"] == "FA_lever" for r in view("T09") + view("T10"))
    assert all("DONOR_LOADING_TRANSPORTER" in r["motivated_rules_that_fire"] and str(r["shown"]) == "True" for r in view("T03") + view("T04"))
    assert view("T05", track="nutrient")[0]["shown_through"] == "rule" and view("T05", track="nutrient")[0]["motivated_rules_that_fire"] == ""
    assert not any(str(r["lead"]) == "True" for r in view("T11") + view("T12") + view("T14") + view("T15") + view("T17") + view("T18") + view("T19"))


def test_the_treatment_families_are_defined_before_any_computation_and_resolve_to_library_items(inputs):
    assert len(M.TREATMENT_FAMILIES) <= 8
    for name, spec in M.TREATMENT_FAMILIES.items():
        family = M.resolve_family(inputs, spec)
        assert family["ids"], name
        for track in M.TRACKS:
            assert family[track] <= set(inputs.tracks[track].parent.values())
    sugars = M.resolve_family(inputs, M.TREATMENT_FAMILIES["sugar_donors_and_precursors"])
    assert {"T4:11907", "T4:11906", "T4:09867", "T4:06265", "T4:02088", "T4:03467"} <= sugars["ids"]
    assert "CHEMBL1222250" in sugars["drug"] and "CHEMBL1222250" in sugars["nutrient"], "the hexose parent of mannose and galactose is in the family"
    metals = M.resolve_family(inputs, M.TREATMENT_FAMILIES["metals_and_vitamins"])
    assert {"T4:08450", "T4:03419", "T4:06193"} <= metals["ids"], "manganese, zinc and pyridoxine are metals or vitamins"
    covered = {i.truth_id for i in M.curated_items(inputs) if i.positive and any(set(i.ids) & M.resolve_family(inputs, s)["ids"] for s in M.TREATMENT_FAMILIES.values())}
    assert covered == {f"T{n:02d}" for n in range(1, 22)}, "every curated positive treatment belongs to a family"


def test_leaving_a_family_out_removes_the_labels_of_the_family_and_only_those(tmp_path):
    header = "truth_id,gene,cluster_id,therapeutic_id,label,intervention\n"
    first = tmp_path / "a.csv"
    second = tmp_path / "b.csv"
    first.write_text(header + "1,G1,C1,T4:1,positive_strict,drugone\n2,G1,C1,T4:2,positive_weak,drugtwo\n3,G2,C2,T4:3,contraindicated,drugthree\n4,G3,C3,T4:9,positive_strict,notinlibrary\n", encoding="utf-8")
    second.write_text(header + "5,G4,C4,T4:1,positive_strict,drugone\n6,G5,C5,T4:4,symptomatic,drugfour\n7,G6,C6,,positive_weak,noid\n", encoding="utf-8")
    library = SimpleNamespace(parent={"T4:1": "P1", "T4:2": "P2", "T4:3": "P3", "T4:4": "P1", "T4:5": "P5"})       # T4:4 is another form of the parent P1
    buffers, removed, names = M.filtered_truth(library, frozenset({"P1"}), paths=(first, second))
    assert removed == 3 and names == ["drugfour", "drugone"], "every label of an item whose parent is P1, whatever its form, is taken out"
    labels = M.stack.TrainingLabels("drug", library, paths=buffers)
    full = M.stack.TrainingLabels("drug", library, paths=(first, second))
    assert set(labels.kind) == {k for k in full.kind if k[1] != "P1"} and {k: v for k, v in labels.kind.items()} == {k: v for k, v in full.kind.items() if k[1] != "P1"}
    assert labels.genes == {"G1", "G2"} and full.genes == {"G1", "G2", "G4", "G5"}, "a gene whose only labels were of the family leaves the training genes"
    untouched, none_removed, _ = M.filtered_truth(library, frozenset(), paths=(first, second))
    assert none_removed == 0 and M.stack.TrainingLabels("drug", library, paths=untouched).kind == full.kind


@pytest.mark.parametrize("track", M.TRACKS)
def test_a_refit_on_the_real_labels_removes_exactly_the_labels_of_the_family_parents(inputs, bases, track):
    base = bases[track]
    for name, spec in M.TREATMENT_FAMILIES.items():
        parents = frozenset(M.resolve_family(inputs, spec)[track])
        refit, stats = M.refit_ranker(base, parents)
        assert not any(p in parents for (_, p) in refit.labels.kind), name
        assert refit.labels.kind == {k: v for k, v in base.labels.kind.items() if k[1] not in parents}, "every key whose parent is in the family is gone and no other key changes"
        raw = pd.concat([pd.read_csv(p, dtype=str).fillna("") for p in M.stack.TRAINING_TRUTH], ignore_index=True)
        assert stats["labels_removed"] == int(raw["therapeutic_id"].map(lambda t: base.library.parent.get(t)).isin(parents).sum()), name
        assert len(base.labels.kind) - len(refit.labels.kind) == sum(1 for (_, p) in base.labels.kind if p in parents)
        assert refit.pairs is base.pairs and refit.table is base.table, "the engines and the rule table are untouched: the same rules fire"


@pytest.mark.parametrize("track", M.TRACKS)
def test_a_refit_without_a_family_gives_the_frozen_model_and_the_frozen_table(inputs, bases, track):
    base = bases[track]
    refit, stats = M.refit_ranker(base, frozenset())
    assert stats["labels_removed"] == 0 and refit.labels.kind == base.labels.kind and refit.labels.cluster_of == base.labels.cluster_of and refit.labels.genes == base.labels.genes
    assert M.stack.records(refit.counts, refit.table, track) == M.stack.records(base.counts, base.table, track)
    genes = sorted({i.gene for i in M.curated_items(inputs)})
    after = M.table_of_ranker(refit, genes, inputs.predictions[inputs.predictions["donor_loading"]])
    cols = ["gene", "track", "parent", "therapeutic_id", "name", "k1_score", "best_rule", "best_record", "best_rule_tested", "above_the_bar", "rules_that_fire", "rules_above_the_bar", "negative_rule", "donor_loading", "generic_metabolite"]
    key = ["gene", "parent", "therapeutic_id", "donor_loading"]
    mine = after[after["track"] == track].sort_values(key).reset_index(drop=True)[cols]
    frozen = inputs.predictions[inputs.predictions["gene"].isin(genes) & (inputs.predictions["track"] == track)].sort_values(key).reset_index(drop=True)[cols]
    pd.testing.assert_frame_equal(mine, frozen, check_exact=False, atol=1e-9)


def test_the_ranker_given_to_the_table_builder_is_restored_afterwards(bases):
    original = M.stack.Ranker
    with M.ranker_in_place_of_frozen(bases["drug"]):
        assert M.stack.Ranker("drug") is bases["drug"] and M.stack.Ranker is not original
    assert M.stack.Ranker is original


def test_the_leave_family_out_table_agrees_with_a_fresh_refit(inputs, bases, committed):
    leave = committed["leave_out"]
    assert set(leave["family_left_out"]) == set(M.TREATMENT_FAMILIES) and set(leave["level"]) == {"family", "pair"}
    assert len(leave[leave["level"] == "family"]) == 2 * len(M.TREATMENT_FAMILIES)
    fresh = M.leave_family_out(inputs, bases)
    assert fresh.to_csv(index=False, lineterminator="\n") == (M.OUT_DIR / M.FILES["leave_out"]).read_text(encoding="utf-8")
    pairs = leave[leave["level"] == "pair"]
    assert (pairs["lead_frozen"].astype(str) == pairs["lead_refit"].astype(str)).all(), "which rules fire does not depend on a label, so a lead stays a lead"
    sugar = pairs[(pairs["family_left_out"] == "sugar_donors_and_precursors")]
    assert set(sugar["truth_id"]) >= {"T01", "T02", "T03", "T04", "T05", "T08"}
    unchanged = pairs[pairs["family_left_out"].isin(["sglt2_inhibitors", "statins", "downstream_modifier_drugs"])]
    assert (unchanged["shown_frozen"].astype(str) == unchanged["shown_refit"].astype(str)).all()


# ---------------------------------------------------------------------------------------------------------------------------------- D: the stability of the shown leads
@pytest.mark.parametrize("track", M.TRACKS)
def test_a_resample_of_clusters_gives_the_counts_of_the_copied_clusters_and_the_frozen_records_for_the_whole_set(bases, track):
    base = bases[track]
    rules, clusters, pairs, hits = M.cluster_count_matrices(base)
    ones = np.ones(len(clusters), dtype=np.int64)
    assert M.stack.records(M.ResampledCounts(rules, pairs, hits, ones), base.table, track) == M.stack.records(base.counts, base.table, track)
    draw = np.bincount(np.random.default_rng(5).integers(0, len(clusters), len(clusters)), minlength=len(clusters)).astype(np.int64)
    members: dict[str, list[str]] = {}
    for gene, cluster in base.labels.cluster_of.items():
        members.setdefault(cluster, []).append(gene)
    frames, cluster_of, kind = [], {}, {}
    for cluster, copies in zip(clusters, draw):
        for j in range(int(copies)):
            for gene in members[cluster]:
                sub = base.pairs[base.pairs["gene"] == gene].copy()
                sub["gene"] = f"{gene}#{j}"
                frames.append(sub)
                cluster_of[f"{gene}#{j}"] = f"{cluster}#{j}"
                kind.update({(f"{gene}#{j}", p): k for (g, p), k in base.labels.kind.items() if g == gene})
    labels = M.stack.TrainingLabels.__new__(M.stack.TrainingLabels)
    labels.cluster_of, labels.genes, labels.kind = cluster_of, set(cluster_of), kind
    literal = M.stack.records(M.stack.RuleCounts(pd.concat(frames, ignore_index=True), labels), base.table, track)
    fast = M.stack.records(M.ResampledCounts(rules, pairs, hits, draw), base.table, track)
    for rule in rules:
        assert fast[rule] == pytest.approx(literal[rule]), (track, rule)


def test_the_stability_of_the_shown_leads_is_deterministic_and_covers_every_shown_lead(inputs, bases, committed):
    stability = committed["stability"]
    shown = inputs.predictions[M.shown_mask(inputs.predictions)]
    assert len(stability) == len(shown) == int(M.shown_mask(inputs.predictions).sum())
    assert set(zip(stability["gene"], stability["track"], stability["item"])) == set(zip(shown["gene"], shown["track"], shown["name"]))
    donors = stability[stability["donor_loading"].astype(str) == "True"]
    assert len(donors) == int(shown["donor_loading"].sum()) and (donors["share_best_rule_above_bar"].astype(str) == "").all(), "donor loading has no record to resample"
    rest = numeric(stability[stability["donor_loading"].astype(str) == "False"])
    assert (rest["draws"] == M.STABILITY_DRAWS).all()
    for column in ("share_best_rule_above_bar", "share_best_rule_tested", "share_any_firing_rule_above_bar"):
        assert rest[column].between(0, 1).all()
    assert (rest["share_best_rule_above_bar"] <= rest["share_best_rule_tested"] + 1e-9).all(), "above the bar needs the rule to be tested"
    assert (rest["share_any_firing_rule_above_bar"] >= rest["share_best_rule_above_bar"] - 1e-9).all()
    assert (rest["record_low"] <= rest["record_high"]).all()
    again = M.lead_stability(inputs, bases)
    assert again.to_csv(index=False, lineterminator="\n") == (M.OUT_DIR / M.FILES["stability"]).read_text(encoding="utf-8")
    one, other = M.bootstrap_records(bases["drug"], 40, 7), M.bootstrap_records(bases["drug"], 40, 8)
    assert all(np.array_equal(one[r]["p"], M.bootstrap_records(bases["drug"], 40, 7)[r]["p"]) for r in one) and any(not np.array_equal(one[r]["p"], other[r]["p"]) for r in one)


# ---------------------------------------------------------------------------------------------------------------------------------- the written files
def test_the_committed_files_are_what_the_module_writes(monkeypatch, tmp_path):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path))
    out, report = tmp_path / "out", tmp_path / "REPORT.md"
    M.run(out, report)
    for name in (*M.FILES.values(), M.FINDINGS_NAME):
        assert (out / name).read_bytes() == (M.OUT_DIR / name).read_bytes(), f"{name} is not what the module writes now: run the module again"
    assert report.read_bytes() == M.REPORT.read_bytes(), "the report is not what the module writes now: run the module again"


def test_the_module_refuses_to_write_outside_the_package_and_the_work_folder(monkeypatch, tmp_path):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    with pytest.raises(PermissionError):
        M.run(tmp_path / "elsewhere", M.REPORT)


def test_the_findings_file_has_one_object_per_family_and_per_curated_treatment_and_holds_plain_numbers_only(inputs, committed):
    found = json.loads((M.OUT_DIR / M.FINDINGS_NAME).read_text(encoding="utf-8"))
    assert found == M.findings(committed, inputs), "the findings are made from the committed tables"
    assert set(found["families"]) == {"supply", "reduce", "direct", "indirect", "negative", "donor_loading"}
    assert set(found["curated_treatments"]) == {f"T{n:02d}" for n in range(1, 34)}
    assert len(found["curated_treatments"]["T07"]["components"]) == 3 and found["curated_treatments"]["T16"]["components"][0]["track"] == "none"
    definitions = found["definitions"]
    assert (definitions["seed"], definitions["bootstrap_draws"], definitions["stability_draws"], definitions["minimum_risk_difference"], definitions["alpha"]) == (20261130, 2000, 1000, 0.10, 0.05)
    assert set(definitions["inputs_sha256"]) >= {"predictions", "graded_evidence", "truth_set", "training_labels_dev", "training_labels_b"}
    text = (M.OUT_DIR / M.FINDINGS_NAME).read_text(encoding="utf-8")
    assert "NaN" not in text and "Infinity" not in text and EM_DASH not in text and text.isascii()
    for name, obj in found["families"].items():
        for key, value in obj.items():
            assert not isinstance(value, float) or key in {"lead_share", "control_share", "risk_difference", "interval_low", "interval_high", "fisher_p_one_sided"}, (name, key, value)
    assert isinstance(found["families"]["supply"]["leads"], int) and isinstance(found["families"]["supply"]["draws"], int)
    assert found["families"]["negative"]["verdict"] == "not applicable"

    def sentences(value):
        if isinstance(value, dict):
            return [s for v in value.values() for s in sentences(v)]
        if isinstance(value, list):
            return [s for v in value for s in sentences(v)]
        return [value] if isinstance(value, str) and re.search(r"(?:\b[a-z]+\b ){5,}[a-z]+\b", value) else []
    assert not sentences(found), "no prose sentence in the findings"


def test_the_report_follows_the_style_of_the_package_and_names_no_machine_path():
    text = M.REPORT.read_text(encoding="utf-8")
    assert EM_DASH not in text and "non-commercial research use only" in text and text.isascii()
    for line in text.splitlines():
        if line.startswith("#") or not line.strip() or line.startswith("|"):
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"
    for line in text.splitlines():
        if line.startswith("|"):
            assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", line), f"two sentences in a cell: {line[:100]}"
    machine_paths = ("/" "Users" "/", "/" "home" "/", "C:" "\\")
    for path in (M.REPORT, *(M.OUT_DIR / n for n in (*M.FILES.values(), M.FINDINGS_NAME))):
        assert not any(marker in path.read_text(encoding="utf-8") for marker in machine_paths), path.name
    for heading in ("What was tested", "The definitions, fixed before any result", "A. The literature test", "B. The retrodiction of the curated treatments", "C. Leads per known success, by family",
                    "D. The stability of the shown leads", "What this cannot show"):
        assert f"## {heading}" in text
    assert "never a blind test" in text and "never a recommendation" in text


def test_the_report_says_what_the_analysis_cannot_show_and_that_the_frozen_model_has_seen_no_cdg_label(inputs, bases):
    text = M.REPORT.read_text(encoding="utf-8")
    cdg = set(inputs.cdg_genes)
    label_genes = set().union(*(set(pd.read_csv(path, dtype=str)["gene"]) for path in M.stack.TRAINING_TRUTH))
    assert not cdg & label_genes and not any(cdg & bases[track].labels.genes for track in M.TRACKS), "the premise of the report: no CDG gene has a label in the files that the ranker reads"
    assert "the frozen model has seen no CDG label" in text
    for phrase in ("written after a known CDG answer", "abstracts and trial records read by model graders", "well studied in general", "counts are small"):
        assert phrase in text, phrase


# ---------------------------------------------------------------------------------------------------------------------------------- no sealed block in code
def names_a_sealed_block(source: str) -> bool:
    """True when the code (an identifier, an attribute or a string literal, not a docstring or a comment) names a sealed block or reads a sealed folder."""
    tree = ast.parse(source)
    docstrings = {id(node.body[0].value) for node in ast.walk(tree) if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body
                  and isinstance(node.body[0], ast.Expr) and isinstance(node.body[0].value, ast.Constant) and isinstance(node.body[0].value.value, str)}
    pattern = re.compile(r"sealed[_ -]?[cd]\b|block[_ ]?[cd]\b|truth_v4_sealed|sealed_[a-z]", re.I)
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and pattern.search(node.id):
            return True
        if isinstance(node, ast.Attribute) and pattern.search(node.attr):
            return True
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docstrings and pattern.search(node.value):
            return True
    return False


def test_the_module_never_names_a_sealed_block_in_code_and_reads_only_the_label_files_of_the_ranker():
    assert names_a_sealed_block("p = 'x/sealed_D/y.csv'") and names_a_sealed_block("SEALED_C = 1") and names_a_sealed_block("x = paths.SEALED_D_DIR") and names_a_sealed_block("x = 'block C'")
    assert not names_a_sealed_block('"""about sealed_D"""\n# sealed_D\nx = 1\n')
    source = (BENCH / "cdg_literature_test_v5.py").read_text(encoding="utf-8")
    assert not names_a_sealed_block(source)
    assert "sealed_d" not in source.lower(), "not even in a comment: the house test of the package looks for this name"
    assert [p.name for p in M.stack.TRAINING_TRUTH] == ["truth_v4_dev.csv", "truth_v4_v3B_regression.csv"], "the labels that a refit reads are the development and block B files of the ranker"
    assert M.filtered_truth.__defaults__[0] == M.stack.TRAINING_TRUTH
    paths = [str(v) for n, v in vars(M).items() if n.isupper() and isinstance(v, Path)]
    assert paths and not any(re.search(r"sealed|truth_v5|rule_track_record|block_[CD]", p, re.I) for p in paths), "no input of the module is a held-out label file or the table of rule records, which holds counts from the held-out blocks"
    assert "rule_track_record" not in source
