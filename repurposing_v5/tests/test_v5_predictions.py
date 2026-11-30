"""The predicted leads of the frozen ranker for the CDG genes.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

V5 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(V5 / "benchmark" / "stack_v5"))
sys.path.insert(0, str(V5 / "shared"))
import cdg_predictions_v5 as P  # noqa: E402


def committed() -> pd.DataFrame:
    return pd.read_csv(V5 / "benchmark" / "stack_v5" / "cdg_predictions_v5.csv", dtype=str).fillna("")


def test_the_committed_table_is_what_the_code_builds():
    built = P.build()
    assert built.to_csv(index=False, lineterminator="\n").encode("utf-8") == (V5 / "benchmark" / "stack_v5" / "cdg_predictions_v5.csv").read_bytes()


def test_the_table_follows_the_design_of_the_ranker():
    d = committed()
    assert list(d.columns) == P.COLUMNS and set(d["track"]) == {"drug", "nutrient"}
    cdg = set(pd.read_csv(P.CDG_GENES, dtype=str)["gene"])
    assert set(d["gene"]) <= cdg and len(cdg) == 198
    scored = d[d["donor_loading"] != "True"]
    assert (scored["k1_score"].astype(float) > 0).sum() > 0.5 * len(scored), "most listed items score above zero"
    negative = d[d["negative_rule"] != ""]
    assert (negative["k1_score"].astype(float) < 0).all(), "a negative rule puts the item below every unlisted item"
    lead = d[(d["above_the_bar"] == "True") & (d["negative_rule"] == "")]
    assert 0 < lead["gene"].nunique() < 198, "many genes have no lead above the bar and the count is published"
    untested_only = d[(d["rules_that_fire"] != "") & (d["rules_above_the_bar"] == "") & (d["above_the_bar"] == "True")]
    assert untested_only.empty, "an untested rule never lifts a lead over the bar"


def test_transporter_donor_loading_reaches_the_table_and_the_known_by_products_do_not():
    d = committed()
    donor = d[d["donor_loading"] == "True"]
    assert {("SLC35A2", "galactose"), ("SLC35C1", "6-deoxy-L-galactose")} <= set(zip(donor["gene"], donor["name"]))
    assert (donor["above_the_bar"] == "True").all() and (donor["best_rule"] == "DONOR_LOADING_TRANSPORTER").all()
    names = d[(d["gene"] == "PIGL") & (d["rules_that_fire"] != "")]["name"].str.lower()
    assert "acetate" not in set(names), "the leaving group of PIGL is no lead"
    table = P.stack.RuleTable()
    degradative = d[d["gene"].isin(["G6PC3", "MAN2B2"]) & (d["rules_that_fire"] != "")]
    for rules in degradative["rules_that_fire"]:
        assert all(table.family(r) != "supply" for r in rules.split(";")), rules


def test_generic_metabolites_are_flagged_by_their_breadth_above_the_bar_and_the_donor_rows_never_are():
    d = committed()
    assert P.GENERIC_BREADTH == 100
    breadth = d["above_the_bar_breadth"].astype(int)
    generic = d["generic_metabolite"] == "True"
    assert (generic == (breadth > P.GENERIC_BREADTH)).all(), "the flag is the breadth rule and nothing else"
    flagged = set(d.loc[generic, "name"].str.lower())
    for name in ("nicotinamide", "nicotinate", "nad+", "nadph", "coa", "glucose"):
        assert name in flagged, name
    donor = d[d["donor_loading"] == "True"]
    assert (donor["generic_metabolite"] == "False").all() and (donor["above_the_bar_breadth"] == "0").all()
    shown = d[(d["above_the_bar"] == "True") & (d["negative_rule"] == "") & ~generic]
    assert 0 < shown["gene"].nunique() < d[d["above_the_bar"] == "True"]["gene"].nunique(), "the policy removes rows and leaves some"
    assert not (shown["name"].str.lower().isin(["glucose", "alpha-d-glucose", "nicotinamide", "nicotinate"])).any()
    # the K1 score of a flagged row is the score of the model that block D tests: the policy changes the display only
    assert (d.loc[generic & (d["donor_loading"] != "True"), "k1_score"].astype(float) != 0).any()
