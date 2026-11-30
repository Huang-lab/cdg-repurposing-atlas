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


def _digest_under_seed(code: str, seed: str) -> str:
    import os
    import subprocess

    env = {**os.environ, "PYTHONHASHSEED": seed}
    done = subprocess.run([sys.executable, "-s", "-c", code], env=env, capture_output=True, text=True, cwd=V5.parent)
    assert done.returncode == 0, done.stderr[-600:]
    return done.stdout.strip().splitlines()[-1]


def test_the_predictions_and_the_model_scores_do_not_depend_on_the_hash_seed():
    """Known defect 22 of version 4: iterating sets gave other output under another seed. Run without -I, which would ignore the seed."""
    stack = str(V5 / "benchmark" / "stack_v5")
    table = (
        f"import sys, hashlib; sys.path.insert(0, {stack!r}); sys.path.insert(0, {str(V5 / 'shared')!r}); import cdg_predictions_v5 as P; "
        "print(hashlib.sha256(P.build().to_csv(index=False, lineterminator='\\n').encode()).hexdigest())"
    )
    scores = (
        f"import sys, hashlib; sys.path.insert(0, {stack!r}); sys.path.insert(0, {str(V5 / 'shared')!r}); import stack_v5 as S; "
        "r = S.Ranker('nutrient'); genes = sorted(r.labels.genes)[:60]; "
        "print(hashlib.sha256(r.scores_for(genes, popularity=True).to_csv(index=False, lineterminator='\\n').encode()).hexdigest())"
    )
    committed_digest = __import__("hashlib").sha256((V5 / "benchmark" / "stack_v5" / "cdg_predictions_v5.csv").read_bytes()).hexdigest()
    assert _digest_under_seed(table, "1") == _digest_under_seed(table, "29") == committed_digest
    assert _digest_under_seed(scores, "1") == _digest_under_seed(scores, "29")
