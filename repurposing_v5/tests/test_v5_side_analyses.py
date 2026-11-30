"""Tests of the family check and the registered side analyses of block D (protocol sections 4.6 and 7, amendment 6): the statistics on cases with known answers, and the committed results.

The committed results of block D are sealed and exist once, so the numbers that they give are pinned here.
Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_side_analyses.py
"""
from __future__ import annotations

import ast
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
BENCH = V5 / "benchmark"
sys.path.insert(0, str(V5 / "shared"))
sys.path.insert(0, str(BENCH))
sys.path.insert(0, str(BENCH / "stack_v5"))

import side_analyses_v5 as S  # noqa: E402

EM_DASH = chr(0x2014)
RESULTS = BENCH / "results"
needs_block_d = pytest.mark.skipif(not (RESULTS / "BLOCK_D_SCORED_V5.json").exists(), reason="block D has not been scored")


def leads_frame(rows: list[tuple]) -> pd.DataFrame:
    """Rows (cluster, hit, families, above_families, above_the_bar, generic)."""
    frame = pd.DataFrame(rows, columns=["cluster", "hit", "families", "above_families", "above_the_bar", "generic"])
    frame.insert(0, "gene", [f"G{i}" for i in range(len(frame))])
    frame.insert(1, "parent", [f"P{i}" for i in range(len(frame))])
    return frame


# ---------------------------------------------------------------------------------------------------------------------------------- statistics
def test_the_exact_binomial_test_is_exact():
    assert S.binomial_cdf(0, 30, 0.05) == pytest.approx(0.95**30)
    assert S.binomial_cdf(30, 30, 0.05) == pytest.approx(1.0)
    assert S.binomial_cdf(1, 20, 0.05) == pytest.approx(0.95**20 + 20 * 0.05 * 0.95**19)
    assert S.binomial_cdf(0, 0, 0.05) == 1.0
    assert S.binomial_cdf(0, 59, 0.05) < 0.05 < S.binomial_cdf(0, 58, 0.05), "59 pairs with no hit is the least that rejects a true rate of 5 percent"
    values = [S.binomial_cdf(h, 40, 0.05) for h in range(41)]
    assert values == sorted(values)


def test_a_family_leaves_the_main_list_only_with_enough_pairs_a_low_rate_and_a_small_p_value():
    rows = []
    rows += [(f"c{i % 10}", False, ("big_zero",), (), False, False) for i in range(100)]                          # 100 pairs, no hit: p 0.006
    rows += [(f"c{i % 10}", i < 5, ("big_five",), (), False, False) for i in range(100)]                          # rate 0.05 exactly: not below
    rows += [(f"c{i % 10}", False, ("few",), (), False, False) for i in range(29)]                                 # 29 pairs: too few to judge
    rows += [(f"c{i % 10}", i < 1, ("middle",), (), False, False) for i in range(60)]                             # 1 of 60: p 0.19
    frame = leads_frame(rows)
    out = {r["family"]: r for r in S.family_rows("drug", frame, ["big_zero", "big_five", "few", "middle", "empty"]) if r["basis"] == S.BASIS_ALL}
    assert out["big_zero"]["leaves_main_list"] and out["big_zero"]["scored_pairs"] == 100 and out["big_zero"]["true_treatments"] == 0
    assert not out["big_five"]["leaves_main_list"] and out["big_five"]["hit_rate"] == 0.05
    assert not out["few"]["leaves_main_list"] and out["few"]["scored_pairs"] == 29
    assert not out["middle"]["leaves_main_list"] and out["middle"]["p_true_rate_at_least_5_percent"] == pytest.approx(round(S.binomial_cdf(1, 60, 0.05), 4))
    assert not out["empty"]["leaves_main_list"] and out["empty"]["scored_pairs"] == 0 and out["empty"]["hit_rate"] == ""
    assert all(r["decides"] for r in out.values())


def test_only_the_count_of_all_rules_decides_and_the_bar_count_is_a_check():
    frame = leads_frame([(f"c{i % 4}", False, ("supply",), ("supply",) if i < 10 else (), i < 10, False) for i in range(100)])
    rows = S.family_rows("nutrient", frame, ["supply"])
    by_basis = {r["basis"]: r for r in rows}
    assert by_basis[S.BASIS_ALL]["scored_pairs"] == 100 and by_basis[S.BASIS_ALL]["decides"] and by_basis[S.BASIS_ALL]["leaves_main_list"]
    assert by_basis[S.BASIS_BAR]["scored_pairs"] == 10 and not by_basis[S.BASIS_BAR]["decides"] and not by_basis[S.BASIS_BAR]["leaves_main_list"]


def test_the_bootstrap_of_a_difference_resamples_whole_clusters_and_is_reproducible():
    rows = [(f"c{i // 4}", i % 4 == 0, ("supply",), ("supply",) if i % 4 == 0 else (), i % 4 == 0, False) for i in range(40)]   # every lead above the bar is a hit, no other lead is
    frame = leads_frame(rows)
    above, below = frame["above_the_bar"], ~frame["above_the_bar"]
    first = S.cluster_bootstrap_difference(frame, above, below, draws=500, seed=7)
    again = S.cluster_bootstrap_difference(frame, above, below, draws=500, seed=7)
    assert first == again
    observed, low, high, skipped = first
    assert observed == pytest.approx(1.0) and low == pytest.approx(1.0) and high == pytest.approx(1.0) and skipped == 0
    empty = S.cluster_bootstrap_difference(frame, above, pd.Series(False, index=frame.index), draws=50, seed=7)
    assert math.isnan(empty[0]) and empty[3] == 50, "an empty group gives no difference and every draw is counted as skipped"


def test_the_safety_auc_counts_ties_as_half_and_the_interval_uses_clusters():
    assert S.mann_whitney_auc(np.array([0.1, 0.2]), np.array([0.3, 0.4])) == 1.0
    assert S.mann_whitney_auc(np.array([0.5]), np.array([0.5])) == 0.5
    assert S.mann_whitney_auc(np.array([0.9]), np.array([0.1])) == 0.0
    assert math.isnan(S.mann_whitney_auc(np.array([]), np.array([0.1])))
    rows = [{"cluster": f"c{i}", "kind": "positive", "pct": 0.2} for i in range(6)] + [{"cluster": f"c{i}", "kind": "contraindicated", "pct": 0.8} for i in range(6)]
    result = S.safety_auc_bootstrap(pd.DataFrame(rows), draws=300, seed=3)
    assert result["auc"] == 1.0 and result["low"] == 1.0 and result["high"] == 1.0 and result["clusters"] == 6
    assert S.safety_auc_bootstrap(pd.DataFrame(rows), draws=300, seed=3) == result


class FakeRanks:
    """A model that puts the item of a cluster at the top of the genes of that cluster and in the middle of every other gene."""

    def __init__(self, own: dict[str, str], good: float = 0.01, other: float = 0.6):
        self.own, self.good, self.other = own, good, other

    def pct(self, gene: str, item: str) -> float:
        return self.good if self.own[gene] == self.own[item] else self.other


def cluster_pairs(n_clusters: int) -> tuple[pd.DataFrame, dict[str, str]]:
    rows, own = [], {}
    for c in range(n_clusters):
        for g in range(2):
            rows.append({"gene": f"c{c}g{g}", "cluster_id": f"c{c}", "intervention_id": f"c{c}item", "pct": 0.0})
            own[f"c{c}g{g}"] = f"c{c}"
        own[f"c{c}item"] = f"c{c}"
    return pd.DataFrame(rows), own


def test_the_cluster_null_finds_a_model_that_is_specific_to_its_clusters_and_not_one_that_is_not():
    pairs, own = cluster_pairs(8)
    specific = S.cluster_null(pairs, FakeRanks(own), draws=2000, seed=11)
    assert specific["observed"] == pytest.approx(0.01) and specific["p"] < 0.01 and 0.45 < specific["null_mean"] < 0.6
    flat = S.cluster_null(pairs, FakeRanks(own, good=0.5, other=0.5), draws=500, seed=11)
    assert flat["observed"] == pytest.approx(0.5) and flat["p"] == 1.0
    assert S.cluster_null(pairs, FakeRanks(own), draws=300, seed=11) == S.cluster_null(pairs, FakeRanks(own), draws=300, seed=11)
    assert specific["clusters"] == 8 and specific["pairs"] == 16


def test_the_rank_table_of_the_scorer_is_what_ranks_the_pairs_and_a_gene_with_no_rows_ties_every_item(tmp_path):
    scope = json.loads((RESULTS / "block_D" / "drug__P1__D" / "scope.json").read_text(encoding="utf-8")) if (RESULTS / "block_D" / "drug__P1__D" / "scope.json").exists() else None
    if scope is None:
        pytest.skip("block D has not been scored")
    frame = pd.DataFrame({"gene": ["G1", "G1"], "intervention_id": ["T4:00010", "T4:00014"], "score": ["0.5", "0.2"]})
    ranks = S.ScorerRanks(frame, scope)
    top, second, unlisted = ranks.pct("G1", "T4:00010"), ranks.pct("G1", "T4:00014"), ranks.pct("G1", "T4:00020")
    assert top < second < unlisted and unlisted == pytest.approx(0.5, abs=0.001)
    assert ranks.pct("G_not_listed", "T4:00010") == 0.5


# ---------------------------------------------------------------------------------------------------------------------------------- the committed results
@needs_block_d
@pytest.mark.parametrize("track, model", [("drug", "P1"), ("drug", "P2"), ("nutrient", "P1"), ("nutrient", "P2")])
def test_the_ranks_of_the_scorer_are_reproduced_for_every_covered_pair(track, model):
    import stack_v5 as stack
    summary = json.loads((RESULTS / "block_D" / f"{track}__{model}__D" / "result_summary.json").read_text(encoding="utf-8"))
    pairs = S.covered_positives(track, model)
    ranker = stack.Ranker(track)
    ranks = S.ScorerRanks(ranker.scores_for(sorted(set(pairs["gene"])), popularity=(model == "P2")), S.scope_of(track))
    mine = np.array([ranks.pct(g, i) for g, i in zip(pairs["gene"], pairs["intervention_id"])])
    assert np.allclose(mine, pairs["pct"].to_numpy(float), atol=1e-9)
    assert len(pairs) == summary["coverage"]["positives_covered"]
    assert mine.mean() == pytest.approx(summary["skill"]["mpr"], abs=1e-9)


@needs_block_d
def test_the_committed_tables_say_what_block_d_showed():
    tables = {name: pd.read_csv(S.OUT_DIR / f"{name}_v5.csv", keep_default_na=False) for name in ("family_check", "bar_test", "paired_vs_v4", "cluster_null", "safety_auc")}
    family = tables["family_check"]
    assert not family[family["decides"].astype(str) == "True"]["leaves_main_list"].astype(str).eq("True").any(), "no family leaves the main list"
    assert family[family["decides"].astype(str) == "True"].shape[0] == 7
    bar = tables["bar_test"].set_index(["track", "measure"])
    assert (bar.loc[("drug", "all leads"), "pairs"], bar.loc[("drug", "all leads"), "true_treatments"]) == (96, 3)
    assert (bar.loc[("nutrient", "all leads"), "pairs"], bar.loc[("nutrient", "all leads"), "true_treatments"]) == (38, 1)
    assert bar.loc[("drug", "true treatments listed by any positive rule"), "true_treatments"] == 3 and bar.loc[("drug", "true treatments of the track on the labelled genes"), "pairs"] == 25
    assert bar.loc[("nutrient", "true treatments listed by any positive rule"), "true_treatments"] == 1 and bar.loc[("nutrient", "true treatments of the track on the labelled genes"), "pairs"] == 18
    shown = "leads above the bar that are not generic metabolites (shown)"
    assert bar.loc[("drug", shown), "true_treatments"] == 0 and bar.loc[("nutrient", shown), "true_treatments"] == 0, "the leads that the lists show had no hit on block D"
    null = tables["cluster_null"]
    assert (null["cluster_null_p"].astype(float) >= null["scorer_gene_shuffle_p"].astype(float)).all(), "a null that counts a cluster once is never more favourable than the scorer's"
    scorecard = pd.read_csv(RESULTS / "model_scorecard_blocks_C_D_v5.csv", keep_default_na=False)
    for row in null.to_dict("records"):
        card = scorecard[(scorecard["track"] == row["track"]) & (scorecard["model"] == row["model"]) & (scorecard["block"] == "D")].iloc[0]
        assert row["mean_percentile_rank"] == pytest.approx(float(card["mpr"]), abs=1e-4)
    paired = tables["paired_vs_v4"]
    for row in paired.to_dict("records"):
        mine = scorecard[(scorecard["track"] == row["track"]) & (scorecard["model"] == row["version_5_model"]) & (scorecard["block"] == "D")].iloc[0]
        theirs = scorecard[(scorecard["track"] == row["track"]) & (scorecard["model"] == row["version_4_model"]) & (scorecard["block"] == "D")].iloc[0]
        assert row["mean_percentile_version_5"] == pytest.approx(float(mine["mpr"]), abs=1e-4) and row["mean_percentile_version_4"] == pytest.approx(float(theirs["mpr"]), abs=1e-4)
        assert row["pairs_version_5_ranks_better"] + row["pairs_tied"] + row["pairs_version_4_ranks_better"] == row["pairs_both_cover"]
    safety = tables["safety_auc"]
    assert (safety["interval_low"].astype(float) < safety["safety_auc"].astype(float)).all() and (safety["safety_auc"].astype(float) < safety["interval_high"].astype(float)).all()


@needs_block_d
def test_the_report_is_made_from_the_tables_and_follows_the_style_of_the_package():
    text = (RESULTS / "SIDE_ANALYSES_V5.md").read_text(encoding="utf-8")
    assert EM_DASH not in text and "non-commercial research use only" in text
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"
    tables = {name: pd.read_csv(S.OUT_DIR / f"{name}_v5.csv", keep_default_na=False) for name in ("family_check", "bar_test", "paired_vs_v4", "cluster_null", "safety_auc")}
    assert S.report_text({"family": tables["family_check"], "bar": tables["bar_test"], "paired": tables["paired_vs_v4"], "null": tables["cluster_null"], "safety": tables["safety_auc"]}) + "\n" == text
    assert not any(marker in text for marker in ("/" "Users" "/", "/" "home" "/"))


def test_the_run_refuses_before_the_one_shot_run_exists(monkeypatch, tmp_path):
    monkeypatch.setattr(S, "MARKER", tmp_path / "no_marker.json")
    with pytest.raises(SystemExit):
        S.run(tmp_path / "out", tmp_path / "report.md")
    assert not (tmp_path / "out").exists() and not (tmp_path / "report.md").exists()


# ---------------------------------------------------------------------------------------------------------------------------------- who may name block D
MAY_NAME_BLOCK_D = {"paths_v5.py", "build_block_D_v5.py", "freeze_and_score_sealed_D.py", "build_release_v5.py", "side_analyses_v5.py"}


def code_names_block_d(source: str) -> bool:
    """True when the code (an identifier or a string literal, not a comment or a docstring) names the sealed block D."""
    tree = ast.parse(source)
    docstrings = {id(node.body[0].value) for node in ast.walk(tree)
                  if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body and isinstance(node.body[0], ast.Expr)
                  and isinstance(node.body[0].value, ast.Constant) and isinstance(node.body[0].value.value, str)}
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and re.search(r"sealed_d", node.id, re.I):
            return True
        if isinstance(node, ast.Attribute) and re.search(r"sealed_d", node.attr, re.I):
            return True
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docstrings and re.search(r"sealed_d", node.value, re.I):
            return True
    return False


def test_only_the_named_modules_name_block_d_in_code():
    """Section 7 of the protocol has the side analyses read block D after it was scored, so the modules that do so are named here; no other module may name it."""
    assert code_names_block_d("p = 'x/sealed_D/y.csv'") and code_names_block_d("SEALED_D_DIR = 1") and not code_names_block_d('"""about sealed_D"""\n# sealed_D\nx = 1\n')
    for folder, subfolders, names in os.walk(V5):
        subfolders[:] = [d for d in subfolders if d not in {".venv", "tests", "__pycache__", ".pytest_cache", ".ruff_cache"}]
        for name in sorted(names):
            if name.endswith(".py") and code_names_block_d((Path(folder) / name).read_text(encoding="utf-8")):
                assert name in MAY_NAME_BLOCK_D, f"{Path(folder, name).relative_to(V5)} names block D in code but is not one of {sorted(MAY_NAME_BLOCK_D)}"


@needs_block_d
def test_the_findings_that_the_public_page_quotes_are_made_from_the_committed_tables():
    names = {"family": "family_check", "bar": "bar_test", "paired": "paired_vs_v4", "null": "cluster_null", "safety": "safety_auc"}
    frames = {key: pd.read_csv(S.OUT_DIR / f"{name}_v5.csv", keep_default_na=False) for key, name in names.items()}
    committed = json.loads(S.FINDINGS_FILE.read_text(encoding="utf-8"))
    assert S.findings(frames) == committed
    drug = committed["tracks"]["drug"]
    assert (drug["known"], drug["listed"], drug["leads"], drug["lead_hits"], drug["shown_leads"], drug["shown_hits"]) == (25, 3, 96, 3, 4, 0)
    assert committed["families"] == {"judged": 7, "leaving": 0, "min_pairs": 30, "largest_pairs": 57}
    assert "—" not in json.dumps(committed, ensure_ascii=False)
