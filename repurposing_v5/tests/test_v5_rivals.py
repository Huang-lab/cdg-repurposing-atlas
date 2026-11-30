"""The rivals of K1 (K0, K1b, K2) and the registered comparison: folds, records of the training clusters, the noisy-OR, the sign constraints, the decision rule and the quick run.

No network is used. Small synthetic blocks exercise the fits; the real labels and engine files (development and block B only) check the agreement with the frozen scorer.
Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import ast
import json
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
sys.path.insert(0, str(V5 / "benchmark" / "stack_v5"))
sys.path.insert(0, str(V5 / "shared"))
import compare_rivals_v5 as C  # noqa: E402
import rivals_v5 as R  # noqa: E402
import stack_v5 as S5  # noqa: E402

EM_DASH = chr(0x2014)
SETTINGS = R.Settings(n_folds=4, seeds=(11, 12), inner_folds=3, c_grid=(0.3, 3.0), lambda_grid=(1.0,), label="test")
N_CLUSTERS = 24


# ---------------------------------------------------------------- a small synthetic block with a planted signal

def make_synthetic(root: Path, flip_clusters=frozenset()) -> R.TrackData:
    """24 clusters of 2 genes. Cluster c has the true treatment P(c mod 6); rule T1a lists it for 70 percent of the genes, M3_approved for 30 percent, S1 lists decoys only,
    M3_contra lists the contraindicated item of the first gene of a cluster. `flip_clusters` turns the true treatments of those clusters into no_benefit rows and their
    contraindicated rows into symptomatic ones (the rows stay, so the genes, clusters and rules do not change)."""
    root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(5)
    parent_of_tid = {}
    for i in range(36):
        parent_of_tid[f"P{i:02d}a"] = f"P{i:02d}"
        if i % 3 == 0:
            parent_of_tid[f"P{i:02d}b"] = f"P{i:02d}"
    library = S5.TrackLibrary.__new__(S5.TrackLibrary)
    library.track, library.parent, library.forms = "drug", parent_of_tid, defaultdict(list)
    for tid, parent in parent_of_tid.items():
        library.forms[parent].append(tid)
    equivalence = pd.DataFrame({"intervention_id": ["P03a", "P03b"], "group_id": ["EQ03", "EQ03"]})
    decoys = [f"P{i:02d}" for i in range(6, 30)]
    label_rows, pairs, genes = [], [], []
    for c in range(N_CLUSTERS):
        cluster = f"C{c:02d}"
        flipped = cluster in flip_clusters
        for k in range(2):
            gene = f"G{c:02d}{k}"
            genes.append(gene)
            true = f"P{c % 6:02d}"
            label_rows.append((gene, cluster, f"{true}a", "no_benefit" if flipped else "positive_weak"))
            contra = f"P{30 + c % 3:02d}"
            if k == 0:
                label_rows.append((gene, cluster, f"{contra}a", "symptomatic" if flipped else "contraindicated"))
            else:
                label_rows.append((gene, cluster, f"P{20 + c % 5:02d}a", "no_benefit"))
            for rule, share, n_decoy, top in (("T1a", 0.7, 4, 5.0), ("M3_approved", 0.3, 3, 2.0)):
                chosen = [decoys[j] for j in rng.choice(len(decoys), n_decoy, replace=False) if decoys[j] != true]
                if rng.random() < share:
                    pairs.append((gene, true, rule, top + rng.normal(0, 0.1)))
                pairs += [(gene, d, rule, float(rng.uniform(0.5, top - 0.5))) for d in chosen]
            pairs += [(gene, decoys[j], "S1", float(rng.uniform(0.02, 0.4))) for j in rng.choice(len(decoys), 5, replace=False)]
            if k == 0:
                pairs.append((gene, contra, "M3_contra", 2.5))
            pairs += [(gene, decoys[j], "T1b", 5.0) for j in rng.choice(len(decoys), 2, replace=False)]
    pair_frame = pd.DataFrame(pairs, columns=["gene", "parent", "rule", "score"]).drop_duplicates(["gene", "parent", "rule"])
    rows = pd.DataFrame(label_rows, columns=["gene", "cluster_id", "therapeutic_id", "label"])
    rows.to_csv(root / "truth.csv", index=False)
    labels = S5.TrainingLabels("drug", library, paths=(root / "truth.csv",))
    table = S5.RuleTable()
    # two engines for K0: engA (signed: the T1a and M3_approved scores, and the negative of the contraindication rule) and engB (the S1 decoys)
    engines = []
    for name, rules in (("engA", ("T1a", "M3_approved", "M3_contra")), ("engB", ("S1",))):
        folder = root / name
        folder.mkdir()
        sub = pair_frame[pair_frame["rule"].isin(rules)]
        signed = {}
        for gene, parent, rule, s in zip(sub["gene"], sub["parent"], sub["rule"], sub["score"]):
            value = -s if table.rules[rule]["sign"] < 0 else s
            if (gene, parent) not in signed or abs(value) > abs(signed[(gene, parent)]):
                signed[(gene, parent)] = value
        out = pd.DataFrame([(g, tid, v, "x") for (g, p), v in sorted(signed.items()) for tid in library.forms[p]], columns=["gene", "intervention_id", "score", "layer"])
        out.to_csv(folder / "scores_long.csv.gz", index=False)
        (folder / "universe_genes.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
        (folder / "scope.json").write_text(json.dumps({"genes_file": "universe_genes.txt", "libraries": ["L"], "unlisted_score": 0.0}), encoding="utf-8")
        engines.append({"name": name, "scores": str(folder / "scores_long.csv.gz"), "scope": str(folder / "scope.json")})
    return R.TrackData("drug", table, library, labels, pair_frame, rows, equivalence, set(genes), engines)


@pytest.fixture(scope="module")
def synthetic(tmp_path_factory) -> R.TrackData:
    return make_synthetic(tmp_path_factory.mktemp("synthetic"))


# ---------------------------------------------------------------- folds

def test_the_fold_assignment_never_splits_a_cluster_and_is_balanced_to_within_one_cluster(synthetic):
    clusters = [f"C{i:03d}" for i in range(37)]
    for seed in R.SEEDS:
        assign = R.fold_assignment(clusters, seed, 8)
        assert set(assign) == set(clusters) and len(assign) == 37, "every cluster has exactly one fold"
        sizes = np.bincount(list(assign.values()), minlength=8)
        assert sizes.max() - sizes.min() <= 1 and sizes.sum() == 37
        assert R.fold_assignment(clusters, seed, 8) == assign, "the same seed gives the same folds"
        assert R.fold_assignment(list(reversed(clusters)), seed, 8) == assign, "the order of the clusters given does not matter"
    assert R.fold_assignment(clusters, R.SEEDS[0], 8) != R.fold_assignment(clusters, R.SEEDS[1], 8)
    assert len(set(R.fold_assignment(clusters, (1, 2, 3), 5).values())) == 5 and len(set(R.fold_assignment(["a", "b"], 1, 8).values())) == 2, "never more folds than clusters"
    # at the level of genes: the genes of one cluster are all in the test fold or all in the training folds, and the test folds partition the genes
    seen = []
    for fold in range(SETTINGS.n_folds):
        train, test, test_clusters = R.split_genes(synthetic, 11, fold, SETTINGS)
        assert not {synthetic.cluster_of[g] for g in train} & {synthetic.cluster_of[g] for g in test}
        assert {synthetic.cluster_of[g] for g in test} <= test_clusters and set(train) | set(test) == set(synthetic.eval_genes)
        seen += test
    assert sorted(seen) == synthetic.eval_genes, "every gene is a test gene in exactly one fold"
    sizes = [len(R.split_genes(synthetic, 11, f, SETTINGS)[2]) for f in range(4)]
    assert max(sizes) - min(sizes) <= 1 and sum(sizes) == N_CLUSTERS


def test_the_records_come_from_the_training_clusters_only(synthetic, tmp_path):
    """The labels of a test cluster cannot change what any model predicts for it; the labels of a training cluster do."""
    seed, fold = 11, 1
    train, test, test_clusters = R.split_genes(synthetic, seed, fold, SETTINGS)
    test_all = sorted(g for g in synthetic.cluster_of if synthetic.cluster_of[g] in test_clusters)
    base = R.predict_fold(synthetic, seed, fold, SETTINGS, genes=test_all)
    flipped = make_synthetic(tmp_path / "flip_test", flip_clusters=frozenset(test_clusters))
    assert flipped.eval_genes != synthetic.eval_genes and flipped.all_clusters == synthetic.all_clusters, "the test labels did change and the clusters did not"
    other = R.predict_fold(flipped, seed, fold, SETTINGS, genes=test_all)
    for model in R.MODELS:
        for g in test_all:
            assert np.array_equal(base["predictions"][model][g], other["predictions"][model][g]), f"{model} used a label of a test cluster"
    for model in R.FITTED:
        assert base["fits"][model]["weights"] == other["fits"][model]["weights"]
    # the same flip in a training cluster does move the predictions (the check above is not vacuous)
    training_cluster = sorted({synthetic.cluster_of[g] for g in train})[0]
    moved = make_synthetic(tmp_path / "flip_train", flip_clusters=frozenset({training_cluster}))
    changed = R.predict_fold(moved, seed, fold, SETTINGS, genes=test_all)
    assert any(not np.array_equal(base["predictions"][m][g], changed["predictions"][m][g]) for m in R.MODELS for g in test_all)
    rec_a, rec_b = R.fold_records(synthetic, test_clusters), R.fold_records(moved, test_clusters)
    assert rec_a != rec_b, "the records follow the labels of the training clusters"


# ---------------------------------------------------------------- K1b

def test_k1b_is_the_noisy_or_of_the_best_record_of_each_family():
    table = S5.RuleTable()
    rec = {r: {"p": 0.0, "tested": True} for r in table.positive_rules("drug")}
    rec.update({"T1a": {"p": 0.4}, "T1c": {"p": 0.2}, "M3_approved": {"p": 0.1}, "S1": {"p": 0.05}})
    w = table.order_weight
    entries = [
        ("M3_approved", ["A", "C", "E"], np.array([1.0, 0.0, 0.5]), np.array([3.0, 1.0, 2.0])),     # supply
        ("M3_contra", ["D", "F"], np.array([1.0, 0.0]), np.array([2.5, 1.0])),                      # negative
        ("S1", ["B"], np.array([1.0]), np.array([0.3])),                                              # indirect
        ("T1a", ["A", "D", "E"], np.array([1.0, 0.5, 0.0]), np.array([5.0, 3.0, 1.0])),             # direct
        ("T1c", ["A", "C", "F"], np.array([0.0, 1.0, 0.5]), np.array([1.0, 2.0, 1.5])),             # direct
    ]
    scores = R.k1b_scores(entries, rec, table)
    # A: direct best 0.4 (T1a beats T1c), supply 0.1 -> 1 - 0.6 * 0.9; the order term is that of T1a, the rule with the highest record (order 1)
    assert scores["A"] == pytest.approx(1 - (1 - 0.4) * (1 - 0.1) + w * 1.0, abs=1e-15)
    # B: one family only
    assert scores["B"] == pytest.approx(0.05 + w * 1.0, abs=1e-15)
    # C: direct 0.2 (T1c, order 1) and supply 0.1 (M3_approved, order 0): the highest record is T1c's
    assert scores["C"] == pytest.approx(1 - (1 - 0.2) * (1 - 0.1) + w * 1.0, abs=1e-15)
    # E: direct 0.4 (T1a, order 0) and supply 0.1 (order 0.5): the order is that of T1a
    assert scores["E"] == pytest.approx(1 - (1 - 0.4) * (1 - 0.1) + w * 0.0, abs=1e-15)
    # D and F: a negative rule puts the item below every unlisted item, by its strength, whatever else fires
    assert scores["D"] == -(1.0 + 2.5) and scores["F"] == -(1.0 + 1.0)
    # the noisy-OR of one family is the maximum, so K1b equals K1 when a single family fires
    only_direct = [("T1a", ["A", "B"], np.array([1.0, 0.0]), np.array([5.0, 1.0])), ("T1c", ["A"], np.array([1.0]), np.array([2.0]))]
    assert R.k1b_scores(only_direct, rec, table) == {"A": pytest.approx(0.4 + w), "B": pytest.approx(0.4)}
    # a rule with a record of zero lists an item only through its order term, and an item with no order term is not listed, as in K1
    assert R.k1b_scores([("M1_humangem", ["Z", "Y"], np.array([0.0, 1.0]), np.array([1.0, 2.0]))], rec, table) == {"Y": pytest.approx(w)}


def test_k1b_agrees_with_k1_whenever_only_one_family_fires(synthetic):
    """On the synthetic block, an item that is reached by the rules of one family only gets the same score from K1 and K1b (the noisy-OR of one family is its maximum)."""
    train, test, test_clusters = R.split_genes(synthetic, 11, 0, SETTINGS)
    rec = R.fold_records(synthetic, test_clusters)
    ranker = R.FoldRanker(synthetic, rec)
    checked = multi = 0
    for gene in synthetic.eval_genes:
        entries = synthetic.rule_entries(gene)
        families = defaultdict(set)
        for rule, parents, _order, _strength in entries:
            for parent in parents:
                families[parent].add(synthetic.table.family(rule))
        k1, k1b = ranker.rank_gene(gene), R.k1b_scores(entries, rec, synthetic.table)
        for parent, found in families.items():
            if len(found) == 1:
                assert k1.get(parent, 0.0) == pytest.approx(k1b.get(parent, 0.0), abs=1e-12), (gene, parent)
                checked += 1
            else:
                multi += 1
                assert k1b.get(parent, 0.0) >= k1.get(parent, 0.0) - 1e-12 or any(f == "negative" for f in found), "a second family never lowers the score of a positive item"
    assert checked > 100 and multi > 0


# ---------------------------------------------------------------- the ranks of the frozen scorer

def test_the_canonical_ranks_equal_the_ranks_of_the_frozen_scorer_on_the_synthetic_block(synthetic):
    rng = np.random.default_rng(3)
    for _ in range(6):
        parent_scores = np.zeros(len(synthetic.parents))
        pick = rng.choice(len(synthetic.parents), 9, replace=False)
        parent_scores[pick] = np.round(rng.normal(0, 1, 9), 2)
        rows = [("g", tid, parent_scores[synthetic.pidx[synthetic.library.parent[tid]]]) for tid in sorted(synthetic.library.parent) if parent_scores[synthetic.pidx[synthetic.library.parent[tid]]] != 0.0]
        table = R.score.RankTable(pd.DataFrame(rows, columns=["gene", "intervention_id", "score"]), set(synthetic.library.parent), synthetic.canon, 0.0)
        vec = synthetic.canonical_vector(parent_scores)
        for tid in synthetic.library.parent:
            k = synthetic.canon.ids.index(synthetic.canon(tid))
            assert table.stats("g", tid) == R.rank_stats(vec, k), tid
    vec = synthetic.canonical_vector(np.where(np.arange(len(synthetic.parents)) % 5 == 0, 1.5, 0.0))
    for k in (0, 7, 20):
        assert R.V4.mid_percentile(vec, k) == (R.rank_stats(vec, k)[0] + 0.5 * R.rank_stats(vec, k)[1]) / synthetic.n_items, "the percentile is the mid-percentile of version 4"
    # two forms of one parent that the equivalence table puts in one group are one item; a listed form carries the score of its parent
    assert synthetic.n_items == len(synthetic.library.parent) - 1


def test_the_reciprocal_rank_and_the_safety_auc_follow_the_frozen_definitions():
    assert R.reciprocal_rank(0, 1) == 1.0 and R.reciprocal_rank(2, 1) == pytest.approx(1 / 3) and R.reciprocal_rank(0, 5) == pytest.approx(1 / 3), "a tie takes the mid-rank"
    pos = [("c1", "g1", "p1", 0.5, 0.1), ("c1", "g1", "p2", 0.25, 0.2), ("c2", "g2", "p3", 1.0, 0.0)]
    metrics = R.cv_metrics(pos, [("g1", "q1", 0.3), ("g2", "q2", 0.05)])
    assert metrics["mrr"] == pytest.approx((0.375 + 1.0) / 2), "reciprocal ranks are averaged inside a cluster and then over clusters"
    assert metrics["safety_auc"] == pytest.approx(4 / 6) and metrics["n_pos"] == 3 and metrics["n_con"] == 2
    assert R.cv_metrics([("c", "g", "p", 0.5, 0.5)], [("g", "q", 0.5)])["safety_auc"] == 0.5, "a tie counts half"
    assert R.cv_metrics([], [])["safety_auc"] == 0.5


@pytest.mark.parametrize("track", ["drug", "nutrient"])
def test_on_the_real_labels_the_ranks_equal_those_of_the_frozen_scorer_and_the_fold_records_equal_a_recount(track):
    data = R.load_track(track)
    ranker = S5.Ranker(track)
    rows = pd.concat([pd.read_csv(p, dtype=str).fillna("") for p in S5.TRAINING_TRUTH], ignore_index=True)
    rows = rows[rows["therapeutic_id"].isin(data.library.parent)]
    scores = ranker.scores_for(data.eval_genes[:40])
    table = R.score.RankTable(scores, set(data.library.parent), data.canon, 0.0)
    cidx = {c: i for i, c in enumerate(data.canon.ids)}
    checked = 0
    for gene in data.eval_genes[:40]:
        vec = np.round(data.canonical_vector(data.parent_vector(ranker.rank_gene(gene))), 12)
        for tid in rows.loc[rows["gene"] == gene, "therapeutic_id"]:
            assert table.stats(gene, tid) == R.rank_stats(vec, cidx[data.canon(tid)])
            checked += 1
    assert checked > 50
    # the records of a fold equal a recount that never sees the test clusters
    assign = R.fold_assignment(data.all_clusters, R.SEEDS[0], R.FOLDS)
    test_clusters = {c for c, f in assign.items() if f == 3}
    train = S5.TrainingLabels.__new__(S5.TrainingLabels)
    train.cluster_of = {g: c for g, c in data.labels.cluster_of.items() if c not in test_clusters}
    train.genes = set(train.cluster_of)
    train.kind = {k: v for k, v in data.labels.kind.items() if k[0] in train.genes}
    assert len(train.genes) < len(data.labels.genes)
    recount = S5.records(S5.RuleCounts(data.pairs, train), data.table, track)
    assert R.fold_records(data, test_clusters) == recount
    # and they differ from the records on all clusters, so that the check is not vacuous
    assert R.fold_records(data, test_clusters) != S5.records(data.counts, data.table, track)
    assert {g: ranker.rank_gene(g) for g in data.eval_genes[:5]} == {g: R.FoldRanker(data, ranker.records_for(g)).rank_gene(g) for g in data.eval_genes[:5]}, "the fold ranker is K1 itself"


def test_the_weights_of_each_rival_on_the_real_tracks():
    drug, nutrient = R.load_track("drug"), R.load_track("nutrient")
    assert [m.name for m in drug.k0.engines] == ["flux_v5/flux_accumulation", "metabolic_drug_v5", "suppressor_drug_v5", "target_chaperone_v5"]
    assert [m.name for m in nutrient.k0.engines] == ["cofactors_v5", "flux_v5/flux_bypass"]
    assert (drug.k0.n_weights, drug.k2.n_weights, nutrient.k0.n_weights, nutrient.k2.n_weights) == (8, 34, 4, 72)
    assert drug.k2.n_weights == 2 * len(drug.table.track_rules("drug")) and nutrient.k2.n_weights == 2 * len(nutrient.table.track_rules("nutrient"))
    assert drug.n_items == 4355 and nutrient.n_items == 1045, "the ranked items of protocol section 3"
    for data in (drug, nutrient):
        negative = {r["id"] for r in data.table.track_rules(data.track) if r["sign"] < 0}
        for rule, bounds in zip(data.k2.rule_ids, zip(data.k2.bounds[0::2], data.k2.bounds[1::2])):
            assert bounds == (((None, 0.0),) * 2 if rule in negative else ((0.0, None),) * 2)


# ---------------------------------------------------------------- K0 and K2

def test_k2_weights_obey_the_sign_of_their_rule_and_learn_the_planted_signal(synthetic):
    blocks = R.build_blocks(synthetic, synthetic.eval_genes, synthetic.k2)
    assert len(blocks) == len(synthetic.eval_genes) and blocks[0]["X"].shape == (len(synthetic.parents), synthetic.k2.n_weights)
    w = R.fit_weights(blocks, synthetic.k2, 3.0, 1.0, SETTINGS)
    assert len(w) == 2 * len(synthetic.table.track_rules("drug")) == synthetic.k2.n_weights
    for rule, pair in zip(synthetic.k2.rule_ids, zip(w[0::2], w[1::2])):
        if synthetic.table.rules[rule]["sign"] > 0:
            assert min(pair) >= 0.0, rule
        else:
            assert max(pair) <= 0.0, rule
    index = {name: i for i, name in enumerate(synthetic.k2.names)}
    assert w[index["T1a:listed"]] > 0 and w[index["M3_contra:listed"]] < 0, "the planted signal and the planted harm are learned"
    assert w[index["T1a:listed"]] > w[index["S1:listed"]], "the rule with signal outweighs the rule with decoys only"
    assert w[index["T1b:listed"]] <= 0.0 and w[index["S1:listed"]] >= 0.0
    # the columns of a rule that never fires stay at zero; the fitted weights are finite
    assert np.isfinite(w).all() and w[index["M1_humangem:listed"]] == 0.0


def test_k0_has_one_weight_pair_per_engine_and_k0_and_k2_rank_the_planted_signal_well(synthetic):
    assert synthetic.k0.n_weights == 4 and synthetic.k0.names == ["engA:excess_pos", "engA:excess_neg", "engB:excess_pos", "engB:excess_neg"]
    assert synthetic.k0.bounds == [(0.0, None), (None, 0.0)] * 2
    X = synthetic.k0.matrix("G000")
    assert X.shape == (len(synthetic.parents), 4) and ((X[:, 0] >= 0) & (X[:, 0] <= 1)).all() and ((X[:, 1] >= 0) & (X[:, 1] <= 1)).all(), "zero-anchored features in [0, 1]"
    assert X[synthetic.pidx["P30"], 1] > 0 and X[synthetic.pidx["P30"], 0] == 0, "the negative score of the contraindication rule is a negative excess"
    w, report = R.fit_with_inner_cv(synthetic, synthetic.k0, synthetic.eval_genes, (1, 2, 3), SETTINGS)
    assert w[0] > 0 and w[1] <= 0 and w[2] >= 0 and w[3] <= 0 and report["n_weights"] == 4 and report["C"] in SETTINGS.c_grid
    chance = sum(1.0 / k for k in range(1, synthetic.n_items + 1)) / synthetic.n_items      # the mean reciprocal rank of a random order
    for seed in SETTINGS.seeds:
        fold = R.run_fold(synthetic, seed, 0, SETTINGS)
        for model in R.MODELS:
            metrics = R.cv_metrics(fold["rows"][model]["pos"], fold["rows"][model]["con"])
            assert metrics["n_pos"] > 0 and metrics["mrr"] > 4 * chance, (model, metrics["mrr"])
        assert set(fold["fits"]) == {"K0", "K2"} and fold["fits"]["K2"]["n_weights"] == 34
    # the penalty is chosen on the training clusters: the inner choice is the best inner score, with the safety floor and the tie rule
    settings = R.Settings()
    scored = [((0.1, 1.0), {"mrr": 0.20, "safety_auc": 0.60, "n_con": 50}), ((1.0, 1.0), {"mrr": 0.18, "safety_auc": 0.70, "n_con": 50}), ((10.0, 1.0), {"mrr": 0.18, "safety_auc": 0.70, "n_con": 50})]
    assert R.select_config(scored, settings) == (1.0, 1.0), "the best setting that keeps the safety floor, a tie going to the stronger penalty"
    assert R.select_config([(c, {**m, "safety_auc": 0.5}) for c, m in scored], settings) == (0.1, 1.0), "when no setting keeps the floor, the best score decides"
    assert R.select_config([(c, {**m, "n_con": 3}) for c, m in scored], settings) == (0.1, 1.0), "with too few contraindicated pairs the floor is not applied"


# ---------------------------------------------------------------- the decision rule and the bootstrap

def rival(diff, se, auc=0.80, weights=0):
    return {"diff": diff, "se": se, "safety_auc": auc, "weights": weights}


def test_the_decision_rule_on_synthetic_numbers():
    # a rival that wins by more than one standard error is taken; by exactly one or less, it is not
    won = C.decide({"K1b": rival(0.0101, 0.01), "K0": rival(0.0, 0.01, weights=8), "K2": rival(-0.02, 0.01, weights=34)})
    assert won["selected"] == "K1b" and won["wins"] == {"K1b": True, "K0": False, "K2": False} and won["verdict"] == "K1b is taken"
    for diff in (0.01, 0.0099, 0.0, -0.05, float("nan")):
        stays = C.decide({"K1b": rival(diff, 0.01), "K0": rival(diff, 0.01, weights=8), "K2": rival(diff, 0.01, weights=34)})
        assert stays["selected"] == "K1" and stays["verdict"] == "K1 stays" and not any(stays["eligible"].values()), diff
    # a safety AUC below 0.65 makes a winner ineligible, and exactly 0.65 is enough
    unsafe = C.decide({"K1b": rival(0.05, 0.01, auc=0.6499), "K0": rival(0.0, 0.01, weights=8), "K2": rival(0.0, 0.01, weights=34)})
    assert unsafe["selected"] == "K1" and unsafe["wins"]["K1b"] and not unsafe["safe"]["K1b"] and "safety AUC is below 0.65" in unsafe["reason"]
    assert C.decide({"K1b": rival(0.05, 0.01, auc=0.65)})["selected"] == "K1b"
    # among the rivals that win and are eligible, the one with the fewest fitted weights is taken
    all_win = {"K1b": rival(0.02, 0.01, weights=0), "K0": rival(0.05, 0.01, weights=8), "K2": rival(0.09, 0.01, weights=34)}
    assert C.decide(all_win)["selected"] == "K1b", "the fewest weights wins even though the gain is smaller"
    assert C.decide({**all_win, "K1b": rival(0.005, 0.01)})["selected"] == "K0"
    assert C.decide({**all_win, "K1b": rival(0.005, 0.01), "K0": rival(0.05, 0.01, auc=0.3, weights=8)})["selected"] == "K2", "an unsafe winner is skipped"
    assert C.decide({"K1b": rival(0.02, 0.01, weights=5), "K0": rival(0.04, 0.01, weights=5)})["selected"] == "K0", "equal weights: the larger gain"
    assert C.decide({"K1b": rival(0.02, 0.01, weights=5), "K0": rival(0.02, 0.01, weights=5)})["selected"] == "K0", "equal weights and gain: the name"
    rule = " ".join(C.decision_rule())
    assert "one standard error" in rule and "0.65" in rule and "fewest fitted weights" in rule and "2,000 resamples" in rule and "20261130" in rule and EM_DASH not in rule


def test_the_paired_bootstrap_is_deterministic_paired_and_close_to_the_textbook_error():
    d = np.random.default_rng(0).normal(0.01, 0.05, 400)
    first = C.paired_bootstrap(d)
    assert first == C.paired_bootstrap(d) and first["mean"] == pytest.approx(d.mean())
    assert abs(first["se"] / (d.std(ddof=1) / np.sqrt(400)) - 1) < 0.1 and first["ci_low"] < first["mean"] < first["ci_high"]
    doubled = C.paired_bootstrap(2 * d)
    assert doubled["se"] == pytest.approx(2 * first["se"]), "the same clusters are resampled for every call, so all rivals share the resamples"
    assert C.paired_bootstrap(np.full(30, 0.2))["se"] == pytest.approx(0.0, abs=1e-12)
    assert C.paired_bootstrap(d, seed=1) != first and C.BOOTSTRAP_DRAWS == 2000 and C.BOOTSTRAP_SEED == 20261130
    assert np.isnan(C.paired_bootstrap([])["se"])


# ---------------------------------------------------------------- determinism and the whole comparison on the synthetic block

def test_a_fixed_seed_gives_identical_results(synthetic):
    first = R.run_fold(synthetic, 12, 2, SETTINGS)
    again = R.run_fold(synthetic, 12, 2, SETTINGS)
    assert json.dumps(first, sort_keys=True) == json.dumps(again, sort_keys=True)
    other_seed = R.run_fold(synthetic, 11, 2, SETTINGS)
    assert json.dumps(first["rows"], sort_keys=True) != json.dumps(other_seed["rows"], sort_keys=True), "another seed makes other folds"


def test_the_whole_comparison_runs_on_the_synthetic_block(synthetic, monkeypatch, tmp_path):
    monkeypatch.setitem(R._TRACKS, "drug", synthetic)
    results = C.run_folds(["drug"], SETTINGS, workers=1, log=lambda *_: None)
    assert len(results) == len(SETTINGS.seeds) * SETTINGS.n_folds
    summary = C.summarise_track("drug", results, SETTINGS)
    assert summary["n_pos"] == 2 * N_CLUSTERS and summary["n_clusters"] == N_CLUSTERS and summary["n_assigned"] == N_CLUSTERS and summary["n_con"] == N_CLUSTERS
    assert summary["models"]["K0"]["weights"] == 4 and summary["models"]["K2"]["weights"] == 34 and summary["models"]["K1b"]["weights"] == 0
    for model in R.MODELS:
        assert len(summary["models"][model]["mrr_by_seed"]) == 2 and 0.0 < summary["models"][model]["mrr"] <= 1.0
    assert summary["decision"]["selected"] in ("K1", "K1b", "K0", "K2")
    rows = C.result_rows(summary, SETTINGS)
    assert len(rows) == 4 * 3 and sum(1 for r in rows if r["taken"] is True) == 1
    assert {r["seed"] for r in rows} == {11, 12, "mean"} and all(r["design"] == "test" for r in rows)
    k1 = [r for r in rows if r["model"] == "K1"]
    assert all(r["diff_vs_k1"] == "" for r in k1)
    # the paired difference of a rival is its metric minus that of K1, for every seed and for the mean
    by = {(r["model"], r["seed"]): r for r in rows}
    for model in R.RIVALS:
        for seed in (11, 12, "mean"):
            assert by[(model, seed)]["diff_vs_k1"] == pytest.approx(by[(model, seed)]["mrr_cluster_balanced"] - by[("K1", seed)]["mrr_cluster_balanced"], abs=2e-6)
    text = C.render_markdown({"drug": summary}, SETTINGS, 61.0, 1, {"repurposing_v5/x.csv": "ab" * 32})
    assert EM_DASH not in text and "non-commercial research use only" in text and text.splitlines()[0].endswith("(test design, not the registered result)") and "Decision for the drug track" in text
    assert "The run took 1.0 minutes" in text and "abababababab" in text


def test_a_finished_fold_can_be_kept_and_resumed(synthetic, monkeypatch, tmp_path):
    monkeypatch.setitem(R._TRACKS, "drug", synthetic)
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    task = ("drug", 11, 0, SETTINGS, tmp_path / "work" / "rivals_cache", {"file": "abc"})
    first = C._run_task(task)
    files = list((tmp_path / "work" / "rivals_cache").glob("*.json"))
    assert len(files) == 1
    monkeypatch.setattr(R, "run_fold", lambda *a, **k: pytest.fail("a kept fold must not be run again"))
    assert C._run_task(task) == json.loads(json.dumps(first))
    changed = ("drug", 11, 0, SETTINGS, tmp_path / "work" / "rivals_cache", {"file": "changed"})
    with pytest.raises(pytest.fail.Exception):
        C._run_task(changed)


# ---------------------------------------------------------------- the command line, as a reader would run it

def run_cli(work: Path, workers: int, *extra: str) -> subprocess.CompletedProcess:
    env = {"PATH": "/usr/bin:/bin", "CDG_V5_WORK": str(work), "HOME": str(work)}
    return subprocess.run([sys.executable, "-I", str(V5 / "benchmark" / "stack_v5" / "compare_rivals_v5.py"), "--quick", "--tracks", "nutrient", "--workers", str(workers), *extra],
                          capture_output=True, text=True, cwd=REPO, env=env)


def test_the_quick_run_writes_a_deterministic_csv_and_a_plain_report(tmp_path):
    first = run_cli(tmp_path / "w1", 1)
    assert first.returncode == 0, first.stderr[-800:]
    second = run_cli(tmp_path / "w2", 2)
    assert second.returncode == 0, second.stderr[-800:]
    one, two = tmp_path / "w1" / "rivals_quick", tmp_path / "w2" / "rivals_quick"
    assert (one / "rivals_v5.csv").read_bytes() == (two / "rivals_v5.csv").read_bytes(), "the same seeds give the same bytes, whatever the number of workers"

    def without_run_line(path: Path) -> list[str]:
        return [line for line in path.read_text(encoding="utf-8").splitlines() if not line.startswith("The run took")]
    assert without_run_line(one / "RIVALS_V5.md") == without_run_line(two / "RIVALS_V5.md")
    frame = pd.read_csv(one / "rivals_v5.csv", dtype={"seed": str})
    assert list(frame.columns)[:8] == ["design", "track", "model", "seed", "n_clusters", "n_positive_pairs", "n_contraindicated_pairs", "mrr_cluster_balanced"]
    assert set(frame["design"]) == {"quick"} and set(frame["track"]) == {"nutrient"} and set(frame["model"]) == set(R.MODELS)
    assert sorted(set(frame["seed"])) == ["20261130", "20261131", "mean"] and len(frame) == 12
    means = frame[frame["seed"] == "mean"].set_index("model")
    assert means["taken"].astype(str).str.lower().eq("true").sum() == 1 and means.loc["K1", "decision"].startswith(("K1 stays", "K1b is taken", "K0 is taken", "K2 is taken"))
    assert (means.loc[["K1b", "K0", "K2"], "se_diff_vs_k1"] > 0).all() and means.loc["K2", "fitted_weights"] == 72 and means.loc["K0", "fitted_weights"] == 4
    text = (one / "RIVALS_V5.md").read_text(encoding="utf-8")
    assert EM_DASH not in text and EM_DASH not in first.stdout and "non-commercial research use only" in text and "quick design" in text.splitlines()[0]
    in_code = False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code or not line.strip() or line.lstrip().startswith(("|", "#")):
            continue
        body = re.sub(r"`[^`]*`", "x", re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line))
        assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"
    assert "decision rule" in first.stdout and "Decision for the nutrient track" in text
    # the quick run never writes into the committed results
    assert not (C.RESULTS / "rivals_v5.csv").exists() or (C.RESULTS / "rivals_v5.csv").read_bytes() != (one / "rivals_v5.csv").read_bytes()


# ---------------------------------------------------------------- what the modules may read

def test_the_modules_name_no_sealed_block_and_no_em_dash():
    for name in ("rivals_v5.py", "compare_rivals_v5.py"):
        source = (V5 / "benchmark" / "stack_v5" / name).read_text(encoding="utf-8")
        assert EM_DASH not in source
        docstrings = set()
        tree = ast.parse(source)
        for node in ast.walk(tree):
            if isinstance(node, (ast.Module, ast.FunctionDef, ast.ClassDef)) and node.body and isinstance(node.body[0], ast.Expr) and isinstance(node.body[0].value, ast.Constant):
                docstrings.add(id(node.body[0].value))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docstrings:
                assert not re.search(r"sealed_|truth_v5|truth_set", node.value, re.I), f"{name} names a block that it must not read: {node.value[:60]}"
            if isinstance(node, (ast.Name, ast.Attribute)):
                assert not re.search(r"sealed", getattr(node, "id", getattr(node, "attr", "")), re.I)
    for path in S5.TRAINING_TRUTH:
        assert path.exists() and "sealed" not in str(path).lower()
    assert R.EQUIVALENCE.exists() and "sealed" not in str(R.EQUIVALENCE).lower()


# ---------------------------------------------------------------- the committed results

def test_the_committed_results_are_the_registered_design_and_agree_with_their_report():
    """The CSV and the report of the full run say the same thing, and the decision in them is what the registered rule gives for the numbers in them."""
    csv_path, md_path = C.RESULTS / "rivals_v5.csv", C.RESULTS / "RIVALS_V5.md"
    assert csv_path.exists() and md_path.exists(), "run compare_rivals_v5.py without --quick to write the registered results"
    frame = pd.read_csv(csv_path, dtype={"seed": str})
    text = md_path.read_text(encoding="utf-8")
    assert set(frame["design"]) == {"full"} and set(frame["model"]) == set(R.MODELS) and set(frame["track"]) == {"drug", "nutrient"}
    assert sorted(set(frame["seed"])) == sorted([str(s) for s in R.SEEDS] + ["mean"]) and len(frame) == 2 * 4 * 6
    assert EM_DASH not in text and "non-commercial research use only" in text and "design, not the registered result" not in text.splitlines()[0]
    assert csv_path.stat().st_size < 4_800_000 and md_path.stat().st_size < 4_800_000
    flag = lambda x: str(x).lower() == "true"  # noqa: E731  (a boolean column that also holds empty cells is read as text)
    for track in ("drug", "nutrient"):
        sub = frame[(frame["track"] == track) & (frame["seed"] == "mean")].set_index("model")
        assert list(sub.index) == list(R.MODELS)
        rivals = {m: {"diff": float(sub.loc[m, "diff_vs_k1"]), "se": float(sub.loc[m, "se_diff_vs_k1"]), "safety_auc": float(sub.loc[m, "safety_auc"]), "weights": int(sub.loc[m, "fitted_weights"])} for m in R.RIVALS}
        decision = C.decide(rivals)
        assert [m for m in R.MODELS if flag(sub.loc[m, "taken"])] == [decision["selected"]], "exactly one model is taken, the one that the rule gives"
        for m in R.RIVALS:
            assert flag(sub.loc[m, "wins_by_more_than_1_se"]) == decision["wins"][m] and flag(sub.loc[m, "eligible"]) == decision["eligible"][m], (track, m)
        assert sub.loc["K1", "decision"].startswith(decision["verdict"]) and (sub.loc[["K1b", "K0", "K2"], "se_diff_vs_k1"] > 0).all()
        # the report quotes the same decision and the same numbers
        assert f"Decision for the {C.TRACK_NAME[track]}: {decision['verdict']}." in text and f"- On the {C.TRACK_NAME[track]}, {decision['verdict']}." in text
        for m in R.MODELS:
            assert f"| {m} | {int(sub.loc[m, 'fitted_weights'])} | {sub.loc[m, 'mrr_cluster_balanced']:.4f} |" in text, (track, m)
        by_seed = frame[(frame["track"] == track) & (frame["seed"] != "mean")]
        assert by_seed["n_positive_pairs"].nunique() == 1 and by_seed["n_clusters"].nunique() == 1
        assert sub.loc["K0", "fitted_weights"] == (8 if track == "drug" else 4) and sub.loc["K2", "fitted_weights"] == (34 if track == "drug" else 72)
        # the safety floor is applied to the mean over the seeds
        assert all(flag(sub.loc[m, "safety_auc_at_least_0.65"]) == (sub.loc[m, "safety_auc"] >= R.SAFETY_FLOOR) for m in R.MODELS)
