#!/usr/bin/env python3
"""The three rivals of the default ranker K1 (protocol section 4.5): K0, K1b and K2, scored on the same library and with the same unlisted convention as K1.

Every model scores (gene, parent) pairs, where the parent of a library item is its ChEMBL parent or its own identifier (as in `stack_v5`), and every form of a parent gets the
score of the parent. Items that no rule or engine lists are unlisted and tie at 0; an item that a negative rule reaches is ordered below every unlisted item.
- K1 is `stack_v5.Ranker`, unchanged: the best record among the positive rules that fire plus 1e-4 times the order of the item inside that rule.
  Here its records come from the training clusters of one outer fold only (`FoldRanker`).
- K1b replaces the maximum by the noisy-OR of the best record of each family that fires: 1 - product(1 - p_family), plus the same order term of the rule with the highest record.
- K0 is the encoding of version 4 (`stack_v4.SparseMethodFeatures`: a zero-anchored [0, 1] excess-over-unlisted feature for the positive scores and one for the negative scores
  of an engine) with one fitted weight pair per engine (the sources of the rule table: a weight of at least 0 on the positive feature, at most 0 on the negative one).
- K2 is the sign-constrained pairwise fit of version 4 (`stack_v4.fit_ordinal_ranker`: positive > unlabelled > contraindicated, L2 penalty, box constraints) with two weights per
  rule of `rules_v5.json`: a listed term (1 when the rule lists the item) and a strength term (the order of the item inside the rule, 1 for the strongest, falling to 0),
  both of at least 0 for a positive rule and at most 0 for a negative one.
K0 and K2 have no popularity prior, no contraindication prior and no signed-adjacency feature: those are not engines, and K1 has none of them.
The penalty of K0 and K2 is chosen by an inner cluster cross-validation on the training clusters of the outer fold only (`fit_with_inner_cv`).

The rank of an item is the rank that the frozen scorer gives: among the canonical library items (equivalence groups count as one item), unlisted items tie below every listed
item, ties take the mid-rank, and the reciprocal rank is 1 / (n_greater + (n_equal + 1) / 2).
Only the development and block B labels (`stack_v5.TRAINING_TRUTH`) are read; block C and block D are never opened.
"""
from __future__ import annotations

import json
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared"))
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "repurposing_v4" / "benchmark" / "stack_v4"))
import stack_v4 as V4  # noqa: E402  (the version 4 features and fit; it puts the frozen version 3 scorer on the path)
import stack_v5 as S5  # noqa: E402

score = V4.S    # the frozen version 3 scorer module (Canon, RankTable): imported, never edited

SEEDS = (20261130, 20261131, 20261132, 20261133, 20261134)
FOLDS = 8
SAFETY_FLOOR = 0.65
MODELS = ("K1", "K1b", "K0", "K2")
RIVALS = ("K1b", "K0", "K2")
FITTED = ("K0", "K2")
EQUIVALENCE = S5.V4 / "shared" / "library_v4" / "equivalence_v4.csv"
SCORE_DECIMALS = 12     # the decimals that `stack_v5.Ranker.scores_for` writes; two scores that agree to this many decimals are tied


@dataclass(frozen=True)
class Settings:
    """The registered design (`FULL`) and the quick design for tests (`QUICK`)."""
    n_folds: int = FOLDS
    seeds: tuple[int, ...] = SEEDS
    inner_folds: int = 4
    c_grid: tuple[float, ...] = (0.1, 0.3, 1.0, 3.0, 10.0)           # the grid of `stack_v4`
    lambda_grid: tuple[float, ...] = (1.0, 3.0)                      # the safety weights of `stack_v4` (lambda_safe); lambda_contra is half of it
    contra_ratio: float = 0.5
    min_contra: int = 8                                              # fewer contraindicated pairs than this and the safety floor is not applied (as in `stack_v4`)
    safety_floor: float = SAFETY_FLOOR
    label: str = "full"


FULL = Settings()
QUICK = Settings(n_folds=4, seeds=SEEDS[:2], inner_folds=3, c_grid=(0.1, 1.0), lambda_grid=(1.0,), label="quick")


# ---------------------------------------------------------------- folds and the records of the training folds

def fold_assignment(clusters, seed, n_folds: int) -> dict[str, int]:
    """Cluster -> fold. A cluster is never split, and the folds differ in size by at most one cluster (the shuffle and the round robin of `stack_v4`).

    `seed` may be an integer or a sequence of integers (numpy builds the generator from it)."""
    ordered = sorted(set(clusters))
    k = max(1, min(n_folds, len(ordered)))
    perm = np.random.default_rng(seed).permutation(len(ordered))
    return {ordered[i]: j % k for j, i in enumerate(perm)}


class FoldCounts(S5.RuleCounts):
    """The counts of `stack_v5.RuleCounts` with a whole set of clusters left out (the test fold), so that the records rest on the training clusters only."""

    def __init__(self, base: S5.RuleCounts):
        self.n, self.h, self.contra = base.n, base.h, base.contra

    def totals(self, rule: str, exclude_cluster=None) -> tuple[int, int, int]:
        left_out = exclude_cluster if isinstance(exclude_cluster, (set, frozenset)) else {exclude_cluster}
        n = sum(v for c, v in self.n[rule].items() if c not in left_out)
        h = sum(v for c, v in self.h[rule].items() if c not in left_out)
        k = sum(1 for c, v in self.n[rule].items() if c not in left_out and v > 0)
        return n, h, k


class FoldRanker(S5.Ranker):
    """K1 for one outer fold: `rank_gene` is the unchanged method of `stack_v5.Ranker`, and the records are those of the training clusters, whatever the gene."""

    def __init__(self, data: TrackData, fold_records: dict[str, dict]):
        self.track, self.table, self.library, self.labels = data.track, data.table, data.library, data.labels
        self.pairs, self.counts, self._by_gene, self._records = data.pairs, data.counts, data.by_gene, {}
        self._fold_records = fold_records

    def records_for(self, gene: str) -> dict[str, dict]:
        return self._fold_records


def fold_records(data: TrackData, test_clusters) -> dict[str, dict]:
    """The record of every positive rule from the counts of the clusters that are not in the test fold."""
    return S5.records(FoldCounts(data.counts), data.table, data.track, frozenset(test_clusters))


def k1b_scores(entries: list, records: dict[str, dict], table: S5.RuleTable) -> dict[str, float]:
    """K1b for one gene: for each parent, the best record of each family among the rules that fire, combined as 1 - product(1 - p_family), plus `order_weight` times the order
    of the item inside the rule with the highest record (a tie of records goes to the larger order). A negative rule orders the item below every unlisted item, as in K1.

    `entries` is a list of (rule, parents, order, strength) with one entry per rule that fires for the gene."""
    family_best: dict[str, dict[str, float]] = defaultdict(dict)
    best_rule: dict[str, tuple[float, float]] = {}
    negative: dict[str, float] = {}
    for rule, parents, order, strength in entries:
        if table.rules[rule]["sign"] < 0:
            for parent, s in zip(parents, strength):
                negative[parent] = max(negative.get(parent, 0.0), float(s))
            continue
        p, family = records[rule]["p"], table.family(rule)
        for parent, o in zip(parents, order):
            if p > family_best[parent].get(family, -1.0):
                family_best[parent][family] = p
            key = (p, float(o))
            if parent not in best_rule or key > best_rule[parent]:
                best_rule[parent] = key
    scores: dict[str, float] = {}
    for parent, best in family_best.items():
        miss = 1.0
        for p in best.values():
            miss *= 1.0 - p
        value = (1.0 - miss) + table.order_weight * best_rule[parent][1]
        if value > 0.0:
            scores[parent] = value
    for parent, strength in negative.items():
        scores[parent] = -(1.0 + strength)
    return scores


def order_in_rule(scores: pd.Series) -> np.ndarray:
    """The order of an item inside a rule for a gene: 1 for the strongest, falling evenly to 0 for the weakest (ties share the better rank); 1 for a rule with one item."""
    n = len(scores)
    if n == 1:
        return np.ones(1)
    rank = scores.rank(ascending=False, method="min").to_numpy()
    return 1.0 - (rank - 1.0) / (n - 1.0)


# ---------------------------------------------------------------- the data of one track

def engine_specs(track: str, table: S5.RuleTable) -> list[dict]:
    """One spec per engine of the track for `stack_v4.SparseMethodFeatures`: the sources of the rule table, with their official score file and scope file.

    An engine that writes no score for an unlisted pair (scope `unlisted_score` null) keeps its positive scores only, as the version 4 configuration of the nutrient track did."""
    specs = []
    for source in sorted({r["source"] for r in table.track_rules(track)}):
        folder = S5.V5 / "methods" / source
        scores = folder / "scores_long.csv.gz"
        scores = scores if scores.exists() else folder / "components_long.csv.gz"
        scope = json.loads((folder / "scope.json").read_text(encoding="utf-8"))
        spec = {"name": source, "scores": str(scores), "scope": str(folder / "scope.json")}
        if scope.get("unlisted_score") is None:
            spec["drop_nonpositive_when_no_unlisted"] = True
        specs.append(spec)
    return specs


class K0Features:
    """The version 4 encoding of the engines: two columns per engine (positive excess, negative excess), weights of at least 0 and at most 0."""

    name = "K0"

    def __init__(self, data: TrackData, specs: list[dict]):
        tids = sorted(data.library.parent)
        parent_map = pd.DataFrame({"intervention_id": tids, "group_id": [data.library.parent[t] for t in tids]})
        canon = score.Canon(set(tids), parent_map)          # the forms of one parent are one item: the engine score of a parent is the strongest of its forms
        assert canon.ids == data.parents
        item_index = {c: i for i, c in enumerate(canon.ids)}
        self.engines = [V4.SparseMethodFeatures(spec, set(tids), canon, item_index) for spec in specs]
        self.names = [f"{m.name}:{part}" for m in self.engines for part in ("excess_pos", "excess_neg")]
        self.bounds = [b for _ in self.engines for b in ((0.0, None), (None, 0.0))]
        self.n_weights = len(self.names)
        self._cache: dict[str, np.ndarray] = {}

    def matrix(self, gene: str) -> np.ndarray:
        if gene not in self._cache:
            self._cache[gene] = np.hstack([m.feats(gene) for m in self.engines])
        return self._cache[gene]


class K2Features:
    """Two columns per rule of the track's rule table: listed (1 when the rule lists the item) and strength (the order of the item inside the rule)."""

    name = "K2"

    def __init__(self, data: TrackData):
        self.data = data
        self.rule_ids = [r["id"] for r in data.table.track_rules(data.track)]
        self.names = [f"{rule}:{part}" for rule in self.rule_ids for part in ("listed", "strength")]
        self.bounds = []
        for rule in self.rule_ids:
            self.bounds += [(0.0, None)] * 2 if data.table.rules[rule]["sign"] > 0 else [(None, 0.0)] * 2
        self.n_weights = len(self.names)
        self._index = {rule: i for i, rule in enumerate(self.rule_ids)}
        self._cache: dict[str, np.ndarray] = {}

    def matrix(self, gene: str) -> np.ndarray:
        if gene not in self._cache:
            X = np.zeros((len(self.data.parents), self.n_weights))
            for rule, parents, order, _strength in self.data.rule_entries(gene):
                r = self._index[rule]
                rows = np.array([self.data.pidx[p] for p in parents if p in self.data.pidx], dtype=np.int64)
                keep = np.array([p in self.data.pidx for p in parents], dtype=bool)
                X[rows, 2 * r] = 1.0
                X[rows, 2 * r + 1] = order[keep]
            self._cache[gene] = X
        return self._cache[gene]


class TrackData:
    """Everything the four models need for one track: the library and its canonical items, the labels, the parent-level rule pairs and the engine features.

    `pairs` has the columns gene, parent, rule, score (as `stack_v5.Ranker.pairs`); `truth_rows` the columns gene, cluster_id, therapeutic_id, label of the training labels
    that belong to the library; `equivalence` the columns intervention_id and group_id (or None); `universe` the genes in the scope of the models."""

    def __init__(self, track: str, table: S5.RuleTable, library: S5.TrackLibrary, labels: S5.TrainingLabels, pairs: pd.DataFrame, truth_rows: pd.DataFrame,
                 equivalence: pd.DataFrame | None, universe, engines: list[dict]):
        self.track, self.table, self.library, self.labels, self.pairs = track, table, library, labels, pairs
        self.universe = set(universe)
        self.cluster_of = labels.cluster_of
        self.by_gene = {g: sub for g, sub in pairs.groupby("gene")}
        self.counts = S5.RuleCounts(pairs, labels)
        self.parents = sorted(library.forms)
        self.pidx = {p: i for i, p in enumerate(self.parents)}
        tids = sorted(library.parent)
        self.canon = score.Canon(set(tids), equivalence)
        cidx = {c: i for i, c in enumerate(self.canon.ids)}
        self.n_items = len(self.canon.ids)
        self.form_parent = np.array([self.pidx[library.parent[t]] for t in tids], dtype=np.int64)
        self.form_canon = np.array([cidx[self.canon(t)] for t in tids], dtype=np.int64)
        # the pairs to rank: a pair is (gene, parent); its items are the canonical items of the label rows that name it
        items: dict[str, dict[tuple[str, str], set[int]]] = {"positive": defaultdict(set), "contraindicated": defaultdict(set)}
        for gene, tid, label in zip(truth_rows["gene"], truth_rows["therapeutic_id"], truth_rows["label"]):
            parent = library.parent[tid]
            kind = labels.kind.get((gene, parent))
            if gene in self.universe and kind in items and (label.startswith("positive") if kind == "positive" else label == kind):
                items[kind][(gene, parent)].add(cidx[self.canon(tid)])
        self.positives: dict[str, list] = defaultdict(list)
        self.contras: dict[str, list] = defaultdict(list)
        for kind, target in (("positive", self.positives), ("contraindicated", self.contras)):
            for (gene, parent), cs in sorted(items[kind].items()):
                target[gene].append((parent, np.array(sorted(cs), dtype=np.int64)))
        self.pos_idx = {g: sorted(self.pidx[p] for p, _ in v) for g, v in self.positives.items()}
        self.con_idx = {g: sorted(self.pidx[p] for p, _ in v) for g, v in self.contras.items()}
        self.eval_genes = sorted(set(self.positives) | set(self.contras))          # the genes with a pair to rank (and to learn from)
        self.all_clusters = sorted({self.cluster_of[g] for g in labels.genes if g in self.universe})
        self.positive_clusters = sorted({self.cluster_of[g] for g in self.positives})
        self._entries: dict[str, list] = {}
        self.k0 = K0Features(self, engines)
        self.k2 = K2Features(self)

    # -- what a rule says about a gene
    def rule_entries(self, gene: str) -> list:
        """For each rule that fires for the gene: (rule, parents, order inside the rule, strength), in the order of the rule ids."""
        if gene not in self._entries:
            sub = self.by_gene.get(gene)
            out = []
            if sub is not None:
                for rule, group in sub.groupby("rule", sort=True):
                    out.append((rule, group["parent"].tolist(), order_in_rule(group["score"]), group["score"].to_numpy(dtype=float)))
            self._entries[gene] = out
        return self._entries[gene]

    # -- from parent scores to the ranks that the frozen scorer gives
    def parent_vector(self, scores: dict[str, float]) -> np.ndarray:
        vec = np.zeros(len(self.parents))
        for parent, value in scores.items():
            if parent in self.pidx:
                vec[self.pidx[parent]] = value
        return vec

    def canonical_vector(self, parent_scores: np.ndarray) -> np.ndarray:
        """The score of every canonical library item: a listed form carries the score of its parent, a canonical item is the strongest of its listed forms, the rest is 0."""
        listed = parent_scores[self.form_parent] != 0.0
        best = np.full(self.n_items, -np.inf)
        np.maximum.at(best, self.form_canon[listed], parent_scores[self.form_parent[listed]])
        return np.where(np.isfinite(best), best, 0.0)

    def score_gene(self, gene: str, parent_scores: np.ndarray) -> tuple[list, list]:
        """Reciprocal rank and percentile of the positive pairs of a gene, and the percentile of its contraindicated pairs, among the canonical library items.

        Rows are (cluster, gene, parent, reciprocal rank, percentile) and (gene, parent, percentile). A pair that names several forms takes the mean over its canonical items."""
        vec = np.round(self.canonical_vector(parent_scores), SCORE_DECIMALS)
        cluster = self.cluster_of[gene]
        pos, con = [], []
        for parent, cs in self.positives.get(gene, ()):
            stats = [rank_stats(vec, k) for k in cs]
            pos.append((cluster, gene, parent, float(np.mean([reciprocal_rank(g, e) for g, e in stats])), float(np.mean([(g + 0.5 * e) / self.n_items for g, e in stats]))))
        for parent, cs in self.contras.get(gene, ()):
            stats = [rank_stats(vec, k) for k in cs]
            con.append((gene, parent, float(np.mean([(g + 0.5 * e) / self.n_items for g, e in stats]))))
        return pos, con


def rank_stats(vec: np.ndarray, k: int) -> tuple[int, int]:
    """(items with a higher score, items with the same score including the item itself), as `score.RankTable.stats` counts them."""
    s = vec[k]
    return int((vec > s).sum()), int((vec == s).sum())


def reciprocal_rank(n_gt: int, n_eq: int) -> float:
    """The reciprocal rank with the mid-rank of a tie, as the frozen scorer computes it."""
    return 1.0 / (n_gt + (n_eq + 1.0) / 2.0)


def cv_metrics(pos: list, con: list) -> dict:
    """Cluster-balanced mean reciprocal rank and the safety AUC of pooled rows: the share of (contraindicated, true treatment) pairs in which the contraindicated pair ranks below
    the true treatment, ties counting half (`stack_v4.mann_whitney_auc`, the statistic behind the Mann-Whitney test of the frozen scorer)."""
    if not pos:
        return {"mrr": float("nan"), "safety_auc": 0.5, "n_pos": 0, "n_con": len(con), "clusters": {}}
    frame = pd.DataFrame(pos, columns=["cluster", "gene", "parent", "rr", "pct"])
    by_cluster = frame.groupby("cluster")["rr"].mean()
    return {"mrr": float(by_cluster.mean()), "safety_auc": float(V4.mann_whitney_auc(frame["pct"].tolist(), [c[2] for c in con])), "n_pos": int(len(frame)), "n_con": len(con),
            "clusters": {str(c): float(v) for c, v in by_cluster.items()}}


# ---------------------------------------------------------------- K0 and K2: blocks, fit, inner cross-validation

def build_blocks(data: TrackData, genes: list[str], feats) -> list[dict]:
    """The training blocks of `stack_v4.fit_ordinal_ranker` (one per gene with a true treatment or a contraindicated pair), with the cluster weights of `stack_v4`.

    Adapted from `stack_v4.build_training_blocks`, which always appends the two priors to the feature matrix."""
    usable = [g for g in genes if data.pos_idx.get(g) or data.con_idx.get(g)]
    npos: dict[str, int] = defaultdict(int)
    ncon: dict[str, int] = defaultdict(int)
    for g in usable:
        npos[data.cluster_of[g]] += len(data.pos_idx.get(g, ()))
        ncon[data.cluster_of[g]] += len(data.con_idx.get(g, ()))
    all_idx = np.arange(len(data.parents))
    blocks = []
    for g in usable:
        pos_i = np.array(data.pos_idx.get(g, ()), dtype=np.int64)
        con_i = np.array(data.con_idx.get(g, ()), dtype=np.int64)
        used = np.zeros(len(data.parents), dtype=bool)
        used[pos_i] = True
        used[con_i] = True
        cl = data.cluster_of[g]
        blocks.append({"gene": g, "cluster": cl, "X": feats.matrix(g), "pos": pos_i, "con": con_i, "unl": all_idx[~used],
                       "w_pos": 1.0 / max(1, npos[cl]), "w_con": 1.0 / max(1, ncon[cl])})
    return blocks


def fit_weights(blocks: list[dict], feats, C: float, lam: float, settings: Settings) -> np.ndarray:
    return V4.fit_ordinal_ranker(blocks, feats.bounds, C=C, lambda_safe=lam, lambda_contra=lam * settings.contra_ratio)


def evaluate_linear(data: TrackData, feats, w: np.ndarray, genes: list[str]) -> tuple[list, list]:
    pos, con = [], []
    for g in genes:
        p, c = data.score_gene(g, np.round(feats.matrix(g) @ w, SCORE_DECIMALS))
        pos += p
        con += c
    return pos, con


def m_safe(metrics: dict, settings: Settings) -> bool:
    """True when the safety AUC of a (pooled) cross-validation reaches the floor."""
    return metrics["safety_auc"] >= settings.safety_floor


def select_config(scored: list, settings: Settings) -> tuple[float, float]:
    """The (C, lambda) with the highest inner cluster-balanced MRR among those whose inner safety AUC reaches the floor (all of them when no configuration reaches it or
    when there are too few contraindicated pairs to judge), a tie going to the stronger penalty (smaller C) and then to the smaller safety weight."""
    assessable = any(m["n_con"] >= settings.min_contra for _, m in scored)
    pool = [t for t in scored if m_safe(t[1], settings)] if assessable else scored
    pool = pool or scored
    return min(pool, key=lambda t: (-round(t[1]["mrr"], 10), t[0][0], t[0][1]))[0]


def fit_with_inner_cv(data: TrackData, feats, train_genes: list[str], inner_seed, settings: Settings) -> tuple[np.ndarray, dict]:
    """Choose (C, lambda) by a cluster cross-validation inside the training clusters, then fit on all of them. Returns the weights and a report of the choice."""
    genes = [g for g in train_genes if data.pos_idx.get(g) or data.con_idx.get(g)]
    clusters = sorted({data.cluster_of[g] for g in genes})
    assign = fold_assignment(clusters, inner_seed, settings.inner_folds)
    configs = [(C, lam) for lam in settings.lambda_grid for C in settings.c_grid]
    pooled = {cfg: ([], []) for cfg in configs}
    for j in range(max(assign.values()) + 1 if assign else 0):
        inner_train = [g for g in genes if assign[data.cluster_of[g]] != j]
        inner_test = [g for g in genes if assign[data.cluster_of[g]] == j]
        blocks = build_blocks(data, inner_train, feats)
        for cfg in configs:
            pos, con = evaluate_linear(data, feats, fit_weights(blocks, feats, cfg[0], cfg[1], settings), inner_test)
            pooled[cfg][0].extend(pos)
            pooled[cfg][1].extend(con)
    scored = [(cfg, cv_metrics(*pooled[cfg])) for cfg in configs]
    C, lam = select_config(scored, settings)
    w = fit_weights(build_blocks(data, genes, feats), feats, C, lam, settings)
    return w, {"C": C, "lambda": lam, "n_weights": feats.n_weights, "nonzero": int((np.abs(w) > 1e-12).sum()), "inner_mrr": next(m["mrr"] for cfg, m in scored if cfg == (C, lam))}


# ---------------------------------------------------------------- one outer fold of one seed

def split_genes(data: TrackData, seed: int, fold: int, settings: Settings) -> tuple[list[str], list[str], set[str]]:
    """The genes of the training clusters, the genes of the test clusters (both with a true treatment or a contraindicated pair), and the test clusters, for one outer fold."""
    assign = fold_assignment(data.all_clusters, seed, settings.n_folds)
    test_clusters = {c for c, f in assign.items() if f == fold}
    train_genes = [g for g in data.eval_genes if data.cluster_of[g] not in test_clusters]
    test_genes = [g for g in data.eval_genes if data.cluster_of[g] in test_clusters]
    return train_genes, test_genes, test_clusters


def predict_fold(data: TrackData, seed: int, fold: int, settings: Settings, genes: list[str] | None = None) -> dict:
    """The parent scores of the four models for the genes of the test clusters of one outer fold (or for `genes`), each model counted or fitted on the training clusters only.

    Returns {"predictions": {model: {gene: scores over the parents}}, "fits": {model: report with the weights}, "test_genes", "test_clusters"}."""
    train_genes, test_genes, test_clusters = split_genes(data, seed, fold, settings)
    genes = test_genes if genes is None else list(genes)
    rec = fold_records(data, test_clusters)
    ranker = FoldRanker(data, rec)
    predictions = {"K1": {g: data.parent_vector(ranker.rank_gene(g)) for g in genes},
                   "K1b": {g: data.parent_vector(k1b_scores(data.rule_entries(g), rec, data.table)) for g in genes}}
    fits = {}
    for model, feats in (("K0", data.k0), ("K2", data.k2)):
        w, report = fit_with_inner_cv(data, feats, train_genes, (seed, fold, 17), settings)
        predictions[model] = {g: feats.matrix(g) @ w for g in genes}
        fits[model] = {**report, "weights": [float(x) for x in w]}
    return {"predictions": predictions, "fits": fits, "test_genes": test_genes, "test_clusters": sorted(test_clusters)}


def run_fold(data: TrackData, seed: int, fold: int, settings: Settings) -> dict:
    """Score the test clusters of one outer fold with the four models.

    Returns {"seed", "fold", "n_test_clusters", "rows": {model: {"pos": [...], "con": [...]}}, "fits": {model: report}}."""
    out = predict_fold(data, seed, fold, settings)
    rows = {m: {"pos": [], "con": []} for m in MODELS}
    for model in MODELS:
        for g in out["test_genes"]:
            pos, con = data.score_gene(g, np.round(out["predictions"][model][g], SCORE_DECIMALS))
            rows[model]["pos"] += pos
            rows[model]["con"] += con
    return {"seed": seed, "fold": fold, "n_test_clusters": len(out["test_clusters"]), "rows": rows, "fits": out["fits"]}


# ---------------------------------------------------------------- loading the real tracks

def read_universe() -> set[str]:
    return {line.strip() for line in S5.UNIVERSE_FILE.read_text(encoding="utf-8").splitlines() if line.strip()}


def load_track(track: str) -> TrackData:
    """The real data of a track: the rule pairs and labels of `stack_v5` (development and block B only), the version 4 equivalence table and the engines of the rule table."""
    for path in S5.TRAINING_TRUTH:
        assert "sealed" not in str(path).lower(), "block C and block D are not training labels"
    table = S5.RuleTable()
    ranker = S5.Ranker(track, table)
    rows = pd.concat([pd.read_csv(p, dtype=str).fillna("") for p in S5.TRAINING_TRUTH], ignore_index=True)
    rows = rows[rows["therapeutic_id"].isin(ranker.library.parent)]
    equivalence = pd.read_csv(EQUIVALENCE, dtype=str).rename(columns={"therapeutic_id": "intervention_id"})
    return TrackData(track, table, ranker.library, ranker.labels, ranker.pairs, rows, equivalence, read_universe(), engine_specs(track, table))


_TRACKS: dict[str, TrackData] = {}


def cached_track(track: str) -> TrackData:
    """One load per process: the worker processes of the comparison each build a track once."""
    if track not in _TRACKS:
        _TRACKS[track] = load_track(track)
    return _TRACKS[track]
