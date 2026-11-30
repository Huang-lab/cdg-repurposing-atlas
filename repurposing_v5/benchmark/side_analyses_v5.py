#!/usr/bin/env python3
"""The family check of section 4.6 and the registered side analyses of block D (protocol section 7 and amendment 6), run after the one-shot run.

This module reads block D only after the marker of the one-shot run exists. It changes no model, no score and no list; it describes what block D shows.
Every analysis is descriptive, with intervals, and each table says what limits it:

- `family_check_v5.csv`: for each rule family of each track, the pairs that its rules listed on the labelled genes of block D, the true treatments among them, and the rule of section 4.6:
  a family leaves the main list only if it has at least 30 scored pairs, a hit rate below 0.05, and a one-sided exact binomial test of a true rate of 0.05 or more gives p below 0.05.
  The decision rests on all rules of the family, as the protocol says; the same count for the rules above the bar only is printed beside it as a check.
- `bar_test_v5.csv`: the hit rate of leads above the bar against leads below it, the generic metabolites (amendment 6) against the other leads above the bar, and how many of the true
  treatments of the track were listed at all and listed above the bar.
- `paired_vs_v4_v5.csv`: the percentile rank of the pairs that a version 5 model and its version 4 counterpart both cover, as a difference with a cluster-bootstrap interval.
- `cluster_null_v5.csv`: the mean percentile rank of a registered model against a null that moves the true treatments of a whole cluster to the genes of another cluster, so that the
  scorer's gene shuffle, which treats the pairs of a cluster as independent, is not the only null shown.
- `safety_auc_v5.csv`: the share of (contraindicated, true treatment) pairs in which the contraindicated pair ranks below the true treatment, with a cluster-bootstrap interval, on the
  development and block B labels (block D has no contraindicated pair, so the scorer cannot assess it there).

A "lead" is a gene and a ChEMBL parent that some positive rule of the track lists (`stack_v5.RuleCounts` counts the same pairs), on a gene that has a labelled item of the track.
The report `SIDE_ANALYSES_V5.md` is written by this module from the tables; no number in it is typed by hand.

usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/side_analyses_v5.py
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
V5 = HERE.parent
sys.path.insert(0, str(V5 / "shared"))
sys.path.insert(0, str(HERE / "stack_v5"))
sys.path.insert(0, str(V5.parent / "repurposing_v3" / "benchmark" / "harness"))
sys.path.insert(0, str(V5.parent / "repurposing_v4" / "benchmark" / "harness"))
import cdg_predictions_v5 as predictions  # noqa: E402
import paths_v5  # noqa: E402
import score as frozen_scorer  # noqa: E402  (the frozen version 3 scorer: its rank table is used as it is)
import score_v4 as frozen_scorer_v4  # noqa: E402  (its readers of the version 4 library and equivalence table)
import stack_v5 as stack  # noqa: E402
from io_v5 import write_csv, write_json, write_text  # noqa: E402

MARKER = HERE / "results" / "BLOCK_D_SCORED_V5.json"
BLOCK_D_FILE = paths_v5.SEALED_D_DIR / "truth_v5_sealed_D.csv"
BLOCK_D_RESULTS = HERE / "results" / "block_D"
OUT_DIR = HERE / "results" / "side_analyses"
REPORT = HERE / "results" / "SIDE_ANALYSES_V5.md"
FINDINGS_FILE = OUT_DIR / "findings_v5.json"
TRACKS = ("drug", "nutrient")
SEED, DRAWS = 20261130, 10_000        # the seed and draws of the scorer
FAMILY_MIN_PAIRS, FAMILY_RATE, FAMILY_ALPHA = 30, 0.05, 0.05
VERSION_4_PARTNER = (("P1", "V4_genespec"), ("P2", "V4_devonly"))   # the version 5 model and the version 4 ranker with the same use of popularity
BASIS_ALL, BASIS_BAR = "all rules of the family", "only rules above the bar"


# ---------------------------------------------------------------------------------------------------------------------------------- small statistics
def binomial_cdf(h: int, n: int, p: float) -> float:
    """P(X <= h) for X binomial with n trials and success rate p, exactly."""
    if n <= 0:
        return 1.0
    return float(min(1.0, sum(math.comb(n, k) * p**k * (1 - p) ** (n - k) for k in range(0, min(h, n) + 1))))


def rate(h: int, n: int) -> float | str:
    return round(h / n, 4) if n else ""


def percentile_interval(values: np.ndarray, level: float = 0.95) -> tuple[float, float]:
    low, high = np.nanpercentile(values, [100 * (1 - level) / 2, 100 * (1 + level) / 2])
    return float(low), float(high)


class ScorerRanks:
    """The percentile rank that the frozen scorer gives a pair under a model: (items above + half of the items tied with it) / library size.

    It is the rank table of the scorer itself (`score.RankTable`), built the way `score_v4.py` builds it: the library of the track, equivalent forms of one item counted as one,
    and the unlisted items given the score that the scope file of the model names. So it reproduces the `pct` of the scorer's own result files, and a gene that the model lists
    nothing for has every item tied at 0.5.
    """

    def __init__(self, scores: pd.DataFrame, scope: dict):
        libdir = paths_v5.V4 / "shared" / "library_v4"
        lib_ids = frozen_scorer_v4.load_v4_library_ids(libdir, list(scope["libraries"]))
        canon = frozen_scorer.Canon(lib_ids, frozen_scorer_v4.load_v4_equivalence(libdir))
        self.table = frozen_scorer.RankTable(scores.assign(score=scores["score"].astype(float)), lib_ids, canon, scope.get("unlisted_score"))

    def pct(self, gene: str, item: str) -> float:
        return float(self.table.pct(gene, item))


def scope_of(track: str, results: Path | None = None) -> dict:
    """The scope file of the registered model P1 of a track in the results of block D (the libraries and the score of an unlisted item)."""
    folder = (results or BLOCK_D_RESULTS) / f"{track}__P1__D"
    return json.loads((folder / "scope.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------------------------------------------------------------- the leads of a block
def block_leads(track: str, truth_path: Path = BLOCK_D_FILE, ranker: stack.Ranker | None = None) -> tuple[pd.DataFrame, stack.TrainingLabels, stack.Ranker]:
    """One row per gene and ChEMBL parent that a positive rule lists, on the labelled genes of a block, with whether it is a true treatment and which families and bar it has."""
    ranker = ranker or stack.Ranker(track)
    labels = stack.TrainingLabels(track, ranker.library, paths=(truth_path,), allow_sealed=True)
    table = predictions.predictions_for_track(track, sorted(labels.genes))
    table = table[table["rules_that_fire"] != ""]
    rows = []
    for rec in table.to_dict("records"):
        rules = [r for r in rec["rules_that_fire"].split(";") if r]
        above = [r for r in rec["rules_above_the_bar"].split(";") if r]
        kind = labels.kind.get((rec["gene"], rec["parent"]))
        rows.append({"gene": rec["gene"], "parent": rec["parent"], "name": rec["name"], "cluster": labels.cluster_of[rec["gene"]], "hit": kind == "positive",
                     "contraindicated": kind == "contraindicated", "families": tuple(sorted({ranker.table.family(r) for r in rules})),
                     "above_families": tuple(sorted({ranker.table.family(r) for r in above})), "above_the_bar": bool(above), "generic": bool(rec["generic_metabolite"])})
    leads = pd.DataFrame(rows, columns=["gene", "parent", "name", "cluster", "hit", "contraindicated", "families", "above_families", "above_the_bar", "generic"])
    return leads.sort_values(["gene", "parent"]).reset_index(drop=True), labels, ranker


# ---------------------------------------------------------------------------------------------------------------------------------- the family check
def family_rows(track: str, leads: pd.DataFrame, families: list[str]) -> list[dict]:
    rows = []
    for basis, column in ((BASIS_ALL, "families"), (BASIS_BAR, "above_families")):
        for family in families:
            sub = leads[leads[column].map(lambda members, f=family: f in members)]
            n, h = len(sub), int(sub["hit"].sum())
            low, high = stack.wilson(h, n)
            p = binomial_cdf(h, n, FAMILY_RATE)
            leaves = bool(n >= FAMILY_MIN_PAIRS and h / n < FAMILY_RATE and p < FAMILY_ALPHA)
            rows.append({"track": track, "family": family, "basis": basis, "scored_pairs": n, "true_treatments": h, "clusters": int(sub["cluster"].nunique()), "hit_rate": rate(h, n),
                         "interval_low": round(low, 4), "interval_high": round(high, 4), "p_true_rate_at_least_5_percent": round(p, 4), "leaves_main_list": leaves,
                         "decides": basis == BASIS_ALL})
    return rows


# ---------------------------------------------------------------------------------------------------------------------------------- the bar and the generic metabolites
def cluster_bootstrap_difference(leads: pd.DataFrame, group_a: pd.Series, group_b: pd.Series, draws: int = DRAWS, seed: int = SEED) -> tuple[float, float, float, int]:
    """Hit rate of group a minus group b, with a percentile interval over resamples of whole clusters; draws with an empty group are skipped (their number is returned)."""
    rng = np.random.default_rng(seed)
    clusters = sorted(leads["cluster"].unique())
    index = {c: leads.index[leads["cluster"] == c].to_numpy() for c in clusters}
    hit = leads["hit"].to_numpy(dtype=float)
    a, b = group_a.to_numpy(dtype=bool), group_b.to_numpy(dtype=bool)

    def difference(rows: np.ndarray) -> float:
        na, nb = a[rows].sum(), b[rows].sum()
        return float("nan") if na == 0 or nb == 0 else float(hit[rows][a[rows]].sum() / na - hit[rows][b[rows]].sum() / nb)

    observed = difference(np.arange(len(leads)))
    values = np.empty(draws)
    for d in range(draws):
        picked = rng.integers(0, len(clusters), len(clusters))
        values[d] = difference(np.concatenate([index[clusters[k]] for k in picked]))
    skipped = int(np.isnan(values).sum())
    kept = values[~np.isnan(values)]
    low, high = percentile_interval(kept) if len(kept) else (float("nan"), float("nan"))
    return observed, low, high, skipped


def bar_rows(track: str, leads: pd.DataFrame, labels: stack.TrainingLabels, n_library: int) -> list[dict]:
    positives = sorted(pair for pair, kind in labels.kind.items() if kind == "positive")
    listed = set(zip(leads["gene"], leads["parent"]))
    above = set(zip(leads[leads["above_the_bar"]]["gene"], leads[leads["above_the_bar"]]["parent"]))
    rows: list[dict] = []

    def add(label: str, mask: pd.Series) -> None:
        sub = leads[mask]
        n, h = len(sub), int(sub["hit"].sum())
        low, high = stack.wilson(h, n)
        rows.append({"track": track, "measure": label, "pairs": n, "true_treatments": h, "hit_rate": rate(h, n), "interval_low": round(low, 4), "interval_high": round(high, 4)})

    add("all leads", pd.Series(True, index=leads.index))
    add("leads above the bar", leads["above_the_bar"])
    add("leads below the bar", ~leads["above_the_bar"])
    add("leads above the bar that are generic metabolites (not shown in the lists)", leads["above_the_bar"] & leads["generic"])
    add("leads above the bar that are not generic metabolites (shown)", leads["above_the_bar"] & ~leads["generic"])
    for label, a, b in (("difference in hit rate, above the bar minus below the bar", leads["above_the_bar"], ~leads["above_the_bar"]),
                        ("difference in hit rate, generic minus other leads above the bar", leads["above_the_bar"] & leads["generic"], leads["above_the_bar"] & ~leads["generic"])):
        observed, low, high, skipped = cluster_bootstrap_difference(leads, a, b)
        rows.append({"track": track, "measure": label, "pairs": int(a.sum() + b.sum()), "true_treatments": int(leads["hit"][a | b].sum()), "hit_rate": "" if math.isnan(observed) else round(observed, 4),
                     "interval_low": "" if math.isnan(low) else round(low, 4), "interval_high": "" if math.isnan(high) else round(high, 4), "note": f"cluster bootstrap; {skipped} of {DRAWS} draws had an empty group"})
    rows.append({"track": track, "measure": "true treatments of the track on the labelled genes", "pairs": len(positives), "true_treatments": len(positives), "hit_rate": "", "interval_low": "", "interval_high": ""})
    rows.append({"track": track, "measure": "true treatments listed by any positive rule", "pairs": len(positives), "true_treatments": sum(1 for x in positives if x in listed), "hit_rate": rate(sum(1 for x in positives if x in listed), len(positives)), "interval_low": "", "interval_high": ""})
    rows.append({"track": track, "measure": "true treatments listed by a rule above the bar", "pairs": len(positives), "true_treatments": sum(1 for x in positives if x in above), "hit_rate": rate(sum(1 for x in positives if x in above), len(positives)), "interval_low": "", "interval_high": ""})
    pool = len(labels.genes) * n_library
    rows.append({"track": track, "measure": "chance: share of the pairs of these genes and the whole library that are a known treatment", "pairs": pool, "true_treatments": len(positives),
                 "hit_rate": round(len(positives) / pool, 6), "interval_low": "", "interval_high": ""})
    return rows


# ---------------------------------------------------------------------------------------------------------------------------------- the version 4 ranker on the same pairs
def covered_positives(track: str, model: str, results: Path = BLOCK_D_RESULTS) -> pd.DataFrame:
    frame = pd.read_csv(results / f"{track}__{model}__D" / "result_pairs.csv", dtype={"covered": str})
    frame = frame[(frame["covered"] == "True") & frame["label"].str.startswith("positive")]
    return frame[["truth_id", "gene", "cluster_id", "intervention_id", "pct"]].reset_index(drop=True)


def paired_rows(track: str, results: Path = BLOCK_D_RESULTS, draws: int = DRAWS, seed: int = SEED) -> list[dict]:
    rows = []
    for new, old in VERSION_4_PARTNER:
        a, b = covered_positives(track, new, results), covered_positives(track, old, results)
        both = a.merge(b, on="truth_id", suffixes=("_new", "_old"))
        diff = both["pct_new"].to_numpy(float) - both["pct_old"].to_numpy(float)
        clusters = sorted(both["cluster_id_new"].unique())
        by_cluster = {c: diff[(both["cluster_id_new"] == c).to_numpy()] for c in clusters}
        rng = np.random.default_rng(seed)
        values = np.array([np.concatenate([by_cluster[clusters[k]] for k in rng.integers(0, len(clusters), len(clusters))]).mean() for _ in range(draws)])
        low, high = percentile_interval(values)
        rows.append({"track": track, "version_5_model": new, "version_4_model": old, "pairs_both_cover": len(both), "clusters": len(clusters),
                     "mean_percentile_version_5": round(float(both["pct_new"].mean()), 4), "mean_percentile_version_4": round(float(both["pct_old"].mean()), 4),
                     "mean_difference": round(float(diff.mean()), 4), "interval_low": round(low, 4), "interval_high": round(high, 4),
                     "pairs_version_5_ranks_better": int((diff < 0).sum()), "pairs_tied": int((diff == 0).sum()), "pairs_version_4_ranks_better": int((diff > 0).sum())})
    return rows


# ---------------------------------------------------------------------------------------------------------------------------------- the null that moves whole clusters
def cluster_null(pairs: pd.DataFrame, ranks: ScorerRanks, draws: int = DRAWS, seed: int = SEED) -> dict:
    """The observed mean percentile rank of the covered true treatments, and the null in which the true treatments of each cluster are moved, as a block, to a random permutation of
    the clusters: each pair is scored at a random gene of the cluster that receives its block (a lower mean percentile rank is better).
    `pairs` has the columns gene, cluster_id, intervention_id, pct; a gene that the model lists nothing for ties every item at 0.5."""
    clusters = sorted(pairs["cluster_id"].unique())
    genes_of = {c: sorted(pairs[pairs["cluster_id"] == c]["gene"].unique()) for c in clusters}
    items_of = {c: list(pairs[pairs["cluster_id"] == c]["intervention_id"]) for c in clusters}
    observed = float(np.mean([ranks.pct(g, i) for g, i in zip(pairs["gene"], pairs["intervention_id"])]))
    rng = np.random.default_rng(seed)
    null = np.empty(draws)
    for d in range(draws):
        order = rng.permutation(len(clusters))
        total, count = 0.0, 0
        for k, cluster in enumerate(clusters):
            receiving = genes_of[clusters[order[k]]]
            for item in items_of[cluster]:
                total += ranks.pct(receiving[int(rng.integers(0, len(receiving)))], item)
                count += 1
        null[d] = total / count
    low, high = percentile_interval(null)
    return {"observed": observed, "null_mean": float(null.mean()), "null_low": low, "null_high": high, "p": float((1 + (null <= observed).sum()) / (1 + draws)), "clusters": len(clusters), "pairs": len(pairs)}


def cluster_null_rows(track: str, ranker: stack.Ranker, results: Path = BLOCK_D_RESULTS) -> list[dict]:
    rows = []
    scope = scope_of(track, results)
    for model, popularity in (("P1", False), ("P2", True)):
        summary = json.loads((results / f"{track}__{model}__D" / "result_summary.json").read_text(encoding="utf-8"))
        pairs = covered_positives(track, model, results)
        ranks = ScorerRanks(ranker.scores_for(sorted(set(pairs["gene"])), popularity=popularity), scope)
        recomputed = np.array([ranks.pct(g, i) for g, i in zip(pairs["gene"], pairs["intervention_id"])])
        assert np.allclose(recomputed, pairs["pct"].to_numpy(float), atol=1e-9), f"{track} {model}: the percentile ranks of the scorer are not reproduced"
        result = cluster_null(pairs, ranks)
        rows.append({"track": track, "model": model, "covered_pairs": result["pairs"], "clusters": result["clusters"], "mean_percentile_rank": round(result["observed"], 4),
                     "scorer_gene_shuffle_p": summary["skill"]["gene_shuffle"]["p"], "cluster_null_mean": round(result["null_mean"], 4),
                     "cluster_null_low": round(result["null_low"], 4), "cluster_null_high": round(result["null_high"], 4), "cluster_null_p": round(result["p"], 4)})
    return rows


# ---------------------------------------------------------------------------------------------------------------------------------- the safety AUC with clusters as the unit
def mann_whitney_auc(positive: np.ndarray, contraindicated: np.ndarray) -> float:
    """The share of (contraindicated, true treatment) pairs in which the contraindicated pair has the higher percentile (ranks below), ties counting half."""
    if len(positive) == 0 or len(contraindicated) == 0:
        return float("nan")
    more = (contraindicated[:, None] > positive[None, :]).mean()
    same = (contraindicated[:, None] == positive[None, :]).mean()
    return float(more + 0.5 * same)


def safety_auc_bootstrap(frame: pd.DataFrame, draws: int = DRAWS, seed: int = SEED) -> dict:
    """`frame` has the columns cluster, kind (`positive` or `contraindicated`) and pct. The interval resamples whole clusters."""
    clusters = sorted(frame["cluster"].unique())
    parts = {c: (frame[(frame["cluster"] == c) & (frame["kind"] == "positive")]["pct"].to_numpy(float),
                 frame[(frame["cluster"] == c) & (frame["kind"] == "contraindicated")]["pct"].to_numpy(float)) for c in clusters}
    observed = mann_whitney_auc(frame[frame["kind"] == "positive"]["pct"].to_numpy(float), frame[frame["kind"] == "contraindicated"]["pct"].to_numpy(float))
    rng = np.random.default_rng(seed)
    values = []
    for _ in range(draws):
        picked = [clusters[k] for k in rng.integers(0, len(clusters), len(clusters))]
        auc = mann_whitney_auc(np.concatenate([parts[c][0] for c in picked]), np.concatenate([parts[c][1] for c in picked]))
        if not math.isnan(auc):
            values.append(auc)
    low, high = percentile_interval(np.array(values)) if values else (float("nan"), float("nan"))
    return {"auc": observed, "low": low, "high": high, "positives": int((frame["kind"] == "positive").sum()), "contraindicated": int((frame["kind"] == "contraindicated").sum()), "clusters": len(clusters)}


def safety_rows(track: str, ranker: stack.Ranker, results: Path = BLOCK_D_RESULTS) -> list[dict]:
    """K1 on the development and block B labels, each gene scored with its own cluster left out (as the ranker does)."""
    truth = pd.concat([pd.read_csv(p, dtype=str).fillna("") for p in stack.TRAINING_TRUTH], ignore_index=True)
    truth = truth[truth["therapeutic_id"].isin(ranker.library.parent) & truth["gene"].isin(ranker.labels.genes)]
    truth = truth[truth["label"].str.startswith("positive") | (truth["label"] == "contraindicated")]
    ranks = ScorerRanks(ranker.scores_for(sorted(set(truth["gene"])), popularity=False), scope_of(track, results))
    rows = [{"cluster": ranker.labels.cluster_of[g], "kind": "positive" if label.startswith("positive") else "contraindicated", "pct": ranks.pct(g, tid)}
            for g, tid, label in zip(truth["gene"], truth["therapeutic_id"], truth["label"])]
    result = safety_auc_bootstrap(pd.DataFrame(rows))
    return [{"track": track, "model": "K1 (no popularity term)", "labels": "development and block B (cluster left out)", "true_treatments": result["positives"], "contraindicated_pairs": result["contraindicated"],
             "clusters": result["clusters"], "safety_auc": round(result["auc"], 4), "interval_low": round(result["low"], 4), "interval_high": round(result["high"], 4)}]


# ---------------------------------------------------------------------------------------------------------------------------------- the numbers that the public page quotes
def findings(frames: dict[str, pd.DataFrame], results: Path = BLOCK_D_RESULTS) -> dict:
    """The numbers that the explorer page quotes in plain English, read from the tables above and from the scorer's summaries; nothing is computed a second time."""
    bar = frames["bar"].set_index(["track", "measure"])
    null, family, paired, safety = frames["null"], frames["family"], frames["paired"], frames["safety"]
    tracks = {}
    for track in TRACKS:
        summary = json.loads((results / f"{track}__P1__D" / "result_summary.json").read_text(encoding="utf-8"))
        cell = lambda measure, column: bar.loc[(track, measure), column]  # noqa: E731
        shown, generic = "leads above the bar that are not generic metabolites (shown)", "leads above the bar that are generic metabolites (not shown in the lists)"
        cluster_p = null[(null["track"] == track) & (null["model"] == "P1")].iloc[0]["cluster_null_p"]
        tracks[track] = {
            "known": int(cell("true treatments of the track on the labelled genes", "pairs")),
            "listed": int(cell("true treatments listed by any positive rule", "true_treatments")),
            "listed_above_bar": int(cell("true treatments listed by a rule above the bar", "true_treatments")),
            "leads": int(cell("all leads", "pairs")), "lead_hits": int(cell("all leads", "true_treatments")),
            "chance": float(cell("chance: share of the pairs of these genes and the whole library that are a known treatment", "hit_rate")),
            "above_leads": int(cell("leads above the bar", "pairs")), "above_hits": int(cell("leads above the bar", "true_treatments")),
            "shown_leads": int(cell(shown, "pairs")), "shown_hits": int(cell(shown, "true_treatments")),
            "generic_leads": int(cell(generic, "pairs")), "generic_hits": int(cell(generic, "true_treatments")),
            "covered": int(summary["coverage"]["positives_covered"]), "clusters": int(summary["skill"]["n_clusters"]),
            "mean_position": round(float(summary["skill"]["mpr"]), 4), "mean_position_low": round(float(summary["skill"]["mpr_ci"][0]), 4),
            "mean_position_high": round(float(summary["skill"]["mpr_ci"][1]), 4),
            "p_shuffle": float(summary["skill"]["gene_shuffle"]["p"]), "p_cluster": float(cluster_p),
        }
    decisive = family[family["decides"].astype(bool)]
    comparisons = [{"track": r["track"], "with_popularity_term": r["version_5_model"] == "P2", "difference": float(r["mean_difference"]), "low": float(r["interval_low"]), "high": float(r["interval_high"])}
                   for r in paired.to_dict("records")]
    return {
        "block": "D",
        "tracks": tracks,
        "families": {"judged": int(len(decisive)), "leaving": int(decisive["leaves_main_list"].astype(bool).sum()), "min_pairs": FAMILY_MIN_PAIRS,
                     "largest_pairs": int(decisive["scored_pairs"].max())},
        "version_4": comparisons,
        "safety": {r["track"]: {"auc": float(r["safety_auc"]), "low": float(r["interval_low"]), "high": float(r["interval_high"]),
                                "true_treatments": int(r["true_treatments"]), "contraindicated": int(r["contraindicated_pairs"])} for r in safety.to_dict("records")},
    }


# ---------------------------------------------------------------------------------------------------------------------------------- the report
def pct_text(value) -> str:
    return "no pairs" if value == "" else f"{100 * float(value):.1f} percent"


def treatments(n: int) -> str:
    return f"{n} true treatment" + ("" if n == 1 else "s")


def report_text(t: dict[str, pd.DataFrame]) -> str:
    out: list[str] = ["# Block D: the family check and the registered side analyses", ""]
    add = out.append
    add("This file is written by `benchmark/side_analyses_v5.py` from the tables of `benchmark/results/side_analyses/`; no number in it is typed by hand.")
    add("It describes what block D shows and changes no model, no score and no list.")
    add("Block D is small, so every interval is wide, and a rate near zero cannot be told from a rate of a few percent.")
    add("This work is for non-commercial research use only.")
    add("")
    add("## The family check of section 4.6")
    add("")
    add("A rule family leaves the main list only if it has at least 30 scored pairs on block D, a hit rate below 5 percent, and a one-sided exact test of a true rate of 5 percent or more gives p below 0.05.")
    family = t["family"]
    decisive = family[family["decides"]]
    for track in TRACKS:
        for row in decisive[decisive["track"] == track].to_dict("records"):
            counts = "no pair on the labelled genes" if row["scored_pairs"] == 0 else f"{row['scored_pairs']} pairs, {treatments(int(row['true_treatments']))} ({pct_text(row['hit_rate'])}), p {row['p_true_rate_at_least_5_percent']}"
            add(f"- {track} track, family {row['family']}: {counts}; {'leaves the main list' if row['leaves_main_list'] else 'stays in the main list'}.")
    add("")
    left = decisive[decisive["leaves_main_list"]]
    add("No family leaves the main list." if left.empty else f"{len(left)} families leave the main list: " + "; ".join(f"{r['track']} {r['family']}" for r in left.to_dict("records")) + ".")
    add("A family stays also when it simply has too few pairs to be judged, so staying is not evidence that the family works.")
    add("")
    add("## What the rules found on block D")
    add("")
    bar = t["bar"]
    for track in TRACKS:
        sub = bar[bar["track"] == track].set_index("measure")
        total = int(sub.loc["true treatments of the track on the labelled genes", "pairs"])
        listed = int(sub.loc["true treatments listed by any positive rule", "true_treatments"])
        above = int(sub.loc["true treatments listed by a rule above the bar", "true_treatments"])
        a, b = sub.loc["leads above the bar"], sub.loc["leads below the bar"]
        every = sub.loc["all leads"]
        chance = float(sub.loc["chance: share of the pairs of these genes and the whole library that are a known treatment", "hit_rate"])
        add(f"- {track} track: of {total} known treatments of the labelled genes of block D, the rules listed {listed} and a rule above the bar listed {above}.")
        add(f"  All {int(every['pairs'])} leads: {int(every['true_treatments'])} were a known treatment ({pct_text(every['hit_rate'])}); a random pick from the library would be one in {100 * chance:.2f} percent of cases, "
            f"so a listed lead was a known treatment {float(every['hit_rate']) / chance:.0f} times as often as a random pick.")
        add(f"  Leads above the bar: {int(a['true_treatments'])} of {int(a['pairs'])} were a known treatment ({pct_text(a['hit_rate'])}, 95 percent interval {pct_text(a['interval_low'])} to {pct_text(a['interval_high'])}).")
        add(f"  Leads below the bar: {int(b['true_treatments'])} of {int(b['pairs'])} ({pct_text(b['hit_rate'])}, 95 percent interval {pct_text(b['interval_low'])} to {pct_text(b['interval_high'])}).")
        g, o = sub.loc["leads above the bar that are generic metabolites (not shown in the lists)"], sub.loc["leads above the bar that are not generic metabolites (shown)"]
        add(f"  Of the leads above the bar, the generic metabolites that the lists leave out: {int(g['true_treatments'])} of {int(g['pairs'])}; the others, which the lists show: {int(o['true_treatments'])} of {int(o['pairs'])}.")
    add("The rules were built to list a few likely leads for each gene, and on unseen metabolic diseases they listed few, so most known treatments were not found by any rule.")
    add("Most leads are not in the database of known treatments, which is not the same as not working: the database lists what was reported, not everything that might help.")
    add("")
    add("## Version 5 against version 4 on the pairs that both cover")
    add("")
    add("The mean percentile rank is the place of a true treatment in the whole library (0 is the top, 0.5 is chance), so a negative difference favours version 5.")
    add("P1 is the registered model of version 5 and P2 is the same with a popularity tie-break; V4_genespec and V4_devonly are the version 4 ranker without and with its popularity term.")
    for row in t["paired"].to_dict("records"):
        add(f"- {row['track']} track, {row['version_5_model']} against {row['version_4_model']}: {row['pairs_both_cover']} pairs in {row['clusters']} clusters, mean percentile {row['mean_percentile_version_5']} "
            f"against {row['mean_percentile_version_4']}, difference {row['mean_difference']:+.4f} (95 percent interval {row['interval_low']:+.4f} to {row['interval_high']:+.4f}).")
    add("")
    add("## The null that moves whole clusters")
    add("")
    add("The scorer's gene shuffle treats the pairs of one cluster as independent, which makes its p value look smaller than the evidence allows.")
    add("This null moves the true treatments of a whole cluster to the genes of another cluster, so a cluster counts once.")
    for row in t["null"].to_dict("records"):
        add(f"- {row['track']} track, {row['model']}: mean percentile {row['mean_percentile_rank']} over {row['covered_pairs']} pairs in {row['clusters']} clusters; the scorer's gene shuffle gave p {row['scorer_gene_shuffle_p']:.4g}, "
            f"the cluster null gives p {row['cluster_null_p']} (null mean {row['cluster_null_mean']}, 95 percent range {row['cluster_null_low']} to {row['cluster_null_high']}).")
    add("")
    add("## The safety ordering, with clusters as the unit")
    add("")
    add("Block D has no contraindicated pair, so the safety check cannot be made there; it is made on the development and block B labels, with each gene scored with its own cluster left out.")
    for row in t["safety"].to_dict("records"):
        add(f"- {row['track']} track: {row['safety_auc']} (95 percent interval {row['interval_low']} to {row['interval_high']}) from {row['true_treatments']} true treatments and {row['contraindicated_pairs']} contraindicated pairs in {row['clusters']} clusters; 0.5 is chance.")
    add("")
    return "\n".join(out)


# ---------------------------------------------------------------------------------------------------------------------------------- run
def run(out_dir: Path = OUT_DIR, report: Path = REPORT) -> dict[str, pd.DataFrame]:
    if not MARKER.exists():
        raise SystemExit("the one-shot run has not happened: the side analyses are made after block D was scored")
    tables = {key: [] for key in ("family", "bar", "paired", "null", "safety")}
    for track in TRACKS:
        leads, labels, ranker = block_leads(track)
        families = sorted({ranker.table.family(r) for r in ranker.table.positive_rules(track)})
        tables["family"] += family_rows(track, leads, families)
        n_library = int(json.loads((BLOCK_D_RESULTS / f"{track}__P1__D" / "result_summary.json").read_text(encoding="utf-8"))["n_library"])
        tables["bar"] += bar_rows(track, leads, labels, n_library)
        tables["paired"] += paired_rows(track)
        tables["null"] += cluster_null_rows(track, ranker)
        tables["safety"] += safety_rows(track, ranker)
    frames = {key: pd.DataFrame(rows) for key, rows in tables.items()}
    names = {"family": "family_check_v5.csv", "bar": "bar_test_v5.csv", "paired": "paired_vs_v4_v5.csv", "null": "cluster_null_v5.csv", "safety": "safety_auc_v5.csv"}
    for key, name in names.items():
        write_csv(out_dir / name, frames[key])
    write_json(out_dir / FINDINGS_FILE.name, findings(frames))
    write_text(report, report_text(frames) + "\n")
    return frames


def main() -> None:
    frames = run()
    for key, frame in frames.items():
        print(f"{key}: {len(frame)} rows")
    print(f"wrote {REPORT.name}")


if __name__ == "__main__":
    main()
