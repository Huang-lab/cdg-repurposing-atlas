#!/usr/bin/env python3
"""The registered comparison of the default ranker K1 with its three rivals K0, K1b and K2 (protocol section 4.5), for the drug and the nutrient track.

Design (development and block B labels only; block C and block D are never opened):
- nested cross-validation over disorder clusters: 8 outer folds, 5 seeds (20261130 to 20261134); a cluster is never split between a training and a test fold;
- in each outer fold the records of K1 and K1b are counted on the training clusters only, and K0 and K2 are fitted on them, with the penalty chosen by an inner cluster
  cross-validation inside the training clusters (`rivals_v5.fit_with_inner_cv`);
- the metric is the cluster-balanced mean reciprocal rank of the gene-specific order: for every true-treatment pair (gene, parent) of a test fold, the reciprocal rank of its
  item among the canonical library items of its gene (the rank of the frozen scorer: unlisted items tie below every listed one, ties take the mid-rank), averaged inside a
  cluster and then over clusters; each cluster is scored once per seed, in the fold where it is a test cluster;
- the cross-validated safety AUC pools the contraindicated and true-treatment pairs of the test folds of a seed: the share of (contraindicated, true treatment) pairs in which the
  contraindicated pair ranks below the true treatment, ties counting half (`stack_v4.mann_whitney_auc`, the statistic behind the Mann-Whitney test of the frozen scorer).

usage (repository root):
    repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/stack_v5/compare_rivals_v5.py [--quick] [--tracks drug nutrient] [--workers N] [--out DIR] [--cache]
The full run writes `repurposing_v5/benchmark/results/rivals/rivals_v5.csv` and `RIVALS_V5.md`; `--quick` (2 seeds, 4 folds, a smaller inner grid) writes into the work folder.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import json
import multiprocessing
import os
import sys
import time
from collections import Counter
from pathlib import Path

if __name__ == "__main__":      # one thread per process: the matrices are small, and several worker processes share the machine
    for _name in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_name, "1")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared"))
sys.path.insert(0, str(HERE))
import rivals_v5 as R  # noqa: E402
import stack_v5 as S5  # noqa: E402
from io_v5 import sha256_file, write_csv, write_text  # noqa: E402
from paths_v5 import work_dir  # noqa: E402

RESULTS = REPO / "repurposing_v5" / "benchmark" / "results" / "rivals"
BOOTSTRAP_DRAWS = 2000
BOOTSTRAP_SEED = 20261130
TRACKS = ("drug", "nutrient")
TRACK_NAME = {"drug": "drug track", "nutrient": "nutrient track"}
DESCRIPTION = {
    "K1": "the default ranker (the best record among the rules that fire), no fitted weight",
    "K1b": "K1 with the noisy-OR of the best record of each family of rules (1 minus the product of 1 minus each family's best record) instead of the single best record, no fitted weight",
    "K0": "the version 4 encoding with one fitted weight pair per engine",
    "K2": "the sign-constrained pairwise fit of version 4 with two weights per rule",
}


def decision_rule(n_seeds: int = len(R.SEEDS)) -> tuple[str, ...]:
    """The registered decision rule in words, as `decide` codes it."""
    return (
        "K1 stays unless a rival wins.",
        "A rival wins when its cluster-balanced mean reciprocal rank is above that of K1 by more than one standard error of the paired difference "
        f"(cluster bootstrap, {BOOTSTRAP_DRAWS:,} resamples, seed {BOOTSTRAP_SEED}, paired over clusters, averaged over the {n_seeds} seeds).",
        f"A rival must also keep a cross-validated safety AUC of at least {R.SAFETY_FLOOR} (the mean over the {n_seeds} seeds) to be eligible.",
        "Among the rivals that win and are eligible, the one with the fewest fitted weights is taken (a tie goes to the larger gain, then to the name).",
    )


# ---------------------------------------------------------------- the decision rule and the bootstrap

def decide(rivals: dict[str, dict], floor: float = R.SAFETY_FLOOR) -> dict:
    """The registered decision rule, per track.

    `rivals[name]` holds `diff` (the rival minus K1 in cluster-balanced MRR, averaged over the seeds), `se` (the standard error of that paired difference), `safety_auc`
    and `weights` (the number of fitted weights). K1 stays unless a rival wins by more than one standard error (`diff > se`) and keeps a safety AUC of at least `floor`;
    among the rivals that do, the one with the fewest fitted weights is taken (a tie goes to the larger `diff`, then to the name). A missing number never wins.

    Returns the selected model ("K1" when no rival qualifies), a short verdict, the details as separate sentences, and the flags of each rival."""
    wins = {name: bool(r["diff"] > r["se"]) for name, r in rivals.items()}
    safe = {name: bool(r["safety_auc"] >= floor) for name, r in rivals.items()}
    eligible = {name: wins[name] and safe[name] for name in rivals}
    candidates = sorted(name for name in rivals if eligible[name])
    details = []
    for name in sorted(rivals):
        if not wins[name]:
            details.append(f"{name} does not win by more than one standard error")
        elif not safe[name]:
            details.append(f"{name} wins by more than one standard error but its safety AUC is below {floor}")
    if not candidates:
        selected, verdict = "K1", "K1 stays"
    else:
        selected = min(candidates, key=lambda n: (rivals[n]["weights"], -rivals[n]["diff"], n))
        verdict = f"{selected} is taken"
        details.append(f"{selected} wins by more than one standard error, keeps a safety AUC of {floor} or more, and has the fewest fitted weights ({rivals[selected]['weights']}) of the {len(candidates)} rival(s) that qualify")
    return {"selected": selected, "verdict": verdict, "details": details, "reason": verdict + (": " + "; ".join(details) if details else ""), "wins": wins, "safe": safe, "eligible": eligible}


def paired_bootstrap(diff_by_cluster, draws: int = BOOTSTRAP_DRAWS, seed: int = BOOTSTRAP_SEED) -> dict:
    """The mean of a paired difference over clusters, with its bootstrap standard error (the standard deviation of the resampled means) and 95 percent percentile interval.

    The same seed gives the same resampled clusters for every call with the same number of clusters, so all rivals are compared on the same resamples."""
    d = np.asarray(diff_by_cluster, dtype=float)
    n = len(d)
    if n == 0:
        return {"mean": float("nan"), "se": float("nan"), "ci_low": float("nan"), "ci_high": float("nan")}
    idx = np.random.default_rng(seed).integers(0, n, size=(draws, n))
    means = d[idx].mean(axis=1)
    low, high = np.percentile(means, [2.5, 97.5])
    return {"mean": float(d.mean()), "se": float(means.std(ddof=1)), "ci_low": float(low), "ci_high": float(high)}


# ---------------------------------------------------------------- running the folds

def fingerprint() -> dict[str, str]:
    """The sha256 of every file whose content decides the numbers: the code, the rule table, the labels, the libraries and the engine outputs."""
    table = S5.RuleTable()
    names = [HERE / "rivals_v5.py", HERE / "compare_rivals_v5.py", HERE / "stack_v5.py", S5.RULE_TABLE, *S5.TRAINING_TRUTH, *S5.LIBRARY.values(), R.EQUIVALENCE, S5.UNIVERSE_FILE]
    for track in TRACKS:
        for source in sorted({r["source"] for r in table.track_rules(track)}):
            for name in ("layer_scores_long.csv.gz", "scores_long.csv.gz", "components_long.csv.gz"):
                if (S5.V5 / "methods" / source / name).exists():
                    names.append(S5.V5 / "methods" / source / name)
    return {str(Path(p).resolve().relative_to(REPO)): sha256_file(p) for p in sorted(set(names), key=str)}


def _run_task(task: tuple) -> dict:
    """One outer fold of one seed of one track (also the unit that the cache stores)."""
    track, seed, fold, settings, cache_dir, prints = task
    path = None
    if cache_dir is not None:
        key = hashlib.sha256(json.dumps([track, seed, fold, repr(settings), prints], sort_keys=True).encode()).hexdigest()
        path = Path(cache_dir) / f"{key}.json"
        if path.exists():
            return json.loads(path.read_text(encoding="utf-8"))
    result = R.run_fold(R.cached_track(track), seed, fold, settings)
    result["track"] = track
    if path is not None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(result), encoding="utf-8")
    return result


def run_folds(tracks, settings: R.Settings, workers: int = 1, cache: bool = False, log=print) -> dict[tuple, dict]:
    """Every (track, seed, fold) of the design, in worker processes when `workers` is more than 1; the result does not depend on the number of workers."""
    cache_dir = work_dir() / "rivals_cache" if cache else None
    prints = fingerprint() if cache else None
    tasks = [(track, seed, fold, settings, cache_dir, prints) for track in tracks for seed in settings.seeds for fold in range(settings.n_folds)]
    results: dict[tuple, dict] = {}
    started = time.perf_counter()
    if workers <= 1:
        for i, task in enumerate(tasks, 1):
            results[task[:3]] = _run_task(task)
            log(f"  fold {i}/{len(tasks)} done ({time.perf_counter() - started:.0f} s)")
    else:
        with cf.ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn")) as pool:
            futures = {pool.submit(_run_task, task): task[:3] for task in tasks}
            for i, future in enumerate(cf.as_completed(futures), 1):
                results[futures[future]] = future.result()
                log(f"  fold {i}/{len(tasks)} done ({time.perf_counter() - started:.0f} s)")
    return results


# ---------------------------------------------------------------- from folds to the comparison

def summarise_track(track: str, results: dict[tuple, dict], settings: R.Settings) -> dict:
    """The per-seed and seed-averaged metrics, the paired differences with their bootstrap standard errors, and the decision, for one track."""
    per_seed: dict[int, dict] = {}
    fits = {model: [] for model in R.FITTED}
    for seed in settings.seeds:
        folds = [results[(track, seed, f)] for f in range(settings.n_folds)]
        per_seed[seed] = {m: R.cv_metrics([r for f in folds for r in f["rows"][m]["pos"]], [r for f in folds for r in f["rows"][m]["con"]]) for m in R.MODELS}
        per_seed[seed]["n_assigned"] = sum(f["n_test_clusters"] for f in folds)
        for f in folds:
            for model in R.FITTED:
                fits[model].append(f["fits"][model])
    seeds = list(settings.seeds)
    clusters = sorted(per_seed[seeds[0]]["K1"]["clusters"])
    for s in seeds:
        for m in R.MODELS:
            assert sorted(per_seed[s][m]["clusters"]) == clusters, "every model scores the same clusters in every seed"
    matrix = {m: np.array([[per_seed[s][m]["clusters"][c] for c in clusters] for s in seeds]) for m in R.MODELS}      # (seeds, clusters)
    models = {}
    for m in R.MODELS:
        entry = {"mrr_by_seed": [float(x) for x in matrix[m].mean(axis=1)], "auc_by_seed": [per_seed[s][m]["safety_auc"] for s in seeds],
                 "mrr": float(matrix[m].mean()), "safety_auc": float(np.mean([per_seed[s][m]["safety_auc"] for s in seeds])),
                 "safety_auc_min": float(np.min([per_seed[s][m]["safety_auc"] for s in seeds])),
                 "weights": 0 if m in ("K1", "K1b") else fits[m][0]["n_weights"], "nonzero_mean": float(np.mean([f["nonzero"] for f in fits[m]])) if m in fits else None,
                 "chosen": Counter((f["C"], f["lambda"]) for f in fits[m]).most_common(1)[0] if m in fits else None, "n_fits": len(fits[m]) if m in fits else 0}
        if m != "K1":
            diff = matrix[m] - matrix["K1"]
            entry["seed_diff"] = [paired_bootstrap(diff[i]) for i in range(len(seeds))]
            entry["boot"] = paired_bootstrap(diff.mean(axis=0))
        models[m] = entry
    decision = decide({m: {"diff": models[m]["boot"]["mean"], "se": models[m]["boot"]["se"], "safety_auc": models[m]["safety_auc"], "weights": models[m]["weights"]} for m in R.RIVALS})
    return {"track": track, "seeds": seeds, "n_clusters": len(clusters), "n_assigned": per_seed[seeds[0]]["n_assigned"], "n_pos": per_seed[seeds[0]]["K1"]["n_pos"],
            "n_con": per_seed[seeds[0]]["K1"]["n_con"], "models": models, "decision": decision}


def _r(x, digits: int = 6):
    return "" if x is None else round(float(x), digits)


def result_rows(summary: dict, settings: R.Settings) -> list[dict]:
    """The rows of `rivals_v5.csv` for one track: one row per model and seed, and one row per model for the mean over the seeds (seed `mean`)."""
    rows = []
    decision = summary["decision"]
    for m in R.MODELS:
        e = summary["models"][m]
        for i, seed in enumerate(summary["seeds"] + ["mean"]):
            avg = seed == "mean"
            boot = None if m == "K1" else (e["boot"] if avg else e["seed_diff"][i])
            wins = None if m == "K1" else (decision["wins"][m] if avg else bool(boot["mean"] > boot["se"]))
            auc = e["safety_auc"] if avg else e["auc_by_seed"][i]
            rows.append({
                "design": settings.label, "track": summary["track"], "model": m, "seed": seed, "n_clusters": summary["n_clusters"], "n_positive_pairs": summary["n_pos"],
                "n_contraindicated_pairs": summary["n_con"], "mrr_cluster_balanced": _r(e["mrr"] if avg else e["mrr_by_seed"][i]), "safety_auc": _r(auc),
                "safety_auc_at_least_0.65": bool(auc >= R.SAFETY_FLOOR), "fitted_weights": e["weights"], "nonzero_weights_mean": _r(e["nonzero_mean"], 2) if avg else "",
                "diff_vs_k1": "" if boot is None else _r(boot["mean"]), "se_diff_vs_k1": "" if boot is None else _r(boot["se"]),
                "diff_ci_low": "" if boot is None else _r(boot["ci_low"]), "diff_ci_high": "" if boot is None else _r(boot["ci_high"]),
                "wins_by_more_than_1_se": "" if wins is None else wins,
                "eligible": "" if (m == "K1" or not avg) else decision["eligible"][m],
                "taken": (decision["selected"] == m) if avg else "", "decision": decision["reason"] if (avg and m == "K1") else "",
            })
    return rows


# ---------------------------------------------------------------- the report

def fmt(x: float, digits: int = 4) -> str:
    return f"{x:.{digits}f}"


def render_markdown(summaries: dict[str, dict], settings: R.Settings, runtime_seconds: float, workers: int, prints: dict[str, str]) -> str:
    """RIVALS_V5.md: one sentence per line, in plain language."""
    reduced = settings.label != "full"
    L: list[str] = []
    add = L.append
    add("# The default ranker K1 against its three rivals" + (f" ({settings.label} design, not the registered result)" if reduced else ""))
    add("")
    add("This work is for non-commercial research use only.")
    add("Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.")
    add("")
    add("## In short")
    add("")
    for track in TRACKS:
        if track in summaries:
            d = summaries[track]["decision"]
            add(f"- On the {TRACK_NAME[track]}, {d['verdict']}.")
            for m in R.RIVALS:
                if d["wins"][m] and not d["safe"][m]:
                    add(f"- On the {TRACK_NAME[track]}, {m} beats K1 by more than one standard error, but its safety AUC ({fmt(summaries[track]['models'][m]['safety_auc'], 3)}) is below {R.SAFETY_FLOOR}, so it is not eligible.")
    add("")
    if reduced:
        add(f"This file comes from the {settings.label} design ({len(settings.seeds)} seeds, {settings.n_folds} outer folds, {settings.inner_folds} inner folds, {len(settings.c_grid) * len(settings.lambda_grid)} penalty settings) that the tests use, and it is not the registered comparison.")
        add("")
    add("## What was compared")
    add("")
    add("Protocol section 4.5 says that the default ranker K1 stays unless a rival beats it on the development and block B labels.")
    add("")
    for m in R.MODELS:
        add(f"- {m} is {DESCRIPTION[m]}.")
    add("")
    add("An engine is one of the programs that propose leads: the metabolic, target and chaperone, and suppressor engines, and the stored flux and cofactor evidence of version 3.")
    counts = " and ".join(f"{summaries[t]['models']['K2']['weights'] // 2} rules for the {TRACK_NAME[t]}" for t in TRACKS if t in summaries)
    add(f"A rule is one layer of an engine or one kind of cofactor evidence, and the rule table of version 5 lists {counts}.")
    add("K0 and K2 have fitted weights, so each outer fold fits them on its training clusters only, with the penalty chosen by a second cross-validation inside those clusters.")
    add("K1 and K1b have no fitted weight, but their records (how often each rule pointed at a true treatment) are counted on the training clusters of the fold only.")
    add("")
    add("## How it was compared")
    add("")
    add("The labels are the development and block B files, and nothing else is read: block C, block D and the curated CDG set play no part.")
    add("The clusters are the disorder clusters of the labels, and a cluster is never split between training and test.")
    add(f"The cross-validation has {settings.n_folds} outer folds and {len(settings.seeds)} random seeds ({', '.join(str(s) for s in settings.seeds)}).")
    add("The score is the cluster-balanced mean reciprocal rank.")
    add("For every true treatment of a gene we take 1 divided by the position of that item in the gene's ordered list of all library items.")
    add("Items that a model does not list tie below every listed item and share the middle position, exactly as the frozen scorer counts.")
    add("The reciprocal ranks are averaged inside a cluster and then over clusters, so every cluster counts once.")
    add("A value of 1 would mean that every true treatment is first, and 0.01 would mean that it is typically around position 100.")
    add("The safety AUC is the share of (contraindicated, true treatment) pairs in which the contraindicated pair ranks below the true treatment, with ties counting half.")
    add("It pools the test folds of a seed, and 0.5 is chance.")
    add(f"The standard error of a difference comes from a cluster bootstrap with {BOOTSTRAP_DRAWS:,} resamples and seed {BOOTSTRAP_SEED}, paired over clusters, on the per-cluster scores averaged over the seeds.")
    add("")
    add("The decision rule, as coded in `decide`:")
    add("")
    for line in decision_rule(len(settings.seeds)):
        add(f"- {line}")
    for track in TRACKS:
        if track not in summaries:
            continue
        s = summaries[track]
        add("")
        add(f"## Results for the {TRACK_NAME[track]}")
        add("")
        add(f"There are {s['n_pos']} true-treatment pairs in {s['n_clusters']} clusters that have one, and {s['n_con']} contraindicated pairs; {s['n_assigned']} clusters were spread over the folds.")
        add("")
        add("| Model | Fitted weights | Cluster-balanced MRR | Difference from K1 | Standard error | 95% interval of the difference | Safety AUC | Wins by more than 1 SE | Eligible | Taken |")
        add("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        d = s["decision"]
        for m in R.MODELS:
            e = s["models"][m]
            if m == "K1":
                add(f"| K1 | 0 | {fmt(e['mrr'])} | reference | reference | reference | {fmt(e['safety_auc'], 3)} | - | - | {'yes' if d['selected'] == 'K1' else 'no'} |")
            else:
                b = e["boot"]
                add(f"| {m} | {e['weights']} | {fmt(e['mrr'])} | {b['mean']:+.4f} | {fmt(b['se'])} | {b['ci_low']:+.4f} to {b['ci_high']:+.4f} | {fmt(e['safety_auc'], 3)} | "
                    f"{'yes' if d['wins'][m] else 'no'} | {'yes' if d['eligible'][m] else 'no'} | {'yes' if d['selected'] == m else 'no'} |")
        add("")
        add("Cluster-balanced MRR of each seed:")
        add("")
        add("| Seed | " + " | ".join(R.MODELS) + " |")
        add("| --- | " + " | ".join("---" for _ in R.MODELS) + " |")
        for i, seed in enumerate(s["seeds"]):
            add(f"| {seed} | " + " | ".join(fmt(s["models"][m]["mrr_by_seed"][i]) for m in R.MODELS) + " |")
        add("")
        add(f"Decision for the {TRACK_NAME[track]}: {d['verdict']}.")
        for detail in d["details"]:
            add(f"{detail[0].upper() + detail[1:]}.")
        add(f"The safety AUC of K1 itself is {fmt(s['models']['K1']['safety_auc'], 3)} (lowest seed {fmt(s['models']['K1']['safety_auc_min'], 3)}); K1 is the default and is not held to the floor.")
        if s["models"]["K1"]["safety_auc"] < R.SAFETY_FLOOR:
            add(f"On this measure K1 itself is below {R.SAFETY_FLOOR}, so the floor is stricter than the default.")
        for m in R.RIVALS:
            e = s["models"][m]
            if e["safety_auc_min"] < R.SAFETY_FLOOR <= e["safety_auc"]:
                add(f"The safety AUC of {m} is below 0.65 in its lowest seed ({fmt(e['safety_auc_min'], 3)}) and reaches 0.65 on the mean over the seeds, which is the number that the rule uses.")
        for m in R.FITTED:
            e = s["models"][m]
            (C, lam), count = e["chosen"]
            add(f"{m} has {e['weights']} fitted weights; in the outer fits {e['nonzero_mean']:.1f} of them were not zero on average, and the penalty most often chosen was C = {C:g} with safety weight {lam:g} ({count} of {e['n_fits']} fits).")
    add("")
    add("## Fitted weights of each rival")
    add("")
    add("K1b has no fitted weight, because its records are counts and not fitted numbers.")
    add("The numbers below are nominal: a weight that the sign constraint or the penalty holds at zero still counts, and the average number of weights that were not zero is given with the results of each track.")
    for track in TRACKS:
        if track in summaries:
            m = summaries[track]["models"]
            add(f"On the {TRACK_NAME[track]}, K0 has {m['K0']['weights']} fitted weights (one pair for each of {m['K0']['weights'] // 2} engines) and K2 has {m['K2']['weights']} (one pair for each of {m['K2']['weights'] // 2} rules).")
    add("")
    add("## Choices where the protocol is silent")
    add("")
    for line in (
        "K0 uses the engines of the rule table as its engines: the three version 5 engines and the mapped flux accumulation engine on the drug track, and the cofactor evidence and the mapped flux bypass engine on the nutrient track.",
        "K0 reads their official score files, and it leaves out the popularity prior, the contraindication prior and the signed-adjacency feature of version 4, because those are not engines and K1 has none of them.",
        "The strength term of K2 is the order of the item inside the rule for the gene, the same number that K1 adds as its order term (1 for the strongest, falling evenly to 0).",
        "In K1b the order term is that of the rule with the highest record, and a tie of records goes to the larger order.",
        "The penalty grid of K0 and K2 is the grid of version 4 (C of 0.1, 0.3, 1, 3 and 10, safety weight of 1 and 3, the weight of the contraindicated-below-unlabelled term being half of it), and the inner cross-validation has " + str(settings.inner_folds) + " folds.",
        "C is the inverse strength of the penalty on the weights, so a larger C is a weaker penalty, and the safety weight says how much the fit cares that contraindicated pairs rank below true treatments.",
        "The inner choice is the highest cluster-balanced MRR among the settings whose inner safety AUC reaches 0.65 (all settings when none does), and a tie goes to the stronger penalty.",
        "Ranks are counted among the canonical library items of the frozen scorer (4,355 for drugs and 1,045 for nutrients), and a pair that names several forms of one drug takes the mean over them.",
        "The folds are spread over every cluster that has a labelled gene, including clusters that have no true treatment, because their pairs also feed the records.",
        "The safety AUC of a rival is the mean over the 5 seeds, and the lowest seed is reported next to it.",
        "The standard error is the standard deviation of the bootstrap means, and a rival wins when its difference is larger than that number.",
    ):
        add(line)
    add("")
    add("## What this does and does not show")
    add("")
    add("The comparison only chooses the ranker that goes to the registered test on block D, and it is not a test on unseen diseases.")
    add("The engines and rules were written while the development labels were in view, so the cross-validated scores here are probably higher than they would be on a new disease, for all four models alike.")
    add("A small difference between two models is within what the 5 seeds and the cluster bootstrap can resolve, and the decision rule asks for more than one standard error for that reason.")
    add("")
    add("## Run")
    add("")
    add(f"The run took {runtime_seconds / 60:.1f} minutes of wall-clock time in {workers} worker process(es); this is the only line of the file that changes from run to run.")
    add("To repeat it, run `repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/stack_v5/compare_rivals_v5.py` from the repository root.")
    add("The inputs were these files (sha256, first 12 characters):")
    add("")
    add("| File | sha256 |")
    add("| --- | --- |")
    for path, digest in prints.items():
        add(f"| `{path}` | {digest[:12]} |")
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------- the command line

def print_summary(summaries: dict[str, dict]) -> None:
    for track, s in summaries.items():
        print(f"\n{TRACK_NAME[track]}: {s['n_pos']} true-treatment pairs in {s['n_clusters']} clusters, {s['n_con']} contraindicated pairs")
        print(f"  {'model':5s} {'weights':>7s} {'MRR':>8s} {'diff':>9s} {'SE':>8s} {'safety':>7s}  wins  eligible")
        for m in R.MODELS:
            e = s["models"][m]
            if m == "K1":
                print(f"  {m:5s} {0:7d} {e['mrr']:8.4f} {'':>9s} {'':>8s} {e['safety_auc']:7.3f}")
            else:
                d = s["decision"]
                print(f"  {m:5s} {e['weights']:7d} {e['mrr']:8.4f} {e['boot']['mean']:+9.4f} {e['boot']['se']:8.4f} {e['safety_auc']:7.3f}  {str(d['wins'][m]):5s} {d['eligible'][m]}")
        print(f"  decision: {s['decision']['reason']}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Registered comparison of K1 with K0, K1b and K2 (protocol section 4.5).")
    ap.add_argument("--quick", action="store_true", help="2 seeds, 4 folds, a smaller inner grid: for tests, written into the work folder unless --out is given")
    ap.add_argument("--tracks", nargs="+", choices=TRACKS, default=list(TRACKS))
    ap.add_argument("--workers", type=int, default=4, help="worker processes (the result does not depend on this number)")
    ap.add_argument("--out", type=Path, default=None, help="output folder (default: the results folder of the package; the work folder for --quick)")
    ap.add_argument("--cache", action="store_true", help="keep each finished fold in the work folder so that an interrupted run can resume (off by default)")
    args = ap.parse_args(argv)
    settings = R.QUICK if args.quick else R.FULL
    out = args.out or (work_dir() / "rivals_quick" if args.quick else RESULTS)
    print("decision rule:")
    for line in decision_rule(len(settings.seeds)):
        print("  " + line)
    prints = fingerprint()
    started = time.perf_counter()
    results = run_folds(args.tracks, settings, args.workers, args.cache)
    summaries = {track: summarise_track(track, results, settings) for track in args.tracks}
    runtime = time.perf_counter() - started
    if fingerprint() != prints:
        raise SystemExit("a code or input file changed while the comparison was running; nothing was written, run it again")
    rows = [row for track in args.tracks for row in result_rows(summaries[track], settings)]
    frame = pd.DataFrame(rows)
    write_csv(out / "rivals_v5.csv", frame)
    write_text(out / "RIVALS_V5.md", render_markdown(summaries, settings, runtime, args.workers, prints))
    print_summary(summaries)
    print(f"\nwrote {out / 'rivals_v5.csv'} and {out / 'RIVALS_V5.md'} ({runtime / 60:.1f} minutes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
