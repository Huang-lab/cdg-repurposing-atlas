#!/usr/bin/env python
"""Benchmark v2 scorer (see shared/SPEC_BENCHMARK_V2.md).

Usage (self-evaluation on dev, or coordinator scoring on a sealed block):

    python -I score.py --scores results/scores_long.csv.gz --scope results/scope.json \
        --truth ../shared/truth_v2_dev.csv --library-dir ../shared/library_v2 \
        --pop-truth ../shared/truth_v2_dev.csv --out results/benchmark_dev --label dev

Inputs
- scores_long: columns gene, intervention_id, score (higher = more likely a treatment). Unlisted pairs rank below every listed pair.
- scope.json: {"genes": "all" | null, "genes_file": "<path relative to scope.json>", "libraries": ["L_nutr", "L_drug"], ...}
- truth: one or more csv files with columns truth_id, gene, intervention_id, label, mechanism_class
  (labels: positive_strict, positive_weak, contraindicated, symptomatic, no_benefit).

Outputs: <out>_pairs.csv, <out>_summary.json, <out>_summary.md
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

POS_LABELS = ("positive_strict", "positive_weak")
MIN_GAIN = 0.02  # amendment 1 (20 Nov 2026, before sealed block B was scored): a gate needs a material effect, not only a small p-value
TOPK = (1, 5, 10, 25, 100)


# ----------------------------------------------------------------------------------------------
# loading
# ----------------------------------------------------------------------------------------------
def read_table(path: Path, **kw) -> pd.DataFrame:
    return pd.read_csv(path, dtype=str, keep_default_na=False, **kw)


def load_library_ids(libdir: Path, libs: list[str]) -> set[str]:
    ids: set[str] = set()
    for lib in libs:
        p = libdir / f"{lib}.csv"
        if not p.exists():
            raise SystemExit(f"library file missing: {p}")
        ids |= set(read_table(p)["intervention_id"])
    return ids


def load_truth(paths: list[Path]) -> pd.DataFrame:
    frames = []
    for p in paths:
        df = read_table(p)
        for col in ("truth_id", "gene", "intervention_id", "label"):
            if col not in df.columns:
                raise SystemExit(f"{p}: missing column {col}")
        if "mechanism_class" not in df.columns:
            df["mechanism_class"] = "other"
        if "cluster_id" not in df.columns:
            df["cluster_id"] = ""
        df["cluster_id"] = df["cluster_id"].where(df["cluster_id"] != "", df["gene"])
        df["source_file"] = p.name
        frames.append(df[["truth_id", "gene", "intervention_id", "label", "mechanism_class", "cluster_id", "source_file"]])
    out = pd.concat(frames, ignore_index=True)
    if out["truth_id"].duplicated().any():
        dup = out.loc[out["truth_id"].duplicated(), "truth_id"].tolist()[:5]
        raise SystemExit(f"duplicate truth_id values, e.g. {dup}")
    return out


# ----------------------------------------------------------------------------------------------
# ranking primitives
# ----------------------------------------------------------------------------------------------
class Canon:
    """Canonical intervention ids: members of one equivalence group (anomers, salts, hydrates) count as one item."""

    def __init__(self, lib_ids: set[str], equivalence: pd.DataFrame | None = None):
        self.map: dict[str, str] = {}
        if equivalence is not None and len(equivalence):
            for iid, gid in zip(equivalence["intervention_id"], equivalence["group_id"]):
                if iid in lib_ids:
                    self.map[iid] = gid
        self.ids = sorted({self.map.get(i, i) for i in lib_ids})

    def __call__(self, iid: str) -> str:
        return self.map.get(iid, iid)


class RankTable:
    """Per-gene sorted score arrays over the canonical library; by default unlisted items sit below every listed one.

    `unlisted` (scope.json "unlisted_score") gives unlisted pairs a finite score instead, so that a method can rank
    a pair with negative evidence below "no evidence".
    """

    def __init__(self, df: pd.DataFrame, lib_ids: set[str], canon: Canon | None = None, unlisted: float | None = None):
        self.canon = canon or Canon(lib_ids)
        self.L = len(self.canon.ids)
        self.unlisted = None if unlisted is None else float(unlisted)
        d = df[df["intervention_id"].isin(lib_ids)].copy()
        d["score"] = pd.to_numeric(d["score"], errors="coerce")
        d = d.dropna(subset=["score"])
        d["c"] = d["intervention_id"].map(self.canon)
        d = d.groupby(["gene", "c"], as_index=False)["score"].max()
        self.pair_score = {(g, c): s for g, c, s in zip(d["gene"], d["c"], d["score"])}
        self.sorted = {g: np.sort(sub["score"].to_numpy()) for g, sub in d.groupby("gene")}
        self.genes_with_rows = set(self.sorted)

    def stats(self, gene: str, iid: str) -> tuple[int, int]:
        arr = self.sorted.get(gene)
        n_listed = 0 if arr is None else len(arr)
        n_unl = self.L - n_listed
        c = self.canon(iid)
        s = self.pair_score.get((gene, c))
        u = self.unlisted
        if s is None:
            if u is None:
                return n_listed, n_unl
            if n_listed == 0:
                return 0, n_unl
            lo = int(np.searchsorted(arr, u, side="left"))
            hi = int(np.searchsorted(arr, u, side="right"))
            return n_listed - hi, (hi - lo) + n_unl
        lo = int(np.searchsorted(arr, s, side="left"))
        hi = int(np.searchsorted(arr, s, side="right"))
        n_gt, n_eq = n_listed - hi, hi - lo
        if u is not None:
            if u > s:
                n_gt += n_unl
            elif u == s:
                n_eq += n_unl
        return n_gt, n_eq

    def pct(self, gene: str, iid: str) -> float:
        n_gt, n_eq = self.stats(gene, iid)
        return (n_gt + 0.5 * n_eq) / self.L


def pct_from_stats(n_gt: int, n_eq: int, L: int) -> float:
    return (n_gt + 0.5 * n_eq) / L


def topk_hits(n_gt: int, n_eq: int) -> dict[int, bool]:
    return {k: (n_gt + n_eq) <= k for k in TOPK}


# ----------------------------------------------------------------------------------------------
# baselines
# ----------------------------------------------------------------------------------------------
class PopTable:
    """Popularity score of an intervention = number of distinct dev disorder clusters with it as a positive.

    The cluster of the evaluated gene is left out, so that genes of one disorder (which share treatments) do not teach each other.
    """

    def __init__(self, pop_truth: pd.DataFrame, canon: Canon):
        self.canon = canon
        self.ids = canon.ids
        self.pos = {i: k for k, i in enumerate(self.ids)}
        self.L = len(self.ids)
        if "cluster_id" not in pop_truth.columns:
            pop_truth = pop_truth.assign(cluster_id=pop_truth["gene"])
        self.cluster_of = dict(zip(pop_truth["gene"], pop_truth["cluster_id"]))
        pos = pop_truth[pop_truth["label"].isin(POS_LABELS)]
        pairs = {(cl, canon(i)) for cl, i in zip(pos["cluster_id"], pos["intervention_id"]) if canon(i) in self.pos}
        self.base = np.zeros(self.L, dtype=np.int64)
        self.by_cluster: dict[str, list[int]] = {}
        for cl, c in pairs:
            k = self.pos[c]
            self.base[k] += 1
            self.by_cluster.setdefault(cl, []).append(k)
        self._cache: dict[str, np.ndarray] = {}

    def vector(self, gene: str) -> np.ndarray:
        cl = self.cluster_of.get(gene, gene)
        v = self._cache.get(cl)
        if v is None:
            v = self.base.copy()
            for k in self.by_cluster.get(cl, ()):
                v[k] -= 1
            self._cache[cl] = v
        return v

    def stats(self, gene: str, iid: str) -> tuple[int, int]:
        v = self.vector(gene)
        x = v[self.pos[self.canon(iid)]]
        return int((v > x).sum()), int((v == x).sum())


def adjacency_frame(path: Path | None) -> pd.DataFrame | None:
    if path is None or not path.exists():
        return None
    df = read_table(path)
    if "score" not in df.columns:
        df["score"] = "1"
    return df[["gene", "intervention_id", "score"]]


# ----------------------------------------------------------------------------------------------
# statistics
# ----------------------------------------------------------------------------------------------
def cluster_bootstrap_means(values: np.ndarray, gene_idx: np.ndarray, n_genes: int, B: int, rng) -> np.ndarray:
    S = np.bincount(gene_idx, weights=values, minlength=n_genes)
    n = np.bincount(gene_idx, minlength=n_genes).astype(float)
    w = rng.multinomial(n_genes, np.full(n_genes, 1.0 / n_genes), size=B)
    return (w @ S) / (w @ n)


def ci(arr: np.ndarray) -> list[float]:
    lo, hi = np.percentile(arr, [2.5, 97.5])
    return [float(lo), float(hi)]


def gene_shuffle_null(M: np.ndarray, own: np.ndarray, observed: float, N: int, rng,
                      gene_cluster: np.ndarray | None = None) -> dict:
    """Replace each pair's gene by a random gene of another disorder cluster and recompute the mean percentile."""
    P, G = M.shape
    if G < 2:
        return {"p": float("nan"), "null_mean": float("nan"), "null_ci": [float("nan")] * 2}
    idx = rng.integers(0, G - 1, size=(N, P))
    idx = idx + (idx >= own[None, :])
    if gene_cluster is not None and len(set(gene_cluster.tolist())) > 1:
        own_cl = gene_cluster[own][None, :]
        for _ in range(30):
            bad = gene_cluster[idx] == own_cl
            if not bad.any():
                break
            redraw = rng.integers(0, G - 1, size=idx.shape)
            redraw = redraw + (redraw >= own[None, :])
            idx = np.where(bad, redraw, idx)
    null = M[np.arange(P)[None, :], idx].mean(axis=1)
    return {"p": float((1 + np.sum(null <= observed + 1e-12)) / (1 + N)), "null_mean": float(null.mean()),
            "null_ci": ci(null)}


# ----------------------------------------------------------------------------------------------
# main scoring
# ----------------------------------------------------------------------------------------------
def score(scores: pd.DataFrame, scope: dict, truth: pd.DataFrame, lib_ids: set[str], universe: set[str],
          pop_truth: pd.DataFrame, adjacency: pd.DataFrame | None, nboot: int, nperm: int, seed: int,
          min_covered: int = 20, equivalence: pd.DataFrame | None = None) -> tuple[pd.DataFrame, dict]:
    rng = np.random.default_rng(seed)
    canon = Canon(lib_ids, equivalence)
    rt = RankTable(scores, lib_ids, canon, scope.get("unlisted_score"))
    L = rt.L
    pop = PopTable(pop_truth, canon)
    adj_rt = RankTable(adjacency, lib_ids, canon) if adjacency is not None else None

    rows = []
    for r in truth.itertuples(index=False):
        reason = ""
        if not r.intervention_id:
            reason = "intervention_not_in_library"
        elif r.intervention_id not in lib_ids:
            reason = "intervention_outside_method_library"
        elif r.gene not in universe:
            reason = "gene_outside_method_universe"
        rec = {"truth_id": r.truth_id, "gene": r.gene, "cluster_id": r.cluster_id, "intervention_id": r.intervention_id,
               "label": r.label, "mechanism_class": r.mechanism_class, "source_file": r.source_file, "covered": reason == "",
               "reason_uncovered": reason}
        if reason == "":
            n_gt, n_eq = rt.stats(r.gene, r.intervention_id)
            rec.update({"n_gt": n_gt, "n_eq": n_eq, "pct": pct_from_stats(n_gt, n_eq, L)})
            rec.update({f"top{k}": h for k, h in topk_hits(n_gt, n_eq).items()})
            if r.label in POS_LABELS + ("contraindicated",):
                pn_gt, pn_eq = pop.stats(r.gene, r.intervention_id)
                rec["pop_pct"] = pct_from_stats(pn_gt, pn_eq, L)
                rec["pop_n_gt"], rec["pop_n_eq"] = pn_gt, pn_eq
                if adj_rt is not None:
                    a_gt, a_eq = adj_rt.stats(r.gene, r.intervention_id)
                    rec["adj_pct"] = pct_from_stats(a_gt, a_eq, L)
                    rec["adj_n_gt"], rec["adj_n_eq"] = a_gt, a_eq
        rows.append(rec)
    pairs = pd.DataFrame(rows)

    summary: dict = {"n_library": L, "n_universe_genes": len(universe), "seed": seed, "nboot": nboot, "nperm": nperm}
    pos_all = pairs[pairs["label"].isin(POS_LABELS)]
    pos_cov = pos_all[pos_all["covered"]]
    summary["coverage"] = {
        "positives_total": int(len(pos_all)), "positives_covered": int(len(pos_cov)),
        "fraction": float(len(pos_cov) / len(pos_all)) if len(pos_all) else float("nan"),
        "uncovered_reasons": pos_all.loc[~pos_all["covered"], "reason_uncovered"].value_counts().to_dict(),
        "by_class": {c: {"total": int(len(s)), "covered": int(s["covered"].sum())}
                     for c, s in pos_all.groupby("mechanism_class")},
        "strict_only": {"total": int((pos_all["label"] == "positive_strict").sum()),
                        "covered": int(((pos_all["label"] == "positive_strict") & pos_all["covered"]).sum())},
    }
    if len(pos_cov) == 0:
        summary["gate"] = {"G1_power": False, "verdict": "inconclusive (power)", "n_covered": 0}
        return pairs, summary

    genes = sorted(pos_cov["gene"].unique())
    gidx = {g: i for i, g in enumerate(genes)}
    own_gene = pos_cov["gene"].map(gidx).to_numpy()
    gene_cluster_s = pos_cov.drop_duplicates("gene").set_index("gene")["cluster_id"]
    gene_cluster = np.array([gene_cluster_s[g] for g in genes])
    clusters = sorted(pos_cov["cluster_id"].unique())
    cidx = {c: i for i, c in enumerate(clusters)}
    gene_idx = pos_cov["cluster_id"].map(cidx).to_numpy()  # the bootstrap resamples disorder clusters
    pct = pos_cov["pct"].to_numpy()
    mpr = float(pct.mean())
    boot_mpr = cluster_bootstrap_means(pct, gene_idx, len(clusters), nboot, rng)
    cl_mean = pos_cov.groupby("cluster_id")["pct"].mean().to_numpy()
    mpr_cluster_balanced = float(cl_mean.mean())

    # gene-shuffle null
    M = np.empty((len(pos_cov), len(genes)))
    for i, r in enumerate(pos_cov.itertuples(index=False)):
        for j, g in enumerate(genes):
            M[i, j] = rt.pct(g, r.intervention_id)
    shuffle = gene_shuffle_null(M, own_gene, mpr, nperm, rng, gene_cluster)
    # per-pair gain over the expected gene-shuffle null (exact expectation over genes of other clusters) and a
    # leave-one-cluster-out jackknife: a skill claim must not hinge on one disorder cluster
    pair_cluster = pos_cov["cluster_id"].to_numpy()
    allowed = gene_cluster[None, :] != pair_cluster[:, None]
    null_i = np.where(allowed.any(axis=1), (M * allowed).sum(axis=1) / np.maximum(allowed.sum(axis=1), 1), np.nan)
    gain_i = null_i - pct
    jack = {}
    for c in clusters:
        keep = pair_cluster != c
        if keep.sum() and np.isfinite(gain_i[keep]).any():
            jack[c] = float(np.nanmean(gain_i[keep]))
    pairs.loc[pos_cov.index, "gain_vs_null"] = gain_i
    # gain after dropping the two clusters that contribute most to the total gain (amendment 1c)
    contrib = {c: float(np.nansum(gain_i[pair_cluster == c])) for c in clusters}
    top2 = sorted(contrib, key=contrib.get, reverse=True)[:2]
    keep2 = ~np.isin(pair_cluster, top2)
    n_left = len(set(pair_cluster[keep2].tolist()))
    gain_drop2 = float(np.nanmean(gain_i[keep2])) if (n_left >= 3 and np.isfinite(gain_i[keep2]).any()) else float("nan")
    jack_min = min(jack.values()) if len(jack) >= 3 else float("nan")
    jack_arg = min(jack, key=jack.get) if len(jack) >= 3 else None

    exp_topk = {k: float(min(1.0, k / L)) for k in TOPK}
    topk = {}
    for k in TOPK:
        h = pos_cov[f"top{k}"].to_numpy().astype(float)
        b = cluster_bootstrap_means(h, gene_idx, len(clusters), nboot, rng)
        topk[str(k)] = {"recall": float(h.mean()), "ci": ci(b), "expected_random": exp_topk[k],
                        "fold": float(h.mean() / exp_topk[k]) if exp_topk[k] > 0 else float("nan")}
    summary["skill"] = {"n_covered_positives": int(len(pos_cov)), "n_genes": len(genes), "n_clusters": len(clusters),
                        "mpr": mpr, "mpr_ci": ci(boot_mpr), "mpr_cluster_balanced": mpr_cluster_balanced,
                        "auc_equivalent": 1 - mpr, "gene_shuffle": shuffle, "topk": topk,
                        "gain_jackknife_min": jack_min, "gain_jackknife_cluster": jack_arg,
                        "gain_drop_top2_clusters": gain_drop2, "top2_gain_clusters": top2,
                        "gain_exact_expectation": float(np.nanmean(gain_i))}
    strict = pos_cov[pos_cov["label"] == "positive_strict"]
    if len(strict):
        summary["skill"]["mpr_strict_only"] = float(strict["pct"].mean())
        summary["skill"]["n_strict_covered"] = int(len(strict))

    # baselines (paired differences, gene cluster bootstrap)
    base = {}
    for name, col in (("popularity", "pop_pct"), ("adjacency", "adj_pct")):
        if col not in pos_cov.columns or pos_cov[col].isna().all():
            base[name] = None
            continue
        d = (pos_cov["pct"] - pos_cov[col]).to_numpy()
        b = cluster_bootstrap_means(d, gene_idx, len(clusters), nboot, rng)
        base[name] = {"baseline_mpr": float(pos_cov[col].mean()), "mean_diff": float(d.mean()), "diff_ci": ci(b),
                      "p_better": float((1 + np.sum(b >= 0)) / (1 + nboot))}
    summary["baselines"] = base

    # secondary endpoints (registered on 20 Nov 2026 before sealed block B was scored): paired differences in top-k recall
    # and in mean reciprocal rank (mid-rank for ties) against each baseline, bootstrapped over disorder clusters
    def recip(n_gt, n_eq):
        return 1.0 / (np.asarray(n_gt, dtype=float) + (np.asarray(n_eq, dtype=float) + 1.0) / 2.0)

    secondary = {}
    m_rr = recip(pos_cov["n_gt"], pos_cov["n_eq"])
    summary["skill"]["mrr"] = float(np.mean(m_rr))
    for name, pre in (("popularity", "pop"), ("adjacency", "adj")):
        if f"{pre}_n_gt" not in pos_cov.columns or pos_cov[f"{pre}_n_gt"].isna().all():
            continue
        b_gt, b_eq = pos_cov[f"{pre}_n_gt"].to_numpy(), pos_cov[f"{pre}_n_eq"].to_numpy()
        block = {"baseline_mrr": float(np.mean(recip(b_gt, b_eq)))}
        endpoints = {"mrr": m_rr - recip(b_gt, b_eq)}
        for k in (10, 25):
            endpoints[f"top{k}"] = pos_cov[f"top{k}"].to_numpy().astype(float) - ((b_gt + b_eq) <= k).astype(float)
        for ep, d in endpoints.items():
            bt = cluster_bootstrap_means(d, gene_idx, len(clusters), nboot, rng)
            block[ep] = {"mean_diff": float(np.mean(d)), "diff_ci": ci(bt), "p_better": float((1 + np.sum(bt <= 0)) / (1 + nboot))}
        block["G3b_beats"] = bool(block["mrr"]["p_better"] < 0.05 and block["top10"]["p_better"] < 0.05)
        secondary[name] = block
    summary["secondary"] = secondary

    # by class and by library (descriptive)
    summary["by_class"] = {c: {"n": int(len(s)), "mpr": float(s["pct"].mean()), "top10": float(s["top10"].mean())}
                           for c, s in pos_cov.groupby("mechanism_class")}
    lib_of = pos_cov["intervention_id"].str.split(":").str[0]
    summary["by_library"] = {c: {"n": int(len(s)), "mpr": float(s["pct"].mean()), "top10": float(s["top10"].mean())}
                             for c, s in pos_cov.groupby(lib_of)}

    # contraindicated discrimination
    contra = pairs[(pairs["label"] == "contraindicated") & pairs["covered"]]
    contra_out = {"n_covered": int(len(contra)), "assessable": bool(len(contra) >= 8)}
    if len(contra):
        contra_out["mean_pct"] = float(contra["pct"].mean())
        contra_out["fraction_in_top10pct"] = float((contra["pct"] <= 0.10).mean())
    if len(contra) >= 8:
        from scipy.stats import mannwhitneyu
        u = mannwhitneyu(contra["pct"], pos_cov["pct"], alternative="greater")
        contra_out["mannwhitney_p"] = float(u.pvalue)
    summary["contraindicated"] = contra_out

    # gate (amended 20 Nov 2026: effect-size floor MIN_GAIN, and a secondary endpoint against popularity)
    g1 = len(pos_cov) >= min_covered
    null_mean = shuffle.get("null_mean", float("nan"))
    gain = null_mean - mpr
    summary["skill"]["gain_vs_gene_shuffle_null"] = float(gain)
    g2 = bool(mpr < 0.5 and shuffle["p"] < 0.01 and summary["skill"]["mpr_ci"][1] < 0.5 and gain >= MIN_GAIN
              and jack_min >= MIN_GAIN / 2 and gain_drop2 >= MIN_GAIN / 2)

    def beats(b):
        return b is not None and b["mean_diff"] <= -MIN_GAIN and b["p_better"] < 0.05

    g3_adj = beats(base.get("adjacency")) if base.get("adjacency") is not None else None
    g3_pop = beats(base.get("popularity")) if base.get("popularity") is not None else None
    g3_parts = [x for x in (g3_adj, g3_pop) if x is not None]
    g3 = bool(g3_parts) and all(g3_parts)
    sec_pop = summary.get("secondary", {}).get("popularity")
    g3b_pop = (bool(sec_pop["mrr"]["mean_diff"] >= MIN_GAIN and sec_pop["mrr"]["p_better"] < 0.05) if sec_pop else None)
    g4 = bool(topk["10"]["fold"] >= 3.0)
    g5 = None
    if contra_out["assessable"]:
        g5 = bool(contra_out.get("mannwhitney_p", 1.0) < 0.05)
    if not g1:
        verdict = "inconclusive (power)"
    elif g2 and g3 and g4 and g5 is not False:
        verdict = "validated"
    elif g2 and g3_adj is not False and g3b_pop and g4 and g5 is not False:
        verdict = "validated on the secondary endpoint (MRR against popularity)"
    elif g2:
        verdict = "partly validated"
    else:
        verdict = "not validated"
    summary["gate"] = {"G1_power": g1, "G2_skill": g2, "G3_beats_baselines": g3 if g3_parts else None,
                       "G3_adjacency": g3_adj, "G3_popularity": g3_pop, "G3b_mrr_vs_popularity": g3b_pop,
                       "G4_enrichment": g4, "G5_safety": g5, "min_covered": min_covered, "min_gain": MIN_GAIN,
                       "verdict": verdict}
    return pairs, summary


def render_md(summary: dict, label: str) -> str:
    L = []
    L.append(f"# Benchmark v2 result ({label})")
    L.append("")
    cov = summary["coverage"]
    L.append(f"Library size {summary['n_library']}, universe genes {summary['n_universe_genes']}.")
    L.append(f"Positives covered: {cov['positives_covered']} of {cov['positives_total']} (strict only: "
             f"{cov['strict_only']['covered']} of {cov['strict_only']['total']}).")
    if cov["uncovered_reasons"]:
        L.append("Uncovered reasons: " + ", ".join(f"{k} {v}" for k, v in cov["uncovered_reasons"].items()) + ".")
    sk = summary.get("skill")
    if sk:
        L.append("")
        L.append(f"Gene-specific gain over the shuffle null {sk['gain_vs_gene_shuffle_null']:+.3f}; smallest gain after leaving out one disorder cluster {sk['gain_jackknife_min']:+.3f}; gain after dropping the two most influential clusters {sk['gain_drop_top2_clusters']:+.3f}.")
        L.append(f"MPR {sk['mpr']:.3f} (95% CI {sk['mpr_ci'][0]:.3f} to {sk['mpr_ci'][1]:.3f}; chance 0.5), "
                 f"gene-shuffle p {sk['gene_shuffle']['p']:.4g}, n genes {sk['n_genes']}, n clusters {sk['n_clusters']}, "
                 f"cluster-balanced MPR {sk['mpr_cluster_balanced']:.3f}.")
        L.append("")
        L.append("| k | recall | 95% CI | random | fold |")
        L.append("| --- | --- | --- | --- | --- |")
        for k, v in sk["topk"].items():
            L.append(f"| {k} | {v['recall']:.3f} | {v['ci'][0]:.3f} to {v['ci'][1]:.3f} | {v['expected_random']:.4f} | {v['fold']:.1f} |")
        for name, b in summary.get("baselines", {}).items():
            if b is None:
                L.append(f"Baseline {name}: not available.")
            else:
                L.append(f"Baseline {name}: MPR {b['baseline_mpr']:.3f}; method minus baseline {b['mean_diff']:+.3f} "
                         f"(95% CI {b['diff_ci'][0]:+.3f} to {b['diff_ci'][1]:+.3f}), one-sided p {b['p_better']:.4g}.")
        for name, b in summary.get("secondary", {}).items():
            L.append(f"Secondary vs {name}: MRR {summary['skill']['mrr']:.3f} against {b['baseline_mrr']:.3f} "
                     f"(difference {b['mrr']['mean_diff']:+.3f}, 95% CI {b['mrr']['diff_ci'][0]:+.3f} to {b['mrr']['diff_ci'][1]:+.3f}, "
                     f"one-sided p {b['mrr']['p_better']:.4g}); top-10 recall difference {b['top10']['mean_diff']:+.3f} "
                     f"(p {b['top10']['p_better']:.4g}); top-25 difference {b['top25']['mean_diff']:+.3f} (p {b['top25']['p_better']:.4g}); "
                     f"G3b {'met' if b['G3b_beats'] else 'not met'}.")
        c = summary["contraindicated"]
        L.append(f"Contraindicated pairs covered: {c['n_covered']}" + (f", Mann-Whitney p {c['mannwhitney_p']:.3g}" if "mannwhitney_p" in c else ", not assessable") + ".")
    g = summary["gate"]
    L.append("")
    L.append(f"Gate: {json.dumps(g)}")
    L.append(f"Verdict: **{g['verdict']}**")
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", required=True, type=Path)
    ap.add_argument("--scope", required=True, type=Path)
    ap.add_argument("--truth", required=True, nargs="+", type=Path)
    ap.add_argument("--library-dir", required=True, type=Path)
    ap.add_argument("--gene-universe", type=Path, default=None, help="default: <library-dir>/gene_universe.csv")
    ap.add_argument("--pop-truth", nargs="+", type=Path, default=None, help="dev truth for the popularity baseline (default: --truth)")
    ap.add_argument("--adjacency", type=Path, default=None, help="default: <library-dir>/baseline_adjacency.csv.gz if present")
    ap.add_argument("--equivalence", type=Path, default=None, help="default: <library-dir>/equivalence.csv if present")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--label", default="dev")
    ap.add_argument("--nboot", type=int, default=10000)
    ap.add_argument("--nperm", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20261119)
    ap.add_argument("--min-covered", type=int, default=20)
    a = ap.parse_args(argv)

    scope = json.loads(a.scope.read_text(encoding="utf-8"))
    libs = scope.get("libraries") or []
    if not libs:
        raise SystemExit("scope.json must list libraries")
    lib_ids = load_library_ids(a.library_dir, libs)
    scores = read_table(a.scores, usecols=["gene", "intervention_id", "score"])
    gu = a.gene_universe or (a.library_dir / "gene_universe.csv")
    if scope.get("genes_file"):
        gf = (a.scope.parent / scope["genes_file"]).resolve()
        universe = {ln.strip() for ln in gf.read_text(encoding="utf-8").splitlines() if ln.strip()}
    elif scope.get("genes") == "all" and gu.exists():
        universe = set(read_table(gu)["hgnc_symbol"])
    else:
        universe = set(scores["gene"])
        print("warning: no genes_file in scope.json; using genes that have score rows", file=sys.stderr)
    truth = load_truth(a.truth)
    pop_truth = load_truth(a.pop_truth) if a.pop_truth else truth
    adj_path = a.adjacency or (a.library_dir / "baseline_adjacency.csv.gz")
    eq_path = a.equivalence or (a.library_dir / "equivalence.csv")
    equivalence = read_table(eq_path) if eq_path.exists() else None
    adjacency = adjacency_frame(adj_path)
    pairs, summary = score(scores, scope, truth, lib_ids, universe, pop_truth, adjacency, a.nboot, a.nperm, a.seed,
                           a.min_covered, equivalence)
    summary["label"] = a.label
    summary["inputs"] = {"scores": str(a.scores), "scope": scope, "truth": [str(p) for p in a.truth]}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(f"{a.out}_pairs.csv", index=False)
    Path(f"{a.out}_summary.json").write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
    Path(f"{a.out}_summary.md").write_text(render_md(summary, a.label), encoding="utf-8")
    print(render_md(summary, a.label))


if __name__ == "__main__":
    main()
