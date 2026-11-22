#!/usr/bin/env python
"""Combined ranker (stacker) for benchmark v2. It is trained on dev truth only (coordinator tool).

Usage: python -I stack.py <config.json> <out_dir>

config.json
{
  "library_dir": ".../shared/library_v2",
  "libraries": ["L_nutr"],                    # one library partition per run
  "dev_truth": ["truth_v2_dev.csv", "truth_cdg33_mapped.csv"],
  "methods": [{"name": "...", "scores": ".../scores_long.csv.gz", "scope": ".../scope.json"}],
  "adjacency": ".../baseline_adjacency.csv.gz",
  "max_listed_per_gene": 0,                    # 0 = list every item, else keep the top n per gene
  "C_grid": [0.01, 0.03, 0.1, 0.3, 1.0, 3.0],
  "folds": 8,
  "seed": 20261119
}

Features per (gene, item) after merging equivalence forms:
- for every method: 1 - mid-rank percentile of the item inside the gene (computed exactly as in score.py), a listed flag and an "attempted" flag (gene in the method universe);
- popularity prior: log(1 + number of training disorder clusters with the item as a positive), leaving out the gene's own cluster;
- contraindication prior: log(1 + number of training clusters where the item is contraindicated), leaving out the gene's own cluster;
- adjacency baseline flag.
Model: L2 logistic regression on standardised features, cluster-balanced weights, C chosen by leave-cluster-out cross-validation on the mean percentile rank of the held-out positives.
Outputs: scores_long.csv.gz, scope.json, universe_genes.txt, cv_report.json, coefficients.csv, STACK_FROZEN.json.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
import score as S  # noqa: E402

POS = S.POS_LABELS


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


class MethodFeatures:
    def __init__(self, spec: dict, lib_ids: set[str], canon: S.Canon, item_index: dict[str, int]):
        self.name = spec["name"]
        scope = json.loads(Path(spec["scope"]).read_text(encoding="utf-8"))
        self.unlisted = scope.get("unlisted_score")
        gf = (Path(spec["scope"]).parent / scope["genes_file"]).resolve()
        self.universe = {ln.strip() for ln in gf.read_text(encoding="utf-8").splitlines() if ln.strip()}
        df = S.read_table(Path(spec["scores"]), usecols=["gene", "intervention_id", "score"])
        df = df[df["intervention_id"].isin(lib_ids)].copy()
        df["score"] = pd.to_numeric(df["score"], errors="coerce")
        df = df.dropna(subset=["score"])
        df["c"] = df["intervention_id"].map(canon)
        df = df.groupby(["gene", "c"], as_index=False)["score"].max()
        df["i"] = df["c"].map(item_index)
        self.by_gene = {g: (sub["i"].to_numpy(), sub["score"].to_numpy()) for g, sub in df.groupby("gene")}
        self.L = len(item_index)

    def feats(self, gene: str) -> np.ndarray:
        """Return an (L, 3) float32 array: 1 - percentile, listed flag, attempted flag."""
        L = self.L
        out = np.zeros((L, 3), dtype=np.float32)
        attempted = gene in self.universe
        out[:, 2] = 1.0 if attempted else 0.0
        entry = self.by_gene.get(gene)
        n_listed = 0 if entry is None else len(entry[0])
        n_unl = L - n_listed
        u = self.unlisted
        if n_listed == 0:
            out[:, 0] = 0.5
            return out
        idx, sc = entry
        arr = np.sort(sc)
        lo = np.searchsorted(arr, sc, side="left")
        hi = np.searchsorted(arr, sc, side="right")
        n_gt = (n_listed - hi).astype(np.float64)
        n_eq = (hi - lo).astype(np.float64)
        if u is not None:
            n_gt = n_gt + n_unl * (u > sc)
            n_eq = n_eq + n_unl * (u == sc)
        pct_listed = (n_gt + 0.5 * n_eq) / L
        if u is None:
            pct_unl = (n_listed + 0.5 * n_unl) / L
        else:
            lo_u = np.searchsorted(arr, u, side="left")
            hi_u = np.searchsorted(arr, u, side="right")
            pct_unl = ((n_listed - hi_u) + 0.5 * ((hi_u - lo_u) + n_unl)) / L
        out[:, 0] = 1.0 - pct_unl
        out[:, 0][idx] = 1.0 - pct_listed
        out[:, 1][idx] = 1.0
        return out


class Priors:
    """Popularity and contraindication priors from a set of training clusters; the gene's own cluster is left out."""

    def __init__(self, truth: pd.DataFrame, canon: S.Canon, labels: tuple[str, ...]):
        self.canon = canon
        self.pos = {i: k for k, i in enumerate(canon.ids)}
        self.L = len(canon.ids)
        t = truth[truth["label"].isin(labels)]
        self.cluster_of = dict(zip(truth["gene"], truth["cluster_id"]))
        pairs = {(cl, canon(i)) for cl, i in zip(t["cluster_id"], t["intervention_id"]) if canon(i) in self.pos}
        self.base = np.zeros(self.L)
        self.by_cluster: dict[str, list[int]] = {}
        for cl, c in pairs:
            k = self.pos[c]
            self.base[k] += 1
            self.by_cluster.setdefault(cl, []).append(k)

    def vector(self, gene: str) -> np.ndarray:
        v = self.base.copy()
        for k in self.by_cluster.get(self.cluster_of.get(gene, gene), ()):
            v[k] -= 1
        return np.log1p(v).astype(np.float32)


def gene_matrix(gene: str, methods: list[MethodFeatures], pop: Priors, contra: Priors, adj: S.RankTable | None) -> np.ndarray:
    cols = [m.feats(gene) for m in methods]
    cols.append(pop.vector(gene)[:, None])
    cols.append(contra.vector(gene)[:, None])
    if adj is not None:
        a = np.zeros((pop.L, 1), dtype=np.float32)
        for c, k in pop.pos.items():
            if (gene, c) in adj.pair_score:
                a[k, 0] = 1.0
        cols.append(a)
    return np.hstack(cols)


def feature_names(methods: list[MethodFeatures], with_adj: bool) -> list[str]:
    names = []
    for m in methods:
        names += [f"{m.name}:rank", f"{m.name}:listed", f"{m.name}:attempted"]
    names += ["prior:popularity", "prior:contraindicated"]
    if with_adj:
        names.append("baseline:adjacency")
    return names


def mid_percentile(scores: np.ndarray, k: int) -> float:
    s = scores[k]
    n_gt = (scores > s).sum()
    n_eq = (scores == s).sum()
    return float((n_gt + 0.5 * n_eq) / len(scores))


def main():
    cfg = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(cfg.get("seed", 20261119))
    libdir = Path(cfg["library_dir"])
    lib_ids = S.load_library_ids(libdir, cfg["libraries"])
    eq_path = libdir / "equivalence.csv"
    equivalence = S.read_table(eq_path) if eq_path.exists() else None
    canon = S.Canon(lib_ids, equivalence)
    item_index = {c: i for i, c in enumerate(canon.ids)}
    methods = [MethodFeatures(m, lib_ids, canon, item_index) for m in cfg["methods"]]
    adj_df = S.adjacency_frame(Path(cfg["adjacency"])) if cfg.get("adjacency") else None
    adj = S.RankTable(adj_df, lib_ids, canon) if adj_df is not None else None
    dev = S.load_truth([Path(p) for p in cfg["dev_truth"]])
    names = feature_names(methods, adj is not None)

    pos_t = dev[dev["label"].isin(POS) & dev["intervention_id"].isin(lib_ids)].copy()
    pos_t["c"] = pos_t["intervention_id"].map(canon)
    universe_all = set().union(*[m.universe for m in methods])
    dev_genes = sorted(set(pos_t["gene"]) & universe_all)
    clusters = dev.drop_duplicates("gene").set_index("gene")["cluster_id"]
    cl_of_gene = {g: clusters[g] for g in dev_genes}
    pos_by_gene = {g: sorted({item_index[c] for c in sub["c"]}) for g, sub in pos_t.groupby("gene") if g in cl_of_gene}
    uniq_clusters = sorted(set(cl_of_gene.values()))
    print(f"{len(dev_genes)} dev genes with a covered positive, {len(uniq_clusters)} clusters, {len(names)} features, "
          f"{len(item_index)} items", file=sys.stderr)

    # folds by cluster
    folds_n = cfg.get("folds", 8)
    perm = rng.permutation(len(uniq_clusters))
    fold_of_cluster = {uniq_clusters[i]: k % folds_n for k, i in enumerate(perm)}

    def priors_for(train_clusters: set[str]):
        sub = dev[dev["cluster_id"].isin(train_clusters)]
        return Priors(sub, canon, POS), Priors(sub, canon, ("contraindicated",))

    def design(genes, pop, contra, with_labels=True):
        X, y, w, gid = [], [], [], []
        for g in genes:
            M = gene_matrix(g, methods, pop, contra, adj)
            X.append(M)
            lab = np.zeros(M.shape[0], dtype=np.float32)
            for k in pos_by_gene.get(g, ()):
                lab[k] = 1.0
            y.append(lab)
            gid += [g] * M.shape[0]
        return np.vstack(X), np.concatenate(y), gid

    def fit(X, y, genes_rows, C, cluster_weight):
        sc = StandardScaler().fit(X)
        npos = y.sum()
        w = np.where(y > 0, cluster_weight, 10.0 * len(cluster_weight_clusters) / max(1, (y == 0).sum()))
        clf = LogisticRegression(C=C, max_iter=2000)
        clf.fit(sc.transform(X), y, sample_weight=w)
        return sc, clf

    # cross-validation
    Cs = cfg.get("C_grid", [0.01, 0.03, 0.1, 0.3, 1.0, 3.0])
    cv = {C: [] for C in Cs}
    cv_pop, cv_none = [], []
    cluster_weight_clusters = uniq_clusters
    for k in range(folds_n):
        test_cl = {c for c, f in fold_of_cluster.items() if f == k}
        train_cl = set(uniq_clusters) - test_cl
        pop, contra = priors_for(train_cl)
        tr_genes = [g for g in dev_genes if cl_of_gene[g] in train_cl]
        te_genes = [g for g in dev_genes if cl_of_gene[g] in test_cl]
        if not te_genes or not tr_genes:
            continue
        Xtr, ytr, gtr = design(tr_genes, pop, contra)
        # cluster-balanced positive weights
        npos_cl = {}
        for g in tr_genes:
            npos_cl[cl_of_gene[g]] = npos_cl.get(cl_of_gene[g], 0) + len(pos_by_gene.get(g, ()))
        wpos = np.zeros_like(ytr)
        row = 0
        L = len(item_index)
        for g in tr_genes:
            for kk in pos_by_gene.get(g, ()):
                wpos[row + kk] = 1.0 / max(1, npos_cl[cl_of_gene[g]])
            row += L
        Xte = {g: gene_matrix(g, methods, pop, contra, adj) for g in te_genes}
        for C in Cs:
            sc = StandardScaler().fit(Xtr)
            w = np.where(ytr > 0, wpos, 10.0 * len(train_cl) / max(1, (ytr == 0).sum()))
            clf = LogisticRegression(C=C, max_iter=2000).fit(sc.transform(Xtr), ytr, sample_weight=w)
            for g in te_genes:
                s = clf.decision_function(sc.transform(Xte[g]))
                for kk in pos_by_gene.get(g, ()):
                    cv[C].append((cl_of_gene[g], mid_percentile(s, kk), (s > s[kk]).sum() + (s == s[kk]).sum() <= 10))
        for g in te_genes:
            pv = Xte[g][:, names.index("prior:popularity")]
            for kk in pos_by_gene.get(g, ()):
                cv_pop.append((cl_of_gene[g], mid_percentile(pv, kk), (pv > pv[kk]).sum() + (pv == pv[kk]).sum() <= 10))
    def summarize(rows):
        d = pd.DataFrame(rows, columns=["cluster", "pct", "top10"])
        return {"n": int(len(d)), "mpr": float(d["pct"].mean()), "mpr_cluster_balanced": float(d.groupby("cluster")["pct"].mean().mean()),
                "top10": float(d["top10"].mean())}
    cv_summary = {str(C): summarize(r) for C, r in cv.items() if r}
    best_C = min(cv_summary, key=lambda c: cv_summary[c]["mpr_cluster_balanced"])
    report = {"cv_by_C": cv_summary, "popularity_only_cv": summarize(cv_pop), "best_C": float(best_C),
              "n_dev_genes": len(dev_genes), "n_clusters": len(uniq_clusters), "features": names}

    # final fit on all dev
    pop, contra = priors_for(set(uniq_clusters))
    Xall, yall, gall = design(dev_genes, pop, contra)
    npos_cl = {}
    for g in dev_genes:
        npos_cl[cl_of_gene[g]] = npos_cl.get(cl_of_gene[g], 0) + len(pos_by_gene.get(g, ()))
    wpos = np.zeros_like(yall)
    row = 0
    for g in dev_genes:
        for kk in pos_by_gene.get(g, ()):
            wpos[row + len(item_index) * 0 + kk] = 1.0 / max(1, npos_cl[cl_of_gene[g]])
        row += len(item_index)
    sc = StandardScaler().fit(Xall)
    w = np.where(yall > 0, wpos, 10.0 * len(uniq_clusters) / max(1, (yall == 0).sum()))
    clf = LogisticRegression(C=float(best_C), max_iter=5000).fit(sc.transform(Xall), yall, sample_weight=w)
    coefs = pd.DataFrame({"feature": names, "coef_standardised": clf.coef_[0]})
    coefs.to_csv(out / "coefficients.csv", index=False)
    json.dump({"names": names, "mean": sc.mean_.tolist(), "scale": sc.scale_.tolist(), "coef": clf.coef_[0].tolist(),
               "intercept": float(clf.intercept_[0]), "best_C": float(best_C)}, open(out / "model_params.json", "w"), indent=1)

    # score the whole universe
    genes_out = sorted(universe_all | set(pop.cluster_of))
    inv = {i: c for c, i in item_index.items()}
    # canonical ids of equivalence groups are not library ids: write every member of the group with the group's score
    members_of: dict[str, list[str]] = {}
    for iid, gid in canon.map.items():
        members_of.setdefault(gid, []).append(iid)
    keep = int(cfg.get("max_listed_per_gene", 0))
    rows = []
    for g in genes_out:
        M = gene_matrix(g, methods, pop, contra, adj)
        s = clf.decision_function(sc.transform(M))
        order = np.argsort(-s)
        if keep:
            order = order[:keep]
        frame = pd.DataFrame({"gene": g, "canon": [inv[i] for i in order], "score": s[order]})
        frame["intervention_id"] = frame["canon"].map(lambda c: members_of.get(c, [c]))
        rows.append(frame.explode("intervention_id")[["gene", "intervention_id", "score"]])
    res = pd.concat(rows, ignore_index=True)
    res.to_csv(out / "scores_long.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    (out / "universe_genes.txt").write_text("\n".join(genes_out) + "\n", encoding="utf-8")
    (out / "scope.json").write_text(json.dumps({"genes_file": "universe_genes.txt", "libraries": cfg["libraries"],
                                                "mechanism_classes": ["stacked"], "notes": "combined ranker trained on dev only"}, indent=2),
                                   encoding="utf-8")
    report["in_sample_dev"] = {"note": "final model, dev positives, all items", "mpr": None}
    (out / "cv_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    frozen = {"config": cfg, "files": {p.name: sha256(p) for p in (out / "scores_long.csv.gz", out / "scope.json",
                                                                    out / "universe_genes.txt", out / "coefficients.csv")},
              "inputs": {m["name"]: sha256(Path(m["scores"])) for m in cfg["methods"]}}
    (out / "STACK_FROZEN.json").write_text(json.dumps(frozen, indent=2), encoding="utf-8")
    print(json.dumps({k: report[k] for k in ("cv_by_C", "popularity_only_cv", "best_C")}, indent=2))
    print(coefs.to_string(index=False))


if __name__ == "__main__":
    main()
