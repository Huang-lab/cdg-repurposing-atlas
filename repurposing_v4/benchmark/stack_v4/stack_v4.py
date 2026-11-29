#!/usr/bin/env python3
"""Safety-constrained ordinal and sparse-aware combined ranker (stack_v4).

Fixes two core mathematical flaws of repurposing_v3's stack.py:
1. Replaces unconstrained binary logistic regression (which learned a positive weight on prior:contraindicated
   and boosted reaction substrates via unsigned adjacency) with an exact box-constrained ordinal pairwise
   ranking objective: positive > unlabelled > contraindicated/no_benefit.
2. Replaces global StandardScaler on sparse method features (which turned tiny negative noise into huge
   penalties on sparse bypass hits) with zero-anchored [0, 1] excess-over-unlisted encoding and non-negative
   monotonic bounds on validated mechanistic scores.

Usage:
    python -I stack_v4.py <config.json> <out_dir>

All paths in config.json may be relative to the repository root.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "repurposing_v3" / "benchmark" / "harness"))
import score as S  # noqa: E402

POS_LABELS = S.POS_LABELS
CONTRA_LABELS = ("contraindicated",)


def resolve_path(p: str) -> Path:
    path = Path(p)
    return path if path.is_absolute() else (REPO / path).resolve()


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


class SparseMethodFeatures:
    """Zero-anchored excess-over-unlisted features for a scoring method (no global mean-centering).

    Returns (L, 2) float64 array per gene:
      col 0: excess_pos in [0, 1] (0 when unlisted or below unlisted_score; approaches 1 at rank 1)
      col 1: excess_neg in [0, 1] (0 when unlisted or above unlisted_score; >0 only for explicit negative scores)
    """

    def __init__(self, spec: dict, lib_ids: set[str], canon: S.Canon, item_index: dict[str, int]):
        self.name = spec["name"]
        scope_path = resolve_path(spec["scope"])
        scores_path = resolve_path(spec["scores"])
        self.scores_path = scores_path
        scope = json.loads(scope_path.read_text(encoding="utf-8"))
        self.unlisted = scope.get("unlisted_score")
        self.drop_zero_score = bool(spec.get("drop_nonpositive_when_no_unlisted", False))
        gf = (scope_path.parent / scope["genes_file"]).resolve()
        self.universe = {ln.strip() for ln in gf.read_text(encoding="utf-8").splitlines() if ln.strip()}
        df = S.read_table(scores_path, usecols=["gene", "intervention_id", "score"])
        df = df[df["intervention_id"].isin(lib_ids)].copy()
        df["score"] = pd.to_numeric(df["score"], errors="coerce")
        df = df.dropna(subset=["score"])
        if self.drop_zero_score and self.unlisted is None:
            df = df[df["score"] > 0.0]
        df["c"] = df["intervention_id"].map(canon)
        df = df.groupby(["gene", "c"], as_index=False)["score"].max()
        df["i"] = df["c"].map(item_index)
        self.by_gene = {g: (sub["i"].to_numpy(), sub["score"].to_numpy()) for g, sub in df.groupby("gene")}
        self.L = len(item_index)

    def feats(self, gene: str) -> np.ndarray:
        L = self.L
        out = np.zeros((L, 2), dtype=np.float64)
        entry = self.by_gene.get(gene)
        if entry is None or len(entry[0]) == 0:
            return out
        idx, sc = entry
        n_listed = len(idx)
        n_unl = L - n_listed
        u = self.unlisted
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

        if pct_unl > 1e-9:
            ex_pos = np.clip((pct_unl - pct_listed) / pct_unl, 0.0, 1.0)
            out[idx, 0] = ex_pos
        if (1.0 - pct_unl) > 1e-9:
            ex_neg = np.clip((pct_listed - pct_unl) / (1.0 - pct_unl), 0.0, 1.0)
            out[idx, 1] = ex_neg
        return out


class SignedAdjacency:
    """Direction-resolved reaction adjacency features per (gene, canon_item).

    Columns returned per gene (L, 5):
      0: adj_product             (>= 0 bound)
      1: adj_cofactor_transport  (>= 0 bound)
      2: adj_substrate_only      (<= 0 bound)
      3: adj_pathway_substrate   (<= 0 bound)
      4: adj_unsigned_only       ([-0.5, 0.5] bound)
    """

    COLS = ("adj_product", "adj_cofactor_transport", "adj_substrate_only", "adj_pathway_substrate", "adj_unsigned_only")

    def __init__(self, path: Path, id_col: str, lib_ids: set[str], canon: S.Canon, item_index: dict[str, int]):
        df = S.read_table(path)
        df = df[df[id_col].isin(lib_ids)].copy()
        df["c"] = df[id_col].map(canon)
        for c in self.COLS:
            df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0.0)
        agg = df.groupby(["gene", "c"], as_index=False)[list(self.COLS)].max()
        # If a canonical group is BOTH substrate and product/cofactor, clear substrate_only flags
        has_pos_role = (agg["adj_product"] > 0) | (agg["adj_cofactor_transport"] > 0)
        agg.loc[has_pos_role, "adj_substrate_only"] = 0.0
        agg.loc[has_pos_role, "adj_pathway_substrate"] = 0.0
        agg["i"] = agg["c"].map(item_index)
        self.L = len(item_index)
        self.by_gene: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        for g, sub in agg.groupby("gene"):
            self.by_gene[g] = (sub["i"].to_numpy(), sub[list(self.COLS)].to_numpy(dtype=np.float64))

    def feats(self, gene: str) -> np.ndarray:
        out = np.zeros((self.L, len(self.COLS)), dtype=np.float64)
        entry = self.by_gene.get(gene)
        if entry is not None:
            idx, vals = entry
            out[idx] = vals
        return out


class ScaledPriors:
    """Leave-own-cluster-out popularity and contraindication priors scaled to [0, 1]."""

    def __init__(self, truth: pd.DataFrame, canon: S.Canon, labels: tuple[str, ...]):
        self.pos = {i: k for k, i in enumerate(canon.ids)}
        self.L = len(canon.ids)
        t = truth[truth["label"].isin(labels)]
        self.cluster_of = dict(zip(truth["gene"], truth["cluster_id"]))
        pairs = {(cl, canon(i)) for cl, i in zip(t["cluster_id"], t["intervention_id"]) if canon(i) in self.pos}
        self.base = np.zeros(self.L, dtype=np.float64)
        self.by_cluster: dict[str, list[int]] = {}
        for cl, c in pairs:
            k = self.pos[c]
            self.base[k] += 1.0
            self.by_cluster.setdefault(cl, []).append(k)
        self.scale = max(float(np.log1p(self.base.max())), 1.0)

    def vector(self, gene: str) -> np.ndarray:
        v = self.base.copy()
        for k in self.by_cluster.get(self.cluster_of.get(gene, gene), ()):
            v[k] = max(0.0, v[k] - 1.0)
        return np.log1p(v) / self.scale


def build_gene_matrix(
    gene: str,
    methods: list[SparseMethodFeatures],
    sadj: SignedAdjacency | None,
    pop: ScaledPriors,
    contra: ScaledPriors,
) -> np.ndarray:
    cols = [m.feats(gene) for m in methods]
    if sadj is not None:
        cols.append(sadj.feats(gene))
    cols.append(pop.vector(gene)[:, None])
    cols.append(contra.vector(gene)[:, None])
    return np.hstack(cols)


def feature_spec(
    methods: list[SparseMethodFeatures],
    has_sadj: bool,
    prior_pop_max: float | None = None,
) -> tuple[list[str], list[tuple[float | None, float | None]]]:
    """Return ordered feature names and monotonic box bounds (lo, hi) for L-BFGS-B."""
    names: list[str] = []
    bounds: list[tuple[float | None, float | None]] = []
    for m in methods:
        names.append(f"{m.name}:excess_pos")
        bounds.append((0.0, None))
        names.append(f"{m.name}:excess_neg")
        bounds.append((None, 0.0))
    if has_sadj:
        names.extend([
            "sadj:product",
            "sadj:cofactor_transport",
            "sadj:substrate_only",
            "sadj:pathway_substrate",
            "sadj:unsigned_only",
        ])
        bounds.extend([
            (0.0, None),
            (0.0, None),
            (None, 0.0),
            (None, 0.0),
            (-0.5, 0.5),
        ])
    names.extend(["prior:popularity", "prior:contraindicated"])
    bounds.extend([(0.0, prior_pop_max), (None, 0.0)])
    return names, bounds


def _log1pexp(z: np.ndarray) -> np.ndarray:
    return np.where(z > 0, z + np.log1p(np.exp(-z)), np.log1p(np.exp(z)))


def _sigmoid(z: np.ndarray) -> np.ndarray:
    return np.where(z >= 0, 1.0 / (1.0 + np.exp(-z)), np.exp(z) / (1.0 + np.exp(z)))


def fit_ordinal_ranker(
    gene_blocks: list[dict],
    bounds: list[tuple[float | None, float | None]],
    C: float,
    lambda_safe: float,
    lambda_contra: float,
) -> np.ndarray:
    """Fit exact pairwise ordinal RankNet (pos > unl > contra) with box constraints and L2 regularization."""
    p = gene_blocks[0]["X"].shape[1]

    def loss_and_grad(w: np.ndarray) -> tuple[float, np.ndarray]:
        total_loss = 0.5 * float(np.dot(w, w)) / C
        grad = w / C
        for b in gene_blocks:
            X = b["X"]
            s = X @ w
            pos_idx = b["pos"]
            con_idx = b["con"]
            unl_idx = b["unl"]
            wp = b["w_pos"]
            wc = b["w_con"]

            # 1. Pos > Unlabelled
            if len(pos_idx) > 0 and len(unl_idx) > 0:
                sp = s[pos_idx][:, None]  # (P, 1)
                su = s[unl_idx][None, :]  # (1, U)
                diff = su - sp  # want sp > su -> minimize log(1 + exp(su - sp))
                scale = wp / len(unl_idx)
                total_loss += float(_log1pexp(diff).sum()) * scale
                sig = _sigmoid(diff) * scale  # (P, U)
                grad += (sig.sum(axis=0) @ X[unl_idx]) - (sig.sum(axis=1) @ X[pos_idx])

            # 2. Pos > Contraindicated
            if len(pos_idx) > 0 and len(con_idx) > 0 and lambda_safe > 0.0:
                sp = s[pos_idx][:, None]
                sc = s[con_idx][None, :]
                diff = sc - sp
                scale = lambda_safe * (0.5 * (wp + wc)) / (len(pos_idx) * len(con_idx))
                total_loss += float(_log1pexp(diff).sum()) * scale
                sig = _sigmoid(diff) * scale
                grad += (sig.sum(axis=0) @ X[con_idx]) - (sig.sum(axis=1) @ X[pos_idx])

            # 3. Unlabelled > Contraindicated (pushes contraindicated below neutral background!)
            if len(con_idx) > 0 and len(unl_idx) > 0 and lambda_contra > 0.0:
                sc = s[con_idx][:, None]  # (K, 1)
                su = s[unl_idx][None, :]  # (1, U)
                diff = sc - su  # want su > sc -> minimize log(1 + exp(sc - su))
                scale = lambda_contra * wc / len(unl_idx)
                total_loss += float(_log1pexp(diff).sum()) * scale
                sig = _sigmoid(diff) * scale
                grad += (sig.sum(axis=1) @ X[con_idx]) - (sig.sum(axis=0) @ X[unl_idx])

        return total_loss, grad

    w0 = np.zeros(p, dtype=np.float64)
    res = minimize(loss_and_grad, w0, jac=True, method="L-BFGS-B", bounds=bounds, options={"maxiter": 400, "ftol": 1e-10})
    return res.x


def mid_percentile(scores: np.ndarray, k: int) -> float:
    s = scores[k]
    n_gt = int((scores > s).sum())
    n_eq = int((scores == s).sum())
    return float((n_gt + 0.5 * n_eq) / len(scores))


def mann_whitney_auc(pos_pcts: list[float], con_pcts: list[float]) -> float:
    """Probability that a contraindicated pair has a higher (worse) percentile than a positive pair."""
    if not pos_pcts or not con_pcts:
        return 0.5
    p = np.asarray(pos_pcts)[:, None]
    c = np.asarray(con_pcts)[None, :]
    return float(((c > p).sum() + 0.5 * (c == p).sum()) / (len(pos_pcts) * len(con_pcts)))


def build_training_blocks(
    genes: list[str],
    cl_of_gene: dict[str, str],
    pos_by_gene: dict[str, list[int]],
    con_by_gene: dict[str, list[int]],
    methods: list[SparseMethodFeatures],
    sadj: SignedAdjacency | None,
    pop: ScaledPriors,
    contra: ScaledPriors,
    L: int,
) -> list[dict]:
    npos_cl: dict[str, int] = {}
    ncon_cl: dict[str, int] = {}
    for g in genes:
        cl = cl_of_gene[g]
        npos_cl[cl] = npos_cl.get(cl, 0) + len(pos_by_gene.get(g, ()))
        ncon_cl[cl] = ncon_cl.get(cl, 0) + len(con_by_gene.get(g, ()))

    all_idx = np.arange(L)
    blocks = []
    for g in genes:
        pos_i = np.array(pos_by_gene.get(g, ()), dtype=np.int64)
        con_i = np.array(con_by_gene.get(g, ()), dtype=np.int64)
        if len(pos_i) == 0 and len(con_i) == 0:
            continue
        used = np.zeros(L, dtype=bool)
        if len(pos_i):
            used[pos_i] = True
        if len(con_i):
            used[con_i] = True
        unl_i = all_idx[~used]
        cl = cl_of_gene[g]
        X = build_gene_matrix(g, methods, sadj, pop, contra)
        blocks.append({
            "gene": g,
            "cluster": cl,
            "X": X,
            "pos": pos_i,
            "con": con_i,
            "unl": unl_i,
            "w_pos": 1.0 / max(1, npos_cl.get(cl, 1)),
            "w_con": 1.0 / max(1, ncon_cl.get(cl, 1)),
        })
    return blocks


def main() -> None:
    cfg = json.loads(resolve_path(sys.argv[1]).read_text(encoding="utf-8"))
    out = resolve_path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(cfg.get("seed", 20261119))

    libdir = resolve_path(cfg["library_dir"])
    id_col = cfg.get("library_id_col", "intervention_id")
    lib_ids: set[str] = set()
    for lib in cfg["libraries"]:
        df_l = S.read_table(libdir / f"{lib}.csv")
        lib_ids |= set(df_l[id_col])
    eq_file = cfg.get("equivalence_file", "equivalence.csv")
    eq_path = libdir / eq_file
    if eq_path.exists():
        eq_df = S.read_table(eq_path)
        if id_col != "intervention_id" and id_col in eq_df.columns:
            eq_df = eq_df.rename(columns={id_col: "intervention_id"})
    else:
        eq_df = None
    canon = S.Canon(lib_ids, eq_df)
    item_index = {c: i for i, c in enumerate(canon.ids)}
    L = len(item_index)

    methods = [SparseMethodFeatures(m, lib_ids, canon, item_index) for m in cfg["methods"]]
    sadj = None
    if cfg.get("signed_adjacency"):
        sadj = SignedAdjacency(
            resolve_path(cfg["signed_adjacency"]),
            cfg.get("signed_adjacency_id_col", "v3_id"),
            lib_ids,
            canon,
            item_index,
        )
    prior_pop_max = cfg.get("prior_popularity_max_weight")
    prior_pop_max = float(prior_pop_max) if prior_pop_max is not None else None
    names, bounds = feature_spec(methods, sadj is not None, prior_pop_max=prior_pop_max)

    dev = S.load_truth([resolve_path(p) for p in cfg["dev_truth"]])
    universe_all = set().union(*[m.universe for m in methods])
    dev_cov = dev[dev["intervention_id"].isin(lib_ids) & dev["gene"].isin(universe_all)].copy()
    dev_cov["c"] = dev_cov["intervention_id"].map(canon)

    pos_t = dev_cov[dev_cov["label"].isin(POS_LABELS)]
    con_t = dev_cov[dev_cov["label"].isin(CONTRA_LABELS)]
    train_genes = sorted(set(pos_t["gene"]) | set(con_t["gene"]))
    clusters_map = dev.drop_duplicates("gene").set_index("gene")["cluster_id"].to_dict()
    cl_of_gene = {g: clusters_map.get(g, g) for g in train_genes}
    pos_by_gene = {g: sorted({item_index[c] for c in sub["c"]}) for g, sub in pos_t.groupby("gene")}
    con_by_gene = {g: sorted({item_index[c] for c in sub["c"]}) for g, sub in con_t.groupby("gene")}
    uniq_clusters = sorted(set(cl_of_gene.values()))

    folds_n = min(int(cfg.get("folds", 8)), len(uniq_clusters))
    perm = rng.permutation(len(uniq_clusters))
    fold_of_cluster = {uniq_clusters[i]: k % folds_n for k, i in enumerate(perm)}

    C_grid = [float(x) for x in cfg.get("C_grid", [0.1, 0.3, 1.0, 3.0, 10.0])]
    safe_grid = [float(x) for x in cfg.get("lambda_safe_grid", [1.0, 3.0])]
    contra_ratio = float(cfg.get("lambda_contra_ratio", 0.5))

    def priors_for(train_clusters: set[str]) -> tuple[ScaledPriors, ScaledPriors]:
        sub = dev[dev["cluster_id"].isin(train_clusters)]
        return ScaledPriors(sub, canon, POS_LABELS), ScaledPriors(sub, canon, CONTRA_LABELS)

    # Precompute fold matrices once for fast grid search
    fold_data = []
    for k in range(folds_n):
        test_cl = {c for c, f in fold_of_cluster.items() if f == k}
        train_cl = set(uniq_clusters) - test_cl
        pop, contra = priors_for(train_cl)
        tr_genes = [g for g in train_genes if cl_of_gene[g] in train_cl]
        te_genes = [g for g in train_genes if cl_of_gene[g] in test_cl]
        if not tr_genes or not te_genes:
            continue
        tr_blocks = build_training_blocks(tr_genes, cl_of_gene, pos_by_gene, con_by_gene, methods, sadj, pop, contra, L)
        te_X = {g: build_gene_matrix(g, methods, sadj, pop, contra) for g in te_genes}
        fold_data.append((tr_blocks, te_genes, te_X))

    cv_results: dict[str, dict] = {}
    for C in C_grid:
        for ls in safe_grid:
            pos_rows = []
            con_pcts = []
            for tr_blocks, te_genes, te_X in fold_data:
                w = fit_ordinal_ranker(tr_blocks, bounds, C=C, lambda_safe=ls, lambda_contra=ls * contra_ratio)
                for g in te_genes:
                    s = te_X[g] @ w
                    for kk in pos_by_gene.get(g, ()):
                        n_gt = int((s > s[kk]).sum())
                        n_eq = int((s == s[kk]).sum())
                        pos_rows.append((cl_of_gene[g], (n_gt + 0.5 * n_eq) / L, (n_gt + n_eq) <= 10))
                    for kk in con_by_gene.get(g, ()):
                        con_pcts.append(mid_percentile(s, kk))
            dfp = pd.DataFrame(pos_rows, columns=["cluster", "pct", "top10"])
            pos_pcts = dfp["pct"].tolist()
            safety_auc = mann_whitney_auc(pos_pcts, con_pcts)
            key = f"C={C},ls={ls}"
            cv_results[key] = {
                "C": C,
                "lambda_safe": ls,
                "n_pos": int(len(dfp)),
                "n_con": int(len(con_pcts)),
                "mpr": float(dfp["pct"].mean()),
                "mpr_cluster_balanced": float(dfp.groupby("cluster")["pct"].mean().mean()),
                "top10": float(dfp["top10"].mean()),
                "contra_mpr": float(np.mean(con_pcts)) if con_pcts else float("nan"),
                "safety_auc_con_gt_pos": safety_auc,
            }

    # Choose hyperparameters minimizing cluster-balanced MPR while rewarding safety separation when contraindicated pairs exist
    has_con = any(v["n_con"] >= 8 for v in cv_results.values())
    if has_con:
        safe_passing = [k for k, v in cv_results.items() if v["safety_auc_con_gt_pos"] >= 0.65]
        pool = safe_passing if safe_passing else list(cv_results.keys())
        best_key = min(pool, key=lambda k: cv_results[k]["mpr_cluster_balanced"] - 0.15 * cv_results[k]["safety_auc_con_gt_pos"])
    else:
        best_key = min(cv_results.keys(), key=lambda k: cv_results[k]["mpr_cluster_balanced"])

    best = cv_results[best_key]
    pop_all, contra_all = priors_for(set(uniq_clusters))
    all_blocks = build_training_blocks(train_genes, cl_of_gene, pos_by_gene, con_by_gene, methods, sadj, pop_all, contra_all, L)
    w_final = fit_ordinal_ranker(all_blocks, bounds, C=best["C"], lambda_safe=best["lambda_safe"], lambda_contra=best["lambda_safe"] * contra_ratio)

    coefs = pd.DataFrame({
        "feature": names,
        "weight": w_final,
        "bound_lo": [b[0] if b[0] is not None else "-inf" for b in bounds],
        "bound_hi": [b[1] if b[1] is not None else "+inf" for b in bounds],
    })
    coefs.to_csv(out / "coefficients.csv", index=False)

    # Pure gene-specific weight vector (zeroes out gene-agnostic priors)
    w_specific = w_final.copy()
    for i, nm in enumerate(names):
        if nm.startswith("prior:"):
            w_specific[i] = 0.0

    # Score full universe (or unbiased public Mendelian/druggable subset specified in score_universe_file)
    if cfg.get("score_universe_file"):
        suf = resolve_path(cfg["score_universe_file"])
        genes_out = sorted({ln.strip() for ln in suf.read_text(encoding="utf-8").splitlines() if ln.strip()} | set(pop_all.cluster_of))
    else:
        genes_out = sorted(universe_all | set(pop_all.cluster_of))
    inv = {i: c for c, i in item_index.items()}
    members_of: dict[str, list[str]] = {}
    for iid, gid in canon.map.items():
        members_of.setdefault(gid, []).append(iid)
    keep = int(cfg.get("max_listed_per_gene", 0))

    total_rows = []
    spec_rows = []
    for g in genes_out:
        M = build_gene_matrix(g, methods, sadj, pop_all, contra_all)
        for vec, bucket in ((w_final, total_rows), (w_specific, spec_rows)):
            s = np.round(M @ vec, 6)
            pos_nz = np.flatnonzero(s > 1e-9)
            neg_nz = np.flatnonzero(s < -1e-9)
            if len(pos_nz) == 0 and len(neg_nz) == 0:
                continue
            pos_order = pos_nz[np.argsort(-s[pos_nz], kind="mergesort")]
            if keep and len(pos_order) > keep:
                pos_order = pos_order[:keep]
            neg_order = neg_nz[np.argsort(s[neg_nz], kind="mergesort")]
            if keep and len(neg_order) > keep:
                neg_order = neg_order[:keep]
            order = np.concatenate([pos_order, neg_order])
            frame = pd.DataFrame({"gene": g, "canon": [inv[i] for i in order], "score": s[order]})
            frame["intervention_id"] = frame["canon"].map(lambda c: members_of.get(c, [c]))
            bucket.append(frame.explode("intervention_id")[["gene", "intervention_id", "score"]])

    pd.concat(total_rows, ignore_index=True).to_csv(out / "scores_long.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    pd.concat(spec_rows, ignore_index=True).to_csv(out / "scores_gene_specific.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    (out / "universe_genes.txt").write_text("\n".join(genes_out) + "\n", encoding="utf-8")
    (out / "scope.json").write_text(
        json.dumps({
            "genes_file": "universe_genes.txt",
            "libraries": cfg["libraries"],
            "unlisted_score": 0.0,
            "mechanism_classes": ["stacked_v4_ordinal_safety"],
            "notes": "Safety-constrained ordinal pairwise ranker with zero-anchored non-negative sparse method encoding (unlisted_score = 0.0).",
        }, indent=2) + "\n",
        encoding="utf-8",
    )

    report = {
        "best_key": best_key,
        "best_cv": best,
        "cv_grid": cv_results,
        "n_train_genes": len(train_genes),
        "n_clusters": len(uniq_clusters),
        "features": names,
    }
    (out / "cv_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    frozen = {
        "config": cfg,
        "files": {p.name: sha256(p) for p in (out / "scores_long.csv.gz", out / "scores_gene_specific.csv.gz", out / "scope.json", out / "universe_genes.txt", out / "coefficients.csv")},
        "inputs": {m.name: sha256(m.scores_path) for m in methods},
    }
    (out / "STACK_V4_FROZEN.json").write_text(json.dumps(frozen, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"best_key": best_key, "best_cv": best}, indent=2))
    print(coefs.to_string(index=False))


if __name__ == "__main__":
    main()
