#!/usr/bin/env python3
"""Layer-split safety-constrained ordinal and sparse-aware combined ranker (stack_v6).

Upgrades over stack_v4.py:
1. Supports per-layer feature extraction (`layer_prefixes` on `layer_scores_long.csv.gz`) so high-precision
   biochemical supply (`M3`) and direct target (`T1a`/`T2`) signals are weighted independently from broader
   upstream inhibitors (`M1`/`M2`), cascades (`T3`), and exploratory transcriptional signatures (`TX1`/`TX2`),
   and organic cofactor/bypass nutrients are weighted independently from divalent metal keyword matches.
2. Supports optional per-feature `upper_bound` box constraints so exploratory transcriptional or metal-keyword
   channels cannot outrank direct biochemical supply or pharmacological chaperones.
3. Fixes Defect 16 by expanding the 8-fold cluster-grouped regularization grid (`C_grid` down to 0.01,
   `lambda_safe_grid` from 0.5 to 3.0).
4. Fixes Defect 44 by writing EVERY non-zero gene-specific prediction (`abs(s_specific) > 1e-9`) without
   truncation in both `scores_gene_specific.csv.gz` and `scores_long.csv.gz`, capping only the pure-popularity
   background (`abs(s_specific) <= 1e-9`) at `max_prior_only_per_gene` (default 120) in `scores_long.csv.gz`.
5. Enforces `paths_v6.assert_not_used_block` on all training truth inputs so used blocks C and D can never be read.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v3" / "benchmark" / "harness"))
sys.path.insert(0, str(REPO / "repurposing_v6" / "shared"))

import io_v6  # noqa: E402
import paths_v6  # noqa: E402
import score as S  # noqa: E402

POS_LABELS = S.POS_LABELS
CONTRA_LABELS = ("contraindicated",)


def resolve_path(p: str) -> Path:
    path = Path(p)
    return path if path.is_absolute() else (REPO / path).resolve()


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


class SparseMethodFeatures:
    """Zero-anchored excess-over-unlisted features for a scoring method or layer group."""

    def __init__(self, spec: dict, lib_ids: set[str], canon: S.Canon, item_index: dict[str, int]):
        self.name = spec["name"]
        scope_path = resolve_path(spec["scope"])
        scores_path = resolve_path(spec["scores"])
        self.scores_path = scores_path
        scope = json.loads(scope_path.read_text(encoding="utf-8"))
        self.unlisted = scope.get("unlisted_score")
        self.drop_zero_score = bool(spec.get("drop_nonpositive_when_no_unlisted", False))
        self.upper_bound = float(spec["upper_bound"]) if spec.get("upper_bound") is not None else None
        self.layer_prefixes: tuple[str, ...] | None = (
            tuple(spec["layer_prefixes"]) if spec.get("layer_prefixes") else None
        )
        gf = (scope_path.parent / scope["genes_file"]).resolve()
        self.universe = {ln.strip() for ln in gf.read_text(encoding="utf-8").splitlines() if ln.strip()}

        usecols = ["gene", "intervention_id", "score"]
        if self.layer_prefixes is not None:
            usecols.append("layer")
        df = S.read_table(scores_path, usecols=usecols)
        df = df[df["intervention_id"].isin(lib_ids)].copy()
        if self.layer_prefixes is not None:
            mask = np.zeros(len(df), dtype=bool)
            lay = df["layer"].astype(str)
            for pfx in self.layer_prefixes:
                mask |= lay.str.startswith(pfx).to_numpy()
            df = df[mask].copy()
        df["score"] = pd.to_numeric(df["score"], errors="coerce")
        df = df.dropna(subset=["score"])
        if self.drop_zero_score and self.unlisted is None:
            df = df[df["score"] > 0.0]
        df["c"] = df["intervention_id"].map(canon)
        # Aggregate per (gene, canonical_group): positive max if any positive else min negative
        pos_df = df[df["score"] >= 0.0].groupby(["gene", "c"], as_index=False)["score"].max()
        neg_df = df[df["score"] < 0.0].groupby(["gene", "c"], as_index=False)["score"].min()
        if len(pos_df) and len(neg_df):
            pos_keys = set(zip(pos_df["gene"], pos_df["c"]))
            neg_only = neg_df[~neg_df.apply(lambda r: (r["gene"], r["c"]) in pos_keys, axis=1)]
            agg = pd.concat([pos_df, neg_only], ignore_index=True)
        elif len(pos_df):
            agg = pos_df
        else:
            agg = neg_df

        agg["i"] = agg["c"].map(item_index)
        self.by_gene = {
            g: (sub["i"].to_numpy(dtype=np.int64), sub["score"].to_numpy(dtype=np.float64))
            for g, sub in agg.groupby("gene", sort=True)
        }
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
    """Direction-resolved reaction adjacency features per (gene, canon_item), with v6 leaving-group/degradative fixes."""

    COLS = ("adj_product", "adj_cofactor_transport", "adj_substrate_only", "adj_pathway_substrate", "adj_unsigned_only")

    def __init__(
        self,
        path: Path,
        id_col: str,
        lib_ids: set[str],
        canon: S.Canon,
        item_index: dict[str, int],
        byprod_tids: set[str],
        degrad_genes: frozenset[str],
    ):
        df = S.read_table(path)
        df = df[df[id_col].isin(lib_ids)].copy()
        df["c"] = df[id_col].map(canon)
        for c in self.COLS:
            df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0.0)
        if byprod_tids:
            bp_mask = df[id_col].isin(byprod_tids)
            df.loc[bp_mask, "adj_product"] = 0.0
            df.loc[bp_mask, "adj_cofactor_transport"] = 0.0
        if degrad_genes:
            dg_mask = df["gene"].isin(degrad_genes)
            df.loc[dg_mask, "adj_product"] = 0.0
        agg = df.groupby(["gene", "c"], as_index=False)[list(self.COLS)].max()
        has_pos_role = (agg["adj_product"] > 0) | (agg["adj_cofactor_transport"] > 0)
        agg.loc[has_pos_role, "adj_substrate_only"] = 0.0
        agg.loc[has_pos_role, "adj_pathway_substrate"] = 0.0
        agg["i"] = agg["c"].map(item_index)
        self.L = len(item_index)
        self.by_gene: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        for g, sub in agg.groupby("gene", sort=True):
            self.by_gene[g] = (sub["i"].to_numpy(dtype=np.int64), sub[list(self.COLS)].to_numpy(dtype=np.float64))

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
        pairs = sorted({(cl, canon(i)) for cl, i in zip(t["cluster_id"], t["intervention_id"]) if canon(i) in self.pos})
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
    names: list[str] = []
    bounds: list[tuple[float | None, float | None]] = []
    for m in methods:
        names.append(f"{m.name}:excess_pos")
        bounds.append((0.0, m.upper_bound))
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

            if len(pos_idx) > 0 and len(unl_idx) > 0:
                sp = s[pos_idx][:, None]
                su = s[unl_idx][None, :]
                diff = su - sp
                scale = wp / len(unl_idx)
                total_loss += float(_log1pexp(diff).sum()) * scale
                sig = _sigmoid(diff) * scale
                grad += (sig.sum(axis=0) @ X[unl_idx]) - (sig.sum(axis=1) @ X[pos_idx])

            if len(pos_idx) > 0 and len(con_idx) > 0 and lambda_safe > 0.0:
                sp = s[pos_idx][:, None]
                sc = s[con_idx][None, :]
                diff = sc - sp
                scale = lambda_safe * (0.5 * (wp + wc)) / (len(pos_idx) * len(con_idx))
                total_loss += float(_log1pexp(diff).sum()) * scale
                sig = _sigmoid(diff) * scale
                grad += (sig.sum(axis=0) @ X[con_idx]) - (sig.sum(axis=1) @ X[pos_idx])

            if len(con_idx) > 0 and len(unl_idx) > 0 and lambda_contra > 0.0:
                sc = s[con_idx][:, None]
                su = s[unl_idx][None, :]
                diff = sc - su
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


def run_stack(config_path: str | Path, out_dir: str | Path) -> dict:
    import curation_v6 as cur

    cfg_p = resolve_path(str(config_path))
    cfg = json.loads(cfg_p.read_text(encoding="utf-8"))
    out = paths_v6.check_writable(resolve_path(str(out_dir)))
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(cfg.get("seed", 20261201))

    for tp in cfg["dev_truth"]:
        paths_v6.assert_not_used_block(resolve_path(tp))

    libdir = resolve_path(cfg["library_dir"])
    id_col = cfg.get("library_id_col", "therapeutic_id")
    lib_ids: set[str] = set()
    byprod_tids: set[str] = set()
    for lib in cfg["libraries"]:
        df_l = S.read_table(libdir / f"{lib}.csv")
        lib_ids |= set(df_l[id_col])
        if "chebi_id" in df_l.columns:
            for tid, ch in zip(df_l[id_col], df_l["chebi_id"]):
                if ch and any(tok.strip() in cur.BY_PRODUCT_CHEBI for tok in str(ch).split(";")):
                    byprod_tids.add(tid)

    eq_file = cfg.get("equivalence_file", "equivalence_v4.csv")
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
            cfg.get("signed_adjacency_id_col", "therapeutic_id"),
            lib_ids,
            canon,
            item_index,
            byprod_tids=byprod_tids,
            degrad_genes=cur.DEGRADATIVE_GENES,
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

    C_grid = [float(x) for x in cfg.get("C_grid", [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0])]
    safe_grid = [float(x) for x in cfg.get("lambda_safe_grid", [0.5, 1.0, 3.0])]
    contra_ratio = float(cfg.get("lambda_contra_ratio", 0.5))

    def priors_for(train_clusters: set[str]) -> tuple[ScaledPriors, ScaledPriors]:
        sub = dev[dev["cluster_id"].isin(train_clusters)]
        return ScaledPriors(sub, canon, POS_LABELS), ScaledPriors(sub, canon, CONTRA_LABELS)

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
        "weight": np.round(w_final, 6),
        "bound_lo": [b[0] if b[0] is not None else "-inf" for b in bounds],
        "bound_hi": [b[1] if b[1] is not None else "+inf" for b in bounds],
    })
    io_v6.write_csv(out / "coefficients.csv", coefs)

    w_specific = w_final.copy()
    for i, nm in enumerate(names):
        if nm.startswith("prior:"):
            w_specific[i] = 0.0

    if cfg.get("score_universe_file"):
        suf = resolve_path(cfg["score_universe_file"])
        genes_out = sorted({ln.strip() for ln in suf.read_text(encoding="utf-8").splitlines() if ln.strip()} | set(pop_all.cluster_of))
    else:
        genes_out = sorted(universe_all | set(pop_all.cluster_of))

    inv = {i: c for c, i in item_index.items()}
    members_of: dict[str, list[str]] = {}
    for iid, gid in sorted(canon.map.items()):
        members_of.setdefault(gid, []).append(iid)
    prior_cap = int(cfg.get("max_prior_only_per_gene", 120))

    total_rows = []
    spec_rows = []
    for g in genes_out:
        M = build_gene_matrix(g, methods, sadj, pop_all, contra_all)
        s_spec = np.round(M @ w_specific, 6)
        s_tot = np.round(M @ w_final, 6)

        # 1. Gene-specific predictions: ZERO truncation (Defect 44 fix)
        sp_pos = np.flatnonzero(s_spec > 1e-9)
        sp_neg = np.flatnonzero(s_spec < -1e-9)
        if len(sp_pos) > 0 or len(sp_neg) > 0:
            sp_order = np.concatenate([
                sp_pos[np.argsort(-s_spec[sp_pos], kind="mergesort")],
                sp_neg[np.argsort(s_spec[sp_neg], kind="mergesort")],
            ])
            f_spec = pd.DataFrame({"gene": g, "canon": [inv[i] for i in sp_order], "score": s_spec[sp_order]})
            f_spec["intervention_id"] = f_spec["canon"].map(lambda c: members_of.get(c, [c]))
            spec_rows.append(f_spec.explode("intervention_id")[["gene", "intervention_id", "score"]])

        # 2. Combined (gene-specific + prior): keep ALL gene-specific non-zero items plus top `prior_cap` prior-only items
        has_spec = np.abs(s_spec) > 1e-9
        tot_pos_spec = np.flatnonzero((s_tot > 1e-9) & has_spec)
        tot_pos_prior = np.flatnonzero((s_tot > 1e-9) & (~has_spec))
        if prior_cap and len(tot_pos_prior) > prior_cap:
            tot_pos_prior = tot_pos_prior[np.argsort(-s_tot[tot_pos_prior], kind="mergesort")[:prior_cap]]
        tot_pos = np.concatenate([tot_pos_spec, tot_pos_prior])
        if len(tot_pos) > 0:
            tot_pos = tot_pos[np.argsort(-s_tot[tot_pos], kind="mergesort")]

        tot_neg_spec = np.flatnonzero((s_tot < -1e-9) & has_spec)
        tot_neg_prior = np.flatnonzero((s_tot < -1e-9) & (~has_spec))
        if prior_cap and len(tot_neg_prior) > prior_cap:
            tot_neg_prior = tot_neg_prior[np.argsort(s_tot[tot_neg_prior], kind="mergesort")[:prior_cap]]
        tot_neg = np.concatenate([tot_neg_spec, tot_neg_prior])
        if len(tot_neg) > 0:
            tot_neg = tot_neg[np.argsort(s_tot[tot_neg], kind="mergesort")]

        if len(tot_pos) > 0 or len(tot_neg) > 0:
            tot_order = np.concatenate([tot_pos, tot_neg])
            f_tot = pd.DataFrame({"gene": g, "canon": [inv[i] for i in tot_order], "score": s_tot[tot_order]})
            f_tot["intervention_id"] = f_tot["canon"].map(lambda c: members_of.get(c, [c]))
            total_rows.append(f_tot.explode("intervention_id")[["gene", "intervention_id", "score"]])

    df_tot_out = pd.concat(total_rows, ignore_index=True) if total_rows else pd.DataFrame(columns=["gene", "intervention_id", "score"])
    df_spec_out = pd.concat(spec_rows, ignore_index=True) if spec_rows else pd.DataFrame(columns=["gene", "intervention_id", "score"])
    io_v6.write_csv(out / "scores_long.csv.gz", df_tot_out)
    io_v6.write_csv(out / "scores_gene_specific.csv.gz", df_spec_out)
    io_v6.write_lines(out / "universe_genes.txt", genes_out)
    io_v6.write_json(
        out / "scope.json",
        {
            "genes_file": "universe_genes.txt",
            "libraries": cfg["libraries"],
            "unlisted_score": 0.0,
            "mechanism_classes": ["stacked_v6_layer_split_ordinal_safety"],
            "notes": "Layer-split safety-constrained ordinal pairwise ranker with zero-anchored sparse features and untruncated gene-specific predictions (unlisted_score = 0.0).",
        },
    )

    report = {
        "best_key": best_key,
        "best_cv": best,
        "cv_grid": cv_results,
        "n_train_genes": len(train_genes),
        "n_clusters": len(uniq_clusters),
        "features": names,
    }
    io_v6.write_json(out / "cv_report.json", report)
    frozen = {
        "config": cfg,
        "files": {
            p.name: sha256(p)
            for p in (
                out / "scores_long.csv.gz",
                out / "scores_gene_specific.csv.gz",
                out / "scope.json",
                out / "universe_genes.txt",
                out / "coefficients.csv",
            )
        },
        "inputs": {m.name: sha256(m.scores_path) for m in methods},
    }
    io_v6.write_json(out / "STACK_V6_FROZEN.json", frozen)
    return {"best_key": best_key, "best_cv": best, "coefficients": coefs.to_dict("records")}


def main() -> None:
    res = run_stack(sys.argv[1], sys.argv[2])
    print(json.dumps({"best_key": res["best_key"], "best_cv": res["best_cv"]}, indent=2))
    print(pd.DataFrame(res["coefficients"]).to_string(index=False))


if __name__ == "__main__":
    main()
