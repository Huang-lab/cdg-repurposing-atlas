#!/usr/bin/env python3
"""Metrics, bootstrap intervals, baselines and the gate (PROTOCOL.md sections 6 to 8).

Functions are importable for the tests; running the file evaluates every strategy on both benchmark sets.
Outputs: results/benchmark_results.csv, results/gate_verdicts.csv, results/per_active_scores.csv, results/pmm2_indirect_descriptive.csv
Usage: .venv/bin/python -I scripts/metrics.py
"""
import math
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemlib as C  # noqa: E402
from prepare_ligands import mol_id_of  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEED = 20261119
N_BOOT = 10000
EF_FRACTIONS = (0.01, 0.05)
PROPS = ["heavy_atoms", "mw", "logp", "tpsa", "hbd", "hba", "rotb", "arom_rings", "charge"]


# ----------------------------------------------------------------------------------------------
# Core metric functions
# ----------------------------------------------------------------------------------------------


def group_zscores(scores):
    """z-scores of one group (index 0 is the active, the rest are its decoys) against the decoys of the group."""
    scores = np.asarray(scores, float)
    dec = scores[1:]
    sd = dec.std(ddof=1) if len(dec) > 1 else 0.0
    if not np.isfinite(sd) or sd == 0:
        return np.zeros_like(scores)
    return (scores - dec.mean()) / sd


def auroc_pooled(act_z, dec_z):
    """Mann-Whitney AUROC of the pooled active scores against the pooled decoy scores, ties count 0.5."""
    act_z = np.asarray(act_z, float)
    dec_sorted = np.sort(np.asarray(dec_z, float))
    left = np.searchsorted(dec_sorted, act_z, side="left")
    right = np.searchsorted(dec_sorted, act_z, side="right")
    return float(np.mean((left + 0.5 * (right - left)) / len(dec_sorted)))


def ef_pooled(act_z, dec_z, fraction):
    """Enrichment factor at a fraction of the pooled list, with ties broken at random in expectation."""
    act_z = np.asarray(act_z, float)
    dec_z = np.asarray(dec_z, float)
    n_act = len(act_z)
    n = n_act + len(dec_z)
    k = max(1, math.ceil(fraction * n))
    allv = np.sort(np.concatenate([act_z, dec_z]))
    greater = n - np.searchsorted(allv, act_z, side="right")  # strictly greater
    equal = np.searchsorted(allv, act_z, side="right") - np.searchsorted(allv, act_z, side="left")  # includes the active itself
    prob = np.clip((k - greater) / equal, 0.0, 1.0)
    return float((prob.sum() / n_act) / (k / n))


def metrics_from_groups(groups):
    """groups: list of arrays of z-scores, index 0 = active. Returns dict of pooled metrics."""
    act = np.array([g[0] for g in groups])
    dec = np.concatenate([g[1:] for g in groups])
    out = {"auroc": auroc_pooled(act, dec), "within_group_auc": float(np.mean([auroc_pooled([g[0]], g[1:]) for g in groups]))}
    for f in EF_FRACTIONS:
        out[f"ef{int(round(f * 100))}"] = ef_pooled(act, dec, f)
    return out


def _win_matrix(groups):
    """W[i, j] = number of decoys of group j that the active of group i beats (ties count 0.5), and the decoy count of each group."""
    n = len(groups)
    W = np.zeros((n, n))
    m = np.array([len(g) - 1 for g in groups], float)
    for j, g in enumerate(groups):
        dec = np.sort(g[1:])
        for i, gi in enumerate(groups):
            left = np.searchsorted(dec, gi[0], side="left")
            right = np.searchsorted(dec, gi[0], side="right")
            W[i, j] = left + 0.5 * (right - left)
    return W, m


def bootstrap_auroc(groups, cluster_ids=None, n_boot=N_BOOT, seed=SEED):
    """Percentile 95% interval of the pooled AUROC.

    Resamples groups (actives, each carrying its decoys) or whole clusters with replacement; a resample is a vector of multiplicities, and the pooled AUROC is
    (w' W w) / (sum_i w_i * sum_j w_j m_j), which equals the Mann-Whitney AUROC of the resampled pooled list.
    """
    rng = np.random.default_rng(seed)
    W, m = _win_matrix(groups)
    n = len(groups)
    if cluster_ids is None:
        draws = rng.integers(0, n, size=(n_boot, n))
        w = np.stack([np.bincount(d, minlength=n) for d in draws]).astype(float)
    else:
        uniq = sorted(set(cluster_ids))
        member = np.array([[1.0 if c == u else 0.0 for u in uniq] for c in cluster_ids])  # group x cluster
        draws = rng.integers(0, len(uniq), size=(n_boot, len(uniq)))
        cw = np.stack([np.bincount(d, minlength=len(uniq)) for d in draws]).astype(float)  # resample x cluster multiplicities
        w = cw @ member.T
    num = np.einsum("bi,ij,bj->b", w, W, w)
    den = w.sum(axis=1) * (w * m).sum(axis=1)
    vals = num / den
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(lo), float(hi)


def bootstrap(groups, cluster_ids=None, n_boot=N_BOOT, seed=SEED, n_boot_ef=2000):
    """Percentile 95% intervals of the pooled metrics. AUROC uses n_boot resamples, EF1% and EF5% use n_boot_ef resamples."""
    out = {"auroc": bootstrap_auroc(groups, cluster_ids, n_boot, seed)}
    rng = np.random.default_rng(seed + 1)
    n = len(groups)
    if cluster_ids is not None:
        uniq = sorted(set(cluster_ids))
        members = {c: [i for i, x in enumerate(cluster_ids) if x == c] for c in uniq}
    res = {"ef1": [], "ef5": []}
    for _ in range(min(n_boot, n_boot_ef)):
        if cluster_ids is None:
            idx = rng.integers(0, n, size=n)
        else:
            drawn = rng.integers(0, len(uniq), size=len(uniq))
            idx = [i for d in drawn for i in members[uniq[d]]]
        sample = [groups[i] for i in idx]
        act = np.array([g[0] for g in sample])
        dec = np.concatenate([g[1:] for g in sample])
        res["ef1"].append(ef_pooled(act, dec, 0.01))
        res["ef5"].append(ef_pooled(act, dec, 0.05))
    for k, v in res.items():
        lo, hi = np.percentile(v, [2.5, 97.5])
        out[k] = (float(lo), float(hi))
    return out


# ----------------------------------------------------------------------------------------------
# Data assembly
# ----------------------------------------------------------------------------------------------


def load_members():
    """One row per group member (active or decoy) with set, target, group id, cluster, role and molecule id."""
    act = pd.read_csv(os.path.join(ROOT, "benchmark", "actives.csv"), dtype=str)
    ext = pd.read_csv(os.path.join(ROOT, "benchmark", "external_actives.csv"), dtype=str)
    dec = pd.read_csv(os.path.join(ROOT, "benchmark", "decoys.csv"), dtype=str)
    cl = pd.read_csv(os.path.join(ROOT, "benchmark", "clusters.csv"), dtype=str).set_index("active_id")
    rows = []
    for _, r in act[act.role.isin(["pmm2_primary", "pmm2_secondary"])].iterrows():
        rows.append(("pmm2", "PMM2", r["active_id"], r["role"], cl.loc[r["active_id"], "cluster"], r["active_id"], r["smiles_standardized"], True, 0))
    for _, r in ext.iterrows():
        rows.append(("external", r["target"], r["ext_id"], r["role"], cl.loc[r["ext_id"], "cluster"], r["ext_id"], r["smiles_standardized"], True, 0))
    for _, r in dec.iterrows():
        aid = r["active_id"]
        role = cl.loc[aid, "role"]
        rows.append((r["benchmark_set"], r["target"], aid, role, cl.loc[aid, "cluster"], f"{aid}_d{int(r['decoy_rank'])}", r["smiles_standardized"], False, int(r["decoy_rank"])))
    m = pd.DataFrame(rows, columns=["set", "target", "group", "role", "cluster", "member", "smiles", "is_active", "rank"])
    m["mol_id"] = m.smiles.map(mol_id_of)
    return m


def add_properties(m):
    """Properties of every member. The SMILES in the benchmark files are already standardised, so they are parsed directly."""
    from rdkit import Chem

    cache = {}
    for smi in m.smiles.unique():
        mol = Chem.MolFromSmiles(smi)
        cache[smi] = C.properties(mol, C.ionize_ph74(mol))
    props = pd.DataFrame([cache[s] for s in m.smiles])
    return pd.concat([m.reset_index(drop=True), props[PROPS]], axis=1)


def docking_table(m):
    d = pd.read_csv(os.path.join(ROOT, "results", "docking_scores.tsv"), sep="\t", dtype={"mol_id": str})
    d["affinity"] = pd.to_numeric(d["affinity"], errors="coerce")
    return d


def strategy_scores(m, d, lig):
    """Wide table: one column per strategy for every group member (NaN where a strategy is not defined)."""
    out = m.copy()
    # docking: higher = better = minus affinity; a failure is the worst value of the receptor and is counted
    for strat, receptor_of in (("dock_site", lambda r: "PMM2_P1" if r["set"] == "pmm2" else r["target"]), ("dock_interface", lambda r: "PMM2_P2" if r["set"] == "pmm2" else None)):
        scores, fails = [], 0
        lookup = {(r.receptor, r.mol_id): (r.status, r.affinity) for r in d.itertuples()}
        # worst score of a receptor = minus the least negative affinity (a failed job is scored one unit below it)
        worst = {rec: float(-g[g.status == "ok"].affinity.max()) for rec, g in d.groupby("receptor") if (g.status == "ok").any()}
        for _, r in out.iterrows():
            rec = receptor_of(r)
            if rec is None:
                scores.append(np.nan)
                continue
            hit = lookup.get((rec, r["mol_id"]))
            if hit is None:
                scores.append(np.nan)  # not docked (for example, a job that has not run yet)
            elif hit[0] == "ok" and np.isfinite(hit[1]):
                scores.append(-hit[1])
            else:
                scores.append(worst.get(rec, 0.0) - 1.0)
                fails += 1
        out[strat] = scores
        out.attrs[f"fails_{strat}"] = fails
    # ligand based
    lig = lig.copy()
    lig["key"] = lig.set + "|" + lig.active_id + "|" + lig.mol_id + "|" + lig.is_active.astype(str)
    for strat in ["lig3d_lco", "lig2d_lco", "lig3d_loo", "lig2d_loo"]:
        sub = lig[lig.strategy == strat].set_index("key").score
        keys = out.set + "|" + out.group + "|" + out.mol_id + "|" + out.is_active.astype(str)
        out[strat] = keys.map(sub).to_numpy()
    # consensus: mean within-group percentile of S1 and S3 (leave-cluster-out)
    def pct(series_by_group):
        return series_by_group.rank(method="average") / len(series_by_group)

    s1 = out.groupby("group")["dock_site"].transform(pct)
    s3 = out.groupby("group")["lig3d_lco"].transform(pct)
    out["consensus"] = (s1 + s3) / 2.0
    # baselines
    for p in PROPS:
        out["prop_" + p] = out[p].astype(float)
    rng = np.random.default_rng(SEED)
    out["random"] = rng.random(len(out))
    return out


DEPTHS = (5, 10, 20, 30, 40, 50)


def groups_of(df, strategy, roles, max_rank=50):
    """List of z-score arrays (active first), cluster labels and group ids for the chosen roles, using decoys of rank <= max_rank."""
    gz, cl, ids = [], [], []
    sub = df[df.role.isin(roles) & (df["rank"] <= max_rank)]
    if sub.empty:
        return None, None, None
    for gid, g in sub.groupby("group", sort=True):
        g = g.sort_values("is_active", ascending=False)  # active first
        sc = g[strategy].to_numpy(float)
        if np.isnan(sc).any():
            return None, None, None
        gz.append(group_zscores(sc))
        cl.append(g["cluster"].iloc[0])
        ids.append(gid)
    return gz, cl, ids


def complete_depth(df, strategy, roles):
    """Largest decoy depth (5, 10, 20, 30, 40 or 50) for which every group has a score for every member; 0 if none."""
    best = 0
    for d in DEPTHS:
        gz, _, _ = groups_of(df, strategy, roles, d)
        if gz is None:
            break
        best = d
    return best


def evaluate(df, strategies, subsets, depth_of, n_boot=N_BOOT, boot_for=None):
    """depth_of(set, strategy, subset_name) -> decoy depth to use (0 = not evaluable).

    boot_for(set, strategy, subset_name) -> bool decides whether the two bootstraps are run; other rows get point estimates only.
    """
    rows = []
    for gset in ("pmm2", "external"):
        dset = df[df.set == gset]
        for strat in strategies:
            for sname, roles in subsets[gset].items():
                for depth in sorted(set(depth_of(gset, strat, sname))):
                    gz, cl, ids = groups_of(dset, strat, roles, depth) if depth else (None, None, None)
                    if gz is None:
                        rows.append({"set": gset, "strategy": strat, "subset": sname, "depth": depth, "status": "not_defined_or_incomplete"})
                        continue
                    met = metrics_from_groups(gz)
                    if boot_for is None or boot_for(gset, strat, sname):
                        bs = bootstrap(gz, None, n_boot)
                        bc = bootstrap(gz, cl, n_boot)
                    else:
                        nan2 = (float("nan"), float("nan"))
                        bs = {"auroc": nan2, "ef1": nan2, "ef5": nan2}
                        bc = {"auroc": nan2, "ef1": nan2, "ef5": nan2}
                    rows.append({"set": gset, "strategy": strat, "subset": sname, "depth": depth, "status": "ok", "n_actives": len(gz), "n_decoys": int(sum(len(g) - 1 for g in gz)), "n_clusters": len(set(cl)),
                                 "auroc": met["auroc"], "auroc_lo": bs["auroc"][0], "auroc_hi": bs["auroc"][1], "auroc_cluster_lo": bc["auroc"][0], "auroc_cluster_hi": bc["auroc"][1],
                                 "within_group_auc": met["within_group_auc"], "ef1": met["ef1"], "ef1_lo": bs["ef1"][0], "ef1_hi": bs["ef1"][1], "ef5": met["ef5"], "ef5_lo": bs["ef5"][0], "ef5_hi": bs["ef5"][1]})
    return pd.DataFrame(rows)


def best_property_baseline(df_set, roles, max_rank=50):
    """Best AUROC over the property baselines, in the direction that maximises it (optimistic by construction)."""
    best = (None, -1.0, None)
    for p in PROPS:
        for sign in (+1, -1):
            tmp = df_set.copy()
            tmp["_s"] = sign * tmp["prop_" + p].astype(float)
            gz, _, _ = groups_of(tmp, "_s", roles, max_rank)
            if gz is None:
                continue
            a = metrics_from_groups(gz)["auroc"]
            if a > best[1]:
                best = (p, a, "higher" if sign > 0 else "lower")
    return best


DOCKING = ("dock_site", "dock_interface", "consensus")


def gate(results, df, depth_gate):
    """Apply PROTOCOL.md section 8 to the primary subsets.

    Docking-based strategies use the largest decoy depth that is complete; ligand-based strategies use the docking depth, or 50 when no docking depth exists.
    A strategy whose docking is incomplete gets the verdict "incomplete" and is never counted as a pass or a fail.
    """
    rows = []
    cand = ["dock_site", "dock_interface", "lig3d_lco", "lig2d_lco", "consensus"]
    for strat in cand:
        rec = {"strategy": strat}
        ok_formal, ok_strict, ok_prop, incomplete = True, True, True, False
        for gset, roles in (("pmm2", ["pmm2_primary"]), ("external", ["external_primary"])):
            sub = results[(results.set == gset) & (results.strategy == strat) & (results.subset == "primary") & (results.status == "ok")]
            if strat in DOCKING:
                r = sub.sort_values("depth").tail(1)
            else:
                want = depth_gate[gset] or 50
                r = sub[sub.depth == want]
            if len(r) != 1:
                rec[f"{gset}_applies"] = False
                if strat == "dock_interface" and gset == "external":
                    pass  # no external analogue by protocol
                elif strat in DOCKING:
                    incomplete = True
                ok_formal = ok_strict = ok_prop = False
                continue
            r = r.iloc[0]
            depth = int(r.depth)
            bp = best_property_baseline(df[df.set == gset], roles, depth)
            rec.update({f"{gset}_depth": depth, f"{gset}_applies": True, f"{gset}_auroc": r.auroc, f"{gset}_auroc_lo": r.auroc_lo, f"{gset}_auroc_hi": r.auroc_hi, f"{gset}_ef5": r.ef5,
                        f"{gset}_ef1": r.ef1, f"{gset}_auroc_cluster_lo": r.auroc_cluster_lo, f"{gset}_auroc_cluster_hi": r.auroc_cluster_hi,
                        f"{gset}_best_property": f"{bp[0]} ({bp[2]})", f"{gset}_best_property_auroc": bp[1]})
            f = (r.auroc_lo > 0.5) and (r.ef5 >= 2.0)
            s_ = (r.auroc_cluster_lo > 0.5) and (r.ef5 >= 2.0)
            p = r.auroc > bp[1]
            rec[f"{gset}_formal_gate"], rec[f"{gset}_strict_gate"], rec[f"{gset}_beats_property_baseline"] = bool(f), bool(s_), bool(p)
            ok_formal &= bool(f)
            ok_strict &= bool(s_)
            ok_prop &= bool(p)
        if strat == "dock_interface":
            verdict = "not applicable to the external set (no analogue); descriptive only" if not incomplete else "incomplete (docking not finished); cannot pass the two-set gate"
        elif incomplete:
            verdict = "incomplete (docking not finished)"
        elif ok_formal and ok_strict and ok_prop:
            verdict = "validated"
        elif ok_formal:
            verdict = "formal pass only"
        else:
            verdict = "not validated"
        rec["verdict"] = verdict
        rows.append(rec)
    return pd.DataFrame(rows)


def main(results_dir=None, n_boot=N_BOOT):
    rdir = results_dir or os.path.join(ROOT, "results")
    m = add_properties(load_members())
    d = pd.read_csv(os.path.join(rdir, "docking_scores.tsv"), sep="\t", dtype={"mol_id": str})
    d["affinity"] = pd.to_numeric(d["affinity"], errors="coerce")
    lig = pd.read_csv(os.path.join(rdir, "ligand_scores.tsv"), sep="\t", dtype={"mol_id": str})
    df = strategy_scores(m, d, lig)
    strategies = ["dock_site", "dock_interface", "lig3d_lco", "lig2d_lco", "consensus", "lig3d_loo", "lig2d_loo", "random"] + ["prop_" + p for p in PROPS]
    subsets = {"pmm2": {"primary": ["pmm2_primary"], "primary_plus_secondary": ["pmm2_primary", "pmm2_secondary"]},
               "external": {"primary": ["external_primary"], "primary_plus_secondary": ["external_primary", "external_secondary"]}}
    # decoy depth: the largest depth complete for the site-docking strategy in each set (primary groups); the interface docking has its own depth
    depth_gate = {gset: complete_depth(df[df.set == gset], "dock_site", subsets[gset]["primary"]) for gset in ("pmm2", "external")}
    print("complete decoy depth of the site docking:", depth_gate, flush=True)

    def depth_of(gset, strat, sname):
        roles = subsets[gset][sname]
        if strat in ("dock_site", "consensus"):
            return [complete_depth(df[df.set == gset], strat, roles)]
        if strat == "dock_interface":
            return [complete_depth(df[df.set == gset], strat, roles)]
        # ligand-based strategies and baselines: at the docking depth and at the full 50
        return sorted({depth_gate[gset], 50}) if depth_gate[gset] else [50]

    # best single property per set (direction that maximises the AUROC of the primary subset at depth 50), added as a strategy with its own intervals
    best = {}
    for gset in ("pmm2", "external"):
        name, auc, direction = best_property_baseline(df[df.set == gset], subsets[gset]["primary"], 50)
        best[gset] = (name, direction, auc)
        sign = 1.0 if direction == "higher" else -1.0
        mask = df.set == gset
        df.loc[mask, "prop_best"] = sign * df.loc[mask, "prop_" + name].astype(float)
    strategies = strategies + ["prop_best"]
    BOOT = {"dock_site", "dock_interface", "lig3d_lco", "lig2d_lco", "consensus", "random", "prop_best"}

    def boot_for(gset, strat, sname):
        return strat in BOOT and sname == "primary"

    res = evaluate(df, strategies, subsets, depth_of, n_boot, boot_for)
    res["best_property_note"] = res.apply(lambda r: f"{best[r['set']][0]} ({best[r['set']][1]})" if r["strategy"] == "prop_best" else "", axis=1)
    res["docking_failures_in_strategy"] = res.strategy.map(lambda x: df.attrs.get(f"fails_{x}", np.nan))
    res.to_csv(os.path.join(rdir, "benchmark_results.csv"), index=False)
    ver = gate(res, df, depth_gate)
    ver.to_csv(os.path.join(rdir, "gate_verdicts.csv"), index=False)
    # per-active table at the docking depth
    rows = []
    for strat in ["dock_site", "dock_interface", "lig3d_lco", "lig2d_lco", "consensus", "lig3d_loo", "lig2d_loo"]:
        for gid, g in df.groupby("group"):
            gset = g["set"].iloc[0]
            g = g[g["rank"] <= max(depth_gate[gset], 5)]
            if g[strat].isna().any():
                continue
            g = g.sort_values("is_active", ascending=False)
            sc = g[strat].to_numpy(float)
            z = group_zscores(sc)
            rank = int((sc[1:] > sc[0]).sum() + 1)
            rows.append({"group": gid, "set": gset, "target": g["target"].iloc[0], "role": g["role"].iloc[0], "cluster": g["cluster"].iloc[0], "strategy": strat, "active_score": sc[0],
                         "n_decoys_used": len(sc) - 1, "rank_among_group": rank, "z": z[0]})
    pd.DataFrame(rows).to_csv(os.path.join(rdir, "per_active_scores.csv"), index=False)
    pd.set_option("display.width", 250)
    ok = res[res.status == "ok"]
    print(ok[["set", "strategy", "subset", "depth", "n_actives", "n_clusters", "auroc", "auroc_lo", "auroc_hi", "auroc_cluster_lo", "ef1", "ef5"]].round(3).to_string(index=False))
    print(ver.T.to_string())
    return res, ver, df


if __name__ == "__main__":
    main()
