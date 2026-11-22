"""Stage 2b: choose component weights on dev by leave-one-cluster-out (LOCO).

Reads results/score_components.csv.gz (every gene-item pair with any component), the dev truth files
(shared/truth_v2_dev.csv and shared/library_v2/truth_cdg33_mapped.csv; L_nutr rows only) and the
equivalence groups.
Percentiles follow the shared scorer: items of one equivalence group share the best score, the library has
the canonical size, unlisted items score 0 (scope.json unlisted_score), pct = (n_greater + 0.5 n_equal) / L.

Objective (fixed before tuning): J = MPR(positives) - 0.5 * (MPR(contraindicated) - 0.5), lower is better.
LOCO: for each disorder cluster, the grid point with the lowest J on the other clusters is applied to the
held-out cluster; the pooled held-out percentiles give the LOCO estimate.
The final weights are the grid point with the lowest J on all of dev (ties: the smallest total weight,
then the first in grid order).
Writes config/weights_tuned.json and results/tuning_report.json.
"""

from __future__ import annotations

import csv
import gzip
import itertools
import json
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import RESULTS, ROOT, SHARED  # noqa: E402
from score_v2 import COMPONENTS, DEFAULT_WEIGHTS, NEGATIVE  # noqa: E402

LIB = SHARED / "library_v2"
TRUTH = [SHARED / "truth_v2_dev.csv", LIB / "truth_cdg33_mapped.csv"]
GRID = {
    "tier": [0.0, 0.5, 1.0, 2.0],
    "km": [0.0, 0.5, 1.0],
    "pathway": [0.0, 0.5, 1.0, 2.0],
    "keyword": [0.0, 0.5, 1.0],
    "product": [0.0, 1.0, 2.0],
    "substrate": [0.0, 1.0, 2.0],
    "pathway_product": [0.0, 1.0, 2.0, 4.0],
    "transported": [0.0, 1.0, 2.0],
    "pathway_substrate": [0.0, 1.0, 2.0],
}
LAMBDA = 0.5


def load():
    group = {}
    with open(LIB / "equivalence.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            group[r["intervention_id"]] = r["group_id"]
    with open(LIB / "L_nutr.csv", newline="") as fh:
        lib = [r["intervention_id"] for r in csv.DictReader(fh)]
    canon = {i: group.get(i, i) for i in lib}
    L = len(set(canon.values()))
    genes = set((RESULTS / "universe_genes.txt").read_text().split())
    truth = []
    for p in TRUTH:
        with open(p, newline="") as fh:
            for r in csv.DictReader(fh):
                if r["intervention_id"] not in canon or r["gene"] not in genes:
                    continue
                if r["label"] in ("positive_strict", "positive_weak"):
                    kind = "pos"
                elif r["label"] == "contraindicated":
                    kind = "con"
                else:
                    continue
                truth.append({"gene": r["gene"], "c": canon[r["intervention_id"]], "kind": kind,
                              "cluster": r.get("cluster_id") or r["gene"], "id": r["truth_id"]})
    comps: dict[str, list] = defaultdict(list)
    tg = {t["gene"] for t in truth}
    with gzip.open(RESULTS / "score_components.csv.gz", "rt", newline="") as fh:
        for r in csv.DictReader(fh):
            if r["gene"] not in tg:
                continue
            v = np.array([float(r[c]) if r[c] != "" else 0.0 for c in COMPONENTS])
            v = np.where([c in NEGATIVE for c in COMPONENTS], -v, v)  # negative components enter with a minus sign
            comps[r["gene"]].append((canon[r["intervention_id"]], v))
    return truth, comps, L


def grid_matrix():
    keys = list(COMPONENTS)
    vals = [GRID[k] for k in keys]
    W = np.array(list(itertools.product(*vals)), dtype=float)  # (G, C)
    return keys, W


def pct_matrix(truth, comps, L, W):
    """(n_truth, G) percentiles for every truth pair under every grid point."""
    out = np.zeros((len(truth), W.shape[0]), dtype=np.float32)
    by_gene = defaultdict(list)
    for i, t in enumerate(truth):
        by_gene[t["gene"]].append(i)
    for g, idx in by_gene.items():
        rows = comps.get(g, [])
        keys = sorted({c for c, _ in rows})
        if keys:
            M = np.vstack([v for _, v in rows])  # (members, C)
            with np.errstate(all="ignore"):  # Accelerate BLAS can raise spurious matmul warnings
                Sm = M @ W.T  # (members, G)
            assert np.isfinite(Sm).all()
            # an equivalence group takes the best score of its members (as the shared scorer does)
            S = np.vstack([Sm[[j for j, (c, _) in enumerate(rows) if c == k]].max(0) for k in keys])
        else:
            S = np.zeros((0, W.shape[0]))
        n_listed = S.shape[0]
        n_unlisted = L - n_listed
        pos_of = {k: j for j, k in enumerate(keys)}
        for i in idx:
            c = truth[i]["c"]
            s = S[pos_of[c]] if c in pos_of else np.zeros(W.shape[0])
            gt = (S > s[None, :]).sum(0) + n_unlisted * (0.0 > s)
            eq = (S == s[None, :]).sum(0) + n_unlisted * (0.0 == s) + (0 if c in pos_of else 0)
            # when the item itself is unlisted it is one of the n_unlisted zeros, already counted in eq
            out[i] = (gt + 0.5 * eq) / L
    return out


def objective(P, mask_pos, mask_con):
    mp = P[mask_pos].mean(0)
    mc = P[mask_con].mean(0) if mask_con.any() else np.full(P.shape[1], 0.5)
    return mp - LAMBDA * (mc - 0.5), mp, mc


def pick(J, W):
    best = J.min()
    cand = np.where(np.isclose(J, best, atol=1e-9))[0]
    tot = W[cand].sum(1)
    return int(cand[np.argmin(tot)])


def main() -> None:
    truth, comps, L = load()
    keys, W = grid_matrix()
    P = pct_matrix(truth, comps, L, W)
    kind = np.array([t["kind"] for t in truth])
    clus = np.array([t["cluster"] for t in truth])
    pos, con = kind == "pos", kind == "con"
    J, mp, mc = objective(P, pos, con)
    final = pick(J, W)
    default = np.array([DEFAULT_WEIGHTS[k] for k in keys])
    di = int(np.where((W == default).all(1))[0][0]) if (W == default).all(1).any() else None
    # LOCO
    loco_pct = np.zeros(len(truth))
    chosen = {}
    for cl in sorted(set(clus)):
        held = clus == cl
        Jo, _, _ = objective(P[~held], pos[~held], con[~held])
        k = pick(Jo, W)
        chosen[cl] = {keys[j]: float(W[k, j]) for j in range(len(keys))}
        loco_pct[held] = P[held, k]

    def summary(v):
        return {"mpr_pos": float(v[pos].mean()), "mpr_con": float(v[con].mean()) if con.any() else None,
                "top10_pos": float((v[pos] * L <= 10).mean()), "n_pos": int(pos.sum()), "n_con": int(con.sum()),
                "cluster_balanced_mpr_pos": float(np.mean([v[pos & (clus == c)].mean() for c in set(clus[pos])]))}

    rep = {
        "objective": f"J = MPR(pos) - {LAMBDA} * (MPR(contraindicated) - 0.5)",
        "grid": GRID,
        "n_grid": int(W.shape[0]),
        "library_canonical_size": L,
        "untuned_default_weights": dict(DEFAULT_WEIGHTS),
        "untuned_default_in_sample": summary(P[:, di]) if di is not None else None,
        "tuned_weights": {keys[j]: float(W[final, j]) for j in range(len(keys))},
        "tuned_in_sample": summary(P[:, final]),
        "loco": summary(loco_pct),
        "loco_weights_per_cluster": chosen,
        "note": "percentiles are a local re-implementation of the shared scorer; the official numbers come from score.py",
    }
    (ROOT / "config").mkdir(exist_ok=True)
    (ROOT / "config" / "weights_tuned.json").write_text(json.dumps(rep["tuned_weights"], indent=1, sort_keys=True))
    (RESULTS / "tuning_report.json").write_text(json.dumps(rep, indent=1, sort_keys=True))
    print(json.dumps({k: rep[k] for k in ("untuned_default_in_sample", "tuned_weights", "tuned_in_sample", "loco")}, indent=1))


if __name__ == "__main__":
    main()
