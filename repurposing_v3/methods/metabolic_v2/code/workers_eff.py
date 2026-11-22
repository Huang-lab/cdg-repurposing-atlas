"""Worker: efficiency and path length of each supplement hit (used only for tie-breaking ranks)."""
from __future__ import annotations

import numpy as np

import protocol as P
import screen as S
import workers as W


def task_eff(args):
    """args = (gene, gene_cols, oid, ev, items)   items = list of (cand_col, restored_fraction)
    Knockout state.  For each candidate: minimal uptake that still achieves the restored flux, and the
    number of reactions that carry flux in the rescue solution but not in the deficient solution."""
    gene, gene_cols, oid, ev, items = args
    system, base, lp = W._W["system"], W._W["base"], W._W["lp"]
    col = base["objectives"][oid]["col"]
    bcol = system["biomass_col"]
    lost = ev["J_ref"] - ev["J_def"]
    U = P.SUPPLEMENT_CAP_FACTOR * lost
    lp.reset_all()
    S.apply_bounds(lp, {c: (0.0, 0.0) for c in gene_cols})
    lp.set_bounds(bcol, base["B_min"] if ev["mode"] == "growth" else 0.0, 1000.0)
    ok, J0 = lp.maximize(col)
    v0 = lp.flux()
    act0 = np.abs(v0) > P.FLUX_TOL
    out = {}
    base_lb_col = lp.lb[col]
    for c, f in items:
        lp.set_bounds(c, -U, 1000.0)
        lp.set_bounds(col, ev["J_def"] + 0.999 * min(1.0, f) * lost, 1000.0)
        ok, v = lp.maximize(c)           # maximise the (negative) uptake flux = minimise uptake
        if ok:
            vx = lp.flux()
            n_new = int(np.sum((np.abs(vx) > P.FLUX_TOL) & ~act0))
            out[c] = (max(0.0, -v), n_new)
        else:
            out[c] = (float("nan"), -1)
        lp.set_bounds(c, 0.0, 1000.0)
        lp.set_bounds(col, base_lb_col, 1000.0)
    # parsimonious route cost: sum of |flux| of the pFBA solution that delivers the restored flux with this supplement
    import hgem_core as C
    import annotate as A
    hubs_path = {i for i, mi in enumerate(system["met_info"]) if A.formula_counts and
                 (mi["name"] in A.CURRENCY_NAMES)}
    S_deg = np.diff(system["S"].tocsr().indptr)
    hubs_path |= {int(i) for i in np.nonzero(S_deg >= 300)[0]}
    tgt = system["midx"][{o: m for o, m, _ in P.OBJECTIVES}[oid]]
    cost = {}
    plen = {}
    for c, f in items:
        lb = system["lb"].copy(); ub = system["ub"].copy()
        for g in gene_cols:
            lb[g] = ub[g] = 0.0
        lb[bcol] = base["B_min"] if ev["mode"] == "growth" else 0.0
        lb[c] = -U
        v = C.pfba_reference(system, lb, ub, col, ev["J_def"] + 0.999 * min(1.0, f) * lost)
        cost[c] = float(np.sum(np.abs(v))) if v is not None else float("nan")
        if v is not None:
            start = int(system["S"][:, c].nonzero()[0][0])
            d = A.flux_path_length(system, v, start, tgt, hubs_path)
            plen[c] = d if d is not None else 99
        else:
            plen[c] = 99
    # nonspecific carbon / energy source check: does the supplement also raise the wild-type maximum?
    wt = {}
    lp.reset_all()
    lp.set_bounds(bcol, base["B_min"] if ev["mode"] == "growth" else 0.0, 1000.0)
    for c, f in items:
        lp.set_bounds(c, -U, 1000.0)
        ok, Jw = lp.maximize(col)
        lp.set_bounds(c, 0.0, 1000.0)
        wt[c] = (Jw / ev["J_ref"]) if ok and ev["J_ref"] > 0 else float("nan")
    lp.reset_all()
    return dict(gene=gene, oid=oid, eff=out, lost=lost, wt_ratio=wt, cost=cost, plen=plen)
