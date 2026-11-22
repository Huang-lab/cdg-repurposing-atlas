"""Process-pool workers.  Each worker holds its own HiGHS LP."""
from __future__ import annotations

import numpy as np

import protocol as P
import hgem_core as C
import screen as S

_W = {}


def init_worker(system, base, cand_cols):
    _W["system"] = system
    _W["base"] = base
    _W["cand"] = cand_cols
    _W["lp"] = C.LPModel(system)


def _state(gene_cols, rho, oid):
    return S.deficiency_state(_W["system"], _W["base"], _W["lp"], gene_cols, rho, oid)


def _unaffected(base, oid):
    rec = base["objectives"][oid]
    return dict(mode="growth", J_def=rec["J_grow"], J_ref=rec["J_grow"], ratio=1.0, lost=False, n_capped=0)


def _eval_states(gene_cols, rhos, gene_cols_label=None):
    system, base = _W["system"], _W["base"]
    out = {}
    for rho in rhos:
        recs = {}
        for oid in system["demand_cols"]:
            if base["objectives"][oid]["J_grow"] <= P.MIN_PRODUCIBLE_FLUX:
                continue
            if not gene_cols:
                recs[oid] = _unaffected(base, oid)
                continue
            lp, bnds, shared = _state(gene_cols, rho, oid)
            if lp is None:
                recs[oid] = _unaffected(base, oid)
                continue
            ev = S.evaluate_objective(lp, system, base, oid, bnds)
            ev["n_capped"] = len(gene_cols)
            recs[oid] = ev
            if shared:
                lp.reset_all()
        out[rho] = recs
    return out


def task_coverage(args):
    """All objectives, KO and pooled-residual state, for one gene.
    args = (gene, strict_cols, gprko_cols)"""
    gene, gene_cols, gprko_cols = args
    system, base, lp = _W["system"], _W["base"], _W["lp"]
    out = dict(gene=gene)
    out["states"] = _eval_states(gene_cols, (0.0, P.RESIDUAL_ACTIVITY))
    # GPR-aware knockout (isozymes keep the reaction alive)
    if set(gprko_cols) == set(gene_cols):
        out["gprko"] = out["states"][0.0]
    else:
        out["gprko"] = _eval_states(gprko_cols, (0.0,))[0.0]
    bnds = {c: (0.0, 0.0) for c in gene_cols}
    out["B_ko"] = S.max_biomass(lp, system, bnds)
    bnds = {c: (0.0, 0.0) for c in gprko_cols}
    out["B_ko_gprko"] = S.max_biomass(lp, system, bnds)
    return out


def task_rescue(args):
    """Supplement screen for one (gene, rho, objective).  Returns restored fractions (>0)."""
    gene, gene_cols, rho, oid, ev = args
    system, base, lp = _W["system"], _W["base"], _W["lp"]
    slp, bnds, shared = _state(gene_cols, rho, oid)
    restored = {}
    if slp is not None:
        restored = S.rescue_one(slp, system, base, oid, bnds, _W["cand"], ev)
        if shared:
            slp.reset_all()
    return dict(gene=gene, rho=rho, oid=oid, restored=restored)


def task_suppressor_verify(args):
    """Literal suppressor screen on one (state, objective): inhibit each gene-annotated reaction by
    50 %, 90 %, 100 % of its reference flux in the deficient state and record the change in the
    maximal objective flux.  args = (gene, gene_cols, rho, oid, ev, rxn_cols)"""
    gene, gene_cols, rho, oid, ev, rxn_cols = args
    system, base, lp = _W["system"], _W["base"], _W["lp"]
    rec = base["objectives"][oid]
    col = rec["col"]
    bcol = system["biomass_col"]
    bnds = {c: (0.0, 0.0) for c in gene_cols}      # verification uses knockout states only
    lp.reset_all()
    S.apply_bounds(lp, bnds)
    lp.set_bounds(bcol, base["B_min"] if ev["mode"] == "growth" else 0.0, 1000.0)
    ok, J0 = lp.maximize(col)
    v0 = lp.flux()
    results = []
    gene_set = set(gene_cols)
    for c in rxn_cols:
        if c in gene_set:
            continue
        lo0, hi0 = lp.lb[c], lp.ub[c]
        a = abs(v0[c])
        for level in P.INHIBITION_LEVELS:
            if level >= 1.0:
                lo, hi = 0.0, 0.0
            else:
                if a <= P.FLUX_TOL:
                    # a reaction with no flux at the reference optimum: cap at the same fraction of
                    # its own maximal capacity is not binding; test with a hard knockout only
                    continue
                cap = (1.0 - level) * a
                lo = max(lo0, -cap) if lo0 < 0 else lo0
                hi = min(hi0, cap)
            lp.set_bounds(c, lo, hi)
            ok2, J = lp.maximize(col)
            lp.set_bounds(c, lo0, hi0)
            results.append((c, level, J if ok2 else float("nan")))
    lp.reset_all()
    return dict(gene=gene, rho=rho, oid=oid, J0=J0, ref=ev["J_ref"], J_def=ev["J_def"], results=results)
