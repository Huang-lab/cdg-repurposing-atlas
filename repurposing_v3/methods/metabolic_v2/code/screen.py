"""Deficiency states, defect calls and the rescue (supplement) screen.

All functions here are independent of the truth set.
"""
from __future__ import annotations

import numpy as np

import protocol as P
import hgem_core as C


# ----------------------------------------------------------------------------
# Baseline (wild type)
# ----------------------------------------------------------------------------
def compute_baseline(system):
    """B_wt, and for each objective: J_grow (biomass >= 30 %), J_cap (biomass >= 0), pFBA reference."""
    lp = C.LPModel(system)
    bcol = system["biomass_col"]
    ok, B = lp.maximize(bcol)
    if not ok or B <= 1e-6:
        raise RuntimeError("wild-type model does not grow on the defined medium")
    Bmin = P.BIOMASS_FRACTION * B
    base = dict(B_wt=B, B_min=Bmin, objectives={})
    for oid, col in system["demand_cols"].items():
        lp.reset_all()
        lp.set_bounds(bcol, Bmin, 1000.0)
        ok, Jg = lp.maximize(col)
        lp.reset_all()
        ok2, Jc = lp.maximize(col)
        rec = dict(col=col, J_grow=Jg if ok else 0.0, J_cap=Jc if ok2 else 0.0)
        if ok and Jg > P.MIN_PRODUCIBLE_FLUX:
            lb = system["lb"].copy(); ub = system["ub"].copy()
            lb[bcol] = Bmin
            vref = C.pfba_reference(system, lb, ub, col, (1.0 - P.PFBA_SLACK) * Jg)
            rec["v_ref"] = vref.astype(np.float64) if vref is not None else None
        else:
            rec["v_ref"] = None
        base["objectives"][oid] = rec
    return base


# ----------------------------------------------------------------------------
# Deficiency states
# ----------------------------------------------------------------------------
def deficiency_state(system, base, std_lp, gene_cols, rho, oid):
    """Return (lp, bounds_dict, shared) for a deficiency state evaluated under objective `oid`.

    rho = 0   : complete knockout; the shared standard LP is used with the gene's reactions fixed at 0.
    rho > 0   : pooled residual activity (see hgem_core.pooled_residual_lp); a dedicated LP instance is
                built (shared = False).  (None, {}, False) if the gene's reactions carry no reference
                flux under this objective, i.e. the state cannot affect it.
    """
    if rho <= 0.0:
        return std_lp, {c: (0.0, 0.0) for c in gene_cols}, True
    v_ref = base["objectives"][oid]["v_ref"]
    if v_ref is None:
        return None, {}, False
    lp, T = C.pooled_residual_lp(system, gene_cols, rho, v_ref)
    if lp is None:
        return None, {}, False
    return lp, {}, False


def apply_bounds(lp, bnds):
    for c, (lo, hi) in bnds.items():
        lp.set_bounds(c, lo, hi)


def evaluate_objective(lp, system, base, oid, bnds):
    """Defect of one objective in one deficiency state.

    Returns dict(mode, J_def, J_ref, ratio, lost)
    mode = 'growth'   : biomass >= 30 % of WT maximum was feasible
           'capacity' : the state cannot reach 30 % growth; biomass >= 0 is used
           'infeasible': even with biomass >= 0 nothing is feasible (should not happen)
    """
    rec = base["objectives"][oid]
    col = rec["col"]
    bcol = system["biomass_col"]
    lp.reset_all()
    apply_bounds(lp, bnds)
    lp.set_bounds(bcol, base["B_min"], 1000.0)
    ok, J = lp.maximize(col)
    if ok:
        mode, ref = "growth", rec["J_grow"]
    else:
        lp.set_bounds(bcol, 0.0, 1000.0)
        ok, J = lp.maximize(col)
        mode, ref = "capacity", rec["J_cap"]
        if not ok:
            return dict(mode="infeasible", J_def=0.0, J_ref=ref, ratio=0.0, lost=True)
    ratio = J / ref if ref > P.MIN_PRODUCIBLE_FLUX else float("nan")
    lost = bool(ref > P.MIN_PRODUCIBLE_FLUX and ratio <= 1.0 - P.LOSS_THRESHOLD)
    return dict(mode=mode, J_def=J, J_ref=ref, ratio=ratio, lost=lost)


def max_biomass(lp, system, bnds):
    lp.reset_all()
    apply_bounds(lp, bnds)
    ok, B = lp.maximize(system["biomass_col"])
    return B if ok else 0.0


# ----------------------------------------------------------------------------
# Candidate supplements
# ----------------------------------------------------------------------------
def candidate_columns(system):
    """Exchange reactions of extracellular metabolites that are not in the base medium and are not
    pools / lipoproteins / generic macromolecules.  Returns list of (col, info dict)."""
    med = set(system["medium_cols"].values())
    out = []
    ridx = system["ridx"]
    for rid, col in system["exchange_cols"].items():
        if col in med:
            continue
        r = system["rxn_info"][col]
        met_row = system["S"][:, col].nonzero()[0]
        mi = system["met_info"][met_row[0]]
        name_l = mi["name"].lower()
        formula = mi["formula"]
        if any(s in name_l for s in P.EXCLUDE_NAME_SUBSTRINGS):
            continue
        if not formula or formula == "None":
            continue
        import re
        if re.search(r"[RXY](?![a-z])", formula):
            continue                    # generic / macromolecular
        if name_l in ("h+", "h2o", "o2", "co2", "hydroxide", "o2-", "h2o2", "no", "peroxynitrite",
                      "hypochlorite", "nitryl-chloride"):
            continue
        out.append((col, mi))
    return out


def group_test(lp, jcol, cand_cols, U, J_def, thr_abs, results, state_restore):
    """Recursive group testing.  results[col] = J with that single candidate open."""
    if not cand_cols:
        return
    if len(cand_cols) == 1:
        c = cand_cols[0]
        lp.set_bounds(c, -U, 1000.0)
        ok, J = lp.maximize(jcol)
        lp.set_bounds(c, 0.0, 1000.0)
        results[c] = J if ok else 0.0
        return
    for c in cand_cols:
        lp.set_bounds(c, -U, 1000.0)
    ok, J = lp.maximize(jcol)
    for c in cand_cols:
        lp.set_bounds(c, 0.0, 1000.0)
    if ok and J <= J_def + thr_abs:
        return                          # monotone: no member can improve on its own
    mid = len(cand_cols) // 2
    group_test(lp, jcol, cand_cols[:mid], U, J_def, thr_abs, results, state_restore)
    group_test(lp, jcol, cand_cols[mid:], U, J_def, thr_abs, results, state_restore)


def rescue_one(lp, system, base, oid, bnds, cand_cols, ev):
    """Supplement screen for one (state, objective).  Returns dict col -> restored fraction (>0 only)."""
    rec = base["objectives"][oid]
    col = rec["col"]
    bcol = system["biomass_col"]
    lost_flux = ev["J_ref"] - ev["J_def"]
    if lost_flux <= 0:
        return {}
    U = P.SUPPLEMENT_CAP_FACTOR * lost_flux
    lp.reset_all()
    apply_bounds(lp, bnds)
    lp.set_bounds(bcol, base["B_min"] if ev["mode"] == "growth" else 0.0, 1000.0)
    thr_abs = 0.5 * P.RESTORED_NOISE * lost_flux
    results = {}
    group_test(lp, col, list(cand_cols), U, ev["J_def"], thr_abs, results, None)
    out = {}
    for c, J in results.items():
        f = (J - ev["J_def"]) / lost_flux
        f = min(1.0, max(0.0, f))
        if f >= P.RESTORED_NOISE:
            out[c] = f
    return out
