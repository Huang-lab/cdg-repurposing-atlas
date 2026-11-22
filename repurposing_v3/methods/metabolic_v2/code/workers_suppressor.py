"""Worker for the tolerability check of candidate competitor targets (post-freeze helper)."""
from __future__ import annotations

import protocol as P
import hgem_core as C
import workers as W


def task_tolerance(args):
    """Wild-type model with the target's reactions held at pooled residual activity 1 - inhibition
    (reference flux from each objective's WT pFBA solution).  Returns the minimal retained fraction of
    every precursor objective and of biomass."""
    symbol, cols = args
    system, base = W._W["system"], W._W["base"]
    bcol = system["biomass_col"]
    min_obj, min_bio = 1.0, 1.0
    worst_obj = ""
    n_active = 0
    for oid, rec in base["objectives"].items():
        if rec["v_ref"] is None:
            continue
        lp, T = C.pooled_residual_lp(system, cols, 1.0 - P.SUPPRESSOR_INHIBITION, rec["v_ref"])
        if lp is None:
            continue                      # reactions carry no reference flux for this objective
        n_active += 1
        lp.set_bounds(bcol, base["B_min"], 1000.0)
        ok, J = lp.maximize(rec["col"])
        ratio = (J / rec["J_grow"]) if ok else 0.0
        if ratio < min_obj:
            min_obj, worst_obj = ratio, oid
        lp.set_bounds(bcol, 0.0, 1000.0)
        ok, B = lp.maximize(bcol)
        rb = (B / base["B_wt"]) if ok else 0.0
        min_bio = min(min_bio, rb)
    return dict(symbol=symbol, min_objective_retained=min_obj, worst_objective=worst_obj,
                min_biomass_retained=min_bio, n_objectives_with_flux=n_active)
