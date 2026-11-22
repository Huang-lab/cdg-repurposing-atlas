"""Declarations of the accumulation protocol (forced inputs, allowed secretion, orphan policy) and the wild-type reference."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import acc_lp as L  # noqa: E402
import protocol as P1  # noqa: E402
import protocol_v2 as P2  # noqa: E402

FORCED_FRACTION = 0.5        # forced uptake = FORCED_FRACTION * (medium cap); sensitivity: x0.5 and x2
BIOMASS_FRACTION = 0.30      # growth floor of a state, as a fraction of min(wild-type, state) maximum
# nutrient classes of the forced uptake (sugars, amino acids, fatty acids, polyols), medium component names of the first program
FORCED_MEDIUM = list(P1.AMINO_ACIDS) + ["glucose", "linoleate", "linolenate", "inositol"]
# dietary monosaccharides that the medium does not contain: opened for the forced uptake at the amino-acid cap
FORCED_EXTRA = {"galactose": 0.1, "fructose": 0.1, "mannose": 0.1}
# obligatory side reactions of promiscuous enzymes (curated rows of the extension, group d): reaction id -> medium name whose cap sets the level
FORCED_SIDE = {"MCX_HK_15ag": "1,5-anhydro-D-glucitol"}
# physiological end products: the only exchanges through which material may leave the cell
TERMINAL = ["CO2", "H2O", "H+", "HCO3-", "urea", "NH4+", "NH3", "L-lactate", "urate", "creatinine", "sulfate", "Pi",
            "Na+", "K+", "Ca2+", "Mg2+", "chloride", "Fe2+", "Fe3+", "zinc", "Cu2+", "Mn2+"]
EXCLUDED_ORPHAN_SUBSYSTEMS = {"Exchange/demand reactions", "Artificial reactions", "Pool reactions", "Isolated", "Miscellaneous",
                              "Transport reactions"}


def name_to_exchange(system):
    out = {}
    for m, c in system["exch_col"].items():
        out.setdefault(system["met_name"][system["midx"][m]].lower(), c)
    return out


def orphan_enzymatic(system):
    """Reactions without a gene-protein rule that are not transports, exchanges, pools or extension additions."""
    S = system["S"].tocsc()
    out = []
    for j in range(system["n"]):
        if system["rxn_gpr"][j].strip():
            continue
        idx = S.indices[S.indptr[j]:S.indptr[j + 1]]
        val = S.data[S.indptr[j]:S.indptr[j + 1]]
        if len(idx) <= 1:
            continue
        left = {system["met_name"][i] for i, c in zip(idx, val) if c < 0}
        right = {system["met_name"][i] for i, c in zip(idx, val) if c > 0}
        if left & right:
            continue
        if system["rxn_subsystem"][j] in EXCLUDED_ORPHAN_SUBSYSTEMS or system["rxn_ids"][j].startswith("MCX_"):
            continue
        out.append(j)
    return out


def declare(system, forced_fraction=FORCED_FRACTION):
    """Return (system copy with opened extra uptakes, forced_exch, forced_rxn, allowed_secretion_cols)."""
    s = dict(system)
    s["lb"] = system["lb"].copy()
    n2c = name_to_exchange(system)
    forced_exch = {}
    for nm in FORCED_MEDIUM:
        c = n2c[nm.lower()]
        forced_exch[c] = forced_fraction * (-s["lb"][c])
    for nm, cap in FORCED_EXTRA.items():
        c = n2c[nm.lower()]
        s["lb"][c] = -cap
        forced_exch[c] = forced_fraction * cap
    forced_rxn = {}
    for rid, medium_name in FORCED_SIDE.items():
        forced_rxn[system["ridx"][rid]] = forced_fraction * P2.MEDIUM[medium_name]
    allowed = [n2c[x.lower()] for x in TERMINAL if x.lower() in n2c]
    return s, forced_exch, forced_rxn, allowed


def build_lp(system, forced_fraction=FORCED_FRACTION):
    s, fe, fr, allowed = declare(system, forced_fraction)
    bex = system["ridx"]["MAR10024"]
    lp = L.AccLP(s, fe, fr, allowed, biomass_exchange_col=bex)
    return lp, s


def min_orphan_usage(lp, system, orphans, bio_floor, closed=(), return_flux=False):
    """Wild-type reference: the orphan enzymatic reactions that a cell with growth >= bio_floor cannot do without.

    Stage 1 minimises the refused forced input (slack), stage 2 minimises the summed absolute flux of the orphan reactions with the
    slack held at its optimum.  Returns the list of orphan columns carrying flux in the stage-2 optimum.
    """
    import highspy
    lp.reset_all()
    lp.close(closed)
    bio = system["biomass_col"]
    lp.set_bounds(bio, bio_floor, 1000.0)
    lp.clear_sinks()
    r1 = lp.min_accumulation()
    slack_star = r1["slack"]
    orphans = list(orphans)
    rev = [c for c in orphans if lp.base_lb[c] < 0 < lp.base_ub[c]]
    k = len(rev)
    A = lp.h.getLp().a_matrix_
    # rebuild A as scipy from highs
    A_sp = sp.csc_matrix((np.array(A.value_), np.array(A.index_), np.array(A.start_)), shape=(lp.m, lp.N))
    # extra row: sum slack <= slack_star + tol ; aux rows for reversible orphans
    slack_row = sp.csr_matrix((np.ones(len(lp.slack_cols)), (np.zeros(len(lp.slack_cols), int), lp.slack_cols)), shape=(1, lp.N))
    sel = sp.csr_matrix((np.ones(k), (np.arange(k), np.array(rev, int))), shape=(k, lp.N)) if k else sp.csr_matrix((0, lp.N))
    eye = sp.identity(k, format="csr")
    top = sp.hstack([A_sp, sp.csc_matrix((lp.m, k))], format="csr")
    rows = [top, sp.hstack([slack_row, sp.csr_matrix((1, k))], format="csr")]
    if k:
        rows.append(sp.hstack([-sel, eye], format="csr"))
        rows.append(sp.hstack([sel, eye], format="csr"))
    M = sp.vstack(rows, format="csc")
    nrow = M.shape[0]
    rlo = np.concatenate([np.array(lp.h.getLp().row_lower_), [-highspy.kHighsInf], np.zeros(2 * k)])
    rhi = np.concatenate([np.array(lp.h.getLp().row_upper_), [slack_star + 1e-9], np.full(2 * k, highspy.kHighsInf)])
    cost = np.zeros(lp.N + k)
    for c in orphans:
        if lp.base_lb[c] >= 0:
            cost[c] = 1.0
        elif lp.base_ub[c] <= 0:
            cost[c] = -1.0
    cost[lp.N:] = 1.0
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("primal_feasibility_tolerance", 1e-9)
    h.setOptionValue("dual_feasibility_tolerance", 1e-9)
    lpm = highspy.HighsLp()
    lpm.num_col_, lpm.num_row_ = lp.N + k, nrow
    lpm.col_cost_ = cost
    lpm.col_lower_ = np.concatenate([lp.lb, np.zeros(k)])
    lpm.col_upper_ = np.concatenate([lp.ub, np.full(k, 2000.0)])
    lpm.row_lower_, lpm.row_upper_ = rlo, rhi
    lpm.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lpm.a_matrix_.start_ = M.indptr.astype(np.int32)
    lpm.a_matrix_.index_ = M.indices.astype(np.int32)
    lpm.a_matrix_.value_ = M.data.astype(float)
    lpm.sense_ = highspy.ObjSense.kMinimize
    h.passModel(lpm)
    h.run()
    if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
        return None, slack_star
    v = np.array(h.getSolution().col_value)
    used = [c for c in orphans if abs(v[c]) > 1e-9]
    lp.reset_all()
    if return_flux:
        return used, slack_star, v[:lp.n].copy()
    return used, slack_star
