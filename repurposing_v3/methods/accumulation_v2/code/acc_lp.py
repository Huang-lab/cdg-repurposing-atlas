"""LP of the accumulation test (see PROTOCOL.md).

Columns: the model reactions v, K_SINK temporary sink columns (one candidate metabolite each, cost 1) and one slack column
per forced input (cost LAMBDA; a slack means that the cell refuses part of the forced input).
Rows: the mass balances S v = 0 and one row per forced input:  -v_exchange + slack >= F  (forced uptake of a nutrient) or
v_reaction + slack >= F  (obligatory flux of a promiscuous side reaction).
The minimised cost is  sum(sinks) + LAMBDA * sum(slacks).  With LAMBDA > 1 the cell prefers piling a metabolite up to refusing
an input, so the optimum is the minimum accumulation that the declared inputs force.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

LAMBDA = 2.0
TOL = 1e-9


class AccLP:
    def __init__(self, system, forced_exch, forced_rxn, allowed_exch_cols, lam=LAMBDA, biomass_exchange_col=None):
        import highspy
        self.hs = highspy
        S = system["S"].tocsc()
        n, K = system["n"], system["k_sink"]
        self.n, self.K = n, K
        self.sink0 = n
        self.forced = [(c, float(F), -1.0) for c, F in forced_exch.items()] + [(c, float(F), +1.0) for c, F in forced_rxn.items()]
        nf = len(self.forced)
        self.nf = nf
        self.slack0 = n + K
        m = S.shape[0]
        # slack columns and forced rows
        rows, cols, vals = [], [], []
        for i, (c, F, sgn) in enumerate(self.forced):
            rows.append(m + i); cols.append(c); vals.append(sgn)
            rows.append(m + i); cols.append(n + K + i); vals.append(1.0)
        A_rows = sp.csr_matrix((vals, (rows, cols)), shape=(m + nf, n + K + nf))
        A_top = sp.hstack([S, sp.csc_matrix((m, nf))], format="csr")
        A = sp.vstack([A_top, A_rows[m:, :]], format="csc")
        self.m, self.N = A.shape[0], A.shape[1]
        self.m_bal = m
        lb = np.concatenate([system["lb"], np.zeros(nf)])
        ub = np.concatenate([system["ub"], np.array([F for _, F, _ in self.forced])])
        allowed = set(allowed_exch_cols)
        for met, c in system["exch_col"].items():
            if c not in allowed:
                ub[c] = min(ub[c], 0.0)
        if biomass_exchange_col is not None:
            lb[biomass_exchange_col] = 0.0
        self.base_lb, self.base_ub = lb.copy(), ub.copy()
        self.lb, self.ub = lb.copy(), ub.copy()
        self.slack_cols = np.arange(n + K, n + K + nf, dtype=np.int32)
        self.sink_cols = np.arange(n, n + K, dtype=np.int32)
        self.lam = lam
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("presolve", "off")
        h.setOptionValue("solver", "simplex")
        h.setOptionValue("simplex_strategy", 1)
        h.setOptionValue("threads", 1)
        h.setOptionValue("primal_feasibility_tolerance", TOL)
        h.setOptionValue("dual_feasibility_tolerance", TOL)
        lp = highspy.HighsLp()
        lp.num_col_, lp.num_row_ = self.N, self.m
        self.cost_main = np.zeros(self.N)
        self.cost_main[self.slack_cols] = lam
        lp.col_cost_ = np.zeros(self.N)
        lp.col_lower_, lp.col_upper_ = lb.copy(), ub.copy()
        rlo = np.zeros(self.m); rhi = np.zeros(self.m)
        for i, (_, F, _) in enumerate(self.forced):
            rlo[m + i], rhi[m + i] = F, highspy.kHighsInf
        lp.row_lower_, lp.row_upper_ = rlo, rhi
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_ = A.indptr.astype(np.int32)
        lp.a_matrix_.index_ = A.indices.astype(np.int32)
        lp.a_matrix_.value_ = A.data.astype(float)
        lp.sense_ = highspy.ObjSense.kMinimize
        h.passModel(lp)
        self.h = h
        self.OPT = highspy.HighsModelStatus.kOptimal
        self.sink_row = {}             # sink column -> metabolite row currently attached
        self._idx_all = np.arange(self.N, dtype=np.int32)

    # ---- bounds -----------------------------------------------------------------
    def set_bounds(self, j, lo, hi):
        self.h.changeColBounds(int(j), float(lo), float(hi))
        self.lb[j], self.ub[j] = lo, hi

    def reset_all(self):
        idx = np.nonzero((self.lb != self.base_lb) | (self.ub != self.base_ub))[0]
        for j in idx:
            self.set_bounds(j, self.base_lb[j], self.base_ub[j])

    def fresh_start(self):
        """Forget the simplex basis so that every unit of work starts from the same state (makes the vertex solutions, and so the
        lever sets, independent of the order in which genes are processed)."""
        self.reset_all()
        self.clear_sinks()
        self.h.clearSolver()

    def close(self, cols):
        for c in cols:
            self.set_bounds(c, 0.0, 0.0)

    def inhibit(self, j, h, v_ref):
        """Inhibit reaction j by the fraction h of its reference flux (h = 1 blocks it)."""
        if h >= 1.0 - 1e-12:
            self.set_bounds(j, 0.0, 0.0)
            return
        if abs(v_ref) > 1e-9:
            lim = (1.0 - h) * abs(v_ref)
            self.set_bounds(j, max(self.lb[j], -lim), min(self.ub[j], lim))

    def residual(self, j, fraction, v_ref):
        """Residual-activity state: |v_j| is capped at `fraction` of its reference flux (closed when the reference flux is zero)."""
        lim = fraction * abs(v_ref)
        self.set_bounds(j, max(self.lb[j], -lim), min(self.ub[j], lim))

    # ---- sinks ---------------------------------------------------------------------
    def set_sinks(self, mets):
        """Attach one sink per metabolite row in `mets` (at most K)."""
        self.clear_sinks()
        for k, mi in enumerate(mets):
            col = self.sink0 + k
            self.h.changeCoeff(int(mi), int(col), -1.0)
            self.sink_row[col] = int(mi)
            self.set_bounds(col, 0.0, 1000.0)
        self.cost_main[self.sink_cols] = 0.0
        self.cost_main[self.sink_cols[:len(mets)]] = 1.0

    def clear_sinks(self):
        for col, mi in self.sink_row.items():
            self.h.changeCoeff(mi, int(col), 0.0)
            self.set_bounds(col, 0.0, 0.0)
        self.sink_row = {}
        self.cost_main[self.sink_cols] = 0.0

    # ---- solves ------------------------------------------------------------------
    def _set_cost(self, cost):
        self.h.changeColsCost(self.N, self._idx_all, np.asarray(cost, float))

    def min_accumulation(self, want_flux=False):
        self._set_cost(self.cost_main)
        self.h.changeObjectiveSense(self.hs.ObjSense.kMinimize)
        self.h.run()
        if self.h.getModelStatus() != self.OPT:
            return None
        sol = np.array(self.h.getSolution().col_value)
        out = dict(obj=float(self.h.getInfo().objective_function_value),
                   sinks=sol[self.sink_cols[:len(self.sink_row)]].copy(),
                   slack=float(sol[self.slack_cols].sum()))
        if want_flux:
            out["v"] = sol[:self.n].copy()
        return out

    def maximize(self, j):
        """Maximise one flux, forced inputs soft and free of cost (the cell may refuse them)."""
        cost = np.zeros(self.N)
        cost[int(j)] = 1.0
        self._set_cost(cost)
        self.h.changeObjectiveSense(self.hs.ObjSense.kMaximize)
        self.h.run()
        st = self.h.getModelStatus()
        val = float(self.h.getInfo().objective_function_value) if st == self.OPT else None
        self.h.changeObjectiveSense(self.hs.ObjSense.kMinimize)
        return val
