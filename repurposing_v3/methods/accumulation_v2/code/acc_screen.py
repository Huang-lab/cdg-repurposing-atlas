"""Accumulation screen: for each gene of the universe, which metabolites are forced to pile up when the gene is lost, and which
reaction / transporter levers (and therefore which drugs) reduce the accumulation.  See PROTOCOL.md for the declared rule.

Usage (library): ctx = Context(...); rec = ctx.screen_gene("HGD")
"""
from __future__ import annotations

import csv
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import acc_ref as R  # noqa: E402
import acc_system as AS  # noqa: E402
import gpr as G  # noqa: E402
import protocol as P1  # noqa: E402

ACC_MIN = 1e-5            # a metabolite accumulates when its minimum forced accumulation exceeds the wild type by this amount
DEPTH = 6                 # lever search depth along the flux-carrying path to the accumulating metabolite
MAX_CUT = 4               # largest isozyme group (gene set) that is still evaluated as one lever
MAX_CAND = 240            # at most this many candidate metabolites per gene
BENEFIT_MIN = 1e-3
# gene-free uptake routes of the extension whose transporter family is attributed by analogy (listed in MOTIVATED_BY_TRUTH.csv):
# reaction id -> gene symbols of the family; any one of them counts (family-level lever)
FAMILY_LEVER = {"MCX_UPT_15ag": ["SLC5A1", "SLC5A2", "SLC5A4", "SLC5A9", "SLC5A10", "SLC5A11"]}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def load_drug_targets():
    """ensembl gene -> set of drug ids; drug id -> set of ensembl target genes (inhibitor-like ChEMBL mechanisms)."""
    g2d, d2g = defaultdict(set), defaultdict(set)
    with open(ROOT / "build" / "drug_targets.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["ensembl"]:
                g2d[r["ensembl"]].add(r["intervention_id"])
                d2g[r["intervention_id"]].add(r["ensembl"])
    return g2d, d2g


class Context:
    def __init__(self, closed_orphans, B_wt, v_wt=None, forced_fraction=R.FORCED_FRACTION, depth=DEPTH, state="ko"):
        self.state = state                       # "ko": every reaction of the gene closed; "res10": capped at 10 % of the wild-type flux
        self.s = AS.get_system()
        self.lp, self.s2 = R.build_lp(self.s, forced_fraction)
        self.lp_wt, _ = R.build_lp(self.s, forced_fraction)     # a second LP for the wild-type baselines, so that they never change the basis of the main one
        self.closed_orphans = list(closed_orphans)
        self.B_wt = B_wt
        self.v_wt = v_wt
        self.depth = depth
        s = self.s
        self.n = s["n"]
        self.bio = s["biomass_col"]
        self.Sc = s["S"].tocsc()
        self.Sr = s["S"].tocsr()
        deg = np.diff(self.Sr.indptr)
        self.hub = deg >= P1.HUB_DEGREE
        import re
        self.ccount = np.array([int((re.match(r"C(\d*)", f) or [None, "0"])[1] or 1) if f.startswith("C") and not f.startswith(("Ca", "Cl", "Co", "Cu", "Cr", "Cs", "Cd")) else 0
                                for f in s["met_formula"]])
        self.gtree = [G.parse(x) for x in s["rxn_gpr"]]
        self.g2r = defaultdict(list)
        for j, gs in enumerate(s["rxn_genes"]):
            for g in gs:
                self.g2r[g].append(j)
        self.g2d, self.d2g = load_drug_targets()
        self.family_genes = {rid: {s["sym2ens"][x] for x in syms if x in s["sym2ens"]} for rid, syms in FAMILY_LEVER.items()}
        self._cut_cache = {}
        self._rU_cache = {}
        self._wt_acc = {}
        self.floor_wt = R.BIOMASS_FRACTION * B_wt

    # ---- helpers -----------------------------------------------------------------------------
    def candidates(self, ens):
        s, Sc = self.s, self.Sc
        cand = {}
        for j in s["gene_strict"][ens]:
            idx = Sc.indices[Sc.indptr[j]:Sc.indptr[j + 1]]
            val = Sc.data[Sc.indptr[j]:Sc.indptr[j + 1]]
            lo, hi = s["lb"][j], s["ub"][j]
            fw = hi > 0
            bw = lo < 0
            for i, c in zip(idx, val):
                i = int(i)
                if self.hub[i] or s["met_comp"][i] == "e":
                    continue
                if (fw and c < 0) or (bw and c > 0):
                    cand.setdefault(i, []).append(j)
        return cand

    def cut_sets(self, j):
        c = self._cut_cache.get(j)
        if c is None:
            rid = self.s["rxn_ids"][j]
            if rid in self.family_genes:
                c = {frozenset(self.family_genes[rid])}
            else:
                c = G.cut_sets(self.gtree[j], maxsize=MAX_CUT)
            self._cut_cache[j] = c
        return c

    def addressable(self, U, rid=None):
        """A cut set can be reached by some drug: strict (a drug hits every gene of U) or relaxed (a drug hits any gene of U)."""
        if rid in self.family_genes:
            return True, True
        sets = [self.g2d.get(g, set()) for g in U]
        strict = bool(set.intersection(*sets)) if sets and all(sets) else False
        relaxed = any(sets)
        return strict, relaxed

    def rU(self, U):
        r = self._rU_cache.get(U)
        if r is None:
            cand = set()
            for g in U:
                cand.update(self.g2r.get(g, ()))
            r = [j for j in sorted(cand) if not G.active(self.gtree[j], set(U))]
            fam = [j for j, rid in enumerate(self.s["rxn_ids"]) if rid in self.family_genes and self.family_genes[rid] == set(U)]
            r = sorted(set(r) | set(fam))
            self._rU_cache[U] = r
        return r

    def _state(self, ko_cols, floor):
        lp = self.lp
        lp.reset_all()
        lp.close(self.closed_orphans)
        if self.state == "res10":
            for j in ko_cols:
                lp.residual(j, 0.10, self.v_wt[j])
        else:
            lp.close(ko_cols)
        lp.set_bounds(self.bio, floor, 1000.0)

    def wt_baseline(self, mi):
        a = self._wt_acc.get(mi)
        if a is None:
            lp = self.lp_wt
            lp.reset_all(); lp.close(self.closed_orphans); lp.set_bounds(self.bio, self.floor_wt, 1000.0)
            lp.set_sinks([mi])
            r = lp.min_accumulation()
            lp.clear_sinks()
            a = float(r["sinks"][0]) if r is not None else float("nan")
            self._wt_acc[mi] = a
        return a

    def lever_candidates(self, mi, v):
        """Flux-carrying reactions on the path to the accumulating metabolite: {reaction column: steps}."""
        s, Sc, Sr = self.s, self.Sc, self.Sr
        found = {}
        frontier = [mi]
        seen_met = {mi}
        for step in range(1, self.depth + 1):
            nxt = []
            for i in frontier:
                idx = Sr.indices[Sr.indptr[i]:Sr.indptr[i + 1]]
                val = Sr.data[Sr.indptr[i]:Sr.indptr[i + 1]]
                for j, c in zip(idx, val):
                    j = int(j)
                    if j >= self.n or j in found or c * v[j] <= 1e-9:
                        continue
                    found[j] = step
                    if len(Sc.indices[Sc.indptr[j]:Sc.indptr[j + 1]]) == 1:
                        continue                    # exchange or demand: stop
                    jdx = Sc.indices[Sc.indptr[j]:Sc.indptr[j + 1]]
                    jval = Sc.data[Sc.indptr[j]:Sc.indptr[j + 1]]
                    reac = [int(i2) for i2, c2 in zip(jdx, jval) if c2 * v[j] < -1e-9 and not self.hub[int(i2)]]
                    # follow the carbon path: among the consumed non-hub species keep the ones with the most carbon atoms
                    # (co-substrates such as 2-oxoglutarate or O2 are not followed); species without a formula are all kept
                    cmax = max([self.ccount[i2] for i2 in reac], default=0)
                    if cmax > 0:
                        reac = [i2 for i2 in reac if self.ccount[i2] == cmax or self.ccount[i2] == 0 and s["met_formula"][i2] == ""]
                    for i2 in reac:
                        if i2 not in seen_met:
                            seen_met.add(i2); nxt.append(i2)
            frontier = nxt
            if not frontier or len(found) > 400:
                break
        return found

    # ---- one gene -------------------------------------------------------------------------------
    def screen_gene(self, sym):
        s, lp = self.s, self.lp
        ens = s["sym2ens"][sym]
        ko = s["gene_strict"][ens]
        t0 = time.time()
        lp.fresh_start()
        self._state(ko, 0.0)
        B = lp.maximize(self.bio) or 0.0
        floor = R.BIOMASS_FRACTION * min(self.B_wt, B)
        cand = self.candidates(ens)
        rec = dict(gene=sym, ensembl=ens, n_blocked=len(ko), B_state=B, B_wt=self.B_wt, floor=floor, n_candidates=len(cand),
                   state=self.state, accumulating=[], tested=[])
        mis = list(cand)[:MAX_CAND]
        # group test: every candidate sink open at once; the wild type needs none (slack and sinks are zero there)
        todo = mis
        if len(mis) > 6:
            todo = []
            for k in range(0, len(mis), s["k_sink"]):
                chunk = mis[k:k + s["k_sink"]]
                self._state(ko, floor)
                lp.set_sinks(chunk)
                r = lp.min_accumulation()
                lp.clear_sinks()
                if r is None or r["obj"] > 1e-7:
                    todo += chunk
        for mi in todo:
            self._state(ko, floor)
            lp.set_sinks([mi])
            r = lp.min_accumulation(want_flux=True)
            lp.clear_sinks()
            if r is None:
                rec["tested"].append(dict(met=s["met_ids"][mi], infeasible=True))
                continue
            a_state = float(r["sinks"][0])
            a_wt = self.wt_baseline(mi)
            dA = a_state - a_wt
            rec["tested"].append(dict(met=s["met_ids"][mi], name=s["met_name"][mi], comp=s["met_comp"][mi], A_state=a_state,
                                      A_wt=a_wt, slack=r["slack"]))
            if dA <= ACC_MIN:
                continue
            v = r["v"]
            acc = dict(met=s["met_ids"][mi], name=s["met_name"][mi], comp=s["met_comp"][mi], A_state=a_state, A_wt=a_wt,
                       dA=dA, blocked_by=[s["rxn_ids"][j] for j in cand[mi]], levers=[])
            levers = self.lever_candidates(mi, v)
            units = {}                                              # cut set -> (min steps, reaction ids)
            for j, steps in levers.items():
                if j in ko or j in set(self.closed_orphans):
                    continue
                for U in sorted(self.cut_sets(j), key=sorted):             # sorted: set order depends on the hash seed
                    if ens in U:
                        continue
                    strict, relaxed = self.addressable(U, s["rxn_ids"][j])
                    if not (strict or relaxed):
                        continue
                    cur = units.setdefault(U, [steps, set(), strict])
                    cur[0] = min(cur[0], steps)
                    cur[1].add(s["rxn_ids"][j])
            for U, (steps, rids, strict) in sorted(units.items(), key=lambda kv: sorted(kv[0])):
                cols = [j for j in self.rU(U) if j not in ko]
                lev = dict(genes=sorted(U), symbols=[s["sym_of"].get(g, g) for g in sorted(U)], steps=steps, rxns=sorted(rids),
                           strict_addressable=bool(strict), n_blocked_rxn=len(cols))
                # 100 % inhibition
                self._state(ko, floor)
                lp.close(cols)
                lp.set_sinks([mi])
                r1 = lp.min_accumulation()
                lp.clear_sinks()
                if r1 is None:
                    lev.update(A100=None, benefit100=None, infeasible=True)
                else:
                    A1 = float(r1["sinks"][0])
                    b1 = min(1.0, max(0.0, (a_state - max(A1, a_wt)) / dA))
                    lev.update(A100=A1, benefit100=b1, infeasible=False)
                    if b1 > BENEFIT_MIN:
                        self._state(ko, floor)
                        for j in cols:
                            lp.inhibit(j, 0.5, v[j])
                        lp.set_sinks([mi])
                        r5 = lp.min_accumulation()
                        lp.clear_sinks()
                        if r5 is None:
                            lev.update(A50=None, benefit50=None)
                        else:
                            A5 = float(r5["sinks"][0])
                            lev.update(A50=A5, benefit50=min(1.0, max(0.0, (a_state - max(A5, a_wt)) / dA)))
                acc["levers"].append(lev)
            rec["accumulating"].append(acc)
        rec["seconds"] = time.time() - t0
        self.lp.reset_all()
        return rec
