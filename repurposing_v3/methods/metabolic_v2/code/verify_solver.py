"""Independent solver cross-check: COBRApy + GLPK versus the HiGHS wrapper used by the screens.

Rebuilds the constrained model in COBRApy (same medium, same demand reactions), solves a handful of
LPs with GLPK and compares with the HiGHS numbers stored in build/baseline.pkl and build/*.pkl.
Writes results/solver_crosscheck.csv.
"""
from __future__ import annotations

import csv
import os
import pickle
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import protocol as P          # noqa: E402
import hgem_core as C         # noqa: E402

from cobra import Reaction    # noqa: E402


def build_cobra(system):
    model = C.load_cobra_model()
    # gap-filled passive uptake reactions (amendment A2), same as in the screen
    for ex_id, upt_id in system["gapfill_uptake"].items():
        met_e = list(model.reactions.get_by_id(ex_id).metabolites)[0]
        met_c = model.metabolites.get_by_id(met_e.id[:-1] + "c")
        rx = Reaction(upt_id)
        rx.lower_bound, rx.upper_bound = 0.0, 1000.0
        rx.add_metabolites({met_e: -1.0, met_c: 1.0})
        model.add_reactions([rx])
    for oid, met_id, _ in P.OBJECTIVES:
        rxn = Reaction("DM_" + oid)
        rxn.lower_bound, rxn.upper_bound = 0.0, 1000.0
        rxn.add_metabolites({model.metabolites.get_by_id(met_id): -1.0})
        model.add_reactions([rxn])
    by_name = {}
    for r in model.reactions:
        if len(r.metabolites) == 1 and list(r.metabolites)[0].compartment == "e" and r.id != "MAR10024":
            r.lower_bound, r.upper_bound = 0.0, 1000.0
            by_name.setdefault(list(r.metabolites)[0].name.lower(), []).append(r)
    for name, cap in P.MEDIUM.items():
        by_name[name.lower()][0].lower_bound = -float(cap)
    model.reactions.get_by_id("MAR10024").bounds = (0.0, 1000.0)
    return model, by_name


def main():
    system = C.get_system()
    with open(C.BUILD / "baseline.pkl", "rb") as f:
        base = pickle.load(f)
    model, by_name = build_cobra(system)
    model.solver = "glpk"
    rows = []

    def solve(obj_id, bio_lb=0.0, ko=(), supplements=None):
        with model:
            model.objective = obj_id
            if bio_lb:
                model.reactions.get_by_id(P.BIOMASS_RXN).lower_bound = bio_lb
            for rid in ko:
                model.reactions.get_by_id(rid).bounds = (0.0, 0.0)
            for name, cap in (supplements or {}).items():
                by_name[name.lower()][0].lower_bound = -cap
            t = time.time()
            v = model.slim_optimize(error_value=float("nan"))
            return v, time.time() - t

    B, dt = solve(P.BIOMASS_RXN)
    rows.append(["biomass_max_WT", f"{B:.6g}", f"{base['B_wt']:.6g}", f"{dt:.1f}"])
    for oid in ["GDP-Man[c]", "UDP-GlcNAc[c]", "LLO[r]", "GPI-anchor[r]", "CMP-Sia[g]", "PAPS[g]"]:
        v, dt = solve("DM_" + oid, bio_lb=base["B_min"])
        rows.append([f"{oid}_WT_growth30", f"{v:.6g}", f"{base['objectives'][oid]['J_grow']:.6g}", f"{dt:.1f}"])
    # knockout states (strict, all annotated reactions) and one supplement each
    import annotate as A
    gm = {g["gene"]: g for g in C.map_cdg_genes(system)}
    sysrx = system["rxn_ids"]
    tests = [("MPI", "GDP-Man[c]", {}), ("MPI", "GDP-Man[c]", {"mannose": 0.5}),
             ("PMM2", "GDP-Man[c]", {"mannose": 0.5}), ("GFUS", "GDP-Fuc[c]", {"6-deoxy-L-galactose": 0.5}),
             ("PGM1", "UDP-Glc[c]", {"galactose": 0.5}), ("CAD", "UDP-Glc[c]", {"uridine": 0.5})]
    for gene, oid, sup in tests:
        cols = system["gene_rxn_strict"][gm[gene]["ensembl_model"]]
        ko = [sysrx[c] for c in cols]
        # same mode logic as the screen: growth-constrained if feasible, else capacity
        v, dt = solve("DM_" + oid, bio_lb=base["B_min"], ko=ko, supplements=sup)
        mode = "growth"
        if v != v:
            v, dt = solve("DM_" + oid, bio_lb=0.0, ko=ko, supplements=sup)
            mode = "capacity"
        # HiGHS value
        from workers import init_worker, _W
        if "lp" not in _W:
            init_worker(system, base, [])
        lp = _W["lp"]
        lp.reset_all()
        for c in cols:
            lp.set_bounds(c, 0.0, 0.0)
        for name, cap in sup.items():
            lp.set_bounds(system["exchange_by_name"][name.lower()][0], -cap, 1000.0)
        lp.set_bounds(system["biomass_col"], base["B_min"] if mode == "growth" else 0.0, 1000.0)
        ok, vh = lp.maximize(system["demand_cols"][oid])
        lp.reset_all()
        rows.append([f"{gene}_KO_{oid}_{mode}_{'+'.join(sup) or 'none'}", f"{v:.6g}", f"{vh:.6g}", f"{dt:.1f}"])
    with open(C.RESULTS / "solver_crosscheck.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["test", "GLPK_via_COBRApy", "HiGHS_screen", "glpk_seconds"])
        w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
