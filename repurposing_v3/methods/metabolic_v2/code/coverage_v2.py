"""Knockout coverage of the general objective set on a model variant (Stage 1 coverage report, Stage 2 input).

For every objective: wild-type maximum with biomass >= 30 % of its maximum (J_wt) and without (J_cap); then for
every gene the knockout maximum (strict: all reactions whose GPR contains the gene; gpr-aware: reactions that stop
when only this gene is deleted).  An objective is lost when the knockout maximum is <= 80 % of the wild type
(growth-lethal knockouts are compared with J_cap without the growth floor, as in the first program).
Exactness shortcut: a stored feasible solution (from the wild type or from an earlier knockout that kept
>= 80 % of J_wt) that carries no flux through a gene's reactions proves that gene's knockout is not lost.

Usage: .venv/bin/python -I code/coverage_v2.py <tag> [--workers 3]
Output: build/coverage_<tag>.pkl, results/stage1/coverage_<tag>_genes.csv
"""
from __future__ import annotations

import argparse
import csv
import multiprocessing as mp
import os
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import protocol_v2 as P2   # noqa: E402
import cdgx_core as X      # noqa: E402

TOL = 1e-9
_W = {}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def _init(system, genes):
    _W["s"] = system
    _W["genes"] = genes
    _W["lp"] = X.LPModel(S=system["S"], lb=system["lb"], ub=system["ub"])


def _solve(lp, col, floor_col, floor):
    lp.set_bounds(floor_col, floor, lp.base_ub[floor_col]) if floor_col is not None else None
    ok, v = lp.maximize(col)
    return ok, v


def task_objective(oid):
    s, lp, genes = _W["s"], _W["lp"], _W["genes"]
    col = s["obj_col"][oid]
    bcol = s["biomass_col"]
    lp.reset_all()
    ok, B = lp.maximize(bcol)
    B_min = P2.BIOMASS_FRACTION * B
    is_biomass = col == bcol
    if is_biomass:
        J_wt, J_cap, floor = B, B, 0.0
        v_wt = lp.flux()
    else:
        lp.set_bounds(bcol, 0.0, 1000.0)
        okc, J_cap = lp.maximize(col)
        lp.set_bounds(bcol, B_min, 1000.0)
        okw, J_wt = lp.maximize(col)
        J_wt = J_wt if okw else 0.0
        v_wt = lp.flux() if okw else None
        floor = B_min
    out = dict(oid=oid, J_wt=J_wt, J_cap=J_cap, B_wt=B, producible=J_wt > P2.MIN_PRODUCIBLE_FLUX, strict={}, gprko={},
               n_lp=0)
    if not out["producible"]:
        lp.reset_all()
        return out
    thr = (1.0 - P2.LOSS_THRESHOLD)
    for mode in _W.get("modes", ("strict",)):
        store = [np.abs(v_wt) > TOL]
        gmap = s["gene_rxn_strict"] if mode == "strict" else s["gene_rxn_gprko"]
        for g in genes:
            cols = gmap.get(g, [])
            if not cols:
                continue
            if any(not st[cols].any() for st in store):
                continue
            lp.reset_all()
            for c in cols:
                lp.set_bounds(c, 0.0, 0.0)
            if not is_biomass:
                lp.set_bounds(bcol, floor, 1000.0)
            ok, J = lp.maximize(col)
            out["n_lp"] += 1
            if ok and J > thr * J_wt:
                if len(store) < 400:
                    store.append(np.abs(lp.flux()[: len(s["lb"])]) > TOL)
                continue
            rec = dict(J=J if ok else 0.0, mode="growth", ratio=(J / J_wt if ok else 0.0))
            if not ok and not is_biomass:
                lp.set_bounds(bcol, 0.0, 1000.0)
                ok2, J2 = lp.maximize(col)
                out["n_lp"] += 1
                J2 = J2 if ok2 else 0.0
                rec = dict(J=J2, mode="no_growth", ratio=J2 / J_cap if J_cap > TOL else 0.0)
                if rec["ratio"] > thr:
                    continue
            out[mode][g] = rec
    lp.reset_all()
    return out


def run(tag, workers=3, genes=None, medium=None, part_dir=None):
    model = X.load_model(tag)
    system = X.build_system(model, medium)
    if genes is None:
        genes = sorted(g.id for g in model.genes)
    genes = [g for g in genes if g in system["gene_rxn_strict"]]
    oids = [o for o, _, _ in system["objectives"]]
    log(f"{tag}: {len(oids)} objectives, {len(genes)} genes, {len(system['rxn_ids'])} columns")
    t = time.time()
    res = {}
    ctx = mp.get_context("spawn")
    todo = list(oids)
    if part_dir is not None:
        part_dir.mkdir(parents=True, exist_ok=True)
        for oid in oids:
            pf = part_dir / (oid.replace("/", "_") + ".pkl")
            if pf.exists():
                res[oid] = pickle.load(open(pf, "rb"))
        todo = [o for o in oids if o not in res]
        log(f"{tag}: {len(res)} objectives restored from checkpoints, {len(todo)} to run")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx, initializer=_init, initargs=(system, genes)) as ex:
        for r in ex.map(task_objective, todo, chunksize=1):
            res[r["oid"]] = r
            if part_dir is not None:
                with open(part_dir / (r["oid"].replace("/", "_") + ".pkl"), "wb") as f:
                    pickle.dump(r, f)
            log(f"  {len(res)}/{len(oids)} {r['oid']}: {r['n_lp']} LPs, lost strict {len(r['strict'])}")
    log(f"{tag}: done in {time.time()-t:.0f}s, {sum(r['n_lp'] for r in res.values())} knockout LPs")
    return dict(tag=tag, objectives=system["objectives"], res=res, genes=genes,
                gene_rxn_strict={g: len(c) for g, c in system["gene_rxn_strict"].items()})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tag")
    ap.add_argument("--workers", type=int, default=int(os.environ.get("CDG_WORKERS", "3")))
    ap.add_argument("--genes", help="file with Ensembl gene ids (default: all model genes)")
    a = ap.parse_args()
    genes = sorted({l.strip() for l in open(a.genes) if l.strip()}) if a.genes else None
    out = run(a.tag, min(a.workers, 3), genes=genes, part_dir=ROOT / "build" / f"cov_parts_{a.tag}")
    with open(ROOT / "build" / f"coverage_{a.tag}.pkl", "wb") as f:
        pickle.dump(out, f)
    (ROOT / "results" / "stage1").mkdir(parents=True, exist_ok=True)
    with open(ROOT / "results" / "stage1" / f"coverage_{a.tag}_wt.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["objective", "target", "class", "J_wt_growth30", "J_capacity", "producible", "n_lost_strict", "n_lost_gprko"])
        for oid, tgt, cls in out["objectives"]:
            r = out["res"][oid]
            w.writerow([oid, tgt, cls, f"{r['J_wt']:.6g}", f"{r['J_cap']:.6g}", r["producible"], len(r["strict"]), len(r["gprko"])])


if __name__ == "__main__":
    main()
