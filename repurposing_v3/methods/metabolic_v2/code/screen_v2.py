"""Stage 2a supplement screen over the frozen nutrient library.

For every gene with at least one blocked objective in the strict knockout (maximum <= 5 % of wild type, first-program
amendment A4), every mapped library species (build/library_map.csv) is tested alone: its exchange is opened for
uptake at (medium cap + 15 x the wild-type objective flux).  Exact group testing finds all single restoring species:
opening a set of species can only raise the maximum, so a set with no gain contains no restoring species.
Restored fraction = (J_sup - J_ko) / (J_ref - J_ko), clipped to [0, 1]; J_ref is J_wt (growth floor kept) or J_cap
(growth-lethal knockout, no floor).

Score of (gene, species) = mean restored fraction over the gene's blocked objectives, rounded to 1e-4, plus
deterministic tie-breaks: + 1e-5 if a true bypass for at least one objective (the species is not the objective
metabolite itself), + 1e-6 x route rank (2 known transporter, 1 Human-GEM gene-free route, 0 gap-filled only).

Usage: .venv/bin/python -I code/screen_v2.py <tag> [--genes FILE] [--out NAME]
Output: build/screen_<name>.pkl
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
import cdgx_core as X        # noqa: E402
import protocol_v2 as P2     # noqa: E402

BLOCKED = 0.05
CAP_FACTOR = 15.0
GAIN_TOL = 1e-7
_W = {}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def _init(system, cand, B):
    _W.update(s=system, cand=cand, B=B, lp=X.LPModel(S=system["S"], lb=system["lb"], ub=system["ub"]))


def _solve(lp, col, cols_open, caps, bcol, floor):
    for j, c in zip(cols_open, caps):
        lp.set_bounds(j, -c, lp.base_ub[j])
    lp.set_bounds(bcol, floor, 1000.0)
    ok, J = lp.maximize(col)
    for j in cols_open:
        lp.set_bounds(j, lp.base_lb[j], lp.base_ub[j])
    return J if ok else 0.0


def task(args):
    gene, cols, oid, rec, J_ref, mode = args
    s, lp, cand, B = _W["s"], _W["lp"], _W["cand"], _W["B"]
    col, bcol = s["obj_col"][oid], s["biomass_col"]
    floor = P2.BIOMASS_FRACTION * B if (mode == "growth" and col != bcol) else 0.0
    lp.reset_all()
    lp.h.clearSolver()      # fresh LP state per task (a stale warm start stalled one run for an hour)
    for c in cols:
        lp.set_bounds(c, 0.0, 0.0)
    lp.set_bounds(bcol, floor, 1000.0)
    ok, J0 = lp.maximize(col)
    J0 = J0 if ok else 0.0
    ex = [j for j, _ in cand]
    caps = [max(0.0, -s["lb"][j]) + CAP_FACTOR * J_ref for j in ex]
    found = {}
    n_lp = [0]

    def rec_test(idx):
        n_lp[0] += 1
        J = _solve(lp, col, [ex[i] for i in idx], [caps[i] for i in idx], bcol, floor)
        if J <= J0 + GAIN_TOL:
            return
        if len(idx) == 1:
            found[cand[idx[0]][1]] = min(1.0, max(0.0, (J - J0) / (J_ref - J0))) if J_ref > J0 else 0.0
            return
        h = len(idx) // 2
        rec_test(idx[:h]); rec_test(idx[h:])
    rec_test(list(range(len(cand))))
    lp.reset_all()
    return dict(gene=gene, oid=oid, J0=J0, J_ref=J_ref, mode=mode, restored=found, n_lp=n_lp[0])


def run(tag, genes=None, out=None, workers=3):
    model = X.load_model(tag)
    system = X.build_system(model)
    lp = X.LPModel(S=system["S"], lb=system["lb"], ub=system["ub"])
    ok, B = lp.maximize(system["biomass_col"])
    lmap = list(csv.DictReader(open(ROOT / "build" / "library_map.csv")))
    species = sorted({r["exchange_species"] for r in lmap if r["exchange_species"]})
    cand = [(system["exchange_col"][m], m) for m in species if m in system["exchange_col"]]
    cov_file = ROOT / "build" / f"coverage_{tag}.pkl"
    if genes is not None or not cov_file.exists():
        import coverage_v2 as CV
        cov = CV.run(tag, workers, genes=genes, part_dir=ROOT / "build" / f"cov_parts_{out or tag}")
    else:
        cov = pickle.load(open(cov_file, "rb"))
    tasks = []
    for oid, r in cov["res"].items():
        if not r["producible"]:
            continue
        for g, rec in r["strict"].items():
            if genes is not None and g not in genes:
                continue
            ref = r["J_wt"] if rec["mode"] == "growth" else r["J_cap"]
            if rec["J"] <= BLOCKED * ref:
                tasks.append((g, system["gene_rxn_strict"][g], oid, rec, ref, rec["mode"]))
    log(f"{tag}: {len(tasks)} (gene, blocked objective) tasks over {len({t[0] for t in tasks})} genes, {len(cand)} species")
    t = time.time()
    res = []
    part = ROOT / "build" / f"screen_parts_{out or tag}"
    part.mkdir(parents=True, exist_ok=True)
    todo = []
    for tk in tasks:
        pf = part / f"{tk[0]}__{tk[2].replace('/', '_')}.pkl"
        if pf.exists():
            res.append(pickle.load(open(pf, "rb")))
        else:
            todo.append(tk)
    log(f"  {len(res)} tasks restored from checkpoints, {len(todo)} to run")
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx, initializer=_init, initargs=(system, cand, B)) as ex:
        for i, r in enumerate(ex.map(task, todo, chunksize=1)):
            res.append(r)
            with open(part / f"{r['gene']}__{r['oid'].replace('/', '_')}.pkl", "wb") as f:
                pickle.dump(r, f)
            if (i + 1) % 50 == 0:
                log(f"  {i+1}/{len(todo)} ({time.time()-t:.0f}s)")
    log(f"{tag}: screen done in {time.time()-t:.0f}s, {sum(r['n_lp'] for r in res)} LPs")
    lost_all = {}
    for oid, r in cov["res"].items():
        for g in r["strict"]:
            lost_all.setdefault(g, []).append(oid)
    o = dict(tag=tag, res=res, cov_genes=cov["genes"], lost_strict=lost_all, objectives=cov["objectives"],
             species=species)
    with open(ROOT / "build" / f"screen_{out or tag}.pkl", "wb") as f:
        pickle.dump(o, f)
    return o


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("tag")
    ap.add_argument("--genes")
    ap.add_argument("--out")
    a = ap.parse_args()
    genes = None
    if a.genes:
        genes = [l.strip() for l in open(a.genes) if l.strip()]
    run(a.tag, genes, a.out, min(6, int(os.environ.get("CDG_WORKERS", "3"))))
