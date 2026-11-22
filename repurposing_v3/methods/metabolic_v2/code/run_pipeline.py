"""Driver for the in-silico rescue perturbation screen.

Usage:  python -I code/run_pipeline.py [stage ...]
Stages: baseline coverage rescue suppressor_verify   (default: all, in order)
Everything is cached in build/*.pkl so that stages can be re-run independently.
The truth set is NOT read here (see benchmark.py).
"""
from __future__ import annotations

import csv
import multiprocessing as mp
import os
import pickle
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import protocol as P          # noqa: E402
import hgem_core as C         # noqa: E402
import screen as S            # noqa: E402
import workers as W           # noqa: E402

BUILD, RESULTS = C.BUILD, C.RESULTS
N_WORKERS = int(os.environ.get("CDG_WORKERS", "9"))

GLYCO_SUBSYSTEMS = {
    "N-glycan metabolism", "O-glycan metabolism", "Amino sugar and nucleotide sugar metabolism",
    "Fructose and mannose metabolism", "Galactose metabolism", "Glycosylphosphatidylinositol (GPI)-anchor biosynthesis",
    "Chondroitin / heparan sulfate biosynthesis", "Keratan sulfate biosynthesis", "Blood group biosynthesis",
    "Glycosphingolipid biosynthesis-ganglio series", "Glycosphingolipid biosynthesis-globo series",
    "Glycosphingolipid biosynthesis-lacto and neolacto series", "Glycosphingolipid metabolism",
    "Pentose and glucuronate interconversions", "Protein modification", "Sulfur metabolism",
    "Starch and sucrose metabolism", "Terpenoid backbone biosynthesis",
}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def save(obj, name):
    with open(BUILD / name, "wb") as f:
        pickle.dump(obj, f, protocol=pickle.HIGHEST_PROTOCOL)


def load(name):
    with open(BUILD / name, "rb") as f:
        return pickle.load(f)


def make_pool(system, base, cand_cols):
    ctx = mp.get_context("spawn")
    return ProcessPoolExecutor(max_workers=N_WORKERS, mp_context=ctx, initializer=W.init_worker,
                               initargs=(system, base, cand_cols))


# ----------------------------------------------------------------------------
def stage_baseline():
    system = C.get_system(rebuild=True)
    t = time.time()
    base = S.compute_baseline(system)
    log(f"baseline done in {time.time()-t:.0f}s; B_wt={base['B_wt']:.4f}")
    save(base, "baseline.pkl")
    RESULTS.mkdir(exist_ok=True)
    with open(RESULTS / "wt_baseline.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["objective", "metabolite_id", "comment", "J_wt_growth30", "J_wt_capacity", "reference_flux_available"])
        cm = {o: (m, c) for o, m, c in P.OBJECTIVES}
        for oid, rec in base["objectives"].items():
            w.writerow([oid, cm[oid][0], cm[oid][1], f"{rec['J_grow']:.6g}", f"{rec['J_cap']:.6g}", rec["v_ref"] is not None])
    return system, base


def mapped_genes(system):
    gm = C.map_cdg_genes(system)
    out = []
    for g in gm:
        cols = system["gene_rxn_strict"].get(g["ensembl_model"], []) if g["ensembl_model"] else []
        g = dict(g)
        g["cols"] = cols
        g["cols_gprko"] = system["gene_rxn_gprko"].get(g["ensembl_model"], []) if g["ensembl_model"] else []
        out.append(g)
    return out


def stage_coverage(system, base):
    genes = mapped_genes(system)
    cand = [c for c, _ in S.candidate_columns(system)]
    tasks = [(g["gene"], g["cols"], g["cols_gprko"]) for g in genes if g["cols"]]
    log(f"coverage: {len(tasks)} modelled genes, {len(cand)} candidate supplements")
    t = time.time()
    res = {}
    with make_pool(system, base, cand) as ex:
        for r in ex.map(W.task_coverage, tasks, chunksize=1):
            res[r["gene"]] = r
    log(f"coverage done in {time.time()-t:.0f}s")
    save(dict(genes=genes, res=res), "coverage.pkl")
    return genes, res


def stage_rescue(system, base, genes, cov):
    cand_info = S.candidate_columns(system)
    cand = [c for c, _ in cand_info]
    tasks = []
    for g in genes:
        if not g["cols"] or g["gene"] not in cov:
            continue
        for rho in (0.0, P.RESIDUAL_ACTIVITY):
            for oid, ev in cov[g["gene"]]["states"][rho].items():
                if ev["lost"]:
                    tasks.append((g["gene"], g["cols"], rho, oid, ev))
    log(f"rescue: {len(tasks)} (gene, state, objective) tasks")
    # biggest first for load balancing is unknown; keep order
    t = time.time()
    out = []
    with make_pool(system, base, cand) as ex:
        for i, r in enumerate(ex.map(W.task_rescue, tasks, chunksize=1)):
            out.append(r)
            if (i + 1) % 100 == 0:
                log(f"  rescue {i+1}/{len(tasks)}  ({time.time()-t:.0f}s)")
    log(f"rescue done in {time.time()-t:.0f}s")
    save(dict(tasks=tasks, out=out, cand_info=cand_info), "rescue.pkl")
    return out


def stage_suppressor_verify(system, base, genes, cov):
    """Exhaustive, literal suppressor screen (50 %, 90 %, 100 % inhibition of every gene-annotated
    reaction) on a few deficient states, to verify that tightening a bound can never raise a maximised flux.
    States are chosen by a fixed rule: the KO states with the most lost objectives among genes whose
    knockout still grows, ties broken alphabetically; the first lost objective of each is used."""
    gene_rxn_cols = [j for j, gs in enumerate(system["rxn_genes"]) if gs]
    cand = []
    pool = []
    for g in genes:
        if not g["cols"] or g["gene"] not in cov:
            continue
        r = cov[g["gene"]]
        lost = [o for o, e in r["states"][0.0].items() if e["lost"]]
        if lost and r["B_ko"] >= base["B_min"]:
            pool.append((-len(lost), g["gene"], lost[0], g))
    pool.sort(key=lambda x: (x[0], x[1]))
    tasks, picked = [], []
    for _, gene, oid, g in pool[:P.SUPPRESSOR_VERIFY_STATES]:
        tasks.append((gene, g["cols"], 0.0, oid, cov[gene]["states"][0.0][oid], gene_rxn_cols))
        picked.append((gene, oid))
    log(f"suppressor verification: {len(tasks)} states {picked}")
    t = time.time()
    out = []
    with make_pool(system, base, cand) as ex:
        for r in ex.map(W.task_suppressor_verify, tasks, chunksize=1):
            out.append(r)
    log(f"suppressor verification done in {time.time()-t:.0f}s")
    save(out, "suppressor_verify.pkl")
    return out


# ----------------------------------------------------------------------------
if __name__ == "__main__":
    stages = sys.argv[1:] or ["baseline", "coverage", "rescue", "suppressor_verify"]
    BUILD.mkdir(exist_ok=True)
    RESULTS.mkdir(exist_ok=True)
    if "baseline" in stages or not (BUILD / "baseline.pkl").exists():
        system, base = stage_baseline()
    else:
        system, base = C.get_system(), load("baseline.pkl")
    if "coverage" in stages:
        genes, cov = stage_coverage(system, base)
    else:
        d = load("coverage.pkl"); genes, cov = d["genes"], d["res"]
    if "rescue" in stages:
        stage_rescue(system, base, genes, cov)
    if "suppressor_verify" in stages:
        stage_suppressor_verify(system, base, genes, cov)
    log("pipeline stages finished:", stages)
