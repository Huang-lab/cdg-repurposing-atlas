"""Sensitivity analyses (not part of the frozen primary result; nothing here changes hits.csv).

Variants
  generous       : 10x larger amino-acid / vitamin caps, glucose 5, O2 50 (growth ~1.3 / h instead of 0.13 / h)
  no_salvage     : hypoxanthine and thymidine removed from the medium
For each variant: baseline, knockout coverage of all modelled genes, and the supplement screen of the
knockout state for the genes listed in FOCUS.  Writes results/sensitivity_<variant>.csv.
"""
from __future__ import annotations

import csv
import multiprocessing as mp
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import protocol as P          # noqa: E402
import hgem_core as C         # noqa: E402
import screen as S            # noqa: E402
import workers as W           # noqa: E402
import annotate as A          # noqa: E402

FOCUS = ["MPI", "PMM2", "PGM1", "GFUS", "CAD", "GALE", "UGP2", "GMPPB", "GFPT1", "GNPNAT1"]


def apply_variant(name):
    if name == "generous":
        for k in P.AMINO_ACIDS:
            P.MEDIUM[k] = 1.0
        P.MEDIUM["glutamine"] = 1.0
        for k in P.VITAMINS_AND_LIPIDS:
            P.MEDIUM[k] = 0.1
        P.MEDIUM.update({"glucose": 5.0, "O2": 50.0, "Pi": 5.0, "sulfate": 1.0, "Fe2+": 1.0, "zinc": 1.0, "Cu2+": 1.0})
    elif name == "no_salvage":
        P.MEDIUM.pop("hypoxanthine"); P.MEDIUM.pop("thymidine")
    else:
        raise SystemExit("unknown variant")


def main(variant):
    apply_variant(variant)
    system = C.build_system()
    t0 = time.time()
    base = S.compute_baseline(system)
    print(f"[{variant}] B_wt={base['B_wt']:.4f}; baseline {time.time()-t0:.0f}s", flush=True)
    gm = C.map_cdg_genes(system)
    genes = []
    for g in gm:
        g = dict(g)
        e = g["ensembl_model"]
        g["cols"] = system["gene_rxn_strict"].get(e, []) if e else []
        g["cols_gprko"] = system["gene_rxn_gprko"].get(e, []) if e else []
        genes.append(g)
    cand_info = S.candidate_columns(system)
    cand = [c for c, _ in cand_info]
    ctx = mp.get_context("spawn")
    cov = {}
    with ProcessPoolExecutor(max_workers=int(os.environ.get("CDG_WORKERS", "9")), mp_context=ctx,
                             initializer=W.init_worker, initargs=(system, base, cand)) as ex:
        tasks = [(g["gene"], g["cols"], g["cols_gprko"]) for g in genes if g["cols"]]
        for r in ex.map(W.task_coverage, tasks, chunksize=1):
            cov[r["gene"]] = r
        print(f"[{variant}] coverage done {time.time()-t0:.0f}s", flush=True)
        rtasks = []
        gb = {g["gene"]: g for g in genes}
        for gene in FOCUS:
            if gene not in cov:
                continue
            for oid, ev in cov[gene]["states"][0.0].items():
                if ev["lost"]:
                    rtasks.append((gene, gb[gene]["cols"], 0.0, oid, ev))
        rres = list(ex.map(W.task_rescue, rtasks, chunksize=1))
    print(f"[{variant}] rescue done {time.time()-t0:.0f}s", flush=True)
    objectives = list(system["demand_cols"])
    rows = []
    for g in genes:
        if not g["cols"] or g["gene"] not in cov:
            continue
        r = cov[g["gene"]]
        ko = r["states"][0.0]
        lost = [o for o in objectives if ko[o]["lost"]]
        rows.append([g["gene"], "coverage", len(lost), ";".join(lost), f"{r['B_ko']/base['B_wt']:.3f}", "", ""])
    byg = {}
    for r in rres:
        byg.setdefault(r["gene"], []).append(r)
    for gene, rs in byg.items():
        lost_n = len(rs)
        agg = {}
        for r in rs:
            for c, f in r["restored"].items():
                agg.setdefault(c, []).append(f)
        scored = sorted(((float(np.sum(v)) / lost_n, c) for c, v in agg.items()), reverse=True)
        top = [(A.standard_name(dict(cand_info)[c]["name"]), round(s, 2)) for s, c in scored[:25] if s >= 0.5]
        rows.append([gene, "rescue_top", lost_n, "", "", ";".join(f"{n}:{s}" for n, s in top), ""])
    out = C.RESULTS / f"sensitivity_{variant}.csv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", "kind", "n_lost_KO_objectives", "lost_objectives", "growth_ratio_KO", "top_supplements_mean_restored>=0.5", "note"])
        w.writerows(rows)
    print("wrote", out, flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
