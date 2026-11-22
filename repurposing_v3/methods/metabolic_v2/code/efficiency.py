"""Efficiency / path-length tie-breakers for supplement hits (knockout state, best objective per candidate)."""
from __future__ import annotations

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
import workers as W           # noqa: E402
import workers_eff as WE      # noqa: E402

BUILD = C.BUILD


def main():
    system = C.get_system()
    base = pickle.load(open(BUILD / "baseline.pkl", "rb"))
    covd = pickle.load(open(BUILD / "coverage.pkl", "rb"))
    resd = pickle.load(open(BUILD / "rescue.pkl", "rb"))
    genes, cov = covd["genes"], covd["res"]
    gene_by = {g["gene"]: g for g in genes}
    objs = list(system["demand_cols"].keys())
    # KO restoration per (gene, cand): {oid: f}
    ko = defaultdict(lambda: defaultdict(dict))
    for r in resd["out"]:
        if r["rho"] == 0.0:
            for c, f in r["restored"].items():
                ko[r["gene"]][c][r["oid"]] = f
    tasks = []
    for gene, per_c in ko.items():
        st = cov[gene]["states"][0.0]
        lost = [o for o in objs if o in st and st[o]["lost"]]
        by_obj = defaultdict(list)
        for c, fs in per_c.items():
            mean = float(np.mean([fs.get(o, 0.0) for o in lost])) if lost else 0.0
            if mean < P.RESTORED_HIT_THRESHOLD:
                continue
            # objective with the largest restored flux for this candidate
            best = max(fs, key=lambda o: fs[o] * (st[o]["J_ref"] - st[o]["J_def"]))
            by_obj[best].append((c, fs[best]))
        for oid, items in by_obj.items():
            tasks.append((gene, gene_by[gene]["cols"], oid, st[oid], items))
    print(f"efficiency tasks: {len(tasks)}; candidate evaluations: {sum(len(t[4]) for t in tasks)}", flush=True)
    t0 = time.time()
    out = {}
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=int(os.environ.get("CDG_WORKERS", "9")), mp_context=ctx,
                             initializer=W.init_worker, initargs=(system, base, [])) as ex:
        for r in ex.map(WE.task_eff, tasks, chunksize=1):
            for c, (up, n_new) in r["eff"].items():
                out[(r["gene"], c)] = dict(oid=r["oid"], uptake=up, n_new=n_new, lost=r["lost"],
                                           wt_ratio=r["wt_ratio"].get(c, float("nan")),
                                           cost=r["cost"].get(c, float("nan")), plen=r["plen"].get(c, 99))
    pickle.dump(out, open(BUILD / "efficiency.pkl", "wb"))
    print(f"efficiency done in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
