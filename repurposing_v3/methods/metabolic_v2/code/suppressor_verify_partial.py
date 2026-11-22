"""Non-trivial monotonicity check: literal suppressor screen on a deficient state whose maximised objective is
POSITIVE (ALDOB knockout, CMP-Sia[c], 77 % of wild type), so an inhibition could in principle move the optimum.
Splits the reaction list over the worker pool.  Writes results/suppressor_lp_verification_partial.csv."""
import csv, multiprocessing as mp, os, pickle, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import protocol as P, hgem_core as C, workers as W

def main():
    system = C.get_system()
    base = pickle.load(open(C.BUILD / "baseline.pkl", "rb"))
    covd = pickle.load(open(C.BUILD / "coverage.pkl", "rb"))
    g = [x for x in covd["genes"] if x["gene"] == "ALDOB"][0]
    oid = "CMP-Sia[c]"
    ev = covd["res"]["ALDOB"]["states"][0.0][oid]
    rx = [j for j, gs in enumerate(system["rxn_genes"]) if gs]
    chunks = [rx[i::36] for i in range(36)]
    tasks = [("ALDOB", g["cols"], 0.0, oid, ev, ch) for ch in chunks]
    ctx = mp.get_context("spawn")
    t0 = time.time()
    rows = []
    with ProcessPoolExecutor(max_workers=int(os.environ.get("CDG_WORKERS", "9")), mp_context=ctx, initializer=W.init_worker,
                             initargs=(system, base, [])) as ex:
        res = list(ex.map(W.task_suppressor_verify, tasks, chunksize=1))
    J0 = res[0]["J0"]
    allr = [(c, l, J) for r in res for c, l, J in r["results"] if J == J]
    d = np.array([J - J0 for c, l, J in allr])
    lost = ev["J_ref"] - ev["J_def"]
    out = C.RESULTS / "suppressor_lp_verification_partial.csv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["deficient_gene", "objective", "J_deficient", "J_wild_type", "n_inhibitions_tested", "max_dJ", "min_dJ",
                    "n_with_dJ_above_1e-7", "n_with_dJ_below_minus_1e-3"])
        w.writerow(["ALDOB", oid, f"{J0:.6g}", f"{ev['J_ref']:.6g}", len(allr), f"{d.max():.3g}", f"{d.min():.3g}",
                    int((d > 1e-7).sum()), int((d < -1e-3).sum())])
    print("done", time.time() - t0, len(allr), d.max(), d.min(), int((d > 1e-7).sum()), int((d < -1e-3).sum()))


if __name__ == "__main__":
    main()
