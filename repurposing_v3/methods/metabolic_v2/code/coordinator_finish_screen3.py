"""Coordinator helper: finish the remaining checkpointed tasks of metabolic_v2/code/screen_v2.py in parallel slices.

Writes exactly the checkpoint files screen_v2.run() would write (build/screen_parts_primary/<gene>__<oid>.pkl, the dict returned by
screen_v2.task), so that a later `screen_v2.py primary` restores every task from checkpoints and only assembles screen_primary.pkl.
Usage: finish_screen.py <slice> <n_slices>
"""
import csv, pickle, sys, time, os
from pathlib import Path
ROOT = Path("/private/tmp/claude-502/-Users-kuan-lin-huang-Downloads-CDG/94fc41b8-0880-4ded-8b63-aa4aa9eeb637/scratchpad/repurposing/metabolic_v2")
sys.path.insert(0, str(ROOT / "code"))
import cdgx_core as X
import screen_v2 as SV


import highspy
STATS = {"fallback": 0, "failed": 0}
FIRST_LIMIT = float(os.environ.get("CDG_FIRST_LIMIT", "20"))   # tiny value forces every LP down the fallback path (regression test)

def solve_robust(self):
    """HiGHS simplex with a per-solve time limit (HiGHS counts time_limit against the cumulative run time of the object, so the
    limit is set relative to getRunTime()); on a stall: cleared basis + presolve, then interior point with crossover.
    The LP optimum is unique, so a fallback changes the route to the value, not the value (tolerance 1e-8)."""
    h = self.h
    def run(limit):
        h.setOptionValue("time_limit", h.getRunTime() + float(limit))
        h.run()
        return h.getModelStatus()
    st = run(FIRST_LIMIT)
    if st != self.OPT:
        STATS["fallback"] += 1
        h.clearSolver()
        h.setOptionValue("presolve", "on")
        st = run(40.0)
        if st != self.OPT:
            h.clearSolver()
            h.setOptionValue("solver", "ipm")
            st = run(180.0)
            h.setOptionValue("solver", "simplex")
        h.setOptionValue("presolve", "off")
        if st != self.OPT:
            STATS["failed"] += 1
    h.setOptionValue("time_limit", highspy.kHighsInf)
    if st != self.OPT:
        return False, 0.0
    return True, h.getInfo().objective_function_value * self.obj_sign

X.LPModel.solve = solve_robust

sl, ns = int(sys.argv[1]), int(sys.argv[2])
tag = "primary"
model = X.load_model(tag)
system = X.build_system(model)
lp = X.LPModel(S=system["S"], lb=system["lb"], ub=system["ub"])
ok, B = lp.maximize(system["biomass_col"])
lmap = list(csv.DictReader(open(ROOT / "build" / "library_map.csv")))
species = sorted({r["exchange_species"] for r in lmap if r["exchange_species"]})
cand = [(system["exchange_col"][m], m) for m in species if m in system["exchange_col"]]
cov = pickle.load(open(ROOT / "build" / f"coverage_{tag}.pkl", "rb"))
part = ROOT / "build" / f"screen_parts_{tag}"
tasks = []
for oid, r in cov["res"].items():
    if not r["producible"]:
        continue
    for g, rec in r["strict"].items():
        ref = r["J_wt"] if rec["mode"] == "growth" else r["J_cap"]
        if rec["J"] <= SV.BLOCKED * ref:
            tasks.append((g, system["gene_rxn_strict"][g], oid, rec, ref, rec["mode"]))
todo = [t for t in tasks if not (part / f"{t[0]}__{t[2].replace('/', '_')}.pkl").exists()]
mine = [t for i, t in enumerate(todo) if i % ns == sl]
print(time.strftime("%H:%M:%S"), f"slice {sl}/{ns}: {len(mine)} of {len(todo)} missing tasks", flush=True)
SV._init(system, cand, B)
if len(sys.argv) > 3 and sys.argv[3] == "verify":
    import numpy as np
    chk = [t for t in tasks if t[0] in set(sys.argv[4:]) and t[2] == 'biomass' and (part / f"{t[0]}__{t[2].replace('/', '_')}.pkl").exists()]
    for t in chk:
        old = pickle.load(open(part / f"{t[0]}__{t[2].replace('/', '_')}.pkl", "rb"))
        SV._W["lp"].h.clearSolver()
        t0 = time.time(); new = SV.task(t)
        same_keys = set(old["restored"]) == set(new["restored"])
        dmax = max([abs(old["restored"][k] - new["restored"][k]) for k in old["restored"] if k in new["restored"]] + [0.0])
        print("VERIFY", t[0], t[2], f"old n_lp={old['n_lp']} restored={len(old['restored'])} | new n_lp={new['n_lp']} restored={len(new['restored'])} | same species set={same_keys} max|d|={dmax:.2e} J0 diff={abs(old['J0']-new['J0']):.1e} {time.time()-t0:.1f}s fallbacks={STATS['fallback']} failed={STATS['failed']}", flush=True)
    sys.exit(0)
for t in mine:
    t0 = time.time()
    print(time.strftime("%H:%M:%S"), "start", t[0], t[2], flush=True)
    SV._W["lp"].h.clearSolver()          # fresh simplex basis for every task: a stale warm start can stall HiGHS
    r = SV.task(t)
    pf = part / f"{r['gene']}__{r['oid'].replace('/', '_')}.pkl"
    tmp = pf.with_suffix(".tmp")
    with open(tmp, "wb") as f:
        pickle.dump(r, f)
    os.replace(tmp, pf)
    print(time.strftime("%H:%M:%S"), "done", t[0], t[2], f"n_lp={r['n_lp']} restored={len(r['restored'])} {time.time()-t0:.1f}s fallbacks_so_far={STATS['fallback']} failed_so_far={STATS['failed']}", flush=True)
print("SLICE DONE", sl, flush=True)
