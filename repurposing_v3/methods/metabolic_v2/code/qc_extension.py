"""Quality gates of the cdgx extension (Stage 1).

G1 mass and charge balance of every added reaction (boundary supplies, sinks and exchanges are exempt; cofactor
   coupling entries are excluded by design).
G2 every added reaction can carry flux in at least one medium (all exchanges open for uptake at 10, a sink for
   every species, maximise and minimise each added reaction).
G3 Human-GEM essential metabolic tasks: same pass/fail in the extended variants as in the original model.
G4 wild-type invariance: the maximum of every general objective is unchanged by cofactor coupling (cofactors
   available), and the first-program objectives keep their wild-type values in the extended model.
Outputs: results/stage1/qc_*.csv and results/stage1/qc_summary.json
"""
from __future__ import annotations

import csv
import json
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import cdgx_core as X       # noqa: E402
import protocol_v2 as P2    # noqa: E402
import tasks_v2 as T        # noqa: E402

OUT = ROOT / "results" / "stage1"
ELEM = re.compile(r"([A-Z][a-z]?)(\d*)")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def fcount(f):
    d = defaultdict(int)
    for el, n in ELEM.findall(f or ""):
        d[el] += int(n) if n else 1
    return d


def added_reactions(tag):
    with open(ROOT / "build" / f"cdgx_{tag}_reaction_annotations.tsv", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def g1_balance(model, ann):
    rows = []
    for a in ann:
        if a["type"] not in ("reaction", "transport"):
            continue
        rx = model.reactions.get_by_id(a["reaction"])
        if len(rx.metabolites) < 2:
            rows.append((rx.id, a["type"], "exempt_boundary", "", ""))
            continue
        el = defaultdict(float)
        ch = 0.0
        for m, c in rx.metabolites.items():
            if abs(c) < 1e-5:
                continue           # cofactor coupling entries (EPS) are excluded by design
            for e, n in fcount(m.formula).items():
                el[e] += c * n
            ch += c * (m.charge or 0)
        bad = {e: round(v, 6) for e, v in el.items() if abs(v) > 1e-6}
        rows.append((rx.id, a["type"], "balanced" if not bad and abs(ch) < 1e-6 else "IMBALANCED",
                     json.dumps(bad), round(ch, 6)))
    return rows


def g2_flux(model, ann):
    from cobra import Reaction
    m = model.copy()
    for r in m.reactions:
        if len(r.metabolites) == 1 and list(r.metabolites)[0].compartment == "e":
            r.bounds = (-10.0, 1000.0)
    for met in m.metabolites:
        rx = Reaction("SINKQC_" + met.id)
        rx.add_metabolites({met: -1.0})
        m.add_reactions([rx])
        rx.bounds = (0.0, 1000.0)
    sysd = X.build_system(m, medium={}, objectives=[])
    # build_system re-applies a medium; reopen all exchanges for this gate
    lb = sysd["lb"].copy()
    for mid, j in sysd["exchange_col"].items():
        lb[j] = -10.0
    lp = X.LPModel(S=sysd["S"], lb=lb, ub=sysd["ub"])
    rows = []
    ids = sorted({a["reaction"] for a in ann if a["type"] in ("reaction", "transport", "exchange")})
    for rid in ids:
        j = sysd["ridx"][rid]
        okx, vmax = lp.maximize(j)
        okn, vmin = lp.minimize(j)
        vmin = -vmin if okn else 0.0
        cap = (okx and vmax > 1e-6) or (okn and vmin < -1e-6)
        rows.append((rid, round(vmax if okx else float("nan"), 6), round(vmin, 6), cap))
    return rows


def wt_maxima(model, objectives=None, medium=None):
    s = X.build_system(model, medium, objectives)
    lp = X.LPModel(S=s["S"], lb=s["lb"], ub=s["ub"])
    ok, B = lp.maximize(s["biomass_col"])
    out = {"biomass": B}
    lp.set_bounds(s["biomass_col"], P2.BIOMASS_FRACTION * B, 1000.0)
    for oid, _, _ in s["objectives"]:
        if s["obj_col"][oid] == s["biomass_col"]:
            continue
        ok, J = lp.maximize(s["obj_col"][oid])
        out[oid] = J if ok else float("nan")
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {}
    prim = X.load_model("primary")
    cof = X.load_model("cofactor")
    raw = X.load_model("raw")
    # G1 ------------------------------------------------------------------------------------------------------
    ann = added_reactions("primary")
    g1 = g1_balance(prim, ann)
    with open(OUT / "qc_g1_balance.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["reaction", "type", "status", "element_imbalance", "charge_imbalance"]); w.writerows(g1)
    summary["G1"] = {k: sum(1 for r in g1 if r[2] == k) for k in ("balanced", "IMBALANCED", "exempt_boundary")}
    log("G1", summary["G1"])
    # G2 ------------------------------------------------------------------------------------------------------
    g2 = g2_flux(prim, ann)
    with open(OUT / "qc_g2_flux_capability.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["reaction", "max_flux", "min_flux", "can_carry_flux"]); w.writerows(g2)
    summary["G2"] = dict(n=len(g2), capable=sum(1 for r in g2 if r[3]), blocked=[r[0] for r in g2 if not r[3]])
    log("G2", summary["G2"]["capable"], "of", summary["G2"]["n"], "blocked:", summary["G2"]["blocked"][:20])
    # G3 ------------------------------------------------------------------------------------------------------
    trows = []
    for tag, model, cofin in (("raw", raw, False), ("primary", prim, False), ("primary_nogap", X.load_model("primary_nogap"), False),
                              ("cofactor", cof, True)):
        res = T.run_tasks(model, cofactor_inputs=cofin)
        for r in res:
            trows.append((tag, r["idx"], r["desc"], r["should_fail"], r["feasible"], r["passed"], r["missing"]))
        log("G3", tag, sum(r["passed"] for r in res), "of", len(res))
    with open(OUT / "qc_g3_tasks.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["model", "task_index", "task", "should_fail", "feasible", "passed", "missing_species"]); w.writerows(trows)
    summary["G3"] = {tag: sum(1 for r in trows if r[0] == tag and r[5]) for tag in ("raw", "primary", "primary_nogap", "cofactor")}
    summary["G3"]["n_tasks"] = sum(1 for r in trows if r[0] == "raw")
    # G4 ------------------------------------------------------------------------------------------------------
    objs, missing = P2.objective_list(prim)
    wp = wt_maxima(prim, objs)
    wc = wt_maxima(cof, objs)
    import protocol as P1
    v1 = [(o, m, "v1") for o, m, _ in P1.OBJECTIVES]
    wr = wt_maxima(raw, v1, medium=P1.MEDIUM)
    rows = []
    for oid in wp:
        a, b = wp[oid], wc.get(oid, float("nan"))
        r0 = wr.get(oid, "")
        rows.append((oid, a, b, (abs(a - b) <= 1e-6 * max(1.0, abs(a))) if a == a and b == b else (a != a and b != b),
                     r0, "" if r0 == "" else abs(a - r0) <= 1e-6 * max(1.0, abs(a))))
    with open(OUT / "qc_g4_wildtype_invariance.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["objective", "J_wt_primary", "J_wt_cofactor_coupled", "coupling_invariant", "J_wt_raw_HumanGEM_v1_medium", "equal_to_raw"])
        w.writerows(rows)
    summary["G4"] = dict(n=len(rows), coupling_invariant=sum(1 for r in rows if r[3]),
                         changed_by_coupling=[(r[0], r[1], r[2]) for r in rows if not r[3]],
                         v1_objectives_equal_raw=sum(1 for r in rows if r[5] is True),
                         v1_objectives_changed=[(r[0], r[4], r[1]) for r in rows if r[5] is False],
                         objectives_missing=missing)
    log("G4", summary["G4"]["coupling_invariant"], "of", summary["G4"]["n"], "invariant; changed:", summary["G4"]["changed_by_coupling"][:10])
    with open(OUT / "qc_summary.json", "w") as f:
        json.dump(summary, f, indent=1, default=str)


if __name__ == "__main__":
    main()
