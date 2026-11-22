"""Gates G3 and G4 for the cofactor variant only (re-run after the E_COFACTOR rule change); merges into qc_summary.json."""
import csv, json, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import cdgx_core as X, protocol_v2 as P2, tasks_v2 as T, qc_extension as Q
OUT = ROOT / "results" / "stage1"
prim, cof = X.load_model("primary"), X.load_model("cofactor")
res = T.run_tasks(cof, cofactor_inputs=True)
with open(OUT / "qc_g3_tasks_cofactor.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["task_index", "task", "should_fail", "feasible", "passed", "missing"])
    for r in res: w.writerow([r["idx"], r["desc"], r["should_fail"], r["feasible"], r["passed"], r["missing"]])
objs, _ = P2.objective_list(prim)
wp, wc = Q.wt_maxima(prim, objs), Q.wt_maxima(cof, objs)
rows = [(o, wp[o], wc.get(o), abs(wp[o] - wc.get(o, float("nan"))) <= 1e-6 * max(1.0, abs(wp[o]))) for o in wp]
with open(OUT / "qc_g4_coupling_invariance.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["objective", "J_wt_primary", "J_wt_cofactor", "invariant"]); w.writerows(rows)
s = json.load(open(OUT / "qc_summary.json")) if (OUT / "qc_summary.json").exists() else {}
s["G3_cofactor"] = dict(passed=sum(r["passed"] for r in res), n=len(res), failed=[r["desc"] for r in res if not r["passed"]])
s["G4_coupling"] = dict(n=len(rows), invariant=sum(r[3] for r in rows), changed=[r for r in rows if not r[3]])
json.dump(s, open(OUT / "qc_summary.json", "w"), indent=1, default=str)
print(s["G3_cofactor"], s["G4_coupling"]["invariant"], "of", len(rows), s["G4_coupling"]["changed"][:8])
