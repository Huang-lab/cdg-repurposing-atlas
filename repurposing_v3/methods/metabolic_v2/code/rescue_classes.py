"""Trivial rescues (end product or downstream intermediate) listed separately from true bypasses.
Reads results/rescue_matrix.csv; writes results/rescue_classes.csv (knockout state, mean restored fraction >= 0.5)."""
import csv, os, sys
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hgem_core as C

rows = list(csv.DictReader(open(C.RESULTS / "rescue_matrix.csv", newline="", encoding="utf-8")))
agg = {}
for r in rows:
    if r["residual_activity"] not in ("0.0", "0"):
        continue
    k = (r["gene"], r["intervention"])
    a = agg.setdefault(k, dict(mean=float(r["mean_restored_over_lost_objectives"]), cls=r["route_class"], cat=r["category"],
                               prodrug=r["needs_prodrug_or_transporter"], uptake=r["uptake_route"], excluded=r["excluded_from_hits"],
                               n=0, model=r["model_metabolite"]))
    a["n"] += 1
out = [[g, i, a["cls"], f"{a['mean']:.3g}", a["n"], a["cat"], a["prodrug"], a["uptake"], a["excluded"], a["model"]]
       for (g, i), a in sorted(agg.items(), key=lambda kv: (kv[0][0], kv[1]["cls"] != "true_bypass", -kv[1]["mean"], kv[0][1]))
       if a["mean"] >= 0.5]
with open(C.RESULTS / "rescue_classes.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["gene", "intervention", "route_class", "mean_restored_fraction_KO", "n_objectives_restored", "category",
                "needs_prodrug_or_transporter", "uptake_route", "excluded_from_hits", "model_metabolite"])
    w.writerows(out)
print(len(out), "gene-intervention rows;", sum(1 for o in out if o[2] == "true_bypass"), "true bypass;", sum(1 for o in out if o[2] != "true_bypass"), "trivial")
