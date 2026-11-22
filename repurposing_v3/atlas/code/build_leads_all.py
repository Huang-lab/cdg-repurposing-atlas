"""Build lead records for every row of the CDG nutrient hit table (atlas tool).

Usage: python -I build_leads_all.py <repurposing root or package root> <model.xml[.gz] or -> <out dir>
Writes leads.json (one record per hit-table row, with its map spec and SVG) and leads_summary.json.
"""
import json
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import leads as L  # noqa: E402
import leads_build as LB  # noqa: E402

root, model, out = Path(sys.argv[1]), (Path(sys.argv[2]) if sys.argv[2] != '-' else None), Path(sys.argv[3])
out.mkdir(parents=True, exist_ok=True)
t0 = time.time()
res = L.Resources(root, model)
B = LB.Builder(res)
print(f"resources loaded in {time.time() - t0:.1f} s; {len(B.supply)} supply candidates", flush=True)
rows = res.hits.to_dict("records")
recs = []
for i, row in enumerate(rows):
    try:
        rec = LB.build_lead(B, row)
    except Exception as e:  # keep going and report; a failed row gets no map
        rec = {"gene": row["gene"], "item": row["intervention"], "error": repr(e), "evidence_class": row["evidence_class"]}
        print("ERROR", row["gene"], row["intervention"], repr(e), flush=True)
    rec["row_index"] = i
    rec["intervention_id"] = row["intervention_id"]
    recs.append(rec)
    if (i + 1) % 200 == 0:
        print(f"{i + 1}/{len(rows)} rows, {time.time() - t0:.0f} s", flush=True)
for r in recs:
    r.pop("scene_obj", None)
slim = []
for r in recs:
    r2 = dict(r)
    for a in r2.get("supply_alternatives", []) or []:
        a.pop("route", None)
    slim.append(r2)
(out / "leads.json").write_text(json.dumps(slim, separators=(",", ":"), default=str), encoding="utf-8")
c = Counter((r.get("primary_role"), bool(r.get("svg"))) for r in recs)
summ = {"rows": len(recs), "errors": sum(1 for r in recs if "error" in r), "by_primary_role_and_map": {f"{k[0]}|map={k[1]}": v for k, v in sorted(c.items(), key=lambda kv: str(kv[0]))},
        "by_actionability": dict(Counter(r.get("actionability") for r in recs)), "by_category": dict(Counter(r.get("category") for r in recs))}
(out / "leads_summary.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")      # no wall-clock time in the file, so that a rebuild gives the same bytes
print(json.dumps(summ, indent=2), f"\n({time.time() - t0:.0f} s)")
