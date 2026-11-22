"""Check a grader's CSV: columns, every assigned pair present, levels valid, quotes verbatim in the retrieval file."""
import csv, json, re, sys
from pathlib import Path
root = Path(__file__).resolve().parents[1] if Path(__file__).parent.name == "grading" else Path.cwd()
p = Path(sys.argv[1]); gid = re.search(r"grades_(.+)\.csv", p.name).group(1)
assigned = [r["pair_id"] for r in csv.DictReader(open(root / "grading" / f"assignment_{gid}.csv", newline="", encoding="utf-8"))]
rows = list(csv.DictReader(open(p, newline="", encoding="utf-8")))
need = ["pair_id", "level", "contra", "best_pmid", "best_nct", "n_relevant_records", "justification", "quote"]
bad = []
if rows and list(rows[0].keys()) != need: bad.append(f"columns {list(rows[0].keys())}")
got = {r["pair_id"]: r for r in rows}
for pid in assigned:
    if pid not in got: bad.append(f"missing {pid}"); continue
    r = got[pid]
    if r["level"] not in {"E0", "E1", "E2", "E3", "E4", "E5"}: bad.append(f"{pid} level {r['level']}")
    if r["contra"] not in {"none", "weak", "strong"}: bad.append(f"{pid} contra {r['contra']}")
    if len(r["justification"].split()) > 45: bad.append(f"{pid} justification too long")
    if r["quote"]:
        def strings(x):
            if isinstance(x, str): yield x
            elif isinstance(x, dict):
                for v in x.values(): yield from strings(v)
            elif isinstance(x, list):
                for v in x: yield from strings(v)
        blob = re.sub(r"\s+", " ", (root / "packets" / f"{pid}.txt").read_text(encoding="utf-8"))
        if re.sub(r"\s+", " ", r["quote"]).strip() not in blob: bad.append(f"{pid} quote not found verbatim")
    if r["level"] != "E0" and not (r["best_pmid"] or r["best_nct"]): bad.append(f"{pid} no best record")
extra = set(got) - set(assigned)
if extra: bad.append(f"not assigned: {sorted(extra)[:5]}")
print(f"{p.name}: {len(rows)} rows, {len(assigned)} assigned, {len(bad)} problems")
for b in bad[:30]: print("  ", b)
sys.exit(1 if bad else 0)
