"""Quality check of the route finder against textbook routes (atlas tool).

Usage: python -I qa_routes.py <repurposing root or package root> <spec.csv> <out.csv>
A route passes if it contains every `must_pass_names` species and, for each `must_pass_genes` entry (alternatives separated by "/"), at least one of its genes.
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import modelgraph as G  # noqa: E402

from layout import Layout  # noqa: E402

lay = Layout(Path(sys.argv[1]))
spec, out = sys.argv[2], sys.argv[3]
libmap = lay.library_map
M = G.Model(lay.model, lay.gene_ids)
lib = {r["name"]: r for r in csv.DictReader(open(libmap, encoding="utf-8"))}
byname = {}
for sid, s in M.species.items():
    byname.setdefault(s["name"], []).append(sid)
rows = []
for t in csv.DictReader(open(spec, encoding="utf-8")):
    ex = lib[t["supplement_item"]]["exchange_species"]
    tg = {i for i in byname.get(t["target_species_name"], []) if M.species[i]["comp"] == "c"}
    allow = set()
    if t["mode"] == "nuc":
        allow |= set(G.NUC_ALLOWED)
    if t["mode"] == "cofactor":
        allow |= G.COFACTOR_FAMILY.get(t["target_species_name"], set()) | {t["target_species_name"]}
        allow |= set(G.NUC_ALLOWED)
    g = G.cached_graph(M, frozenset(), frozenset(allow))
    rs = G.find_route(M, g, [ex], tg, k=1)
    if not rs:
        rows.append({**t, "found": "no", "route": "", "genes_on_route": "", "pass": "no", "reason": "no verified route"})
        continue
    r = rs[0]
    names = [M.sname(s) for s in r["species"]]
    genes = sorted({x for _, rid, _ in r["steps"] for x in M.reactions[rid]["genes"]})
    miss_n = [n for n in (t["must_pass_names"].split("|") if t["must_pass_names"] else []) if n not in names]
    miss_g = [x for x in (t["must_pass_genes"].split("|") if t["must_pass_genes"] else []) if not any(a in genes for a in x.split("/"))]
    ok = not miss_n and not miss_g
    route = " > ".join(f"{M.sname(a)}" + (f" ({'/'.join(M.reactions[rid]['genes'][:3])})" if M.reactions[rid]["genes"] else "") for a, rid, d in r["steps"]) + " > " + names[-1]
    rows.append({**t, "found": "yes", "route": route, "genes_on_route": "|".join(genes), "pass": "yes" if ok else "no",
                 "reason": "" if ok else f"missing species {miss_n} genes {miss_g}"})
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print(sum(r["pass"] == "yes" for r in rows), "of", len(rows), "textbook routes reproduced")
for r in rows:
    print(r["id"], r["pass"], "|", r["supplement_item"], "->", r["target_species_name"], "|", r["route"][:230], "|", r["reason"])
