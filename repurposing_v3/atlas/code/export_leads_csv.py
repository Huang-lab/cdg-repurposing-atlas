"""Write the atlas leads as a flat CSV (atlas tool). Usage: python -I export_leads_csv.py <atlas.json> <out.csv>
The page button "Download table (CSV)" saves the same bytes: the columns, their order, the texts and the line ends are the same (the page check of qa_overflow.py compares the two).
"""
import csv
import json
import sys

atlas, out = sys.argv[1], sys.argv[2]
A = json.load(open(atlas, encoding="utf-8"))
G = {g["g"]: g for g in A["genes"]}
ROLE = A["meta"]["role_text"]
cols = ["gene", "disorder", "nutrient", "tier", "mechanism", "evidence_class", "overall_rank", "specific_rank", "popularity_clusters", "item_class", "route", "prior_art_grade", "prior_art_note", "prior_art_pmid",
        "earlier_prior_art_check", "earlier_prior_art_pmids", "earlier_prior_art_trials", "truth_set_row", "caveats", "explanation"]
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(cols)
    for l in A["leads"]:
        s, lt, tr = l.get("short"), l.get("lit"), l.get("truth")
        w.writerow([l["g"], G[l["g"]]["defect"], l["item"], l["tier"], ROLE.get(l["role"], l["role"]), l["ec"], l["rank"], "" if l["srank"] is None else l["srank"], l["pop"],
                    "mineral or trace element" if l["cat"] == "metal" else l["cat"], l.get("route") or "", lt["grade"] if lt else "", lt["note"] if lt else "", (lt["pmid"] or lt["pmcid"] or "") if lt else "",
                    f"tier {s['tier']}, {s['novelty']}, {s['level']} (pair {s['pair']})" if s else "", ";".join(s["pmids"] + s["pprs"]) if s else "", ";".join(s["ncts"]) if s else "",
                    f"{tr['id']} ({tr['bench']})" if tr and tr["bench"] else (tr["id"] if tr else ""), " | ".join(l.get("caveats") or []), " ".join(l.get("explain") or [])])
print(out, len(A["leads"]), "rows")
