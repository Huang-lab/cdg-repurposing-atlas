"""Map intervention names to the frozen libraries (read-only).

Usage: python3 -I map_interventions.py <repurposing root> <names.txt> <out.csv>
Order: exact name in L_nutr or L_drug (case-insensitive) -> ChEBI name or synonym of an L_nutr member ->
PubChem name lookup (cached under truth_v2/cache/pubchem/) giving an InChIKey, matched on the first 25 characters
and then on the connectivity block (L_nutr first, also over all merged L_nutr members).
Equivalence groups from shared/library_v2/equivalence.csv are reported for L_nutr hits.
"""
import csv
import gzip
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict

ROOT, NAMES, OUT = sys.argv[1:4]
T = os.path.join(ROOT, "truth_v2")
LIB = os.path.join(ROOT, "shared", "library_v2")
nutr = list(csv.DictReader(open(os.path.join(LIB, "L_nutr.csv"))))
drug = list(csv.DictReader(open(os.path.join(LIB, "L_drug.csv"))))
members = {r["intervention_id"]: r for r in csv.DictReader(open(os.path.join(T, "build", "L_nutr_members.csv")))}
eq = {}
p = os.path.join(LIB, "equivalence.csv")
if os.path.exists(p):
    for r in csv.DictReader(open(p)):
        eq[r["intervention_id"]] = r["group_id"]

byname = {}
for r in drug:
    byname.setdefault(r["name"].lower(), ("L_drug", r))
for r in nutr:
    byname[r["name"].lower()] = ("L_nutr", r)  # L_nutr wins on a name clash

chebi2item = {}
for iid, m in members.items():
    for c in m["member_chebi_ids"].split(";"):
        chebi2item[c] = iid
nutr_by_id = {r["intervention_id"]: r for r in nutr}
syn = defaultdict(set)
cid2acc = {}
with gzip.open(os.path.join(T, "downloads", "chebi", "compounds.tsv.gz"), "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        cid2acc[r["id"]] = r["chebi_accession"]
        if r["chebi_accession"] in chebi2item:
            syn[r["name"].lower()].add(chebi2item[r["chebi_accession"]])
with gzip.open(os.path.join(T, "downloads", "chebi", "names.tsv.gz"), "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        acc = cid2acc.get(r.get("compound_id", ""))
        if acc in chebi2item:
            syn[r["name"].lower()].add(chebi2item[acc])

k25 = {}
conn = defaultdict(list)
for r in nutr:
    k25.setdefault(r["inchikey"][:25], ("L_nutr", r))
    for c in members[r["intervention_id"]]["member_connectivities"].split(";"):
        conn[c].append(("L_nutr", r))
for r in drug:
    k25.setdefault(r["inchikey"][:25], ("L_drug", r))
    conn[r["inchikey_connectivity"]].append(("L_drug", r))

PC = os.path.join(T, "cache", "pubchem")
os.makedirs(PC, exist_ok=True)


def pubchem(name):
    fn = os.path.join(PC, urllib.parse.quote(name.lower(), safe="") + ".json")
    if not os.path.exists(fn):
        url = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + urllib.parse.quote(name)
               + "/property/InChIKey,Title/JSON")
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "generic-client"})
            data = urllib.request.urlopen(req, timeout=60).read().decode()
        except Exception as e:  # 404 means not found
            data = json.dumps({"error": str(e)})
        open(fn, "w").write(data)
        time.sleep(0.5)
    d = json.load(open(fn))
    return d.get("PropertyTable", {}).get("Properties", [])


rows = []
for name in [l.strip() for l in open(NAMES) if l.strip()]:
    res = None
    lo = name.lower()
    if lo in byname:
        res = (byname[lo][0], byname[lo][1], "exact_name")
    elif len(syn.get(lo, ())) == 1:
        res = ("L_nutr", nutr_by_id[next(iter(syn[lo]))], "chebi_synonym")
    else:
        props = pubchem(name)
        for pr in props[:3]:
            ik = pr.get("InChIKey", "")
            if ik[:25] in k25:
                res = (k25[ik[:25]][0], k25[ik[:25]][1], f"pubchem_inchikey25:CID{pr.get('CID')}")
                break
        if res is None:
            for pr in props[:3]:
                hits = conn.get(pr.get("InChIKey", "")[:14], [])
                hits = sorted(hits, key=lambda h: 0 if h[0] == "L_nutr" else 1)
                if hits:
                    res = (hits[0][0], hits[0][1], f"pubchem_connectivity:CID{pr.get('CID')}:{len(hits)}_hits")
                    break
        if res is None and len(syn.get(lo, ())) > 1:
            iid = sorted(syn[lo], key=lambda x: int(x.split(":")[1]))[0]
            res = ("L_nutr", nutr_by_id[iid], "chebi_synonym_ambiguous")
    if res:
        lib, r, how = res
        rows.append({"name": name, "library": lib, "intervention_id": r["intervention_id"], "lib_name": r["name"],
                     "inchikey": r["inchikey"], "method": how, "eq_group": eq.get(r["intervention_id"], "")})
    else:
        props = pubchem(name) if lo not in byname else []
        rows.append({"name": name, "library": "out_of_library", "intervention_id": "", "lib_name": "",
                     "inchikey": props[0].get("InChIKey", "") if props else "", "method": "no_match",
                     "eq_group": ""})
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r["name"], "->", r["library"], r["intervention_id"], r["lib_name"], r["method"], r["eq_group"])
