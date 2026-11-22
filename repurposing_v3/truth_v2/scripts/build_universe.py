"""Build shared/library_v2/gene_universe.csv following LIBRARY_RULES.md (no treatment label used).

Usage: python3 -I build_universe.py <repurposing root> <out csv>
"""
import csv
import os
import re
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict

ROOT = sys.argv[1]
OUT = sys.argv[2]
T = os.path.join(ROOT, "truth_v2")
DL = os.path.join(T, "downloads")

# ---------- HGNC ----------
hg = {}
by_symbol, by_prev, by_alias, by_ens = {}, defaultdict(set), defaultdict(set), {}
with open(os.path.join(DL, "hgnc", "hgnc_complete_set.txt"), newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["status"] != "Approved":
            continue
        hg[r["hgnc_id"]] = r
        by_symbol[r["symbol"].upper()] = r["hgnc_id"]
        for p in filter(None, r["prev_symbol"].strip('"').split("|")):
            by_prev[p.upper()].add(r["hgnc_id"])
        for p in filter(None, r["alias_symbol"].strip('"').split("|")):
            by_alias[p.upper()].add(r["hgnc_id"])
        if r["ensembl_gene_id"]:
            by_ens[r["ensembl_gene_id"]] = r["hgnc_id"]

unmapped = defaultdict(list)


def resolve(symbol=None, hgnc_id=None, ens=None, source=""):
    if hgnc_id:
        hid = hgnc_id if hgnc_id.startswith("HGNC:") else "HGNC:" + hgnc_id
        if hid in hg:
            return hid
    if ens and ens in by_ens:
        return by_ens[ens]
    if symbol:
        s = symbol.strip().upper()
        if s in by_symbol:
            return by_symbol[s]
        if len(by_prev.get(s, ())) == 1:
            return next(iter(by_prev[s]))
        if len(by_alias.get(s, ())) == 1:
            return next(iter(by_alias[s]))
    unmapped[source].append(symbol or hgnc_id or ens)
    return None


genes = defaultdict(lambda: {"in_cdg198": "no", "in_humangem": "no", "imd_gene": "no", "sources": set()})

# ---------- CDG 198 ----------
cdg = {}
with open(os.path.join(ROOT, "shared", "cdg_gene_universe_v2.csv"), newline="") as f:
    for r in csv.DictReader(f):
        hid = resolve(r["gene"], r["hgnc_id"], r["ensembl_gene_id"], "cdg198")
        if hid:
            g = genes[hid]
            g["in_cdg198"] = "yes"
            g["sources"].add("cdg198")
            cdg[hid] = r


def cdg_direction(text):
    t = text.lower()
    if t.startswith("unresolved") or t.startswith("blocked") or t.startswith("resolve variant-level") \
            or "global activation/inhibition unresolved" in t:
        return "unresolved"
    if t.startswith("reduce excess") or "do not activate" in t:
        return "GoF"
    if t.startswith(("restore", "correct", "rescue")):
        return "LoF"
    return "unresolved"


cdg_dir = defaultdict(set)
with open(os.path.join(ROOT, "shared", "cdg_gene_rescue_map.csv"), newline="") as f:
    for r in csv.DictReader(f):
        hid = resolve(r["gene"], None, None, "cdg_rescue_map")
        if hid:
            cdg_dir[hid].add(cdg_direction(r["desired_therapeutic_direction"]))

# ---------- Human-GEM ----------
with open(os.path.join(ROOT, "metabolic", "data", "humangem_v2.1.1", "genes.tsv"), newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        hid = resolve(r["geneSymbols"], None, r["genes"], "humangem")
        if hid:
            genes[hid]["in_humangem"] = "yes"
            genes[hid]["sources"].add("humangem_v2.1.1")

# ---------- Orphanet ----------
p3 = ET.parse(os.path.join(DL, "orphadata", "en_product3_150.xml")).getroot()
iem_codes = {e.text for e in p3.iter("OrphaCode")}
p6 = ET.parse(os.path.join(DL, "orphadata", "en_product6.xml")).getroot()
KEEP = {"Disease-causing germline mutation(s) in", "Disease-causing germline mutation(s) (loss of function) in",
        "Disease-causing germline mutation(s) (gain of function) in", "Major susceptibility factor in"}
orpha_assoc = defaultdict(set)  # hgnc -> association types (all Orphanet disorders, assessed)
orpha_iem = set()
orpha_code_genes = defaultdict(set)
for d in p6.iter("Disorder"):
    code = d.findtext("OrphaCode")
    for a in d.iter("DisorderGeneAssociation"):
        typ = a.find("DisorderGeneAssociationType").findtext("Name")
        st = a.find("DisorderGeneAssociationStatus").findtext("Name")
        if typ not in KEEP or st != "Assessed":
            continue
        gene = a.find("Gene")
        hgnc_ref = None
        for x in gene.iter("ExternalReference"):
            if x.findtext("Source") == "HGNC":
                hgnc_ref = x.findtext("Reference")
        hid = resolve(gene.findtext("Symbol"), hgnc_ref, None, "orphanet")
        if not hid:
            continue
        orpha_code_genes[code].add(hid)
        if code in iem_codes:
            orpha_iem.add(hid)
            orpha_assoc[hid].add(typ)
for hid in orpha_iem:
    genes[hid]["imd_gene"] = "yes"
    genes[hid]["sources"].add("orphanet_iem")

# ---------- MONDO ----------
terms, parents, gene_links = {}, defaultdict(set), defaultdict(set)
cur = None
with open(os.path.join(DL, "mondo", "mondo.obo")) as f:
    for line in f:
        line = line.rstrip("\n")
        if line == "[Term]":
            cur = None
        elif line.startswith("id: MONDO:"):
            cur = line[4:]
        elif cur and line.startswith("is_a: MONDO:"):
            parents[cur].add(line.split()[1])
        elif cur and line.startswith("relationship: has_material_basis_in_germline_mutation_in http://identifiers.org/hgnc/"):
            gene_links[cur].add("HGNC:" + line.split("/hgnc/")[1].split()[0])
        elif line.startswith("[Typedef]"):
            cur = None
children = defaultdict(set)
for c, ps in parents.items():
    for p in ps:
        children[p].add(c)
sub, stack = set(), ["MONDO:0019052"]
while stack:
    x = stack.pop()
    if x in sub:
        continue
    sub.add(x)
    stack.extend(children[x])
mondo_iem = set()
for t in sub:
    for hid in gene_links.get(t, ()):
        h = resolve(None, hid, None, "mondo")
        if h:
            mondo_iem.add(h)
for hid in mondo_iem:
    genes[hid]["imd_gene"] = "yes"
    genes[hid]["sources"].add("mondo_iem")

# ---------- Treatable-ID 2021, Table 2 gene column only ----------
x = open(os.path.join(T, "cache", "pmc", "PMC8042729.xml")).read()
tab = re.search(r'<table-wrap[^>]*id="Tab2".*?</table-wrap>', x, re.S).group(0)
tid = set()
for row in re.findall(r"<tr.*?</tr>", tab, re.S)[1:]:
    cells = [re.sub(r"\s+", " ", re.sub("<[^>]+>", "", c)).strip()
             for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", row, re.S)]
    if len(cells) < 3:
        continue
    gtxt = re.sub(r"\([^)]*\)", " ", cells[2])
    for tok in re.split(r"[,;/ ]+", gtxt):
        tok = tok.strip().rstrip("*").replace("-CDG", "")
        if not tok or not re.match(r"^[A-Z0-9][A-Za-z0-9\-]+$", tok) or tok.lower() in {"and", "or"}:
            continue
        hid = resolve(tok, None, None, "treatable_id_2021_table2")
        if hid:
            tid.add(hid)
for hid in tid:
    genes[hid]["imd_gene"] = "yes"
    genes[hid]["sources"].add("treatable_id_2021_table2")

# ---------- direction ----------
LOF = "Disease-causing germline mutation(s) (loss of function) in"
GOF = "Disease-causing germline mutation(s) (gain of function) in"
all_assoc = defaultdict(set)
for d in p6.iter("Disorder"):
    for a in d.iter("DisorderGeneAssociation"):
        typ = a.find("DisorderGeneAssociationType").findtext("Name")
        st = a.find("DisorderGeneAssociationStatus").findtext("Name")
        if typ in KEEP and st == "Assessed":
            hr = [y.findtext("Reference") for y in a.find("Gene").iter("ExternalReference") if y.findtext("Source") == "HGNC"]
            if hr and "HGNC:" + hr[0] in hg:
                all_assoc["HGNC:" + hr[0]].add(typ)

rows = []
for hid, g in genes.items():
    h = hg[hid]
    if hid in cdg:
        ds = cdg_dir.get(hid, {"LoF"})
        direction = next(iter(ds)) if len(ds) == 1 else "mixed"
        uni = cdg[hid]["uniprot_ids"].split("|")[0] if cdg[hid]["uniprot_ids"] else ""
    else:
        a = all_assoc.get(hid, set())
        if a and a <= {GOF}:
            direction = "GoF"
        elif GOF in a and (LOF in a or "Disease-causing germline mutation(s) in" in a):
            direction = "mixed"
        else:
            direction = "LoF"
        uni = ""
    if not uni:
        uni = h["uniprot_ids"].strip('"').split("|")[0]
    rows.append({"hgnc_symbol": h["symbol"], "hgnc_id": hid, "ensembl_gene_id": h["ensembl_gene_id"],
                 "uniprot_acc": uni, "in_cdg198": g["in_cdg198"], "in_humangem": g["in_humangem"],
                 "imd_gene": g["imd_gene"], "default_direction": direction,
                 "sources": ";".join(sorted(g["sources"]))})
rows.sort(key=lambda r: r["hgnc_symbol"])
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

print("genes", len(rows), "cdg", sum(r["in_cdg198"] == "yes" for r in rows),
      "humangem", sum(r["in_humangem"] == "yes" for r in rows), "imd", sum(r["imd_gene"] == "yes" for r in rows))
print("orphanet_iem", len(orpha_iem), "mondo_iem", len(mondo_iem), "treatable_id", len(tid), "iem orpha codes", len(iem_codes))
from collections import Counter
print("direction", Counter(r["default_direction"] for r in rows))
for k, v in unmapped.items():
    print("unmapped", k, len(v), sorted(set(map(str, v)))[:40])
