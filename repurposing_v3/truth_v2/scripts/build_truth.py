"""Assemble truth_v2_all.csv from the curated Treatable-ID 2021 rows and the GeneReviews extraction files.

Usage: python3 -I build_truth.py <repurposing root>
Writes private_out/truth_v2_all.csv, private_out/rejected_candidates.csv, private_out/cdg_overlap.csv,
work/source_index.csv (source -> cached file) and work/names_all.txt / work/map_all.csv (library mapping).
"""
import csv
import glob
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict

ROOT = sys.argv[1]
T = os.path.join(ROOT, "truth_v2")
W = os.path.join(T, "work")
PO = os.path.join(T, "private_out")
os.makedirs(PO, exist_ok=True)

universe = {r["hgnc_symbol"]: r for r in csv.DictReader(open(os.path.join(ROOT, "shared", "library_v2", "gene_universe.csv")))}
cdg = {r["hgnc_symbol"] for r in universe.values() if r["in_cdg198"] == "yes"}
hgnc_prev = {}
for r in csv.DictReader(open(os.path.join(T, "downloads", "hgnc", "hgnc_complete_set.txt")), delimiter="\t"):
    if r["status"] == "Approved":
        hgnc_prev[r["symbol"]] = r["symbol"]
        for p in filter(None, r["prev_symbol"].strip('"').split("|")):
            hgnc_prev.setdefault(p, r["symbol"])


def gene_symbol(g):
    g = g.strip()
    return hgnc_prev.get(g, g)


TID_SRC = "PMID:33845862; doi:10.1186/s13023-021-01727-2; https://pmc.ncbi.nlm.nih.gov/articles/PMC8042729/"
source_index = {TID_SRC: "cache/pmc/PMC8042729.xml"}
cands, rejected = [], []

# ---------- Treatable-ID 2021 ----------
t3 = {r["row"]: r for r in csv.DictReader(open(os.path.join(W, "tid2021_table3.csv")))}
dg = {r["t3_disorder"]: r for r in csv.DictReader(open(os.path.join(W, "tid2021_disorder_genes.csv")))}
t2rows = {r["disorder"]: r for r in csv.DictReader(open(os.path.join(W, "tid2021_table2.csv")))}
cur = list(csv.DictReader(open(os.path.join(W, "tid2021_curation.csv"))))
curated_rows = {c["row"] for c in cur}
for row in t3:
    if row not in curated_rows:
        rejected.append({"gene": "", "disorder": t3[row]["disorder"], "intervention": t3[row]["treatment"],
                         "reason": "not_a_compound (row not curated: dialysis or transplantation)", "source": TID_SRC,
                         "quote": t3[row]["row_text"]})


def genes_from_cell(cell):
    cell = re.sub(r"\([^)]*\)", " ", cell)
    out = []
    for tok in re.split(r"[/;,]+", cell):
        tok = tok.strip().replace("-CDG", "").strip()
        if re.fullmatch(r"[A-Z0-9][A-Z0-9\-]+", tok):
            out.append(gene_symbol(tok))
    return out


for c in cur:
    r = t3[c["row"]]
    d = dg[r["disorder"]]
    t2 = t2rows[d["t2_disorder"]]
    genes = c["genes_override"].split(";") if c["genes_override"] else genes_from_cell(d["genes_cell"])
    orpha = t2["row_text"].split(" | ")[3].replace(",", "").strip()
    quote = d["t2_row_text"] + " [...] " + r["row_text"]
    for g in genes:
        base = {"gene": g, "disorder": r["disorder"], "disorder_ids": f"ORPHA:{orpha}" if orpha.isdigit() else "",
                "intervention": c["intervention"], "source": TID_SRC, "quote": quote}
        if c["action"] == "rejected":
            rejected.append({"gene": g, "disorder": r["disorder"], "intervention": c["intervention"],
                             "reason": c["note"], "source": TID_SRC, "quote": quote})
            continue
        lvl = c["level"]
        if c["action"] == "positive":
            label = "positive_strict" if re.match(r"^[123][abc]?$", lvl) else "positive_weak"
        else:
            label = c["action"]
        cands.append(dict(base, label=label, evidence_level=lvl, mechanism_class=c["mechanism_class"],
                          direction="", notes=("TID2021 Table 3 row " + c["row"] + (("; " + c["note"]) if c["note"] else "")),
                          origin="TID2021"))

# ---------- GeneReviews ----------
chap = {}
for l in open(os.path.join(W, "gr_chapters.tsv")):
    p = l.rstrip("\n").split("\t")
    chap[p[0]] = p
review = list(csv.DictReader(open(os.path.join(W, "review_overrides.csv"))))
used_review = Counter()


def review_of(nbk, gene, intervention, label):
    for i, o in enumerate(review):
        if o["nbk"] == nbk and o["gene"] in ("*", gene) and o["intervention"].lower() == intervention.lower() \
                and o.get("label", "") in ("", label):
            used_review[i] += 1
            return o
    return None


for f in sorted(glob.glob(os.path.join(W, "gr_out", "G*.csv"))):
    is_rej = f.endswith("_rejected.csv")
    for r in csv.DictReader(open(f, encoding="utf-8")):
        nbk = r["nbk"].strip()
        src = f"GeneReviews {nbk}; https://www.ncbi.nlm.nih.gov/books/{nbk}/"
        source_index[src] = f"cache/genereviews/{nbk}.nxml"
        g = gene_symbol(r["gene"])
        if is_rej:
            rejected.append({"gene": g, "disorder": r["disorder"], "intervention": r["intervention"],
                             "reason": r["reason"], "source": src, "quote": r["quote"]})
            continue
        lab = r["label"].strip()
        lvl = r["evidence_level"].strip()
        o = review_of(nbk, g, r["intervention"].strip(), lab)
        if o and o["action"] == "drop":
            rejected.append({"gene": g, "disorder": r["disorder"], "intervention": r["intervention"],
                             "reason": o["reason"], "source": src, "quote": r["quote"]})
            continue
        if o and o["action"] == "relabel":
            lab = o["new_label"]
            if lab == "positive_weak":
                lvl = "4"
            r = dict(r, notes=r["notes"] + "; " + o["reason"])
        if lab in ("positive_strict", "positive_weak", "positive"):
            lab = "positive_strict" if lvl.startswith("1") or lvl == "1-3" else "positive_weak"
        cands.append({"gene": g, "disorder": r["disorder"], "disorder_ids": f"GeneReviews:{nbk}",
                      "intervention": r["intervention"].strip(), "source": src, "quote": r["quote"],
                      "label": lab, "evidence_level": lvl, "mechanism_class": r["mechanism_class"].strip(),
                      "direction": r["direction_of_disease_mechanism"].strip(),
                      "notes": f"GeneReviews {os.path.basename(f)[:-4]}; " + r["notes"].strip(), "origin": "GeneReviews"})

unused = [review[i] for i in range(len(review)) if not used_review[i]]
if unused:
    sys.exit(f"review overrides that matched nothing: {unused}")

# ---------- ChEMBL drug_indication (approved, mechanism-matched) ----------
for r in csv.DictReader(open(os.path.join(W, "chembl_source_index.csv"))):
    source_index[r["source"]] = r["cache_file"]
for r in csv.DictReader(open(os.path.join(W, "chembl_rows.csv"))):
    cands.append({"gene": gene_symbol(r["gene"]), "disorder": r["disorder"], "disorder_ids": r["disorder_ids"],
                  "intervention": r["intervention"], "source": r["source"], "quote": r["quote"], "label": r["label"],
                  "evidence_level": r["evidence_level"], "mechanism_class": r["mechanism_class"], "direction": "",
                  "notes": "ChEMBL; " + r["notes"], "origin": "ChEMBL"})
for r in csv.DictReader(open(os.path.join(W, "chembl_rejected.csv"))):
    rejected.append({k: r[k] for k in ["gene", "disorder", "intervention", "reason", "source", "quote"]})

# ---------- library mapping ----------
names = sorted({c["intervention"] for c in cands})
open(os.path.join(W, "names_all.txt"), "w").write("\n".join(names) + "\n")
subprocess.run([sys.executable, "-I", os.path.join(T, "scripts", "map_interventions.py"), ROOT,
                os.path.join(W, "names_all.txt"), os.path.join(W, "map_all.csv")], check=True, stdout=subprocess.DEVNULL)
mp = {r["name"]: r for r in csv.DictReader(open(os.path.join(W, "map_all.csv")))}
ovr = {}
p = os.path.join(W, "map_overrides.csv")
if os.path.exists(p):
    for r in csv.DictReader(open(p)):
        ovr[r["name"]] = r

# ---------- CDG split, dedupe ----------
overlap, rows = [], []
approved = set(hgnc_prev.values())
kept = []
for c in cands:
    if c["gene"] not in approved:
        rejected.append({"gene": c["gene"], "disorder": c["disorder"], "intervention": c["intervention"],
                         "reason": "gene_symbol_not_an_approved_HGNC_symbol (source typo)", "source": c["source"],
                         "quote": c["quote"]})
    else:
        kept.append(c)
cands = kept
for c in cands:
    m = dict(mp[c["intervention"]])
    if c["intervention"] in ovr:
        m.update({k: v for k, v in ovr[c["intervention"]].items() if k != "name"})
    c["library"] = m["library"]
    c["intervention_id"] = m["intervention_id"]
    c["map_method"] = m["method"]
    c["eq_group"] = m.get("eq_group", "")
    if c["gene"] in cdg:
        overlap.append(c)
    else:
        rows.append(c)

STRENGTH = {"positive_strict": 0, "positive_weak": 1, "contraindicated": 2, "no_benefit": 3, "symptomatic": 4}
POS = {"positive_strict", "positive_weak"}
grouped = defaultdict(list)
for c in rows:
    key_int = c["intervention_id"] or c["intervention"].lower()
    kind = "pos" if c["label"] in POS else c["label"]
    grouped[(c["gene"], key_int, kind)].append(c)
final = []
for k, cs in grouped.items():
    cs.sort(key=lambda c: (STRENGTH[c["label"]], 0 if c["origin"] == "TID2021" else 1))
    best = dict(cs[0])
    others = sorted({f"{c['origin']}:{c['label']}" for c in cs[1:]})
    if others:
        best["notes"] += "; also supported by " + ", ".join(others)
    final.append(best)
# flag conflicts (same gene and intervention both positive and contraindicated)
lab_by_pair = defaultdict(set)
for c in final:
    lab_by_pair[(c["gene"], c["intervention_id"] or c["intervention"].lower())].add(c["label"])
for c in final:
    labs = lab_by_pair[(c["gene"], c["intervention_id"] or c["intervention"].lower())]
    if labs & POS and "contraindicated" in labs:
        c["notes"] += "; CONFLICT: pair also has the other polarity (dose- or context-dependent)"

classmap = {"L_nutr": "nutrient_or_metabolite", "L_drug": "drug", "out_of_library": "unmapped"}
final.sort(key=lambda c: (c["gene"], c["label"], c["intervention"].lower()))
FIELDS = ["truth_id", "gene", "disorder", "disorder_ids", "intervention", "intervention_id", "library",
          "intervention_class", "mechanism_class", "label", "evidence_level", "direction_of_disease_mechanism",
          "source", "quote", "notes"]
with open(os.path.join(PO, "truth_v2_all.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS)
    w.writeheader()
    for i, c in enumerate(final, 1):
        u = universe.get(c["gene"])
        direction = c["direction"] or (u["default_direction"] if u else "LoF")
        if direction == "unclear":
            direction = u["default_direction"] if u else "unresolved"
        notes = c["notes"] + f"; map:{c['map_method']}"
        if c["eq_group"]:
            notes += f"; equivalence:{c['eq_group']}"
        if not u:
            notes += "; gene_not_in_universe"
        w.writerow({"truth_id": f"TV2-{i:04d}", "gene": c["gene"], "disorder": c["disorder"],
                    "disorder_ids": c["disorder_ids"], "intervention": c["intervention"],
                    "intervention_id": c["intervention_id"], "library": c["library"],
                    "intervention_class": classmap[c["library"]],
                    "mechanism_class": c["mechanism_class"] if c["label"] in POS or c["label"] == "contraindicated" else c["mechanism_class"],
                    "label": c["label"], "evidence_level": c["evidence_level"],
                    "direction_of_disease_mechanism": direction, "source": c["source"], "quote": c["quote"],
                    "notes": notes})
with open(os.path.join(PO, "rejected_candidates.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["gene", "disorder", "intervention", "reason", "source", "quote"])
    w.writeheader()
    w.writerows(rejected)
with open(os.path.join(PO, "cdg_overlap.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["gene", "disorder", "intervention", "label", "source", "quote"], extrasaction="ignore")
    w.writeheader()
    w.writerows(overlap)
with open(os.path.join(W, "source_index.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["source", "cache_file"])
    for k, v in sorted(source_index.items()):
        w.writerow([k, v])
print("truth rows", len(final), Counter(c["label"] for c in final))
print("genes with positives", len({c["gene"] for c in final if c["label"] in POS}))
print("library", Counter(c["library"] for c in final if c["label"] in POS))
print("rejected", len(rejected), "cdg_overlap", len(overlap))
