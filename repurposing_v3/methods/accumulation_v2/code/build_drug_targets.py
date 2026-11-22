"""Map L_drug members to target genes through ChEMBL drug-mechanism records (inhibitor-like actions only).

Inputs (all local): data/chembl_mech/*.json (ChEMBL REST mechanism and target pages), data/chembl_37/chembl_uniprot_mapping.txt,
shared/library_v2/L_drug.csv and gene_universe.csv, data/humangem_v2.1.1/genes.tsv.
Output: build/drug_targets.csv, one row per (drug, target accession) with the action type and the model gene (Ensembl id).
"""
import csv
import glob
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SHARED = ROOT.parent / "shared"
INHIB = {"INHIBITOR", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR", "NEGATIVE MODULATOR", "ALLOSTERIC ANTAGONIST",
         "DEGRADER", "DISRUPTING AGENT", "GENE EDITING NEGATIVE MODULATOR"}

mech = []
for f in sorted(glob.glob(str(ROOT / "data" / "chembl_mech" / "mechanism_*.json"))):
    mech += json.load(open(f))["mechanisms"]
t2acc = defaultdict(set)
ttype = {}
for line in open(ROOT / "data" / "chembl_37" / "chembl_uniprot_mapping.txt", encoding="utf-8"):
    if line.startswith("#"):
        continue
    p = line.rstrip("\n").split("\t")
    if len(p) >= 4 and p[3] == "SINGLE PROTEIN":
        t2acc[p[1]].add(p[0]); ttype[p[1]] = p[3]
for f in sorted(glob.glob(str(ROOT / "data" / "chembl_mech" / "targets_*.json"))):
    for t in json.load(open(f))["targets"]:
        ttype[t["target_chembl_id"]] = t["target_type"]
        if t.get("organism") not in ("Homo sapiens", None):
            continue
        for c in t.get("target_components", []):
            if c.get("accession"):
                t2acc[t["target_chembl_id"]].add(c["accession"])
# UniProt accession -> Ensembl gene id of the extended model, and symbol of the frozen universe
acc2ens, ens2sym = defaultdict(set), {}
for r in csv.DictReader(open(ROOT / "data" / "humangem_v2.1.1" / "genes.tsv", encoding="utf-8"), delimiter="\t"):
    for a in (r.get("geneUniProtID") or "").split(";"):
        if a:
            acc2ens[a].add(r["genes"])
with open(SHARED / "library_v2" / "gene_universe.csv", newline="", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        if r["ensembl_gene_id"]:
            ens2sym[r["ensembl_gene_id"]] = r["hgnc_symbol"]
            if r["uniprot_acc"]:
                acc2ens[r["uniprot_acc"]].add(r["ensembl_gene_id"])
lib = {}
with open(SHARED / "library_v2" / "L_drug.csv", newline="", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        if r["chembl_id"]:
            lib.setdefault(r["chembl_id"], []).append(r)
rows, seen = [], set()
for m in mech:
    if m["action_type"] not in INHIB or not m["target_chembl_id"]:
        continue
    cid = m["parent_molecule_chembl_id"] or m["molecule_chembl_id"]
    for key in (cid, m["molecule_chembl_id"]):
        if key in lib:
            cid = key
            break
    else:
        continue
    for acc in sorted(t2acc.get(m["target_chembl_id"], ())):
        for ens in sorted(acc2ens.get(acc, ()) or [""]):
            for d in lib[cid]:
                k = (d["intervention_id"], m["target_chembl_id"], acc, ens, m["action_type"])
                if k in seen:
                    continue
                seen.add(k)
                rows.append(dict(intervention_id=d["intervention_id"], drug=d["name"], chembl_id=cid, max_phase=d["max_phase"],
                                 target_chembl_id=m["target_chembl_id"], target_type=ttype.get(m["target_chembl_id"], ""),
                                 accession=acc, ensembl=ens, symbol=ens2sym.get(ens, ""), action_type=m["action_type"],
                                 mechanism=m["mechanism_of_action"] or ""))
out = ROOT / "build" / "drug_targets.csv"
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(len(rows), "drug-target rows;", len({r["intervention_id"] for r in rows}), "drugs;",
      len({r["ensembl"] for r in rows if r["ensembl"]}), "target genes with an Ensembl id")
