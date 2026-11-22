"""Adjacency baseline (Stage C): gene x intervention = 1 when the intervention is a substrate, product or cofactor
of a reaction of the gene's enzyme in Human-GEM, or a UniProt cofactor or catalytic-activity participant of the gene.
No truth label is used.

Usage: python3 -I build_adjacency.py <repurposing root> <out.csv.gz>
"""
import csv
import gzip
import os
import re
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict, Counter

ROOT, OUT = sys.argv[1], sys.argv[2]
T = os.path.join(ROOT, "truth_v2")
LIB = os.path.join(ROOT, "shared", "library_v2")
GEM = os.path.join(ROOT, "metabolic", "data", "humangem_v2.1.1")

universe = {r["hgnc_symbol"]: r for r in csv.DictReader(open(os.path.join(LIB, "gene_universe.csv")))}
ens2sym = {r["ensembl_gene_id"]: s for s, r in universe.items() if r["ensembl_gene_id"]}
acc2sym = {r["uniprot_acc"]: s for s, r in universe.items() if r["uniprot_acc"]}

# ChEBI id -> library item (L_nutr by member ChEBI id; L_drug by InChIKey of the ChEBI structure)
chebi2item = {}
for r in csv.DictReader(open(os.path.join(T, "build", "L_nutr_members.csv"))):
    for c in r["member_chebi_ids"].split(";"):
        chebi2item[c] = r["intervention_id"]
drug25 = {r["inchikey"][:25]: r["intervention_id"] for r in csv.DictReader(open(os.path.join(LIB, "L_drug.csv")))}
id2acc, secondary = {}, {}
with gzip.open(os.path.join(T, "downloads", "chebi", "compounds.tsv.gz"), "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        id2acc[r["id"]] = r["chebi_accession"]
        if r["parent_id"]:
            secondary[r["chebi_accession"]] = "CHEBI:" + r["parent_id"]
csv.field_size_limit(1 << 30)
chebi_ik = {}
with gzip.open(os.path.join(T, "downloads", "chebi", "structures.tsv.gz"), "rt", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        a = id2acc.get(r["compound_id"])
        if a and r["standard_inchi_key"]:
            chebi_ik.setdefault(a, r["standard_inchi_key"])


def item_of(chebi):
    chebi = chebi if chebi.startswith("CHEBI:") else "CHEBI:" + chebi
    chebi = secondary.get(chebi, chebi)
    if chebi in chebi2item:
        return chebi2item[chebi]
    ik = chebi_ik.get(chebi)
    if ik and ik[:25] in drug25:
        return drug25[ik[:25]]
    return None


pairs = defaultdict(set)  # (gene, item) -> evidence tags

# Human-GEM
met_chebi = {}
with open(os.path.join(GEM, "metabolites.tsv"), newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        met_chebi[r["mets"]] = [c.strip() for c in r["metChEBIID"].split(";") if c.strip()]
NS = "{http://www.sbml.org/sbml/level3/version1/core}"
FBC = "{http://www.sbml.org/sbml/level3/version1/fbc/version2}"
root = ET.parse(os.path.join(GEM, "Human-GEM.xml")).getroot()
gp_label = {}
for gp in root.iter(FBC + "geneProduct"):
    gp_label[gp.get(FBC + "id")] = ((gp.get(FBC + "label") or "")[2:], gp.get(FBC + "name") or "")
n_rx = 0
for rx in root.iter(NS + "reaction"):
    gpa = rx.find(FBC + "geneProductAssociation")
    if gpa is None:
        continue
    genes = set()
    for ref in gpa.iter(FBC + "geneProductRef"):
        ens, name = gp_label.get(ref.get(FBC + "geneProduct"), ("", ""))
        sym = ens2sym.get(ens) or (name if name in universe else None)
        if sym:
            genes.add(sym)
    if not genes:
        continue
    n_rx += 1
    items = set()
    for sr in rx.iter(NS + "speciesReference"):
        for c in met_chebi.get(sr.get("species")[2:], []):
            it = item_of(c)
            if it:
                items.add(it)
    for g in genes:
        for it in items:
            pairs[(g, it)].add("humangem")

# UniProt cofactors and catalytic-activity participants (reviewed human entries)
with gzip.open(os.path.join(T, "downloads", "uniprot", "human_reviewed_cofactor_catalytic.tsv.gz"), "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        sym = acc2sym.get(r["Entry"]) or (r["Gene Names (primary)"] if r["Gene Names (primary)"] in universe else None)
        if not sym:
            continue
        for col, tag in [("Cofactor", "uniprot_cofactor"), ("Catalytic activity", "uniprot_catalytic")]:
            for c in re.findall(r"ChEBI:(CHEBI:\d+)", r[col] or ""):
                it = item_of(c)
                if it:
                    pairs[(sym, it)].add(tag)

import io  # noqa: E402
with io.TextIOWrapper(gzip.GzipFile(filename="", fileobj=open(OUT, "wb"), mode="wb", mtime=0), newline="") as f:  # mtime=0 keeps the hash stable
    w = csv.writer(f)
    w.writerow(["gene", "intervention_id", "score"])
    for (g, it) in sorted(pairs, key=lambda x: (x[0], x[1][0], int(x[1][2:]))):
        w.writerow([g, it, 1])
print("gene-associated reactions", n_rx, "pairs", len(pairs), "genes", len({g for g, _ in pairs}),
      "items", len({i for _, i in pairs}), Counter(t for v in pairs.values() for t in v))
