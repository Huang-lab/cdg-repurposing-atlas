"""Turn selected ChEMBL drug_indication records (inborn errors, MONDO-linked genes) into candidate truth rows.

Usage: python3 -I build_chembl_rows.py <truth_v2 dir>
Selection and mechanism classes are curated below by drugind_id after reading each record.
Only max_phase_for_ind 4 (approved for the indication) is kept as positive_strict; phase 3 records are written
to the rejected file because a phase 3 trial alone does not show benefit.
"""
import csv
import glob
import json
import os
import re
import sys

T = sys.argv[1]
KEEP = {  # drugind_id: (intervention name, mechanism_class, note)
    139270: ("penicillamine", "detox_or_scavenger", "copper chelator"),
    145426: ("trientine hydrochloride", "detox_or_scavenger", "copper chelator"),
    145700: ("zinc acetate", "substrate_reduction_or_blocking", "zinc blocks copper uptake"),
    137832: ("chenodiol", "product_replacement_or_bypass", "bile acid replacement"),
    137966: ("cortisone acetate", "product_replacement_or_bypass", "glucocorticoid replacement"),
    138139: ("dexamethasone", "product_replacement_or_bypass", "glucocorticoid replacement"),
    138182: ("hydrocortisone", "product_replacement_or_bypass", "glucocorticoid replacement"),
    138899: ("prednisone", "product_replacement_or_bypass", "glucocorticoid replacement"),
    139734: ("prednisolone", "product_replacement_or_bypass", "glucocorticoid replacement"),
    140324: ("migalastat hydrochloride", "chaperone_or_stabilizer", "pharmacological chaperone"),
    143292: ("fosdenopterin hydrobromide", "product_replacement_or_bypass", "cPMP replacement"),
    145691: ("sodium phenylbutyrate", "detox_or_scavenger", "nitrogen scavenger"),
    145692: ("sodium phenylbutyrate", "detox_or_scavenger", "nitrogen scavenger"),
}
PHASE3 = {126330: "reproxalap", 136893: "deferiprone", 138612: "miglustat", 138653: "nitisinone",
          142717: "lucerastat", 142779: "venglustat", 155000: "venglustat", 155001: "venglustat",
          143063: "tiomolibdate choline", 143511: "govorestat", 137706: "sodium acetate", 141099: "trientine",
          154605: "zinc acetate anhydrous", 140948: "migalastat"}
ind = {int(r["drugind_id"]): r for r in csv.DictReader(open(os.path.join(T, "work", "chembl_iem_indications.csv")))}
hg = {}
for r in csv.DictReader(open(os.path.join(T, "downloads", "hgnc", "hgnc_complete_set.txt")), delimiter="\t"):
    hg[r["hgnc_id"].split(":")[1]] = r["symbol"]
raw = {}
for p in sorted(glob.glob(os.path.join(T, "cache", "chembl_indication", "page_*.json"))):
    txt = open(p).read()
    for m in re.finditer(r'\{"drugind_id": (\d+),.*?"parent_molecule_chembl_id": "[^"]*"\}', txt):
        raw[int(m.group(1))] = (os.path.relpath(p, T), m.group(0)[1:-1])
out, rej, idx = [], [], []
for did, rec in sorted(ind.items()):
    if did not in KEEP and did not in PHASE3:
        continue
    path, quote = raw[did]
    src = f"ChEMBL drug_indication {did}; https://www.ebi.ac.uk/chembl/api/data/drug_indication/{did}"
    idx.append((src, path))
    genes = [hg[x] for x in rec["hgnc_ids"].split(";") if x]
    for g in genes:
        if did in KEEP:
            name, mech, note = KEEP[did]
            out.append({"gene": g, "disorder": rec["efo_term"], "intervention": name, "label": "positive_strict",
                        "evidence_level": "approved (ChEMBL max_phase_for_ind 4)", "mechanism_class": mech,
                        "direction_of_disease_mechanism": "", "source": src, "quote": quote,
                        "disorder_ids": rec["mondo"],
                        "notes": f"{note}; gene via MONDO {rec['mondo']} has_material_basis_in_germline_mutation_in"})
        else:
            rej.append({"gene": g, "disorder": rec["efo_term"], "intervention": PHASE3[did],
                        "reason": "chembl_phase3_only_outcome_not_stated", "source": src, "quote": quote})
for name, rows in [("chembl_rows.csv", out), ("chembl_rejected.csv", rej)]:
    with open(os.path.join(T, "work", name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
with open(os.path.join(T, "work", "chembl_source_index.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["source", "cache_file"])
    w.writerows(sorted(set(idx)))
print(len(out), len(rej))
