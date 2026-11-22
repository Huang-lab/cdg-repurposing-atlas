"""Copy the Stage A build into shared/library_v2 and write LIBRARY_FROZEN.json.

Usage: python3 -I freeze_libraries.py <repurposing root>
Refuses to overwrite an existing frozen library.
"""
import csv
import datetime
import hashlib
import json
import os
import shutil
import sys

ROOT = sys.argv[1]
T = os.path.join(ROOT, "truth_v2")
SRC = os.path.join(T, "build")
DST = os.path.join(ROOT, "shared", "library_v2")
FILES = ["gene_universe.csv", "L_nutr.csv", "L_drug.csv"]
if os.path.exists(os.path.join(DST, "LIBRARY_FROZEN.json")):
    sys.exit("already frozen; refusing to overwrite")
os.makedirs(DST, exist_ok=True)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


out = {"frozen_utc": datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"), "builder": "truth_v2",
       "rules": "truth_v2/LIBRARY_RULES.md", "files": {}, "counts": {}, "sources": {}}
for f in FILES:
    shutil.copyfile(os.path.join(SRC, f), os.path.join(DST, f))
    rows = list(csv.DictReader(open(os.path.join(DST, f), newline="")))
    out["files"][f] = {"sha256": sha(os.path.join(DST, f)), "rows": len(rows)}
    if f == "gene_universe.csv":
        out["counts"]["genes"] = len(rows)
        for k in ["in_cdg198", "in_humangem", "imd_gene"]:
            out["counts"][k] = sum(r[k] == "yes" for r in rows)
    elif f == "L_nutr.csv":
        out["counts"]["L_nutr"] = len(rows)
        out["counts"]["L_nutr_humangem_exchange"] = sum(r["in_humangem_exchange"] == "yes" for r in rows)
    else:
        out["counts"]["L_drug"] = len(rows)
        out["counts"]["L_drug_without_pubchem_cid"] = sum(not r["pubchem_cid"] for r in rows)
man = list(csv.DictReader(open(os.path.join(T, "data_manifest.csv"), newline="")))
out["sources"] = {
    "Human-GEM": "v2.1.1 (cached in metabolic/data/humangem_v2.1.1)",
    "ChEBI": "release 257 (chebi_lite.obo cached in cofactors/data/chebi; flat files downloaded)",
    "MONDO": "releases/2026-11-03",
    "Orphadata": "product 3 classification 150 and product 6, files dated 23 Jun 2026 on the server listing",
    "HGNC": "complete set, downloaded",
    "RepurposingHub": "repo-drug-annotation-20250818 and repo-sample-annotation-20250818",
    "ChEMBL": "REST API, molecule endpoint, max_phase__gte=1, Small molecule",
    "UniChem": "wholeSourceMapping src1src22 and src7src22",
    "Treatable-ID 2021": "PMC8042729 Table 2, gene column only",
    "download_manifest": [{"url": m["url"].split("?")[0] if "chembl" not in m["url"] else "https://www.ebi.ac.uk/chembl/api/data/molecule.json (paged)",
                           "retrieved_utc": m["retrieved_utc"]} for m in man if "phase_page_0000" in m["local_path"] or "chembl_rest" not in m["local_path"]],
}
out["sha256_data_manifest"] = sha(os.path.join(T, "data_manifest.csv"))
json.dump(out, open(os.path.join(DST, "LIBRARY_FROZEN.json"), "w"), indent=2)
print(json.dumps(out["counts"], indent=1))
