"""Checks of the Stage A products (universe and libraries).

Usage: python3 -I tests/test_library.py <library dir>
Exits non-zero on the first failed check.
"""
import csv
import os
import sys

D = sys.argv[1]


def rows(name):
    with open(os.path.join(D, name), newline="") as f:
        return list(csv.DictReader(f))


fails = []


def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        fails.append(msg)


u = rows("gene_universe.csv")
n = rows("L_nutr.csv")
d = rows("L_drug.csv")

check(list(u[0]) == ["hgnc_symbol", "hgnc_id", "ensembl_gene_id", "uniprot_acc", "in_cdg198", "in_humangem",
                     "imd_gene", "default_direction", "sources"], "universe columns")
check(list(n[0]) == ["intervention_id", "name", "chebi_id", "pubchem_cid", "inchikey", "inchikey_connectivity",
                     "families", "in_humangem_exchange", "sources"], "L_nutr columns")
check(list(d[0]) == ["intervention_id", "name", "chembl_id", "pubchem_cid", "inchikey", "inchikey_connectivity",
                     "max_phase", "sources"], "L_drug columns")
check(len({r["hgnc_symbol"] for r in u}) == len(u), "universe symbols unique")
check(len({r["hgnc_id"] for r in u}) == len(u), "universe hgnc ids unique")
check(sum(r["in_cdg198"] == "yes" for r in u) == 198, "all 198 CDG genes present")
check({r["default_direction"] for r in u} <= {"LoF", "GoF", "mixed", "unresolved"}, "direction vocabulary")
syms = {r["hgnc_symbol"] for r in u}
for g in ["DPM1", "PMM2", "MPI", "HK1"]:
    check(g in syms, f"universe contains {g}")
check(len({r["intervention_id"] for r in n}) == len(n), "L_nutr ids unique")
check(len({r["intervention_id"] for r in d}) == len(d), "L_drug ids unique")
check(all(r["intervention_id"].startswith("N:") for r in n), "L_nutr id prefix")
check(all(r["intervention_id"].startswith("D:") for r in d), "L_drug id prefix")
check(all(r["pubchem_cid"].isdigit() for r in n), "every L_nutr item has a PubChem CID")
check(all(len(r["inchikey"]) == 27 for r in n + d), "InChIKeys are 27 characters")
check(all(r["inchikey_connectivity"] == r["inchikey"][:14] for r in n + d), "connectivity is first block")
check(len({r["inchikey"][:25] for r in d}) == len(d), "L_drug unique on first 25 characters")
check(not ({r["inchikey_connectivity"] for r in n} & {r["inchikey_connectivity"] for r in d}),
      "L_nutr and L_drug disjoint on connectivity")
nk = {r["inchikey"] for r in n}
# Known-answer checks on compound identity, not on treatment labels.
check("WQZGKKKJIJFFOK-GASJEMHNSA-N" in nk, "D-glucose in L_nutr")
check("ROHFNLRQFUQHCH-YFKPBYRVSA-N" in nk, "L-leucine in L_nutr")
check(any(r["inchikey"].startswith("BSYNRYMUTXBXSQ") for r in d), "aspirin in L_drug")
check(any(r["name"].lower() == "metformin" for r in d), "metformin in L_drug")
check(not any(r["name"].lower() == "metformin" for r in n), "metformin not in L_nutr")
print("FAILED" if fails else "ALL PASS", len(fails))
sys.exit(1 if fails else 0)
