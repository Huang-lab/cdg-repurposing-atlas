#!/usr/bin/env python3
"""List RCSB entries of a UniProt accession with their non-polymer ligands (CCD id, name, SMILES, InChIKey).

Usage: python3 -I scripts/rcsb_ligands.py UNIPROT_ACCESSION [--max N]
Caches the RCSB search and GraphQL responses under data/raw/rcsb/.
Writes data/derived/rcsb_ligands_<ACC>.tsv with one row per (entry, ligand).
"""
import json
import os
import subprocess
import sys
import urllib.parse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FETCH = os.path.join(ROOT, "scripts", "fetch.py")


def fetch(url, rel):
    subprocess.run([sys.executable, "-I", FETCH, url, rel], check=True, stdout=subprocess.DEVNULL)
    with open(os.path.join(ROOT, "data", "raw", rel)) as fh:
        return json.load(fh)


def main():
    acc = sys.argv[1]
    q = {"query": {"type": "terminal", "service": "text", "parameters": {
        "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
        "operator": "exact_match", "value": acc}},
        "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 300}}}
    url = "https://search.rcsb.org/rcsbsearch/v2/query?json=" + urllib.parse.quote(json.dumps(q, separators=(",", ":")))
    res = fetch(url, f"rcsb/search_{acc}.json")
    ids = [r["identifier"] for r in res["result_set"]]
    print(acc, "entries:", len(ids))
    rows = []
    for i in range(0, len(ids), 40):
        chunk = ids[i:i + 40]
        gql = ("{ entries(entry_ids: [" + ",".join('"%s"' % c for c in chunk) + "]) { rcsb_id struct { title } "
               "rcsb_entry_info { resolution_combined } rcsb_primary_citation { pdbx_database_id_PubMed } "
               "nonpolymer_entities { pdbx_entity_nonpoly { comp_id name } "
               "nonpolymer_comp { chem_comp { id name formula formula_weight } rcsb_chem_comp_descriptor { SMILES SMILES_stereo InChIKey } } } } }")
        url = "https://data.rcsb.org/graphql?query=" + urllib.parse.quote(gql)
        data = fetch(url, f"rcsb/graphql_{acc}_{i // 40}.json")
        for e in data["data"]["entries"]:
            res_ = (e["rcsb_entry_info"].get("resolution_combined") or [None])[0]
            pm = (e.get("rcsb_primary_citation") or {}).get("pdbx_database_id_PubMed")
            for npe in e.get("nonpolymer_entities") or []:
                cc = npe["nonpolymer_comp"]["chem_comp"]
                desc = npe["nonpolymer_comp"].get("rcsb_chem_comp_descriptor") or {}
                rows.append([e["rcsb_id"], res_, pm, e["struct"]["title"], cc["id"], cc["name"], cc["formula"], cc["formula_weight"],
                             desc.get("SMILES_stereo") or desc.get("SMILES") or "", desc.get("InChIKey") or ""])
    out = os.path.join(ROOT, "data", "derived", f"rcsb_ligands_{acc}.tsv")
    with open(out, "w") as fh:
        fh.write("entry\tresolution\tpmid\ttitle\tcomp_id\tname\tformula\tmw\tsmiles\tinchikey\n")
        for r in rows:
            fh.write("\t".join("" if x is None else str(x).replace("\t", " ") for x in r) + "\n")
    print("wrote", out, len(rows), "rows")


if __name__ == "__main__":
    main()
