#!/usr/bin/env python3
"""Look up public compound names in PubChem PUG REST and print a one-line summary per name.

Usage: python3 -I scripts/pubchem_name.py NAME [NAME ...]
Responses are cached under data/raw/pubchem/ (one file per name).
"""
import json
import os
import re
import subprocess
import sys
import urllib.parse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROPS = "Title,SMILES,ConnectivitySMILES,MolecularFormula,MolecularWeight,InChIKey"


def main():
    for name in sys.argv[1:]:
        slug = re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")
        url = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + urllib.parse.quote(name)
               + "/property/" + PROPS + "/JSON")
        rel = f"pubchem/{slug}.json"
        try:
            subprocess.run([sys.executable, "-I", os.path.join(ROOT, "scripts", "fetch.py"), url, rel],
                           check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except subprocess.CalledProcessError:
            print(f"{name}\tNOT FOUND")
            continue
        d = json.load(open(os.path.join(ROOT, "data", "raw", rel)))
        for p in d["PropertyTable"]["Properties"][:1]:
            print(f"{name}\tCID {p['CID']}\t{p.get('MolecularFormula')}\t{p.get('MolecularWeight')}\t{p.get('SMILES')}\t{p.get('InChIKey')}")


if __name__ == "__main__":
    main()
