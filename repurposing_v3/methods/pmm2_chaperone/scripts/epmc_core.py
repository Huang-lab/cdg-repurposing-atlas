#!/usr/bin/env python3
"""Fetch the Europe PMC core record (abstract, full-text links, license) for a PMID and print it.
Usage: python3 -I scripts/epmc_core.py PMID [PMID ...]
"""
import json
import os
import subprocess
import sys
import urllib.parse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    for pmid in sys.argv[1:]:
        q = f"EXT_ID:{pmid} AND SRC:MED"
        url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=" + urllib.parse.quote(q)
               + "&format=json&resultType=core")
        rel = f"europepmc_core/{pmid}.json"
        subprocess.run([sys.executable, "-I", os.path.join(ROOT, "scripts", "fetch.py"), url, rel],
                       check=True, stdout=subprocess.DEVNULL)
        with open(os.path.join(ROOT, "data", "raw", rel)) as fh:
            data = json.load(fh)
        for r in data["resultList"]["result"]:
            print("=" * 100)
            print(f"PMID {r.get('pmid')} | {r.get('pmcid','-')} | DOI {r.get('doi')} | {r.get('journalTitle')} {r.get('pubYear')}")
            print("TITLE:", r.get("title"))
            print("AUTHORS:", r.get("authorString"))
            print("license:", r.get("license"), "| isOpenAccess:", r.get("isOpenAccess"), "| inEPMC:", r.get("inEPMC"), "| inPMC:", r.get("inPMC"))
            print("ABSTRACT:", (r.get("abstractText") or "")[:3000])
            for u in r.get("fullTextUrlList", {}).get("fullTextUrl", []):
                print("  fulltext:", u.get("availability"), u.get("documentStyle"), u.get("site"), u.get("url"))


if __name__ == "__main__":
    main()
