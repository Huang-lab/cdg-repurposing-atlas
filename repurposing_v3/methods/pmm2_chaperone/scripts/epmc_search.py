#!/usr/bin/env python3
"""Run a Europe PMC search through the cached fetcher and print a compact table.

Usage: python3 -I scripts/epmc_search.py "QUERY" [page_size]
The raw JSON is cached in data/raw/europepmc_search/.
"""
import hashlib
import json
import os
import subprocess
import sys
import urllib.parse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    query = sys.argv[1]
    size = sys.argv[2] if len(sys.argv) > 2 else "50"
    tag = hashlib.sha1(query.encode()).hexdigest()[:12]
    url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
           + urllib.parse.quote(query) + f"&format=json&pageSize={size}&resultType=lite")
    rel = f"europepmc_search/{tag}.json"
    subprocess.run([sys.executable, "-I", os.path.join(ROOT, "scripts", "fetch.py"), url, rel],
                   check=True, stdout=subprocess.DEVNULL)
    with open(os.path.join(ROOT, "data", "raw", rel)) as fh:
        data = json.load(fh)
    print(f"query: {query}  hits: {data.get('hitCount')}  cache: {rel}")
    for r in data.get("resultList", {}).get("result", []):
        print(f"{r.get('pubYear')}\tPMID:{r.get('pmid','-')}\t{r.get('pmcid','-')}\tOA:{r.get('isOpenAccess')}\t"
              f"{r.get('doi','-')}\t{r.get('journalTitle','')[:30]}\t{r.get('title','')[:150]}")


if __name__ == "__main__":
    main()
