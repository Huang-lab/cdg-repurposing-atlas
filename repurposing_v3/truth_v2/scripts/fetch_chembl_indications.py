"""Fetch ChEMBL drug_indication records with max_phase_for_ind >= 3 (cached per page, source manifest).

Usage: python3 -I fetch_chembl_indications.py <truth_v2 dir>
"""
import json
import os
import sys
import urllib.parse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fetch import fetch  # noqa: E402

T = sys.argv[1]
M = os.path.join(T, "source_manifest.csv")
D = os.path.join(T, "cache", "chembl_indication")
off, page = 0, 0
while True:
    q = urllib.parse.urlencode({"max_phase_for_ind__gte": 3, "limit": 1000, "offset": off, "order_by": "drugind_id"})
    p = os.path.join(D, f"page_{page:04d}.json")
    fetch(M, p, "https://www.ebi.ac.uk/chembl/api/data/drug_indication.json?" + q)
    d = json.load(open(p))
    off += 1000
    page += 1
    if off >= d["page_meta"]["total_count"]:
        break
print("pages", page, "total", d["page_meta"]["total_count"])
