"""Page through ChEMBL REST for small molecules with max_phase >= 1 (cached per page).

Usage: python3 -I fetch_chembl.py <truth_v2 dir>
Also fetches parents that are missing from the phase-filtered set.
"""
import json
import os
import sys
import urllib.parse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fetch import fetch  # noqa: E402

T = sys.argv[1]
M = os.path.join(T, "data_manifest.csv")
D = os.path.join(T, "downloads", "chembl_rest")
BASE = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
ONLY = "molecule_chembl_id,pref_name,max_phase,molecule_type,molecule_hierarchy,molecule_structures"
LIMIT = 1000

mols = {}
offset = 0
page = 0
while True:
    q = urllib.parse.urlencode({"max_phase__gte": 1, "molecule_type": "Small molecule",
                                "limit": LIMIT, "offset": offset, "only": ONLY, "order_by": "molecule_chembl_id"})
    path = os.path.join(D, f"phase_page_{page:04d}.json")
    fetch(M, path, f"{BASE}?{q}")
    d = json.load(open(path))
    for m in d["molecules"]:
        mols[m["molecule_chembl_id"]] = m
    total = d["page_meta"]["total_count"]
    offset += LIMIT
    page += 1
    if offset >= total:
        break
print("phase>=1 small molecules:", len(mols), "total_count", total)

missing = sorted({(m.get("molecule_hierarchy") or {}).get("parent_chembl_id") for m in mols.values()} - set(mols) - {None})
print("missing parents:", len(missing))
for i in range(0, len(missing), 50):
    ids = ",".join(missing[i:i + 50])
    q = urllib.parse.urlencode({"molecule_chembl_id__in": ids, "limit": 100, "only": ONLY})
    fetch(M, os.path.join(D, f"parents_{i // 50:04d}.json"), f"{BASE}?{q}")
