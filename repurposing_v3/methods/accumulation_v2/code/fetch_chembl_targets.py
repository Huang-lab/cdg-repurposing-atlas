"""Fetch ChEMBL target records (components and UniProt accessions) for the mechanism targets that the
chembl_uniprot_mapping.txt release file does not resolve to a single protein.  Public REST API, generic user agent,
about 1 request per second, responses cached under data/chembl_mech/targets_*.json."""
import glob
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "chembl_mech"
mech = []
for f in sorted(glob.glob(str(OUT / "mechanism_*.json"))):
    mech += json.load(open(f))["mechanisms"]
tids = sorted({m["target_chembl_id"] for m in mech if m["target_chembl_id"]})
single = set()
for line in open(ROOT / "data" / "chembl_37" / "chembl_uniprot_mapping.txt", encoding="utf-8"):
    if line.startswith("#"):
        continue
    p = line.rstrip("\n").split("\t")
    if len(p) >= 4 and p[3] == "SINGLE PROTEIN":
        single.add(p[1])
todo = [t for t in tids if t not in single]
print(len(tids), "mechanism targets;", len(todo), "to resolve via the target endpoint")
for i in range(0, len(todo), 40):
    chunk = todo[i:i + 40]
    f = OUT / f"targets_{i:05d}.json"
    if f.exists() and f.stat().st_size > 100:
        continue
    url = "https://www.ebi.ac.uk/chembl/api/data/target.json?" + urllib.parse.urlencode(
        {"target_chembl_id__in": ",".join(chunk), "limit": 100})
    req = urllib.request.Request(url, headers={"User-Agent": "generic-client", "Accept": "application/json"})
    for attempt in range(3):
        try:
            data = urllib.request.urlopen(req, timeout=120).read()
            break
        except Exception as e:      # noqa: BLE001
            print("retry", i, e, file=sys.stderr)
            time.sleep(5)
    else:
        raise SystemExit("failed " + url)
    f.write_bytes(data)
    time.sleep(1.0)
print("done")
