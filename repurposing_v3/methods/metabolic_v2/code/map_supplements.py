"""Map supplement interventions to ChEMBL drug records through the public Open Targets Platform drug search
(ChEMBL-derived identifiers and maximum clinical stage).  Only compound names are sent.  The result is a
lookup table build/supplement_agents.csv used by finalize.py to add ChEMBL ids to evidence notes."""
from __future__ import annotations

import csv
import os
import re
import sys
import time

import requests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hgem_core as C   # noqa: E402

OT = "https://api.platform.opentargets.org/api/v4/graphql"
HEADERS = {"User-Agent": "generic-client", "Content-Type": "application/json"}
Q = """query S($q:String!){ search(queryString:$q, entityNames:["drug"], page:{index:0,size:6}){ hits { id name object { ... on Drug { id name maximumClinicalStage drugType } } } } }"""


def norm(s):
    return re.sub(r"[^a-z0-9]+", "", re.sub(r"\b(d|l)-", "", (s or "").lower()))


def variants(name):
    v = [name]
    base = re.sub(r"\s*\(.*?\)", "", name).strip()
    v.append(base)
    v.append(re.sub(r"\b(D|L)-", "", base))
    v.append(re.sub(r"^(D|L)-", "", base))
    v.append(re.sub(r"-(D|L)-", "", base))
    if name.lower().startswith("n-acetylneuraminic"):
        v += ["N-acetylneuraminic acid", "sialic acid", "aceneuramic acid"]
    out = []
    for x in v:
        if x and x not in out:
            out.append(x)
    return out


def lookup(name):
    for q in variants(name):
        r = lookup_one(q, name)
        if r[0]:
            return r
    return "", "", ""


def lookup_one(name, original):
    last = None
    for _ in range(3):
        try:
            r = requests.post(OT, json={"query": Q, "variables": {"q": name}}, headers=HEADERS, timeout=45)
            if r.status_code == 200:
                d = r.json()
                for h in ((d.get("data") or {}).get("search") or {}).get("hits", []):
                    if norm(h["name"]) == norm(name) or norm(h["name"]) == norm(original):
                        o = h.get("object") or {}
                        return h["id"], h["name"], o.get("maximumClinicalStage") or ""
                return "", "", ""
            last = r.status_code
        except Exception as e:      # noqa: BLE001
            last = repr(e)
        time.sleep(2)
    return "", "", f"lookup failed: {last}"


def main():
    hits = list(csv.DictReader(open(C.RESULTS / "hits.csv", newline="", encoding="utf-8")))
    names = sorted({h["intervention"] for h in hits if h["mechanism_class"] in ("bypass_supplementation", "cofactor_replacement")
                    and int(h["rank_within_gene"]) <= 25})
    out = []
    for n in names:
        cid, oname, stage = lookup(n)
        out.append((n, cid, oname, stage))
        time.sleep(0.15)
    with open(C.BUILD / "supplement_agents.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["intervention", "chembl_id", "open_targets_name", "max_clinical_stage_label"])
        w.writerows(out)
    print(len(out), "names;", sum(1 for o in out if o[1]), "mapped")


if __name__ == "__main__":
    main()
