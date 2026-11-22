#!/usr/bin/env python3
"""Write the Europe PMC abstract of each cached core record to data/derived/text/abs_<PMID>.txt (HTML tags stripped).

Usage: python3 -I scripts/dump_abstracts.py
"""
import glob
import html
import json
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out_dir = os.path.join(ROOT, "data", "derived", "text")
os.makedirs(out_dir, exist_ok=True)
n = 0
for path in sorted(glob.glob(os.path.join(ROOT, "data", "raw", "europepmc_core", "*.json"))):
    pmid = os.path.basename(path)[:-5]
    d = json.load(open(path))
    for r in d["resultList"]["result"]:
        text = (r.get("title") or "") + "\n" + (r.get("abstractText") or "")
        text = html.unescape(re.sub(r"<[^>]+>", "", text))
        with open(os.path.join(out_dir, f"abs_{pmid}.txt"), "w") as fh:
            fh.write(text)
        n += 1
print("abstracts written:", n)
