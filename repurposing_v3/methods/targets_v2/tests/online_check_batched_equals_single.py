"""Online check (needs network, one batched Open Targets request): a batched answer equals the first program's cached single-gene answer.

Run: ../.venv/bin/python -I code/_launch.py ... is not needed; use  ../.venv/bin/python -I tests/online_check_batched_equals_single.py
The output of the run on 2026-11-19 is stored in tests/online_check_batched_equals_single.out.
"""
import json
import os
import pathlib
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))
import u_boot  # noqa: E402,F401
import u_fetch_batched as FB  # noqa: E402
import u_universe as U  # noqa: E402
import common  # noqa: E402
import requests  # noqa: E402

cdg = [u for u in U.load_universe() if u["in_cdg198"] == "yes"][:12]
ids = [u["ensembl_gene_id"] for u in cdg]
t0 = time.time()
r = requests.post(common.OT_URL, json={"query": FB.OT_Q_BATCH_GENE, "variables": {"ids": ids}}, headers={"User-Agent": "generic-client"}, timeout=120).json()
print(f"one batched request for {len(ids)} CDG genes took {time.time() - t0:.2f} s")
batched = {t["id"]: t for t in r["data"]["targets"]}
same, diff = 0, []
for u in cdg:
    found, rec = FB._single_gene_from_cache(u["ensembl_gene_id"], True)
    if not found:
        diff.append((u["hgnc_symbol"], "not in the first-program cache"))
        continue
    if json.dumps(rec, sort_keys=True) == json.dumps(batched.get(u["ensembl_gene_id"]), sort_keys=True):
        same += 1
    else:
        diff.append((u["hgnc_symbol"], "differs"))
print(f"identical records: {same} of {len(cdg)}; differences: {diff}")
sys.exit(0 if same == len(cdg) else 1)
