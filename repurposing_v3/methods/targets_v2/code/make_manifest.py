"""Data manifest of the target-pharmacology run: every cached response (source, request, retrieval time, status, size, sha256) and every shared input.

Output: data_manifest.tsv (one row per cached response or input file), data_manifest_by_source.tsv (summary per source).
The cached responses of the 198 CDG genes were retrieved by the first program on 2026-11-19 and are reused unchanged (their rows say so through
fetched_utc); every other response was retrieved for this run on 2026-11-19.
Run: python -I code/_launch.py make_manifest
"""
from __future__ import annotations

import collections
import csv
import hashlib
import json
import os
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
REPO = pathlib.Path(os.environ.get("REPURPOSING_ROOT", str(ROOT.parent.parent)))
SHARED = REPO / "shared"


def sha256(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    rows = []
    for p in sorted((ROOT / "cache").glob("*/*/*.json")):
        env = json.loads(p.read_text())
        m = env["meta"]
        body = m.get("body")
        rows.append({"kind": "cached_response", "source": m["source"], "path": str(p.relative_to(ROOT)), "method": m.get("method", ""),
                     "url": m.get("url", ""), "params_or_body_sha256": hashlib.sha256(json.dumps([m.get("params"), body], sort_keys=True, default=str).encode()).hexdigest(),
                     "fetched_utc": m.get("fetched_utc", ""), "http_status": m.get("http_status", ""), "bytes": p.stat().st_size, "sha256": sha256(p)})
    inputs = [SHARED / "library_v2" / n for n in ("gene_universe.csv", "L_drug.csv", "L_nutr.csv", "LIBRARY_FROZEN.json", "equivalence.csv")]
    inputs += [SHARED / "cdg_gene_rescue_map.csv", SHARED / "cdg_gene_universe_v2.csv"]
    for p in inputs:
        rows.append({"kind": "shared_input", "source": "shared", "path": str(p.relative_to(REPO)), "method": "", "url": "", "params_or_body_sha256": "",
                     "fetched_utc": "", "http_status": "", "bytes": p.stat().st_size, "sha256": sha256(p)})
    cols = list(rows[0].keys())
    with open(ROOT / "data_manifest.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    by = collections.defaultdict(list)
    for r in rows:
        by[r["source"]].append(r)
    with open(ROOT / "data_manifest_by_source.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["source", "files", "bytes", "first_fetched_utc", "last_fetched_utc"])
        for s, rs in sorted(by.items()):
            t = [r["fetched_utc"] for r in rs if r["fetched_utc"]]
            w.writerow([s, len(rs), sum(r["bytes"] for r in rs), min(t) if t else "", max(t) if t else ""])
    print(f"manifest rows: {len(rows)}")


if __name__ == "__main__":
    main()
