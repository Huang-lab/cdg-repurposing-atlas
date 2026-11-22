"""Shared helpers: paths, input loading, raw-data storage."""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SHARED = ROOT.parent / "shared"
DATA = ROOT / "data"
RESULTS = ROOT / "results"
CODE = ROOT / "code"


def pass_no() -> int:
    """Pass number from the environment variable CDG_PASS (default 1)."""
    return int(os.environ.get("CDG_PASS", "1"))


def pass_suffix(n: int | None = None) -> str:
    n = n or pass_no()
    return "" if n == 1 else f"_pass{n}"


def load_candidates(which: int | None = None) -> list[dict]:
    which = which or pass_no()
    with (SHARED / f"candidates_pass{which}.csv").open(newline="") as fh:
        return list(csv.DictReader(fh))


def load_all_candidates() -> list[dict]:
    out = load_candidates(1)
    if (SHARED / "candidates_pass2.csv").exists():
        out += load_candidates(2)
    return out


def load_rescue_map() -> dict[str, dict]:
    out: dict[str, dict] = {}
    with (SHARED / "cdg_gene_rescue_map.csv").open(newline="") as fh:
        for row in csv.DictReader(fh):
            out.setdefault(row["gene"], row)  # first row per gene; mechanism_label is gene-specific
    return out


def save_raw(subdir: str, name: str, resp) -> Path:
    """Store the raw JSON body of a response under data/<subdir>/<name>.json with fetch metadata."""
    d = DATA / subdir
    d.mkdir(parents=True, exist_ok=True)
    p = d / f"{name}.json"
    try:
        body = resp.json()
    except Exception:  # non-JSON body
        body = {"_non_json_text": resp.text[:200000]}
    p.write_text(json.dumps({
        "_meta": {"cache_key": resp.key, "fetched_at_utc": resp.fetched_at, "http_status": resp.status,
                  "request": resp.entry["request"]},
        "body": body}, indent=1))
    return p
