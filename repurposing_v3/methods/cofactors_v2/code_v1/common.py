"""Shared helpers for the cofactor and activator sweep.

Only the standard library and requests are used.
Every outside request is logged to logs/downloads.jsonl with its URL, status,
size, sha256 and UTC time.
Only public identifiers (UniProt accessions, ChEBI ids, file names) are ever
sent, with the generic User-Agent below.
"""

from __future__ import annotations

import csv
import datetime as dt
import gzip
import hashlib
import json
import os
import time
from pathlib import Path

ROOT = Path(os.environ.get("COFACTOR_ROOT", Path(__file__).resolve().parents[1]))
SHARED = ROOT.parent / "shared"
DATA = ROOT / "data"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
BUILD = ROOT / "build"
CODE = ROOT / "code"

USER_AGENT = "generic-client"

GENE_MAP = SHARED / "cdg_gene_rescue_map.csv"
TRUTH_SET = SHARED / "truth_set.csv"

# Columns of the gene map that the sweep is allowed to read.
# The curated rescue columns (rescue_route_assessment, candidate_ids,
# candidate_names, nutritional_benchmark_ids, assessment_outcome, ...) are
# deliberately never loaded, so that no rule can be informed by them.
GENE_MAP_COLUMNS = (
    "gene",
    "mechanism_label",
    "inheritance",
    "pathway_category",
    "uniprot_accession",
    "normal_protein_function",
    "compartment",
    "desired_therapeutic_direction",
)


def utc_now() -> str:
    return dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def log_download(record: dict) -> None:
    LOGS.mkdir(parents=True, exist_ok=True)
    with open(LOGS / "downloads.jsonl", "a", encoding="utf-8") as fh:
        fh.write(json.dumps(record, sort_keys=True) + "\n")


def http_get(session, url: str, *, params=None, timeout: int = 120, retries: int = 5):
    """GET with retries and exponential back-off. Returns the response."""
    last = None
    for attempt in range(retries):
        try:
            resp = session.get(url, params=params, timeout=timeout)
            if resp.status_code in (429, 500, 502, 503, 504):
                last = RuntimeError(f"HTTP {resp.status_code} for {url}")
                time.sleep(min(60, 2**attempt * 2))
                continue
            return resp
        except Exception as exc:  # network errors
            last = exc
            time.sleep(min(60, 2**attempt * 2))
    raise RuntimeError(f"giving up on {url}: {last}")


def new_session():
    import requests

    s = requests.Session()
    s.headers.update({"User-Agent": USER_AGENT, "Accept": "*/*"})
    return s


def download_file(session, url: str, dest: Path, *, timeout: int = 300, retries: int = 4) -> dict:
    """Stream a file to dest (via a .part file), record size and sha256."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    last = None
    for attempt in range(retries):
        try:
            with session.get(url, stream=True, timeout=timeout) as resp:
                status = resp.status_code
                if status != 200:
                    last = RuntimeError(f"HTTP {status} for {url}")
                    time.sleep(2**attempt * 2)
                    continue
                h = hashlib.sha256()
                n = 0
                with open(part, "wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1 << 20):
                        fh.write(chunk)
                        h.update(chunk)
                        n += len(chunk)
                os.replace(part, dest)
                rec = {
                    "url": url,
                    "dest": str(dest.relative_to(ROOT)),
                    "status": status,
                    "bytes": n,
                    "sha256": h.hexdigest(),
                    "last_modified": resp.headers.get("Last-Modified"),
                    "fetched_utc": utc_now(),
                }
                log_download(rec)
                return rec
        except Exception as exc:
            last = exc
            time.sleep(2**attempt * 2)
    raise RuntimeError(f"download failed for {url}: {last}")


def read_gene_map() -> list[dict]:
    """Return the 209 rows of the rescue map with only the allowed columns."""
    with open(GENE_MAP, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    return [{c: r[c] for c in GENE_MAP_COLUMNS} for r in rows]


def open_text(path: Path):
    """Open a possibly gzipped text file for reading."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, encoding="utf-8", newline="")


def write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="raise", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)
