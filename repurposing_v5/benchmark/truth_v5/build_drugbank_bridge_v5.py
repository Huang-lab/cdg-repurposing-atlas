#!/usr/bin/env python3
"""The bridge from DrugBank identifiers to the items of the two version 4 libraries (protocol section 6.2, step 9).

Why.
Step 9 of the block D builder maps a DDIEM drug to a library item by identifier first, and a DDIEM drug may carry a DrugBank identifier, which the libraries do not hold.
The libraries hold ChEMBL, ChEBI and PubChem identifiers, and UniChem (EMBL-EBI) publishes the cross references between those databases and DrugBank.
This script joins the identifiers of the library items to the DrugBank identifiers of those cross references and writes the table that says which DrugBank identifier belongs to which item.

What comes in.
Three small public tables of UniChem, downloaded one after the other with a pause of one second and the generic client name `generic-client`:
`src1src2.txt.gz` (ChEMBL and DrugBank), `src2src7.txt.gz` (DrugBank and ChEBI) and `src2src22.txt.gz` (DrugBank and PubChem compounds), each a list of identifier pairs of one structure.
UniChem joins records that have the same standard InChI, so a pair is an exact structure match and never a similarity.
Nothing is sent to UniChem about any compound, DDIEM, any label block, any gene or any person: the script asks for three files and asks no question.
(The per-compound API of UniChem was tried first and was given up: in a trial of 40 questions, 10 of the 50 attempts took about 33 s and ended in an HTTP 500, which would have made the 7,990 questions take hours; three tables are the lighter load for the service.)
The raw files are kept in the work folder (`CDG_V5_WORK`, default `~/.cache/cdg_v5_work`, outside the repository) with the time of the download and the date that the server gives,
and a rerun reads them from there; delete them to download again.

What the table says.
Its columns are `drugbank_id`, `therapeutic_id` and `via`.
`via` lists the identifier kinds of the item through which a pair reached the DrugBank identifier: `chebi`, `pubchem` and `chembl`.
A ChEBI identifier and a PubChem compound identifier belong to one library item, and a ChEMBL identifier is shared by the salts and isomers of one parent,
so a link through `chebi` or `pubchem` is specific to the item and a link only through `chembl` is a link to the whole family (the block D builder reads it that way).

Outputs (next to this script): `drugbank_bridge_v5.csv.gz` (rows sorted, no time stamp) and `DRUGBANK_BRIDGE_V5.json`, the record with the sha256 of the table.
The block D builder reads the table and stops if the sha256 of the table is not the one of the record, or if the sha256 of a library file is not the one that the record was built from.
The record also holds, for each of the three files, its url, size, sha256, row count, the date that the server gives and the time of the download.

Run from the repository root: repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/truth_v5/build_drugbank_bridge_v5.py
Options: `--offline` (read the cache only), `--work-dir` (the folder of the cache), `--out-dir`.
"""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import json
import re
import sys
import time
from collections import defaultdict
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
import io_v5  # noqa: E402
import paths_v5  # noqa: E402

BASE_URL = "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/"
ALLOWED_HOST = "ftp.ebi.ac.uk"
USER_AGENT = "generic-client"
PAUSE_BETWEEN_FILES_S = 1.0
ATTEMPTS = 3
BACKOFF_S = (5.0, 15.0)
RETRY_STATUS = (429, 500, 502, 503, 504)
MIN_ROWS = 1000                   # a table with fewer pairs is not the table that was meant

KINDS = ("chebi", "pubchem", "chembl")
LIBRARY_COLUMN = {"chembl": "chembl_id", "chebi": "chebi_id", "pubchem": "pubchem_cid"}
ID_PATTERN = {"chembl": re.compile(r"CHEMBL\d+"), "chebi": re.compile(r"CHEBI:\d+"), "pubchem": re.compile(r"\d+"), "drugbank": re.compile(r"DB\d{5}")}


@dataclass(frozen=True)
class Source:
    kind: str           # the library identifier kind that the file joins to DrugBank
    path: str           # below BASE_URL
    left: str           # UniChem source number of the first column
    right: str          # UniChem source number of the second column
    drugbank_left: bool

    @property
    def name(self) -> str:
        return self.path.rsplit("/", 1)[-1]


# UniChem source numbers: ChEMBL 1, DrugBank 2, ChEBI 7, PubChem compounds 22; the header of each file is checked against them.
SOURCES = (
    Source("chembl", "src_id1/src1src2.txt.gz", "1", "2", drugbank_left=False),
    Source("chebi", "src_id2/src2src7.txt.gz", "2", "7", drugbank_left=True),
    Source("pubchem", "src_id2/src2src22.txt.gz", "2", "22", drugbank_left=True),
)
TABLE_NAME = "drugbank_bridge_v5.csv.gz"
RECORD_NAME = "DRUGBANK_BRIDGE_V5.json"
TABLE_COLUMNS = ["drugbank_id", "therapeutic_id", "via"]
LIBRARY_FILES = ("L_drug_approved_v4.csv", "L_nutr_clean_v4.csv")
LIBRARY_RECORD = paths_v5.LIBRARY_V4 / "LIBRARY_V4_FROZEN.json"


class BridgeError(RuntimeError):
    """The bridge cannot be built from what was downloaded."""


@dataclass(frozen=True)
class Reply:
    status: int
    body: bytes
    last_modified: str = ""
    etag: str = ""


Transport = Callable[[str], Reply]


def http_transport(url: str) -> Reply:
    """One GET with the generic client name and nothing else; no redirect is followed and only the host of UniChem may be called."""
    import requests

    if not url.startswith(f"https://{ALLOWED_HOST}/"):
        raise BridgeError(f"only {ALLOWED_HOST} may be called, not {url}")
    response = requests.get(url, headers={"User-Agent": USER_AGENT}, timeout=(10, 120), allow_redirects=False)
    return Reply(response.status_code, response.content, response.headers.get("Last-Modified", ""), response.headers.get("ETag", ""))


# ---------------------------------------------------------------------------------------------
# the raw files and their cache
# ---------------------------------------------------------------------------------------------
def cache_folder(work: Path | None = None) -> Path:
    return (Path(work) if work else paths_v5.work_dir()) / "downloads" / "unichem_bulk"


def fetch_source(source: Source, transport: Transport, folder: Path, offline: bool = False, sleep: Callable[[float], None] = time.sleep,
                 now: Callable[[], dt.datetime] | None = None) -> tuple[bytes, dict]:
    """The raw bytes of one file and what is known of them (from the cache when it is there); the file is checked at once, so a wrong file is never cached."""
    data_path, meta_path = folder / source.name, folder / f"{source.name}.meta.json"
    if data_path.exists() and meta_path.exists():
        return data_path.read_bytes(), json.loads(meta_path.read_text(encoding="utf-8"))
    if offline:
        raise BridgeError(f"{source.name} is not in the cache and the run is offline")
    url = BASE_URL + source.path
    reply = Reply(0, b"")
    for attempt in range(ATTEMPTS):
        try:
            reply = transport(url)
        except Exception:
            # a timeout or a connection error is a failed attempt, never a guess
            reply = Reply(0, b"")
        if reply.status == 200:
            break
        if reply.status not in (0, *RETRY_STATUS):
            break
        if attempt + 1 < ATTEMPTS:
            sleep(BACKOFF_S[min(attempt, len(BACKOFF_S) - 1)])
    if reply.status != 200:
        raise BridgeError(f"{source.name} could not be downloaded (HTTP {reply.status})")
    parse_pairs(reply.body, source)
    stamp = (now or (lambda: dt.datetime.now(dt.timezone.utc)))().strftime("%Y-%m-%dT%H:%M:%SZ")
    meta = {"etag": reply.etag, "fetched_utc": stamp, "last_modified": reply.last_modified, "url": url}
    paths_v5.check_writable(data_path)
    folder.mkdir(parents=True, exist_ok=True)
    data_path.write_bytes(reply.body)
    meta_path.write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return reply.body, meta


def parse_pairs(body: bytes, source: Source) -> list[tuple[str, str]]:
    """The pairs of a file as (DrugBank identifier, identifier of the library kind); the header and every line are checked."""
    try:
        lines = gzip.decompress(body).decode("utf-8").splitlines()
    except (OSError, EOFError, UnicodeDecodeError) as error:
        raise BridgeError(f"{source.name} is not a gzip text file") from error
    if not lines or lines[0].strip() != f"From src:'{source.left}'\tTo src:'{source.right}'":
        raise BridgeError(f"{source.name} does not have the header that joins source {source.left} to source {source.right}")
    pairs = []
    for line in lines[1:]:
        fields = line.split("\t")
        if len(fields) != 2:
            raise BridgeError(f"{source.name} has a line that is not a pair")
        drugbank, other = (fields[0], fields[1]) if source.drugbank_left else (fields[1], fields[0])
        if not ID_PATTERN["drugbank"].fullmatch(drugbank) or not ID_PATTERN[source.kind].fullmatch(other):
            raise BridgeError(f"{source.name} has an identifier of an unexpected shape")
        pairs.append((drugbank, other))
    if len(pairs) < MIN_ROWS:
        raise BridgeError(f"{source.name} has only {len(pairs)} pairs")
    return pairs


# ---------------------------------------------------------------------------------------------
# the items and the table
# ---------------------------------------------------------------------------------------------
def library_items(library_dir: Path | None = None) -> pd.DataFrame:
    """Every item of the two libraries once (an item in both is listed once), with the three identifier columns."""
    folder = Path(library_dir or paths_v5.LIBRARY_V4)
    frames = [pd.read_csv(folder / name, dtype=str, keep_default_na=False)[["therapeutic_id", "chembl_id", "chebi_id", "pubchem_cid"]] for name in LIBRARY_FILES]
    items = pd.concat(frames, ignore_index=True).drop_duplicates()
    if items["therapeutic_id"].duplicated().any():
        raise BridgeError("an item of the libraries has two rows with different identifiers")
    return items.sort_values("therapeutic_id", kind="mergesort").reset_index(drop=True)


def build_table(items: pd.DataFrame, pairs: dict[str, list[tuple[str, str]]]) -> tuple[pd.DataFrame, dict]:
    """The bridge rows and the counts that the record keeps."""
    by_kind: dict[str, dict[str, set[str]]] = {kind: defaultdict(set) for kind in KINDS}
    for kind, rows in pairs.items():
        for drugbank, other in rows:
            by_kind[kind][other].add(drugbank)
    links: dict[tuple[str, str], set[str]] = defaultdict(set)
    for item in items.itertuples(index=False):
        for kind in KINDS:
            identifier = str(getattr(item, LIBRARY_COLUMN[kind])).strip()
            if identifier:
                for drugbank in by_kind[kind].get(identifier, ()):
                    links[(drugbank, item.therapeutic_id)].add(kind)
    rows = [{"drugbank_id": db, "therapeutic_id": tid, "via": "|".join(k for k in KINDS if k in kinds)} for (db, tid), kinds in sorted(links.items())]
    table = pd.DataFrame(rows, columns=TABLE_COLUMNS)
    per_drugbank = table.groupby("drugbank_id")["therapeutic_id"].nunique() if len(table) else pd.Series(dtype=int)
    counts = {"drugbank_ids": int(table["drugbank_id"].nunique()), "drugbank_ids_with_more_than_one_item": int((per_drugbank > 1).sum()), "items_with_a_drugbank_id": int(table["therapeutic_id"].nunique()),
              "links_by_kind": {k: sum(1 for kinds in links.values() if k in kinds) for k in KINDS}, "rows": len(table)}
    return table, counts


def library_hashes(library_dir: Path | None = None) -> dict[str, str]:
    folder = Path(library_dir or paths_v5.LIBRARY_V4)
    return {name: io_v5.sha256_file(folder / name) for name in LIBRARY_FILES}


def check_library_against_record(hashes: dict[str, str], record_path: Path = LIBRARY_RECORD) -> None:
    """The libraries are those of version 4 and are not changed: stop if a file is not the one that the version 4 record names."""
    recorded = json.loads(Path(record_path).read_text(encoding="utf-8"))["sha256"]
    for name, digest in hashes.items():
        if recorded.get(name) != digest:
            raise BridgeError(f"{name} is not the file named by {Path(record_path).name}")


def write_outputs(table: pd.DataFrame, counts: dict, files: dict[str, dict], out_dir: Path, hashes: dict[str, str]) -> tuple[Path, Path]:
    out_dir = Path(out_dir)
    table_path = io_v5.write_csv(out_dir / TABLE_NAME, table)
    record = {
        "client": USER_AGENT,
        "columns": TABLE_COLUMNS,
        "counts": counts,
        "downloaded_utc": max(f["fetched_utc"] for f in files.values()),
        "files": files,
        "library_sha256": hashes,
        "service": "UniChem wholeSourceMapping tables (exact cross references of records with the same standard InChI); no question about any compound was asked",
        "table": TABLE_NAME,
        "table_sha256": io_v5.sha256_file(table_path),
    }
    record_path = io_v5.write_json(out_dir / RECORD_NAME, record)
    return table_path, record_path


def build(library_dir: Path | None = None, out_dir: Path | None = None, transport: Transport | None = None, work_dir: Path | None = None, offline: bool = False,
          sleep: Callable[[float], None] = time.sleep, now: Callable[[], dt.datetime] | None = None) -> dict:
    items = library_items(library_dir)
    hashes = library_hashes(library_dir)
    if library_dir is None:
        check_library_against_record(hashes)
    folder = cache_folder(work_dir)
    pairs: dict[str, list[tuple[str, str]]] = {}
    files: dict[str, dict] = {}
    for n, source in enumerate(SOURCES):
        if n:
            sleep(PAUSE_BETWEEN_FILES_S)
        body, meta = fetch_source(source, transport or http_transport, folder, offline=offline, sleep=sleep, now=now)
        pairs[source.kind] = parse_pairs(body, source)
        files[source.name] = {"bytes": len(body), "etag": meta.get("etag", ""), "fetched_utc": meta["fetched_utc"], "last_modified": meta.get("last_modified", ""), "pairs": len(pairs[source.kind]),
                              "sha256": hashlib.sha256(body).hexdigest(), "url": meta["url"]}
    table, counts = build_table(items, pairs)
    table_path, record_path = write_outputs(table, counts, files, Path(out_dir) if out_dir else HERE, hashes)
    return {"rows": len(table), "table": str(table_path), "record": str(record_path)}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("--offline", action="store_true", help="read the cache only")
    parser.add_argument("--work-dir", default=None, help="folder that holds the cache (default: the work folder of version 5)")
    parser.add_argument("--out-dir", default=None, help="folder of the two outputs (default: next to this script)")
    args = parser.parse_args(argv)
    try:
        result = build(out_dir=Path(args.out_dir) if args.out_dir else None, work_dir=Path(args.work_dir) if args.work_dir else None, offline=args.offline)
    except BridgeError as error:
        print(f"stopped: {error}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
