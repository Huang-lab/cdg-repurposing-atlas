#!/usr/bin/env python3
"""Fetch the inputs that version 8 does not copy from version 7, write them into `repurposing_v8/inputs/`, and record where each one came from.

Version 8 reads nothing outside its own folder, and a method that needs data version 7 never held has it fetched here, once, by a script that is kept, so that a reader can see what was asked of whom.
Each fetched file is recorded in `scripts/v8_fetched_inputs.json` with its address, its release, the day it was taken and its hash; `scripts/vendor_v8_inputs.py` adds those records to the manifest of the inputs
(kind "fetched"), and the first stage of the run checks every file against it. The fetched files are committed, because the service they came from changes and a result that cannot be run again from the same bytes
is not a result.

**structures**: the 2D structure keys of PubChem, for the look-alike method. PubChem describes every compound by 881 yes-or-no questions about its structure (does it have a ring of six, a nitrogen next to a carbon,
and so on), the answers are kept as one fingerprint, and two compounds are alike to the degree that they answer yes to the same questions: the fraction of the questions either answers yes to that both do
(the Tanimoto coefficient). The catalogue entries are looked up by InChIKey, which every entry has, and the metabolites of the metabolic model by the PubChem compound number its annotation gives.
Nothing is computed here and no chemistry library is used: the keys are PubChem's own.

usage, from the repository root:
    python3 -I scripts/fetch_v8_inputs.py structures        fetch, write the two files and their records
    python3 -I scripts/fetch_v8_inputs.py structures --check   write nothing; say whether the two files are the ones recorded
"""
from __future__ import annotations

import argparse
import csv
import datetime
import gzip
import hashlib
import io
import json
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import requests

REPO = Path(__file__).resolve().parent.parent
INPUTS = REPO / "repurposing_v8" / "inputs"
RECORDS = REPO / "scripts" / "v8_fetched_inputs.json"
MANIFEST = INPUTS / "INPUTS_MANIFEST.json"

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
PUBCHEM_RELEASE = "PubChem, rolling release as taken on the day recorded"
# PubChem asks for no more than five requests a second; this is one every quarter of a second, in batches of a hundred.
BATCH = 100
PAUSE = 0.25
CLIENT = "cdg-repurposing-fetch/1.0"

CATALOGUE_FILE = "library/catalogue_structure_keys.csv.gz"
METABOLITE_FILE = "model/metabolite_structure_keys.csv.gz"
RDF = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}resource"
SBML = "{http://www.sbml.org/sbml/level3/version1/core}"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def gzip_deterministic(text: str) -> bytes:
    """The same bytes every time: no file name and no time in the header."""
    out = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0, compresslevel=9) as handle:
        handle.write(text.encode("utf-8"))
    return out.getvalue()


def table(header: list[str], rows: list[list[str]]) -> bytes:
    out = io.StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return gzip_deterministic(out.getvalue())


def inchikeys_of_the_catalogue() -> list[str]:
    keys: set[str] = set()
    for name in ("drug_library.csv", "nutrient_library.csv"):
        with open(INPUTS / "library" / name, newline="", encoding="utf-8") as handle:
            keys |= {row["inchikey"] for row in csv.DictReader(handle) if row.get("inchikey")}
    return sorted(keys)


def compounds_of_the_model() -> list[str]:
    """The PubChem compound number of every metabolite of the model that its annotation gives one for, once each, in numeric order."""
    cids: set[str] = set()
    with gzip.open(INPUTS / "model" / "human_gem.xml.gz", "rb") as handle:
        for _event, element in ET.iterparse(handle):
            if element.tag == SBML + "species":
                for ref in element.iter():
                    resource = ref.get(RDF) or ""
                    if "pubchem.compound/" in resource:
                        cids.add(resource.rsplit("/", 1)[1])
                        break
                element.clear()
    return sorted(cids, key=int)


def ask(session: requests.Session, url: str, data: dict | None = None) -> str:
    """One request, retried a few times when the service is busy; a compound it does not know is an empty answer and not an error.

    PubChem answers the part of a batch that it knows and leaves the rest out, so a 404 means that none of the batch was known and nothing is lost by taking it as an empty answer.
    """
    for attempt in range(6):
        response = session.post(url, data=data, timeout=180) if data else session.get(url, timeout=180)
        if response.status_code == 200:
            return response.text
        if response.status_code == 404:
            return ""
        time.sleep(3 + 4 * attempt)
    raise SystemExit(f"{url}: {response.status_code} {response.text[:200]}")


def batches(items: list[str], size: int):
    for start in range(0, len(items), size):
        yield items[start:start + size]


def fetch_catalogue(session: requests.Session, keys: list[str]) -> list[list[str]]:
    rows: dict[str, list[str]] = {}
    for chunk in batches(keys, BATCH):
        text = ask(session, f"{PUBCHEM}/inchikey/property/Fingerprint2D,InChIKey/CSV", data={"inchikey": ",".join(chunk)})
        for record in csv.DictReader(io.StringIO(text)):
            rows[record["InChIKey"]] = [record["InChIKey"], record["CID"], record["Fingerprint2D"]]
        time.sleep(PAUSE)
    return [rows[key] for key in sorted(rows)]


def fetch_metabolites(session: requests.Session, cids: list[str]) -> list[list[str]]:
    rows: dict[str, list[str]] = {}
    for chunk in batches(cids, BATCH):
        text = ask(session, f"{PUBCHEM}/cid/{','.join(chunk)}/property/Fingerprint2D/CSV")
        for record in csv.DictReader(io.StringIO(text)):
            rows[record["CID"]] = [record["CID"], record["Fingerprint2D"]]
        time.sleep(PAUSE)
    return [rows[cid] for cid in sorted(rows, key=int)]


def record_of(path: str, data: bytes, role: str, url: str, today: str, asked: int, found: int) -> dict:
    return {
        "path": path,
        "kind": "fetched",
        "bytes": len(data),
        "sha256": sha256_bytes(data),
        "role": role,
        "origin": {"url": url, "retrieved": today, "release": PUBCHEM_RELEASE, "asked_for": asked, "answered": found, "script": "scripts/fetch_v8_inputs.py"},
        "upstream": {"source": "PubChem, 2D structure keys", "record": "scripts/fetch_v8_inputs.py", "release": PUBCHEM_RELEASE, "retrieved": today},
    }


def structures() -> int:
    import requests     # only a fetch needs it, so that `--check` runs with nothing installed

    today = datetime.date.today().isoformat()
    session = requests.Session()
    session.headers["User-Agent"] = CLIENT
    keys, cids = inchikeys_of_the_catalogue(), compounds_of_the_model()
    print(f"asking PubChem for {len(keys):,} catalogue entries by InChIKey and {len(cids):,} metabolites by compound number", flush=True)
    catalogue, metabolites = fetch_catalogue(session, keys), fetch_metabolites(session, cids)
    print(f"answered for {len(catalogue):,} of the entries and {len(metabolites):,} of the metabolites", flush=True)
    files = {
        CATALOGUE_FILE: (
            table(["inchikey", "cid", "fingerprint"], catalogue),
            "the 2D structure keys that PubChem gives each entry of the two candidate catalogues, by InChIKey, so that the look-alike method can say how alike a candidate is to a compound the body makes",
            f"{PUBCHEM}/inchikey/property/Fingerprint2D,InChIKey/CSV", len(keys), len(catalogue),
        ),
        METABOLITE_FILE: (
            table(["cid", "fingerprint"], metabolites),
            "the 2D structure keys that PubChem gives each metabolite of the human metabolic model that has a PubChem compound number, so that the look-alike method can compare a candidate with what an enzyme makes or uses",
            f"{PUBCHEM}/cid/<compound numbers>/property/Fingerprint2D/CSV", len(cids), len(metabolites),
        ),
    }
    records = []
    for path, (data, role, url, asked, found) in files.items():
        target = INPUTS / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
        records.append(record_of(path, data, role, url, today, asked, found))
        print(f"wrote inputs/{path}: {len(data):,} bytes")
    others = [entry for entry in read_records() if entry["path"] not in files]
    RECORDS.write_text(json.dumps(sorted(others + records, key=lambda entry: entry["path"]), indent=2, sort_keys=True, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"recorded in scripts/{RECORDS.name}; now run: python3 -I scripts/vendor_v8_inputs.py")
    return 0


def read_records() -> list[dict]:
    return json.loads(RECORDS.read_text(encoding="utf-8")) if RECORDS.is_file() else []


def check_structures() -> int:
    """Write nothing. The two files are the ones the record names, by size and by hash, and the manifest of the inputs says the same of them."""
    problems = []
    listed = {entry["path"]: entry for entry in read_records()}
    manifest = {entry["path"]: entry for entry in json.loads(MANIFEST.read_text(encoding="utf-8"))["files"]} if MANIFEST.is_file() else {}
    for path in (CATALOGUE_FILE, METABOLITE_FILE):
        record, file = listed.get(path), INPUTS / path
        if record is None:
            problems.append(f"scripts/{RECORDS.name} has no record of inputs/{path}")
        elif not file.is_file():
            problems.append(f"missing: inputs/{path}")
        elif (len(file.read_bytes()), sha256_bytes(file.read_bytes())) != (record["bytes"], record["sha256"]):
            problems.append(f"not the file that was fetched: inputs/{path}")
        elif (manifest.get(path) or {}).get("sha256") != record["sha256"] or manifest[path].get("bytes") != record["bytes"]:
            problems.append(f"the manifest of the inputs does not agree with scripts/{RECORDS.name} about inputs/{path}: run python3 -I scripts/vendor_v8_inputs.py")
    for line in problems:
        print(line)
    print("the fetched structure keys are the files recorded" if not problems else "run: python3 -I scripts/fetch_v8_inputs.py structures")
    return 1 if problems else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=["structures"])
    ap.add_argument("--check", action="store_true", help="write nothing; say whether the files are the ones recorded")
    args = ap.parse_args(argv)
    return check_structures() if args.check else structures()


if __name__ == "__main__":
    sys.exit(main())
