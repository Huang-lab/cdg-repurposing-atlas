#!/usr/bin/env python3
"""Ask the places that could give a trained TxGNN model whether they do, and keep what each one answered.

TxGNN is a graph neural network of drugs, diseases and genes that its authors trained on a knowledge graph (PrimeKG). An earlier stage of this project tried it, and whether version 8 can bring it back depends on whether
anyone can have the authors' trained model, which the authors link to and do not keep with the code. This script asks each of those places once and writes what it was told to `scripts/v8_txgnn_access.json`, so that
"it cannot be had" is something that was looked at on a day and not something that was said. Nothing is downloaded but the first kilobyte of an answer.

The places are the two links to Google Drive that the authors give (the one in the README of the repository, the one in the README of its `reproduce` folder: they are read from those two files and not typed here),
the list of releases of the repository, and the report that others made of running the authors' trained models (an issue of the repository, of which the title, the state and the day it was opened are kept).
A person's name is never kept.

usage, from the repository root:
    python3 -I scripts/check_txgnn_access.py            ask, and write scripts/v8_txgnn_access.json
    python3 -I scripts/check_txgnn_access.py --check    ask nothing; say what the record holds
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import re
import sys
from pathlib import Path
from urllib.parse import urlparse

REPO = Path(__file__).resolve().parent.parent
RECORD = REPO / "scripts" / "v8_txgnn_access.json"
CLIENT = "cdg-repurposing-fetch/1.0"
REPOSITORY = "mims-harvard/TxGNN"
RAW = f"https://raw.githubusercontent.com/{REPOSITORY}/main"
API = f"https://api.github.com/repos/{REPOSITORY}"
READMES = ("README.md", "reproduce/README.md")
REPORT_ISSUE = 29
DRIVE_LINK = re.compile(r"https://drive\.google\.com/file/d/([A-Za-z0-9_-]+)")
DRIVE_DOWNLOAD = "https://drive.google.com/uc?export=download&id={}"
PEEK = 1024
TIMEOUT = 60
# The first bytes of the kinds of file a trained model is shipped in: a zip (which is what a PyTorch checkpoint is), a gzip, a pickle.
ARCHIVE_SIGNATURES = {b"PK\x03\x04": "a zip archive", b"\x1f\x8b": "a gzip file", b"\x80\x04": "a pickle", b"\x80\x05": "a pickle"}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def what_came(first: bytes, content_type: str, host: str) -> str:
    """What an answer is, from its first bytes: a model archive, a sign-in page, another web page or something else."""
    for signature, name in ARCHIVE_SIGNATURES.items():
        if first.startswith(signature):
            return name
    if host == "accounts.google.com":
        return "a sign-in page"
    if content_type.lower().startswith("text/html") or first.lstrip().lower().startswith((b"<!doctype html", b"<html")):
        return "a web page"
    return "something else"


def drive_ids(text: str) -> list[str]:
    """The identifiers of the Google Drive files a page links to, in the order they first appear."""
    return list(dict.fromkeys(DRIVE_LINK.findall(text)))


def ask(session, url: str) -> dict:
    """What an address answered: its status, where the answer finally came from, and what the first kilobyte is."""
    with session.get(url, stream=True, timeout=TIMEOUT) as response:
        first = b""
        for chunk in response.iter_content(PEEK):
            first = chunk[:PEEK]
            break
        content_type = (response.headers.get("content-type") or "").split(";")[0].strip()
        host = urlparse(response.url).netloc
        return {"asked": url, "status": response.status_code, "answered_by": host, "content_type": content_type, "kind": what_came(first, content_type, host)}


def read_text(session, url: str) -> tuple[int, str]:
    response = session.get(url, timeout=TIMEOUT)
    return response.status_code, response.text


def check_access(session, today: str) -> dict:
    """The record: the READMEs and the Drive files they link to, the releases, and the report of others."""
    readmes, links = [], []
    for name in READMES:
        status, text = read_text(session, f"{RAW}/{name}")
        found = drive_ids(text) if status == 200 else []
        readmes.append({"file": name, "status": status, "sha256": sha256_bytes(text.encode("utf-8")), "drive_files_linked": found})
        links += found
    drive = [{**ask(session, DRIVE_DOWNLOAD.format(identifier)), "id": identifier} for identifier in dict.fromkeys(links)]
    status, text = read_text(session, f"{API}/releases")
    releases = json.loads(text) if status == 200 else []
    status_issue, text_issue = read_text(session, f"{API}/issues/{REPORT_ISSUE}")
    issue = json.loads(text_issue) if status_issue == 200 else {}
    return {
        "asked_on": today,
        "client": CLIENT,
        "repository": f"https://github.com/{REPOSITORY}",
        "readmes": readmes,
        "drive_files": drive,
        "releases": {"status": status, "count": len(releases), "assets": sum(len(release.get("assets", [])) for release in releases)},
        "report_of_others": {"status": status_issue, "url": issue.get("html_url", ""), "title": issue.get("title", ""), "state": issue.get("state", ""), "opened": (issue.get("created_at") or "")[:10]},
    }


def can_be_had(record: dict) -> bool:
    """Whether any of the places gave a model: a Drive file that is an archive, or a release with a file."""
    return any(item["kind"] in ARCHIVE_SIGNATURES.values() for item in record["drive_files"]) or record["releases"]["assets"] > 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="ask nothing; say what the record holds")
    args = ap.parse_args(argv)
    if args.check:
        if not RECORD.is_file():
            print(f"no record: run python3 -I scripts/{Path(__file__).name}")
            return 1
        record = json.loads(RECORD.read_text(encoding="utf-8"))
        print(f"asked on {record['asked_on']}: {len(record['drive_files'])} Drive files ({', '.join(sorted({item['kind'] for item in record['drive_files']}))}), "
              f"{record['releases']['count']} releases, {record['releases']['assets']} release files; a trained model {'can' if can_be_had(record) else 'cannot'} be had")
        return 0
    import requests     # only a fetch needs it, so that `--check` runs with nothing installed

    session = requests.Session()
    session.headers["User-Agent"] = CLIENT
    record = check_access(session, datetime.date.today().isoformat())
    RECORD.write_text(json.dumps(record, indent=2, sort_keys=True, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"wrote scripts/{RECORD.name}: a trained model {'can' if can_be_had(record) else 'cannot'} be had")
    return 0


if __name__ == "__main__":
    sys.exit(main())
