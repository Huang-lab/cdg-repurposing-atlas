#!/usr/bin/env python3
"""Ask the places that could give a trained TxGNN model whether they do, and keep what each one answered.

TxGNN is a graph neural network of drugs, diseases and genes that its authors trained on a knowledge graph (PrimeKG). An earlier stage of this project tried it, and whether version 8 can bring it back depends on whether
anyone can have the authors' trained model, which the authors link to and do not keep with the code. This script asks each of those places once and writes what it was told to `scripts/v8_txgnn_access.json`, so that
"it cannot be had" is something that was looked at on a day and not something that was said. Nothing is downloaded but the first kilobyte of an answer.

The places are the two links to Google Drive that the authors give (the one in the README of the repository, the one in the README of its `reproduce` folder: they are read from those two files and not typed here),
the list of releases of the repository, and the report that others made of running the authors' trained models (an issue of the repository, of which the title, the state and the day it was opened are kept).
A person's name is never kept.

**What an answer decides.** A trained model *can be had* where a Drive file begins as an archive. It *cannot be had* only where every place answered, every Drive file is a plain refusal (a sign-in page), and no release
holds a file. Anything else decides nothing: a place that did not answer (a status other than 200), a page that is not a sign-in page (a large file is given behind a page that asks for a confirmation), a release
with a file of a kind this script cannot tell from a model, no link to follow. An answer that is not a refusal is not evidence that there is no model, so where nothing can be told no record is written, and the one
that is kept stays as it is.

usage, from the repository root:
    python3 -I scripts/check_txgnn_access.py            ask, and write scripts/v8_txgnn_access.json where something can be told
    python3 -I scripts/check_txgnn_access.py --check    ask nothing; check the shape of the record, say what it holds, and fail unless it says a model cannot be had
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
SIGN_IN = "a sign-in page"
CAN, CANNOT, UNDECIDED = "can be had", "cannot be had", "cannot be told"
SAID = {CAN: "a trained model can be had", CANNOT: "a trained model cannot be had", UNDECIDED: "it cannot be told whether a trained model can be had"}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def what_came(first: bytes, content_type: str, host: str) -> str:
    """What an answer is, from its first bytes: a model archive, a sign-in page, another web page or something else."""
    for signature, name in ARCHIVE_SIGNATURES.items():
        if first.startswith(signature):
            return name
    if host == "accounts.google.com":
        return SIGN_IN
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


def problems_with(record) -> list[str]:
    """What is wrong with a record as a record, so that a hand edit, or a record of another kind, is found by `--check` before anything is read from it."""
    if not isinstance(record, dict):
        return ["the record is not an object"]
    out: list[str] = []
    try:
        datetime.date.fromisoformat(record["asked_on"])
    except (KeyError, TypeError, ValueError):
        out.append("asked_on is not a day")
    for name, keys, at_least_one in (("readmes", ("file", "status", "sha256", "drive_files_linked"), True), ("drive_files", ("id", "asked", "status", "answered_by", "content_type", "kind"), False)):
        found = record.get(name)
        if not isinstance(found, list) or (at_least_one and not found):
            out.append(f"{name} is not a list of what was asked")
            continue
        for item in found:
            missing = [key for key in keys if not isinstance(item, dict) or key not in item]
            if missing:
                out.append(f"{name} has an entry without {', '.join(missing)}")
    for name, keys in (("releases", ("status", "count", "assets")), ("report_of_others", ("status", "url", "title", "state", "opened"))):
        found = record.get(name)
        missing = [key for key in keys if not isinstance(found, dict) or key not in found]
        if missing:
            out.append(f"{name} has no {', '.join(missing)}" if isinstance(found, dict) else f"{name} is missing")
    return out


def verdict(record: dict) -> tuple[str, list[str]]:
    """Whether a trained model can be had, and what stops anyone from telling where it cannot be told.

    "can be had" is a Drive file that begins as an archive. "cannot be had" is every place answered, every Drive file a sign-in page, and no release with a file. Anything else decides nothing and is said:
    a place that did not answer, a page that is not a refusal (a large file is given behind a page that asks for a confirmation), no link to follow, a release with a file this script cannot tell from a model.
    """
    if any(item["kind"] in ARCHIVE_SIGNATURES.values() for item in record["drive_files"]):
        return CAN, []
    open_questions = [f"{readme['file']} answered {readme['status']}" for readme in record["readmes"] if readme["status"] != 200]
    if not any(readme["drive_files_linked"] for readme in record["readmes"]):
        open_questions.append("no README gave a link to follow")
    open_questions += [f"Drive file {item['id']} answered {item['status']} with {item['kind']}" for item in record["drive_files"] if item["kind"] != SIGN_IN]
    if record["releases"]["status"] != 200:
        open_questions.append(f"the list of releases answered {record['releases']['status']}")
    elif record["releases"]["assets"] > 0:
        open_questions.append(f"the releases hold files ({record['releases']['assets']}) that this script cannot tell from a model")
    return (UNDECIDED, open_questions) if open_questions else (CANNOT, [])


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="ask nothing; say what the record holds")
    args = ap.parse_args(argv)
    if args.check:
        if not RECORD.is_file():
            print(f"no record: run python3 -I scripts/{Path(__file__).name}")
            return 1
        record = json.loads(RECORD.read_text(encoding="utf-8"))
        problems = problems_with(record)
        if problems:
            print(f"scripts/{RECORD.name} is not a record this script wrote: " + "; ".join(problems))
            return 1
        said, why = verdict(record)
        print(f"asked on {record['asked_on']}: {len(record['drive_files'])} Drive files ({', '.join(sorted({item['kind'] for item in record['drive_files']}))}), "
              f"{record['releases']['count']} releases, {record['releases']['assets']} release files; {SAID[said]}" + (f" ({'; '.join(why)})" if why else ""))
        if said != CANNOT:
            print("the decision in repurposing_v8/README.md rests on a record that says a model cannot be had: take it again")
        return 0 if said == CANNOT else 1
    import requests     # only a fetch needs it, so that `--check` runs with nothing installed

    session = requests.Session()
    session.headers["User-Agent"] = CLIENT
    record = check_access(session, datetime.date.today().isoformat())
    said, why = verdict(record)
    if said == UNDECIDED:
        print(f"not written: {SAID[said]} ({'; '.join(why)}). The record that is kept stays as it is; look at what each place answers, by hand.")
        return 1
    RECORD.write_text(json.dumps(record, indent=2, sort_keys=True, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"wrote scripts/{RECORD.name}: {SAID[said]}" + ("; the decision in repurposing_v8/README.md has to be taken again" if said == CAN else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
