#!/usr/bin/env python3
"""Write down the hash of everything a score will depend on, before the score is taken.

A benchmark result means something only if what produced it was fixed in advance. Otherwise a run that came out badly can be quietly adjusted and run again, and the number
that is finally published says more about the person running it than about the method.

So: everything a score depends on is hashed here, the record is written, and from then on `rp7.io` refuses to write different bytes to any file the record names.
A rerun of a stage after the freeze is a check that the result is reproducible, not a chance to change it.

The record carries, besides the hashes, the things that say the freeze was real: when it was taken, which commit the tree was at, and whether anything was uncommitted at the time.
Version 6's freeze record had none of those, so there was no way to tell afterwards whether the thing that was scored was the thing that had been frozen.
"""
from __future__ import annotations

import datetime as dt
import json
import subprocess

from .. import io, paths

# Everything a score depends on: what is asked, what is asked of, how it is asked, and the answers.
WHAT_IS_FROZEN = (
    ("the protocol", (paths.PACKAGE / "PROTOCOL.md",)),
    ("the release", (paths.RELEASE,)),
    ("what the package reads", (paths.INPUTS_MANIFEST,)),
    ("the code", tuple(sorted(p for p in paths.CODE.rglob("*.py") if "__pycache__" not in p.parts))),
    ("what the methods proposed", tuple(sorted(paths.ENGINE_OUTPUTS.glob("*.csv.gz"))) + tuple(sorted(paths.ENGINE_OUTPUTS.glob("*.json")))),
    ("what is nominated", tuple(sorted(paths.RANK_OUTPUTS.glob("*"))) ),
)


def _git(*arguments: str) -> str:
    try:
        done = subprocess.run(["git", *arguments], capture_output=True, text=True, cwd=paths.PACKAGE, check=True)
        return done.stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return ""


def refusal_reason() -> str:
    """Why a freeze may not be taken right now, or nothing when it may."""
    import os

    if os.environ.get("PYTEST_CURRENT_TEST"):
        return "a freeze is taken by a person, not by a test"
    if paths.FREEZE_RECORD.is_file():
        return "this has already been frozen; to start again, say so in the documents and begin a new release"
    missing = [str(path.relative_to(paths.PACKAGE)) for _group, paths_ in WHAT_IS_FROZEN for path in paths_ if not path.is_file()]
    if missing:
        return "these have to exist before anything can be frozen: " + ", ".join(missing)
    return ""


def run() -> dict:
    reason = refusal_reason()
    if reason:
        raise PermissionError(reason)

    hashes: dict[str, str] = {}
    groups: dict[str, list[str]] = {}
    for group, members in WHAT_IS_FROZEN:
        groups[group] = []
        for path in members:
            name = path.relative_to(paths.PACKAGE).as_posix()
            hashes[name] = io.sha256_file(path)
            groups[group].append(name)

    record = {
        "when": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "commit": _git("rev-parse", "HEAD"),
        "nothing_was_uncommitted": not _git("status", "--porcelain"),
        "files": len(hashes),
        "what_is_frozen": groups,
        "sha256": dict(sorted(hashes.items())),
    }
    record["sha256_of_the_record"] = io.sha256_bytes(json.dumps(record, sort_keys=True).encode("utf-8"))
    io.write_json(paths.FREEZE_RECORD, record)
    return {"files_frozen": len(hashes), "commit": record["commit"][:12] or "not in a repository", "nothing_uncommitted": record["nothing_was_uncommitted"]}


def verify() -> dict:
    """Whether everything the record names still hashes the same. Writes nothing, so it can be run at any time and by anybody."""
    if not paths.FREEZE_RECORD.is_file():
        return {"frozen": False, "checked": 0, "changed": []}
    record = json.loads(paths.FREEZE_RECORD.read_text(encoding="utf-8"))
    changed = [
        name for name, recorded in record["sha256"].items()
        if not (paths.PACKAGE / name).is_file() or io.sha256_file(paths.PACKAGE / name) != recorded
    ]
    return {"frozen": True, "checked": len(record["sha256"]), "changed": sorted(changed), "when": record["when"], "commit": record["commit"]}
