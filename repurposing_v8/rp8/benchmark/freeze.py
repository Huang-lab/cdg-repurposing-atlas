#!/usr/bin/env python3
"""Write down the hash of everything a score will depend on, before the score is taken.

A benchmark result means something only if what produced it was fixed in advance. Otherwise a run that came out badly can be quietly adjusted and run again, and the number
that is finally published says more about the person running it than about the method.

So: everything a score depends on is hashed here, the record is written, and from then on `rp8.io` refuses to write different bytes to any file the record names.
A rerun of a stage after the freeze is a check that the result is reproducible, not a chance to change it, and the scorer asks `verify` before it takes the score.

**What is frozen.** The protocol, the release, the record of what the package reads, the libraries it runs on, every module of the package that exists at the time (which holds every method,
every rule of the register, the arithmetic of the standard and the builder of the answer list that no earlier version opened), what the methods proposed, what was nominated,
and what the order of the kinds of lead was made from: the order itself and the measurement of the development list that it came from.
Nothing about the answer list that no earlier version opened is in the record, because it does not exist yet. It is built after the freeze, from rules the freeze has already fixed.

**What is not.** The code that only shows what was scored (the report card, the tables, the pages and the documents) is written after the score and cannot change it, so it is not in the record.
That is a limit and it is said here: a module added after the freeze is not covered by it, and anything that would change a score has to be reached from a module that is.

**What the record says about itself.** When it was taken, which commit the tree was at, which Python it ran on, and that nothing in the package was uncommitted, because the freeze refuses to be taken otherwise.
Version 6's record had none of those, so there was no way to tell afterwards whether the thing that was scored was the thing that had been frozen,
and version 7's recorded "nothing uncommitted" as true even where it could not ask, which is not an answer.
"""
from __future__ import annotations

import datetime as dt
import json
import os
import platform
import subprocess
from pathlib import Path

from .. import io, paths


def what_is_frozen() -> tuple[tuple[str, tuple[Path, ...]], ...]:
    """Everything a score depends on, as it is on disk now: what is asked, what is asked of, how it is asked, and the order the answers are read in.

    Found when it is asked and not when the module is imported, so that a file written since is not missed, and so that a group that came out empty is seen to be empty.
    """
    return (
        ("the protocol", (paths.PACKAGE / "PROTOCOL.md",)),
        ("the release", (paths.RELEASE,)),
        ("what the package reads", (paths.INPUTS_MANIFEST,)),
        ("the libraries it runs on", (paths.PACKAGE / "requirements.in", paths.PACKAGE / "requirements.lock.txt")),
        ("the code", tuple(sorted(paths.CODE.rglob("*.py")))),
        ("what the methods proposed", tuple(sorted(paths.ENGINE_OUTPUTS.glob("*.csv.gz"))) + tuple(sorted(paths.ENGINE_OUTPUTS.glob("*.json")))),
        ("what is nominated", tuple(sorted(paths.RANK_OUTPUTS.glob("*")))),
        ("the order of the kinds of lead, and the development list it was made from", (
            paths.KINDS_ORDER,
            paths.BENCHMARK_OUTPUTS / "development.json",
            paths.BENCHMARK_OUTPUTS / "development_leads.csv.gz",
            paths.BENCHMARK_OUTPUTS / "development_answers.csv.gz",
        )),
    )


def _git(*arguments: str) -> str | None:
    """What git says, or nothing at all when it cannot be asked, which is not the same as an empty answer."""
    try:
        done = subprocess.run(["git", *arguments], capture_output=True, text=True, cwd=paths.PACKAGE, check=True)
        return done.stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None


def _name(path: Path) -> str:
    return path.relative_to(paths.PACKAGE).as_posix()


def refusal_reason() -> str:
    """Why a freeze may not be taken right now, or nothing when it may. A pure function of what exists, so a test can check every guard without taking a freeze."""
    if os.environ.get("PYTEST_CURRENT_TEST"):
        return "a freeze is taken by a person, not by a test"
    if paths.FREEZE_RECORD.is_file():
        return "this has already been frozen; to start again, say so in the documents and begin a new release"
    groups = what_is_frozen()
    empty = [group for group, members in groups if not members]
    if empty:
        return "nothing was found to freeze for: " + ", ".join(empty)
    missing = [_name(path) for _group, members in groups for path in members if not path.is_file()]
    if missing:
        return "these have to exist before anything can be frozen: " + ", ".join(missing)
    commit = _git("rev-parse", "HEAD")
    uncommitted = _git("status", "--porcelain", "--", ".")
    if commit is None or uncommitted is None:
        return "git cannot be asked, and the record has to say which commit the tree was at: run the freeze inside the repository, on a commit"
    if uncommitted:
        return "the package has changes that are not committed, so the record could not say which tree was frozen: commit first, and freeze the tree that was committed"
    return ""


def run() -> dict:
    reason = refusal_reason()
    if reason:
        raise PermissionError(reason)

    hashes: dict[str, str] = {}
    groups: dict[str, list[str]] = {}
    for group, members in what_is_frozen():
        groups[group] = []
        for path in members:
            hashes[_name(path)] = io.sha256_file(path)
            groups[group].append(_name(path))

    record = {
        "when": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "commit": _git("rev-parse", "HEAD"),
        "nothing_was_uncommitted": True,
        "python": platform.python_version(),
        "files": len(hashes),
        "what_is_frozen": groups,
        "sha256": dict(sorted(hashes.items())),
    }
    record["sha256_of_the_record"] = io.sha256_bytes(json.dumps(record, sort_keys=True).encode("utf-8"))
    io.write_json(paths.FREEZE_RECORD, record)
    return {"files_frozen": len(hashes), "commit": record["commit"][:12]}


def verify() -> dict:
    """Whether everything the record names still hashes the same. Writes nothing, so it can be run at any time and by anybody."""
    if not paths.FREEZE_RECORD.is_file():
        return {"frozen": False, "checked": 0, "changed": []}
    record = json.loads(paths.FREEZE_RECORD.read_text(encoding="utf-8"))
    recorded = record.get("sha256", {})
    changed = sorted(name for name, expected in recorded.items() if not (paths.PACKAGE / name).is_file() or io.sha256_file(paths.PACKAGE / name) != expected)
    return {"frozen": True, "checked": len(recorded), "changed": changed, "when": record.get("when", ""), "commit": record.get("commit", "")}
