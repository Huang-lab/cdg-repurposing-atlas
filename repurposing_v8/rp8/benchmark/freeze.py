#!/usr/bin/env python3
"""Write down the hash of everything a score will depend on, before the score is taken.

A benchmark result means something only if what produced it was fixed in advance. Otherwise a run that came out badly can be quietly adjusted and run again, and the number
that is finally published says more about the person running it than about the method.

So: everything a score depends on is hashed here, the record is written, and from then on `rp8.io` refuses to write different bytes to any file the record names.
A rerun of a stage after the freeze is a check that the result is reproducible, not a chance to change it, and the scorer asks `verify` before it takes the score.

**What is frozen.** The protocol, the release, the record of what the package reads, the libraries it runs on, every module of the package that exists at the time and `run.py`, which is what calls them
(that holds every method, every rule of the register, the arithmetic of the standard and the builder of the answer list that no earlier version opened), what the methods proposed, what was nominated,
and what the order of the kinds of lead was made from: the order itself and the measurement of the development list that it came from.
The freeze is refused until the code of every stage that the score needs has been written, the builder of the new list included, so that a builder written afterwards, knowing how the methods did, cannot be passed off as one that was frozen.
Nothing about the answer list that no earlier version opened is in the record, because it does not exist yet. It is built after the freeze, from rules the freeze has already fixed.

**What is not.** The code that only shows what was scored (the report card, the tables, the pages and the documents) is written after the score and cannot change it, so it is not in the record: `AFTER_THE_SCORE` names it,
a test holds that list to the stage list, and another test holds that no frozen module imports any of it. Nor are the tests, which cannot change a score, or the scripts at the root of the repository, none of which a stage runs.
A file that is new in a group the record names counts as a change, because the record names every file the group held; a file in no group, a document or a page or a test, is not one.
Where a file of the record is edited, or the record itself is, `verify` says so: the record carries its own hash, so an edit of one part of it that does not edit the rest is found.
That is not a defence against someone who can write all of it, and it does not claim to be: the commit it names is what a person checks it against.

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

from .. import inputs, io, paths, stages


AFTER_THE_SCORE = ("rp8/benchmark/report_card.py", "rp8/tables/", "rp8/pages/", "rp8/docs/")
"""What is written after the score and only shows it, by where it starts from the root of the package (a folder ends in a slash). The stage list says which stages those are, and a test holds the two to each other."""


def _name(path: Path) -> str:
    return path.relative_to(paths.PACKAGE).as_posix()


def named(things: list[str], between: str, most: int = 5) -> str:
    """At most five of them, and a count of the rest, so that a refusal can still be read when a whole folder has changed."""
    return between.join(things[:most]) + (f" and {len(things) - most} more" if len(things) > most else "")


def written_after_the_score(path: Path) -> bool:
    """Whether a file is one of those, by where it is from the root of the package: a name that only has one of them somewhere inside it is not."""
    return any(_name(path).startswith(shown) for shown in AFTER_THE_SCORE)


def file_of(module: str) -> Path:
    """Where the code of a module is: its file, or the marker of its package when it is a package. A module that is not there at all is named as a file, which is what is missing."""
    base = paths.PACKAGE.joinpath(*module.split("."))
    return base / "__init__.py" if base.is_dir() else base.with_suffix(".py")


def code_the_score_stands_on() -> tuple[tuple[str, Path], ...]:
    """The code of the score and of every stage it needs, by the stage list: where it has to be before a freeze may be taken, and nothing in it is shown after the score."""
    return tuple((name, file_of(stages.BY_NAME[name].module)) for name in (*stages.BY_NAME["score"].all_needs(), "score"))


def _files(folder: Path, pattern: str) -> tuple[Path, ...]:
    """The files of a folder that match, and only files: a folder inside it, and what a machine leaves behind in a folder it has opened (`.DS_Store`), are not outputs."""
    return tuple(sorted(path for path in folder.glob(pattern) if path.is_file() and not path.name.startswith(".")))


def what_is_frozen() -> tuple[tuple[str, tuple[Path, ...]], ...]:
    """Everything a score depends on, as it is on disk now: what is asked, what is asked of, how it is asked, and the order the answers are read in.

    Found when it is asked and not when the module is imported, so that a file written since is not missed, and so that a group that came out empty is seen to be empty.
    """
    code = [path for path in paths.CODE.rglob("*.py") if not written_after_the_score(path)] + [paths.PACKAGE / "run.py"]
    return (
        ("the protocol", (paths.PACKAGE / "PROTOCOL.md",)),
        ("the release", (paths.RELEASE,)),
        ("what the package reads", (paths.INPUTS_MANIFEST,)),
        ("the libraries it runs on", (paths.PACKAGE / "requirements.in", paths.PACKAGE / "requirements.lock.txt")),
        ("the code", tuple(sorted(code))),
        ("what the methods proposed", _files(paths.ENGINE_OUTPUTS, "*.csv.gz") + _files(paths.ENGINE_OUTPUTS, "*.json")),
        ("what is nominated", _files(paths.RANK_OUTPUTS, "*")),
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


def refusal_reason() -> str:
    """Why a freeze may not be taken right now, or nothing when it may. A pure function of what exists, so a test can check every guard without taking a freeze."""
    if os.environ.get("PYTEST_CURRENT_TEST"):
        return "a freeze is taken by a person, not by a test"
    if paths.FREEZE_RECORD.is_file():
        return "this has already been frozen; to start again, say so in the documents and begin a new release"
    unwritten: dict[str, list[str]] = {}
    for stage, path in code_the_score_stands_on():
        if not path.is_file():
            unwritten.setdefault(_name(path), []).append(stage)
    if unwritten:
        return "the code of these stages is not written yet, and what is not written cannot have been frozen: " + ", ".join(f"{' and '.join(stages_)} ({where})" for where, stages_ in unwritten.items())
    groups = what_is_frozen()
    empty = [group for group, members in groups if not members]
    if empty:
        return "nothing was found to freeze for: " + ", ".join(empty)
    missing = [_name(path) for _group, members in groups for path in members if not path.is_file()]
    if missing:
        return "these have to exist before anything can be frozen: " + ", ".join(missing)
    unlike = inputs.problems()
    if unlike:
        return f"what the package reads is not what the manifest records ({named(unlike, '; ')}): restore it, or copy the inputs in again, before anything is frozen on them"
    commit = _git("rev-parse", "HEAD")
    uncommitted = _git("status", "--porcelain", "--", ".")
    tracked = _git("ls-files", "-z", "--", ".")
    if commit is None or uncommitted is None or tracked is None:
        return "git cannot be asked, and the record has to say which commit the tree was at: run the freeze inside the repository, on a commit"
    if uncommitted:
        return "the package has changes that are not committed, so the record could not say which tree was frozen: commit first, and freeze the tree that was committed"
    in_the_commit = set(tracked.split("\0"))
    left_out = [_name(path) for _group, members in groups for path in members if _name(path) not in in_the_commit]
    if left_out:
        return "these are named for the freeze and are not in the commit, because git ignores them or has never been told of them, so the record could not say which tree was frozen: " + ", ".join(left_out)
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

    record = seal({
        "when": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "commit": _git("rev-parse", "HEAD"),
        "nothing_was_uncommitted": True,
        "python": platform.python_version(),
        "files": len(hashes),
        "what_is_frozen": groups,
        "sha256": dict(sorted(hashes.items())),
    })
    io.write_json(paths.FREEZE_RECORD, record)
    return {"files_frozen": len(hashes), "commit": record["commit"][:12]}


def seal(record: dict) -> dict:
    """The record with its own hash added: the hash of everything else in it, in sorted order, so that it does not depend on how the file was laid out."""
    body = {key: value for key, value in record.items() if key != "sha256_of_the_record"}
    return {**body, "sha256_of_the_record": io.sha256_bytes(json.dumps(body, sort_keys=True).encode("utf-8"))}


def verify() -> dict:
    """What has changed since the freeze: a file the record names that is different or gone, a file that is in a group now and that the record does not name, and the record itself when it does not match its own hash.

    A record that cannot be read, or names no files, is not a freeze record, and is reported alone, since there is then nothing to compare with.
    Writes nothing, so it can be run at any time and by anybody.
    """
    if not paths.FREEZE_RECORD.is_file():
        return {"frozen": False, "checked": 0, "changed": []}
    this = _name(paths.FREEZE_RECORD)
    try:
        record = io.read_freeze_record()
    except io.FrozenFileChanged:
        return {"frozen": True, "checked": 0, "changed": [this], "when": "", "commit": ""}
    recorded = record.get("sha256", {})
    if not recorded:
        return {"frozen": True, "checked": 0, "changed": [this], "when": record.get("when", ""), "commit": record.get("commit", "")}
    changed = {name for name, expected in recorded.items() if not (paths.PACKAGE / name).is_file() or io.sha256_file(paths.PACKAGE / name) != expected}
    changed |= {_name(path) for _group, members in what_is_frozen() for path in members} - set(recorded)
    if seal(record)["sha256_of_the_record"] != record.get("sha256_of_the_record"):
        changed.add(this)
    return {"frozen": True, "checked": len(recorded), "changed": sorted(changed), "when": record.get("when", ""), "commit": record.get("commit", "")}
