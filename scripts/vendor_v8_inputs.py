#!/usr/bin/env python3
"""Copy into `repurposing_v8/inputs/` every file version 8 reads, and record where each one came from.

Version 8 is self-contained: it reads nothing outside its own folder.
This script is the bridge that makes that true, and it is the only code in the repository that touches both version 7 and version 8, which is why it lives here and not in the package.
Run it once when the package is created, and again only when a file of version 7 that it copies is corrected.

The files are copied from `repurposing_v7/inputs/`, the release before this one, and not again from the older archives, so that version 8 reads exactly what version 7 read.
Each entry of the manifest records two origins: the file of version 7 that the copy is, and the origin that version 7 recorded for that file, so the chain back to the resource is whole.
Where version 7 derived a table, the manifest says so and carries the derivation, because the table is copied and not made again.

The script also records what the carried methods produced in version 7, in `repurposing_v8/tests/fixtures/carried_from_v7.json`, so that a test can show that the port changed nothing
without needing version 7 beside it. Those hashes are read from the freeze record of version 7 and checked against the files it names.
It records, in `repurposing_v8/tests/fixtures/rates_recounted_in_v7.json`, the counts of version 7's recount of its published rates, so that a test can show that the arithmetic of version 8 counts the same leads.

usage, from the repository root:
    python3 -I scripts/vendor_v8_inputs.py            copy every file; write inputs/INPUTS_MANIFEST.json and tests/fixtures/carried_from_v7.json
    python3 -I scripts/vendor_v8_inputs.py --check    write nothing; exit 1 when a copy, the manifest or the record of what the carried methods wrote differs from what this script would write

`--check` rebuilds the whole manifest from the commit the manifest records and compares it with the file byte for byte, so a changed role, upstream, origin or size is found and not only a changed hash.
It does not ask git which commit last touched version 7's inputs, because a shallow clone cannot answer that: the commit is read from the manifest, and git is asked only whether the commit is in this clone.

Inputs that version 8 fetches itself are not copied from anywhere, and each one is recorded in the manifest with its address, its release, the day it was taken and its hash (kind "fetched").
`scripts/fetch_v8_inputs.py` fetches them and writes the records this script adds; `--check` finds a fetched file that is not the one recorded.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
V7 = REPO / "repurposing_v7"
V8 = REPO / "repurposing_v8"
FROM = V7 / "inputs"
INPUTS = V8 / "inputs"
MANIFEST = INPUTS / "INPUTS_MANIFEST.json"
V7_MANIFEST = FROM / "INPUTS_MANIFEST.json"
V7_FREEZE = V7 / "outputs" / "benchmark" / "PROTOCOL_FROZEN.json"
FIXTURE = V8 / "tests" / "fixtures" / "carried_from_v7.json"
RATE_AUDIT = V7 / "outputs" / "benchmark" / "rate_audit.json"
RATES_FIXTURE = V8 / "tests" / "fixtures" / "rates_recounted_in_v7.json"

# What the carried methods wrote in version 7 and the port must write again. `coverage.json` is the one record the port changes, and only in the one key that named a folder of the machine.
CARRIED_OUTPUTS = (
    "outputs/engines/candidates.csv.gz",
    "outputs/engines/coverage.json",
    "outputs/rank/leads.csv.gz",
    "outputs/rank/removed.csv.gz",
    "outputs/rank/rule_register.csv",
    "outputs/rank/summary.json",
)
# Written by the stage that settles which genes are scored. The freeze record of version 7 does not name it, so its hash is read from the file.
CARRIED_NOT_FROZEN = ("outputs/universe.json",)
COVERAGE = "outputs/engines/coverage.json"
COVERAGE_KEY_THAT_NAMED_A_FOLDER = "the_sweep_is_written_to"
COVERAGE_WHY = (
    "Version 7 recorded the work folder of the machine that built it, as an absolute path, in this one key, and the freeze then named the file, so it could not be corrected there. "
    "Version 8 records the work folder by name. Every other key is the same."
)

# Entries that version 8 fetches itself, with their address, release, day and hash, as `scripts/fetch_v8_inputs.py` recorded them. A fetched file is not copied from anywhere: it is in `inputs/` already.
FETCHED_RECORDS = REPO / "scripts" / "v8_fetched_inputs.json"
FETCHED: list[dict] = json.loads(FETCHED_RECORDS.read_text(encoding="utf-8")) if FETCHED_RECORDS.is_file() else []


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], capture_output=True, text=True, cwd=REPO)


def commit_of_version_7_inputs() -> str:
    """The commit that last changed the files being copied, so a copy can be checked against git history and not only against the working tree.

    It is the last commit that touched `repurposing_v7/inputs/` and not the one the repository is at, so it does not move when an unrelated file is committed.
    A manifest that names no commit, or one that names a commit the files were not taken from, would pass every later check and say nothing, so this refuses to guess:
    it stops when git cannot answer, and when the files being copied are not the files of that commit.
    """
    try:
        done = git("log", "-1", "--format=%H", "--", "repurposing_v7/inputs")
    except FileNotFoundError:
        raise SystemExit("git is not installed, so the commit the inputs are copied from cannot be recorded; run this where git is") from None
    commit = done.stdout.strip()
    if done.returncode != 0 or not commit:
        raise SystemExit(f"git does not say which commit last changed repurposing_v7/inputs ({done.stderr.strip() or 'no such commit'}); run this from a full clone of the repository")
    changed = git("status", "--porcelain", "--", "repurposing_v7/inputs").stdout.strip()
    if changed:
        raise SystemExit(f"repurposing_v7/inputs has changes that are not committed, so no commit describes what would be copied; commit them first:\n{changed}")
    return commit


def recorded_commit() -> str:
    """The commit the manifest on disk says the copies were taken from, or nothing when there is no manifest."""
    return json.loads(MANIFEST.read_text(encoding="utf-8")).get("taken_from_commit", "") if MANIFEST.is_file() else ""


def commit_is_here(commit: str) -> bool | None:
    """True when this clone holds the commit, false when it holds the whole history and the commit is not in it, and nothing when git cannot say.

    Not being able to say is not a fault: a source archive has no history, and a shallow clone, which is what the continuous check makes, has only the end of it.
    """
    try:
        if git("rev-parse", "--is-shallow-repository").stdout.strip() != "false":
            return None
        return git("cat-file", "-e", f"{commit}^{{commit}}").returncode == 0
    except FileNotFoundError:
        return None


def file_at_commit(commit: str, path: str) -> bytes | None:
    done = subprocess.run(["git", "show", f"{commit}:{path}"], capture_output=True, cwd=REPO)
    return done.stdout if done.returncode == 0 else None


def version_7_manifest() -> dict:
    return json.loads(V7_MANIFEST.read_text(encoding="utf-8"))


def entries(commit: str) -> list[dict]:
    """One entry per file of version 7's inputs, in path order, each saying what it is, where it came from and what version 7 recorded about it."""
    out = []
    for earlier in version_7_manifest()["files"]:
        source = FROM / earlier["path"]
        if not source.is_file():
            raise SystemExit(f"missing file of version 7: repurposing_v7/inputs/{earlier['path']}")
        digest = sha256_file(source)
        if digest != earlier["sha256"]:
            raise SystemExit(f"repurposing_v7/inputs/{earlier['path']} is not the file version 7's manifest records; version 8 must not be built on a corrupted copy")
        entry = {
            "path": earlier["path"],
            "kind": "copied",
            "bytes": source.stat().st_size,
            "sha256": digest,
            "role": earlier["role"],
            "origin": {"path": source.relative_to(REPO).as_posix(), "sha256": digest, "commit": commit},
            "earlier_origin": {**earlier["origin"], "recorded_by": "version 7", "kind_in_version_7": earlier["kind"]},
            "upstream": earlier["upstream"],
        }
        if earlier["kind"] == "derived":
            entry["earlier_origin"]["derivation"] = earlier["derivation"]
        out.append(entry)
    out.extend(FETCHED)
    return sorted(out, key=lambda e: e["path"])


def carried_outputs() -> dict:
    """What the carried stages produced in version 7: read from its freeze record and checked against the files that record names, and for the one file it does not name, from the file."""
    recorded = json.loads(V7_FREEZE.read_text(encoding="utf-8"))["sha256"]
    files = {}
    for name in CARRIED_OUTPUTS:
        actual = sha256_file(V7 / name)
        if recorded.get(name) != actual:
            raise SystemExit(f"{name} is not the file the freeze record of version 7 names")
        files[name] = actual
    for name in CARRIED_NOT_FROZEN:
        files[name] = sha256_file(V7 / name)
    coverage = json.loads((V7 / COVERAGE).read_text(encoding="utf-8"))
    coverage.pop(COVERAGE_KEY_THAT_NAMED_A_FOLDER)
    return {
        "what_this_is": (
            "What the five methods carried from version 7 wrote there, as the freeze record of version 7 hashes it. A port that changes nothing writes the same bytes again, "
            "which tests/test_v8_faithful_port.py checks."
        ),
        "files": files,
        "coverage_record_without_the_key_that_named_a_folder": coverage,
        "the_one_difference": {"file": COVERAGE, "key": COVERAGE_KEY_THAT_NAMED_A_FOLDER, "why": COVERAGE_WHY},
    }


def recounted_rates() -> dict:
    """How many leads of each kind version 7 showed, how many were known treatments and how many a random pick would have got, counting every lead, as its recount of the published rates found them.

    A test of version 8 runs the five carried methods again on the same lists with the new arithmetic and must find the same numbers, which shows that the new arithmetic counts what the old recount counted.
    """
    recount = json.loads(RATE_AUDIT.read_text(encoding="utf-8"))
    return {
        "what_this_is": (
            "The recount that version 7 made of its published rates, with every lead counted and none dropped: for each kind of lead, the leads shown for the test genes, "
            "the known treatments among them, the disease groups they came from, and the known treatments a random pick of the same leads would have got. "
            "A port that counts the same leads with the same arithmetic finds the same numbers, which tests/test_v8_benchmark.py checks."
        ),
        "taken_from": {"path": RATE_AUDIT.relative_to(REPO).as_posix(), "sha256": sha256_file(RATE_AUDIT)},
        "kinds": {
            name: {key: found[key] for key in ("leads", "known_treatments", "disease_groups", "expected_by_chance")}
            for name, found in sorted(recount["kinds"].items())
        },
    }


def render(obj: dict) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n"


MANIFEST_NOTE = (
    "Every file version 8 reads. A copied file is byte for byte the file named by its origin, which is a file of version 7's inputs; its earlier origin is what version 7 recorded for it. "
    "A fetched file records its address, its release, the day it was taken and its hash. Version 8 reads nothing outside its own folder, "
    "so this manifest is where a reader finds out what each input is and where it came from."
)


def manifest_text(commit: str, listed: list[dict]) -> str:
    """The manifest as it is written, and as `--check` expects to find it."""
    return render({"note": MANIFEST_NOTE, "taken_from_commit": commit, "files": listed})


def check() -> int:
    """Write nothing. Every copy is the file it came from, the manifest is what this script would write, and so is the record of what the carried methods wrote."""
    problems: list[str] = []
    commit = recorded_commit()
    if not MANIFEST.is_file():
        problems.append("inputs/INPUTS_MANIFEST.json is missing")
    elif not (len(commit) == 40 and all(c in "0123456789abcdef" for c in commit)):
        problems.append("inputs/INPUTS_MANIFEST.json names no commit the copies were taken from")
    else:
        listed = entries(commit)
        for entry in listed:
            copy = INPUTS / entry["path"]
            if entry["kind"] == "fetched":
                if not copy.is_file():
                    problems.append(f"missing fetched file: inputs/{entry['path']}")
                elif sha256_file(copy) != entry["sha256"] or copy.stat().st_size != entry["bytes"]:
                    problems.append(f"not the file that was fetched: inputs/{entry['path']}")
                continue
            if entry["kind"] != "copied":
                continue
            if not copy.is_file():
                problems.append(f"missing copy: inputs/{entry['path']}")
            elif sha256_file(copy) != entry["sha256"]:
                problems.append(f"differs from the file it came from: inputs/{entry['path']}")
        if MANIFEST.read_text(encoding="utf-8") != manifest_text(commit, listed):
            problems.append("inputs/INPUTS_MANIFEST.json is not what this script writes from the files it copies (a path, a size, a hash, a role, an origin or the note differs)")
        here = commit_is_here(commit)
        if here is False:
            problems.append(f"the commit the manifest says the copies were taken from, {commit}, is not in this repository")
        elif here:
            # The commit is only a claim until the files at that commit are the files that were copied.
            for entry in listed:
                if entry["kind"] == "copied":
                    held = file_at_commit(commit, entry["origin"]["path"])
                    if held is None or hashlib.sha256(held).hexdigest() != entry["sha256"]:
                        problems.append(f"{entry['origin']['path']} at commit {commit[:7]} is not the file that was copied")
    if not FIXTURE.is_file() or FIXTURE.read_text(encoding="utf-8") != render(carried_outputs()):
        problems.append("tests/fixtures/carried_from_v7.json is not what version 7's freeze record gives")
    if not RATES_FIXTURE.is_file() or RATES_FIXTURE.read_text(encoding="utf-8") != render(recounted_rates()):
        problems.append("tests/fixtures/rates_recounted_in_v7.json is not what version 7's recount of its rates gives")
    for line in problems:
        print(line)
    print("every copied input is the file it came from" if not problems else "run: python3 -I scripts/vendor_v8_inputs.py")
    return 1 if problems else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="write nothing; report what differs and exit 1")
    args = ap.parse_args(argv)
    if args.check:
        return check()

    commit = commit_of_version_7_inputs()
    listed = entries(commit)
    for entry in listed:
        if entry["kind"] != "copied":
            continue
        copy = INPUTS / entry["path"]
        copy.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(REPO / entry["origin"]["path"], copy)
    total = sum(e["bytes"] for e in listed)
    MANIFEST.write_text(manifest_text(commit, listed), encoding="utf-8")
    FIXTURE.parent.mkdir(parents=True, exist_ok=True)
    FIXTURE.write_text(render(carried_outputs()), encoding="utf-8")
    RATES_FIXTURE.write_text(render(recounted_rates()), encoding="utf-8")
    print(f"{len(listed)} inputs in repurposing_v8/inputs/ ({total:,} bytes), largest {max(e['bytes'] for e in listed):,}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
