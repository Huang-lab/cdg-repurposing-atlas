"""The methods carried from version 7 write what version 7 wrote, byte for byte.

A port is only a port if nothing changed that was not meant to, and "the tests still pass" does not show that: a test written for version 7 can pass on a method that now says something different.
So the files the carried stages write are compared with the hashes version 7's freeze record gives for them, which are kept in `tests/fixtures/carried_from_v7.json`
by `scripts/vendor_v8_inputs.py`, so that this check needs nothing of version 7 beside it.

Version 8 has added methods since, so the files this package holds are no longer version 7's bytes and are not compared with them. What is compared is a run of the three stages given only the five methods
of version 7, which writes into a folder of its own: it has to be version 7's files, every one, byte for byte. That is as strong as the check was before the first method was added, and it stays true
however many are added, because a change to anything the carried methods share (the register, the catalogues, the readers) shows up in it. The files this package holds are checked separately, to be
what the stages write now, under either hash seed.

The stages are run in a fresh process under two hash seeds, without `-I`, because that is what exposes a set that is iterated in an order that depends on the seed.
Version 7's files were written with `-I`, so agreeing with them under both seeds shows that the order does not matter.

The one file that differs is `outputs/engines/coverage.json`, in one key: version 7 recorded the work folder of the machine that built it as an absolute path, and version 8 records it by name.
"""
from __future__ import annotations

import contextlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from rp8 import engines, io, paths

FIXTURE = json.loads((paths.TESTS / "fixtures" / "carried_from_v7.json").read_text(encoding="utf-8"))
THE_ONE_DIFFERENCE = FIXTURE["the_one_difference"]
STAGES_THAT_WRITE_THEM = ("universe", "engines", "nominate")
# Where those stages write inside the package. A rerun that goes wrong must not leave these changed, and a rerun that goes right must leave them as they were.
WHERE_THEY_WRITE = ("outputs/engines", "outputs/rank", "outputs/universe.json")


def files_under(base: Path, place: str) -> list[Path]:
    root = base / place
    if root.is_file():
        return [root]
    return sorted(p for p in root.rglob("*") if p.is_file()) if root.is_dir() else []


@contextlib.contextmanager
def kept_and_put_back(base: Path = paths.PACKAGE, places: tuple[str, ...] = WHERE_THEY_WRITE):
    """Rerunning a stage rewrites the files this package holds, so what was there is kept and put back, whatever the rerun did and whether or not it finished.

    Without this a rerun that wrote something different would leave the package different, the next test would be comparing against the changed files,
    and a person who ran the tests would find files modified that they never touched.
    """
    held = {path: path.read_bytes() for place in places for path in files_under(base, place)}
    try:
        yield
    finally:
        for place in places:
            for path in files_under(base, place):
                if path not in held:
                    path.unlink()
        for path, data in held.items():
            if not path.is_file() or path.read_bytes() != data:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(data)


@pytest.fixture
def put_back_what_was_there():
    with kept_and_put_back():
        yield


def whole_files_agree(base: Path = paths.PACKAGE) -> list[str]:
    """What stands between the files under `base` (a folder that holds `outputs`, as this package does) and what version 7 wrote, as sentences. The one file that differs is compared key by key."""
    out = []
    for name, wanted in sorted(FIXTURE["files"].items()):
        path = base / name
        if name == THE_ONE_DIFFERENCE["file"]:
            record = json.loads(path.read_text(encoding="utf-8"))
            named = record.pop(THE_ONE_DIFFERENCE["key"], "")
            if record != FIXTURE["coverage_record_without_the_key_that_named_a_folder"]:
                out.append(f"{name} differs from version 7 in more than the one key that named a folder")
            if not named or any(place in named for place in paths.machine_paths()) or named.startswith("/"):
                out.append(f"{name} must name the work folder by what it is, not by where it is: {named!r}")
        elif io.sha256_file(path) != wanted:
            out.append(f"{name} is not what version 7 wrote")
    return out


# The three stages given only the five methods of version 7, writing into the folder named, in a process of their own.
RUN_THE_CARRIED_METHODS_ALONE = (
    "import sys\n"
    "from pathlib import Path\n"
    "sys.path.insert(0, sys.argv[1])\n"
    "from rp8 import engines, nominate, universe\n"
    "into, methods = Path(sys.argv[2]), engines.CARRIED_FROM_VERSION_7\n"
    "assert methods == nominate.CARRIED_FROM_VERSION_7 and len(methods) == 5\n"
    "universe.run(methods, into)\n"
    "engines.run(methods, into)\n"
    "nominate.run(methods, into)\n"
)


def test_what_is_compared_is_the_five_methods_and_not_a_file_of_this_package():
    """The comparison is of a run that is given the five methods and a folder of its own, so it cannot be satisfied by the files this package holds, and it cannot change them."""
    assert [module.METHOD for module in engines.CARRIED_FROM_VERSION_7] == ["supply", "bypass", "donor", "borrowed", "transcription"]
    assert set(module.METHOD for module in engines.ADDED_IN_VERSION_8) == {"target", "suppressor", "proximity", "lookalike", "rescue", "matrix", "upstream"}
    assert not set(engines.CARRIED_FROM_VERSION_7) & set(engines.ADDED_IN_VERSION_8)
    assert engines.ALL == engines.CARRIED_FROM_VERSION_7 + engines.ADDED_IN_VERSION_8


def test_the_comparison_can_tell_a_difference_when_there_is_one():
    """The files this package holds include the added methods, so they are not version 7's bytes, and the comparison says so. A comparison that found nothing different from anything would show nothing."""
    assert whole_files_agree(paths.PACKAGE)


@pytest.mark.parametrize("seed", ["0", "1"])
def test_the_five_carried_methods_alone_write_what_version_7_wrote_under_either_hash_seed(seed, tmp_path):
    """The faithful-port checkpoint: from the inputs, in a fresh process, only the five methods of version 7, compared file by file and byte for byte with what version 7 wrote."""
    work = tmp_path / "work"                    # the one place besides its own folders where version 8 may write, so the run is given a work folder of its own as well
    base = work / "the_five_alone"
    done = subprocess.run(
        [sys.executable, "-c", RUN_THE_CARRIED_METHODS_ALONE, str(paths.PACKAGE), str(base / "outputs")],
        capture_output=True, text=True, cwd=paths.PACKAGE.parent, env={**os.environ, "PYTHONHASHSEED": seed, "CDG_V8_WORK": str(work)},
    )
    assert done.returncode == 0, done.stdout + done.stderr
    written = sorted(str(p.relative_to(base)) for p in (base / "outputs").rglob("*") if p.is_file() and p.relative_to(base / "outputs").parts[0] != "work")
    assert written == sorted(FIXTURE["files"]), "the carried stages write the seven files version 7 recorded, and no other"
    assert not whole_files_agree(base)


def test_the_difference_is_one_key_and_the_reason_is_written_down():
    assert THE_ONE_DIFFERENCE["file"] == "outputs/engines/coverage.json"
    assert THE_ONE_DIFFERENCE["key"] == "the_sweep_is_written_to"
    assert "by name" in THE_ONE_DIFFERENCE["why"]
    assert set(FIXTURE["files"]) == {
        "outputs/engines/candidates.csv.gz", "outputs/engines/coverage.json",
        "outputs/rank/leads.csv.gz", "outputs/rank/removed.csv.gz", "outputs/rank/rule_register.csv", "outputs/rank/summary.json",
        "outputs/universe.json",
    }


@pytest.mark.parametrize("seed", ["0", "1"])
def test_the_files_this_package_holds_are_what_the_stages_write_now_under_either_hash_seed(seed, put_back_what_was_there):
    """Run again from the inputs, in a fresh process, with every method and the way a person runs them: the files this package holds are what comes out, so none is stale and none depends on the seed."""
    before = {path: io.sha256_file(path) for place in WHERE_THEY_WRITE for path in files_under(paths.PACKAGE, place)}
    for stage in STAGES_THAT_WRITE_THEM:
        done = subprocess.run(
            [sys.executable, str(paths.PACKAGE / "run.py"), stage],
            capture_output=True, text=True, cwd=paths.PACKAGE.parent, env={**os.environ, "PYTHONHASHSEED": seed},
        )
        assert done.returncode == 0, done.stdout + done.stderr
    assert {path: io.sha256_file(path) for place in WHERE_THEY_WRITE for path in files_under(paths.PACKAGE, place)} == before, "rerunning the stages changed a file of this package"


def test_what_a_rerun_changed_is_put_back(tmp_path):
    """Shown on a folder of its own, so that a fault in the helper cannot damage the package: a file written over, a file taken away and a file left behind are all put right."""
    rank = tmp_path / "outputs" / "rank"
    rank.mkdir(parents=True)
    (rank / "summary.json").write_bytes(b'{"a": 1}')
    (rank / "rule_register.csv").write_bytes(b"x,y\n1,2\n")
    (tmp_path / "outputs" / "universe.json").write_bytes(b"[]")
    elsewhere = tmp_path / "inputs" / "kept.csv"
    elsewhere.parent.mkdir()
    elsewhere.write_bytes(b"not mine to touch")

    with pytest.raises(RuntimeError), kept_and_put_back(tmp_path, ("outputs/rank", "outputs/universe.json")):
        (rank / "summary.json").write_bytes(b"{}")
        (rank / "rule_register.csv").unlink()
        (rank / "left_by_a_rerun.csv").write_bytes(b"x")
        (tmp_path / "outputs" / "universe.json").write_bytes(b"[1]")
        elsewhere.write_bytes(b"changed outside the places")
        raise RuntimeError("a rerun that did not finish")

    assert (rank / "summary.json").read_bytes() == b'{"a": 1}'
    assert (rank / "rule_register.csv").read_bytes() == b"x,y\n1,2\n"
    assert (tmp_path / "outputs" / "universe.json").read_bytes() == b"[]"
    assert not (rank / "left_by_a_rerun.csv").exists()
    assert elsewhere.read_bytes() == b"changed outside the places", "only the places it was told about are put back"
