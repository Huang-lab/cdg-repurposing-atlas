"""The methods carried from version 7 write what version 7 wrote, byte for byte.

A port is only a port if nothing changed that was not meant to, and "the tests still pass" does not show that: a test written for version 7 can pass on a method that now says something different.
So the files the carried stages write are compared with the hashes version 7's freeze record gives for them, which are kept in `tests/fixtures/carried_from_v7.json`
by `scripts/vendor_v8_inputs.py`, so that this check needs nothing of version 7 beside it.

The stages are run in a fresh process under two hash seeds, without `-I`, because that is what exposes a set that is iterated in an order that depends on the seed.
Version 7's files were written with `-I`, so agreeing with them under both seeds shows that the order does not matter.

The one file that differs is `outputs/engines/coverage.json`, in one key: version 7 recorded the work folder of the machine that built it as an absolute path, and version 8 records it by name.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

from rp8 import io, paths

FIXTURE = json.loads((paths.TESTS / "fixtures" / "carried_from_v7.json").read_text(encoding="utf-8"))
THE_ONE_DIFFERENCE = FIXTURE["the_one_difference"]
STAGES_THAT_WRITE_THEM = ("universe", "engines", "nominate")


def whole_files_agree() -> list[str]:
    """What stands between the files this package holds and what version 7 wrote, as sentences. The one file that differs is compared key by key."""
    out = []
    for name, wanted in sorted(FIXTURE["files"].items()):
        path = paths.PACKAGE / name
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


def test_the_files_held_here_are_what_version_7_wrote():
    assert not whole_files_agree()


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
def test_the_carried_stages_write_what_version_7_wrote_again_under_either_hash_seed(seed):
    """Run again from the inputs, in a fresh process, and compared with what version 7 wrote. This is the faithful-port checkpoint."""
    for stage in STAGES_THAT_WRITE_THEM:
        done = subprocess.run(
            [sys.executable, str(paths.PACKAGE / "run.py"), stage],
            capture_output=True, text=True, cwd=paths.PACKAGE.parent, env={**os.environ, "PYTHONHASHSEED": seed},
        )
        assert done.returncode == 0, done.stdout + done.stderr
    assert not whole_files_agree()
