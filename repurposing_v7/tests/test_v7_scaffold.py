"""Version 7 stands on its own, writes only where it may, and keeps away from the answer keys that have been opened.

Run from the repository root: repurposing_v7/.venv/bin/python -I -m pytest -q repurposing_v7/tests

These are the tests that have to hold before any method is written, because each of them is a claim the rest of the package relies on:
that the package can be read and run without the archived packages, that a run cannot quietly rewrite what it was given, and that nothing but the scorer can see the blocks that have been opened.
"""
from __future__ import annotations

import ast
import json
from pathlib import Path

import pytest

from rp7 import io, paths, stages

PACKAGE = paths.PACKAGE
OLDER_PACKAGES = ("repurposing_v3", "repurposing_v4", "repurposing_v5", "repurposing_v6")
OUTSIDE = OLDER_PACKAGES + ("standalone_reports", "site_v6/", "site/")


def python_files() -> list[Path]:
    return sorted(p for p in PACKAGE.rglob("*.py") if ".venv" not in p.parts and "__pycache__" not in p.parts)


def test_no_code_of_version_7_names_a_folder_outside_the_package():
    """A package that names another package cannot be read, run or checked on its own, whatever its documents claim."""
    for path in python_files():
        if path.name == "test_v7_scaffold.py":
            continue
        text = path.read_text(encoding="utf-8")
        for name in OUTSIDE:
            assert name not in text, f"{path.relative_to(PACKAGE)} names {name}, which is outside the package"


def test_only_the_paths_module_works_out_where_the_package_is():
    """One module owns every path. Anywhere else, climbing out of a file's folder is how a package quietly grows a second idea of where things are."""
    for path in python_files():
        if path.relative_to(PACKAGE).as_posix() in ("rp7/paths.py", "run.py", "tests/conftest.py", "tests/test_v7_scaffold.py"):
            continue
        text = path.read_text(encoding="utf-8")
        assert "__file__" not in text, f"{path.relative_to(PACKAGE)} builds a path from __file__; ask rp7.paths instead"
        assert "parents[" not in text, f"{path.relative_to(PACKAGE)} climbs out of its own folder; ask rp7.paths instead"


def test_only_the_scorer_may_name_a_block_that_has_been_opened():
    """Blocks C and D were opened in earlier versions. An engine or a page that could read one could fit to it without anyone noticing."""
    allowed = set(paths.MAY_READ_USED_BLOCKS)
    assert allowed == {"paths.py", "score.py"}
    for path in python_files():
        if path.name in allowed or path.name.startswith("test_v7_"):
            continue
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                for forbidden in ("used_blocks", "block_c", "block_d"):
                    assert forbidden not in node.value.lower(), f"{path.relative_to(PACKAGE)} names {node.value!r}"


def test_the_guard_refuses_a_block_that_has_been_opened():
    for name in ("block_c.csv", "block_d.csv", "block_c_hashes.txt"):
        with pytest.raises(paths.NotForYou):
            paths.assert_not_used_block(paths.USED_BLOCKS / name)
    paths.assert_not_used_block(paths.TRUTH / "development.csv")


def test_the_package_writes_only_where_it_may():
    for allowed in (paths.OUTPUTS / "x.csv", paths.PUBLIC / "x.html", paths.work_dir() / "x.json", PACKAGE / "METHODS.md"):
        assert paths.check_writable(allowed) == allowed.resolve()
    refused = (
        paths.INPUTS / "library" / "drug_library.csv",   # what was copied in is read-only
        paths.INPUTS / "anything.csv",
        paths.CODE / "io.py",                            # a run never rewrites the code that is running
        PACKAGE.parent / "README.md",                    # nothing above the package
        PACKAGE / "release.json",
    )
    for path in refused:
        with pytest.raises(paths.NotForYou):
            paths.check_writable(path)


def test_a_file_kept_in_the_package_stays_under_the_size_limit():
    big = "x" * (io.MAX_COMMITTED_BYTES + 1)
    with pytest.raises(ValueError, match="stays under"):
        io.write_text(paths.OUTPUTS / "too_big.txt", big)
    assert not (paths.OUTPUTS / "too_big.txt").exists()


def test_a_table_too_large_to_keep_is_written_in_shards_that_each_fit():
    """How many rows fit in 4.8 MB depends on what is in them, so the shard size is measured rather than fixed: a shard that is itself too large would be no use at all."""
    import random

    import pandas as pd

    random.seed(0)
    words = ["alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta"]
    rows = [{"gene": f"G{i:07d}", "because": " ".join(random.choice(words) for _ in range(40)), "n": i} for i in range(400_000)]
    target = paths.OUTPUTS / "shard_test.csv.gz"
    written = Path(io.write_table(target, pd.DataFrame(rows), sort_by=["gene"]))
    try:
        assert written.name.endswith(io.SHARD_INDEX_SUFFIX), "a table this large needs shards"
        index = json.loads(written.read_text(encoding="utf-8"))
        assert len(index["shards"]) > 1
        for shard in index["shards"]:
            assert (paths.OUTPUTS / shard["name"]).stat().st_size <= io.MAX_COMMITTED_BYTES, shard["name"]
        back = io.read_table(target)
        assert len(back) == len(rows) and list(back["gene"][:2]) == ["G0000000", "G0000001"], "the table comes back whole and in order"
    finally:
        for shard in json.loads(written.read_text(encoding="utf-8"))["shards"]:
            (paths.OUTPUTS / shard["name"]).unlink(missing_ok=True)
        written.unlink(missing_ok=True)


def test_the_stages_are_in_an_order_that_can_be_run():
    seen: set[str] = set()
    for stage in stages.STAGES:
        for need in stage.needs:
            assert need in seen, f"{stage.name} needs {need}, which comes later"
        seen.add(stage.name)
    assert stages.RUN_BY_NAME_ONLY == ("freeze", "score"), "freezing and scoring are run by a person, by name, and never as part of a sweep"


def test_the_release_is_described_in_one_place():
    release = json.loads(paths.RELEASE.read_text(encoding="utf-8"))
    for field in ("version", "name", "date", "source_date_epoch", "status", "terms"):
        assert release[field], field
    assert "non-commercial research use only" in release["terms"].lower()
    assert "never a clinical recommendation" in release["terms"]


def test_verify_checks_inputs_and_freeze_without_writing_anything(tmp_path):
    """`run.py verify` promises to run every check that writes nothing, on any machine and with any work folder."""
    import os
    import subprocess
    import sys

    work = tmp_path / "fresh_v7_work"
    env = {**os.environ, "CDG_V7_WORK": str(work)}
    result = subprocess.run([sys.executable, "-I", str(PACKAGE / "run.py"), "verify"], cwd=PACKAGE, env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "verify: nothing has changed" in result.stdout
    assert not work.exists(), "verify must not create or write into the work folder"


def test_verify_reports_an_input_or_frozen_mismatch(monkeypatch, capsys):
    import importlib.util

    spec = importlib.util.spec_from_file_location("v7_run", PACKAGE / "run.py")
    assert spec and spec.loader
    v7_run = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(v7_run)

    from rp7 import inputs as v7_inputs
    from rp7.benchmark import freeze as v7_freeze

    monkeypatch.setattr(v7_inputs, "differences", lambda: ["missing: inputs/example.csv"])
    monkeypatch.setattr(v7_freeze, "verify", lambda: {"frozen": True, "checked": 33, "changed": ["PROTOCOL.md"], "when": "", "commit": ""})
    rc = v7_run.main(["verify"])
    out = capsys.readouterr().out
    assert rc == 1
    assert "missing: inputs/example.csv" in out
    assert "changed since the freeze: PROTOCOL.md" in out
    assert "verify: 2 problem(s)" in out
