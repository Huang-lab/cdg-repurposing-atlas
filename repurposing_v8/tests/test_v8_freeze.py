"""The freeze: what it refuses, what it writes, and what it can tell afterwards.

A freeze is taken once, by a person, on a tree that is committed, and none of that can be tried on the package itself.
So these tests build a small package of their own inside a git repository of their own, point `paths` at it, and take a freeze there.
"""
from __future__ import annotations

import hashlib
import json
import platform
import re
import subprocess

import pytest

from rp8 import io, paths
from rp8.benchmark import freeze

GIT = ("git", "-c", "user.name=test", "-c", "user.email=test@example.invalid", "-c", "commit.gpgsign=false")

THE_FROZEN_FILES = {
    "PROTOCOL.md": "the protocol\n",
    "release.json": "{}\n",
    "requirements.in": "pandas\n",
    "requirements.lock.txt": "pandas==1\n",
    "inputs/INPUTS_MANIFEST.json": "{}\n",
    "rp8/__init__.py": "",
    "rp8/benchmark/score.py": "SCORE = 1\n",
    "rp8/engines/supply.py": "SUPPLY = 1\n",
    "outputs/engines/candidates.csv.gz": "candidates",
    "outputs/engines/coverage.json": "{}\n",
    "outputs/rank/leads.csv.gz": "leads",
    "outputs/rank/summary.json": "{}\n",
    "outputs/benchmark/kinds_order.json": "{}\n",
    "outputs/benchmark/development.json": "{}\n",
    "outputs/benchmark/development_leads.csv.gz": "development leads",
    "outputs/benchmark/development_answers.csv.gz": "development answers",
}
NOT_FROZEN = {
    "README.md": "the readme\n",
    "MANIFEST.sha256": "\n",
    "tests/test_nothing.py": "def test_nothing():\n    pass\n",
    "public/index.html": "<html></html>\n",
    "outputs/benchmark/built_after_the_freeze.csv": "gene\n",
    "outputs/benchmark/SCORED_MARKER.json": "{}\n",
}


def git(folder, *arguments) -> str:
    return subprocess.run([*GIT, *arguments], cwd=folder, check=True, capture_output=True, text=True).stdout.strip()


def not_a_test(monkeypatch):
    """The freeze and the scorer refuse under pytest, and pytest sets the variable again when the test itself starts, so this is said inside the test and not in a fixture."""
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)


@pytest.fixture
def package(tmp_path, monkeypatch):
    """A package of its own, committed in a repository of its own that is one folder up, with `paths` pointed at it. A file of that repository outside the package is committed too."""
    root = tmp_path / "package"
    for name, text in {**THE_FROZEN_FILES, **NOT_FROZEN}.items():
        target = root / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text, encoding="utf-8")
    (tmp_path / "notes.txt").write_text("outside the package\n", encoding="utf-8")
    git(tmp_path, "init", "-q")
    git(tmp_path, "add", "-A")
    git(tmp_path, "commit", "-q", "-m", "the package")
    for name, value in {
        "PACKAGE": root, "RELEASE": root / "release.json", "CODE": root / "rp8", "INPUTS": root / "inputs", "INPUTS_MANIFEST": root / "inputs" / "INPUTS_MANIFEST.json",
        "OUTPUTS": root / "outputs", "ENGINE_OUTPUTS": root / "outputs" / "engines", "RANK_OUTPUTS": root / "outputs" / "rank", "BENCHMARK_OUTPUTS": root / "outputs" / "benchmark",
        "KINDS_ORDER": root / "outputs" / "benchmark" / "kinds_order.json", "FREEZE_RECORD": root / "outputs" / "benchmark" / "PROTOCOL_FROZEN.json",
    }.items():
        monkeypatch.setattr(paths, name, value)
    return root


def record_of(package) -> dict:
    return json.loads((package / "outputs" / "benchmark" / "PROTOCOL_FROZEN.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it refuses
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_freeze_is_refused_from_a_test_and_nothing_is_written(package):
    assert "by a person, not by a test" in freeze.refusal_reason()
    with pytest.raises(PermissionError, match="by a person, not by a test"):
        freeze.run()
    assert not paths.FREEZE_RECORD.exists()


def test_a_freeze_that_is_allowed_is_one_where_nothing_stands_in_the_way(package, monkeypatch):
    not_a_test(monkeypatch)
    assert freeze.refusal_reason() == ""


def test_a_freeze_is_refused_until_everything_it_names_exists(package, monkeypatch):
    not_a_test(monkeypatch)
    (package / "PROTOCOL.md").unlink()
    (package / "outputs" / "benchmark" / "development.json").unlink()
    reason = freeze.refusal_reason()
    assert "have to exist before anything can be frozen" in reason and "PROTOCOL.md" in reason and "outputs/benchmark/development.json" in reason
    assert "rp8/" not in reason, "only what is missing is named"


def test_a_group_with_nothing_in_it_is_refused_and_named_and_not_frozen_as_if_it_were_complete(package, monkeypatch):
    not_a_test(monkeypatch)
    for leftover in (package / "outputs" / "rank").iterdir():
        leftover.unlink()
    reason = freeze.refusal_reason()
    assert "nothing was found to freeze for" in reason and "what is nominated" in reason
    (package / "outputs" / "rank").rmdir()
    (package / "outputs" / "engines" / "coverage.json").unlink()
    (package / "outputs" / "engines" / "candidates.csv.gz").unlink()
    reason = freeze.refusal_reason()
    assert "what the methods proposed" in reason and "what is nominated" in reason


@pytest.mark.parametrize("change", ["edit a tracked file", "add a file that git has not seen", "stage a change without committing it"])
def test_a_freeze_is_refused_while_the_package_has_changes_that_are_not_committed(package, monkeypatch, change):
    not_a_test(monkeypatch)
    if change == "edit a tracked file":
        (package / "rp8" / "engines" / "supply.py").write_text("SUPPLY = 2\n", encoding="utf-8")
    elif change == "add a file that git has not seen":
        (package / "rp8" / "engines" / "draft.py").write_text("DRAFT = 1\n", encoding="utf-8")
    else:
        (package / "README.md").write_text("changed\n", encoding="utf-8")
        git(package, "add", "README.md")
    assert "changes that are not committed" in freeze.refusal_reason()
    with pytest.raises(PermissionError, match="not committed"):
        freeze.run()
    assert not paths.FREEZE_RECORD.exists()


def test_a_change_outside_the_package_does_not_stop_a_freeze_of_the_package(package, monkeypatch):
    not_a_test(monkeypatch)
    (package.parent / "notes.txt").write_text("edited since\n", encoding="utf-8")
    (package.parent / "another.txt").write_text("new\n", encoding="utf-8")
    assert freeze.refusal_reason() == ""


@pytest.mark.parametrize("failure", [FileNotFoundError("git"), subprocess.CalledProcessError(128, "git")])
def test_a_freeze_is_refused_where_git_cannot_be_asked_and_never_records_that_nothing_was_uncommitted(package, monkeypatch, failure):
    """Version 7 recorded nothing-uncommitted as true even where it could not ask, which is not an answer."""
    not_a_test(monkeypatch)

    def cannot(*args, **kwargs):
        raise failure

    monkeypatch.setattr(freeze.subprocess, "run", cannot)
    assert "git cannot be asked" in freeze.refusal_reason()
    with pytest.raises(PermissionError, match="git cannot be asked"):
        freeze.run()
    assert not paths.FREEZE_RECORD.exists()


def test_a_freeze_is_refused_when_git_cannot_say_which_commit_even_if_it_says_that_nothing_is_uncommitted(package, monkeypatch):
    not_a_test(monkeypatch)
    monkeypatch.setattr(freeze, "_git", lambda *arguments: None if arguments[0] == "rev-parse" else "")
    assert "git cannot be asked" in freeze.refusal_reason()


def test_a_freeze_is_refused_when_git_cannot_say_whether_anything_is_uncommitted_even_if_it_says_which_commit(package, monkeypatch):
    not_a_test(monkeypatch)
    monkeypatch.setattr(freeze, "_git", lambda *arguments: "0" * 40 if arguments[0] == "rev-parse" else None)
    assert "git cannot be asked" in freeze.refusal_reason()


def test_what_is_frozen_is_found_when_asked_so_a_module_written_since_the_import_is_not_missed(package):
    def named():
        return {path.relative_to(package).as_posix() for _group, members in freeze.what_is_frozen() for path in members}

    before = named()
    (package / "rp8" / "engines" / "new_method.py").write_text("NEW = 1\n", encoding="utf-8")
    assert named() - before == {"rp8/engines/new_method.py"}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it writes
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_record_names_when_which_commit_which_python_and_the_hash_of_every_file(package, monkeypatch):
    not_a_test(monkeypatch)
    done = freeze.run()
    record = record_of(package)
    head = git(package.parent, "rev-parse", "HEAD")
    assert record["commit"] == head and done == {"files_frozen": len(THE_FROZEN_FILES), "commit": head[:12]}
    assert record["nothing_was_uncommitted"] is True and record["python"] == platform.python_version()
    assert re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ", record["when"])
    assert record["files"] == len(record["sha256"]) == len(THE_FROZEN_FILES)
    for name, text in THE_FROZEN_FILES.items():
        assert record["sha256"][name] == hashlib.sha256(text.encode("utf-8")).hexdigest(), name


def test_what_is_in_the_record_is_what_a_score_depends_on_and_nothing_that_comes_after_it(package, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    record = record_of(package)
    assert set(record["sha256"]) == set(THE_FROZEN_FILES)
    assert not set(record["sha256"]) & set(NOT_FROZEN), "the documents, the pages, the tests, the answer list built afterwards and the marker of the score are not named"
    assert record["what_is_frozen"]["the code"] == ["rp8/__init__.py", "rp8/benchmark/score.py", "rp8/engines/supply.py"]
    assert sorted(name for names in record["what_is_frozen"].values() for name in names) == sorted(THE_FROZEN_FILES)
    assert set(record["what_is_frozen"]) == {group for group, _members in freeze.what_is_frozen()}


def test_the_record_carries_its_own_hash_and_names_no_place_on_the_machine(package, tmp_path, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    text = (package / "outputs" / "benchmark" / "PROTOCOL_FROZEN.json").read_text(encoding="utf-8")
    record = json.loads(text)
    body = {key: value for key, value in record.items() if key != "sha256_of_the_record"}
    assert record["sha256_of_the_record"] == hashlib.sha256(json.dumps(body, sort_keys=True).encode("utf-8")).hexdigest()
    assert str(tmp_path) not in text, "no place on the machine that took the freeze"
    assert all(not name.startswith("/") and ".." not in name for name in record["sha256"]), "every name is relative to the package"


def test_a_second_freeze_is_refused_and_leaves_the_first_as_it_was(package, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    before = (package / "outputs" / "benchmark" / "PROTOCOL_FROZEN.json").read_bytes()
    assert "already been frozen" in freeze.refusal_reason()
    with pytest.raises(PermissionError, match="already been frozen"):
        freeze.run()
    assert (package / "outputs" / "benchmark" / "PROTOCOL_FROZEN.json").read_bytes() == before


def test_after_the_freeze_a_file_the_record_names_cannot_be_written_with_different_bytes_but_can_be_written_again_as_it_was(package, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    target = package / "outputs" / "rank" / "summary.json"
    io.write_text(target, "{}\n")
    with pytest.raises(io.FrozenFileChanged, match="outputs/rank/summary.json"):
        io.write_text(target, '{"changed": true}\n')
    assert target.read_text(encoding="utf-8") == "{}\n"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it can tell afterwards
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_before_the_freeze_there_is_nothing_to_check(package):
    assert freeze.verify() == {"frozen": False, "checked": 0, "changed": []}


def test_after_the_freeze_nothing_has_changed_until_something_does(package, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    found = freeze.verify()
    assert found["frozen"] is True and found["checked"] == len(THE_FROZEN_FILES) and found["changed"] == []
    assert found["commit"] == git(package.parent, "rev-parse", "HEAD") and re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ", found["when"])
    (package / "rp8" / "benchmark" / "score.py").write_text("SCORE = 2\n", encoding="utf-8")
    (package / "outputs" / "rank" / "leads.csv.gz").write_text("leads, changed", encoding="utf-8")
    (package / "PROTOCOL.md").write_text("the protocol, amended\n", encoding="utf-8")
    assert freeze.verify()["changed"] == ["PROTOCOL.md", "outputs/rank/leads.csv.gz", "rp8/benchmark/score.py"], "sorted, and every change is named"


def test_a_file_that_is_gone_counts_as_changed(package, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    (package / "rp8" / "engines" / "supply.py").unlink()
    assert freeze.verify()["changed"] == ["rp8/engines/supply.py"]


def test_a_file_that_is_not_in_the_record_is_not_checked_and_a_change_to_it_is_not_one(package, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    (package / "README.md").write_text("changed after the score\n", encoding="utf-8")
    (package / "public" / "index.html").write_text("<html>the page, built after the score</html>\n", encoding="utf-8")
    assert freeze.verify()["changed"] == []


def test_whatever_order_a_record_lists_its_files_in_the_answer_is_sorted(package):
    paths.FREEZE_RECORD.parent.mkdir(parents=True, exist_ok=True)
    paths.FREEZE_RECORD.write_text(json.dumps({"sha256": {"run.py": "0" * 64, "PROTOCOL.md": "0" * 64, "release.json": "0" * 64}}), encoding="utf-8")
    assert freeze.verify()["changed"] == ["PROTOCOL.md", "release.json", "run.py"], "run.py is not in the package at all, which is a change too"


def test_a_record_that_names_no_hashes_has_nothing_to_check_and_is_not_an_error(package):
    paths.FREEZE_RECORD.parent.mkdir(parents=True, exist_ok=True)
    paths.FREEZE_RECORD.write_text(json.dumps({"sha256_of_the_record": "x"}), encoding="utf-8")
    assert freeze.verify() == {"frozen": True, "checked": 0, "changed": [], "when": "", "commit": ""}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it names in the real package
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_in_the_real_package_every_module_of_the_methods_the_register_and_the_benchmark_is_named():
    groups = dict(freeze.what_is_frozen())
    code = {path.relative_to(paths.PACKAGE).as_posix() for path in groups["the code"]}
    on_disk = {path.relative_to(paths.PACKAGE).as_posix() for path in paths.CODE.rglob("*.py")}
    assert code == on_disk
    for must in ("rp8/rules.py", "rp8/nominate.py", "rp8/stages.py", "rp8/io.py", "rp8/engines/__init__.py", "rp8/engines/upstream.py", "rp8/benchmark/score.py", "rp8/benchmark/estimators.py", "rp8/benchmark/freeze.py"):
        assert must in code, must


def test_in_the_real_package_of_the_outputs_of_the_benchmark_only_the_order_and_the_development_measurement_are_named():
    """So the answer list that is built after the freeze, the marker of the score and the record itself are none of them in the record, without this file having to name the list."""
    named = {path.relative_to(paths.PACKAGE).as_posix() for _group, members in freeze.what_is_frozen() for path in members}
    assert {name for name in named if name.startswith("outputs/benchmark/")} == {
        "outputs/benchmark/kinds_order.json", "outputs/benchmark/development.json",
        "outputs/benchmark/development_leads.csv.gz", "outputs/benchmark/development_answers.csv.gz",
    }
    for never in (paths.SCORED_MARKER, paths.FREEZE_RECORD):
        assert never.relative_to(paths.PACKAGE).as_posix() not in named
    assert not any(name.startswith(("public/", "tests/", "inputs/library", "inputs/truth")) for name in named), "what is shown, what is tested and the answer keys themselves are not hashed one by one"
    assert "inputs/INPUTS_MANIFEST.json" in named, "the keys are named through the manifest of what the package reads, which holds the hash of each"
    assert {"PROTOCOL.md", "release.json", "requirements.lock.txt", "outputs/benchmark/kinds_order.json"} <= named


def test_in_the_real_package_the_order_of_the_kinds_is_frozen_with_the_measurement_it_was_made_from():
    groups = dict(freeze.what_is_frozen())
    group = next(name for name in groups if name.startswith("the order of the kinds"))
    assert [path.name for path in groups[group]] == ["kinds_order.json", "development.json", "development_leads.csv.gz", "development_answers.csv.gz"]
