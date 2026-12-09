"""The freeze: what it refuses, what it writes, and what it can tell afterwards.

A freeze is taken once, by a person, on a tree that is committed, and none of that can be tried on the package itself.
So these tests build a small package of their own inside a git repository of their own, point `paths` at it, and take a freeze there.
"""
from __future__ import annotations

import ast
import hashlib
import json
import platform
import re
import subprocess
from pathlib import Path

import pytest

from rp8 import io, paths, stages
from rp8.benchmark import freeze, score

GIT = ("git", "-c", "user.name=test", "-c", "user.email=test@example.invalid", "-c", "commit.gpgsign=false")

INPUT_FILES = {"library/items.csv": "item\nA\n"}
MANIFEST = json.dumps({"files": [{"path": name, "bytes": len(text.encode("utf-8")), "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(), "kind": "copied"} for name, text in INPUT_FILES.items()]}, indent=2) + "\n"
THE_FROZEN_FILES = {
    "PROTOCOL.md": "the protocol\n",
    "release.json": "{}\n",
    "requirements.in": "pandas\n",
    "requirements.lock.txt": "pandas==1\n",
    "inputs/INPUTS_MANIFEST.json": MANIFEST,
    "run.py": "print('run')\n",
    "rp8/__init__.py": "",
    "rp8/inputs.py": "INPUTS = 1\n",
    "rp8/universe.py": "UNIVERSE = 1\n",
    "rp8/engines/__init__.py": "",
    "rp8/nominate.py": "NOMINATE = 1\n",
    "rp8/benchmark/freeze.py": "FREEZE = 1\n",
    "rp8/benchmark/block_e.py": "BLOCK_E = 1\n",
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
    **{f"inputs/{name}": text for name, text in INPUT_FILES.items()},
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
    # Everything the package keeps in the folder of the benchmark follows that folder into the package of its own, whatever it is called: the freeze record and the order of the kinds, and what the scorer
    # asks about besides them, the list that is built after the freeze and the mark that the score was taken. Those two stayed the real ones, which was only right while neither had been made.
    in_the_benchmark_folder = {name: root / "outputs" / "benchmark" / value.name for name, value in vars(paths).items() if isinstance(value, Path) and value.parent == paths.BENCHMARK_OUTPUTS}
    assert {"FREEZE_RECORD", "KINDS_ORDER", "SCORED_MARKER"} <= set(in_the_benchmark_folder) and len(in_the_benchmark_folder) >= 4
    for name, value in {
        "PACKAGE": root, "RELEASE": root / "release.json", "CODE": root / "rp8", "INPUTS": root / "inputs", "INPUTS_MANIFEST": root / "inputs" / "INPUTS_MANIFEST.json",
        "OUTPUTS": root / "outputs", "ENGINE_OUTPUTS": root / "outputs" / "engines", "RANK_OUTPUTS": root / "outputs" / "rank", "BENCHMARK_OUTPUTS": root / "outputs" / "benchmark",
        **in_the_benchmark_folder,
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
    answers = {"status": "", "ls-files": "rp8/__init__.py"}
    monkeypatch.setattr(freeze, "_git", lambda *arguments: answers.get(arguments[0]))
    assert "git cannot be asked" in freeze.refusal_reason(), "it says that nothing is uncommitted and which files, and nothing of which commit"


def test_a_freeze_is_refused_when_git_cannot_say_which_files_are_in_the_commit_even_if_it_says_everything_else(package, monkeypatch):
    not_a_test(monkeypatch)
    answers = {"rev-parse": "0" * 40, "status": ""}
    monkeypatch.setattr(freeze, "_git", lambda *arguments: answers.get(arguments[0]))
    assert "git cannot be asked" in freeze.refusal_reason()
    answers["ls-files"] = "rp8/__init__.py"
    assert "not in the commit" in freeze.refusal_reason(), "and once it can say, the files it does not list are named"


def test_a_freeze_is_refused_when_git_cannot_say_whether_anything_is_uncommitted_even_if_it_says_which_commit(package, monkeypatch):
    not_a_test(monkeypatch)
    answers = {"rev-parse": "0" * 40, "ls-files": "rp8/__init__.py"}
    monkeypatch.setattr(freeze, "_git", lambda *arguments: answers.get(arguments[0]))
    assert "git cannot be asked" in freeze.refusal_reason(), "it says which commit and which files, and nothing of what is uncommitted"


def test_a_freeze_is_refused_until_the_code_of_every_stage_the_score_stands_on_is_written(package, monkeypatch):
    """A builder that does not exist yet cannot have been frozen, and one written after the freeze could be written knowing how the methods did."""
    not_a_test(monkeypatch)
    (package / "rp8" / "benchmark" / "block_e.py").unlink()
    reason = freeze.refusal_reason()
    assert "not written yet" in reason and "block_e (rp8/benchmark/block_e.py)" in reason
    assert "universe" not in reason and "nominate" not in reason, "only what is missing is named"
    with pytest.raises(PermissionError, match="not written yet"):
        freeze.run()
    assert not paths.FREEZE_RECORD.exists()


def test_the_stages_that_share_a_module_are_named_together_and_the_module_once(package, monkeypatch):
    not_a_test(monkeypatch)
    (package / "rp8" / "benchmark" / "score.py").unlink()
    (package / "rp8" / "universe.py").unlink()
    reason = freeze.refusal_reason()
    assert "development and score (rp8/benchmark/score.py)" in reason and "universe (rp8/universe.py)" in reason
    assert reason.count("rp8/benchmark/score.py") == 1


@pytest.mark.parametrize("how_many, rest", [(1, ""), (5, ""), (6, " and 1 more"), (7, " and 2 more")])
def test_the_refusal_for_the_inputs_names_five_at_most_and_counts_the_rest(package, monkeypatch, how_many, rest):
    not_a_test(monkeypatch)
    for number in range(7):
        (package / "inputs" / "library" / f"extra_{number}.csv").write_text("item\n", encoding="utf-8")
    monkeypatch.setattr(freeze.inputs, "problems", lambda: [f"present but not recorded: inputs/library/extra_{number}.csv" for number in range(how_many)])
    named = "; ".join(f"present but not recorded: inputs/library/extra_{number}.csv" for number in range(min(how_many, 5)))
    assert f"not what the manifest records ({named}{rest})" in freeze.refusal_reason()


def test_a_stage_whose_code_is_a_package_is_found_by_its_package_and_one_that_is_a_module_by_its_module(package, monkeypatch):
    not_a_test(monkeypatch)
    assert freeze.file_of("rp8.benchmark.score") == package / "rp8" / "benchmark" / "score.py"
    assert freeze.file_of("rp8.engines") == package / "rp8" / "engines" / "__init__.py"
    (package / "rp8" / "engines" / "__init__.py").unlink()
    assert "engines (rp8/engines/__init__.py)" in freeze.refusal_reason(), "a package that is there without its marker is named by the marker it lacks"
    (package / "rp8" / "engines" / "__init__.py").write_text("", encoding="utf-8")
    assert "not written yet" not in freeze.refusal_reason()
    assert freeze.file_of("rp8.nothing_here") == package / "rp8" / "nothing_here.py", "a module that is not there at all is named as a module"


@pytest.mark.parametrize("what", ["a file edited", "a file taken away", "a file added"])
def test_a_freeze_is_refused_while_what_the_package_reads_is_not_what_the_manifest_records(package, monkeypatch, what):
    """The record names the manifest, and the manifest names each input, so an input changed behind the manifest's back would be in no hash at all."""
    not_a_test(monkeypatch)
    target = package / "inputs" / "library" / "items.csv"
    if what == "a file edited":
        target.write_text("item\nB\n", encoding="utf-8")
    elif what == "a file taken away":
        target.unlink()
    else:
        (package / "inputs" / "library" / "extra.csv").write_text("item\n", encoding="utf-8")
    reason = freeze.refusal_reason()
    assert "not what the manifest records" in reason and "library/" in reason
    with pytest.raises(PermissionError, match="not what the manifest records"):
        freeze.run()
    assert not paths.FREEZE_RECORD.exists()


def test_a_freeze_is_refused_where_the_manifest_of_the_inputs_cannot_be_read(package, monkeypatch):
    not_a_test(monkeypatch)
    (package / "inputs" / "INPUTS_MANIFEST.json").write_text("{", encoding="utf-8")
    assert "not what the manifest records" in freeze.refusal_reason() and "cannot be read" in freeze.refusal_reason()


def test_a_freeze_is_refused_for_a_file_that_git_ignores_even_though_nothing_is_uncommitted(package, monkeypatch):
    """`git status` does not show an ignored file, so a record could say that nothing was uncommitted and name a file that is in no commit."""
    not_a_test(monkeypatch)
    (package.parent / ".gitignore").write_text("package/outputs/engines/coverage.json\n", encoding="utf-8")
    git(package.parent, "rm", "-q", "--cached", "package/outputs/engines/coverage.json")
    git(package.parent, "add", ".gitignore")
    git(package.parent, "commit", "-q", "-m", "ignore a frozen file")
    assert git(package, "status", "--porcelain", "--", ".") == "", "git sees nothing wrong"
    reason = freeze.refusal_reason()
    assert "not in the commit" in reason and "outputs/engines/coverage.json" in reason
    assert "rp8/" not in reason, "only what is missing is named"
    with pytest.raises(PermissionError, match="not in the commit"):
        freeze.run()
    assert not paths.FREEZE_RECORD.exists()


def test_what_a_machine_leaves_in_a_folder_and_a_folder_inside_it_are_not_outputs(package):
    (package / "outputs" / "rank" / ".DS_Store").write_text("noise", encoding="utf-8")
    (package / "outputs" / "rank" / "cache").mkdir()
    (package / "outputs" / "engines" / ".DS_Store").write_text("noise", encoding="utf-8")
    named = {path.relative_to(package).as_posix() for _group, members in freeze.what_is_frozen() for path in members}
    assert named == set(THE_FROZEN_FILES)


def test_the_code_that_only_shows_what_was_scored_is_not_in_the_code_even_when_it_is_already_written(package):
    for name in ("rp8/benchmark/report_card.py", "rp8/tables/build.py", "rp8/pages/render.py", "rp8/docs/build_docs.py", "rp8/pages/__init__.py"):
        (package / name).parent.mkdir(parents=True, exist_ok=True)
        (package / name).write_text("SHOWS = 1\n", encoding="utf-8")
    code = {path.relative_to(package).as_posix() for path in dict(freeze.what_is_frozen())["the code"]}
    assert code == {name for name in THE_FROZEN_FILES if name.endswith(".py")}
    assert freeze.written_after_the_score(package / "rp8" / "pages" / "render.py")
    assert not freeze.written_after_the_score(package / "rp8" / "benchmark" / "score.py")
    assert not freeze.written_after_the_score(package / "rp8" / "benchmark" / "report_card_helper.py"), "a name that only starts like one of them is not one of them"
    assert not freeze.written_after_the_score(package / "rp8" / "pagesx" / "other.py")
    assert not freeze.written_after_the_score(package / "rp8" / "engines" / "rp8" / "pages" / "odd.py"), "only the folders at the root of the package, and not a folder of that name somewhere inside it"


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
    assert record["what_is_frozen"]["the code"] == sorted(name for name in THE_FROZEN_FILES if name.endswith(".py"))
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


def a_record(*, sha256=None, **more) -> str:
    """A record as the freeze writes one, with its own hash, for a test that needs a record of its own and not the real thing."""
    return json.dumps(freeze.seal({"when": "2026-12-08T00:00:00Z", "commit": "0" * 40, "sha256": sha256 if sha256 is not None else {}, **more}))


def test_whatever_order_a_record_lists_its_files_in_the_answer_is_sorted(package):
    paths.FREEZE_RECORD.parent.mkdir(parents=True, exist_ok=True)
    paths.FREEZE_RECORD.write_text(a_record(sha256={"zzz.py": "0" * 64, "PROTOCOL.md": "0" * 64, "release.json": "0" * 64}), encoding="utf-8")
    changed = freeze.verify()["changed"]
    assert changed == sorted(changed) and {"PROTOCOL.md", "release.json", "zzz.py"} <= set(changed), "zzz.py is not in the package at all, which is a change too"


@pytest.mark.parametrize("added", ["rp8/engines/new_method.py", "rp8/benchmark/tuning.py", "outputs/engines/extra.json", "outputs/engines/extra.csv.gz", "outputs/rank/extra_leads.csv"])
def test_a_file_added_to_a_group_the_record_names_counts_as_a_change(package, monkeypatch, added):
    """The record names every file there was in each group, so a file there now that the record does not name was written after the freeze."""
    not_a_test(monkeypatch)
    freeze.run()
    (package / added).write_text("written after the freeze\n", encoding="utf-8")
    assert freeze.verify()["changed"] == [added]


def test_a_file_in_a_folder_the_record_names_but_that_no_group_takes_is_not_a_change(package, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    (package / "outputs" / "engines" / "notes.txt").write_text("a note\n", encoding="utf-8")
    (package / "outputs" / "rank" / ".DS_Store").write_text("noise\n", encoding="utf-8")
    (package / "outputs" / "benchmark" / "results.json").write_text("{}\n", encoding="utf-8")
    assert freeze.verify()["changed"] == []


def test_the_code_that_only_shows_what_was_scored_can_be_written_after_the_freeze_and_is_not_a_change(package, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    for name in ("rp8/benchmark/report_card.py", "rp8/tables/build.py", "rp8/pages/render.py", "rp8/docs/build_docs.py"):
        (package / name).parent.mkdir(parents=True, exist_ok=True)
        (package / name).write_text("SHOWS = 1\n", encoding="utf-8")
    assert freeze.verify()["changed"] == []


def test_run_py_is_frozen_with_the_code_because_it_is_what_calls_the_stages(package, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    assert record_of(package)["sha256"]["run.py"] == hashlib.sha256(b"print('run')\n").hexdigest()
    (package / "run.py").write_text("print('run, with a seed set')\n", encoding="utf-8")
    assert freeze.verify()["changed"] == ["run.py"]


RECORD = "outputs/benchmark/PROTOCOL_FROZEN.json"


def test_a_record_that_was_edited_by_hand_is_reported_as_changed_along_with_what_it_no_longer_matches(package, monkeypatch):
    """The record carries its own hash, which nothing checked: a hash edited in the record, to match a file that had changed, passed."""
    not_a_test(monkeypatch)
    freeze.run()
    (package / "PROTOCOL.md").write_text("the protocol, amended\n", encoding="utf-8")
    record = record_of(package)
    record["sha256"]["PROTOCOL.md"] = hashlib.sha256(b"the protocol, amended\n").hexdigest()
    (package / RECORD).write_text(json.dumps(record), encoding="utf-8")
    assert freeze.verify()["changed"] == [RECORD], "every file now matches the record, and the record no longer matches itself"


def test_a_record_that_has_been_properly_sealed_again_is_taken_at_its_word_which_is_why_the_record_names_the_commit(package, monkeypatch):
    """The record cannot defend itself against someone who can write it, and does not claim to: the commit it names is what a person checks it against."""
    not_a_test(monkeypatch)
    freeze.run()
    (package / "PROTOCOL.md").write_text("the protocol, amended\n", encoding="utf-8")
    record = record_of(package)
    record["sha256"]["PROTOCOL.md"] = hashlib.sha256(b"the protocol, amended\n").hexdigest()
    (package / RECORD).write_text(json.dumps(freeze.seal(record)), encoding="utf-8")
    assert freeze.verify()["changed"] == []
    assert freeze.verify()["commit"] == git(package.parent, "rev-parse", "HEAD")


@pytest.mark.parametrize("written", ['{"sha256_of_the_record": "x"}', "{}", '{"sha256": {}}'])
def test_a_record_that_names_no_files_is_not_a_freeze_record_and_is_reported_as_changed(package, written):
    paths.FREEZE_RECORD.parent.mkdir(parents=True, exist_ok=True)
    paths.FREEZE_RECORD.write_text(written, encoding="utf-8")
    assert freeze.verify() == {"frozen": True, "checked": 0, "changed": [RECORD], "when": "", "commit": ""}


def test_a_sealed_record_that_names_no_files_is_not_a_freeze_record_either(package):
    paths.FREEZE_RECORD.parent.mkdir(parents=True, exist_ok=True)
    paths.FREEZE_RECORD.write_text(a_record(), encoding="utf-8")
    assert freeze.verify()["changed"] == [RECORD]


@pytest.mark.parametrize("written", ["", "{", '{"sha256": {"PROTOCOL.md": "0"', "[]", '"a record"', '{"sha256": ["PROTOCOL.md"]}', b"\xff\xfe"])
def test_a_record_that_cannot_be_read_is_reported_as_changed_and_is_not_a_crash(package, written):
    paths.FREEZE_RECORD.parent.mkdir(parents=True, exist_ok=True)
    (paths.FREEZE_RECORD.write_bytes if isinstance(written, bytes) else paths.FREEZE_RECORD.write_text)(written)
    found = freeze.verify()
    assert found["frozen"] is True and found["changed"] == [RECORD] and found["checked"] == 0


def test_a_record_that_cannot_be_read_stops_every_write_with_a_message_and_not_a_traceback_of_the_parser(package):
    paths.FREEZE_RECORD.parent.mkdir(parents=True, exist_ok=True)
    paths.FREEZE_RECORD.write_text('{"sha256": {', encoding="utf-8")
    with pytest.raises(io.FrozenFileChanged, match="freeze record cannot be read"):
        io.write_text(package / "outputs" / "rank" / "summary.json", "{}\n")
    assert (package / "outputs" / "rank" / "summary.json").read_text(encoding="utf-8") == "{}\n"


def test_the_record_is_checked_for_what_it_says_of_itself_in_every_part(package, monkeypatch):
    not_a_test(monkeypatch)
    freeze.run()
    original = (package / RECORD).read_text(encoding="utf-8")
    for key, value in (("commit", "f" * 40), ("when", "2020-01-01T00:00:00Z"), ("python", "2.7"), ("files", 1), ("nothing_was_uncommitted", False), ("what_is_frozen", {})):
        record = json.loads(original)
        record[key] = value
        (package / RECORD).write_text(json.dumps(record), encoding="utf-8")
        assert freeze.verify()["changed"] == [RECORD], key
    (package / RECORD).write_text(original, encoding="utf-8")
    assert freeze.verify()["changed"] == []


def test_the_scorer_asks_the_freeze_and_is_refused_by_what_it_finds_on_a_package_that_was_really_frozen(package, monkeypatch):
    """The scorer's own tests set what the freeze says; this is the two of them together, on a package of their own."""
    not_a_test(monkeypatch)
    freeze.run()
    assert "has not been built yet" in score.refusal_reason(), "nothing has changed, so the first thing in the way is the list that is built after the freeze"
    (package / "rp8" / "engines" / "supply.py").write_text("SUPPLY = 2\n", encoding="utf-8")
    assert "changed since the freeze (rp8/engines/supply.py)" in score.refusal_reason()
    (package / "rp8" / "engines" / "supply.py").write_text("SUPPLY = 1\n", encoding="utf-8")
    (package / "inputs" / "library" / "items.csv").write_text("item\nB\n", encoding="utf-8")
    assert "what the package reads is not what the manifest records" in score.refusal_reason() and "library/items.csv" in score.refusal_reason()
    (package / "inputs" / "library" / "items.csv").write_text("item\nA\n", encoding="utf-8")
    (package / "outputs" / "benchmark" / "PROTOCOL_FROZEN.json").write_text("{", encoding="utf-8")
    assert "changed since the freeze (outputs/benchmark/PROTOCOL_FROZEN.json)" in score.refusal_reason(), "a record that cannot be read is a reason to refuse and not a traceback"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it names in the real package
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_in_the_real_package_every_module_of_the_methods_the_register_and_the_benchmark_is_named():
    groups = dict(freeze.what_is_frozen())
    code = {path.relative_to(paths.PACKAGE).as_posix() for path in groups["the code"]}
    on_disk = {path.relative_to(paths.PACKAGE).as_posix() for path in paths.CODE.rglob("*.py")}
    on_disk = {name for name in on_disk if not freeze.written_after_the_score(paths.PACKAGE / name)} | {"run.py"}
    assert code == on_disk
    for must in ("run.py", "rp8/rules.py", "rp8/nominate.py", "rp8/stages.py", "rp8/io.py", "rp8/engines/__init__.py", "rp8/engines/upstream.py", "rp8/benchmark/score.py", "rp8/benchmark/estimators.py", "rp8/benchmark/freeze.py"):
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


def test_in_the_real_package_the_code_a_score_stands_on_is_the_code_of_the_stages_the_score_needs_and_the_score():
    named = {name: path.relative_to(paths.PACKAGE).as_posix() for name, path in freeze.code_the_score_stands_on()}
    assert named == {
        "inputs": "rp8/inputs.py", "universe": "rp8/universe.py", "engines": "rp8/engines/__init__.py", "nominate": "rp8/nominate.py",
        "development": "rp8/benchmark/score.py", "freeze": "rp8/benchmark/freeze.py", "block_e": "rp8/benchmark/block_e.py", "score": "rp8/benchmark/score.py",
    }, "the builder of the list that no earlier version opened is one of them, so the freeze is refused until it is written and then holds its hash"


def test_what_is_written_after_the_score_is_the_code_of_the_stages_the_stage_list_runs_after_it():
    """The list of what is not frozen is held to the stage list, so a stage added after the score is not left in the record by accident, and a stage the score needs is never left out of it."""
    after = [stage for stage in stages.STAGES if "score" in stage.all_needs()]
    assert [stage.name for stage in after] == ["reportcard", "tables", "facts", "pages", "docs"]
    for stage in after:
        assert freeze.written_after_the_score(freeze.file_of(stage.module)), stage.name
    for name, path in freeze.code_the_score_stands_on():
        assert not freeze.written_after_the_score(path), name


def imported_by(path) -> set[str]:
    """Every module a file imports, as a dotted name, with a relative import resolved and with each name of `from x import a, b` tried as a module of x as well."""
    here = list(path.relative_to(paths.PACKAGE).with_suffix("").parts)[:-1]
    found: set[str] = set()
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.Import):
            found |= {alias.name for alias in node.names}
        elif isinstance(node, ast.ImportFrom):
            base = here[: len(here) - (node.level - 1)] if node.level else []
            module = [*base, *(node.module.split(".") if node.module else [])]
            found.add(".".join(module))
            found |= {".".join([*module, alias.name]) for alias in node.names}
    return found


def test_no_module_that_is_frozen_imports_the_code_that_only_shows_what_was_scored():
    """Anything that would change a score has to be reached from a module that is frozen, which holds only while the frozen ones cannot reach the ones that are not."""
    after = tuple(".".join(prefix.removesuffix(".py").rstrip("/").split("/")) for prefix in freeze.AFTER_THE_SCORE)
    assert after == ("rp8.benchmark.report_card", "rp8.tables", "rp8.pages", "rp8.docs")
    offenders = {}
    for _group, members in freeze.what_is_frozen():
        for path in members:
            if path.suffix == ".py":
                reached = {name for name in imported_by(path) if any(name == shown or name.startswith(shown + ".") for shown in after)}
                if reached:
                    offenders[path.relative_to(paths.PACKAGE).as_posix()] = sorted(reached)
    assert not offenders, offenders


def test_the_import_finder_resolves_relative_imports_so_that_the_test_above_can_be_believed(tmp_path, monkeypatch):
    monkeypatch.setattr(paths, "PACKAGE", tmp_path)
    (tmp_path / "rp8" / "benchmark").mkdir(parents=True)
    module = tmp_path / "rp8" / "benchmark" / "score.py"
    module.write_text("import rp8.pages.render\nfrom .. import io, tables\nfrom . import report_card\nfrom ..docs import build_docs\nfrom rp8.engines import supply\n", encoding="utf-8")
    found = imported_by(module)
    assert {"rp8.pages.render", "rp8.tables", "rp8.benchmark.report_card", "rp8.docs.build_docs", "rp8.engines.supply", "rp8.io"} <= found
