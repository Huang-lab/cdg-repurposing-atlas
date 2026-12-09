"""Version 8 stands on its own, writes only where it may, and keeps away from the answer keys that have been opened.

Run from the repository root: repurposing_v8/.venv/bin/python -I -m pytest -q repurposing_v8/tests

These are the tests that have to hold before any method is written, because each of them is a claim the rest of the package relies on:
that the package can be read and run without the archived packages, that a run cannot quietly rewrite what it was given, and that nothing but the scorer can see the blocks that have been opened.
"""
from __future__ import annotations

import ast
import json
from pathlib import Path

import pytest

from rp8 import io, paths, stages

PACKAGE = paths.PACKAGE
OLDER_PACKAGES = ("repurposing_v3", "repurposing_v4", "repurposing_v5", "repurposing_v6", "repurposing_v7")
OUTSIDE = OLDER_PACKAGES + ("standalone_reports", "site_v6/", "site/")


def python_files() -> list[Path]:
    return sorted(p for p in PACKAGE.rglob("*.py") if ".venv" not in p.parts and "__pycache__" not in p.parts)


def test_no_code_of_version_8_names_a_folder_outside_the_package():
    """A package that names another package cannot be read, run or checked on its own, whatever its documents claim."""
    for path in python_files():
        if path.relative_to(PACKAGE).as_posix() == "tests/test_v8_scaffold.py":
            continue
        text = path.read_text(encoding="utf-8")
        for name in OUTSIDE:
            assert name not in text, f"{path.relative_to(PACKAGE)} names {name}, which is outside the package"


def test_only_the_paths_module_works_out_where_the_package_is():
    """One module owns every path. Anywhere else, climbing out of a file's folder is how a package quietly grows a second idea of where things are."""
    for path in python_files():
        if path.relative_to(PACKAGE).as_posix() in ("rp8/paths.py", "run.py", "tests/conftest.py", "tests/test_v8_scaffold.py"):
            continue
        text = path.read_text(encoding="utf-8")
        assert "__file__" not in text, f"{path.relative_to(PACKAGE)} builds a path from __file__; ask rp8.paths instead"
        assert "parents[" not in text, f"{path.relative_to(PACKAGE)} climbs out of its own folder; ask rp8.paths instead"


# The tests that name an answer list because what they check is the guard around it, the inputs, or the benchmark itself. Named by path: a file that merely shares a name gets no permission.
TESTS_THAT_NAME_A_LIST = ("tests/test_v8_scaffold.py", "tests/test_v8_inputs.py", "tests/test_v8_known_and_borrowed.py", "tests/test_v8_benchmark.py", "tests/test_v8_block_e.py", "tests/test_v8_block_e_sources.py", "tests/test_v8_protocol.py")
# The names that only the modules of `paths.MAY_READ_*` may use: the lists opened in earlier versions, the list that no earlier version opened, and the tables that list is made from.
RESTRICTED = (
    (("used_blocks", "block_c", "block_d"), paths.MAY_READ_USED_BLOCKS, ("USED_BLOCKS",)),
    (("block_e_answers",), paths.MAY_READ_BLOCK_E, ("BLOCK_E_ANSWERS",)),
    (("block_e_sources",), paths.MAY_READ_BLOCK_E_SOURCES, ("BLOCK_E_SOURCES",)),
)


def test_only_the_scorer_may_name_an_answer_list_that_has_been_opened_or_is_not_yet():
    """Blocks C and D were opened in earlier versions, and the new answer list is built after the freeze. An engine or a page that could read one could fit to it without anyone noticing.

    The permission is a path relative to the package and not a file name, so a module that happens to be called `score.py` or `paths.py` somewhere else gets none,
    and the tests are held to it too, apart from the ones that check the guard itself.
    """
    assert paths.MAY_READ_USED_BLOCKS == ("rp8/paths.py", "rp8/benchmark/score.py")
    assert paths.MAY_READ_BLOCK_E == ("rp8/paths.py", "rp8/benchmark/score.py", "rp8/benchmark/block_e.py")
    assert paths.MAY_READ_BLOCK_E_SOURCES == ("rp8/paths.py", "rp8/benchmark/block_e.py"), "what the answers were made of is read by the builder alone, and the scorer reads the answers and not their sources"
    for path in python_files():
        relative = path.relative_to(PACKAGE).as_posix()
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for names, may, attributes in RESTRICTED:
            if relative in may or relative in TESTS_THAT_NAME_A_LIST:
                continue
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant) and isinstance(node.value, str):
                    for forbidden in names:
                        assert forbidden not in node.value.lower(), f"{relative} names {node.value!r}"
                if isinstance(node, ast.Attribute) and node.attr in attributes:
                    raise AssertionError(f"{relative} reaches for paths.{node.attr}, which only {', '.join(may)} may")
                if isinstance(node, ast.ImportFrom) and any(alias.name in attributes for alias in node.names):
                    raise AssertionError(f"{relative} imports {', '.join(a.name for a in node.names)}, which only {', '.join(may)} may")


def test_a_file_that_shares_the_name_of_the_scorer_gets_no_permission():
    """The test above reads the permission as a path. This is the case the version before it would have let through."""
    assert "rp8/engines/score.py" not in paths.MAY_READ_USED_BLOCKS and "rp8/pages/paths.py" not in paths.MAY_READ_USED_BLOCKS
    assert all("/" in name for name in paths.MAY_READ_USED_BLOCKS + paths.MAY_READ_BLOCK_E + paths.MAY_READ_BLOCK_E_SOURCES), "a bare file name would be matched by any module of that name"


def test_the_guard_refuses_a_block_that_has_been_opened():
    for name in ("block_c.csv", "block_d.csv", "block_c_hashes.txt"):
        with pytest.raises(paths.NotForYou):
            paths.assert_not_used_block(paths.USED_BLOCKS / name)
    paths.assert_not_used_block(paths.TRUTH / "development.csv")


def test_the_guard_refuses_the_answer_list_that_no_earlier_version_opened():
    with pytest.raises(paths.NotForYou):
        paths.assert_not_block_e(paths.BLOCK_E_ANSWERS)
    paths.assert_not_block_e(paths.BENCHMARK_OUTPUTS / "results.json")
    paths.assert_not_block_e(paths.TRUTH / "development.csv")
    assert paths.BLOCK_E_ANSWERS.parent == paths.BENCHMARK_OUTPUTS, "it is written beside the other results of the benchmark, and whether it has been built yet is not what this test is about"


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
    assert stages.RUN_BY_NAME_ONLY == ("freeze", "block_e", "score"), "freezing, building the new answer list and scoring are run by a person, by name, in this order, and never as part of a sweep"


def test_the_new_answer_list_is_built_after_the_freeze_and_before_the_score():
    """Built after the freeze, nothing that was frozen could have been chosen knowing what is in it; built before the score, there is something for the score to read."""
    order = [stage.name for stage in stages.STAGES]
    assert order.index("freeze") < order.index("block_e") < order.index("score")
    assert set(stages.BY_NAME["block_e"].needs) == {"freeze"}
    assert set(stages.BY_NAME["score"].needs) == {"freeze", "block_e"}


def test_a_stage_whose_package_does_not_exist_yet_is_not_built_and_one_that_cannot_be_imported_is_a_fault(monkeypatch):
    """Version 7 looked only for the stage module itself, so a stage inside a package that was not there yet crashed the status report instead of saying it was not built."""
    import types

    assert not stages.Stage("x", "a stage in a package that is not there", "rp8.no_such_package.no_such_module").built
    assert not stages.Stage("x", "a stage whose module is not there", "rp8.no_such_module").built
    assert stages.Stage("x", "a stage that is there", "rp8.universe").built
    assert not stages.Stage("x", "a function the module does not have", "rp8.universe", function="no_such_function").built

    def a_library_is_missing(name):
        raise ModuleNotFoundError("No module named 'a_library_that_is_not_installed'", name="a_library_that_is_not_installed")

    monkeypatch.setattr(stages, "importlib", types.SimpleNamespace(import_module=a_library_is_missing))
    with pytest.raises(ModuleNotFoundError):
        _ = stages.Stage("x", "a stage whose own import fails", "rp8.universe").built   # written but unable to run: a fault to report, never a stage to skip quietly


def test_no_file_the_package_writes_may_name_the_machine_that_wrote_it():
    """Version 7 wrote the work folder into a committed record as an absolute path, and the freeze then named the file, so it could not be corrected. Now the write is refused."""
    for name in paths.machine_paths():
        with pytest.raises(io.MachinePath):
            io.write_text(paths.OUTPUTS / "a_record.txt", f"written to {name}/candidates.csv.gz")
        with pytest.raises(io.MachinePath):
            io.write_json(paths.OUTPUTS / "a_record.json", {"the_sweep_is_written_to": name + "/candidates.csv.gz"})
    import pandas as pd

    here = paths.machine_paths()[0]
    with pytest.raises(io.MachinePath):
        io.write_csv(paths.OUTPUTS / "a_table.csv.gz", pd.DataFrame({"where": [here]}))   # a gzipped table is checked before it is compressed
    with pytest.raises(io.MachinePath):
        io.write_table(paths.work_dir() / "a_table.csv.gz", pd.DataFrame({"where": [here]}))
    assert not (paths.OUTPUTS / "a_record.txt").exists() and not (paths.OUTPUTS / "a_record.json").exists() and not (paths.OUTPUTS / "a_table.csv.gz").exists()
    io.write_text(paths.work_dir() / "named_by_what_it_is.txt", "written to the work folder outside the repository")


# The places a test needs are written in pieces, because the hygiene check refuses any line of code that holds a home folder, and a test of that guard is no exception.
A_UNIX_HOME_WITH_A_LETTER_OUTSIDE_ASCII = "/".join(("", "Users", "zo\u00eb", "Projects", "CDG"))
A_WINDOWS_HOME = "\\".join(("C:", "Users", "kuan", "work"))
SOME_HOME_FOLDERS = ("Users", "home")


def test_the_machine_path_guard_sees_a_place_however_a_format_spells_it(monkeypatch, tmp_path):
    """A home folder with a letter outside ASCII is written by JSON as a code, and a Windows path has its backslashes doubled; the guard has to see both, and `/root` is a home like any other."""
    for here in (A_UNIX_HOME_WITH_A_LETTER_OUTSIDE_ASCII, A_WINDOWS_HOME, "/root"):
        monkeypatch.setattr(paths, "machine_paths", lambda here=here: (here,))
        with pytest.raises(io.MachinePath):
            io.write_json(paths.OUTPUTS / "a_record.json", {"where": here + "/candidates.csv.gz"})
        with pytest.raises(io.MachinePath):
            io.write_text(paths.OUTPUTS / "a_record.txt", f"at {here}")
    assert not (paths.OUTPUTS / "a_record.json").exists() and not (paths.OUTPUTS / "a_record.txt").exists()


def test_working_out_which_places_to_refuse_creates_nothing(monkeypatch, tmp_path):
    """Asking is not allowed to have the side effect of making the work folder, which the version before did on every guarded write."""
    work = tmp_path / "not_there_yet"
    monkeypatch.setenv("CDG_V8_WORK", str(work))
    assert str(work) in paths.machine_paths()
    assert not work.exists()
    monkeypatch.setattr(paths.Path, "home", classmethod(lambda cls: paths.Path("/root")))
    assert "/root" in paths.machine_paths() and "/" not in paths.machine_paths()


def test_nothing_committed_names_a_machine():
    """Every file under outputs/ and public/, gzipped or not, names no home folder, whichever machine it was built on."""
    import gzip
    import re

    homes = [re.escape("/" + folder + "/").encode() + rb"[A-Za-z0-9._-]+/" for folder in SOME_HOME_FOLDERS]
    pattern = re.compile(b"|".join(homes + [rb"[A-Za-z]:\\{1,2}" + SOME_HOME_FOLDERS[0].encode() + rb"\\{1,2}"]))
    needles = [name.encode("utf-8") for name in paths.machine_paths()]
    for root in (paths.OUTPUTS, paths.PUBLIC):
        for path in sorted(root.rglob("*")) if root.exists() else []:
            if not path.is_file():
                continue
            data = path.read_bytes()
            if path.suffix == ".gz":
                data = gzip.decompress(data)
            assert not pattern.search(data), f"{path.relative_to(PACKAGE)} holds a path from somebody's machine"
            assert not any(needle in data for needle in needles), f"{path.relative_to(PACKAGE)} holds a folder of the machine that built it"


def test_the_release_is_described_in_one_place():
    release = json.loads(paths.RELEASE.read_text(encoding="utf-8"))
    for field in ("version", "name", "date", "source_date_epoch", "status", "terms"):
        assert release[field], field
    assert "non-commercial research use only" in release["terms"].lower()
    assert "never a clinical recommendation" in release["terms"]
