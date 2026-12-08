"""What `run.py` will and will not run, decided from the marks the stages that run once leave behind.

Three stages run once: the freeze, the answer list that no earlier version opened, and the score. Each is refused a second time, and every stage that rests on one of them is refused until it has been run.
Version 7 left both to the stage itself, so a stage that forgot to say no was a stage that could be run again; here `run.py` decides, from `paths.has_run`, and these tests are what keep it deciding.

Nothing here runs a real stage. The marks are replaced by a set the test controls, and the stages that are run are small ones made for the test, so the answers do not depend on how far the package has got.
"""
from __future__ import annotations

import importlib.util
import json
import sys
import types

import pytest

from rp8 import inputs, paths, stages


def load_run_script():
    """`run.py` is a script and not a module of the package, so it is loaded from where it is, under a name no other `run` can be mistaken for."""
    spec = importlib.util.spec_from_file_location("rp8_run_script", paths.PACKAGE / "run.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


run = load_run_script()


@pytest.fixture
def marks(monkeypatch):
    """The stages that have been run, as a set the test controls. Nothing is read from the files the real marks are."""
    done: set[str] = set()
    monkeypatch.setattr(paths, "has_run", lambda stage: stage in done)
    return done


def refusal(name: str) -> str:
    return run.refusal_to_run(stages.BY_NAME[name])


def test_a_stage_that_may_be_run_again_is_never_held_back_by_the_ones_that_come_before_the_freeze(marks):
    for name in ("inputs", "universe", "engines", "nominate"):
        assert refusal(name) == "", name


def test_a_stage_that_runs_once_is_refused_when_it_has_been_run(marks):
    marks.add("freeze")
    reason = refusal("freeze")
    assert "freeze has already been run" in reason
    assert "measures the person running it" in reason


def test_a_stage_is_refused_until_the_stage_it_depends_on_has_been_run(marks):
    assert refusal("freeze") == "", "the freeze needs only the stages that may be run again"
    assert refusal("block_e") == "block_e needs freeze, which has not been run"
    assert "needs freeze" in refusal("score")
    marks.add("freeze")
    assert refusal("block_e") == ""
    assert refusal("score") == "score needs block_e, which has not been run"
    marks.add("block_e")
    assert refusal("score") == ""


def test_a_stage_far_downstream_is_refused_even_though_the_stage_it_names_is_an_ordinary_one(marks):
    """`tables` names `reportcard`, which may be run again. Looking only at that would let the tables be built from a score that was never taken."""
    for name in ("reportcard", "tables", "facts", "pages", "docs"):
        assert "needs score, which has not been run" in refusal(name), name
    marks.update({"freeze", "block_e"})
    for name in ("reportcard", "tables", "facts", "pages", "docs"):
        assert "needs score, which has not been run" in refusal(name), name
    marks.add("score")
    for name in ("reportcard", "tables", "facts", "pages", "docs"):
        assert refusal(name) == "", name


def test_once_every_one_of_the_three_has_been_run_none_of_them_may_be_run_again(marks):
    marks.update({"freeze", "block_e", "score"})
    for name in stages.RUN_BY_NAME_ONLY:
        assert "has already been run" in refusal(name), name


def test_the_stages_that_run_once_are_these_three_in_this_order():
    assert stages.RUN_BY_NAME_ONLY == ("freeze", "block_e", "score")
    assert stages.BY_NAME["block_e"].needs == ("freeze",)
    assert set(stages.BY_NAME["score"].needs) == {"freeze", "block_e"}


def test_everything_a_stage_depends_on_is_found_once_and_never_the_stage_itself():
    for stage in stages.STAGES:
        found = stage.all_needs()
        assert len(found) == len(set(found)), f"{stage.name} lists a stage twice"
        assert stage.name not in found, f"{stage.name} depends on itself"
    assert stages.BY_NAME["inputs"].all_needs() == ()
    assert set(stages.BY_NAME["docs"].all_needs()) == {"facts", "tables", "reportcard", "score", "freeze", "development", "block_e", "nominate", "engines", "universe", "inputs"}
    assert stages.BY_NAME["freeze"].needs == ("nominate", "development"), "the order of the kinds of lead is fixed from the development list before anything is frozen"
    assert not stages.BY_NAME["development"].once, "the development measurement may be taken as often as the methods change, until the freeze"


@pytest.fixture
def small_world(monkeypatch, marks):
    """Five stages made for the test, each calling a function that writes its name down, so that what `run.py` runs and what it leaves alone can be read off a list."""
    calls: list[str] = []
    for name in ("first", "once_one", "after", "sibling"):
        module = types.ModuleType(f"fake_{name}")
        module.run = lambda name=name: calls.append(name) or {"done": 1}
        monkeypatch.setitem(sys.modules, f"fake_{name}", module)
    chain = (
        stages.Stage("first", "an ordinary stage", "fake_first"),
        stages.Stage("once_one", "a stage that runs once", "fake_once_one", once=True, needs=("first",)),
        stages.Stage("after", "an ordinary stage that rests on the one that runs once", "fake_after", needs=("once_one",)),
        stages.Stage("sibling", "an ordinary stage that does not", "fake_sibling", needs=("first",)),
        stages.Stage("not_built", "a stage whose code is not written yet", "fake_module_that_does_not_exist"),
    )
    monkeypatch.setattr(stages, "STAGES", chain)
    monkeypatch.setattr(stages, "BY_NAME", {stage.name: stage for stage in chain})
    return calls, marks


def test_all_runs_what_may_be_run_again_and_says_what_it_leaves_and_why(small_world, capsys):
    calls, marks = small_world
    assert run.run_all() == 0
    assert calls == ["first", "sibling"], "not the stage that runs once, not the one that rests on it, not the one that is not written"
    out = capsys.readouterr().out
    assert "after: waiting: after needs once_one, which has not been run" in out
    assert "not_built: not built yet" in out
    assert "once_one" not in out.replace("needs once_one", "")


def test_all_goes_on_to_the_stage_that_was_waiting_once_the_one_it_waited_for_has_been_run(small_world):
    calls, marks = small_world
    marks.add("once_one")
    assert run.run_all() == 0
    assert calls == ["first", "after", "sibling"], "the stage that runs once is still never run by `all`, even when it has been"


def test_a_stage_that_runs_once_is_run_by_name_the_first_time_and_refused_the_second(small_world, capsys):
    calls, marks = small_world
    assert run.run_stage("once_one") == 0
    assert calls == ["once_one"]
    marks.add("once_one")
    capsys.readouterr()
    assert run.run_stage("once_one") == 1
    assert calls == ["once_one"], "refused means the stage was not called"
    assert "once_one: refused: once_one has already been run" in capsys.readouterr().out


def test_a_stage_that_rests_on_one_that_has_not_been_run_is_refused_by_name_too(small_world, capsys):
    calls, marks = small_world
    assert run.run_stage("after") == 1
    assert calls == []
    assert "after: refused: after needs once_one, which has not been run" in capsys.readouterr().out
    marks.add("once_one")
    assert run.run_stage("after") == 0
    assert calls == ["after"]


def test_a_stage_that_is_not_written_yet_is_not_run_and_says_so(small_world, capsys):
    calls, marks = small_world
    assert run.run_stage("not_built") == 1
    assert calls == []
    assert "not_built: not built yet" in capsys.readouterr().out


def test_all_never_calls_a_stage_that_runs_once_or_that_rests_on_one_that_has_not_been_run(monkeypatch, marks):
    """The same property on the real list of stages, whatever has been built by now."""
    called: list[str] = []
    monkeypatch.setattr(run, "run_stage", lambda name: called.append(name) or 0)
    assert run.run_all() == 0
    for name in called:
        assert not stages.BY_NAME[name].once, name
        assert refusal(name) == "", name
    assert "freeze" not in called and "block_e" not in called and "score" not in called


def test_status_says_which_of_the_stages_that_run_once_have_been_run(marks, monkeypatch, tmp_path, capsys):
    monkeypatch.setenv("CDG_V8_WORK", str(tmp_path / "work"))
    run.status()
    before = {line.split()[0]: line for line in capsys.readouterr().out.splitlines() if line.startswith("  ") and "run by name" in line}
    assert set(before) == {"freeze", "block_e", "score"}
    assert all("done" not in line for line in before.values())
    marks.add("freeze")
    run.status()
    after = {line.split()[0]: line for line in capsys.readouterr().out.splitlines() if line.startswith("  ") and "run by name" in line}
    assert "done" in after["freeze"] and "done" not in after["block_e"] and "done" not in after["score"]


def files_of_the_package() -> dict[str, tuple[int, int]]:
    return {
        path.relative_to(paths.PACKAGE).as_posix(): (path.stat().st_size, path.stat().st_mtime_ns)
        for path in sorted(paths.PACKAGE.rglob("*"))
        if path.is_file() and ".venv" not in path.parts and "__pycache__" not in path.parts
    }


def test_verify_writes_nothing_and_says_nothing_has_changed(marks, monkeypatch, tmp_path, capsys):
    """It reads the inputs and, once there is one, the freeze record. It must not make the work folder, a cache or a mark: a check that leaves something behind is a check that changes what it checks."""
    work = tmp_path / "work"
    monkeypatch.setenv("CDG_V8_WORK", str(work))
    before = files_of_the_package()
    assert run.verify() == 0
    assert "verify: nothing has changed" in capsys.readouterr().out
    assert files_of_the_package() == before
    assert not work.exists()


def test_verify_reports_a_changed_input_and_still_writes_nothing(marks, monkeypatch, tmp_path, capsys):
    monkeypatch.setenv("CDG_V8_WORK", str(tmp_path / "work"))
    monkeypatch.setattr(inputs, "differences", lambda: ["library/x.csv differs from the manifest"])
    before = files_of_the_package()
    assert run.verify() == 1
    out = capsys.readouterr().out
    assert "library/x.csv differs from the manifest" in out and "verify: 1 problem(s)" in out
    assert files_of_the_package() == before


def test_verify_reports_what_changed_since_the_freeze(marks, monkeypatch, tmp_path, capsys):
    record = tmp_path / "PROTOCOL_FROZEN.json"
    record.write_text(json.dumps({"sha256": {}}), encoding="utf-8")
    monkeypatch.setattr(paths, "FREEZE_RECORD", record)
    monkeypatch.setenv("CDG_V8_WORK", str(tmp_path / "work"))
    fake = types.ModuleType("rp8.benchmark.freeze")
    fake.verify = lambda: {"changed": ["outputs/rank/leads.csv.gz"]}
    monkeypatch.setitem(sys.modules, "rp8.benchmark.freeze", fake)
    assert run.verify() == 1
    assert "changed since the freeze: outputs/rank/leads.csv.gz" in capsys.readouterr().out


def test_a_stage_that_is_unknown_is_refused_by_the_parser(capsys):
    with pytest.raises(SystemExit) as stopped:
        run.main(["freeze_it_twice"])
    assert stopped.value.code == 2
