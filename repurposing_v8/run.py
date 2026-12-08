#!/usr/bin/env python3
"""Run version 8: one entry point for every stage.

usage, from the repository root:
    python3 -I repurposing_v8/run.py status        what each stage does, and whether it has been built and run
    python3 -I repurposing_v8/run.py <stage>       run one stage
    python3 -I repurposing_v8/run.py all           run every stage that may be run more than once, in order
    python3 -I repurposing_v8/run.py verify        check that the inputs and everything the freeze names are as they were; writes nothing

`all` never runs `freeze`, `block_e` or `score`. Those three are run by name, by a person, in that order, and refuse a second time:
the benchmark is frozen on what it will be scored on, the answer list that no earlier version opened is built after that, and then everything is scored once,
because a score that can be run again until it looks good measures the person running it and not the method.

A stage is refused when something it depends on, directly or through another stage, is a stage that runs once and has not been run, and a stage that runs once is refused when it has been run.
That is decided here, from the marks those stages leave, so it does not rest on each stage remembering to say no. `all` skips a stage that is waiting on one of them and says so.

Use `python3 -I`, not plain `python3`: `-I` ignores `PYTHONHASHSEED`, which is what keeps a set in an engine from iterating in a different order from one run to the next.
"""
from __future__ import annotations

import argparse
import importlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rp8 import inputs, paths, stages  # noqa: E402


def status() -> int:
    print(f"version 8, {json.loads(paths.RELEASE.read_text(encoding='utf-8'))['status']}\n")
    width = max(len(stage.name) for stage in stages.STAGES)
    for stage in stages.STAGES:
        state = "built" if stage.built else "not built yet"
        if stage.once:
            note = "  (run by name, once; done)" if stage.is_done else "  (run by name, once)"
        else:
            note = ""
        print(f"  {stage.name:<{width}}  {state:<13}  {stage.does}{note}")
    print(f"\n  work folder: {paths.work_dir()}")
    return 0


def refusal_to_run(stage: stages.Stage) -> str:
    """Why a stage may not be run right now, or nothing when it may. A pure function of what the stages have left behind, so a test can check every case without running anything."""
    if stage.once and stage.is_done:
        return f"{stage.name} has already been run, and it is run once; a benchmark that can be taken again until it looks good measures the person running it"
    for need in stage.all_needs():
        needed = stages.BY_NAME[need]
        if needed.once and not needed.is_done:
            return f"{stage.name} needs {need}, which has not been run"
    return ""


def run_stage(name: str) -> int:
    stage = stages.BY_NAME[name]
    if not stage.built:
        print(f"{name}: not built yet ({stage.does})")
        return 1
    reason = refusal_to_run(stage)
    if reason:
        print(f"{name}: refused: {reason}")
        return 1
    report = stage.call()
    print(f"{name}: " + ", ".join(f"{k} {v:,}" if isinstance(v, int) else f"{k} {v}" for k, v in report.items()) if isinstance(report, dict) else f"{name}: done")
    return 0


def run_all() -> int:
    failed = 0
    for stage in stages.STAGES:
        if stage.once:
            continue
        if not stage.built:
            print(f"{stage.name}: not built yet ({stage.does})")
            continue
        reason = refusal_to_run(stage)
        if reason:
            print(f"{stage.name}: waiting: {reason}")
            continue
        failed |= run_stage(stage.name)
    return failed


def verify() -> int:
    """Everything that can be checked without writing anything: the inputs are the files that were copied in, and nothing the freeze names has changed since."""
    problems = inputs.differences()
    if paths.FREEZE_RECORD.is_file():
        freeze = importlib.import_module("rp8.benchmark.freeze")
        problems += [f"changed since the freeze: {name}" for name in freeze.verify()["changed"]]
    for line in problems:
        print(line)
    print("verify: nothing has changed" if not problems else f"verify: {len(problems)} problem(s)")
    return 1 if problems else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", help="a stage name, or status, all, verify", choices=["status", "all", "verify", *stages.BY_NAME])
    args = ap.parse_args(argv)

    if args.what == "status":
        return status()
    if args.what == "verify":
        return verify()
    if args.what == "all":
        return run_all()
    return run_stage(args.what)


if __name__ == "__main__":
    sys.exit(main())
