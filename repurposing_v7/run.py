#!/usr/bin/env python3
"""Run version 7: one entry point for every stage.

usage, from the repository root:
    python3 -I repurposing_v7/run.py status        what each stage does, and whether it has been built and run
    python3 -I repurposing_v7/run.py <stage>       run one stage
    python3 -I repurposing_v7/run.py all           run every stage that may be run more than once, in order
    python3 -I repurposing_v7/run.py verify        run every check that writes nothing

`all` never runs `freeze` or `score`. Those two are run by name, by a person, and refuse a second time:
the benchmark is frozen on what it will be scored on, and then scored once, because a score that can be run again until it looks good measures the person running it and not the method.

Use `python3 -I`, not plain `python3`: `-I` ignores `PYTHONHASHSEED`, which is what keeps a set in an engine from iterating in a different order from one run to the next.
"""
from __future__ import annotations

import argparse
import importlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from rp7 import inputs, paths, stages  # noqa: E402


def status() -> int:
    print(f"version 7, {json.loads(paths.RELEASE.read_text(encoding='utf-8'))['status']}\n")
    width = max(len(stage.name) for stage in stages.STAGES)
    for stage in stages.STAGES:
        state = "built" if stage.built else "not built yet"
        once = "  (run by name, once)" if stage.once else ""
        print(f"  {stage.name:<{width}}  {state:<13}  {stage.does}{once}")
    print(f"\n  work folder: {paths.work_dir()}")
    return 0


def run_stage(name: str) -> int:
    stage = stages.BY_NAME[name]
    if not stage.built:
        print(f"{name}: not built yet ({stage.does})")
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
        failed |= run_stage(stage.name)
    return failed


def verify() -> int:
    """Everything that can be checked without writing anything: the inputs are the files that were copied in, and nothing the freeze names has changed since."""
    problems = inputs.differences()
    if paths.FREEZE_RECORD.is_file():
        freeze = importlib.import_module("rp7.benchmark.freeze")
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
