#!/usr/bin/env python3
"""The kit of one grader: a folder outside the repository that holds the only files the grader may open (protocol section 8.1).

The notes of the grading say: give a grader the text of the brief, one batch file and the path of its output file, and nothing else, because the repository names the
calibration pairs, the curated treatments and the leads.  For the self-check that the brief mentions, the folder also holds the checker and the file it imports, and the
machine-readable packet that the checker reads.  So a kit holds exactly five files:

  GRADER_BRIEF_V5.md   the brief, byte for byte
  schema_v5.py         the allowed values and the rule of the level (no gene, no compound)
  validate_grades_v5.py the checker (standard library and schema_v5.py only)
  <batch>.txt          the batch that the grader reads
  <batch>.jsonl.gz     the same batch for the checker

The kit is made read-only.  The output of a grader goes to `grades/pass<N>/grades_<batch>.jsonl` of the work folder, which this script creates empty.
A script can check that a kit holds these five files and nothing else, and that every file is byte for byte the file of the repository or the packet; it cannot stop an agent
from opening a file outside the kit, so the blindness of a grader rests on the instruction that names the kit and on the packets, which hold no lead.

usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/make_kits_v5.py --pass 1 [--batches P1-0001 P1-0002 ...] [--check]
It prints one line per batch: the batch, the kit folder and the output file.  `--check` only verifies kits that exist.
"""
from __future__ import annotations

import argparse
import os
import stat
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
V5 = HERE.parents[1]
sys.path.insert(0, str(V5 / "shared"))
import paths_v5  # noqa: E402

SHARED_FILES = ("GRADER_BRIEF_V5.md", "schema_v5.py", "validate_grades_v5.py")
READ_ONLY = stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH


def work_folder(work: Path | None = None) -> Path:
    return Path(work) if work is not None else paths_v5.work_dir()


def packet_folder(pass_no: int, work: Path | None = None) -> Path:
    return work_folder(work) / "grading" / "packets" / f"pass{pass_no}"


def kit_folder(pass_no: int, batch: str, work: Path | None = None) -> Path:
    return work_folder(work) / "grading" / "kits" / f"pass{pass_no}" / batch


def output_file(pass_no: int, batch: str, work: Path | None = None) -> Path:
    return work_folder(work) / "grading" / "grades" / f"pass{pass_no}" / f"grades_{batch}.jsonl"


def kit_sources(pass_no: int, batch: str, work: Path | None = None, grading: Path = HERE) -> dict[str, Path]:
    """The five files of a kit and the file that each is copied from."""
    packets = packet_folder(pass_no, work)
    sources = {name: grading / name for name in SHARED_FILES}
    sources[f"{batch}.txt"] = packets / f"{batch}.txt"
    sources[f"{batch}.jsonl.gz"] = packets / f"{batch}.jsonl.gz"
    return sources


def batches_of(pass_no: int, work: Path | None = None) -> list[str]:
    return sorted(p.name[: -len(".jsonl.gz")] for p in packet_folder(pass_no, work).glob("*.jsonl.gz"))


def make_kit(pass_no: int, batch: str, work: Path | None = None, grading: Path = HERE) -> Path:
    """Write the kit of one batch (a kit that exists with the right bytes is left as it is) and the empty folder of the output."""
    sources = kit_sources(pass_no, batch, work, grading)
    for name, source in sources.items():
        if not source.is_file():
            raise FileNotFoundError(f"{name}: {source} does not exist")
    folder = kit_folder(pass_no, batch, work)
    folder.mkdir(parents=True, exist_ok=True)
    for name, source in sources.items():
        target = folder / name
        data = source.read_bytes()
        if target.exists() and target.read_bytes() == data:
            continue
        if target.exists():
            target.chmod(stat.S_IRUSR | stat.S_IWUSR)
        target.write_bytes(data)
        target.chmod(READ_ONLY)
    output_file(pass_no, batch, work).parent.mkdir(parents=True, exist_ok=True)
    return folder


def check_kit(pass_no: int, batch: str, work: Path | None = None, grading: Path = HERE) -> list[str]:
    """Problems of a kit: a missing, extra or changed file, or a file that can be written."""
    folder = kit_folder(pass_no, batch, work)
    if not folder.is_dir():
        return [f"no kit for {batch}"]
    sources = kit_sources(pass_no, batch, work, grading)
    problems = []
    present = {p.name for p in folder.iterdir()}
    problems += [f"missing: {name}" for name in sorted(set(sources) - present)]
    problems += [f"extra: {name}" for name in sorted(present - set(sources))]
    for name, source in sources.items():
        target = folder / name
        if not target.is_file():
            continue
        if target.read_bytes() != source.read_bytes():
            problems.append(f"changed: {name}")
        if os.access(target, os.W_OK):
            problems.append(f"writable: {name}")
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--pass", dest="pass_no", type=int, required=True, choices=(1, 2, 3))
    parser.add_argument("--batches", nargs="*", help="the batches to make kits for (default: every batch of the pass)")
    parser.add_argument("--work", type=Path, default=None, help="work folder (default: CDG_V5_WORK or ~/.cache/cdg_v5_work)")
    parser.add_argument("--check", action="store_true", help="only verify the kits that exist")
    args = parser.parse_args(argv)
    batches = args.batches or batches_of(args.pass_no, args.work)
    if not batches:
        raise SystemExit(f"no packets for pass {args.pass_no}")
    bad = 0
    for batch in batches:
        if not args.check:
            make_kit(args.pass_no, batch, args.work)
        problems = check_kit(args.pass_no, batch, args.work)
        bad += bool(problems)
        print(f"{batch}\t{kit_folder(args.pass_no, batch, args.work)}\t{output_file(args.pass_no, batch, args.work)}" + (f"\tPROBLEMS: {'; '.join(problems)}" if problems else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
