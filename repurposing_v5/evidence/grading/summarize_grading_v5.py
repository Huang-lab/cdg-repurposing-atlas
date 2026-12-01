"""The record of the grading run: counts only, from the files that the validator and the merge wrote, as `grading_run_summary_v5.json` (committed).

The grades themselves, the packets and the logs of the graders stay in the work folder (`CDG_V5_WORK`), outside the repository.
What the documents say about the run (how many records each pass read, how many rows were refused or demoted by the hard checks, what the calibration gate showed, how many rows the merge kept)
is read from this file by a test, so that no number of the documents is typed from memory.

Reads: `grading/validated/summary_pass<N>.json` and `calibration_gate_pass1.json` of the work folder, and `evidence/evidence_graded_v5.csv.gz`.
Writes: `evidence/grading/grading_run_summary_v5.json`, with sorted keys and the same bytes on every run.
It names no lead and reads no label; the calibration gate keeps only its counts (the pairs of the gate are for the project lead and are not copied here).

Usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/summarize_grading_v5.py [--work DIR] [--out FILE]
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V5 = HERE.parents[1]
if str(V5 / "shared") not in sys.path:
    sys.path.insert(0, str(V5 / "shared"))

import io_v5  # noqa: E402
import paths_v5  # noqa: E402

GRADED = V5 / "evidence" / "evidence_graded_v5.csv.gz"
OUT = HERE / "grading_run_summary_v5.json"
PASSES = (1, 2, 3)
PASS_KEYS = ("batches", "batches_with_a_grades_file", "lines_read", "other_lines_dropped", "records_in_packets", "records_unreviewed", "records_with_only_dropped_rows", "records_with_rows",
             "records_without_an_intervention", "row_lines", "rows_demoted", "rows_dropped", "rows_ok")
GATE_KEYS = ("gate_passed", "n_positive_pairs", "n_nonsense_pairs", "nonsense_at_E1_or_lower", "nonsense_required", "nonsense_pairs_with_no_graded_record")


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def pass_counts(validated: Path) -> dict[str, dict]:
    out = {}
    for n in PASSES:
        data = read_json(validated / f"summary_pass{n}.json")
        missing = [k for k in PASS_KEYS if k not in data]
        if missing:
            raise SystemExit(f"summary_pass{n}.json lacks {missing}")
        out[str(n)] = {k: data[k] for k in PASS_KEYS}
    return out


def gate_counts(validated: Path) -> dict:
    data = read_json(validated / "calibration_gate_pass1.json")
    missing = [k for k in GATE_KEYS if k not in data]
    if missing:
        raise SystemExit(f"calibration_gate_pass1.json lacks {missing}")
    positives = [p for p in data["pairs"] if p["role"] == "positive"]
    levels = Counter(p["level"] for p in positives)
    return {**{k: data[k] for k in GATE_KEYS}, "positive_pairs_by_level": dict(sorted(levels.items())), "positive_required": 6}


def merged_counts(table: pd.DataFrame) -> dict:
    provenance = Counter(table["source_subset"])
    return {
        "rows": int(len(table)),
        "genes": int(table["gene"].nunique()),
        "records": int(table["record_ids"].nunique()),
        "rows_by_level": dict(sorted(Counter(table["e_level_derived"]).items())),
        "rows_by_design": dict(sorted(Counter(table["design"]).items())),
        "rows_by_provenance": dict(sorted(provenance.items())),
        "rows_by_item_basis": dict(sorted(Counter(table["library_basis"].map(lambda b: b if b in ("concept", "combination", "no_exact_name") else "library")).items())),
        "rows_at_e3_or_higher": int(table["e_level_derived"].isin(["E3", "E4", "E5"]).sum()),
        "rows_with_a_typed_negative": int((~table["negative_evidence_type"].isin(["none", ""])).sum()),
    }


def summary(work: Path | str | None = None, graded: Path = GRADED) -> dict:
    validated = Path(work or paths_v5.work_dir()) / "grading" / "validated"
    table = pd.read_csv(graded, dtype=str, keep_default_na=False)
    return {"passes": pass_counts(validated), "calibration_gate": gate_counts(validated), "merged_table": merged_counts(table)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", type=Path, default=None, help="work folder (default: CDG_V5_WORK or ~/.cache/cdg_v5_work)")
    ap.add_argument("--out", type=Path, default=OUT, help="the file to write")
    args = ap.parse_args(argv)
    data = summary(args.work)
    target = io_v5.write_json(paths_v5.check_writable(args.out), data)
    print(f"wrote {target.name}: pass 1 read {data['passes']['1']['records_in_packets']} records, the merged table has {data['merged_table']['rows']} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
