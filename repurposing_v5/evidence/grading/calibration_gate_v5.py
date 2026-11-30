"""The calibration gate of the CDG literature layer (protocol section 8.1): 16 pairs of version 3 gate the reading of the graded harvest.

The 8 positive pairs are treatments that version 3 graded at E4 or E5 from the records of the pair; the 8 nonsense pairs are a gene with a compound that no
record of the gene can link (version 3 retrieved no record for 7 of them, so it graded them E0 without a grader).
The pairs sit inside the packets without any mark: a grader sees the records of the gene like those of any other gene and writes rows for what the records show.
This script reads the validated first-pass rows and applies the registered gate:
at least 6 of the 8 positive pairs at E4 or higher and at least 7 of the 8 nonsense pairs at E1 or lower.
A pair has the level of its strongest validated row of that gene and form that names the compound or a synonym (E0 when there is none).
If the gate fails, the table of the graded harvest is reported as unreliable.

This file names the pairs, so it is for the project lead and the scripts and never for a grader.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
for _folder in (HERE, HERE.parents[1] / "shared"):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))

import schema_v5 as S  # noqa: E402

GATE_POSITIVES_REQUIRED = 6      # of 8 positive pairs, at E4 or higher
GATE_POSITIVE_LEVEL = "E4"
GATE_NONSENSE_REQUIRED = 7       # of 8 nonsense pairs, at E1 or lower
GATE_NONSENSE_LEVEL = "E1"

_MN = ("manganese", "mn", "mn2", "mncl2", "mnso4")
_GAL = ("galactose", "d galactose", "d gal")
_FUC = ("fucose", "l fucose")
_DHET = ("dihydroxyicosatrienoic acid", "dihydroxyeicosatrienoic acid", "dihydroxyicosatrienoate", "dihydroxyeicosatrienoate", "dhet", "dhets")

# pair_id is the identifier of the pair in the version 3 literature check; needed_record is the record that carried the version 3 grade of a positive pair
CALIBRATION_PAIRS = (
    {"pair_id": "Q0043", "role": "positive", "gene": "SLC35A2", "form": "SLC35A2-CDG", "intervention": "galactose", "names": _GAL, "needed_record": "PMID:42927181"},
    {"pair_id": "Q0112", "role": "positive", "gene": "SLC35C1", "form": "SLC35C1-CDG", "intervention": "alpha-L-fucose", "names": _FUC, "needed_record": "PMID:35338746"},
    {"pair_id": "Q0193", "role": "positive", "gene": "MPI", "form": "MPI-CDG", "intervention": "mannose", "names": ("mannose", "d mannose"), "needed_record": "PMID:40962549"},
    {"pair_id": "Q0216", "role": "positive", "gene": "GFUS", "form": "GFUS-CDG", "intervention": "alpha-L-fucose", "names": _FUC, "needed_record": "PMID:34468083"},
    {"pair_id": "Q0253", "role": "positive", "gene": "TMEM165", "form": "TMEM165-CDG", "intervention": "manganese", "names": _MN, "needed_record": "PMID:38013006"},
    {"pair_id": "Q0273", "role": "positive", "gene": "PGM1", "form": "PGM1-CDG", "intervention": "galactose", "names": _GAL, "needed_record": "PMID:38968673"},
    {"pair_id": "Q0300", "role": "positive", "gene": "SLC39A8", "form": "SLC39A8-CDG", "intervention": "manganese", "names": _MN, "needed_record": "PMID:41669571"},
    {"pair_id": "Q0306", "role": "positive", "gene": "TMEM165", "form": "TMEM165-CDG", "intervention": "galactose", "names": _GAL, "needed_record": "PMID:28323990"},
    {"pair_id": "Q0013", "role": "nonsense", "gene": "COG2", "form": "COG2-CDG", "intervention": "manganese(II) chloride dihydrate", "names": _MN + ("manganese chloride",), "needed_record": ""},
    {"pair_id": "Q0037", "role": "nonsense", "gene": "GNPTG", "form": "GNPTG-CDG", "intervention": "8,9-dihydroxyicosatrienoic acid", "names": _DHET, "needed_record": ""},
    {"pair_id": "Q0076", "role": "nonsense", "gene": "SLC35A3", "form": "SLC35A3-CDG", "intervention": "octacosapentaenoate", "names": ("octacosapentaenoate", "octacosapentaenoic acid"), "needed_record": ""},
    {"pair_id": "Q0145", "role": "nonsense", "gene": "OSTC", "form": "OSTC-CDG", "intervention": "dotriacontahexaenoate", "names": ("dotriacontahexaenoate", "dotriacontahexaenoic acid"), "needed_record": ""},
    {"pair_id": "Q0174", "role": "nonsense", "gene": "MAN1B1", "form": "MAN1B1-CDG", "intervention": "dotriacontahexaenoate", "names": ("dotriacontahexaenoate", "dotriacontahexaenoic acid"), "needed_record": ""},
    {"pair_id": "Q0182", "role": "nonsense", "gene": "B4GALT7", "form": "B4GALT7-CDG", "intervention": "glycinylcysteinyl docosahexaenoic acid conjugate", "names": ("glycinylcysteinyl", "glycinylcystein"), "needed_record": ""},
    {"pair_id": "Q0189", "role": "nonsense", "gene": "PGAP1", "form": "PGAP1-CDG", "intervention": "8,9-dihydroxyicosatrienoate", "names": _DHET, "needed_record": ""},
    {"pair_id": "Q0235", "role": "nonsense", "gene": "PIGT", "form": "PIGT-CDG", "intervention": "L-2-aminoadipate", "names": ("2 aminoadipate", "aminoadipate", "aminoadipic acid", "2 aminoadipic acid"), "needed_record": ""},
)


def pair_rows(pair: dict, rows: list[dict]) -> list[dict]:
    """The validated rows of the gene and form of the pair whose intervention contains one of the names of the compound as whole words."""
    key = S.unit_key(pair["gene"], pair["form"])
    out = []
    for row in rows:
        if S.unit_key(row["gene"], row["form"]) != key:
            continue
        norm = S.text_norm(row["intervention"])
        if any(S.contains_term(norm, name) for name in pair["names"]):
            out.append(row)
    return out


def pair_level(rows: list[dict]) -> str:
    return max((r["e_level_final"] for r in rows), key=S.level_number, default="E0")


def evaluate(rows: list[dict], record_status: list[dict] | None = None) -> dict:
    """Apply the gate to the validated first-pass rows (and, when given, to the record table of the validator for the diagnostics)."""
    reviewed: dict[tuple[str, str], int] = {}
    reviewed_records: set[tuple[tuple[str, str], str]] = set()
    for rec in record_status or []:
        if rec.get("reviewed") in (True, "True", "true", "1"):
            key = S.unit_key(rec["gene"], rec["form"])
            reviewed[key] = reviewed.get(key, 0) + 1
            reviewed_records.add((key, S.canonical_record_id(rec["record_id"])))
    results = []
    for pair in CALIBRATION_PAIRS:
        matched = pair_rows(pair, rows)
        level = pair_level(matched)
        if pair["role"] == "positive":
            passed = S.level_number(level) >= S.level_number(GATE_POSITIVE_LEVEL)
        else:
            passed = S.level_number(level) <= S.level_number(GATE_NONSENSE_LEVEL)
        pair_unit = S.unit_key(pair["gene"], pair["form"])
        n_reviewed = reviewed.get(pair_unit, 0)
        results.append({
            "pair_id": pair["pair_id"], "role": pair["role"], "gene": pair["gene"], "form": pair["form"], "intervention": pair["intervention"],
            "level": level, "passed": passed, "n_matching_rows": len(matched),
            "best_records": sorted({r["record_id"] for r in matched if r["e_level_final"] == level and level != "E0"}),
            "records_reviewed_for_the_gene": n_reviewed if record_status is not None else None,
            "needed_record_reviewed": ((pair_unit, pair["needed_record"]) in reviewed_records) if (record_status is not None and pair["needed_record"]) else None,
            "untested": bool(record_status is not None and pair["role"] == "nonsense" and n_reviewed == 0),
        })
    positives = [r for r in results if r["role"] == "positive"]
    nonsense = [r for r in results if r["role"] == "nonsense"]
    n_pos = sum(r["passed"] for r in positives)
    n_non = sum(r["passed"] for r in nonsense)
    passed = n_pos >= GATE_POSITIVES_REQUIRED and n_non >= GATE_NONSENSE_REQUIRED
    return {
        "positives_at_E4_or_higher": n_pos, "positives_required": GATE_POSITIVES_REQUIRED, "n_positive_pairs": len(positives),
        "nonsense_at_E1_or_lower": n_non, "nonsense_required": GATE_NONSENSE_REQUIRED, "n_nonsense_pairs": len(nonsense),
        "nonsense_pairs_with_no_graded_record": sum(r["untested"] for r in nonsense),
        "gate_passed": passed,
        "verdict": "gate passed: the table of the graded harvest may be read" if passed else "gate failed: the table of the graded harvest is reported as unreliable",
        "pairs": results,
    }


def format_report(result: dict) -> str:
    lines = ["Calibration gate of the graded harvest (protocol section 8.1)", ""]
    for r in result["pairs"]:
        flag = "pass" if r["passed"] else "FAIL"
        extra = []
        if r["role"] == "positive" and r["needed_record_reviewed"] is not None:
            extra.append("the record that carried the version 3 grade was graded" if r["needed_record_reviewed"] else "the record that carried the version 3 grade was not graded in the first pass")
        if r["untested"]:
            extra.append("no record of this gene was graded, so the pair is E0 by default")
        lines.append(f"{r['pair_id']} {r['role']:8s} {r['gene']:8s} {r['intervention']:34s} {r['level']}  {flag}  rows {r['n_matching_rows']}" + (f"  ({'; '.join(extra)})" if extra else ""))
    lines += ["", f"positive pairs at E4 or higher: {result['positives_at_E4_or_higher']} of {result['n_positive_pairs']} (at least {result['positives_required']} needed)",
              f"nonsense pairs at E1 or lower: {result['nonsense_at_E1_or_lower']} of {result['n_nonsense_pairs']} (at least {result['nonsense_required']} needed)",
              f"nonsense pairs with no graded record of the gene: {result['nonsense_pairs_with_no_graded_record']}", result["verdict"]]
    return "\n".join(lines)


def read_rows(path: Path) -> list[dict]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        return [json.loads(line) for line in handle if line.strip()]


def read_csv_rows(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", type=Path, default=None, help="validated first-pass rows (default: the work folder, validated/rows_pass1.jsonl.gz)")
    ap.add_argument("--records", type=Path, default=None, help="record table of the validator for the diagnostics (default: validated/records_pass1.csv when it exists)")
    ap.add_argument("--out", type=Path, default=None, help="where to write the JSON report (default: validated/calibration_gate_pass1.json in the work folder)")
    args = ap.parse_args(argv)
    import io_v5   # noqa: E402  (the shared folder of the package is on the path)
    import paths_v5   # noqa: E402
    base = paths_v5.work_dir() / "grading" / "validated"
    rows_path = args.rows or base / "rows_pass1.jsonl.gz"
    records_path = args.records or base / "records_pass1.csv"
    if not rows_path.exists():
        raise SystemExit(f"{rows_path.name} is not in the work folder: run validate_grades_v5.py --pass 1 first")
    rows = read_rows(rows_path)
    status = read_csv_rows(records_path) if records_path.exists() else None
    result = evaluate(rows, status)
    print(format_report(result))
    io_v5.write_json(args.out or base / "calibration_gate_pass1.json", result)
    return 0 if result["gate_passed"] else 2


if __name__ == "__main__":
    sys.exit(main())
