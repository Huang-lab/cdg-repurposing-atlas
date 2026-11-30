"""Hard checks of the rows that the graders write (protocol section 8.2), by script.

A grader writes JSON lines: one row for each intervention that a record links to the gene or its disorder, and one line `{"gene", "form", "record_id", "no_intervention": true}`
for a record that has none (the line `schema_v5.py` calls a record line).  This script checks every line against the packet of its batch and keeps what passes.

A line is dropped (it leaves the table and is counted by reason) when it cannot be read or placed:
  not valid JSON, not an object, a field missing, a gene and form that are not in the batch, a record that is not in the packet of that unit, a value that is not allowed
  (every enumerated field), an empty or over-long intervention, and a second row for the same intervention of the same record.
A row is demoted to a mention at most (its level becomes E1 or lower, and it carries no negative evidence) when a check that concerns its content fails:
  the quote is missing or longer than 25 words, the quote is not found in one field of the record (verbatim after whitespace and case normalisation, as registered; a quote that is
  found only after dashes, quote marks and Unicode compatibility forms are folded is not verbatim, is demoted too and is counted by the warning `quote_needed_folding`, and
  `--fold-quotes` accepts it), the quote does not name the intervention or a listed synonym, the record does not name the gene or its disorder (the used terms of the term table,
  as written in the packet), the evidence level is not the one that `e_level_from(design, direction, outcome_kind)` gives, or the design is a cohort of 5 or more and fewer than
  5 treated patients are given.
Warnings do not change a row: an unknown extra field, a number treated that cannot be read, a typed negative that is not marked strong, a trial without results that gives a direction
or an outcome (its level is E4 whatever the direction), a record with rows and a no-intervention line.
A record with no line at all is reported as unreviewed (a record that a grader skipped is never taken as a record without an intervention).

The report counts rows by reason.  This file uses `schema_v5.py` and the standard library only, so the two files can be copied alone into the folder of a grader for a self-check.

Usage (from the repository root)
  one batch, a self-check:  repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/validate_grades_v5.py --batch P1-0007.jsonl.gz --grades grades_P1-0007.jsonl
  a whole pass:             repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/validate_grades_v5.py --pass 1
Add --fold-quotes to either to accept a quote that matches only after dashes, quote marks and compatibility forms are folded (the default is the verbatim check that is registered).
The whole pass reads `packets/pass<N>/<batch id>.jsonl.gz` and `grades/pass<N>/grades_<batch id>.jsonl` of the work folder and writes `validated/` there:
`rows_pass<N>.jsonl.gz` (rows that passed or were demoted), `rejected_pass<N>.jsonl.gz`, `records_pass<N>.csv` (one line per record of a packet), `report_pass<N>.csv` (counts by reason)
and `summary_pass<N>.json`.  The exit code is 0 only when no line was dropped or demoted and every record has a line.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import schema_v5 as S  # noqa: E402

DROPPED, DEMOTED, WARNING = "dropped", "demoted", "warning"
REASONS = {
    "not_json": (DROPPED, "the line is not valid JSON"),
    "not_an_object": (DROPPED, "the line is JSON but not an object"),
    "unknown_line": (DROPPED, "the line has neither the fields of a row nor those of a no-intervention line"),
    "missing_field": (DROPPED, "a field of the row is missing"),
    "unit_not_in_batch": (DROPPED, "no unit of the batch has this gene and disease form"),
    "record_not_in_packet": (DROPPED, "the record is not in the packet of this unit"),
    "invalid_value": (DROPPED, "a field has a value that is not allowed"),
    "empty_intervention": (DROPPED, "the intervention is empty or longer than the limit"),
    "duplicate_row": (DROPPED, "another row of the same record names the same intervention"),
    "quote_missing": (DEMOTED, "the quote is empty"),
    "quote_too_long": (DEMOTED, "the quote has more than 25 words"),
    "quote_not_found": (DEMOTED, "the quote is not found verbatim in one field of the record"),
    "quote_does_not_name_intervention": (DEMOTED, "the quote does not name the intervention or a listed synonym"),
    "record_does_not_name_gene_or_disorder": (DEMOTED, "the record names neither the gene nor its disorder (used terms of the term table)"),
    "e_level_mismatch": (DEMOTED, "the evidence level is not the one that the design, direction and outcome give"),
    "cohort_n_below_5": (DEMOTED, "design cohort of 5 or more with fewer than 5 treated patients or no number"),
    "extra_fields": (WARNING, "the row has a field that is not in the schema (ignored)"),
    "n_treated_unparsed": (WARNING, "the number treated is not a whole number (read as not stated)"),
    "contra_not_strong_for_typed_negative": (WARNING, "harm, futility or a mechanistic reason is typed but the contra evidence is not strong"),
    "quote_needed_folding": (WARNING, "the quote matches only after dashes, quote marks and compatibility forms are folded (it is not verbatim; --fold-quotes accepts it)"),
    "trial_without_results_has_a_result": (WARNING, "the design is a trial without results, but the row gives a direction or an outcome (the level is E4 either way)"),
    "record_has_rows_and_a_no_intervention_line": (WARNING, "the record has rows and also a no-intervention line"),
}
NOT_STATED_NUMBER = {"", "none", "null", "unknown", "not stated", "not applicable", "n/a", "na", "-"}
RECORD_COLUMNS = ["batch_id", "gene", "form", "record_id", "reviewed", "status", "n_rows_ok", "n_rows_demoted", "n_rows_dropped", "max_claimed_level", "max_final_level", "any_negative_claimed",
                  "any_negative_final"]
REPORT_COLUMNS = ["reason", "action", "n_rows", "description"]


def parse_n_treated(value) -> tuple[int | None, bool]:
    """(number, readable): a whole number of 0 or more, or 'not stated' (None, readable); anything else is None and not readable."""
    if value is None:
        return None, True
    if isinstance(value, bool):
        return None, False
    if isinstance(value, int):
        return (value, True) if value >= 0 else (None, False)
    if isinstance(value, float):
        return (int(value), True) if value >= 0 and value == int(value) else (None, False)
    text = str(value).strip().lower()
    if text in NOT_STATED_NUMBER:
        return None, True
    if text.isdigit():
        return int(text), True
    return None, False


def _clean_enum(field: str, raw) -> str:
    text = " ".join(str(raw).split()) if raw is not None else ""
    return text.upper() if field == "e_level" else text.lower()


def resolve(obj: dict, units: dict) -> tuple[dict | None, str, dict | None, str]:
    """(unit, canonical record id, record, reason) for the gene, form and record id of a line; the reason is empty when all three are found."""
    unit = units.get(S.unit_key(str(obj.get("gene", "")), str(obj.get("form", ""))))
    record_id = S.canonical_record_id(obj.get("record_id"))
    if unit is None:
        return None, record_id, None, "unit_not_in_batch"
    record = S.record_index(unit).get(record_id) if record_id else None
    if record is None:
        return unit, record_id, None, "record_not_in_packet"
    return unit, record_id, record, ""


def _loose_negative(obj: dict) -> bool:
    return _clean_enum("direction", obj.get("direction")) in S.NEGATIVE_DIRECTIONS or _clean_enum("negative_evidence_type", obj.get("negative_evidence_type")) not in ("", "none")


def check_row(obj: dict, units: dict, line: int, fold_quotes: bool = False) -> dict:
    """Check one row.  Returns status ('ok', 'demoted' or 'dropped'), reasons, warnings, the cleaned row, the task (gene, form, record id) when the row can be placed, and detail."""
    result = {"line": line, "status": "ok", "reasons": [], "warnings": [], "row": None, "task": None, "detail": {}}
    unit, record_id, record, why = resolve(obj, units)
    if unit is not None and record is not None:
        result["task"] = (unit["gene"], unit["form"], record_id)
    missing = [f for f in S.ROW_FIELDS if f not in obj]
    if missing:
        result.update(status="dropped", reasons=["missing_field"], detail={"missing": missing})
        return result
    if why:
        result.update(status="dropped", reasons=[why])
        return result
    row = {"gene": unit["gene"], "form": unit["form"], "record_id": record_id}
    bad = []
    for field in S.ENUMS:
        value = _clean_enum(field, obj[field])
        row[field] = value
        if value not in S.ENUMS[field]:
            bad.append(field)
    intervention = " ".join(str(obj["intervention"] or "").split())
    row["intervention"] = intervention
    if bad:
        result.update(status="dropped", reasons=[f"invalid_value:{f}" for f in bad], detail={"fields": bad})
        return result
    if not intervention or len(intervention) > S.MAX_INTERVENTION_CHARS or not S.candidate_names(intervention):
        result.update(status="dropped", reasons=["empty_intervention"])
        return result
    n_treated, readable = parse_n_treated(obj["n_treated"])
    row["n_treated"] = n_treated
    row["variants_concerned"] = " ".join(str(obj["variants_concerned"] or "").split())
    quote = " ".join(str(obj["quote"] or "").split())
    row["quote"] = quote
    reasons, warnings = [], []
    if not readable:
        warnings.append("n_treated_unparsed")
    extra = sorted(set(obj) - set(S.ROW_FIELDS))
    if extra:
        warnings.append("extra_fields")
        result["detail"]["extra_fields"] = extra
    match = ""
    if not quote:
        reasons.append("quote_missing")
    else:
        if S.word_count(quote) > S.MAX_QUOTE_WORDS:
            reasons.append("quote_too_long")
        match = S.quote_match(quote, record)
        if match == "folded":
            warnings.append("quote_needed_folding")
        if not match or (match == "folded" and not fold_quotes):
            reasons.append("quote_not_found")
        elif not S.quote_names_intervention(quote, intervention):
            reasons.append("quote_does_not_name_intervention")
    if not S.record_names_unit(record, unit):
        reasons.append("record_does_not_name_gene_or_disorder")
    computed = S.e_level_from(row["design"], row["direction"], row["outcome_kind"])
    if row["e_level"] != computed:
        reasons.append("e_level_mismatch")
        result["detail"]["e_level_computed"] = computed
    if row["design"] == "cohort of 5 or more" and (n_treated is None or n_treated < S.COHORT_MIN_TREATED):
        reasons.append("cohort_n_below_5")
    if row["negative_evidence_type"] in S.TYPED_NEGATIVES and row["contra_evidence"] != "strong":
        warnings.append("contra_not_strong_for_typed_negative")
    if row["design"] == "trial without results" and (row["direction"] != "not stated" or row["outcome_kind"] != "none"):
        warnings.append("trial_without_results_has_a_result")
    claimed = row["e_level"]
    if reasons:
        capped = min(S.level_number(claimed), S.level_number(computed), S.level_number(S.MENTION_LEVEL))
        final = S.E_LEVELS[capped]
        result["status"] = "demoted"
    else:
        final = claimed
    row.update({"quote_match": match, "e_level_final": final})
    result.update(reasons=reasons, warnings=warnings, row=row)
    return result


def check_record_line(obj: dict, units: dict) -> dict:
    result = {"status": "ok", "reasons": [], "task": None}
    unit, record_id, record, why = resolve(obj, units)
    if why:
        result.update(status="dropped", reasons=[why])
    else:
        result["task"] = (unit["gene"], unit["form"], record_id)
    return result


def _dedupe(results: list[dict]) -> None:
    """Keep one row for each intervention of a record (the highest final level, then the first line); the others are dropped as duplicates."""
    groups: dict[tuple, list[dict]] = {}
    for res in results:
        if res["row"] is not None:
            groups.setdefault(res["task"], []).append(res)
    for rows in groups.values():
        for i, a in enumerate(rows):
            if a["status"] == "dropped":
                continue
            for b in rows[i + 1:]:
                if b["status"] == "dropped" or not S.same_intervention(a["row"]["intervention"], b["row"]["intervention"]):
                    continue
                lose = b if (S.level_number(a["row"]["e_level_final"]), -a["line"]) >= (S.level_number(b["row"]["e_level_final"]), -b["line"]) else a
                lose["status"] = "dropped"
                lose["reasons"] = lose["reasons"] + ["duplicate_row"]
                if lose is a:
                    break


def validate_lines(header: dict, units: list[dict], lines: list[tuple[int, str]], fold_quotes: bool = False) -> dict:
    """Validate the lines of one grades file against the batch."""
    index = S.unit_index(units)
    row_results: list[dict] = []
    rejected: list[dict] = []
    record_lines: set[tuple] = set()
    counts: Counter = Counter()
    n_row_lines = n_record_lines = n_other_dropped = 0

    def reject_other(number: int, reasons: list[str], text: str, task) -> None:
        nonlocal n_other_dropped
        n_other_dropped += 1
        rejected.append({"line": number, "reasons": reasons, "raw": text[:2000], "task": list(task) if task else None})
        for reason in reasons:
            counts[(reason, DROPPED)] += 1

    for number, text in lines:
        if not text.strip():
            continue
        try:
            obj = json.loads(text)
        except json.JSONDecodeError:
            reject_other(number, ["not_json"], text, None)
            continue
        if not isinstance(obj, dict):
            reject_other(number, ["not_an_object"], text, None)
            continue
        content_fields = [f for f in S.ROW_FIELDS if f not in ("gene", "form", "record_id")]
        if "no_intervention" in obj and not any(f in obj for f in content_fields):
            n_record_lines += 1
            res = check_record_line(obj, index)
            if obj.get("no_intervention") is not True or set(obj) - set(S.RECORD_LINE_FIELDS):
                res = {"status": "dropped", "reasons": ["unknown_line"], "task": res["task"]}
            if res["status"] == "dropped":
                reject_other(number, res["reasons"], text, res["task"])
            else:
                record_lines.add(res["task"])
            continue
        if not any(f in obj for f in content_fields):
            reject_other(number, ["unknown_line"], text, None)
            continue
        n_row_lines += 1
        res = check_row(obj, index, number, fold_quotes)
        res["raw"] = text
        row_results.append(res)
    _dedupe(row_results)
    source_of = {(u["gene"], u["form"], rec["id"]): rec["source"] for u in units for rec in u["records"]}
    rows: list[dict] = []
    dropped_by_task: Counter = Counter()
    claimed_by_task: dict[tuple, dict] = {}
    for res in row_results:
        for reason in res["reasons"]:
            counts[(reason, REASONS[reason.split(":")[0]][0])] += 1
        for warning in res["warnings"]:
            counts[(warning, WARNING)] += 1
        task = res["task"]
        if res["status"] == "dropped":
            rejected.append({"line": res["line"], "reasons": res["reasons"], "raw": res["raw"][:2000], "task": list(task) if task else None, "detail": res["detail"]})
            if task:
                dropped_by_task[task] += 1
                raw_obj = json.loads(res["raw"])
                level = _clean_enum("e_level", raw_obj.get("e_level"))
                entry = claimed_by_task.setdefault(task, {"level": 0, "negative": False})
                if level in S.E_LEVELS:
                    entry["level"] = max(entry["level"], S.level_number(level))
                entry["negative"] = entry["negative"] or _loose_negative(raw_obj)
            continue
        row = res["row"]
        row.update({"batch_id": header["batch_id"], "pass": header["pass"], "line": res["line"], "status": res["status"], "fail_reasons": res["reasons"], "warnings": res["warnings"],
                    "source": source_of[task], "negative_final": res["status"] == "ok" and S.is_negative_row(row)})
        rows.append(row)
    rows_of: dict[tuple, list[dict]] = {}
    for row in rows:
        rows_of.setdefault((row["gene"], row["form"], row["record_id"]), []).append(row)
    records = []
    for unit in units:
        for rec in unit["records"]:
            task = (unit["gene"], unit["form"], rec["id"])
            mine = rows_of.get(task, [])
            n_drop = dropped_by_task.get(task, 0)
            if mine:
                status = "rows"
            elif n_drop:
                status = "dropped_only"
            elif task in record_lines:
                status = "none"
            else:
                status = "unreviewed"
            if mine and task in record_lines:
                counts[("record_has_rows_and_a_no_intervention_line", WARNING)] += 1
            claimed = max([S.level_number(r["e_level"]) for r in mine] + [claimed_by_task.get(task, {}).get("level", 0)])
            negative = any(S.is_negative_row(r) for r in mine) or claimed_by_task.get(task, {}).get("negative", False)
            records.append({"batch_id": header["batch_id"], "gene": unit["gene"], "form": unit["form"], "record_id": rec["id"], "reviewed": status != "unreviewed", "status": status,
                            "n_rows_ok": sum(r["status"] == "ok" for r in mine), "n_rows_demoted": sum(r["status"] == "demoted" for r in mine), "n_rows_dropped": n_drop,
                            "max_claimed_level": S.E_LEVELS[claimed], "max_final_level": max((r["e_level_final"] for r in mine), key=S.level_number, default="E0"),
                            "any_negative_claimed": negative, "any_negative_final": any(r["negative_final"] for r in mine)})
    return {"batch_id": header["batch_id"], "pass": header["pass"], "rows": rows, "rejected": rejected, "records": records, "counts": counts,
            "n_lines": len([t for _, t in lines if t.strip()]), "n_row_lines": n_row_lines, "n_record_lines": n_record_lines,
            "n_rows_ok": sum(r["status"] == "ok" for r in rows), "n_rows_demoted": sum(r["status"] == "demoted" for r in rows),
            "n_rows_dropped": sum(r["status"] == "dropped" for r in row_results), "n_other_lines_dropped": n_other_dropped}


def read_text_lines(path: Path) -> list[tuple[int, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as handle:       # a byte order mark at the start of a file is not part of the first line
        return [(n, line.rstrip("\n")) for n, line in enumerate(handle, 1)]


def validate_files(batch_path: Path, grades_path: Path | None, fold_quotes: bool = False) -> dict:
    header, units = S.read_batch(batch_path)
    lines = read_text_lines(grades_path) if grades_path is not None and grades_path.exists() else []
    result = validate_lines(header, units, lines, fold_quotes)
    result["grades_file_found"] = bool(grades_path is not None and grades_path.exists())
    return result


# ---------------------------------------------------------------------------------------------
# reports
# ---------------------------------------------------------------------------------------------
def reason_table(counts: Counter) -> list[dict]:
    rows = []
    for (reason, action), n in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0])):
        rows.append({"reason": reason, "action": action, "n_rows": n, "description": REASONS[reason.split(":")[0]][1]})
    return rows


def summarize(results: list[dict]) -> dict:
    records = [r for res in results for r in res["records"]]
    status = Counter(r["status"] for r in records)
    return {
        "batches": len(results), "batches_with_a_grades_file": sum(1 for r in results if r.get("grades_file_found")), "lines_read": sum(r["n_lines"] for r in results),
        "row_lines": sum(r["n_row_lines"] for r in results), "record_lines": sum(r["n_record_lines"] for r in results),
        "rows_ok": sum(r["n_rows_ok"] for r in results), "rows_demoted": sum(r["n_rows_demoted"] for r in results), "rows_dropped": sum(r["n_rows_dropped"] for r in results),
        "other_lines_dropped": sum(r["n_other_lines_dropped"] for r in results),
        "records_in_packets": len(records), "records_with_rows": status["rows"], "records_without_an_intervention": status["none"], "records_with_only_dropped_rows": status["dropped_only"],
        "records_unreviewed": status["unreviewed"],
    }


def format_report(summary: dict, table: list[dict]) -> str:
    lines = ["Validation of the grades (protocol section 8.2)", ""]
    for key, value in summary.items():
        lines.append(f"{key.replace('_', ' ')}: {value}")
    lines += ["", "rows and lines by reason (a row that fails two checks is counted under both):"]
    if not table:
        lines.append("  none")
    for row in table:
        lines.append(f"  {row['n_rows']:6d}  {row['action']:8s}  {row['reason']}: {row['description']}")
    return "\n".join(lines)


def csv_bytes(columns: list[str], rows: list[dict]) -> bytes:
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=columns, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode("utf-8")


def row_sort_key(row: dict) -> tuple:
    return (row["gene"], row["form"], row["record_id"], S.intervention_key(row["intervention"]), row["batch_id"], row["line"])


def validate_pass(pass_no: int, work: Path | str | None = None, fold_quotes: bool = False) -> tuple[dict, list[dict]]:
    """Validate every batch of a pass in the work folder and write the files of `validated/`."""
    import build_packets_v5 as B   # the layout of the work folder and the deterministic writers (not needed for a self-check of one batch)
    results = []
    batch_paths = sorted(B.packets_dir(pass_no, work).glob(f"P{pass_no}-*.jsonl.gz"))
    if not batch_paths:
        raise SystemExit(f"no batch of pass {pass_no} in the work folder: run build_packets_v5.py (pass 1) or make_assignments_v5.py --pass {pass_no}")
    for batch_path in batch_paths:
        batch_id = batch_path.name[: -len(".jsonl.gz")]
        results.append(validate_files(batch_path, B.grades_dir(pass_no, work) / f"grades_{batch_id}.jsonl", fold_quotes))
    rows = sorted((r for res in results for r in res["rows"]), key=row_sort_key)
    rejected = sorted(({"batch_id": res["batch_id"], **x} for res in results for x in res["rejected"]), key=lambda r: (r["batch_id"], r["line"]))
    records = sorted((r for res in results for r in res["records"]), key=lambda r: (r["gene"], r["form"], r["record_id"], r["batch_id"]))
    counts: Counter = Counter()
    for res in results:
        counts.update(res["counts"])
    table = reason_table(counts)
    summary = summarize(results)
    folder = B.validated_dir(work)
    B.write_bytes(folder / f"rows_pass{pass_no}.jsonl.gz", B.gzip_lines(rows))
    B.write_bytes(folder / f"rejected_pass{pass_no}.jsonl.gz", B.gzip_lines(rejected))
    B.write_bytes(folder / f"records_pass{pass_no}.csv", csv_bytes(RECORD_COLUMNS, records))
    B.write_bytes(folder / f"report_pass{pass_no}.csv", csv_bytes(REPORT_COLUMNS, table))
    B.write_bytes(folder / f"summary_pass{pass_no}.json", (json.dumps(summary, indent=2, sort_keys=True) + "\n").encode("utf-8"))
    return summary, table


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pass", dest="pass_no", type=int, choices=(1, 2, 3), help="validate every batch of this pass in the work folder")
    ap.add_argument("--work", type=Path, default=None, help="work folder (default: CDG_V5_WORK or ~/.cache/cdg_v5_work)")
    ap.add_argument("--batch", type=Path, help="one batch file (.jsonl.gz) for a self-check")
    ap.add_argument("--grades", type=Path, help="the grades file of that batch (JSON lines)")
    ap.add_argument("--show", type=int, default=40, help="in a self-check, how many problem lines to show")
    ap.add_argument("--fold-quotes", action="store_true", help="accept a quote that matches only after dashes, quote marks and compatibility forms are folded")
    args = ap.parse_args(argv)
    if args.pass_no:
        summary, table = validate_pass(args.pass_no, args.work, args.fold_quotes)
        print(format_report(summary, table))
        clean = not any(row["action"] in (DROPPED, DEMOTED) for row in table) and summary["records_unreviewed"] == 0 and summary["batches_with_a_grades_file"] == summary["batches"]
        return 0 if clean else 1
    if not args.batch or not args.grades:
        ap.error("give --pass N, or --batch FILE --grades FILE")
    result = validate_files(args.batch, args.grades, args.fold_quotes)
    table = reason_table(result["counts"])
    print(format_report(summarize([result]), table))
    shown = 0
    for rj in result["rejected"]:
        if shown < args.show:
            print(f"  line {rj['line']}: dropped: {', '.join(rj['reasons'])}")
            shown += 1
    for row in result["rows"]:
        if (row["fail_reasons"] or row["warnings"]) and shown < args.show:
            print(f"  line {row['line']}: {row['status']}: {', '.join(row['fail_reasons'] + row['warnings'])}")
            shown += 1
    unreviewed = [r for r in result["records"] if not r["reviewed"]]
    for rec in unreviewed[: max(0, args.show - shown)]:
        print(f"  no line for the record {rec['record_id']} of {rec['gene']} {rec['form']}")
    bad = any(a in (DROPPED, DEMOTED) for _, a in result["counts"]) or unreviewed
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
