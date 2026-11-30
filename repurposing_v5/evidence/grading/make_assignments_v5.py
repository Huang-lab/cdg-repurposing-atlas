"""Who grades what in the three passes of the blind grading (protocol section 8.1), built deterministically from the outputs of the passes before.

Pass 1   every batch of `build_packets_v5.py` goes to one grader (G1 to G6 by default), in a fixed pseudo-random order, so that the batches are shared evenly.
Pass 2   every record whose first-pass rows include a row of level E3 or higher or a negative row is graded again by a second grader who is not the first grader of that record
         and who does not see the first grader's rows (the packet is the same as in pass 1).  The trigger reads what the first grader claimed, before the hard checks, so a row that a
         failed check demoted still sends its record to a second grader.  A negative row has the direction harm, no benefit or mixed, or a typed negative evidence.
Pass 3   every record with a disagreement between the two sets of rows is read by a third grader who is neither the first nor the second grader.
         A disagreement is a different set of interventions (an intervention of one set that no row of the other set names, a combination being its own intervention),
         a different direction, a different type of negative evidence, or levels that differ by 1 or more (the strongest row of the intervention, after the hard checks).
         The third grader sees the record and the two sets of rows, which are called A and B in a fixed pseudo-random order and carry no name of a grader, and writes rows of their own.
         How the three passes are combined into one table is not decided here.

Usage (from the repository root)
  repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/make_assignments_v5.py --pass 1
  ... --pass 2      after `validate_grades_v5.py --pass 1`: writes the batches of pass 2 and the tables of the assignments
  ... --pass 3      after `validate_grades_v5.py --pass 2`
Options: --graders N (default 6), --budget-tokens N (default as in build_packets_v5.py), --work DIR, --force (replace batches that graders have started on).
Files written in the work folder: `packets/pass<N>/` (the batches of passes 2 and 3) and `assignments/` (`assignments_pass<N>.csv` with the grader of every batch, `tasks_pass<N>.csv` with the records).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
for _folder in (HERE, HERE.parents[1] / "shared"):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))

import build_packets_v5 as B  # noqa: E402
import schema_v5 as S  # noqa: E402
import validate_grades_v5 as V  # noqa: E402

DEFAULT_GRADERS = 6
ASSIGNMENT_SEED = "cdg-v5-grading-assignment"
SECOND_PASS_LEVEL = "E3"
DISAGREEMENT_LEVEL_GAP = 1
ASSIGNMENT_COLUMNS = ["batch_id", "grader", "first_grader", "second_grader", "n_units", "n_records", "approx_tokens"]
TASK_COLUMNS = ["gene", "form", "record_id", "reason", "first_batch", "first_grader", "second_batch", "second_grader", "batch_id", "grader"]


def grader_names(n: int) -> list[str]:
    return [f"G{i}" for i in range(1, n + 1)]


def read_csv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def read_jsonl_gz(path: Path) -> list[dict]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [json.loads(line) for line in handle if line.strip()]


def truthy(value) -> bool:
    return value in (True, "True", "true", "1", 1)


def need(path: Path, hint: str) -> Path:
    """The path of a file that an earlier step writes; a clear stop when it is not there."""
    if not path.exists():
        raise SystemExit(f"{path.name} is not in the work folder: {hint}")
    return path


# ---------------------------------------------------------------------------------------------
# pass 1: the grader of every batch
# ---------------------------------------------------------------------------------------------
def assign_pass1(batches: list[tuple[str, int, int, int]], graders: list[str]) -> list[dict]:
    """batches: (batch id, units, records, approximate tokens).  A fixed pseudo-random order of the batches, dealt to the graders in turn."""
    order = sorted(batches, key=lambda b: B.hash_key(ASSIGNMENT_SEED, "pass1", b[0]))
    rows = []
    for position, (batch_id, n_units, n_records, tokens) in enumerate(order):
        rows.append({"batch_id": batch_id, "grader": graders[position % len(graders)], "first_grader": "", "second_grader": "", "n_units": n_units, "n_records": n_records, "approx_tokens": tokens})
    return sorted(rows, key=lambda r: r["batch_id"])


def pass1_batches(work: Path | str | None) -> list[tuple[str, int, int, int]]:
    out = []
    for path in sorted(B.packets_dir(1, work).glob("P1-*.jsonl.gz")):
        header, _ = S.read_batch(path)
        out.append((header["batch_id"], header["n_units"], header["n_records"], header["approx_tokens"]))
    if not out:
        raise SystemExit("no batch of pass 1 in the work folder: run build_packets_v5.py first")
    return out


# ---------------------------------------------------------------------------------------------
# the records of earlier packets, and the choice of a grader
# ---------------------------------------------------------------------------------------------
def load_pass_records(pass_no: int, work: Path | str | None) -> dict[tuple, tuple[dict, dict]]:
    """(gene, form, record id) -> (unit header without records, record) for every record of the batches of a pass."""
    out = {}
    for path in sorted(B.packets_dir(pass_no, work).glob(f"P{pass_no}-*.jsonl.gz")):
        _, units = S.read_batch(path)
        for unit in units:
            meta = {k: v for k, v in unit.items() if k not in ("records", "type")}
            for rec in unit["records"]:
                out[(unit["gene"], unit["form"], rec["id"])] = (meta, rec)
    return out


def choose_grader(load: Counter, graders: list[str], forbidden: set[str]) -> str:
    allowed = [g for g in graders if g not in forbidden]
    if not allowed:
        raise SystemExit(f"no grader is left that is not one of {sorted(forbidden)}: use at least {len(forbidden) + 1} graders")
    return min(allowed, key=lambda g: (load[g], g))


def units_of(tasks: list[tuple], source: dict, review: dict | None = None) -> list[dict]:
    """The units for a list of (gene, form, record id): a fixed pseudo-random order of units and of records, as in pass 1."""
    by_unit: dict[tuple, list[dict]] = {}
    metas: dict[tuple, dict] = {}
    for gene, form, record_id in tasks:
        meta, rec = source[(gene, form, record_id)]
        rec = dict(rec)
        if review is not None:
            rec["review"] = review[(gene, form, record_id)]
        metas[(gene, form)] = meta
        by_unit.setdefault((gene, form), []).append(rec)
    out = []
    for (gene, form), recs in by_unit.items():
        out.append({**metas[(gene, form)], "records": sorted(recs, key=lambda r: B.hash_key(B.ORDER_SEED, gene, form, r["id"]))})
    return sorted(out, key=lambda u: B.hash_key(B.ORDER_SEED, u["gene"], u["form"]))


def build_pass_batches(groups: dict[tuple, list[tuple]], source: dict, pass_no: int, graders: list[str], budget: int,
                       review: dict | None = None) -> tuple[list[dict], list[dict], dict[tuple, dict]]:
    """Batches for groups of tasks.  A group is a tuple of the graders who have already graded its records; its batches go to a grader outside the group.

    Returns (assignment rows, task rows, files {name: bytes}) with batch ids P<pass>-0001 and so on.
    """
    load: Counter = Counter()
    assignments, task_rows, files = [], [], {}
    number = 0
    for key in sorted(groups):
        tasks = sorted(groups[key])
        for chunk_units in B.pack_units(units_of(tasks, source, review), budget):
            number += 1
            batch_id = f"P{pass_no}-{number:04d}"
            header, gz, txt = B.make_batch_files(batch_id, pass_no, chunk_units)
            grader = choose_grader(load, graders, set(key))
            load[grader] += header["approx_tokens"]
            files[f"{batch_id}.jsonl.gz"] = gz
            files[f"{batch_id}.txt"] = txt
            assignments.append({"batch_id": batch_id, "grader": grader, "first_grader": key[0], "second_grader": key[1] if len(key) > 1 else "", "n_units": header["n_units"],
                                "n_records": header["n_records"], "approx_tokens": header["approx_tokens"]})
            for unit in chunk_units:
                for rec in unit["records"]:
                    task_rows.append({"gene": unit["gene"], "form": unit["form"], "record_id": rec["id"], "batch_id": batch_id, "grader": grader})
    return assignments, task_rows, files


# ---------------------------------------------------------------------------------------------
# pass 2
# ---------------------------------------------------------------------------------------------
def second_pass_reason(record: dict) -> str:
    """Why the first-pass rows of a record send it to a second grader: 'level' (E3 or higher), 'negative', both ('level+negative') or '' (not sent)."""
    level = S.level_number(record["max_claimed_level"]) >= S.level_number(SECOND_PASS_LEVEL)
    negative = truthy(record["any_negative_claimed"])
    return "+".join(name for name, flag in (("level", level), ("negative", negative)) if flag)


def pass2_tasks(records: list[dict], first_grader_of: dict[str, str]) -> list[dict]:
    out = []
    for rec in records:
        reason = second_pass_reason(rec) if truthy(rec["reviewed"]) else ""
        if reason:
            out.append({"gene": rec["gene"], "form": rec["form"], "record_id": rec["record_id"], "reason": reason, "first_batch": rec["batch_id"], "first_grader": first_grader_of[rec["batch_id"]]})
    return sorted(out, key=lambda t: (t["gene"], t["form"], t["record_id"]))


def make_pass2(work: Path | str | None, graders: list[str], budget: int, force: bool = False) -> dict:
    first = {r["batch_id"]: r["grader"] for r in read_csv(need(B.assignments_dir(work) / "assignments_pass1.csv", "run make_assignments_v5.py --pass 1 first"))}
    records = read_csv(need(B.validated_dir(work) / "records_pass1.csv", "run validate_grades_v5.py --pass 1 first"))
    tasks = pass2_tasks(records, first)
    source = load_pass_records(1, work)
    groups: dict[tuple, list[tuple]] = {}
    for t in tasks:
        groups.setdefault((t["first_grader"],), []).append((t["gene"], t["form"], t["record_id"]))
    assignments, placed, files = build_pass_batches(groups, source, 2, graders, budget)
    place = {(p["gene"], p["form"], p["record_id"]): p for p in placed}
    for t in tasks:
        p = place[(t["gene"], t["form"], t["record_id"])]
        t.update({"second_batch": p["batch_id"], "second_grader": p["grader"], "batch_id": p["batch_id"], "grader": p["grader"]})
    write_pass(2, assignments, tasks, files, work, force)
    return {"records_in_pass_1": len(records), "records_sent_to_a_second_grader": len(tasks), "batches": len(assignments), "reasons": dict(Counter(t["reason"] for t in tasks))}


# ---------------------------------------------------------------------------------------------
# pass 3
# ---------------------------------------------------------------------------------------------
def _components(rows_a: list[dict], rows_b: list[dict]) -> list[tuple[list[dict], list[dict]]]:
    """Group the rows of two sets by the intervention that they name (rows that share a name are one intervention); returns (rows of A, rows of B) for each group."""
    nodes = [("a", r) for r in rows_a] + [("b", r) for r in rows_b]
    parent = list(range(len(nodes)))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(len(nodes)):
        for j in range(i + 1, len(nodes)):
            if S.same_intervention(nodes[i][1]["intervention"], nodes[j][1]["intervention"]):
                parent[find(i)] = find(j)
    groups: dict[int, tuple[list[dict], list[dict]]] = {}
    for i, (side, row) in enumerate(nodes):
        entry = groups.setdefault(find(i), ([], []))
        entry[0 if side == "a" else 1].append(row)
    return [groups[k] for k in sorted(groups)]


def compare_row_sets(rows_a: list[dict], rows_b: list[dict]) -> list[str]:
    """The reasons why two sets of rows of one record disagree (an empty list when they agree)."""
    reasons: set[str] = set()
    for group_a, group_b in _components(rows_a, rows_b):
        if not group_a or not group_b:
            reasons.add("interventions")
            continue
        if {r["direction"] for r in group_a} != {r["direction"] for r in group_b}:
            reasons.add("direction")
        if {r["negative_evidence_type"] for r in group_a} != {r["negative_evidence_type"] for r in group_b}:
            reasons.add("negative_type")
        level_a = max(S.level_number(r["e_level_final"]) for r in group_a)
        level_b = max(S.level_number(r["e_level_final"]) for r in group_b)
        if abs(level_a - level_b) >= DISAGREEMENT_LEVEL_GAP:
            reasons.add("e_level")
    return sorted(reasons)


def make_pass3(work: Path | str | None, graders: list[str], budget: int, force: bool = False) -> dict:
    tasks2 = read_csv(need(B.assignments_dir(work) / "tasks_pass2.csv", "run make_assignments_v5.py --pass 2 first"))
    second_status = {(r["gene"], r["form"], r["record_id"]): r for r in read_csv(need(B.validated_dir(work) / "records_pass2.csv", "run validate_grades_v5.py --pass 2 first"))}
    first_rows: dict[tuple, list[dict]] = {}
    for row in read_jsonl_gz(need(B.validated_dir(work) / "rows_pass1.jsonl.gz", "run validate_grades_v5.py --pass 1 first")):
        first_rows.setdefault((row["gene"], row["form"], row["record_id"]), []).append(row)
    second_rows: dict[tuple, list[dict]] = {}
    for row in read_jsonl_gz(need(B.validated_dir(work) / "rows_pass2.jsonl.gz", "run validate_grades_v5.py --pass 2 first")):
        second_rows.setdefault((row["gene"], row["form"], row["record_id"]), []).append(row)
    pending = 0
    chosen, review = [], {}
    for t in tasks2:
        key = (t["gene"], t["form"], t["record_id"])
        status = second_status.get(key)
        if status is None or not truthy(status["reviewed"]):
            pending += 1
            continue
        reasons = compare_row_sets(first_rows.get(key, []), second_rows.get(key, []))
        if not reasons:
            continue
        a_first = int(B.hash_key(ASSIGNMENT_SEED, "set", *key)[:8], 16) % 2 == 0
        sets = (first_rows.get(key, []), second_rows.get(key, []))
        shown = [[{k: r.get(k) for k in S.REVIEW_FIELDS} for r in rows] for rows in sets]     # only what the grader wrote: no batch, no line, no verdict of the checks
        review[key] = {"A": shown[0 if a_first else 1], "B": shown[1 if a_first else 0]}
        chosen.append({"gene": t["gene"], "form": t["form"], "record_id": t["record_id"], "reason": "+".join(reasons), "first_batch": t["first_batch"], "first_grader": t["first_grader"],
                       "second_batch": t["second_batch"], "second_grader": t["second_grader"]})
    source = load_pass_records(1, work)
    groups: dict[tuple, list[tuple]] = {}
    for t in chosen:
        groups.setdefault((t["first_grader"], t["second_grader"]), []).append((t["gene"], t["form"], t["record_id"]))
    assignments, placed, files = build_pass_batches(groups, source, 3, graders, budget, review=review)
    place = {(p["gene"], p["form"], p["record_id"]): p for p in placed}
    for t in chosen:
        p = place[(t["gene"], t["form"], t["record_id"])]
        t.update({"batch_id": p["batch_id"], "grader": p["grader"]})
    write_pass(3, assignments, chosen, files, work, force)
    return {"records_graded_twice": len(tasks2), "records_waiting_for_the_second_grader": pending, "records_with_a_disagreement": len(chosen), "batches": len(assignments),
            "reasons": dict(Counter(r for t in chosen for r in t["reason"].split("+")))}


# ---------------------------------------------------------------------------------------------
# files
# ---------------------------------------------------------------------------------------------
def write_pass(pass_no: int, assignments: list[dict], tasks: list[dict], files: dict[str, bytes], work: Path | str | None, force: bool = False) -> None:
    folder = B.packets_dir(pass_no, work)
    B.refuse_to_change_graded_packets(pass_no, files, work, force)
    folder.mkdir(parents=True, exist_ok=True)
    for old in list(folder.glob(f"P{pass_no}-*")):
        if old.name not in files:
            B.paths_v5.check_writable(old).unlink()
    for name, data in files.items():
        B.write_bytes(folder / name, data)
    out = B.assignments_dir(work)
    B.write_bytes(out / f"assignments_pass{pass_no}.csv", V.csv_bytes(ASSIGNMENT_COLUMNS, assignments))
    B.write_bytes(out / f"tasks_pass{pass_no}.csv", V.csv_bytes(TASK_COLUMNS, tasks))


def make_pass1(work: Path | str | None, graders: list[str], force: bool = False) -> dict:
    rows = assign_pass1(pass1_batches(work), graders)
    data = V.csv_bytes(ASSIGNMENT_COLUMNS, rows)
    path = B.assignments_dir(work) / "assignments_pass1.csv"
    started = B.grades_dir(1, work).exists() and any(B.grades_dir(1, work).glob("grades_*.jsonl"))
    if path.exists() and path.read_bytes() != data and started and not force:
        raise SystemExit("the graders of pass 1 have started and the assignment would change: nothing was written (use --force only to start again)")
    B.write_bytes(path, data)
    load = Counter()
    for r in rows:
        load[r["grader"]] += int(r["approx_tokens"])
    return {"batches": len(rows), "approx_tokens_by_grader": dict(sorted(load.items())), "batches_by_grader": dict(sorted(Counter(r["grader"] for r in rows).items()))}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pass", dest="pass_no", type=int, choices=(1, 2, 3), required=True)
    ap.add_argument("--graders", type=int, default=DEFAULT_GRADERS)
    ap.add_argument("--budget-tokens", type=int, default=B.BATCH_TOKENS)
    ap.add_argument("--work", type=Path, default=None)
    ap.add_argument("--force", action="store_true", help="replace batches of pass 2 or 3, or the assignment of pass 1, after graders have already started (their grades are then void)")
    args = ap.parse_args(argv)
    graders = grader_names(args.graders)
    if args.pass_no == 1:
        result = make_pass1(args.work, graders, args.force)
    elif args.pass_no == 2:
        result = make_pass2(args.work, graders, args.budget_tokens, args.force)
    else:
        result = make_pass3(args.work, graders, args.budget_tokens, args.force)
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
