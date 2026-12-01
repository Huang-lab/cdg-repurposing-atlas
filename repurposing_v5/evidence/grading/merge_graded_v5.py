"""Merge of the validated rows of the three blind grading passes into the table of the graded harvest, `evidence/evidence_graded_v5.csv.gz` (protocol sections 8.1 and 8.2).

What goes in: the files that `validate_grades_v5.py --pass N` writes to the work folder (`grading/validated/rows_pass<N>.jsonl.gz` and `records_pass<N>.csv`) and the committed consolidation
(`consolidate_v3_records_v5.py`, imported for its column list and its mapping functions).  No packet, lead or prediction is read, and nothing is graded or fetched.
What comes out: one table with the 43 columns of `evidence_v3_consolidated_v5.csv.gz`, in the same order, which `atlas_v5/build_atlas_v5.py` reads, when the file exists, as the graded harvest.
The decisions below are also written in `MERGE_NOTES_V5.md`.

1. Which rows count.  Only validated rows that are not dropped (a dropped line never reaches `rows_pass<N>.jsonl.gz`), at their final level `e_level_final` and never at the claimed `e_level`.
   A demoted row is a mention at most and carries no negative evidence.  In the table a mention has the design `review or hypothesis` (level E1; `none` and E0 when the final level is E0),
   the direction `not stated`, the outcome `none`, the negative type `none`, no number treated and no variants, so the builder can never place it in a group or in the tried-or-avoid
   table; its quote is kept only when the validator found it in the record and did not refuse it.  A no-intervention line never becomes a row.
2. Combining the passes.  A record that pass 1 read, and that no E3-or-higher claim and no negative claim sent to a second grader (`make_assignments_v5.second_pass_reason`), is taken as
   pass 1 wrote it.  The rows of every other record are grouped by intervention (`schema_v5.same_intervention`), and each group is settled alone with the strongest row of each pass:
   - agreement: pass 1 and pass 2 both have the intervention, with the same direction and the same type of negative evidence, and levels that differ by at most `AGREE_MAX_LEVEL_GAP` (1).
     The notes of the grading send a record to pass 3 when levels differ by 1 or more, and the owner's rule takes the lower of two levels that differ by 1; the two overlap for a difference of
     exactly 1, and that difference is settled here by the lower level.  The row with the lower level is taken (the row of pass 1 on a tie), so that design, outcome and level stay together.
     When the two rows differ in scope, the lower scope is taken (general care, then symptom, then cause).
   - disagreement (one pass lacks the intervention, another direction, another negative type, or levels 2 or more apart): the row of pass 3 is taken when pass 1 or pass 2 has the same
     intervention with the same direction and negative type; a row of pass 3 that no other pass supports is a mention.  When pass 3 read the record and wrote no row for the group, or was not
     asked, the rows of pass 1 and 2 are kept as a mention.  Support is judged after the hard checks, so a demoted row supports nothing beyond a mention.
   Every merged row names its provenance (`PROVENANCE`) in `source_subset` and at the start of `mapping_basis`.  A record that still waits for a grader (pass 1, 2 or 3) gives no row and is
   counted; `--write` refuses to write while a record waits or a file of grades is newer than its validated rows, unless `--allow-incomplete` says so.
3. Columns.  `source_file` is `graded harvest`, `source_row_id` is `<batch>:<line>` of the row taken, `consolidated_row_id` is `graded:<batch>:<gene>:<form>:<record>:<n>`, `record_ids` is the
   canonical identifier (`PMID:digits` or `NCTdigits`), `quote` is the verified quote (an em dash becomes a plain hyphen), `e_level_derived` is the final level, `e_level_source` is empty,
   `needs_regrade` is False, `from_curated_truth_set` is False and `record_marks` is empty (the check of a cited record belongs to `verify_cited_records_v5.py`).
   `matches_curated_truth_pair` comes from `consolidate_v3_records_v5.add_curated_flag`.  The gene, the class of the form, `form_label` and `forms_of_gene` come from the rescue map
   (`consolidate_v3_records_v5.load_forms`) by the gene and the disease form of the unit.  Items map to the version 4 libraries with `consolidate_v3_records_v5.map_item` on each name that the
   grader listed (the name as written, the text outside and inside its brackets, then the next name after a semicolon; the aliases that the curated truth set lists for a written name serve the
   mapping only, as in the consolidation); the first name that reaches a library identifier or an equivalence group wins, and an item that reaches neither keeps `name:<its first name>`
   in `unmapped_id` and is never dropped.  A name that the curated table of concepts lists (`graded_concepts_v5.csv`: the salts of magnesium, the names of the diet of galactosemia and of
   hereditary fructose intolerance, the names of a stem cell transplantation, and a few more) stands for its concept, which no library holds as one item; a concept is tried before the
   libraries, its key is `name:<the concept>` and its `library_name` is the concept's name.  A grader's `combination` is split into its parts and keyed like the
   combinations of the consolidation (`combo:` and the sorted keys of the parts).
4. Output.  The default is a dry run that prints the counts and writes nothing.  `--write` writes `evidence_graded_v5.csv.gz` (or the file of `--out`) with `io_v5.write_csv`: sorted rows and
   the same bytes on every run.  `--preview` also says how many pairs of the graded rows alone the builder would place in each group.

Usage (from the repository root, after `validate_grades_v5.py --pass N` for every pass that exists)
  repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/merge_graded_v5.py              dry run
  repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/merge_graded_v5.py --write      write evidence/evidence_graded_v5.csv.gz
The work folder is `CDG_V5_WORK` (default `~/.cache/cdg_v5_work`).
"""
from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V5 = HERE.parents[1]
for _folder in (HERE, V5 / "shared", V5 / "evidence"):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))

import build_packets_v5 as B  # noqa: E402  (the layout of the work folder)
import consolidate_v3_records_v5 as C  # noqa: E402  (the columns of the evidence table and the mapping of items and forms)
import io_v5  # noqa: E402
import make_assignments_v5 as MA  # noqa: E402  (which records go to a second and a third grader, and when two sets of rows disagree)
import paths_v5  # noqa: E402
import schema_v5 as S  # noqa: E402

GRADED_NAME = "evidence_graded_v5.csv.gz"
DEFAULT_OUT = V5 / "evidence" / GRADED_NAME
SOURCE_FILE = "graded harvest"
FORM_BASIS = "named_in_graded_unit"
DESIGN_BASIS_STATED, DESIGN_BASIS_MENTION = "stated_in_row", "capped_to_mention"
PASSES = (1, 2, 3)
AGREE_MAX_LEVEL_GAP = 1                      # pass 1 and pass 2 agree when their levels differ by at most this much (see the docstring)
SCOPE_ORDER = ("general care", "symptom", "cause")      # the lowest first: what a scope earns in the groups of the builder
GENERAL_CARE = SCOPE_ORDER[0]
MENTION_DESIGNS = {"E1": "review or hypothesis", "E0": "none"}
QUOTE_REASONS = frozenset({"quote_missing", "quote_too_long", "quote_not_found", "quote_does_not_name_intervention"})   # a quote that failed one of these is not carried
LONG_DASH = chr(0x2014)
# the parts of a combination ("A plus B", "A and B", "A + B", "A+B", "A & B"); the plus sign of an ion charge ("Mn2+", "Zn2+") is part of a name and does not separate two parts,
# so this splitter differs from the one of the schema, which the graders had in their kit and which stays as it was
COMBINATION_SPLIT = re.compile(r"\s*(?:(?<!\d)\+|(?<=\d)\+(?=[A-Za-z0-9(])|&|\sand\s|\splus\s)\s*", re.IGNORECASE)
BRACKETED = re.compile(r"[(\[]([^()\[\]]*)[)\]]")

# the provenance of a merged row, in the words of `mapping_basis` (the lists of the dry run follow this order)
P_ONLY1 = "graded pass 1 only"
P_AGREE = "graded pass 1+2 agree"
P_AGREE_LOWER = "graded pass 1+2 agree, the lower level taken"
P_SUPPORTED = "graded pass 3 supported by pass {}"           # {} is 1, 2 or 1+2
P_UNSUPPORTED3 = "graded pass 3 not supported by pass 1 or 2, mention"
P_ALONE = "graded pass {} alone, not confirmed, mention"
P_DIFFER = "graded pass 1+2 differ and pass 3 did not settle it, mention"
PROVENANCE = (P_ONLY1, P_AGREE, P_AGREE_LOWER, P_SUPPORTED.format("1"), P_SUPPORTED.format("2"), P_SUPPORTED.format("1+2"), P_UNSUPPORTED3, P_ALONE.format(1), P_ALONE.format(2), P_DIFFER)
PENDING_WORDS = {1: "pass 1 has not read the record", 2: "the record waits for a second grader", 3: "the record waits for a third grader"}


# ---------------------------------------------------------------------------------------------
# the validated files of a pass
# ---------------------------------------------------------------------------------------------
@dataclass
class PassData:
    """What `validate_grades_v5.py --pass N` wrote for one pass: the validated rows of every record, and the line of every record of the packets."""
    pass_no: int
    present: bool = False
    rows: dict[tuple, list[dict]] = field(default_factory=dict)         # (gene, form, record id) -> validated rows that are not dropped
    records: dict[tuple, dict] = field(default_factory=dict)            # (gene, form, record id) -> its line of records_pass<N>.csv

    def reviewed(self, task: tuple) -> bool:
        line = self.records.get(task)
        return line is not None and MA.truthy(line["reviewed"])


def task_of(obj: dict) -> tuple[str, str, str]:
    return (obj["gene"], obj["form"], obj["record_id"])


def load_pass(pass_no: int, work: Path | str | None = None) -> PassData:
    """The validated files of a pass, or an empty pass when `records_pass<N>.csv` does not exist (the pass has not been validated, or has not been made)."""
    folder = B.validated_dir(work)
    records_path, rows_path = folder / f"records_pass{pass_no}.csv", folder / f"rows_pass{pass_no}.jsonl.gz"
    data = PassData(pass_no)
    if not records_path.exists():
        return data
    if not rows_path.exists():
        raise SystemExit(f"{rows_path.name} is not in the work folder but {records_path.name} is: run validate_grades_v5.py --pass {pass_no} again")
    data.present = True
    for line in MA.read_csv(records_path):
        key = task_of(line)
        if key in data.records:
            raise SystemExit(f"{records_path.name} has the record {key[2]} of {key[0]} {key[1]} twice")
        data.records[key] = line
    for row in MA.read_jsonl_gz(rows_path):
        if row.get("status") == "dropped":
            continue
        if task_of(row) not in data.records:
            raise SystemExit(f"{rows_path.name} has a row of {row['gene']} {row['form']} {row['record_id']} that records_pass{pass_no}.csv does not list: run validate_grades_v5.py --pass {pass_no} again")
        data.rows.setdefault(task_of(row), []).append(row)
    for rows in data.rows.values():
        rows.sort(key=lambda r: (r["batch_id"], int(r["line"])))
    return data


def load_passes(work: Path | str | None = None) -> dict[int, PassData]:
    return {n: load_pass(n, work) for n in PASSES}


def stale_passes(work: Path | str | None = None) -> list[str]:
    """The passes whose validated rows are older than a file of grades: the grades changed after `validate_grades_v5.py` ran (a guard, not a check of the content)."""
    stale = []
    for n in PASSES:
        grades = sorted(B.grades_dir(n, work).glob("grades_*.jsonl")) if B.grades_dir(n, work).exists() else []
        rows_path = B.validated_dir(work) / f"rows_pass{n}.jsonl.gz"
        if grades and rows_path.exists() and max(p.stat().st_mtime_ns for p in grades) > rows_path.stat().st_mtime_ns:
            stale.append(f"pass {n}")
    return stale


# ---------------------------------------------------------------------------------------------
# rows as the table uses them
# ---------------------------------------------------------------------------------------------
def strip_long_dash(text: str) -> str:
    """The house style has no em dash: a plain hyphen takes its place (a quote that held one still matches its record after dashes are folded)."""
    return text.replace(LONG_DASH, "-")


def quote_is_verified(row: dict) -> bool:
    """The quote was found in the record and is not one that a hard check refused (a quote of a row that failed another check is still a quote of the record)."""
    return row.get("quote_match") in ("exact", "folded") and not QUOTE_REASONS & set(row.get("fail_reasons") or [])


def as_mention(e: dict, why: str) -> dict:
    """A row as a mention: the level E1 at most, no direction, no outcome, no negative evidence, no number treated and no variants (the design says what the level says)."""
    level = S.E_LEVELS[min(S.level_number(e["level"]), S.level_number(S.MENTION_LEVEL))]
    written = e.get("written") or {"design": e["design"], "direction": e["direction"], "outcome_kind": e["outcome_kind"], "negative": e["negative"], "level": e.get("claimed", e["level"])}
    return {**e, "design": MENTION_DESIGNS[level], "direction": "not stated", "outcome_kind": "none", "n_treated": None, "variants": "", "negative": "none", "contra": "none", "level": level,
            "mention": True, "why": e.get("why") or why, "written": written}


def effective(row: dict) -> dict:
    """A validated row as the table uses it: as the grader wrote it when it passed every check, a mention when a check demoted it."""
    e = {"pass": int(row["pass"]), "batch_id": row["batch_id"], "line": int(row["line"]), "gene": row["gene"], "form": row["form"], "record_id": row["record_id"], "intervention": row["intervention"],
         "kind": row["kind"], "scope": row["scope"], "design": row["design"], "direction": row["direction"], "outcome_kind": row["outcome_kind"], "n_treated": row.get("n_treated"),
         "variants": row.get("variants_concerned") or "", "negative": row["negative_evidence_type"], "contra": row["contra_evidence"], "level": row["e_level_final"],
         "quote": row["quote"] if quote_is_verified(row) else "", "claimed": row["e_level"], "mention": False, "why": "", "written": None, "names": frozenset(S.entity_names(row["intervention"]))}
    if row["status"] != "ok":
        reasons = list(row.get("fail_reasons") or [])
        return as_mention(e, "demoted by the hard checks (" + ", ".join(reasons) + ")" if reasons else "demoted by the hard checks")
    return e


def level_of(e: dict) -> int:
    return S.level_number(e["level"])


def same_reading(a: dict, b: dict) -> bool:
    """Two rows of one intervention read the record the same way: the same direction and the same type of negative evidence."""
    return a["direction"] == b["direction"] and a["negative"] == b["negative"]


def agree(a: dict, b: dict) -> bool:
    return same_reading(a, b) and abs(level_of(a) - level_of(b)) <= AGREE_MAX_LEVEL_GAP


def reference(e: dict) -> str:
    return f"{e['batch_id']}:{e['line']}"


# ---------------------------------------------------------------------------------------------
# the merge
# ---------------------------------------------------------------------------------------------
@dataclass
class Chosen:
    """The row that the table takes for one intervention of one record, with the reason."""
    row: dict
    provenance: str
    involved: list[str]
    scope_note: str = ""


@dataclass
class Merge:
    chosen: list[Chosen] = field(default_factory=list)
    pending: dict[int, list[tuple]] = field(default_factory=lambda: {1: [], 2: [], 3: []})
    stats: Counter = field(default_factory=Counter)
    units: dict[tuple, dict] = field(default_factory=dict)       # (gene, form) -> {"records": n in pass 1, "pending": n that still wait for a grader}
    dropped_only: dict[int, int] = field(default_factory=dict)   # pass -> records whose every row the validator dropped (the grader's lines could not be read; they give no row)

    @property
    def n_pending(self) -> int:
        return sum(len(v) for v in self.pending.values())


def clusters_of(rows: list[dict]) -> list[list[dict]]:
    """Group rows (of all passes) by intervention: rows that share a name are one intervention, as in the checks of the validator and in the assignments of pass 3."""
    parent = list(range(len(rows)))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            if rows[i]["names"] & rows[j]["names"]:
                parent[find(i)] = find(j)
    groups: dict[int, list[dict]] = {}
    for i, row in enumerate(rows):
        groups.setdefault(find(i), []).append(row)
    return [groups[k] for k in sorted(groups)]


def strongest_of_each_pass(cluster: list[dict]) -> tuple[dict[int, dict], int]:
    """The strongest row of each pass in a group (the earliest line on a tie) and how many rows of the same pass were left behind."""
    best: dict[int, dict] = {}
    left = 0
    for row in cluster:
        old = best.get(row["pass"])
        if old is None:
            best[row["pass"]] = row
            continue
        left += 1
        if (level_of(row), -row["line"]) > (level_of(old), -old["line"]):
            best[row["pass"]] = row
    return best, left


def settle(group: dict[int, dict], read3: bool) -> Chosen:
    """The row of one intervention of a record that went through the second pass (rules of the docstring)."""
    s1, s2, s3 = group.get(1), group.get(2), group.get(3)
    if s1 and s2 and agree(s1, s2):
        lower = s2 if level_of(s2) < level_of(s1) else s1
        other = s1 if lower is s2 else s2
        row, note = lower, ""
        if SCOPE_ORDER.index(other["scope"]) < SCOPE_ORDER.index(lower["scope"]):
            row, note = {**lower, "scope": other["scope"]}, f"scope<-lower of pass 1 and 2: {other['scope']}"
        return Chosen(row, P_AGREE if level_of(s1) == level_of(s2) else P_AGREE_LOWER, [reference(lower), reference(other)], note)
    if read3 and s3:
        support = [n for n in (1, 2) if group.get(n) and same_reading(group[n], s3)]
        involved = [reference(s3)] + [reference(group[n]) for n in (1, 2) if group.get(n)]
        if support:
            return Chosen(s3, P_SUPPORTED.format("+".join(str(n) for n in support)), involved)
        return Chosen(as_mention(s3, "no other pass supports the row of pass 3"), P_UNSUPPORTED3, involved)
    base = s1 or s2
    involved = [reference(base)] + ([reference(s2)] if s1 and s2 else [])
    if s1 and s2:
        return Chosen(as_mention(base, "pass 1 and pass 2 differ and pass 3 wrote no row for it" if read3 else "pass 1 and pass 2 differ and no third grader was asked"), P_DIFFER, involved)
    return Chosen(as_mention(base, f"pass {base['pass']} wrote the row and no other pass confirms it"), P_ALONE.format(base["pass"]), involved)


def merge_passes(passes: dict[int, PassData]) -> Merge:
    """The rows that the table takes, from the validated files of the passes (the rules are in the docstring)."""
    merged = Merge()
    p1, p2, p3 = passes[1], passes[2], passes[3]
    for task in sorted(p1.records):
        merged.units.setdefault((task[0], task[1]), {"records": 0, "pending": 0})["records"] += 1
        merged.stats["records in pass 1"] += 1
        if not p1.reviewed(task):
            merged.pending[1].append(task)
            continue
        rows1 = p1.rows.get(task, [])
        if not MA.second_pass_reason(p1.records[task]):
            merged.stats["records settled by pass 1 alone"] += 1
            for row in rows1:
                e = effective(row)
                merged.chosen.append(Chosen(e, P_ONLY1, [reference(e)]))
            continue
        merged.stats["records sent to a second grader"] += 1
        if not p2.reviewed(task):
            merged.pending[2].append(task)
            continue
        rows2 = p2.rows.get(task, [])
        asks3 = bool(MA.compare_row_sets(rows1, rows2))
        read3 = p3.reviewed(task)
        if asks3:
            merged.stats["records sent to a third grader"] += 1
        if asks3 and not read3:
            merged.pending[3].append(task)
            continue
        merged.stats["records settled by pass 1 and 2 alone" if not read3 else "records settled with pass 3"] += 1
        rows = [effective(r) for r in rows1 + rows2 + (p3.rows.get(task, []) if read3 else [])]
        for cluster in clusters_of(rows):
            group, left = strongest_of_each_pass(cluster)
            merged.stats["rows left behind by a stronger row of the same pass"] += left
            merged.chosen.append(settle(group, read3))
    for tasks in merged.pending.values():
        for task in tasks:
            merged.units[(task[0], task[1])]["pending"] += 1
    for n, data in passes.items():
        merged.dropped_only[n] = sum(1 for line in data.records.values() if line.get("status") == "dropped_only")
    return merged


# ---------------------------------------------------------------------------------------------
# items and forms
# ---------------------------------------------------------------------------------------------
def split_listed(text: str) -> list[str]:
    """The pieces of a text between semicolons that are not inside brackets (a semicolon inside brackets stays in its piece)."""
    pieces, depth, start = [], 0, 0
    for i, char in enumerate(text):
        if char in "([":
            depth += 1
        elif char in ")]":
            depth = max(0, depth - 1)
        elif char == ";" and depth == 0:
            pieces.append(text[start:i])
            start = i + 1
    pieces.append(text[start:])
    return [" ".join(p.split()) for p in pieces if p.strip()]


# words of a dose form or of a way of giving that do not change which compound is meant ("oral mannose", "mannose supplementation", "high-dose pyridoxine")
QUALIFIERS = ("supplementation", "supplements", "supplement", "therapy", "treatment", "oral", "dietary", "high-dose", "high dose", "low-dose", "low dose", "extended-release", "extended release",
              "tablets", "tablet", "capsules", "capsule", "powder", "solution")
QUALIFIER_END = re.compile(r"(?:\s+|^)(?:" + "|".join(re.escape(q) for q in QUALIFIERS) + r")$", re.I)
QUALIFIER_START = re.compile(r"^(?:" + "|".join(re.escape(q) for q in QUALIFIERS) + r")(?:\s+|$)", re.I)
ALIASES_FILE = Path(__file__).resolve().parents[1] / "graded_name_aliases_v5.csv"
CONCEPTS_FILE = Path(__file__).resolve().parents[1] / "graded_concepts_v5.csv"
CONCEPT_BASIS = "concept"
# names that say no measure: a reader cannot act on them, so a row whose whole intervention is one of them is general care (a scope that no group counts), whatever the grader wrote
GENERIC_NAMES = frozenset({
    "dietary measures", "dietary management", "dietary treatment", "dietary therapy", "diet", "diet therapy", "diet treatment", "supportive care", "supportive treatment", "supportive therapy",
    "supportive measures", "symptomatic treatment", "symptomatic therapy", "conservative treatment", "conservative management", "conservative therapy", "medical treatment", "medical therapy",
    "medical management", "standard treatment", "standard therapy", "standard care", "standard of care", "treatment", "therapy", "management", "measures", "drug therapy", "drug treatment",
    "pharmacotherapy", "supplementation", "supplements", "supplement"})
GENERIC_NOTE = "scope<-general care: the intervention is too general to act on"


def strip_qualifiers(name: str) -> str:
    """A name without the words of a dose form or of a way of giving at its start and its end, repeated until none is left."""
    text = " ".join(name.split())
    while True:
        new = QUALIFIER_START.sub("", QUALIFIER_END.sub("", text)).strip()
        if new == text or not new:
            return text if not new else new
        text = new


def load_aliases(path: Path = ALIASES_FILE) -> dict[str, str]:
    """The exact synonyms that the builder curated (and that the owner has still to read): a normalised alias and the library name that it stands for."""
    if not path.exists():
        return {}
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    return {C.norm_name(a): t for a, t in zip(frame["alias"], frame["target"])}


def is_generic(intervention: str) -> bool:
    """Whether the whole intervention is a name that says no measure (`GENERIC_NAMES`), as written or without the words of a dose form."""
    names = listed_names(intervention)
    return len(split_listed(intervention)) == 1 and any(C.norm_name(n) in GENERIC_NAMES for n in names)


def load_concepts(path: Path = CONCEPTS_FILE) -> dict[str, str]:
    """The measures that records name in several ways and that the builder curated into one (the owner has still to read them): a normalised name and the name of the concept that it stands for (a diet, the ion of a metal,
    a procedure, a class of drugs, a gene transfer).  An alias of the table above stands for a compound that a library holds; a concept is something that no library holds as one item."""
    if not path.exists():
        return {}
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    return {C.norm_name(a): c for a, c in zip(frame["alias"], frame["concept"])}


def concept_item(concept: str) -> C.Item:
    """The item of a concept: no library holds it, so its key is its normalised name, and the name that readers see is the concept's own."""
    key = f"name:{C.norm_name(concept)}"
    return C.Item(library_name=concept, library_basis=CONCEPT_BASIS, unmapped_id=key, item_key=key)


def listed_names(intervention: str) -> list[str]:
    """The names that a grader listed for one intervention, in the order to try them: each piece between semicolons as written, then the text outside its brackets, then the words inside."""
    names: list[str] = []
    seen: set[str] = set()
    for piece in split_listed(intervention):
        outside = " ".join(BRACKETED.sub(" ", piece).split())
        inside = [name for m in BRACKETED.findall(piece) for name in split_listed(m) if sum(c.isalpha() for c in name) >= S.MIN_LISTED_LETTERS]      # a charge such as (2+) is not a name
        for name in [piece] + ([outside] if outside and outside != piece else []) + inside:
            if C.norm_name(name) not in seen:
                seen.add(C.norm_name(name))
                names.append(name)
    names = names or [" ".join(intervention.split())]
    extra = []
    for name in names:
        stripped = strip_qualifiers(name)
        if stripped != name and C.norm_name(stripped) not in seen:
            seen.add(C.norm_name(stripped))
            extra.append(stripped)
    return names + extra


@dataclass
class ItemMapping:
    item: C.Item
    components: str
    notes: list[str]


class Mapper:
    """Everything that the mapping of rows to the 43 columns reads: the libraries and equivalence groups, the rescue map, the gene universe and the curated table of the consolidation."""

    def __init__(self) -> None:
        self.lib = C.Library()
        self.forms = C.load_forms()
        self.universe = C.load_universe()
        self.aliases = C.truth_aliases(C.read_table(C.SOURCES["truth_set"]["path"], C.READ_COLUMNS["truth_set"]))
        self.name_aliases = load_aliases()
        self.concepts = load_concepts()
        self.consolidated = pd.read_csv(C.OUT, dtype=str, keep_default_na=False)

    def form_of(self, gene: str, label: str) -> tuple[str, str]:
        """(class of the form, listing of the forms of the gene) for the disease form of a unit, as the consolidation reads the rescue map."""
        options = self.forms.get(gene)
        if options is None or label not in dict(options):
            raise SystemExit(f"{gene} {label} is not a gene and disease form of the rescue map (the form of a unit must be one of its forms)")
        return dict(options)[label], ";".join(f"{lab}:{cls}" for lab, cls in options)

    def map_name(self, candidates: list[str]) -> tuple[C.Item, str]:
        """The first candidate name that is a concept, or that reaches a library identifier or an equivalence group, wins (a concept before the library, so that the salts of one metal and the
        names of one diet are one item); else the item of the first name (unmapped)."""
        first = None
        for name in candidates:
            concept = self.concepts.get(C.norm_name(name))
            if concept:
                return concept_item(concept), f"{name} (concept {concept})"
            item = C.map_item(name, "", self.aliases.get(C.norm_name(name), []), self.lib)
            first = first or item
            if item.library_id or item.equivalence_group:
                return item, name
            target = self.name_aliases.get(C.norm_name(name))
            if target:
                item = C.map_item(target, "", [], self.lib)
                if item.library_id or item.equivalence_group:
                    return item, f"{name} (alias of {target})"
        return first, candidates[0]

    def map_item(self, intervention: str, kind: str) -> ItemMapping:
        names = listed_names(intervention)
        if kind == "combination":
            parts = [p for p in COMBINATION_SPLIT.split(names[0]) if p.strip()]
            if len(parts) >= 2:
                mapped = [self.map_name(listed_names(p)) for p in parts]
                keys = [item.item_key for item, _ in mapped]
                reached = all(item.library_id or item.equivalence_group for item, _ in mapped)
                item = C.Item(library_basis="combination", unmapped_id=f"combo:{C.norm_name(names[0])}", item_key="combo:" + "+".join(sorted(keys)))
                # a part that no library reaches stays out of the components, so that the builder names the combination by its text and does not grade it
                return ItemMapping(item, ";".join(keys) if reached else "", [f"combination_components<-{p}: {it.item_key}" for p, (it, _) in zip(parts, mapped)])
        item, matched = self.map_name(names)
        notes = []
        if item.library_id and (matched != names[0] or item.library_basis != "exact_name"):
            notes.append(f"library<-{item.library_basis}: {matched}")
        elif item.equivalence_group and not item.library_id and matched != names[0]:
            notes.append(f"equivalence_group<-name: {matched}")
        elif item.library_basis == CONCEPT_BASIS:
            notes.append(f"concept<-{matched}")
        return ItemMapping(item, "", notes)

    def curated_flags(self, frame: pd.DataFrame) -> list[str]:
        """`matches_curated_truth_pair` for the rows of `frame`, by `consolidate_v3_records_v5.add_curated_flag` against the 33 curated rows of the consolidated table."""
        columns = ["from_curated_truth_set", "source_row_id", "gene", "item_key", "combination_components"]
        truth = self.consolidated[self.consolidated["from_curated_truth_set"] == "True"][columns]
        both = C.add_curated_flag(pd.concat([truth, frame[columns]], ignore_index=True), set())
        return [str(v) for v in both["matches_curated_truth_pair"].iloc[len(truth):]]


# ---------------------------------------------------------------------------------------------
# the table
# ---------------------------------------------------------------------------------------------
def basis_text(ch: Chosen, mapping: ItemMapping, intervention_text: str) -> str:
    e = ch.row
    parts = [ch.provenance, "rows<-" + ",".join(ch.involved)]
    if intervention_text != listed_names(intervention_text)[0]:
        parts.append(f"intervention<-grader text: {intervention_text}")
    if ch.scope_note:
        parts.append(ch.scope_note)
    parts += mapping.notes
    if e["mention"]:
        w = e["written"]
        parts.append(f"capped_to_mention<-{e['why']}; the grader wrote: design {w['design']}, direction {w['direction']}, outcome {w['outcome_kind']}, negative {w['negative']}, level {w['level']}")
    return " || ".join(strip_long_dash(p) for p in parts)


def table_rows(chosen: list[Chosen], mapper: Mapper) -> pd.DataFrame:
    """The 43 columns of the evidence table for the chosen rows, sorted, with the identifiers numbered."""
    rows = []
    for ch in chosen:
        e = ch.row
        cls, listed = mapper.form_of(e["gene"], e["form"])
        text = strip_long_dash(e["intervention"])
        mapping = mapper.map_item(text, e["kind"])
        item = mapping.item
        scope = e["scope"]
        if is_generic(text) and scope != GENERAL_CARE:
            scope = GENERAL_CARE
            mapping.notes.append(GENERIC_NOTE)
        names = listed_names(text)
        gene = e["gene"]
        in_universe = gene in mapper.universe.index
        row = {c: "" for c in C.COLUMNS}
        row.update({
            "consolidated_row_id": "", "source_file": SOURCE_FILE, "source_row_id": reference(e), "source_subset": ch.provenance, "from_curated_truth_set": "False",
            "matches_curated_truth_pair": "False", "gene": gene, "gene_as_written": gene,
            "cdg_status_of_gene": mapper.universe.loc[gene, "evidence_tier"] if in_universe else "", "cdg_scope_of_gene": mapper.universe.loc[gene, "scope_boundary"] if in_universe else "",
            "form": cls, "form_label": e["form"], "forms_of_gene": listed, "form_basis": FORM_BASIS,
            "intervention_as_written": names[0], "library_id": item.library_id, "library_name": item.library_name, "library_basis": item.library_basis,
            "library_track": mapper.lib.track(item.library_id) if item.library_id else "", "equivalence_group": item.equivalence_group, "combination_components": mapping.components,
            "unmapped_id": item.unmapped_id, "item_key": item.item_key, "kind": e["kind"], "scope": scope, "design": e["design"],
            "design_basis": DESIGN_BASIS_MENTION if e["mention"] else DESIGN_BASIS_STATED, "direction": e["direction"], "outcome_kind": e["outcome_kind"],
            "n_treated": "" if e["n_treated"] is None else str(int(e["n_treated"])), "variants_concerned": strip_long_dash(e["variants"]), "negative_evidence_type": e["negative"],
            "contra_as_written": e["contra"], "record_ids": e["record_id"], "quote": strip_long_dash(e["quote"]), "e_level_derived": e["level"], "needs_regrade": "False",
            "mapping_basis": basis_text(ch, mapping, text),
        })
        row["id_batch"] = e["batch_id"]
        rows.append(row)
    frame = pd.DataFrame(rows, columns=list(C.COLUMNS) + ["id_batch"])
    if frame.empty:
        return frame[list(C.COLUMNS)]
    frame["matches_curated_truth_pair"] = mapper.curated_flags(frame)
    frame = frame.sort_values(["gene", "form_label", "record_ids", "item_key", "id_batch", "source_row_id", "source_subset"], kind="stable").reset_index(drop=True)
    counter: Counter = Counter()
    ids = []
    for r in frame.itertuples(index=False):
        key = (r.id_batch, r.gene, r.form_label, r.record_ids)
        counter[key] += 1
        ids.append(f"graded:{r.id_batch}:{r.gene}:{r.form_label}:{r.record_ids}:{counter[key]}")
    frame["consolidated_row_id"] = ids
    return frame[list(C.COLUMNS)]


FORM_ASSIGNMENTS_FILE = Path(__file__).resolve().parents[1] / "graded_form_assignments_v5.csv"
FORM_BASIS_UNRESOLVED = "the record does not say which form"


def load_form_assignments(path: Path = FORM_ASSIGNMENTS_FILE) -> dict[tuple[str, str], tuple[str, str]]:
    """(gene, record) -> (form class, the phrase of the record that says it), from the table that the builder curated for the genes that have two forms (the owner has still to read it)."""
    if not path.exists():
        return {}
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    return {(g, r): (c, p) for g, r, c, p in zip(frame["gene"], frame["record_id"], frame["form_class"], frame["phrase"])}


def settle_forms(frame: pd.DataFrame, assignments: dict[tuple[str, str], tuple[str, str]]) -> pd.DataFrame:
    """Give every row of a gene with two forms to the form that its record is about.

    The two forms of such a gene have the same names, so the packets of the two forms hold the same records and the graders wrote the same rows twice.
    A record that says which form it is about (a table of records with the words of the record, checked by a test) keeps the rows of that form only.
    A record that does not say gets one copy with no form, so that the builder shows it under every form with the warning that the source does not say which form.
    A gene with one form is left as it is."""
    if frame.empty:
        return frame
    frame = frame.copy()
    keep = []
    for (gene, record, _), group in frame.groupby(["gene", "record_ids", "item_key"], sort=False):
        forms = [f for f in group["forms_of_gene"].iloc[0].split(";") if f]
        if len(forms) < 2:
            keep.extend(group.index)
            continue
        label_of = {cls: label for label, cls in (f.rsplit(":", 1) for f in forms)}
        assigned = assignments.get((gene, record))
        if assigned and assigned[0] in label_of:
            cls, phrase = assigned
            rows = group[group["form"] == cls]
            if rows.empty:
                rows = group
                frame.loc[rows.index, ["form", "form_label"]] = [cls, label_of[cls]]
            frame.loc[rows.index, "form_basis"] = f"{FORM_BASIS}; the record says: {phrase}"
            keep.extend(rows.index)
        else:
            order = {lvl: n for n, lvl in enumerate(S.E_LEVELS)}
            best = group.sort_values("e_level_derived", key=lambda col: col.map(lambda v: -order.get(v, -1)), kind="stable").index[0]
            frame.loc[best, ["form", "form_label", "form_basis"]] = ["", "", FORM_BASIS_UNRESOLVED]
            keep.append(best)
    return frame.loc[sorted(keep)].reset_index(drop=True)


def build_table(merge: Merge, mapper: Mapper | None = None) -> pd.DataFrame:
    return settle_forms(table_rows(merge.chosen, mapper or Mapper()), load_form_assignments())


# ---------------------------------------------------------------------------------------------
# what the dry run says
# ---------------------------------------------------------------------------------------------
def preview_groups(table: pd.DataFrame) -> dict[str, int]:
    """How many pairs (gene, form, item) of the graded rows alone reach each group of the builder; the curated rows are not included."""
    sys.path.insert(0, str(V5 / "atlas_v5"))
    import build_atlas_v5 as A   # imported only here: it loads the whole table builder
    evidence = table.copy()
    evidence["evidence_basis_of_row"] = A.BASIS_GRADED
    rows, aside = A.prepare_rows(evidence, A.load_units(), A.ItemCatalog())
    assigned = A.groups_v5.assign(rows)
    return {"group 1": len(assigned["group1"]), "group 2": len(assigned["group2"]), "symptom block": len(assigned["block4"]), "tried or avoid": len(assigned["avoid"]),
            "rows set aside": sum(aside.values())}


def count_lines(title: str, counts: Counter, order: tuple = ()) -> list[str]:
    keys = [k for k in order if k in counts] + sorted(k for k in counts if k not in order)
    return [title] + [f"  {counts[k]:6d}  {k}" for k in keys] if keys else [title, "  none"]


def format_report(table: pd.DataFrame, merge: Merge, stale: list[str], preview: dict[str, int] | None = None) -> str:
    lines = ["Merge of the validated grades into the graded harvest (dry run unless --write)", ""]
    lines += [f"{k}: {merge.stats[k]}" for k in ("records in pass 1", "records settled by pass 1 alone", "records sent to a second grader", "records sent to a third grader",
                                               "records settled by pass 1 and 2 alone", "records settled with pass 3", "rows left behind by a stronger row of the same pass")]
    for n in PASSES:
        lines.append(f"records still waiting, pass {n}: {len(merge.pending[n])} ({PENDING_WORDS[n]})")
    if any(merge.dropped_only.values()):
        lines.append("records whose every row the validator dropped (they give no row; see rejected_pass<N>.jsonl.gz): " + ", ".join(f"pass {n}: {k}" for n, k in sorted(merge.dropped_only.items()) if k))
    if stale:
        lines.append("WARNING: the grades of " + ", ".join(stale) + " are newer than the validated rows: run validate_grades_v5.py --pass N again")
    settled = [u for u in merge.units.values() if not u["pending"]]
    with_rows = {(g, f) for g, f in zip(table["gene"], table["form_label"])}
    no_row = sorted(k for k, u in merge.units.items() if not u["pending"] and k not in with_rows)
    lines += ["", f"rows: {len(table)}", f"units: {len(merge.units)} in pass 1, {len(settled)} with every record settled, {len(no_row)} of those with no row"]
    if no_row:
        lines.append("  units with no row (first 10): " + ", ".join(f"{g} {f}" for g, f in no_row[:10]))
    lines += count_lines("rows by design:", Counter(table["design"]), S.DESIGNS)
    lines += count_lines("rows by level:", Counter(table["e_level_derived"]), S.E_LEVELS)
    lines += count_lines("rows by pass provenance:", Counter(table["source_subset"]), PROVENANCE)
    mapped = table["library_id"] != ""
    grouped = (table["library_id"] == "") & (table["equivalence_group"] != "")
    combined = table["library_basis"] == "combination"
    unmapped = table[~mapped & ~grouped & ~combined]
    lines += ["", f"items: {int(mapped.sum())} rows reach a library identifier, {int(grouped.sum())} an equivalence group only, {int(combined.sum())} are combinations, "
                  f"{len(unmapped)} reach neither and keep their own identifier",
              f"  distinct unmapped identifiers: {unmapped['unmapped_id'].nunique()}"]
    for name, n in Counter(unmapped["unmapped_id"]).most_common(10):
        lines.append(f"    {n:4d}  " + name.encode("ascii", "backslashreplace").decode("ascii"))      # a Greek letter must not stop the report on a terminal that is not UTF-8
    lines.append(f"rows capped to a mention: {int((table['design_basis'] == DESIGN_BASIS_MENTION).sum())}")
    if preview is not None:
        lines += ["", "pairs of the graded rows alone that the builder would place (the curated rows are not included):"] + [f"  {v:6d}  {k}" for k, v in preview.items()]
    return "\n".join(lines)


def run(work: Path | str | None = None, mapper: Mapper | None = None) -> tuple[pd.DataFrame, Merge]:
    passes = load_passes(work)
    if not passes[1].present:
        raise SystemExit("the validated rows of pass 1 are not in the work folder: run validate_grades_v5.py --pass 1 first")
    merge = merge_passes(passes)
    return build_table(merge, mapper), merge


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true", help=f"write {GRADED_NAME} (the default is a dry run that prints counts)")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT, help="the file to write with --write (default: evidence/evidence_graded_v5.csv.gz of the package)")
    ap.add_argument("--work", type=Path, default=None, help="work folder (default: CDG_V5_WORK or ~/.cache/cdg_v5_work)")
    ap.add_argument("--allow-incomplete", action="store_true", help="write although records still wait for a grader or the validated rows are older than the grades")
    ap.add_argument("--preview", action="store_true", help="also say how many pairs the builder would place in each group (imports the table builder)")
    args = ap.parse_args(argv)
    table, merge = run(args.work)
    stale = stale_passes(args.work)
    print(format_report(table, merge, stale, preview_groups(table) if args.preview else None))
    if not args.write:
        return 0
    if (merge.n_pending or stale) and not args.allow_incomplete:
        print(f"\nnothing was written: {merge.n_pending} records still wait for a grader" + (f" and the validated rows of {', '.join(stale)} are older than the grades" if stale else "")
              + " (use --allow-incomplete only to write what is there)")
        return 1
    target = io_v5.write_csv(paths_v5.check_writable(args.out), table)
    print(f"\nwrote {len(table)} rows to {target.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
