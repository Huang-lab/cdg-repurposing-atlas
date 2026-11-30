#!/usr/bin/env python3
"""The order of a CDG list and what leaves it (protocol section 10), as code that the freeze hashes, so that what block D tests is what the lists show.

For each gene and disease form there are three groups in this order, and a separate block:
1. group 1: used in patients with this condition, aimed at its cause, with benefit reported and no typed negative evidence;
2. group 2: worked in a laboratory model of this condition;
3. group 3: predicted, by a rule above the bar of section 4.6 or by donor loading of transporters;
4. a separate block for treatments aimed at a symptom, reported in genotyped patients.
Inside groups 1 and 2 the order is the evidence level, then the study design, then the K1 score, then the name.
Inside group 3 the order is the safety grade (S1 and S2 before S3), then the K1 score of the frozen model that block D tested, then the name.
The grade never reorders groups 1 and 2. A predicted row with a boxed warning and a matching organ flag leaves the main list.
Rows are dictionaries so that this module needs no other module: the keys are `group`, `evidence_level` (0 to 5), `design`, `k1_score`, `name`, `safety_grade`,
`boxed_warning` and `organ_match`.
"""
from __future__ import annotations

# strongest first; the words are those of the consolidation of the version 3 records and of the rubric of the literature check
DESIGN_STRENGTH = (
    "guideline or consensus", "trial with results", "cohort of 5 or more", "case report or small series", "trial without results", "patient cells or disease model",
    "mechanism only", "review or hypothesis", "none",
)
GRADE_RANK = {"S1": 0, "S2": 1, "S3": 2, "S4": 3, "": 4}   # a row with no grade sorts last, because a missing grade is caution and never "no warning"
GROUP_NAMES = {1: "used in patients, aimed at the cause", 2: "worked in a laboratory model", 3: "predicted", 4: "symptom-directed (separate block)"}


def design_rank(design: str) -> int:
    return DESIGN_STRENGTH.index(design) if design in DESIGN_STRENGTH else len(DESIGN_STRENGTH)


def leaves_main_list(row: dict) -> bool:
    """A predicted row with a boxed warning and a matching organ flag leaves the main list; no evidence row ever leaves because of its grade."""
    return int(row["group"]) == 3 and bool(row.get("boxed_warning")) and bool(row.get("organ_match"))


def sort_key(row: dict) -> tuple:
    """The key that orders the rows of one group of one list."""
    group = int(row["group"])
    name = str(row["name"]).lower()
    if group in (1, 2, 4):
        return (-int(row.get("evidence_level") or 0), design_rank(row.get("design", "")), -float(row.get("k1_score") or 0.0), name)
    return (GRADE_RANK.get(row.get("safety_grade", ""), GRADE_RANK[""]), -float(row.get("k1_score") or 0.0), name)


def order_list(rows: list[dict]) -> list[dict]:
    """The rows of one gene and form in list order: groups 1, 2 and 3, then the symptom block; rows that leave the main list are removed."""
    kept = [r for r in rows if not leaves_main_list(r)]
    return sorted(kept, key=lambda r: (int(r["group"]), sort_key(r)))
