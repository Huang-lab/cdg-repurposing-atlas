#!/usr/bin/env python3
"""From evidence rows to the groups of a CDG list (protocol sections 8 and 10), as a pure function that the table builder calls.

An evidence row is one (record, intervention) extraction for a gene and a disease form, with the fields of the evidence table: `design`, `direction`, `outcome_kind`,
`scope`, `negative_evidence_type`, `e_level` (0 to 5) and the record identifiers. Rows of one gene, form and intervention are pooled:
- group 1: used in patients with this condition (a guideline, a trial with results, a cohort of 5 or more, or a case report or small series), aimed at the cause, with
  benefit reported, and no typed negative evidence;
- group 2: worked in a laboratory model of this condition (patient cells or a disease model), aimed at the cause, benefit reported, and no typed negative evidence;
- block 4: aimed at a symptom, reported in genotyped patients with benefit;
- the direction `mixed` counts as benefit for the group that it earns, and the row then carries the note `mixed results`;
- tried or avoid: only harm, futility in a controlled trial and a documented mechanistic reason (typed negative evidence); where such a row meets a benefit row of the
  same pair and its design is at least as strong as the best design of the benefit that the pair would earn, the pair is a conflict, which is its own state, is in the
  tried-or-avoid table as `conflicting evidence` and is in no group; where the benefit is the stronger evidence (a cohort or a guideline against one case report of harm, patient
  reports against a result in a model) the pair keeps its group, carries the note `harm or no benefit also reported`, and cites the records of the negative rows;
  the negative type `conflicting` is a conflict by itself, whatever the other rows of the pair say;
- notes only: non-response in some patients and no effect on one organ stay notes on the row and move nothing.
Evidence does not cross disease forms: rows of another form never support a pair. A class rule never deletes an evidence row: the safety grade is applied elsewhere and
only to predicted rows. Predicted rows that match a tried-or-avoid pair of the same gene and form are dropped from group 3.
"""
from __future__ import annotations

from collections import defaultdict

PATIENT_DESIGNS = ("guideline or consensus", "trial with results", "cohort of 5 or more", "case report or small series")
MODEL_DESIGNS = ("patient cells or disease model",)
AVOID_KINDS = ("harm", "futility in a controlled trial", "documented mechanistic reason")
NOTE_KINDS = ("non-response in some patients", "no effect on one organ")
CAUSE = "aimed at the cause"
SYMPTOM = "aimed at a symptom in genotyped patients"
CONFLICTING = "conflicting"              # a negative type that puts the pair in the conflict state by itself
MIXED = "mixed"                          # a direction that counts as benefit for the group that it earns
MIXED_NOTE = "mixed results"             # the note that such a row carries
OUTWEIGHED_NOTE = "harm or no benefit also reported"   # the note of a pair that keeps its group because its benefit is the stronger evidence
# how much a design shows when two rows of one pair point in opposite directions: a trial with results is the strongest, then a cohort or a guideline, then a report of patients, then a model
DESIGN_STRENGTH = {"trial with results": 5, "cohort of 5 or more": 4, "guideline or consensus": 4, "case report or small series": 3, "patient cells or disease model": 2,
                   "mechanism only": 1, "review or hypothesis": 1, "trial without results": 1}
BENEFIT = ("benefit", MIXED)


def _level(row: dict) -> int:
    value = str(row.get("e_level", "") or "0").upper().lstrip("E")
    return int(value) if value.isdigit() else 0


def _strength(row: dict) -> int:
    return DESIGN_STRENGTH.get(row.get("design", ""), 0)


def _key(row: dict) -> tuple[str, str, str]:
    return (row["gene"], row["form"], row["intervention_key"])


def pool(rows: list[dict]) -> dict[tuple[str, str, str], list[dict]]:
    pooled: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for row in rows:
        pooled[_key(row)].append(row)
    return pooled


def _once(rows: list[dict]) -> list[dict]:
    """The rows in their order, each row once (a row can be typed and a benefit at the same time)."""
    seen: set[int] = set()
    return [r for r in rows if not (id(r) in seen or seen.add(id(r)))]


def classify(pair_rows: list[dict]) -> dict:
    """The state of one gene, form and intervention: its group (1, 2 or 4), `avoid` with its reason, `conflict`, or `none`, with the evidence it rests on.

    The notes of the state are the note kinds of its rows, and `mixed results` when a row that the state rests on has the direction `mixed`."""
    typed = [r for r in pair_rows if r.get("negative_evidence_type") in AVOID_KINDS or r.get("direction") == "harm"]
    conflicting = [r for r in pair_rows if r.get("negative_evidence_type") == CONFLICTING]
    notes = {r["negative_evidence_type"] for r in pair_rows if r.get("negative_evidence_type") in NOTE_KINDS}
    patient = [r for r in pair_rows if r.get("design") in PATIENT_DESIGNS and r.get("scope") == CAUSE and r.get("direction") in BENEFIT]
    model = [r for r in pair_rows if r.get("design") in MODEL_DESIGNS and r.get("scope") == CAUSE and r.get("direction") in BENEFIT]
    symptom = [r for r in pair_rows if r.get("design") in PATIENT_DESIGNS and r.get("scope") == SYMPTOM and r.get("direction") in BENEFIT]
    benefit_rows = patient + model + symptom

    earned = next((rows for rows in (patient, model, symptom) if rows), [])      # the rows of the group that the pair would earn
    outweighed = bool(typed and earned) and max(_strength(r) for r in typed) < max(_strength(r) for r in earned)

    def result(state: dict) -> dict:
        mixed = {MIXED_NOTE} if any(r.get("direction") == MIXED for r in state["supporting"]) else set()
        return {**state, "notes": sorted(notes | mixed | ({OUTWEIGHED_NOTE} if state.get("outweighed") else set()))}
    if conflicting or (typed and benefit_rows and not outweighed):
        return result({"state": "conflict", "reason_type": "conflicting evidence", "supporting": _once(conflicting + typed + benefit_rows)})
    if typed and not outweighed:
        kinds = [r.get("negative_evidence_type") for r in typed if r.get("negative_evidence_type") in AVOID_KINDS] or ["harm"]
        reason = sorted(set(kinds), key=AVOID_KINDS.index)[0]
        return result({"state": "avoid", "reason_type": reason, "supporting": typed})
    for group, supporting in ((1, patient), (2, model), (4, symptom)):
        if supporting:
            return result({"state": "group", "group": group, "supporting": supporting, "e_level": max(_level(r) for r in supporting), "outweighed": typed if outweighed else []})
    return result({"state": "none", "supporting": []})


def assign(rows: list[dict]) -> dict[str, list[dict]]:
    """Pool the rows and return, for every gene, form and intervention, the group lists and the tried-or-avoid entries."""
    out: dict[str, list[dict]] = {"group1": [], "group2": [], "block4": [], "avoid": []}
    for key, pair_rows in sorted(pool(rows).items()):
        state = classify(pair_rows)
        record_ids = sorted({rid for r in [*state["supporting"], *state.get("outweighed", [])] for rid in str(r.get("record_ids", "")).split(";") if rid})
        entry = {"gene": key[0], "form": key[1], "intervention_key": key[2], "record_ids": ";".join(record_ids), "notes": ";".join(state["notes"]),
                 "intervention": next((r.get("intervention", key[2]) for r in pair_rows), key[2])}
        if state["state"] == "group":
            entry["e_level"] = state["e_level"]
            entry["design"] = min((r["design"] for r in state["supporting"]), key=lambda d: (PATIENT_DESIGNS + MODEL_DESIGNS).index(d) if d in PATIENT_DESIGNS + MODEL_DESIGNS else 99)
            out[{1: "group1", 2: "group2", 4: "block4"}[state["group"]]].append(entry)
        elif state["state"] in ("avoid", "conflict"):
            entry["reason_type"] = state["reason_type"]
            out["avoid"].append(entry)
    return out


def drop_predicted_that_are_avoided(predicted: list[dict], avoid: list[dict]) -> list[dict]:
    """Predicted rows of a gene and form whose intervention is a tried-or-avoid pair of that gene and form (or a conflict) never reach group 3."""
    avoided = {(a["gene"], a["form"], a["intervention_key"]) for a in avoid}
    return [p for p in predicted if (p["gene"], p["form"], p["intervention_key"]) not in avoided]
