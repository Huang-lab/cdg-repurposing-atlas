"""The order of a CDG list: evidence first, the safety grade inside the predicted group only, and the rows that leave the main list.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import sys
from pathlib import Path

V5 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(V5 / "atlas_v5"))
import ordering_v5 as O  # noqa: E402


def row(name, group, **kw):
    base = {"name": name, "group": group, "evidence_level": 0, "design": "none", "k1_score": 0.0, "safety_grade": "", "boxed_warning": False, "organ_match": False}
    return {**base, **kw}


def test_evidence_groups_are_ordered_by_level_then_design_then_score_then_name():
    rows = [row("b", 1, evidence_level=4, design="case report or small series", k1_score=0.9), row("a", 1, evidence_level=5, design="trial with results", k1_score=0.1),
            row("c", 1, evidence_level=4, design="cohort of 5 or more", k1_score=0.1), row("d", 1, evidence_level=4, design="cohort of 5 or more", k1_score=0.1),
            row("e", 1, evidence_level=4, design="cohort of 5 or more", k1_score=0.8)]
    assert [r["name"] for r in O.order_list(rows)] == ["a", "e", "c", "d", "b"]


def test_the_safety_grade_orders_only_the_predicted_group_and_never_the_evidence_groups():
    evidence = [row("manganese", 1, evidence_level=4, design="case report or small series", safety_grade="S3"), row("nothing", 1, evidence_level=3, design="patient cells or disease model", safety_grade="S1")]
    assert [r["name"] for r in O.order_list(evidence)] == ["manganese", "nothing"], "a grade never lifts or lowers an evidence row"
    predicted = [row("c", 3, safety_grade="S3", k1_score=0.9), row("a", 3, safety_grade="S2", k1_score=0.1), row("b", 3, safety_grade="S1", k1_score=0.05), row("d", 3, k1_score=0.99)]
    assert [r["name"] for r in O.order_list(predicted)] == ["b", "a", "c", "d"], "S1 and S2 before S3, and a missing grade last, whatever the score"
    tie = [row("z", 3, safety_grade="S1", k1_score=0.3), row("y", 3, safety_grade="S1", k1_score=0.3), row("x", 3, safety_grade="S1", k1_score=0.4)]
    assert [r["name"] for r in O.order_list(tie)] == ["x", "y", "z"]


def test_the_groups_come_in_order_and_the_symptom_block_is_last():
    rows = [row("s", 4, evidence_level=4), row("p", 3, safety_grade="S1"), row("m", 2, evidence_level=3), row("c", 1, evidence_level=2)]
    assert [r["name"] for r in O.order_list(rows)] == ["c", "m", "p", "s"]
    assert O.GROUP_NAMES[4].endswith("(separate block)")


def test_only_a_predicted_row_with_a_boxed_warning_and_a_matching_organ_flag_leaves_the_main_list():
    leaving = row("x", 3, boxed_warning=True, organ_match=True)
    assert O.leaves_main_list(leaving)
    for stays in (row("a", 3, boxed_warning=True), row("b", 3, organ_match=True), row("c", 1, boxed_warning=True, organ_match=True), row("d", 2, boxed_warning=True, organ_match=True)):
        assert not O.leaves_main_list(stays), stays["name"]
    assert [r["name"] for r in O.order_list([leaving, row("y", 3)])] == ["y"]


def test_the_design_words_are_those_of_the_consolidation_and_the_rubric():
    assert O.DESIGN_STRENGTH[0] == "guideline or consensus" and O.DESIGN_STRENGTH[-1] == "none" and len(set(O.DESIGN_STRENGTH)) == 9
    assert O.design_rank("trial with results") < O.design_rank("cohort of 5 or more") < O.design_rank("mechanism only") < O.design_rank("unknown design")
    assert O.design_rank("case report or small series") < O.design_rank("trial without results") < O.design_rank("patient cells or disease model"), \
        "a registered trial without results is E4 like a case report, and is weaker than one with reported outcomes"
