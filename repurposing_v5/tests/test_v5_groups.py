"""From evidence rows to groups: typed negative evidence moves a pair to the avoid table, notes move nothing, evidence does not cross forms.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import sys
from pathlib import Path

V5 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(V5 / "atlas_v5"))
import groups_v5 as G  # noqa: E402


def row(item, design, direction="benefit", scope=G.CAUSE, negative="none", level=4, gene="GENE1", form="GENE1-CDG", records="PMID:1"):
    return {"gene": gene, "form": form, "intervention_key": item, "intervention": item, "design": design, "direction": direction, "scope": scope,
            "negative_evidence_type": negative, "e_level": f"E{level}", "record_ids": records}


def test_a_pair_goes_to_the_group_that_its_best_evidence_earns():
    rows = [row("a", "case report or small series", level=4), row("b", "patient cells or disease model", level=3), row("c", "cohort of 5 or more", scope=G.SYMPTOM, level=4),
            row("d", "mechanism only", level=2), row("e", "review or hypothesis", level=1), row("f", "trial with results", direction="no benefit", level=5)]
    out = G.assign(rows)
    assert [e["intervention_key"] for e in out["group1"]] == ["a"] and [e["intervention_key"] for e in out["group2"]] == ["b"] and [e["intervention_key"] for e in out["block4"]] == ["c"]
    assert out["avoid"] == [], "mechanism only, a review and a trial without benefit put nothing in a group and nothing in the avoid table"


def test_a_pair_with_patient_and_model_evidence_is_group_1_with_the_strongest_level():
    rows = [row("a", "patient cells or disease model", level=3, records="PMID:5"), row("a", "case report or small series", level=4, records="PMID:2"), row("a", "trial with results", level=5, records="NCT:9")]
    out = G.assign(rows)
    assert len(out["group1"]) == 1 and out["group1"][0]["e_level"] == 5 and out["group1"][0]["record_ids"] == "NCT:9;PMID:2"
    assert out["group1"][0]["design"] == "trial with results" and out["group2"] == []


def test_only_harm_futility_and_a_mechanistic_reason_move_a_pair_to_the_avoid_table_and_notes_move_nothing():
    rows = [row("h", "case report or small series", direction="harm", negative="harm"), row("f", "trial with results", direction="no benefit", negative="futility in a controlled trial"),
            row("m", "mechanism only", direction="no benefit", negative="documented mechanistic reason"),
            row("n", "case report or small series", negative="non-response in some patients"), row("o", "cohort of 5 or more", negative="no effect on one organ")]
    out = G.assign(rows)
    assert {(e["intervention_key"], e["reason_type"]) for e in out["avoid"]} == {("h", "harm"), ("f", "futility in a controlled trial"), ("m", "documented mechanistic reason")}
    assert {e["intervention_key"] for e in out["group1"]} == {"n", "o"}, "non-response in some patients and no effect on one organ keep the pair in its group"
    assert {e["intervention_key"]: e["notes"] for e in out["group1"]} == {"n": "non-response in some patients", "o": "no effect on one organ"}


def test_a_conflict_is_its_own_state_in_the_avoid_table_and_in_no_group():
    rows = [row("x", "case report or small series", level=4), row("x", "trial with results", direction="no benefit", negative="futility in a controlled trial", level=5)]
    out = G.assign(rows)
    assert out["group1"] == [] and [(e["intervention_key"], e["reason_type"]) for e in out["avoid"]] == [("x", "conflicting evidence")]


def test_evidence_does_not_cross_disease_forms():
    rows = [row("e", "case report or small series", gene="G", form="G-CDG (recessive)"), row("e", "case report or small series", direction="harm", negative="harm", gene="G", form="G-related (dominant)")]
    out = G.assign(rows)
    assert [(e["form"], e["intervention_key"]) for e in out["group1"]] == [("G-CDG (recessive)", "e")]
    assert [(e["form"], e["reason_type"]) for e in out["avoid"]] == [("G-related (dominant)", "harm")], "harm in one form neither blocks nor supports the other"


def test_predicted_rows_that_are_avoided_for_the_same_gene_and_form_never_reach_group_3():
    avoid = [{"gene": "G", "form": "F", "intervention_key": "galactose", "reason_type": "documented mechanistic reason"}]
    predicted = [{"gene": "G", "form": "F", "intervention_key": "galactose"}, {"gene": "G", "form": "F", "intervention_key": "x"}, {"gene": "G", "form": "OTHER", "intervention_key": "galactose"}]
    kept = G.drop_predicted_that_are_avoided(predicted, avoid)
    assert [(p["form"], p["intervention_key"]) for p in kept] == [("F", "x"), ("OTHER", "galactose")]
