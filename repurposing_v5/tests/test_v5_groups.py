"""From evidence rows to groups: typed negative evidence moves a pair to the avoid table, the negative type `conflicting` is a conflict by itself, the direction `mixed` counts as benefit
with a note, notes move nothing, evidence does not cross forms.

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


def test_the_negative_type_conflicting_puts_the_pair_in_the_conflict_state_by_itself_and_in_no_group():
    alone = [row("c", "case report or small series", negative="conflicting", level=4)]
    out = G.assign(alone)
    assert out["group1"] == [] and out["group2"] == [] and [(e["intervention_key"], e["reason_type"], e["record_ids"]) for e in out["avoid"]] == [("c", "conflicting evidence", "PMID:1")]
    state = G.classify(alone)
    assert state["state"] == "conflict" and state["reason_type"] == "conflicting evidence" and state["supporting"] == alone
    # whatever the other rows of the pair say, and whatever the design of the row that carries the type
    for others in ([row("c", "trial with results", level=5, records="NCT:7")], [row("c", "patient cells or disease model", level=3, records="PMID:3")], []):
        rows = [row("c", "mechanism only", direction="mixed", negative="conflicting", level=2, records="PMID:2"), *others]
        out = G.assign(rows)
        assert [e["reason_type"] for e in out["avoid"]] == ["conflicting evidence"] and out["group1"] == [] and out["group2"] == [], others
    # a pair of another item is untouched, and a row that is both typed and conflicting is counted once
    twice = [row("t", "case report or small series", direction="harm", negative="conflicting", records="PMID:4"), row("u", "case report or small series")]
    state = G.classify([twice[0]])
    assert state["state"] == "conflict" and state["supporting"] == [twice[0]], "one row, listed once"
    out = G.assign(twice)
    assert [e["intervention_key"] for e in out["avoid"]] == ["t"] and [e["intervention_key"] for e in out["group1"]] == ["u"]
    assert G.drop_predicted_that_are_avoided([{"gene": "GENE1", "form": "GENE1-CDG", "intervention_key": "c"}], G.assign(alone)["avoid"]) == [], "a conflict keeps the lead out of group 3"


def test_the_direction_mixed_counts_as_benefit_for_the_group_it_earns_and_the_row_carries_a_note():
    assert G.BENEFIT == ("benefit", "mixed") and G.MIXED_NOTE == "mixed results"
    rows = [row("a", "case report or small series", direction="mixed"), row("b", "patient cells or disease model", direction="mixed", level=3), row("c", "cohort of 5 or more", direction="mixed", scope=G.SYMPTOM),
            row("d", "mechanism only", direction="mixed", level=2), row("e", "review or hypothesis", direction="mixed", level=1), row("f", "trial with results", direction="no benefit", level=5)]
    out = G.assign(rows)
    assert [e["intervention_key"] for e in out["group1"]] == ["a"] and [e["intervention_key"] for e in out["group2"]] == ["b"] and [e["intervention_key"] for e in out["block4"]] == ["c"]
    assert [e["notes"] for e in out["group1"] + out["group2"] + out["block4"]] == ["mixed results"] * 3 and out["avoid"] == [], "mixed earns a group, with the note"
    # a pair with a benefit row and a mixed row is in the group of its best evidence, with the note; the note comes only from rows that the group rests on
    both = [row("p", "case report or small series", direction="benefit", level=4), row("p", "case report or small series", direction="mixed", level=4, records="PMID:2")]
    assert G.classify(both)["notes"] == ["mixed results"] and G.assign(both)["group1"][0]["record_ids"] == "PMID:1;PMID:2"
    unrelated = [row("q", "case report or small series", direction="benefit"), row("q", "mechanism only", direction="mixed", level=2)]
    assert G.classify(unrelated)["notes"] == [], "a mixed row that earns nothing adds no note"
    # the notes are sorted, and the note kinds of the spec stay what they were
    both_notes = [row("r", "case report or small series", direction="mixed", negative="non-response in some patients")]
    assert G.assign(both_notes)["group1"][0]["notes"] == "mixed results;non-response in some patients"
    # mixed counts as benefit, so with typed negative evidence it is a conflict and in no group
    typed = [row("s", "case report or small series", direction="mixed", negative="futility in a controlled trial")]
    state = G.classify(typed)
    assert state["state"] == "conflict" and G.assign(typed)["group1"] == []
    separate = [row("v", "case report or small series", direction="mixed"), row("v", "trial with results", direction="no benefit", negative="harm", level=5)]
    assert [e["reason_type"] for e in G.assign(separate)["avoid"]] == ["conflicting evidence"]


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


# ---------------------------------------------------------------------------------------------------------------------------------- the benefit that outweighs a harm
def test_a_pair_keeps_its_group_when_its_benefit_is_stronger_than_the_harm_and_cites_the_records_of_the_harm():
    benefit = [row("m", "guideline or consensus", level=5, records="PMID:10"), row("m", "cohort of 5 or more", level=5, records="PMID:11"), row("m", "case report or small series", level=4, records="PMID:12")]
    harm = [row("m", "case report or small series", direction="harm", negative="harm", level=4, records="PMID:13"),
            row("m", "patient cells or disease model", direction="harm", negative="harm", level=3, records="PMID:14")]
    out = G.assign(benefit + harm)
    assert [e["intervention_key"] for e in out["group1"]] == ["m"] and out["avoid"] == [] and out["group2"] == []
    entry = out["group1"][0]
    assert entry["e_level"] == 5 and G.OUTWEIGHED_NOTE in entry["notes"].split(";"), "the pair keeps its level, and the note says that harm was also reported"
    assert {"PMID:10", "PMID:11", "PMID:12", "PMID:13", "PMID:14"} == set(entry["record_ids"].split(";")), "the records of the harm are cited with the others"
    state = G.classify(benefit + harm)
    assert state["state"] == "group" and state["supporting"] == benefit and state["outweighed"] == harm, "the harm rows never raise the level or the design of the row"
    assert G.classify(benefit)["state"] == "group" and "outweighed" in G.classify(benefit) and G.classify(benefit)["outweighed"] == [] and G.OUTWEIGHED_NOTE not in G.classify(benefit)["notes"]


def test_a_harm_as_strong_as_the_benefit_or_stronger_still_makes_a_conflict():
    case = lambda **kw: row("x", "case report or small series", **kw)   # noqa: E731
    cases = {
        "equal strength, patients": [case(level=4), case(direction="harm", negative="harm", level=4, records="PMID:2")],
        "a controlled trial against a guideline": [row("x", "guideline or consensus", level=5), row("x", "trial with results", direction="no benefit", negative="futility in a controlled trial", level=4, records="NCT:3")],
        "a controlled trial against a cohort": [row("x", "cohort of 5 or more", level=5), row("x", "trial with results", direction="no benefit", negative="futility in a controlled trial", level=4, records="NCT:3")],
        "harm in patients against a result in a model": [row("x", "patient cells or disease model", level=3), case(direction="harm", negative="harm", level=4, records="PMID:2")],
        "harm in a model against a result in a model": [row("x", "patient cells or disease model", level=3), row("x", "patient cells or disease model", direction="harm", negative="harm", level=3, records="PMID:2")],
    }
    for name, rows in cases.items():
        out = G.assign(rows)
        assert out["group1"] == [] and out["group2"] == [] and [(e["intervention_key"], e["reason_type"]) for e in out["avoid"]] == [("x", "conflicting evidence")], name


def test_a_documented_reason_that_is_only_a_mechanism_does_not_outweigh_patients_but_a_negative_type_of_conflicting_always_does():
    reason = row("r", "mechanism only", direction="no benefit", negative="documented mechanistic reason", level=2, records="PMID:9")
    out = G.assign([row("r", "case report or small series", level=4, records="PMID:8"), reason])
    assert [e["intervention_key"] for e in out["group1"]] == ["r"] and G.OUTWEIGHED_NOTE in out["group1"][0]["notes"] and out["avoid"] == []
    out = G.assign([row("r", "guideline or consensus", level=5), row("r", "guideline or consensus", level=5, negative="conflicting", records="PMID:7")])
    assert out["group1"] == [] and [e["reason_type"] for e in out["avoid"]] == ["conflicting evidence"]
    assert G.DESIGN_STRENGTH["trial with results"] > G.DESIGN_STRENGTH["guideline or consensus"] == G.DESIGN_STRENGTH["cohort of 5 or more"] > G.DESIGN_STRENGTH["case report or small series"] > G.DESIGN_STRENGTH["patient cells or disease model"]
