"""Tests of the merge of the three grading passes into the graded harvest (`evidence/grading/merge_graded_v5.py`, notes in `MERGE_NOTES_V5.md`).

No network and no model.  The rules are tested on validated rows that the tests write by hand (all three passes), the whole chain (packets, grades, validator, assignments of passes 2 and 3,
merge) on a small synthetic world in a temporary work folder, and, when the validated rows of pass 1 are in the work folder, on the real rows (the quote of every row must be found in its packet).
Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_merge_graded.py
"""
from __future__ import annotations

import gzip
import json
import os
import re
import sys
import time
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
GRADING = V5 / "evidence" / "grading"
ATLAS = V5 / "atlas_v5"
for _folder in (V5 / "shared", GRADING, V5 / "evidence"):
    sys.path.insert(0, str(_folder))

import build_packets_v5 as B  # noqa: E402
import consolidate_v3_records_v5 as C  # noqa: E402
import io_v5  # noqa: E402
import make_assignments_v5 as MA  # noqa: E402
import merge_graded_v5 as M  # noqa: E402
import paths_v5  # noqa: E402
import schema_v5 as S  # noqa: E402
import validate_grades_v5 as V  # noqa: E402

EM_DASH = chr(0x2014)
MACHINE_PATH_MARKERS = ("/" "Users" "/", "/" "home" "/", "C:" "\\" "Users")
NOTES = GRADING / "MERGE_NOTES_V5.md"
MODULE = GRADING / "merge_graded_v5.py"
TASK = ("MPI", "MPI-CDG", "PMID:101")
REAL_ROWS = paths_v5.work_dir() / "grading" / "validated" / "rows_pass1.jsonl.gz"
REAL_PACKETS = paths_v5.work_dir() / "grading" / "packets" / "pass1"
needs_real_rows = pytest.mark.skipif(not (REAL_ROWS.exists() and (REAL_PACKETS / "P1-0001.jsonl.gz").exists()),
                                     reason="the validated rows of pass 1 and the packets are not in the work folder (run validate_grades_v5.py --pass 1)")


@pytest.fixture(scope="module")
def mapper() -> M.Mapper:
    return M.Mapper()


@pytest.fixture()
def work(tmp_path, monkeypatch):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    (tmp_path / "work").mkdir()
    return tmp_path / "work"


# ---------------------------------------------------------------------------------------------
# validated rows and records, written by hand in the format of `validate_grades_v5.py`
# ---------------------------------------------------------------------------------------------
def vrow(intervention="olverate", pass_no=1, line=1, task=TASK, design="case report or small series", direction="benefit", outcome="clinical", n=2, negative="none", scope="cause",
         kind="nutrient", status="ok", reasons=(), quote="We treated patients with olverate.", quote_match="exact", contra="none", variants="", level=None, batch=None) -> dict:
    claimed = level or S.e_level_from(design, direction, outcome)
    final = claimed if status == "ok" else S.E_LEVELS[min(S.level_number(claimed), 1)]
    return {"gene": task[0], "form": task[1], "record_id": task[2], "intervention": intervention, "kind": kind, "scope": scope, "design": design, "direction": direction, "outcome_kind": outcome,
            "n_treated": n, "variants_concerned": variants, "negative_evidence_type": negative, "e_level": claimed, "e_level_final": final, "contra_evidence": contra, "quote": quote,
            "quote_match": quote_match, "status": status, "fail_reasons": list(reasons), "warnings": [], "batch_id": batch or f"P{pass_no}-0001", "pass": pass_no, "line": line, "source": "pubmed",
            "negative_final": status == "ok" and S.is_negative_row({"direction": direction, "negative_evidence_type": negative})}


def rec_line(task, rows, pass_no, reviewed=True) -> dict:
    claimed = max((r["e_level"] for r in rows), key=S.level_number, default="E0")
    negative = any(S.is_negative_row({"direction": r["direction"], "negative_evidence_type": r["negative_evidence_type"]}) for r in rows)
    return {"batch_id": f"P{pass_no}-0001", "gene": task[0], "form": task[1], "record_id": task[2], "reviewed": str(reviewed), "status": "rows" if rows else ("none" if reviewed else "unreviewed"),
            "n_rows_ok": str(sum(r["status"] == "ok" for r in rows)), "n_rows_demoted": str(sum(r["status"] == "demoted" for r in rows)), "n_rows_dropped": "0", "max_claimed_level": claimed,
            "max_final_level": max((r["e_level_final"] for r in rows), key=S.level_number, default="E0"), "any_negative_claimed": str(negative), "any_negative_final": str(negative)}


def passes_for(p1, p2=None, p3=None, task=TASK) -> dict:
    """The three passes for one record: the rows of a pass that is None were not made (pass 2 and 3), and the rows of a pass that is [] were read and gave no row.

    A record goes to a second grader when pass 1 claims E3 or more, or any negative evidence, so a test of the later passes needs such a row in pass 1."""
    out = {n: M.PassData(n) for n in (1, 2, 3)}
    for n, rows in ((1, p1), (2, p2), (3, p3)):
        if rows is not None:
            out[n].present = True
            out[n].records[task] = rec_line(task, rows, n)
            out[n].rows[task] = list(rows)
    return out


def combine(*worlds) -> dict:
    out = {n: M.PassData(n) for n in (1, 2, 3)}
    for world in worlds:
        for n in (1, 2, 3):
            out[n].present = out[n].present or world[n].present
            out[n].records.update(world[n].records)
            out[n].rows.update(world[n].rows)
    return out


def settle_one(p1, p2=None, p3=None) -> M.Chosen:
    merge = M.merge_passes(passes_for(p1, p2, p3))
    assert len(merge.chosen) == 1 and not merge.n_pending, [(c.provenance, c.row["intervention"]) for c in merge.chosen] or merge.pending
    return merge.chosen[0]


def by_name(merge: M.Merge) -> dict[str, M.Chosen]:
    return {c.row["intervention"]: c for c in merge.chosen}


def is_mention(c: M.Chosen) -> bool:
    row = c.row
    return (row["design"], row["direction"], row["outcome_kind"], row["negative"], row["n_treated"], row["variants"], row["contra"], row["level"]) == ("review or hypothesis", "not stated", "none", "none", None, "", "none", "E1")


# ---------------------------------------------------------------------------------------------
# which rows count
# ---------------------------------------------------------------------------------------------
def test_a_record_that_no_claim_sent_on_is_taken_as_pass_1_wrote_it():
    rows = [vrow("olverate", design="mechanism only", direction="not stated", outcome="none", n=None), vrow("zork", line=2, design="review or hypothesis", direction="not stated", outcome="none", n=None)]
    merge = M.merge_passes(passes_for(rows))
    assert [(c.provenance, c.row["design"], c.row["level"], c.row["pass"]) for c in merge.chosen] == [(M.P_ONLY1, "mechanism only", "E2", 1), (M.P_ONLY1, "review or hypothesis", "E1", 1)]
    assert not merge.n_pending and merge.stats["records settled by pass 1 alone"] == 1 and merge.stats["records sent to a second grader"] == 0


def test_a_no_intervention_line_never_becomes_a_row_and_an_unread_record_is_not_one_without_an_intervention():
    merge = M.merge_passes(passes_for([]))
    assert merge.chosen == [] and merge.units == {("MPI", "MPI-CDG"): {"records": 1, "pending": 0}} and not merge.n_pending
    passes = passes_for([])
    passes[1].records[TASK]["reviewed"] = "False"
    merge = M.merge_passes(passes)
    assert merge.chosen == [] and merge.pending[1] == [TASK] and merge.units[("MPI", "MPI-CDG")] == {"records": 1, "pending": 1}, "a record that nobody read is waiting"


def test_a_record_whose_rows_were_all_dropped_gives_no_row_and_is_counted():
    passes = passes_for([])
    passes[1].records[TASK]["status"] = "dropped_only"
    merge = M.merge_passes(passes)
    assert merge.chosen == [] and merge.dropped_only == {1: 1, 2: 0, 3: 0} and not merge.n_pending
    table = M.table_rows([], None)
    text = M.format_report(table, merge, [])
    assert "records whose every row the validator dropped (they give no row; see rejected_pass<N>.jsonl.gz): pass 1: 1" in text
    assert "dropped" not in M.format_report(table, M.merge_passes(passes_for([])), [])


def test_the_report_is_plain_ascii_even_for_a_name_with_a_greek_letter(mapper):
    table = table_of([vrow("\u03b2-galactosidase", kind="biologic")], mapper)
    assert table.iloc[0]["item_key"] == "name:\u03b2-galactosidase"
    text = M.format_report(table, M.merge_passes(passes_for([vrow("\u03b2-galactosidase", kind="biologic")], [vrow("\u03b2-galactosidase", pass_no=2, kind="biologic")])), [])
    assert text.isascii() and "name:\\u03b2-galactosidase" in text


def test_the_final_level_is_used_and_never_the_claimed_one():
    passes = passes_for([vrow(design="mechanism only", direction="not stated", outcome="none", n=None)])
    passes[1].rows[TASK][0]["e_level"] = "E5"            # a claimed level that the row did not keep
    assert M.merge_passes(passes).chosen[0].row["level"] == "E2"
    row = vrow(design="trial with results", direction="benefit", outcome="clinical", status="demoted", reasons=["cohort_n_below_5"])
    assert row["e_level"] == "E5" and row["e_level_final"] == "E1"
    assert M.effective(row)["level"] == "E1" and M.effective(row)["claimed"] == "E5"


def test_a_demoted_row_is_a_mention_at_most_and_carries_no_negative_evidence():
    row = vrow(intervention="zork", direction="harm", negative="harm", contra="strong", n=3, variants="p.Arg1Cys", status="demoted", reasons=["quote_not_found"], quote="not in the record", quote_match="")
    e = M.effective(row)
    assert is_mention(M.Chosen(e, M.P_ONLY1, []))
    assert e["why"] == "demoted by the hard checks (quote_not_found)" and e["written"] == {"design": "case report or small series", "direction": "harm", "outcome_kind": "clinical", "negative": "harm", "level": "E4"}
    assert e["quote"] == "", "a quote that the check refused is not carried"
    kept = M.effective(vrow(status="demoted", reasons=["cohort_n_below_5"], design="cohort of 5 or more", n=3))
    assert kept["design"] == "review or hypothesis" and kept["quote"] == "We treated patients with olverate.", "a quote that passed its checks is still a quote of the record"
    zero = M.effective(vrow(design="none", direction="not stated", outcome="none", n=None, status="demoted", reasons=["quote_missing"], quote="", quote_match="", level="E0"))
    assert zero["level"] == "E0" and zero["design"] == "none", "a mention is E1 at most, and a row that was E0 stays E0"
    chosen = settle_one([vrow(design="mechanism only", direction="not stated", outcome="none", n=None, status="demoted", reasons=["quote_not_found"], quote_match="")])
    assert chosen.provenance == M.P_ONLY1 and is_mention(chosen), "a demoted row that claimed nothing high is taken as pass 1 wrote it, as a mention"


def test_a_demoted_row_that_claimed_a_lot_still_sends_its_record_to_a_second_grader_and_two_demoted_rows_agree_as_mentions():
    first = vrow(design="trial with results", direction="benefit", n=12, status="demoted", reasons=["quote_not_found"], quote_match="")
    second = vrow(pass_no=2, design="trial with results", direction="benefit", n=12, status="demoted", reasons=["quote_not_found"], quote_match="")
    assert M.merge_passes(passes_for([first])).pending[2] == [TASK]
    chosen = settle_one([first], [second])
    assert chosen.provenance == M.P_AGREE and is_mention(chosen) and chosen.row["written"]["level"] == "E5"


def test_a_row_that_passed_every_check_keeps_its_negative_evidence():
    row = vrow(design="trial with results", direction="no benefit", outcome="clinical", n=12, negative="futility in a controlled trial", contra="strong")
    chosen = settle_one([row], [dict(row, **{"pass": 2, "batch_id": "P2-0001"})])
    assert (chosen.row["design"], chosen.row["direction"], chosen.row["negative"], chosen.row["contra"], chosen.row["n_treated"], chosen.row["level"]) == (
        "trial with results", "no benefit", "futility in a controlled trial", "strong", 12, "E4")
    assert not chosen.row["mention"]


# ---------------------------------------------------------------------------------------------
# combining the passes
# ---------------------------------------------------------------------------------------------
def test_two_passes_that_agree_give_the_row_of_pass_1_and_say_so():
    first = vrow(line=3, quote="We treated patients with olverate (first).")
    second = vrow(pass_no=2, line=5, quote="We treated patients with olverate (second).")
    chosen = settle_one([first], [second])
    assert chosen.provenance == M.P_AGREE == "graded pass 1+2 agree" and chosen.row["pass"] == 1 and chosen.row["quote"].endswith("(first).")
    assert chosen.involved == ["P1-0001:3", "P2-0001:5"]


def test_the_same_intervention_under_other_names_is_one_group_and_a_combination_is_its_own():
    chosen = settle_one([vrow("olverate; Olv")], [vrow("L-olverate", pass_no=2)])
    assert chosen.provenance == M.P_AGREE, "the two names share olverate"
    combo = vrow("olverate plus zork", quote="olverate plus zork helped")
    merge = M.merge_passes(passes_for([combo], [dict(combo, **{"pass": 2, "batch_id": "P2-0001"}), vrow("olverate", pass_no=2, line=2)], []))
    got = by_name(merge)
    assert sorted(got) == ["olverate", "olverate plus zork"], "a combination and its part are two groups"
    assert got["olverate plus zork"].provenance == M.P_AGREE
    assert got["olverate"].provenance == M.P_ALONE.format(2) and is_mention(got["olverate"]), "the part that only pass 2 wrote, and that pass 3 did not confirm, is a mention"


def test_levels_one_apart_take_the_lower_level_with_its_own_design_and_ignore_pass_3():
    trial = vrow(design="trial with results", n=12, quote="Twelve patients received olverate.")
    series = vrow(pass_no=2, design="case report or small series", n=3, quote="Three patients received olverate.")
    assert (trial["e_level_final"], series["e_level_final"]) == ("E5", "E4")
    assert MA.compare_row_sets([trial], [series]) == ["e_level"], "the notes of the grading send such a record to a third grader"
    chosen = settle_one([trial], [series], [vrow(pass_no=3, design="trial with results", n=12)])
    assert chosen.provenance == M.P_AGREE_LOWER and chosen.row["pass"] == 2 and chosen.row["design"] == "case report or small series" and chosen.row["level"] == "E4" and chosen.row["n_treated"] == 3
    assert chosen.involved == ["P2-0001:1", "P1-0001:1"]
    lower_first = settle_one([vrow(design="case report or small series", n=3)], [vrow(pass_no=2, design="trial with results", n=12)], [])
    assert lower_first.provenance == M.P_AGREE_LOWER and lower_first.row["pass"] == 1 and lower_first.row["level"] == "E4"
    assert M.AGREE_MAX_LEVEL_GAP == 1


def test_levels_two_apart_are_a_disagreement_and_a_row_of_pass_3_that_both_support_is_taken():
    trial = vrow(design="trial with results", n=12)
    model = vrow(pass_no=2, design="patient cells or disease model", outcome="cellular", n=None)
    assert (trial["e_level_final"], model["e_level_final"]) == ("E5", "E3")
    third = vrow(pass_no=3, line=7, design="case report or small series", n=2)
    chosen = settle_one([trial], [model], [third])
    assert chosen.provenance == "graded pass 3 supported by pass 1+2" and chosen.row["pass"] == 3 and chosen.row["level"] == "E4" and chosen.row["design"] == "case report or small series"
    assert chosen.involved[0] == "P3-0001:7"


def test_a_different_direction_goes_to_pass_3_and_the_row_of_pass_3_is_taken_when_one_pass_supports_it():
    benefit = vrow(direction="benefit")
    none = vrow(pass_no=2, direction="no benefit")
    assert MA.compare_row_sets([benefit], [none]) == ["direction"]
    chosen = settle_one([benefit], [none], [vrow(pass_no=3, direction="no benefit", line=4)])
    assert chosen.provenance == "graded pass 3 supported by pass 2" and chosen.row["direction"] == "no benefit" and chosen.row["pass"] == 3
    chosen = settle_one([benefit], [none], [vrow(pass_no=3, direction="benefit", line=4)])
    assert chosen.provenance == "graded pass 3 supported by pass 1" and chosen.row["direction"] == "benefit"
    typed = settle_one([vrow(direction="no benefit", negative="futility in a controlled trial", design="trial with results")], [vrow(pass_no=2, direction="no benefit", design="trial with results")],
                       [vrow(pass_no=3, direction="no benefit", negative="futility in a controlled trial", design="trial with results")])
    assert typed.provenance == "graded pass 3 supported by pass 1" and typed.row["negative"] == "futility in a controlled trial", "another type of negative evidence is a disagreement"


def test_a_row_of_pass_3_that_no_other_pass_supports_is_a_mention():
    harm = vrow(pass_no=3, direction="harm", negative="harm", contra="strong", line=2)
    chosen = settle_one([vrow(direction="benefit")], [], [harm])
    assert chosen.provenance == M.P_UNSUPPORTED3 and is_mention(chosen) and chosen.row["written"]["direction"] == "harm" and chosen.row["pass"] == 3
    merge = M.merge_passes(passes_for([vrow("zork", line=1)], [], [vrow("olverate", pass_no=3)]))
    got = by_name(merge)
    assert got["olverate"].provenance == M.P_UNSUPPORTED3 and is_mention(got["olverate"]), "pass 3 alone is no support"
    both_differ = settle_one([vrow(direction="benefit")], [vrow(pass_no=2, direction="mixed")], [vrow(pass_no=3, direction="no benefit")])
    assert both_differ.provenance == M.P_UNSUPPORTED3 and is_mention(both_differ)


def test_a_row_that_one_pass_wrote_alone_and_pass_3_did_not_confirm_is_kept_as_a_mention():
    first = settle_one([vrow(direction="benefit")], [], [])
    assert first.provenance == "graded pass 1 alone, not confirmed, mention" and is_mention(first) and first.row["written"]["level"] == "E4"
    merge = M.merge_passes(passes_for([vrow("zork", line=1)], [vrow("olverate", pass_no=2)], []))
    got = by_name(merge)
    assert got["olverate"].provenance == "graded pass 2 alone, not confirmed, mention" and is_mention(got["olverate"])
    assert got["zork"].provenance == "graded pass 1 alone, not confirmed, mention"
    differ = settle_one([vrow(direction="benefit")], [vrow(pass_no=2, direction="no benefit")], [])
    assert differ.provenance == M.P_DIFFER and is_mention(differ) and differ.row["why"].endswith("pass 3 wrote no row for it")


def test_two_sets_that_look_alike_to_the_assignment_but_differ_after_the_checks_are_a_mention_when_no_third_grader_was_asked():
    review = vrow("olverate", design="review or hypothesis", direction="benefit", outcome="none", n=None)
    demoted = vrow("olverate", pass_no=2, design="review or hypothesis", direction="benefit", outcome="none", n=None, status="demoted", reasons=["quote_not_found"], quote_match="")
    zork = vrow("zork", line=2)
    assert MA.compare_row_sets([review, zork], [demoted, dict(zork, **{"pass": 2})]) == [], "the assignment compares the rows as written, so no third grader is asked"
    merge = M.merge_passes(passes_for([review, zork], [demoted, vrow("zork", pass_no=2, line=2)]))
    got = by_name(merge)
    assert got["olverate"].provenance == M.P_DIFFER and is_mention(got["olverate"]) and got["olverate"].row["why"].endswith("no third grader was asked")
    assert got["zork"].provenance == M.P_AGREE


def test_a_demoted_row_supports_nothing_beyond_a_mention():
    demoted = vrow(direction="benefit", status="demoted", reasons=["quote_not_found"], quote_match="")
    chosen = settle_one([demoted], [vrow(pass_no=2, direction="benefit")], [vrow(pass_no=3, direction="benefit", line=3)])
    assert chosen.provenance == "graded pass 3 supported by pass 2", "the demoted row of pass 1 is a mention with no direction, so pass 2 alone supports pass 3"


def test_when_two_rows_agree_and_differ_in_scope_the_lower_scope_is_taken_and_says_so():
    chosen = settle_one([vrow(scope="cause")], [vrow(pass_no=2, scope="symptom")])
    assert chosen.row["scope"] == "symptom" and chosen.scope_note == "scope<-lower of pass 1 and 2: symptom" and chosen.provenance == M.P_AGREE
    assert settle_one([vrow(scope="symptom")], [vrow(pass_no=2, scope="cause")]).row["scope"] == "symptom"
    assert settle_one([vrow(scope="general care")], [vrow(pass_no=2, scope="cause")]).row["scope"] == "general care"
    assert settle_one([vrow(scope="cause")], [vrow(pass_no=2, scope="cause")]).scope_note == ""


def test_the_strongest_row_of_a_pass_is_used_when_two_rows_fall_in_one_group():
    rows = [vrow("olverate; zork", line=1, design="patient cells or disease model", outcome="cellular", n=None), vrow("zork; quark", line=2, design="case report or small series")]
    merge = M.merge_passes(passes_for(rows, [vrow("olverate", pass_no=2, line=1)]))
    assert len(merge.chosen) == 1 and merge.chosen[0].provenance == M.P_AGREE and merge.chosen[0].row["line"] == 2, "olverate, zork and quark chain into one group; its E4 row of pass 1 is taken"
    assert merge.stats["rows left behind by a stronger row of the same pass"] == 1


def test_a_record_that_still_waits_for_a_grader_gives_no_row_and_is_counted():
    waiting2 = M.merge_passes(passes_for([vrow()]))
    assert waiting2.chosen == [] and waiting2.pending == {1: [], 2: [TASK], 3: []} and waiting2.n_pending == 1, "an E4 claim waits for a second grader"
    unread2 = passes_for([vrow()], [])
    unread2[2].records[TASK]["reviewed"] = "False"
    assert M.merge_passes(unread2).pending[2] == [TASK], "a record in a packet of pass 2 that was not read"
    waiting3 = M.merge_passes(passes_for([vrow()], [vrow(pass_no=2, direction="no benefit")]))
    assert waiting3.chosen == [] and waiting3.pending == {1: [], 2: [], 3: [TASK]}
    unread3 = passes_for([vrow()], [vrow(pass_no=2, direction="no benefit")], [])
    unread3[3].records[TASK]["reviewed"] = "False"
    assert M.merge_passes(unread3).pending[3] == [TASK]
    done = M.merge_passes(passes_for([vrow()], [vrow(pass_no=2, direction="no benefit")], [vrow(pass_no=3, direction="benefit")]))
    assert done.n_pending == 0 and len(done.chosen) == 1 and done.stats["records sent to a third grader"] == 1 and done.stats["records settled with pass 3"] == 1


def test_a_second_pass_that_was_never_made_leaves_the_record_waiting():
    passes = passes_for([vrow()])
    assert not passes[2].present and M.merge_passes(passes).pending[2] == [TASK]


def test_every_record_is_settled_on_its_own():
    other = ("PGM1", "PGM1-CDG", "PMID:202")
    first = passes_for([vrow()], [vrow(pass_no=2)])
    second = passes_for([vrow(task=other, design="mechanism only", direction="not stated", outcome="none", n=None)], task=other)
    third = passes_for([vrow(task=("ALG3", "ALG3-CDG", "PMID:303"))], task=("ALG3", "ALG3-CDG", "PMID:303"))
    merge = M.merge_passes(combine(first, second, third))
    assert {(c.provenance, c.row["gene"]) for c in merge.chosen} == {(M.P_AGREE, "MPI"), (M.P_ONLY1, "PGM1")} and len(merge.chosen) == 2 and merge.pending[2] == [("ALG3", "ALG3-CDG", "PMID:303")]
    assert sorted(merge.units) == [("ALG3", "ALG3-CDG"), ("MPI", "MPI-CDG"), ("PGM1", "PGM1-CDG")]


def random_world(rng, n_records: int = 300) -> dict:
    """Many records with random rows in every pass (sometimes no pass 2 or 3 yet), written in the format of the validator."""
    names = ["olverate", "zork; quark", "quark", "olverate plus zork", "L-olverate; Olv", "other"]
    worlds = []
    for i in range(n_records):
        task = ("MPI", "MPI-CDG", f"PMID:{i + 1}")
        sets = []
        for n in (1, 2, 3):
            present = n == 1 or rng.random() < (0.85 if n == 2 else 0.6)
            rows = []
            if present:
                for line, name in enumerate(rng.sample(names, rng.randint(0, 3)), 1):
                    design, direction, outcome = rng.choice(S.DESIGNS), rng.choice(S.DIRECTIONS), rng.choice(S.OUTCOME_KINDS)
                    negative = rng.choice(S.NEGATIVE_TYPES) if rng.random() < 0.3 else "none"
                    demoted = rng.random() < 0.2
                    rows.append(vrow(name, pass_no=n, line=line, task=task, design=design, direction=direction, outcome=outcome, n=rng.choice([None, 1, 5]), negative=negative, scope=rng.choice(S.SCOPES),
                                     status="demoted" if demoted else "ok", reasons=["quote_not_found"] if demoted else [], quote_match="" if demoted else "exact"))
            sets.append(rows if present else None)
        worlds.append(passes_for(sets[0], sets[1], sets[2], task=task))
    return combine(*worlds)


def test_random_worlds_keep_the_invariants_of_the_rules(mapper):
    import random
    rng = random.Random(20261130)
    passes = random_world(rng)
    merge = M.merge_passes(passes)
    again = M.merge_passes(passes)
    assert [(c.provenance, c.involved) for c in merge.chosen] == [(c.provenance, c.involved) for c in again.chosen], "the same input gives the same rows in the same order"
    assert merge.chosen and merge.n_pending and {c.provenance for c in merge.chosen} >= {M.P_ONLY1, M.P_AGREE, M.P_AGREE_LOWER, M.P_UNSUPPORTED3}, "the random worlds reach the main rules"
    waiting = {t for tasks in merge.pending.values() for t in tasks}
    for c in merge.chosen:
        row = c.row
        assert c.provenance in M.PROVENANCE and (row["gene"], row["form"], row["record_id"]) not in waiting, "a record that waits gives no row"
        assert (c.provenance.startswith("graded pass 3") and row["pass"] == 3) or (c.provenance == M.P_ONLY1 and row["pass"] == 1) or c.provenance.startswith(("graded pass 1+2", "graded pass 1 ", "graded pass 2 "))
        if row["mention"]:
            assert is_mention(c) or row["level"] == "E0", "a mention has the columns that keep it out of every group"
            assert row["negative"] == "none" and row["direction"] == "not stated" and row["design"] in ("review or hypothesis", "none")
        else:
            assert S.e_level_from(row["design"], row["direction"], row["outcome_kind"]) == row["level"], "a row that is not a mention keeps the level of its design"
        if c.provenance.startswith("graded pass 3 supported"):
            assert row["pass"] == 3 and (not row["mention"] or row["why"].startswith("demoted by the hard checks")), "support never turns a row into a mention; a demoted row of pass 3 stays one"
        if c.provenance in (M.P_AGREE, M.P_AGREE_LOWER):
            assert {ref.split("-")[0] for ref in c.involved} == {"P1", "P2"} and row["pass"] in (1, 2)
        if c.provenance in (M.P_UNSUPPORTED3, M.P_DIFFER) or "mention" in c.provenance:
            assert row["mention"]
    # every record of the rows of one pass that went through the second pass is settled once for each group
    keys = [(c.row["gene"], c.row["form"], c.row["record_id"], c.involved[0]) for c in merge.chosen]
    assert len(keys) == len(set(keys)), "no row is chosen twice"
    sample = M.table_rows(merge.chosen[:120], mapper)
    assert len(sample) == 120 and sample["consolidated_row_id"].is_unique and list(sample.columns) == list(C.COLUMNS)
    mentions = sample[sample["design_basis"] == "capped_to_mention"]
    assert len(mentions) and set(mentions["negative_evidence_type"]) == {"none"} and set(mentions["direction"]) == {"not stated"} and set(mentions["n_treated"]) == {""}


# ---------------------------------------------------------------------------------------------
# names, items and forms
# ---------------------------------------------------------------------------------------------
@pytest.mark.parametrize("text,expected", [
    ("olverate", ["olverate"]),
    ("D-galactose; D-gal", ["D-galactose", "D-gal"]),
    ("D-xylose (D-Xyl)", ["D-xylose (D-Xyl)", "D-xylose", "D-Xyl"]),
    ("magnesium(2+)", ["magnesium(2+)", "magnesium"]),
    ("uridine;  Uridine ; uridine triacetate", ["uridine", "uridine triacetate"]),
    ("  zork  ", ["zork"]),
    ("uridine (UMP; uridine monophosphate); uridine triacetate", ["uridine (UMP; uridine monophosphate)", "uridine", "UMP", "uridine monophosphate", "uridine triacetate"]),
])
def test_the_listed_names_of_an_intervention(text, expected):
    assert M.listed_names(text) == expected


def test_the_splitter_of_combinations_of_this_step_is_the_one_of_the_schema_except_for_the_charge_of_an_ion():
    assert M.COMBINATION_SPLIT is not S._COMBINATION_SPLIT_RE, "this step has its own splitter, because the schema splits the charge of an ion"
    assert list(M.COMBINATION_SPLIT.split("A plus B and C + D & E")) == ["A", "B", "C", "D", "E"]
    for text in ("A plus B", "A and B and C", "A + B", "A+B", "A & B", "pyridostigmine plus albuterol", "vitamin D3 plus calcium", "oral mannose", "galactose", "N-acetyl-D-mannosamine", "a plus b plus c"):
        assert list(M.COMBINATION_SPLIT.split(text)) == list(S._COMBINATION_SPLIT_RE.split(text)), text
    assert list(S._COMBINATION_SPLIT_RE.split("Mn2+")) != ["Mn2+"] and list(M.COMBINATION_SPLIT.split("Mn2+")) == ["Mn2+"]


def test_items_map_with_the_functions_of_the_consolidation_and_an_item_that_no_library_holds_is_kept(mapper):
    drug = mapper.map_item("empagliflozin; SGLT2 inhibitor", "approved drug")
    assert (drug.item.library_id, drug.item.library_basis, drug.item.unmapped_id, drug.notes) == ("T4:07432", "exact_name", "", [])
    direct = C.map_item("empagliflozin", "", [], mapper.lib)
    assert (drug.item.library_id, drug.item.library_name, drug.item.item_key) == (direct.library_id, direct.library_name, direct.item_key)
    second = mapper.map_item("pyridostigimine; pyridostigmine", "approved drug")
    assert second.item.library_id == "T4:09562" and second.notes == ["library<-exact_name: pyridostigmine"], "the second name that the grader listed reaches the library"
    sugar = mapper.map_item("D-galactose therapy; D-galactose", "nutrient")
    assert sugar.item.item_key == "EQ4:EQ:sugar:D-galactose", "an equivalence group, reached by the alias of the curated table"
    unmapped = mapper.map_item("ketogenic diet; ketogenic diet therapy", "diet")
    assert (unmapped.item.library_id, unmapped.item.unmapped_id, unmapped.item.item_key, unmapped.item.library_basis) == ("", "name:ketogenic diet", "name:ketogenic diet", "no_exact_name")
    assert mapper.map_item("magnesium(2+)", "nutrient").item.library_id == "T4:04846", "a name with a charge in brackets is matched as written first"


def test_a_combination_is_keyed_like_the_combinations_of_the_consolidation(mapper):
    t07 = mapper.consolidated[mapper.consolidated["source_row_id"] == "T07"].iloc[0]
    mapping = mapper.map_item("manganese plus D-galactose; manganese and D-galactose", "combination")
    assert mapping.item.item_key == t07["item_key"] and mapping.components == t07["combination_components"] and mapping.item.library_basis == "combination"
    assert mapping.item.library_id == "" and mapping.item.unmapped_id == "combo:manganese plus d-galactose"
    partial = mapper.map_item("olverate plus zork", "combination")
    assert partial.item.item_key == "combo:name:olverate+name:zork" and partial.components == "", "a part that no library reaches stays out of the components"
    assert mapper.map_item("olverate plus zork", "nutrient").item.unmapped_id == "name:olverate plus zork", "only a combination of the grader is split"
    assert mapper.map_item("olverate", "combination").item.library_basis != "combination", "one part is no combination"


def test_a_form_is_read_from_the_rescue_map_like_the_consolidation_reads_it(mapper):
    assert mapper.form_of("MPI", "MPI-CDG") == ("recessive", "MPI-CDG:recessive")
    assert mapper.form_of("ALG8", "ALG8-CDG(ad)") == ("dominant", "ALG8-CDG(ar):recessive;ALG8-CDG(ad):dominant")
    assert mapper.form_of("ALG13", "ALG13-CDG")[0] == "X-linked"
    assert all(mapper.form_of(g, label)[0] == cls for g, options in C.load_forms().items() for label, cls in options), "every form of the rescue map"
    for gene, label in (("MPI", "MPI-CDG(ad)"), ("NOT_A_GENE", "X-CDG"), ("MPI", "ALG8-CDG(ar)")):
        with pytest.raises(SystemExit, match="not a gene and disease form of the rescue map"):
            mapper.form_of(gene, label)


# ---------------------------------------------------------------------------------------------
# the table
# ---------------------------------------------------------------------------------------------
def chosen_of(rows: list[dict], provenance: str = M.P_ONLY1) -> list[M.Chosen]:
    out = []
    for row in rows:
        e = M.effective(row)
        out.append(M.Chosen(e, provenance, [M.reference(e)]))
    return out


def table_of(rows: list[dict], mapper: M.Mapper) -> pd.DataFrame:
    return M.table_rows(chosen_of(rows), mapper)


def test_the_table_has_the_43_columns_of_the_consolidated_table_in_its_order(mapper):
    table = table_of([vrow(), vrow("zork", line=2)], mapper)
    committed = pd.read_csv(C.OUT, dtype=str, keep_default_na=False, nrows=3)
    assert len(C.COLUMNS) == 43 and list(committed.columns) == list(C.COLUMNS)
    assert list(table.columns) == list(C.COLUMNS) == list(committed.columns)
    assert not table.isna().any().any() and all(isinstance(v, str) for v in table.iloc[0])
    empty = M.table_rows([], mapper)
    assert list(empty.columns) == list(C.COLUMNS) and len(empty) == 0


def test_the_columns_of_a_graded_row(mapper):
    row = vrow("empagliflozin; SGLT2 inhibitor", design="trial with results", direction="benefit", outcome="biochemical", n=12, variants="p.Arg1Cys; p.Gly2Ala", kind="approved drug", contra="weak",
               quote="Empagliflozin improved glycosylation.", task=("MPI", "MPI-CDG", "NCT01234567"), line=9, batch="P1-0007")
    r = table_of([row], mapper).iloc[0].to_dict()
    expected = {"consolidated_row_id": "graded:P1-0007:MPI:MPI-CDG:NCT01234567:1", "source_file": "graded harvest", "source_row_id": "P1-0007:9", "source_subset": M.P_ONLY1,
                "from_curated_truth_set": "False", "matches_curated_truth_pair": "False", "gene": "MPI", "gene_as_written": "MPI", "form": "recessive", "form_label": "MPI-CDG",
                "forms_of_gene": "MPI-CDG:recessive", "form_basis": "named_in_graded_unit", "intervention_as_written": "empagliflozin", "library_id": "T4:07432", "library_basis": "exact_name",
                "equivalence_group": "", "combination_components": "", "unmapped_id": "", "item_key": "T4:07432", "kind": "approved drug", "scope": "cause",
                "design": "trial with results", "design_basis": "stated_in_row", "direction": "benefit", "outcome_kind": "biochemical", "n_treated": "12",
                "variants_concerned": "p.Arg1Cys; p.Gly2Ala", "negative_evidence_type": "none", "contra_as_written": "weak", "record_ids": "NCT01234567", "record_marks": "", "ledger_indices": "",
                "quote": "Empagliflozin improved glycosylation.", "e_level_source": "", "e_level_derived": "E5", "needs_regrade": "False", "regrade_reasons": "", "conflict_partners": ""}
    for column, value in expected.items():
        assert r[column] == value, column
    assert r["cdg_status_of_gene"] == mapper.universe.loc["MPI", "evidence_tier"] and r["cdg_scope_of_gene"] == mapper.universe.loc["MPI", "scope_boundary"]
    assert r["library_name"].lower() == "empagliflozin" and r["library_track"] == mapper.lib.track("T4:07432")
    assert r["mapping_basis"] == f"{M.P_ONLY1} || rows<-P1-0007:9 || intervention<-grader text: empagliflozin; SGLT2 inhibitor"
    assert r["e_level_derived"] == S.e_level_from(r["design"], r["direction"], r["outcome_kind"])


def test_record_identifiers_are_canonical_and_row_identifiers_are_unique_and_stable(mapper):
    rows = [vrow("olverate", line=1, task=("MPI", "MPI-CDG", "PMID:101")), vrow("zork", line=2, task=("MPI", "MPI-CDG", "PMID:101")), vrow("olverate", line=3, task=("MPI", "MPI-CDG", "NCT01234567")),
            vrow("olverate", line=4, task=("ALG8", "ALG8-CDG(ar)", "PMID:101")), vrow("olverate", line=5, task=("ALG8", "ALG8-CDG(ad)", "PMID:101"))]
    table = table_of(rows, mapper)
    assert table["consolidated_row_id"].is_unique and len(table) == 5
    assert set(table["record_ids"]) == {"PMID:101", "NCT01234567"} and all(re.fullmatch(r"PMID:\d+|NCT\d{8}", v) for v in table["record_ids"])
    mpi = table[(table["gene"] == "MPI") & (table["record_ids"] == "PMID:101")]
    assert sorted(mpi["consolidated_row_id"]) == ["graded:P1-0001:MPI:MPI-CDG:PMID:101:1", "graded:P1-0001:MPI:MPI-CDG:PMID:101:2"]
    assert sorted(table[table["gene"] == "ALG8"]["consolidated_row_id"]) == ["graded:P1-0001:ALG8:ALG8-CDG(ad):PMID:101:1", "graded:P1-0001:ALG8:ALG8-CDG(ar):PMID:101:1"], "two forms of a gene in one batch"
    again = table_of(list(reversed(rows)), mapper)
    assert list(again["consolidated_row_id"]) == list(table["consolidated_row_id"]) and again.equals(table), "the order of the rows that come in does not matter"
    assert not set(table["consolidated_row_id"]) & set(pd.read_csv(C.OUT, dtype=str, keep_default_na=False, usecols=["consolidated_row_id"])["consolidated_row_id"])
    assert list(table["gene"]) == sorted(table["gene"]), "the table is sorted"


def test_two_forms_of_a_gene_keep_their_class_and_label(mapper):
    table = table_of([vrow(task=("ALG8", "ALG8-CDG(ar)", "PMID:1"), line=1), vrow(task=("ALG8", "ALG8-CDG(ad)", "PMID:1"), line=2)], mapper)
    got = {r.form_label: (r.form, r.forms_of_gene, r.form_basis) for r in table.itertuples()}
    listed = "ALG8-CDG(ar):recessive;ALG8-CDG(ad):dominant"
    assert got == {"ALG8-CDG(ar)": ("recessive", listed, "named_in_graded_unit"), "ALG8-CDG(ad)": ("dominant", listed, "named_in_graded_unit")}


def test_an_unmapped_item_keeps_its_own_identifier_and_nothing_is_dropped(mapper):
    table = table_of([vrow("ketogenic diet; ketogenic diet therapy", kind="diet", line=1), vrow("zork", line=2), vrow("olverate plus zork", kind="combination", line=3, quote="olverate plus zork")], mapper)
    assert len(table) == 3
    got = {r.intervention_as_written: r for r in table.itertuples()}
    diet = got["ketogenic diet"]
    assert (diet.library_id, diet.unmapped_id, diet.item_key, diet.library_basis) == ("", "name:ketogenic diet", "name:ketogenic diet", "no_exact_name")
    combo = got["olverate plus zork"]
    assert (combo.library_basis, combo.unmapped_id, combo.item_key, combo.combination_components) == ("combination", "combo:olverate plus zork", "combo:name:olverate+name:zork", "")
    assert "intervention<-grader text: ketogenic diet; ketogenic diet therapy" in diet.mapping_basis


def test_the_flags_of_the_curated_rows_follow_the_consolidation(mapper):
    table = table_of([vrow("D-mannose", task=("MPI", "MPI-CDG", "PMID:1"), line=1, quote="D-mannose helped"), vrow("empagliflozin", task=("MPI", "MPI-CDG", "PMID:1"), line=2, quote="empagliflozin helped"),
                      vrow("D-mannose", task=("PMM2", "PMM2-CDG", "PMID:1"), line=3, quote="D-mannose helped")], mapper)
    truth = mapper.consolidated[mapper.consolidated["from_curated_truth_set"] == "True"]
    keys = set(zip(truth["gene"], truth["item_key"]))
    expected = {(r.gene, r.intervention_as_written) for r in table.itertuples() if (r.gene, r.item_key) in keys}
    flagged = {(r.gene, r.intervention_as_written) for r in table.itertuples() if r.matches_curated_truth_pair == "True"}
    assert flagged == expected and ("MPI", "D-mannose") in flagged and ("MPI", "empagliflozin") not in flagged, "the same gene and item as one of the 33 curated rows"
    assert set(table["from_curated_truth_set"]) == {"False"} and set(table["needs_regrade"]) == {"False"} and set(table["e_level_source"]) == {""}


def test_a_mention_row_has_the_columns_that_keep_it_out_of_every_group(mapper):
    table = table_of([vrow("zork", direction="harm", negative="harm", contra="strong", n=3, variants="p.Arg1Cys", status="demoted", reasons=["quote_not_found"], quote="x", quote_match="")], mapper)
    r = table.iloc[0]
    assert (r["design"], r["direction"], r["outcome_kind"], r["negative_evidence_type"], r["contra_as_written"], r["n_treated"], r["variants_concerned"], r["quote"], r["e_level_derived"], r["design_basis"]) == (
        "review or hypothesis", "not stated", "none", "none", "none", "", "", "", "E1", "capped_to_mention")
    assert "capped_to_mention<-demoted by the hard checks (quote_not_found); the grader wrote: design case report or small series, direction harm, outcome clinical, negative harm, level E4" in r["mapping_basis"]


def test_a_long_dash_never_reaches_the_table(mapper):
    row = vrow("zork " + EM_DASH + " X", variants="c.1A>G " + EM_DASH + " p.M1?", quote="a" + EM_DASH + "b zork " + EM_DASH + " X")
    table = table_of([row], mapper)
    assert EM_DASH not in table.to_csv(index=False), "not in the quote, the names, the keys, the variants or the basis"
    r = table.iloc[0]
    assert r["quote"] == "a-b zork - X" and r["intervention_as_written"] == "zork - X" and r["item_key"] == "name:zork - x"
    assert S.quote_match(r["quote"], {"fields": [["ABSTRACT", "a" + EM_DASH + "b zork " + EM_DASH + " X"]]}) == "folded", "the quote still matches its record after dashes are folded"


def test_the_bytes_of_the_file_are_the_same_every_time(mapper, work):
    rows = [vrow("olverate", line=1), vrow("zork", line=2), vrow("empagliflozin", line=3, task=("PMM2", "PMM2-CDG", "PMID:5"))]
    a = io_v5.write_csv(work / "a" / M.GRADED_NAME, table_of(rows, mapper))
    b = io_v5.write_csv(work / "b" / M.GRADED_NAME, table_of(list(reversed(rows)), mapper))
    assert a.read_bytes() == b.read_bytes() and a.read_bytes()[4:8] == b"\x00\x00\x00\x00", "no time stamp, and the order of the input does not matter"
    assert gzip.decompress(a.read_bytes()).decode("utf-8").splitlines()[0] == ",".join(C.COLUMNS) and b"\r" not in gzip.decompress(a.read_bytes())


# ---------------------------------------------------------------------------------------------
# the table builder
# ---------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def atlas():
    sys.path.insert(0, str(ATLAS))
    import build_atlas_v5 as A
    return A, A.load_units(), A.ItemCatalog()


def test_the_builder_places_the_graded_rows_as_the_notes_say_and_never_places_a_mention(mapper, atlas):
    A, units, catalog = atlas
    rows = [vrow("olverate", line=1),
            vrow("zork", line=2, design="patient cells or disease model", outcome="cellular", n=None),
            vrow("pyridostigmine", line=3, scope="symptom", kind="approved drug", quote="pyridostigmine helped"),
            vrow("quark", line=4, design="trial with results", direction="no benefit", negative="futility in a controlled trial", n=12, contra="strong"),
            vrow("harmful", line=5, direction="harm", negative="harm", status="demoted", reasons=["quote_not_found"], quote_match="", quote="x"),
            vrow("benefit mention", line=6, status="demoted", reasons=["quote_not_found"], quote_match="", quote="x")]
    evidence = table_of(rows, mapper)
    evidence["evidence_basis_of_row"] = A.BASIS_GRADED
    prepared, aside = A.prepare_rows(evidence, units, catalog)
    assert sum(aside.values()) == 0 and len(prepared) == 6
    assigned = A.groups_v5.assign(prepared)
    assert [e["intervention"] for e in assigned["group1"]] == ["olverate"] and assigned["group1"][0]["e_level"] == 4
    assert [e["intervention"] for e in assigned["group2"]] == ["zork"]
    assert [e["intervention"] for e in assigned["block4"]] == ["pyridostigmine"]
    assert [(e["intervention"], e["reason_type"]) for e in assigned["avoid"]] == [("quark", "futility in a controlled trial")]
    placed = {e["intervention"] for name in ("group1", "group2", "block4", "avoid") for e in assigned[name]}
    assert "harmful" not in placed and "benefit mention" not in placed, "a demoted row never reaches a group or the tried-or-avoid table"


def test_the_builder_loads_the_file_and_the_file_is_the_one_that_it_reads(mapper, atlas, work):
    A, _, _ = atlas
    path = io_v5.write_csv(work / "evidence_graded_v5.csv.gz", table_of([vrow("olverate", line=1), vrow("zork", line=2)], mapper))
    frame, used = A.load_evidence(A.CONSOLIDATED, path)
    assert used[-1]["basis"] == A.BASIS_GRADED and used[-1]["rows"] == 2 and set(frame[frame["evidence_basis_of_row"] == A.BASIS_GRADED]["gene"]) == {"MPI"}
    assert M.DEFAULT_OUT == A.GRADED and M.GRADED_NAME == A.GRADED.name, "the file that this step writes is the file that the builder reads"


# ---------------------------------------------------------------------------------------------
# the whole chain on a small synthetic world: packets, grades, validator, assignments of passes 2 and 3, merge
# ---------------------------------------------------------------------------------------------
ABSTRACTS = {
    "PMID:1001": "MPI-CDG was studied in a test of the enzyme with olverate.",
    "PMID:1002": "Four patients with MPI-CDG received olverate and improved.",
    "PMID:1003": "Twelve patients with MPI-CDG received olverate in a trial and improved.",
    "PMID:1004": "One patient with MPI-CDG received olverate and improved.",
    "PMID:1005": "One patient with MPI-CDG was given olverate.",
    "PMID:1006": "The natural history of MPI-CDG in children.",
}
CASE = ("case report or small series", "benefit", "clinical", 4, "none")
SPECS = {
    1: {"PMID:1001": ("mechanism only", "not stated", "none", None, "none"), "PMID:1002": CASE, "PMID:1003": ("trial with results", "benefit", "clinical", 12, "none"),
        "PMID:1004": CASE[:3] + (1, "none"), "PMID:1005": CASE[:3] + (1, "none"), "PMID:1006": None},
    2: {"PMID:1002": CASE, "PMID:1003": ("case report or small series", "benefit", "clinical", 4, "none"), "PMID:1004": ("case report or small series", "no benefit", "clinical", 1, "none"),
        "PMID:1005": None},
    3: {"PMID:1003": ("trial with results", "benefit", "clinical", 12, "none"), "PMID:1004": CASE[:3] + (1, "none"), "PMID:1005": None},
}
EXPECTED = {
    "PMID:1001": (M.P_ONLY1, "mechanism only", "E2", "P1"),
    "PMID:1002": (M.P_AGREE, "case report or small series", "E4", "P1"),
    "PMID:1003": (M.P_AGREE_LOWER, "case report or small series", "E4", "P2"),
    "PMID:1004": (M.P_SUPPORTED.format("1"), "case report or small series", "E4", "P3"),
    "PMID:1005": (M.P_ALONE.format(1), "review or hypothesis", "E1", "P1"),
}


def synthetic_unit() -> dict:
    records = [{"id": rid, "source": "pubmed", "year": "2020", "journal": "J Inv", "types": [], "fields": [["TITLE", f"Report {rid[5:]} on MPI-CDG."], ["ABSTRACT", text]]} for rid, text in ABSTRACTS.items()]
    return {"gene": "MPI", "form": "MPI-CDG", "gene_names": ["MPI", "mannose phosphate isomerase"], "disease_names": ["MPI-CDG", "MPI deficiency"], "inheritance": "autosomal recessive",
            "symbol_note": "", "records": records}


def grade_pass(work: Path, pass_no: int) -> None:
    for path in sorted(B.packets_dir(pass_no, work).glob(f"P{pass_no}-*.jsonl.gz")):
        batch_id = path.name[: -len(".jsonl.gz")]
        _, units = S.read_batch(path)
        lines = []
        for unit in units:
            for rec in unit["records"]:
                spec = SPECS[pass_no].get(rec["id"])
                head = {"gene": unit["gene"], "form": unit["form"], "record_id": rec["id"]}
                if spec is None:
                    lines.append({**head, "no_intervention": True})
                    continue
                design, direction, outcome, n, negative = spec
                lines.append({**head, "intervention": "olverate", "kind": "nutrient", "scope": "cause", "design": design, "direction": direction, "outcome_kind": outcome, "n_treated": n,
                              "variants_concerned": "", "negative_evidence_type": negative, "e_level": S.e_level_from(design, direction, outcome), "contra_evidence": "none",
                              "quote": ABSTRACTS[rec["id"]]})
        B.write_bytes(B.grades_dir(pass_no, work) / f"grades_{batch_id}.jsonl", ("\n".join(json.dumps(x) for x in lines) + "\n").encode("utf-8"))


def synthetic_world(work: Path, stage: int = 3) -> None:
    """Pass 1 packets and grades, then (stage 2 and 3) the assignments and grades of the later passes, every pass validated."""
    _, gz, _ = B.make_batch_files("P1-0001", 1, [synthetic_unit()])
    B.write_bytes(B.packets_dir(1, work) / "P1-0001.jsonl.gz", gz)
    MA.make_pass1(work, MA.grader_names(3))
    grade_pass(work, 1)
    V.validate_pass(1, work)
    if stage >= 2:
        MA.make_pass2(work, MA.grader_names(3), B.BATCH_TOKENS)
        grade_pass(work, 2)
        V.validate_pass(2, work)
    if stage >= 3:
        MA.make_pass3(work, MA.grader_names(3), B.BATCH_TOKENS)
        grade_pass(work, 3)
        V.validate_pass(3, work)


def test_three_passes_end_to_end_through_the_validator_and_the_assignments(work, mapper):
    synthetic_world(work)
    sent2 = {t["record_id"] for t in MA.read_csv(B.assignments_dir(work) / "tasks_pass2.csv")}
    sent3 = {t["record_id"] for t in MA.read_csv(B.assignments_dir(work) / "tasks_pass3.csv")}
    assert sent2 == {"PMID:1002", "PMID:1003", "PMID:1004", "PMID:1005"} and sent3 == {"PMID:1003", "PMID:1004", "PMID:1005"}
    table, merge = M.run(work, mapper)
    assert not merge.n_pending and merge.stats["records in pass 1"] == 6 and len(table) == 5
    got = {r.record_ids: (r.source_subset, r.design, r.e_level_derived, r.source_row_id.split("-")[0]) for r in table.itertuples()}
    assert got == EXPECTED
    assert merge.units == {("MPI", "MPI-CDG"): {"records": 6, "pending": 0}}
    rows = {r.record_ids: r for r in table.itertuples()}
    assert rows["PMID:1005"].design_basis == "capped_to_mention" and rows["PMID:1004"].direction == "benefit" and rows["PMID:1003"].n_treated == "4"
    for r in table.itertuples():
        assert r.library_id == "" and r.unmapped_id == "name:olverate" and r.quote == ABSTRACTS[r.record_ids]
        assert r.mapping_basis.startswith(r.source_subset)
        batch = r.source_row_id.split(":")[0]
        _, units = S.read_batch(B.packets_dir(int(batch[1]), work) / f"{batch}.jsonl.gz")
        record = next(rec for u in units for rec in u["records"] if rec["id"] == r.record_ids)
        assert S.quote_match(r.quote, record) == "exact", "the quote of every row is found in its packet record"


def test_the_dry_run_prints_the_counts_and_writes_nothing_and_a_write_gives_the_same_bytes_every_time(work, capsys):
    synthetic_world(work)
    before = M.DEFAULT_OUT.read_bytes() if M.DEFAULT_OUT.exists() else None
    out = work / "out" / M.GRADED_NAME
    assert M.main(["--work", str(work)]) == 0
    text = capsys.readouterr().out
    assert not out.exists() and "rows: 5" in text and "records still waiting, pass 3: 0" in text and "units with no row" not in text
    for line in ("rows by design:", "rows by level:", "rows by pass provenance:", "items:", "rows capped to a mention: 1", "1 with every record settled, 0 of those with no row", M.P_AGREE_LOWER, M.P_SUPPORTED.format("1")):
        assert line in text, line
    assert M.main(["--work", str(work), "--write", "--out", str(out)]) == 0 and out.exists()
    first = out.read_bytes()
    other = work / "out2" / M.GRADED_NAME
    assert M.main(["--work", str(work), "--write", "--out", str(other)]) == 0 and other.read_bytes() == first
    frame = pd.read_csv(out, dtype=str, keep_default_na=False)
    assert list(frame.columns) == list(C.COLUMNS) and len(frame) == 5
    assert (M.DEFAULT_OUT.read_bytes() if M.DEFAULT_OUT.exists() else None) == before, "no test writes the table of the repository"


def test_a_write_stops_while_a_record_waits_for_a_grader_unless_the_owner_says_so(work, capsys):
    synthetic_world(work, stage=1)
    out = work / "out" / M.GRADED_NAME
    assert M.main(["--work", str(work)]) == 0
    text = capsys.readouterr().out
    assert "records still waiting, pass 2: 4" in text and "rows: 1" in text
    assert M.main(["--work", str(work), "--write", "--out", str(out)]) == 1 and not out.exists()
    assert "nothing was written: 4 records still wait for a grader" in capsys.readouterr().out
    assert M.main(["--work", str(work), "--write", "--out", str(out), "--allow-incomplete"]) == 0 and out.exists()
    assert len(pd.read_csv(out)) == 1, "only the record that no claim sent on"


def test_a_write_stops_when_the_grades_are_newer_than_the_validated_rows(work, capsys):
    synthetic_world(work)
    assert M.stale_passes(work) == []
    grades = B.grades_dir(2, work) / "grades_P2-0001.jsonl"
    later = time.time() + 100
    os.utime(grades, (later, later))
    assert M.stale_passes(work) == ["pass 2"]
    out = work / "out" / M.GRADED_NAME
    assert M.main(["--work", str(work), "--write", "--out", str(out)]) == 1 and not out.exists()
    text = capsys.readouterr().out
    assert "WARNING: the grades of pass 2 are newer than the validated rows" in text and "are older than the grades" in text
    assert M.main(["--work", str(work), "--write", "--out", str(out), "--allow-incomplete"]) == 0 and out.exists()


def test_a_step_that_has_not_been_run_stops_with_a_message(work):
    with pytest.raises(SystemExit, match="run validate_grades_v5.py --pass 1 first"):
        M.run(work)
    folder = B.validated_dir(work)
    folder.mkdir(parents=True)
    (folder / "records_pass1.csv").write_text("batch_id,gene,form,record_id,reviewed\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="rows_pass1.jsonl.gz is not in the work folder"):
        M.load_pass(1, work)


def test_a_row_that_its_record_table_does_not_list_is_an_error(work):
    synthetic_world(work, stage=1)
    path = B.validated_dir(work) / "rows_pass1.jsonl.gz"
    rows = MA.read_jsonl_gz(path)
    rows.append({**rows[0], "record_id": "PMID:99999999"})
    path.write_bytes(B.gzip_lines(rows))
    with pytest.raises(SystemExit, match="does not list"):
        M.load_pass(1, work)


def test_the_preview_says_how_many_pairs_the_builder_would_place(work, capsys):
    synthetic_world(work)
    assert M.main(["--work", str(work), "--preview"]) == 0
    text = capsys.readouterr().out
    assert "pairs of the graded rows alone that the builder would place" in text and re.search(r"\n\s+1\s+group 1\n", text) and re.search(r"\n\s+0\s+group 2\n", text), text


# ---------------------------------------------------------------------------------------------
# the real validated rows
# ---------------------------------------------------------------------------------------------
@needs_real_rows
def test_every_quote_of_the_real_rows_is_found_in_its_packet_record(mapper):
    passes = M.load_passes()                         # the real passes that exist: the rows of every pass that reached the table are checked against the packet of their own pass
    merge = M.merge_passes(passes)
    table = M.table_rows(merge.chosen, mapper)
    assert len(table) == len(merge.chosen) and table["consolidated_row_id"].is_unique and list(table.columns) == list(C.COLUMNS)
    cache: dict[str, dict] = {}
    checked = 0
    for r in table.itertuples():
        batch = r.source_row_id.split(":")[0]
        if batch not in cache:
            _, units = S.read_batch(REAL_PACKETS.parent / f"pass{int(batch[1])}" / f"{batch}.jsonl.gz")
            cache[batch] = {(S.unit_key(u["gene"], u["form"]), rec["id"]): rec for u in units for rec in u["records"]}
        record = cache[batch][(S.unit_key(r.gene, r.form_label), r.record_ids)]
        assert re.fullmatch(r"PMID:\d+|NCT\d{8}", r.record_ids)
        assert r.quote or r.design_basis == "capped_to_mention", "a row that passed every check has a quote"
        if r.quote:
            assert S.quote_match(r.quote, record) in ("exact", "folded"), (r.consolidated_row_id, r.quote)
            checked += 1
        assert r.e_level_derived in S.E_LEVELS and r.design in S.DESIGNS and r.direction in S.DIRECTIONS and r.negative_evidence_type in S.NEGATIVE_TYPES
        assert r.mapping_basis.startswith(r.source_subset) and r.source_subset in M.PROVENANCE
        assert EM_DASH not in "".join(map(str, r))
    assert checked > 0 or len(table) == 0


@needs_real_rows
def test_a_real_row_that_pass_1_alone_settles_keeps_its_final_level():
    passes = M.load_passes()
    merge = M.merge_passes(passes)
    first = passes[1]
    assert merge.stats["records in pass 1"] == len(first.records)
    alone = [c for c in merge.chosen if c.provenance == M.P_ONLY1]
    for chosen in alone:
        row = chosen.row
        source = next(r for r in first.rows[(row["gene"], row["form"], row["record_id"])] if int(r["line"]) == row["line"] and r["batch_id"] == row["batch_id"])
        assert row["level"] == source["e_level_final"] and row["mention"] == (source["status"] != "ok")


# ---------------------------------------------------------------------------------------------
# house rules
# ---------------------------------------------------------------------------------------------
def test_the_new_files_follow_the_house_rules():
    for path in (MODULE, NOTES, Path(__file__)):
        data = path.read_bytes()
        text = data.decode("utf-8")
        assert text.isascii(), f"{path.name} has a character that is not ASCII"
        assert EM_DASH not in text and "\r" not in text, path.name
        assert not any(marker in text for marker in MACHINE_PATH_MARKERS), f"{path.name} has a machine path"
        assert len(data) < io_v5.MAX_COMMITTED_BYTES
    assert MODULE.stem.endswith("_v5") and "This work is for non-commercial research use only." in NOTES.read_text(encoding="utf-8")
    assert sorted(p.name for p in GRADING.iterdir() if "merge" in p.name.lower()) == ["MERGE_NOTES_V5.md", "merge_graded_v5.py"]


def test_the_notes_follow_the_house_style_of_one_sentence_a_line():
    in_code = False
    for line in NOTES.read_text(encoding="utf-8").splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code or not line.strip() or line.lstrip().startswith(("|", "#")):
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"


def test_the_notes_and_the_module_say_what_the_rules_are():
    notes = NOTES.read_text(encoding="utf-8")
    for word in (M.P_ONLY1, M.P_AGREE, M.P_AGREE_LOWER, M.P_SUPPORTED.format("1"), "graded pass 3 supported by pass 2", "by pass 1+2", M.P_UNSUPPORTED3, M.P_ALONE.format(1), M.P_ALONE.format(2), M.P_DIFFER):
        assert word in notes, word
    for needle in ("AGREE_MAX_LEVEL_GAP", "capped_to_mention", "named_in_graded_unit", "--allow-incomplete", "e_level_final", "unmapped_id", "same_intervention", "add_curated_flag"):
        assert needle in notes, needle
    source = MODULE.read_text(encoding="utf-8")
    for needle in ("1. Which rows count", "2. Combining the passes", "3. Columns", "4. Output", "e_level_final", "unmapped_id", "graded pass 1+2 agree"):
        assert needle in source, needle


def test_the_module_reads_no_network_and_writes_only_through_the_house_writer():
    source = MODULE.read_text(encoding="utf-8")
    assert "import requests" not in source and "urllib" not in source and "socket" not in source
    assert "write_bytes" not in source and "open(" not in source and "to_csv" not in source, "the table is written by `io_v5.write_csv` only"


# ---------------------------------------------------------------------------------------------------------------------------------- names: dose forms and the curated aliases
def test_the_words_of_a_dose_form_are_stripped_from_the_ends_of_a_name_and_nowhere_else():
    strip = M.strip_qualifiers
    assert strip("oral mannose") == "mannose" and strip("mannose supplementation") == "mannose" and strip("high-dose pyridoxine") == "pyridoxine"
    assert strip("Oral D-mannose therapy") == "D-mannose" and strip("aceneuramic acid extended-release tablets") == "aceneuramic acid"
    assert strip("sialic acid extended release") == "sialic acid" and strip("pyridostigmine oral") == "pyridostigmine"
    assert strip("supplementation") == "supplementation", "a name that is only a qualifier is left as it is"
    assert strip("cannabidiol") == "cannabidiol" and strip("zinc oral solution salts") == "zinc oral solution salts", "a qualifier inside a name is not touched"
    assert strip("oral rehydration solution salts") == "rehydration solution salts" and strip("tablets of zinc") == "of zinc"
    names = M.listed_names("oral mannose; D-mannose therapy")
    assert names[:2] == ["oral mannose", "D-mannose therapy"] and "mannose" in names and "D-mannose" in names, "the stripped forms are tried after the names as written"


def test_the_alias_table_holds_only_exact_synonyms_whose_target_reaches_a_library_item():
    import pandas as pd
    frame = pd.read_csv(M.ALIASES_FILE, dtype=str, keep_default_na=False)
    assert list(frame.columns) == ["alias", "target", "note"] and len(frame) == len(set(M.C.norm_name(a) for a in frame["alias"])), "one line per alias"
    mapper = M.Mapper()
    concepts = M.load_concepts()
    for alias, target, note in zip(frame["alias"], frame["target"], frame["note"]):
        item = M.C.map_item(target, "", mapper.aliases.get(M.C.norm_name(target), []), mapper.lib)
        assert item.library_id or item.equivalence_group, f"{alias}: the target {target} reaches no library item"
        assert M.C.norm_name(alias) not in concepts, f"{alias} is in the table of concepts too, which is tried first, so this line would never be used"
        assert note.strip() and chr(0x2014) not in alias + target + note
        assert M.C.norm_name(alias) != M.C.norm_name(target)
        assert not any(word in alias.lower().split() for word in ("inhibitor", "inhibitors", "agents", "therapy", "diet", "steroids", "corticosteroids")), f"{alias} is a class or a regimen, not one compound"


def test_a_dose_form_or_an_alias_reaches_the_library_item_of_the_compound_and_a_class_or_a_biologic_stays_unmapped():
    mapper = M.Mapper()

    def reaches(name):
        item = mapper.map_item(name, "nutrient").item
        return item.library_id or item.equivalence_group or ""
    assert reaches("oral mannose") == reaches("mannose") == "T4:11907"
    assert reaches("high-dose pyridoxine") == reaches("pyridoxine") == "T4:06193"
    assert reaches("valproate") == reaches("valproic acid") == "T4:07006"
    assert reaches("ManNAc") == reaches("N-acetylmannosamine") == reaches("N-acetyl-D-mannosamine") == "T4:06265"
    assert reaches("sialic acid") == reaches("N-acetylneuraminic acid") == reaches("aceneuramic acid extended-release tablets") == "T4:05190"
    assert reaches("Mn2+ supplementation") == reaches("manganese sulfate") == reaches("manganese") and reaches("manganese").startswith("EQ4:")
    for unmapped in ("G-CSF", "granulocyte colony-stimulating factor", "intravenous immunoglobulin", "ketogenic diet", "corticosteroid therapy", "bisphosphonates", "cholinesterase inhibitors"):
        assert reaches(unmapped) == "", f"{unmapped} must stay unmapped"


# ---------------------------------------------------------------------------------------------------------------------------------- concepts: the names of one measure are one item
POOLS_LIBRARY_ITEMS = {"magnesium"}       # the one concept whose aliases reach library items on purpose: the salts of one metal, which no library holds as the ion


def test_the_concept_table_is_well_formed_and_holds_what_no_library_holds_as_one_item():
    import pandas as pd
    frame = pd.read_csv(M.CONCEPTS_FILE, dtype=str, keep_default_na=False)
    assert list(frame.columns) == ["alias", "concept", "note"] and len(frame) == len(set(M.C.norm_name(a) for a in frame["alias"])), "one line per alias"
    mapper = M.Mapper()
    aliases = {M.C.norm_name(a) for a in M.load_aliases()}
    by_concept = {c: set() for c in frame["concept"]}
    for alias, concept, note in zip(frame["alias"], frame["concept"], frame["note"]):
        by_concept[concept].add(M.C.norm_name(alias))
        assert note.strip() and chr(0x2014) not in alias + concept + note
        assert M.C.norm_name(alias) not in aliases, f"{alias} is in the table of aliases too, and one table must hold it"
        item = M.C.map_item(alias, "", mapper.aliases.get(M.C.norm_name(alias), []), mapper.lib)
        assert concept in POOLS_LIBRARY_ITEMS or not (item.library_id or item.equivalence_group), f"{alias} reaches a library item, so it is a synonym of the alias table and not a concept"
    for concept, names in by_concept.items():
        assert M.C.norm_name(concept) in names and len(names) >= 2, f"{concept}: the concept itself is one of its names, and a concept has at least two"
        item = M.C.map_item(concept, "", [], mapper.lib)
        assert concept in POOLS_LIBRARY_ITEMS or not (item.library_id or item.equivalence_group), f"{concept} is held by a library"


def test_the_names_of_one_measure_are_one_item_and_a_concept_comes_before_the_libraries():
    mapper = M.Mapper()

    def key(name, kind="diet"):
        return mapper.map_item(name, kind).item
    diet = {key(n).item_key for n in ("galactose-restricted diet", "dietary restriction of lactose", "dairy restriction treatment", "lactose-free diet", "Galactose restricted diet",
                                       "foods that contain galactose should be eliminated from the diet", "diet with a reduced content of galactose and lactose")}
    assert diet == {"name:galactose-restricted diet"}
    item = key("lactose-restricted diet")
    assert item.library_basis == M.CONCEPT_BASIS and item.library_name == "galactose-restricted diet" and item.library_id == "" and item.equivalence_group == "" and item.unmapped_id == item.item_key
    assert {key(n, "nutrient").item_key for n in ("magnesium", "Magnesium supplementation", "magnesium chloride", "MgCl2", "magnesium sulfate", "MgSO4", "Mg2+ supplementation",
                                                  "magnesium supplementation; magnesium L-threonate; magnesium sulfate", "oral magnesium")} == {"name:magnesium"}, "every salt is the ion"
    assert {key(n, "biologic").item_key for n in ("HSCT", "allo-HSCT", "bone marrow transplantation", "bone marrow transplant", "allogeneic stem cell transplantation",
                                                  "hematopoietic stem cell transplantation")} == {"name:hematopoietic stem cell transplantation"}
    assert {key(n, "biologic").item_key for n in ("G-CSF", "granulocyte colony stimulating factor", "Granulocyte colony-stimulating factor")} == {"name:granulocyte colony-stimulating factor"}
    assert {key(n, "approved drug").item_key for n in ("steroids", "high dose steroids", "corticosteroid therapy", "glucocorticoids")} == {"name:corticosteroids"}, "a dose form is stripped before the concept is looked up"
    assert key("SLGT2-inhibitor", "approved drug").library_name == "SGLT2 inhibitors"
    # a list of names is settled by its first name that is a concept or reaches a library, as before
    assert key("uridine; magnesium chloride", "nutrient").item_key == mapper.map_item("uridine", "nutrient").item.item_key != "name:magnesium"
    # what is not the same measure stays apart
    for apart in ("lactose-free powdered milk", "pamidronate", "zoledronic acid", "prednisolone", "pegfilgrastim", "pyridostigmine", "empagliflozin", "uridine triacetate", "ketogenic diet"):
        assert key(apart, "approved drug").library_basis != M.CONCEPT_BASIS, apart
    assert key("lactose-supported diet").item_key == key("Lactose-rich diet").item_key == "name:lactose-rich diet"
    combo = mapper.map_item("magnesium chloride plus zinc sulfate", "combination")
    assert "name:magnesium" in combo.item.item_key and combo.item.item_key.startswith("combo:"), "a part of a combination is a concept too"


def test_a_name_that_says_no_measure_is_general_care_and_a_named_measure_is_not():
    for generic in ("Dietary measures", "dietary management", "supportive care", "Treatment", "standard of care", "medical therapy", "supplementation"):
        assert M.is_generic(generic), generic
    for named in ("dietary restriction of galactose", "diet plus sevelamer", "high-dose pyridoxine", "ketogenic diet", "mannose", "dietary mannose restriction", "pyridostigmine; salbutamol"):
        assert not M.is_generic(named), named
    assert M.is_generic("treatment; therapy") is False, "a list of names is not one generic name"
    assert all(M.C.norm_name(n) == n for n in M.GENERIC_NAMES) and all(chr(0x2014) not in n for n in M.GENERIC_NAMES)


def test_the_written_table_gives_every_concept_alias_the_key_of_its_concept_and_no_generic_name_a_scope():
    path = M.Path(M.__file__).resolve().parents[1] / "evidence_graded_v5.csv.gz"
    if not path.exists():
        pytest.skip("the graded table has not been written")
    table = M.pd.read_csv(path, dtype=str, keep_default_na=False)
    concepts = M.load_concepts()
    single = table[~table["item_key"].str.startswith("combo:")]
    for row in single.itertuples(index=False):
        names = [M.C.norm_name(n) for n in M.listed_names(row.intervention_as_written)]
        hit = next((concepts[n] for n in names if n in concepts), None)
        if hit and len(M.split_listed(row.intervention_as_written)) == 1:
            assert row.item_key == "name:" + M.C.norm_name(hit), f"{row.gene} {row.intervention_as_written}: the key is {row.item_key}"
    assert set(table[table["intervention_as_written"].map(M.is_generic)]["scope"]) <= {M.GENERAL_CARE}, "a generic name is general care"
    assert "concept" in set(table["library_basis"]) and (table["library_name"].where(table["library_basis"] == "concept", "x") != "").all()


# ---------------------------------------------------------------------------------------------------------------------------------- the two forms of a gene
def form_frame(rows):
    columns = ["gene", "record_ids", "item_key", "forms_of_gene", "form", "form_label", "form_basis", "e_level_derived"]
    return M.pd.DataFrame(rows, columns=columns)


FORMS = "G1-CDG(ad):dominant;G1-CDG(ar):recessive"


def test_a_record_stays_under_the_form_it_is_about_and_an_undecided_record_is_kept_once_with_no_form():
    frame = form_frame([
        ("G1", "PMID:1", "T4:1", FORMS, "dominant", "G1-CDG(ad)", M.FORM_BASIS, "E4"), ("G1", "PMID:1", "T4:1", FORMS, "recessive", "G1-CDG(ar)", M.FORM_BASIS, "E4"),     # about the recessive form
        ("G1", "PMID:2", "T4:2", FORMS, "recessive", "G1-CDG(ar)", M.FORM_BASIS, "E3"),                                                                                  # about the dominant form, graded under the other
        ("G1", "PMID:3", "T4:3", FORMS, "dominant", "G1-CDG(ad)", M.FORM_BASIS, "E3"), ("G1", "PMID:3", "T4:3", FORMS, "recessive", "G1-CDG(ar)", M.FORM_BASIS, "E4"),     # says nothing
        ("G1", "PMID:4", "T4:4", FORMS, "dominant", "G1-CDG(ad)", M.FORM_BASIS, "E4"),                                                                                   # says nothing, graded under one unit
        ("G2", "PMID:5", "T4:5", "G2-CDG:recessive", "recessive", "G2-CDG", M.FORM_BASIS, "E4"),                                                                         # a gene with one form
    ])
    assignments = {("G1", "PMID:1"): ("recessive", "biallelic"), ("G1", "PMID:2"): ("dominant", "de novo")}
    out = M.settle_forms(frame, assignments)
    by_record = {r: g for r, g in out.groupby("record_ids")}
    assert list(by_record["PMID:1"]["form_label"]) == ["G1-CDG(ar)"] and "the record says: biallelic" in by_record["PMID:1"]["form_basis"].iloc[0]
    assert list(by_record["PMID:2"]["form_label"]) == ["G1-CDG(ad)"] and list(by_record["PMID:2"]["form"]) == ["dominant"] and "de novo" in by_record["PMID:2"]["form_basis"].iloc[0]
    three = by_record["PMID:3"]
    assert len(three) == 1 and three["form"].iloc[0] == "" and three["form_label"].iloc[0] == "" and three["form_basis"].iloc[0] == M.FORM_BASIS_UNRESOLVED and three["e_level_derived"].iloc[0] == "E4", "one copy, the stronger"
    four = by_record["PMID:4"]
    assert len(four) == 1 and four["form_label"].iloc[0] == "" and four["form_basis"].iloc[0] == M.FORM_BASIS_UNRESOLVED
    five = by_record["PMID:5"]
    assert len(five) == 1 and five["form_label"].iloc[0] == "G2-CDG" and five["form_basis"].iloc[0] == M.FORM_BASIS, "a gene with one form is left as it is"
    assert list(out.index) == list(range(len(out))) and M.settle_forms(frame, assignments).equals(out), "deterministic"
    assert M.settle_forms(form_frame([]), assignments).empty


def packet_texts():
    import gzip
    import json
    folder = M.paths_v5.work_dir() / "grading" / "packets" / "pass1"
    texts = {}
    for path in sorted(folder.glob("P1-*.jsonl.gz")):
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for line in handle:
                d = json.loads(line)
                for unit in d.get("units") or [d]:
                    for rec in unit.get("records", []):
                        texts[(unit.get("gene"), rec["id"])] = " ".join(v for _, v in rec["fields"])
    return texts


def test_every_assignment_of_a_record_to_a_form_quotes_words_that_the_record_has():
    if not (M.paths_v5.work_dir() / "grading" / "packets" / "pass1").is_dir():
        pytest.skip("the packets are not in the work folder")
    frame = M.pd.read_csv(M.FORM_ASSIGNMENTS_FILE, dtype=str, keep_default_na=False)
    assert list(frame.columns) == ["gene", "record_id", "form_class", "phrase", "note"] and not frame.duplicated(["gene", "record_id"]).any()
    texts = packet_texts()
    forms = M.C.load_forms()
    for r in frame.itertuples(index=False):
        assert r.form_class in {cls for _, cls in forms[r.gene]} and len(forms[r.gene]) > 1, f"{r.gene} is not a gene with two forms"
        assert r.phrase.lower() in texts[(r.gene, r.record_id)].lower(), f"{r.gene} {r.record_id}: the record does not say {r.phrase!r}"
        assert chr(0x2014) not in r.phrase + r.note


def test_the_written_table_gives_no_record_to_both_forms_and_empagliflozin_only_to_the_recessive_form_of_slc37a4():
    path = M.Path(M.__file__).resolve().parents[1] / "evidence_graded_v5.csv.gz"
    if not path.exists():
        pytest.skip("the graded table has not been written")
    table = M.pd.read_csv(path, dtype=str, keep_default_na=False)
    named = table[table["form_label"] != ""]
    for (gene, record, key), group in named.groupby(["gene", "record_ids", "item_key"]):
        assert group["form_label"].nunique() == 1 or len(set(group["form"])) == 1, f"{gene} {record} {key} sits under two forms"
    spot = table[(table["gene"] == "SLC37A4") & table["intervention_as_written"].str.contains("empagliflozin", case=False)]
    assert set(spot["form_label"]) == {"SLC37A4-CDG(ar)"}, "empagliflozin only under the recessive form"
    unresolved = table[table["form_label"] == ""]
    assert (unresolved["form_basis"] == M.FORM_BASIS_UNRESOLVED).all() and len(unresolved) > 0


def test_the_plus_sign_of_an_ion_is_part_of_a_name_and_a_combination_is_still_split():
    split = lambda text: [p for p in M.COMBINATION_SPLIT.split(text) if p.strip()]   # noqa: E731
    assert split("D-Gal plus Mn2+") == ["D-Gal", "Mn2+"] and split("Mn2+") == ["Mn2+"] and split("Mn2+ plus Mg2+") == ["Mn2+", "Mg2+"]
    assert split("A + B") == ["A", "B"] and split("A+B") == ["A", "B"] and split("A & B") == ["A", "B"] and split("A and B") == ["A", "B"] and split("A plus B plus C") == ["A", "B", "C"]
    assert split("vitamin D3+calcium") == ["vitamin D3", "calcium"] and split("Zn2+ + Cu2+") == ["Zn2+", "Cu2+"]
    mapper = M.Mapper()
    mapped = mapper.map_item("D-Gal plus Mn2+", "combination")
    curated = mapper.map_item("manganese plus D-galactose", "combination")
    assert mapped.item.item_key == curated.item.item_key == "combo:EQ4:EQ:metal:manganese+EQ4:EQ:sugar:D-galactose", "the same combination under two spellings has one key"
