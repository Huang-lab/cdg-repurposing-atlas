"""The benchmark's rules, checked without ever taking a score.

Every guard here is checked by asking a function why it would refuse, never by running the thing it guards.
Version 6 had a test that spawned its scorer as a subprocess and was safe only because a marker file happened to exist; remove the marker and the test suite would have re-scored the benchmark.
"""
from __future__ import annotations

import json

import pytest

from rp7 import known, library, paths
from rp7.benchmark import freeze, score, truth


def test_a_score_is_never_taken_by_a_test():
    assert score.refusal_reason() == "a score is taken by a person, not by a test"
    assert freeze.refusal_reason() == "a freeze is taken by a person, not by a test"


def test_only_the_scorer_names_the_blocks_that_were_opened():
    """Every other module is held to this by the scaffold test; this is the other half, that the scorer does name them and knows which they are."""
    assert set(score.BLOCKS) == {"development", "block_b", "block_c", "block_d"}
    assert score.BLOCKS["block_c"].parent == paths.USED_BLOCKS
    assert score.BLOCKS["block_d"].parent == paths.USED_BLOCKS
    assert set(score.HOW_EACH_BLOCK_WAS_USED) == set(score.BLOCKS)
    for how in score.HOW_EACH_BLOCK_WAS_USED.values():
        assert "used" in how or "opened" in how


def test_no_answer_key_contains_a_cdg_gene():
    """The plainest limit on everything the benchmark can say, and the one most easily forgotten."""
    from rp7.universe import cdg_genes

    key = score.answer_key()
    assert not {answer.gene for answer in key.answers} & set(cdg_genes())


def test_the_answer_key_is_what_was_measured():
    counts = score.answer_key().counts()
    assert counts["answers"] == 1209
    assert counts["by_block"] == {"block_b": 312, "block_c": 57, "block_d": 36, "development": 804}
    assert counts["known_treatments"] == {"drug": 259, "nutrient": 352}
    assert counts["genes"] == {"drug": 140, "nutrient": 183}
    assert counts["disease_groups"] == {"drug": 101, "nutrient": 107}


def test_a_thing_that_can_be_eaten_is_counted_on_one_track_only():
    """Version 6 counted 154 of its 328 drug-track answers as nutrient answers as well, so its two tracks measured overlapping things."""
    key = score.answer_key()
    on_both = {a.item for a in key.treatments(library.DRUG)} & {a.item for a in key.treatments(library.NUTRIENT)}
    assert not on_both, sorted(on_both)[:5]


def test_an_answer_says_whether_other_diseases_use_it_too():
    key = score.answer_key()
    shared = sum(1 for a in key.treatments(library.DRUG) if a.shared)
    assert shared > len(key.treatments(library.DRUG)) / 2, "most drug answers are treatments other diseases use too, which is why that list is the bar"
    assert any(not a.shared for a in key.treatments(library.DRUG)), "and some are particular to their own disease"


def test_the_methods_are_scored_with_the_gene_s_own_disease_group_held_out():
    """Without this, the one method that reads the answer keys would hand back the answer for the gene it was asked about."""
    key = score.answer_key()
    gene = next(g for g in key.genes(library.DRUG) if score.leads_for(g, library.DRUG))
    own = known.group(gene)
    for nomination in score.leads_for(gene, library.DRUG):
        if nomination.candidate.method == "borrowed":
            assert known.group(nomination.candidate.via) != own


def test_the_bar_is_the_treatments_other_diseases_use_and_not_chance():
    key = score.answer_key()
    for track in (library.DRUG, library.NUTRIENT):
        common = score.common_treatments(key, track)
        assert common and all(items for items in common.values())
        by_chance = score.expected_by_chance(key, track)
        assert 0 < by_chance < 0.1, by_chance


def test_a_rate_is_never_shown_for_a_bin_too_small_to_say():
    assert (score.ENOUGH_LEADS, score.ENOUGH_GROUPS) == (20, 8)
    assert score.MOST_FROM_ONE_GROUP == 5, "one well-studied disease cannot set a bin's figure"
    assert score.SHRINKAGE == 10


def test_the_freeze_covers_everything_a_score_depends_on():
    groups = dict(freeze.WHAT_IS_FROZEN)
    assert set(groups) == {"the protocol", "the release", "what the package reads", "the code", "what the methods proposed", "what is nominated"}
    assert any(path.name == "PROTOCOL.md" for path in groups["the protocol"])
    assert len(groups["the code"]) > 10


def test_the_protocol_was_written_before_anything_was_scored():
    """Not a matter of trust: the freeze refuses without the protocol, and the score refuses without the freeze."""
    assert (paths.PACKAGE / "PROTOCOL.md").is_file()
    text = (paths.PACKAGE / "PROTOCOL.md").read_text(encoding="utf-8")
    assert "written before it was tested" in text
    assert "No list contains a CDG gene" in text
    assert "none of it is blind" in text
    for outcome in ("better than the treatments other diseases use", "no clear difference", "worse"):
        assert outcome in text, outcome


def test_the_record_of_a_freeze_says_when_and_from_what():
    if not paths.FREEZE_RECORD.is_file():
        pytest.skip("nothing has been frozen yet")
    record = json.loads(paths.FREEZE_RECORD.read_text(encoding="utf-8"))
    for field in ("when", "commit", "nothing_was_uncommitted", "files", "sha256", "sha256_of_the_record"):
        assert field in record, field
    assert freeze.verify()["changed"] == [], "a file named by the freeze record has changed since it was taken"


def test_a_score_that_has_been_taken_is_not_taken_again():
    if not paths.SCORED_MARKER.is_file():
        pytest.skip("nothing has been scored yet")
    marker = json.loads(paths.SCORED_MARKER.read_text(encoding="utf-8"))
    assert marker["when"] and marker["freeze"] and marker["entries_scored"] > 0
    assert "scored once" in marker["note"]


def test_the_answer_key_shape_keeps_only_what_it_should():
    assert truth.KNOWN_TREATMENT == ("positive_strict", "positive_weak")
    assert truth.HARMFUL_OR_FAILED == ("contraindicated", "no_benefit")
    assert truth.SYMPTOM_RELIEF == ("symptomatic",)
    key = score.answer_key()
    assert all(a.says in ("known_treatment", "harmful_or_failed", "symptom_relief", "other") for a in key.answers)
