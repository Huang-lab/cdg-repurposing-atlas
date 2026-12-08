"""The arithmetic of the benchmark, on cases small enough to check by hand.

Each of these is a case where the answer can be worked out on paper, so that a figure on a page is never the first place a mistake in the arithmetic would be seen.
The first one is the case that version 7's arithmetic got wrong: its published base rate of a kind of lead counted at most five leads from any one disease group and kept the right ones first,
and nothing small enough to check by hand ever asked what that did to a group with many leads and few hits.
"""
from __future__ import annotations

import random

import numpy as np
import pytest

from rp8.benchmark import estimators as est
from rp8.benchmark.estimators import GeneView, Tally


def how_version_7_counted(outcomes_by_group: dict[str, list[int]], cap: int = 5) -> tuple[int, int]:
    """Version 7's way, written out here so that this file shows what it did: no more than `cap` leads from a group, the right ones first."""
    hits = total = 0
    for outcomes in outcomes_by_group.values():
        kept = sorted(outcomes, reverse=True)[:cap]
        hits += sum(kept)
        total += len(kept)
    return hits, total


def test_every_lead_is_counted_and_the_old_five_lead_cap_is_gone():
    """Eight groups show ten leads each and three leads of one group are right. Every lead counted, that is 3 in 80. Version 7's way gave 3 in 40, twice as good."""
    outcomes = {"A": [1, 1, 1, 0, 0, 0, 0, 0, 0, 0], **{f"B{i}": [0] * 10 for i in range(7)}}
    assert how_version_7_counted(outcomes) == (3, 40)
    found = est.estimate({g: est.tally(o, [0.01] * len(o)) for g, o in outcomes.items()})
    assert (found.leads, found.hits, found.groups) == (80, 3, 8)
    assert found.enough_to_tell
    assert found.rate == pytest.approx(0.0375) and found.rate == 3 / 80


def test_a_group_with_many_leads_counts_in_proportion_to_its_leads():
    outcomes = {"few": [1, 1], **{f"many{i}": [0] * 14 for i in range(7)}}
    found = est.estimate({g: est.tally(o, [0.01] * len(o)) for g, o in outcomes.items()})
    assert (found.leads, found.hits, found.groups) == (100, 2, 8)
    assert found.rate == pytest.approx(2 / 100), "the many leads of seven groups are many leads"
    assert found.group_balanced == pytest.approx((1.0 + 0.0) / 8), "the group-balanced mean is printed beside it and answers a different question"


def tallies(groups: int = 12, leads: int = 10, hit_every: int = 4, chance: float = 0.01) -> dict[str, Tally]:
    return {f"g{i:02d}": Tally(leads=leads, hits=1 if i % hit_every == 0 else 0, expected=leads * chance) for i in range(groups)}


def test_the_range_brackets_the_rate_and_the_lift_is_worked_out_from_the_same_leads():
    found = est.estimate(tallies())
    assert (found.leads, found.hits, found.groups) == (120, 3, 12)
    assert found.enough_to_tell
    assert found.low <= found.rate <= found.high
    assert found.expected_hits == pytest.approx(1.2)
    assert found.chance_rate == pytest.approx(0.01)
    assert found.lift == pytest.approx(3 / 1.2)
    assert found.lift_low <= found.lift <= found.lift_high


def test_a_figure_is_the_same_every_time_and_does_not_depend_on_the_order_groups_were_given():
    one = tallies()
    shuffled = dict(random.Random(3).sample(sorted(one.items()), len(one)))
    assert est.estimate(one) == est.estimate(shuffled) == est.estimate(one)


def test_every_group_hit_gives_a_range_with_no_width():
    found = est.estimate({f"g{i}": Tally(leads=5, hits=5, expected=0.05) for i in range(10)})
    assert (found.rate, found.low, found.high) == (1.0, 1.0, 1.0)


def test_a_kind_with_too_few_leads_or_too_few_diseases_shows_counts_and_no_rate():
    """Too few to tell is counts and nothing else: not a rate to a few places, not a range, not a chance rate, not a lift. The expected count stays, because it is a count."""
    few_leads = est.estimate({f"g{i}": Tally(leads=1, hits=0, expected=0.01) for i in range(10)})
    one_disease = est.estimate({"only": Tally(leads=500, hits=10, expected=5.0)})
    for found, counts in ((few_leads, (10, 0, 10)), (one_disease, (500, 10, 1))):
        assert not found.enough_to_tell and (found.leads, found.hits, found.groups) == counts
        assert (found.rate, found.group_balanced, found.low, found.high, found.chance_rate, found.lift, found.lift_low, found.lift_high) == (None,) * 8
        assert est.question_one(found) == "too few to tell"
    assert one_disease.expected_hits == pytest.approx(5.0)
    nothing = est.estimate({})
    assert nothing.leads == 0 and nothing.rate is None and not nothing.enough_to_tell
    assert (est.ENOUGH_LEADS, est.ENOUGH_GROUPS) == (20, 8)


@pytest.mark.parametrize("leads_each,groups,enough", [(3, 7, False), (3, 8, True), (2, 10, True), (2, 9, False), (1, 20, True)])
def test_the_edge_of_too_few_to_tell_is_twenty_leads_in_eight_groups(leads_each, groups, enough):
    found = est.estimate({f"g{i:02d}": Tally(leads=leads_each, hits=0, expected=0.1) for i in range(groups)})
    assert found.enough_to_tell is enough
    assert (found.rate is not None) is enough and (found.chance_rate is not None) is enough


def test_the_label_for_question_one_is_the_range_of_the_lift_against_one():
    def build(lift_low, lift_high, enough=True):
        return est.Estimate(100, 5, 10, 0.05, 0.01, 0.1, 0.05, 2.0, 0.02, 2.5, lift_low, lift_high, enough)

    assert est.question_one(build(1.2, 4.0)) == "better than guessing"
    assert est.question_one(build(0.5, 4.0)) == "not distinguishable from guessing"
    assert est.question_one(build(0.0, 0.8)) == "worse than guessing"
    assert est.question_one(build(None, None, enough=False)) == "too few to tell"
    assert est.question_one(build(1.2, 4.0), testable=False) == "cannot be tested", "a method that cannot be tested is not labelled by figures it does not have"
    assert set(est.LABELS) == {"better than guessing", "not distinguishable from guessing", "worse than guessing", "too few to tell", "cannot be tested"}


def test_a_lead_kind_far_better_than_chance_is_labelled_better_and_one_at_chance_is_not():
    well = est.estimate({f"g{i}": Tally(leads=10, hits=5, expected=0.1) for i in range(12)})
    assert est.question_one(well) == "better than guessing"
    at_chance = est.estimate({f"g{i}": Tally(leads=100, hits=1, expected=1.0) for i in range(12)})
    assert est.question_one(at_chance) == "not distinguishable from guessing"


def test_tiers_are_how_many_disease_groups_use_an_answer():
    assert [est.tier_of(n) for n in (1, 2, 3, 4, 9)] == ["one", "two or three", "two or three", "four or more", "four or more"]
    with pytest.raises(ValueError):
        est.tier_of(0)
    assert est.TIERS == ("one", "two or three", "four or more")


def test_picking_ten_at_random_is_worked_out_and_not_simulated():
    """One answer among a hundred items: the chance that ten picks miss it is 90 in 100, because the ten products telescope."""
    assert est.chance_of_ten([1], 100) == pytest.approx(0.10)
    assert est.chance_of_ten([], 100) == 0.0
    assert est.chance_of_ten([1, 1], 100) == pytest.approx(0.10)


# -- the common list, and what giving a method its last slots does ---------------------------------------------------------------------------------------------

COMMON = list("abcdefghij")


def test_the_last_three_slots_go_to_the_method_and_the_kept_slots_are_not_repeated():
    assert est.swapped(COMMON, ["x", "y", "z", "w"]) == list("abcdefg") + ["x", "y", "z"]
    assert est.swapped(COMMON, ["a", "x", "b", "y", "z"]) == list("abcdefg") + ["x", "y", "z"], "a lead the kept slots already hold takes no new slot"


def test_a_method_with_little_to_say_leaves_the_common_list_its_own_slots():
    assert est.swapped(COMMON, ["x"]) == list("abcdefg") + ["x", "h", "i"]
    assert est.swapped(COMMON, []) == COMMON
    assert est.swapped(COMMON, ["h", "x"]) == list("abcdefg") + ["h", "x", "i"], "a lead the common list had in a freed slot takes it, and is not counted twice"


def view(gene, group, wanted, own, common=COMMON, **extra):
    return GeneView(gene=gene, group=group, wanted=frozenset(wanted), common=common, own=own, **extra)


def test_swapping_counts_a_treatment_gained_and_a_treatment_lost():
    views = [
        view("G1", "g1", {"x"}, ["x"]),                      # the method finds what the common list does not
        view("G2", "g2", {"c"}, []),                         # the common list already held it in a kept slot
        view("G3", "g3", {"i"}, ["x", "y", "z"]),            # the common list had it in slot nine and the swap took the slot away
        view("G4", "g4", {"zz"}, ["x"]),                     # nobody has it
    ]
    done = est.slot_swap(views)
    assert (done.genes, done.groups, done.gained, done.lost, done.net) == (4, 4, 1, 1, 0)
    assert done.net_share == pytest.approx(0.0)
    assert done.p > 0.4, "no net gain is no evidence of one"


def test_a_method_that_adds_what_the_common_list_lacks_gains_and_the_gain_is_evidence_across_diseases():
    views = [view(f"G{i}", f"g{i}", {"x"}, ["x"]) for i in range(12)]
    done = est.slot_swap(views)
    assert (done.gained, done.lost, done.net) == (12, 0, 12)
    assert done.net_share == pytest.approx(1.0) and (done.low, done.high) == (1.0, 1.0)
    assert done.p < 0.01


def test_a_gain_in_one_disease_counts_once_in_the_sign_flip_however_many_genes_it_has():
    one_disease = [view(f"G{i}", "same", {"x"}, ["x"]) for i in range(12)]
    others = [view(f"H{i}", f"h{i}", {"zz"}, ["x"]) for i in range(11)]
    done = est.slot_swap(one_disease + others)
    assert done.gained == 12 and done.groups == 12
    assert done.p > 0.0004, "twelve genes of one disorder are one fact, not twelve"


def test_what_a_comparison_could_have_detected_is_printed_and_shrinks_with_more_diseases():
    def spread(groups):
        return [view(f"G{i}", f"g{i}", {"x"} if i % 3 == 0 else {"zz"}, ["x"]) for i in range(groups)]

    small, large = est.slot_swap(spread(12)), est.slot_swap(spread(120))
    assert small.smallest_gap_detectable and large.smallest_gap_detectable
    assert large.smallest_gap_detectable < small.smallest_gap_detectable
    assert est.smallest_gap_detectable(np.zeros(1)) is None


def test_answers_particular_to_one_disease_are_found_by_a_method_and_never_by_the_common_list():
    views = [
        view("G1", "g1", {"a", "p1"}, ["p1"], particular=frozenset({"p1"})),
        view("G2", "g2", {"b", "p2"}, ["q"], particular=frozenset({"p2"})),
        view("G3", "g3", {"c"}, ["c"]),                      # no particular answer: not part of this figure
    ]
    own = est.found_in_first_ten(views, lambda v: v.particular, lambda v: v.own)
    common = est.found_in_first_ten(views, lambda v: v.particular, lambda v: v.common)
    assert (own.genes, own.found) == (2, 1)
    assert (common.genes, common.found) == (2, 0), "the common list is built from what other diseases use, so it holds nothing particular to this one"


def test_the_registered_share_of_version_7_is_kept_as_context_and_its_difference_is_signed():
    views = [view("G1", "g1", {"x"}, ["x"]), view("G2", "g2", {"c"}, []), view("G3", "g3", {"q"}, ["q"])]
    mine = est.share_with_a_known_treatment(views, lambda v: v.own)
    theirs = est.share_with_a_known_treatment(views, lambda v: v.common)
    assert (mine["genes"], mine["genes_with_one"]) == (3, 2) and (theirs["genes"], theirs["genes_with_one"]) == (3, 1)
    gap = est.difference_from(views, lambda v: v.own, lambda v: v.common)
    assert gap["difference"] == pytest.approx(1 / 3) and gap["group_balanced_difference"] == pytest.approx(1 / 3)


def test_the_sign_flip_is_one_sided_deterministic_and_counts_each_disease_once():
    assert est.sign_flip_p({}) == 1.0
    all_up = {f"g{i}": 1.0 for i in range(12)}
    assert est.sign_flip_p(all_up) == est.sign_flip_p(all_up) and est.sign_flip_p(all_up) < 0.01
    all_down = {f"g{i}": -1.0 for i in range(12)}
    assert est.sign_flip_p(all_down) > 0.99
    assert est.sign_flip_p({"g": 0.0}) == pytest.approx(1.0), "no difference is no evidence"


def test_a_resample_is_the_same_draw_every_time():
    a = est.resample(tallies(), draws=50)
    b = est.resample(tallies(), draws=50)
    assert all((x == y).all() for x, y in zip(a, b))
    assert est.resample({}, draws=5)[0].tolist() == [0.0] * 5


def test_a_kind_with_no_hit_is_not_called_worse_than_guessing_unless_chance_would_have_got_some():
    """Resampling groups that all say zero gives a range with no width, and "worse than guessing" from it would be a claim the data cannot back: three leads in a thousand chance would have got right is not one."""
    nothing_found = {f"g{i}": Tally(leads=10, hits=0, expected=0.05) for i in range(20)}       # 200 leads, chance expected to get 1 right
    found = est.estimate(nothing_found)
    assert found.hits == 0 and found.enough_to_tell
    assert found.high == pytest.approx(3 / 200), "the rule of three: the most a rate can be when none of 200 was right"
    assert found.lift_high == pytest.approx(3 / 1.0), "three over the hits chance would have found"
    assert est.question_one(found) == "not distinguishable from guessing"

    chance_would_have_found_many = {f"g{i}": Tally(leads=10, hits=0, expected=2.0) for i in range(20)}   # 200 leads, chance expected to get 40 right
    clear = est.estimate(chance_would_have_found_many)
    assert clear.lift_high == pytest.approx(3 / 40)
    assert est.question_one(clear) == "worse than guessing"


def test_the_rule_of_three_changes_nothing_when_a_lead_was_right(monkeypatch):
    """It is for the case where the resample cannot move. Where one lead was right the range is what the resample gave, whatever number the rule is given."""
    with_hits = {f"g{i}": Tally(leads=10, hits=1 if i < 5 else 0, expected=0.05) for i in range(20)}
    as_it_is = est.estimate(with_hits)
    monkeypatch.setattr(est, "NO_HIT_UPPER_BOUND", 1000.0)
    assert est.estimate(with_hits) == as_it_is
