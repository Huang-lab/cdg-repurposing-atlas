#!/usr/bin/env python3
"""The arithmetic of the benchmark, as pure functions of counts, so that every figure can be checked by hand on a made-up case.

Nothing here reads a file, names an answer list or knows what a method is. A caller hands in what each disease group contributed and gets back a figure, a range and a label.
That separation is the point. In version 7 the figure published for a kind of lead was worked out inside a function that also decided which leads to look at, and it counted at most five leads
from a disease group and kept the right ones first; nothing small enough to check by hand could have shown that, because the rule was buried in the loop that gathered the leads.

**One base rate, counted honestly.** The base rate of a kind of lead is the known treatments among every lead it showed for the test genes, the gene's own disease group held out, with nothing dropped.
Its range comes from resampling whole disease groups, because two genes that cause one disorder are not two independent facts. The same resample gives the lift over what picking at random would have found,
worked out for the same leads, so the range of the lift is consistent with the range of the rate.

**Two questions.** Is a method better than guessing (question one)? Does it add something that knowing the common treatments does not (question two)? Question two is answered by swapping the last
slots of the common list's first ten for the method's first leads, and by the answers particular to one disease, which the common list cannot contain.
Neither question is a gate: a method that answers neither well is still shown, with its figures.

**What is printed beside every comparison.** The smallest gap that these data could have detected, because a result of "no clear difference" from a test that could not have seen a gap of the size
that matters says nothing about the method.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

import numpy as np

DRAWS = 10_000
SEED = 20261208
# A figure with fewer leads than this, or from fewer disease groups than that, shows its counts and the words "too few to tell", and never a rate, a range, a chance rate or a lift.
ENOUGH_LEADS, ENOUGH_GROUPS = 20, 8
TOP = 10
# How many of the last slots of the common list's first ten are given to the method.
SLOT_SWAP_K = 3
# The rule of three: when no lead in a set was right, the rate cannot be more than this many divided by the number of leads, at 95%.
NO_HIT_UPPER_BOUND = 3.0
# Two-sided 5% and 80% power, for the smallest gap a comparison could have detected.
Z_ALPHA, Z_POWER = 1.959964, 0.841621

TIERS = ("one", "two or three", "four or more")

LABELS = ("better than guessing", "not distinguishable from guessing", "worse than guessing", "too few to tell", "cannot be tested")


def tier_of(groups_using_it: int) -> str:
    """How popular an answer is: how many disease groups use it, its own included."""
    if groups_using_it < 1:
        raise ValueError("an answer is used by at least its own disease group")
    return TIERS[0] if groups_using_it == 1 else TIERS[1] if groups_using_it <= 3 else TIERS[2]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A base rate and its range
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Tally:
    """What one disease group contributes to one figure: its leads, the leads that were known treatments, and how many a random pick of the same leads would have got right."""

    leads: int
    hits: int
    expected: float


def tally(outcomes: Sequence[int], chances: Sequence[float]) -> Tally:
    """One group's leads, each a 1 or a 0, with the chance that a random catalogue item would have been right for that lead's gene."""
    if len(outcomes) != len(chances):
        raise ValueError("every lead needs its chance")
    return Tally(leads=len(outcomes), hits=int(sum(outcomes)), expected=float(sum(chances)))


@dataclass(frozen=True)
class Estimate:
    """A base rate: counts, a rate, its range and its lift over chance, all from the same leads.

    Where there are too few leads to tell (`enough_to_tell` is false) only the counts are given: the leads, the known treatments, the disease groups and how many a random pick would have found.
    The rate, the group-balanced rate, the range, the chance rate and the lift are all `None`, because a rate such as 3 in 11, printed to a few places, invites a reading it cannot bear,
    and a reader who wants to divide the two counts can.
    """

    leads: int
    hits: int
    groups: int
    rate: float | None
    low: float | None
    high: float | None
    group_balanced: float | None
    expected_hits: float
    chance_rate: float | None
    lift: float | None
    lift_low: float | None
    lift_high: float | None
    enough_to_tell: bool

    def as_dict(self) -> dict:
        return {key: (round(value, 6) if isinstance(value, float) else value) for key, value in self.__dict__.items()}


def _percentiles(values: np.ndarray) -> tuple[float, float]:
    """The 2.5th and 97.5th of the draws, as order statistics, so the figure never depends on how a library interpolates."""
    ordered = np.sort(values)
    return float(ordered[int(0.025 * len(ordered))]), float(ordered[int(0.975 * len(ordered))])


def resample(tallies: Mapping[str, Tally], draws: int = DRAWS, seed: int = SEED) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Draw whole disease groups with replacement, `draws` times, and return the leads, the known treatments and the expected treatments of each draw.

    The draw is one array of group indices, so it costs one call however many leads there are, and it is the same draw for every figure taken from it.
    """
    groups = sorted(tallies)
    leads = np.array([tallies[g].leads for g in groups], dtype=np.int64)
    hits = np.array([tallies[g].hits for g in groups], dtype=np.int64)
    expected = np.array([tallies[g].expected for g in groups], dtype=np.float64)
    if not groups:
        zero = np.zeros(draws)
        return zero, zero, zero
    picked = np.random.default_rng(seed).integers(0, len(groups), size=(draws, len(groups)))
    return leads[picked].sum(axis=1), hits[picked].sum(axis=1), expected[picked].sum(axis=1)


def estimate(tallies: Mapping[str, Tally], draws: int = DRAWS, seed: int = SEED) -> Estimate:
    """The base rate of every lead given, with its range and lift. No group is capped and no lead is dropped.

    The range comes from resampling whole disease groups. Where no lead at all was right, that resample cannot move, so the upper end of the range is the rule of three instead (see below).
    """
    given = {g: t for g, t in tallies.items() if t.leads > 0}
    leads = sum(t.leads for t in given.values())
    hits = sum(t.hits for t in given.values())
    expected = sum(t.expected for t in given.values())
    if not leads:
        return Estimate(0, 0, 0, None, None, None, None, 0.0, None, None, None, None, False)
    if leads < ENOUGH_LEADS or len(given) < ENOUGH_GROUPS:
        return Estimate(leads, hits, len(given), None, None, None, None, expected, None, None, None, None, False)

    rate = hits / leads
    balanced = sum(t.hits / t.leads for t in given.values()) / len(given)
    chance = expected / leads if expected else None
    lift = hits / expected if expected else None
    draw_leads, draw_hits, draw_expected = resample(given, draws, seed)
    usable = draw_leads > 0
    low, high = _percentiles(draw_hits[usable] / draw_leads[usable])
    lift_low = lift_high = None
    has_chance = draw_expected > 0
    if has_chance.any():
        lift_low, lift_high = _percentiles(draw_hits[has_chance] / draw_expected[has_chance])
    if hits == 0:
        # Resampling cannot make a lead right that no group had right, so every draw says zero and the range would have no width, which is not what the data say:
        # a kind with no hit among leads that chance would have got one right in, say, one time in three has shown nothing about being worse than guessing.
        # The upper end is then the rule of three, the most a rate can be when none in this many was right, at 95%: three divided by the leads, and three divided by the hits chance would have found.
        high = max(high, NO_HIT_UPPER_BOUND / leads)
        if lift_high is not None and expected > 0:
            lift_high = max(lift_high, NO_HIT_UPPER_BOUND / expected)
    return Estimate(leads, hits, len(given), rate, low, high, balanced, expected, chance, lift, lift_low, lift_high, True)


def question_one(found: Estimate, testable: bool = True) -> str:
    """Whether a kind of lead, or a method, is better than guessing: the range of its lift over chance against 1.

    It is the range of the lift and not the range of the rate set beside a fixed chance rate, because the genes that a resample draws change what chance would have found, and the two have to move together.
    """
    if not testable:
        return "cannot be tested"
    if not found.enough_to_tell or found.lift_low is None or found.lift_high is None:
        return "too few to tell"
    if found.lift_low > 1.0:
        return "better than guessing"
    if found.lift_high < 1.0:
        return "worse than guessing"
    return "not distinguishable from guessing"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Comparing a method with the common list
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class GeneView:
    """One test gene, as a comparison sees it."""

    gene: str
    group: str
    wanted: frozenset[str]                       # every known treatment of this gene on the track
    common: Sequence[str]                        # the common list for this gene, its own disease group left out, best first
    own: Sequence[str]                           # what the method shows for this gene, best first, in the order a reader sees it
    particular: frozenset[str] = frozenset()     # the answers that no other disease group uses
    wanted_by_tier: Mapping[str, frozenset[str]] = field(default_factory=dict)


def hit(wanted: frozenset[str] | set[str], items: Sequence[str]) -> int:
    return int(bool(set(wanted) & set(items)))


def swapped(common: Sequence[str], own: Sequence[str], k: int = SLOT_SWAP_K, top: int = TOP) -> list[str]:
    """The common list's first ten with its last `k` slots given to the method's first leads that the kept slots do not already hold.

    If the method has fewer than `k` such leads the remaining slots keep the common list's own items, so a method that says little can never take a place from the common list for nothing.
    """
    keep = list(common[: top - k])
    held = set(keep)
    added = [item for item in own if item not in held][:k]
    held |= set(added)
    refill = [item for item in common[top - k: top] if item not in held][: k - len(added)]
    return keep + added + refill


def _pooled_ratio(per_group: Mapping[str, tuple[float, int]], draws: int, seed: int) -> tuple[float | None, float | None, float | None, np.ndarray]:
    """A pooled mean of per-gene values, from (sum, count) per disease group, with the range from resampling groups and the draws themselves."""
    groups = sorted(per_group)
    totals = sum(per_group[g][1] for g in groups)
    if not groups or not totals:
        return None, None, None, np.zeros(0)
    sums = np.array([per_group[g][0] for g in groups], dtype=np.float64)
    counts = np.array([per_group[g][1] for g in groups], dtype=np.int64)
    picked = np.random.default_rng(seed).integers(0, len(groups), size=(draws, len(groups)))
    draw_counts = counts[picked].sum(axis=1)
    usable = draw_counts > 0
    values = sums[picked].sum(axis=1)[usable] / draw_counts[usable]
    low, high = _percentiles(values)
    return float(sums.sum() / totals), low, high, values


def sign_flip_p(difference_by_group: Mapping[str, float], draws: int = DRAWS, seed: int = SEED) -> float:
    """How often flipping the sign of each disease group's difference at random gives a mean at least as large as the one observed. One-sided, each group counted once."""
    differences = np.array([difference_by_group[g] for g in sorted(difference_by_group)], dtype=np.float64)
    if not len(differences):
        return 1.0
    observed = differences.mean()
    signs = np.random.default_rng(seed).integers(0, 2, size=(draws, len(differences))) * 2 - 1
    flipped = (signs * differences).mean(axis=1)
    return float((1 + int((flipped >= observed - 1e-12).sum())) / (1 + draws))


def smallest_gap_detectable(draws_of_the_gap: np.ndarray) -> float | None:
    """The smallest true gap this data could have detected with 80% power at the 5% level, from how much the gap moves when disease groups are resampled."""
    if len(draws_of_the_gap) < 2:
        return None
    return float((Z_ALPHA + Z_POWER) * np.std(draws_of_the_gap, ddof=1))


@dataclass(frozen=True)
class Swap:
    """What giving a method the last slots of the common list's first ten does, counted in genes."""

    genes: int
    groups: int
    gained: int
    lost: int
    net: int
    net_share: float | None
    low: float | None
    high: float | None
    p: float
    smallest_gap_detectable: float | None

    def as_dict(self) -> dict:
        return {key: (round(value, 6) if isinstance(value, float) else value) for key, value in self.__dict__.items()}


def slot_swap(views: Sequence[GeneView], k: int = SLOT_SWAP_K, draws: int = DRAWS, seed: int = SEED) -> Swap:
    """For each gene: does the common list's first ten, with its last `k` slots given to the method, hold a known treatment when the common list's own first ten does not, or the other way round?

    The sign-flip p value is printed and is not a gate: what it answers is whether the net gain could be chance, and the smallest detectable gap says whether it could have been seen at all.
    """
    per_group: dict[str, list[float]] = {}
    gained = lost = 0
    for view in views:
        delta = hit(view.wanted, swapped(view.common, view.own, k)) - hit(view.wanted, view.common[:TOP])
        gained += int(delta > 0)
        lost += int(delta < 0)
        total = per_group.setdefault(view.group, [0.0, 0])
        total[0] += delta
        total[1] += 1
    pooled = {g: (s, int(n)) for g, (s, n) in per_group.items()}
    share, low, high, values = _pooled_ratio(pooled, draws, seed)
    p = sign_flip_p({g: s / n for g, (s, n) in pooled.items()}, draws, seed)
    return Swap(len(views), len(pooled), gained, lost, gained - lost, share, low, high, p, smallest_gap_detectable(values))


@dataclass(frozen=True)
class Found:
    """Genes with at least one answer of some kind, and how many of those have one in the first ten."""

    genes: int
    groups: int
    found: int
    share: float | None
    low: float | None
    high: float | None
    smallest_gap_detectable: float | None

    def as_dict(self) -> dict:
        return {key: (round(value, 6) if isinstance(value, float) else value) for key, value in self.__dict__.items()}


def found_in_first_ten(views: Sequence[GeneView], answers_of, lists_of, draws: int = DRAWS, seed: int = SEED) -> Found:
    """Of the genes that have an answer of a given kind, how many have one of them among the first ten of a list.

    `answers_of(view)` is the set of answers that count for a gene, and `lists_of(view)` the list to look in. A gene with no such answer is not part of this figure.
    """
    per_group: dict[str, list[float]] = {}
    genes = found = 0
    for view in views:
        wanted = answers_of(view)
        if not wanted:
            continue
        genes += 1
        got = hit(wanted, lists_of(view)[:TOP])
        found += got
        total = per_group.setdefault(view.group, [0.0, 0])
        total[0] += got
        total[1] += 1
    pooled = {g: (s, int(n)) for g, (s, n) in per_group.items()}
    share, low, high, values = _pooled_ratio(pooled, draws, seed)
    return Found(genes, len(pooled), found, share, low, high, smallest_gap_detectable(values))


def share_with_a_known_treatment(views: Sequence[GeneView], lists_of, draws: int = DRAWS, seed: int = SEED) -> dict:
    """The registered measure of version 7, kept as context: the share of test genes that have a known treatment in the first ten leads of a list.

    The group-balanced mean is what version 7 published as the headline and its range came from the pooled draws; both are given here.
    """
    per_group: dict[str, list[float]] = {}
    for view in views:
        total = per_group.setdefault(view.group, [0.0, 0])
        total[0] += hit(view.wanted, lists_of(view)[:TOP])
        total[1] += 1
    pooled = {g: (s, int(n)) for g, (s, n) in per_group.items()}
    share, low, high, _values = _pooled_ratio(pooled, draws, seed)
    balanced = sum(s / n for s, n in pooled.values()) / len(pooled) if pooled else None
    return {"genes": sum(n for _s, n in pooled.values()), "groups": len(pooled), "genes_with_one": int(sum(s for s, _n in pooled.values())),
            "share": share, "low": low, "high": high, "group_balanced": balanced}


def difference_from(views: Sequence[GeneView], lists_of, others_of, draws: int = DRAWS, seed: int = SEED) -> dict:
    """A method's share of genes with a known treatment in the first ten, minus another list's, with the sign-flip p of version 7's registered test and the smallest gap it could have seen."""
    per_group: dict[str, list[float]] = {}
    for view in views:
        delta = hit(view.wanted, lists_of(view)[:TOP]) - hit(view.wanted, others_of(view)[:TOP])
        total = per_group.setdefault(view.group, [0.0, 0])
        total[0] += delta
        total[1] += 1
    pooled = {g: (s, int(n)) for g, (s, n) in per_group.items()}
    share, low, high, values = _pooled_ratio(pooled, draws, seed)
    by_group = {g: s / n for g, (s, n) in pooled.items()}
    balanced = sum(by_group.values()) / len(by_group) if by_group else None
    return {"difference": share, "low": low, "high": high, "group_balanced_difference": balanced, "p": sign_flip_p(by_group, draws, seed),
            "smallest_gap_detectable": smallest_gap_detectable(values)}


def chance_of_ten(wanted_counts: Sequence[int], size: int, top: int = TOP) -> float:
    """What picking `top` catalogue items at random would find: the mean over genes of the chance that at least one is a known treatment, worked out and not simulated."""
    rates = []
    for count in wanted_counts:
        missing = 1.0
        for i in range(top):
            missing *= (size - count - i) / (size - i)
        rates.append(1 - missing)
    return sum(rates) / len(rates) if rates else 0.0


__all__ = [
    "DRAWS", "SEED", "ENOUGH_LEADS", "ENOUGH_GROUPS", "TOP", "SLOT_SWAP_K", "TIERS", "LABELS", "tier_of", "Tally", "tally", "Estimate", "estimate", "resample", "question_one",
    "GeneView", "hit", "swapped", "sign_flip_p", "smallest_gap_detectable", "Swap", "slot_swap", "Found", "found_in_first_ten", "share_with_a_known_treatment", "difference_from", "chance_of_ten",
]
