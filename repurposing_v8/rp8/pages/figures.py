#!/usr/bin/env python3
"""The rows of the two pictures, made from the report card, for every page and slide that draws them.

The report page and the slides draw the same figures, so the rows are made here once: one row for each thing measured, with the figure, the range the counts allow, the counts in words, and the tag
that says what the range means beside chance. A figure that cannot be told draws no dot. It is never drawn at zero.

The scale of a picture is chosen once for a whole page, from every range on it, so that two cards on one page can be compared by eye.
"""
from __future__ import annotations

from ..benchmark import report_card
from . import parts
from .parts import percent, points
from .shell import esc, number

TRACKS = report_card.TRACKS
FAMILIES = report_card.FAMILIES
BLIND = "first_look"


def tag(label: str, prefix: str = "") -> str:
    """The tag beside an answer to question one, in the colour the report card gives it."""
    cls, words = parts.label_tag(label, report_card.LABEL_TAG)
    return f'<span class="tag {esc(cls)}">{esc(prefix + words)}</span>'


# The tags beside the answers to question two. They are made from the range of a gap in the same way as the tags of question one are made from the range of a lift, and are a different set of words,
# because question two asks whether something was added, and not whether a method beats picking at random.
SWAP_TAGS = {"ahead": ("tag-ok", "a clear gain"), "none": ("tag-caution", "no clear gain"), "behind": ("tag-bad", "behind")}
PARTICULAR_TAGS = {"found": ("tag-ok", "finds some"), "none": ("tag-soft", "too few to say")}


def swap_tag(stands: str) -> str:
    cls, words = SWAP_TAGS[stands]
    return f'<span class="tag {esc(cls)}">{esc(words)}</span>'


def particular_tag(stands: str) -> str:
    cls, words = PARTICULAR_TAGS[stands]
    return f'<span class="tag {esc(cls)}">{esc(words)}</span>'


def short_counts(found: dict) -> str:
    """The counts beside a dot, short enough for a narrow column: how many leads, how many were known treatments, and what picking at random would have found."""
    if found["leads"] == 0:
        return "no lead was shown for a test gene"
    base = f"{number(found['hits'])} of {parts.plural(found['leads'], 'lead')}"
    if not found["enough_to_tell"] or found["rate"] is None:
        return base + "; too few to tell"
    return f"{base} ({percent(found['rate'])}); at random {percent(found['chance_rate'])}"


def lift_row(name: str, sub: str, found: dict, told: bool = True, caution: bool = False) -> dict:
    """One row of a lift plot from a figure of the score. A figure that cannot be told draws no dot. `caution` is whether the method may have been given part of the answers the figure was counted on."""
    drawn = told and found["enough_to_tell"] and found["rate"] is not None and found["lift"] is not None
    return {
        "name": name, "sub": sub, "lift": found["lift"] if drawn else None, "low": found["lift_low"] if drawn else None, "high": found["lift_high"] if drawn else None,
        "says": short_counts(found), "tag": parts.label_tag(found["label"], report_card.LABEL_TAG), "caution": parts.OVERLAP_TAG if caution else "",
    }


def lift_scale(facts: dict) -> tuple[float, float]:
    """One scale for every lift plot on a page: from a tenth of chance to the next power of ten above the highest range end of anything drawn."""
    ends = [facts["benchmark"]["headline"][family][track]["together"]["lift_high"] for family in FAMILIES for track in TRACKS]
    for card in facts["report"]["cards"]:
        for family in FAMILIES:
            for track in TRACKS:
                found = card["by_list"][family][track]["base_rate"]
                if found["enough_to_tell"] and found["lift_high"] is not None:
                    ends.append(found["lift_high"])
    return parts.decades_for(ends)


def status_sub(family: str, held: dict) -> str:
    return f"counted on {parts.FAMILY_WORDS[family]} ({parts.status_words(family, held)})"


def together_rows(facts: dict, track: str) -> list[dict]:
    """What every method together did on each of the three families of lists, the most trusted first."""
    rows = []
    for family in FAMILIES:
        held = facts["benchmark"]["headline"][family][track]
        rows.append(lift_row("Every method together", status_sub(family, held), held["together"], caution=bool(report_card.methods_that_overlap(facts["report"]["cards"], family, track))))
    return rows


def method_rows(facts: dict, track: str) -> list[dict]:
    """Each method that can be tested, on the most trusted list that has enough leads to tell, the blind ones first and then by how far above chance."""
    chosen = []
    for card in facts["report"]["cards"]:
        if not card["can_be_tested"]:
            continue
        headline = card["headline"][track]
        found = headline["figures"]
        told = headline["family"] is not None
        family = headline["counted_on"]
        sub = status_sub(family, facts["benchmark"]["headline"][family][track]) if family else "no lead of this kind was shown for a test gene"
        rank = (0 if told and headline["family"] == BLIND else 1 if told else 2, -(found["lift"] or 0.0), card["method"])
        chosen.append((rank, lift_row(card["title"], sub, found, told, bool(report_card.overlap_on(card, family, track)))))
    return [row for _, row in sorted(chosen, key=lambda pair: pair[0])]


def method_groups(facts: dict, track: str) -> dict[str, list[dict]]:
    """Each method that can be tested, grouped by the list its figure was counted on, so that a picture can say what each group is once and need not say it on every row.

    A method sits in the group of the most trusted list that has enough of its leads to tell; one that no list can tell sits with the list that holds the most of them, with no dot, and the counts say so.
    """
    groups: dict[str, list[tuple[tuple, dict]]] = {family: [] for family in FAMILIES}
    for card in facts["report"]["cards"]:
        if not card["can_be_tested"]:
            continue
        headline = card["headline"][track]
        found = headline["figures"]
        told = headline["family"] is not None
        family = headline["counted_on"]
        if family is None:
            continue
        groups[family].append(((0 if told else 1, -(found["lift"] or 0.0), card["method"]), lift_row(card["title"], "", found, told, bool(report_card.overlap_on(card, family, track)))))
    return {family: [row for _, row in sorted(rows, key=lambda pair: pair[0])] for family, rows in groups.items() if rows}


def gap_rows(facts: dict, track: str) -> list[dict]:
    """What the swap of the methods' best leads into the common list did, on each of the three families of lists."""
    rows = []
    for family in FAMILIES:
        held = facts["benchmark"]["headline"][family][track]
        swap = held["together"]["slot_swap"]
        rows.append({
            "name": "Every method together", "sub": f"{status_sub(family, held)}; for this swap, the smallest gap it could see is {points(swap['smallest_gap_detectable'])}",
            "value": swap["net_share"], "low": swap["low"], "high": swap["high"],
            "says": f"{parts.swap_counts(swap)}; chance alone would do this {parts.one_in(swap['p'])}",
        })
    return rows


def gap_limits(facts: dict) -> float:
    """The widest gap any picture of the swap has to hold, so that every track is drawn on one scale."""
    return parts.gap_scale([facts["benchmark"]["headline"][family][track]["together"]["slot_swap"][key] for family in FAMILIES for track in TRACKS for key in ("low", "high", "net_share")])
