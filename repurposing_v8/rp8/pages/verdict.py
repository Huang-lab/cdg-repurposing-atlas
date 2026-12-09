#!/usr/bin/env python3
"""What the benchmark found, said in plain words, from the figures of the facts and from nothing else.

The landing page, the benchmark page and the slides all say what the result was. If each wrote its own sentences, one of them would one day say something the others do not, so the sentences are made here,
once, and the pages take them. Every number in a sentence is read from the facts at the moment the sentence is made, and a sentence says what limits the number in the same breath.

The result is told in the order a reader asks about it:

1. how the standard came about, and when it was fixed (it was written after the last release's result, and fixed before anything in this one was scored);
2. what the methods did together on the one list that nobody had seen before, if that list is large enough to call blind, and what that is worth in plain terms;
3. whether they added anything to a plain list of the treatments that other diseases use, by the swap and by the answers only one disease uses (the older pooled comparison is said as context);
4. which method has the highest figure on that list, and how few disease groups carry it;
5. what cannot be called blind, and why;
6. which methods read something that some of the answers also come from;
7. what every figure on the older lists is, and what the published records of the CDG genes say, which is not blind;
8. which methods say nothing about the CDG genes at all.

A sentence that would need a figure the facts do not hold is not made. It is left out, and a test says which ones were.
"""
from __future__ import annotations

from ..benchmark import report_card
from . import parts
from .parts import one_in, percent, plural, points, signed_share, times
from .shell import number

BLIND = "first_look"
# The four answers to question one, in the order a reader meets them, each as it is said inside a sentence about a number of methods.
LABEL_ORDER = ("better than guessing", "not distinguishable from guessing", "worse than guessing", "too few to tell")


def _cards(facts: dict) -> dict:
    return {card["method"]: card for card in facts["report"]["cards"]}


def title_of(facts: dict, method: str) -> str:
    return _cards(facts)[method]["title"]


def named(facts: dict, method: str) -> str:
    """A method as it is named in a sentence: by the title that its card and every tag beside a lead carry."""
    return f"the \"{title_of(facts, method)}\" method"


def _held(facts: dict, family: str, track: str) -> dict:
    return facts["benchmark"]["headline"][family][track]


def blind_tracks(facts: dict) -> list[str]:
    """The tracks on which the list built after the methods were frozen is large enough to be called blind."""
    return [track for track in report_card.TRACKS if _held(facts, BLIND, track)["can_be_called_blind"]]


def unblind_tracks(facts: dict) -> list[str]:
    return [track for track in report_card.TRACKS if not _held(facts, BLIND, track)["can_be_called_blind"]]


def counts_of_labels(counts: dict) -> str:
    """How many methods gave each answer to question one, as one clause: '2 were better than guessing, 3 could not be told from guessing and 7 had too few leads to tell'."""
    said = {
        "better than guessing": "{n} {was} better than guessing",
        "not distinguishable from guessing": "{n} could not be told from guessing",
        "worse than guessing": "{n} {was} worse than guessing",
        "too few to tell": "{n} had too few leads to tell",
    }
    found = [said[label].format(n=number(counts[label]), was="was" if counts[label] == 1 else "were") for label in LABEL_ORDER if counts.get(label)]
    if not found:
        return "none"
    return found[0] if len(found) == 1 else ", ".join(found[:-1]) + " and " + found[-1]


def standard(facts: dict) -> str:
    when = facts["when"]
    return (
        "The standard used here was written after the result of version 7 was known, because version 7 compared the methods with a plain list of the treatments that other diseases use "
        "and that comparison was judged too strict: a list of known treatments mostly records what has been used before, so a method that finds something new gets fewer chances to be counted right. "
        f"It was written down, and every method and rule was frozen, on {when['frozen_on']} (UTC), before anything in this release was scored. "
        f"A new list of answers was built after the freeze, and everything was scored once, on {when['scored_on']} (UTC)."
    )


def together(facts: dict, track: str) -> str:
    """What the methods did together on the list built after the freeze, with what picking at random would have done, and what that comes to."""
    held = _held(facts, BLIND, track)
    found = held["together"]
    noun = parts.TRACK_NOUN[track]
    head = (f"On the list that was built after the methods were frozen, the methods together put a known treatment on {number(found['hits'])} of {number(found['leads'])} {noun} leads "
            f"({percent(found['rate'])}). ")
    if not found["enough_to_tell"]:
        return head + "That is too few to tell."
    body = (f"Picking {noun}s at random would have found {percent(found['chance_rate'])}, so that is {times(found['lift'])} as often as chance. "
            f"The list covers {plural(found['groups'], 'disease group')}, and allowing for that the true figure could be anywhere from {times(found['lift_low'])} to {times(found['lift_high'])}. ")
    label = found["label"]
    if label == "better than guessing":
        return head + body + f"That is better than guessing, and it is still a low rate in plain terms: about 1 lead in {number(round(1 / found['rate']))}."
    return head + body + f"That is {label}."


def how_it_stands(against: dict) -> str:
    """Where the methods stand against a plain list of common treatments, as the range of the gap says it: ahead when the whole range is above nothing, behind when it is below, and otherwise not clear."""
    return "ahead" if against["low"] > 0 else "behind" if against["high"] < 0 else "none"


def particular_stands(particular: dict) -> str:
    """Whether the methods found, among the answers that only one disease group uses, more than a list of common treatments can, which is none: the whole range above nothing says that they did."""
    return "found" if particular["low"] > 0 else "none"


def adds_to_the_common_list(facts: dict, track: str) -> str:
    """Whether the methods added anything to a plain list of the treatments that other diseases use, in the two ways the standard fixed before anything was scored, with the smallest gap the data could have seen.

    The first is the swap: the last places of that list's first ten are given to the methods' best leads for each gene, and the genes that gained a known treatment are counted against those that lost one.
    The second is the answers that only one disease group uses, which a list of common treatments cannot hold by construction. The older comparison of every method together with that list is context, and is said apart.
    """
    held = _held(facts, BLIND, track)
    swap, particular = held["together"]["slot_swap"], held["together"]["particular"]
    constants = facts["benchmark"]["constants"]
    top, k = number(constants["top"]), number(constants["slot_swap_k"])
    stands = how_it_stands(swap)
    opening = {
        "ahead": "They also added to a plain list of the treatments that other diseases use.",
        "behind": "They fell behind a plain list of the treatments that other diseases use.",
        "none": "They did not clearly add to a plain list of the treatments that other diseases use.",
    }[stands]
    out = (f"{opening} When the last {k} of that list's first {top} places for each gene were given to the methods' best {k} leads, {parts.swap_counts(swap)}: "
           f"a net change of {signed_share(swap['net_share'], exact=True)}, which the counts allow to be anywhere from {parts.signed_range(swap['low'], swap['high'])}. ")
    if stands == "none":
        out += f"A test on this many genes could only have seen a gap of about {points(swap['smallest_gap_detectable'])}, so it neither shows a gain nor rules one out. "
    held_it = f"Of the {number(particular['genes'])} genes whose known treatment is used by no other disease group, the methods' first {top} leads held it for {number(particular['found'])} of them"
    if particular_stands(particular) == "found":
        out += f"{held_it} (the counts allow from {percent(particular['low'])} to {percent(particular['high'])}), which a list of common treatments cannot do."
    else:
        out += f"{held_it}, and the counts allow anything from {percent(particular['low'])} to {percent(particular['high'])}, which is too wide to say that they found any."
    return out.rstrip()


def plain_comparison(facts: dict, track: str) -> str:
    """The comparison that version 7 made, of every method together with a plain list of common treatments, said as context and called what it is."""
    held = _held(facts, BLIND, track)
    methods, common = held["together"]["in_the_first_ten"], held["common"]["in_the_first_ten"]
    against = held["together"]["against_the_common_list"]
    top = number(facts["benchmark"]["constants"]["top"])
    return (f"For context, the comparison that version 7 made: in the first {top} leads for each of the {number(methods['genes'])} genes, the methods together had a known treatment for "
            f"{number(methods['genes_with_one'])} genes and that list for {number(common['genes_with_one'])}, a gap of {signed_share(against['difference'], exact=True)} that the counts allow to be anywhere from "
            f"{parts.signed_range(against['low'], against['high'])}. If the methods added nothing, a gap this large would turn up by chance {one_in(against['p'])}.")


def standout(facts: dict, track: str) -> str | None:
    """The method with the highest figure on the list built after the freeze, and how few disease groups carry it. The rule that picks it is in `facts.py` and was set before it was applied."""
    found = facts["methods"]["standing"][BLIND][track]
    if found is None or not _held(facts, BLIND, track)["can_be_called_blind"]:
        return None
    return (f"The highest figure belongs to {named(facts, found['method'])}: {number(found['hits'])} of its {number(found['leads'])} leads were known treatments, "
            f"{times(found['lift'])} as often as chance (from {times(found['lift_low'])} to {times(found['lift_high'])}). "
            f"Those leads come from only {plural(found['groups'], 'disease group')}, so a few diseases carry the result: counted so that every disease group weighs the same, the rate is "
            f"{percent(found['group_balanced'])}, and the low end of the range for the rate is {percent(found['low'])}.")


def too_small(facts: dict, track: str) -> str:
    """Why nothing on a track is called blind, when the list built after the freeze is too small on it."""
    held = _held(facts, BLIND, track)
    floor = held["floor"]
    return (f"On {parts.TRACK_WORDS[track]}, the list built after the methods were frozen holds only {plural(floor['genes'], 'gene')} in {plural(floor['groups'], 'disease group')}, "
            f"below the {number(floor['needs_genes'])} genes in {number(floor['needs_groups'])} disease groups that were required before anything is called blind, "
            f"so nothing on {parts.TRACK_WORDS[track]} is called blind.")


def question_one_counts(facts: dict, family: str, track: str) -> str:
    counts = facts["methods"]["answers_to_question_one"][family][track]
    total = sum(counts.values())
    return f"Of the {number(total)} methods that can be tested, {counts_of_labels(counts)}."


def overlaps(facts: dict) -> list[tuple[dict, str, list[dict]]]:
    """Every method and track whose inputs share a source with the list built after the freeze, as the card of the method, the track and the overlaps, in the order of the cards.

    Whether the track is large enough to call that list blind does not matter here: a source that the inputs and the answers share is shared either way.
    The sentences and the slides are both made from this one list, so that neither can leave one out.
    """
    return [(card, track, card["by_list"][BLIND][track]["leakage"])
            for card in facts["report"]["cards"] for track in report_card.TRACKS if card["by_list"][BLIND][track]["leakage"]]


def flagged(facts: dict) -> list[str]:
    """The methods whose inputs share a source with the list built after the freeze, each with the strongest overlap on each track, in words."""
    out = []
    for card, track, entries in overlaps(facts):
        strongest = max(entries, key=parts.share_of_answers)
        said = named(facts, card["method"])
        overlap = parts.leakage_words(strongest)
        out.append(f"{said[:1].upper() + said[1:]}, on {parts.TRACK_WORDS[track]}: {overlap[:1].lower() + overlap[1:]}")
    return out


def upper_limits(facts: dict) -> str:
    return ("Every figure counted on the other lists is an upper limit: the methods were written while looking at one of them, and the rest were opened in earlier versions, "
            "so a method may have been shaped to them. A list of answers also holds only what somebody wrote down, so a lead that is not on it is not known to be wrong.")


def upper_limits_short(facts: dict) -> str:
    """The first clause of `upper_limits`, for a place that has room for one line."""
    return upper_limits(facts).split(":")[0] + "."


def published_records(facts: dict) -> str:
    """What the methods did on the published records of the CDG genes themselves, which is not blind: some rules were written after those records were read."""
    cards = facts["report"]["cards"]
    top = number(facts["benchmark"]["constants"]["top"])
    said = []
    for track in report_card.TRACKS:
        checks = [card["cdg_check"][track] for card in cards]
        first = checks[0]
        if any(check["every_method_together_genes_with_one"] != first["every_method_together_genes_with_one"] or check["common_list_genes_with_one"] != first["common_list_genes_with_one"] for check in checks):
            raise ValueError("the check on the published CDG records is of the merged list, so every card must carry the same figure for it")
        said.append(f"for the {number(first['genes'])} genes with a published {parts.TRACK_NOUN[track]}, the methods together had it in the first {top} leads for {number(first['every_method_together_genes_with_one'])} "
                    f"and a plain list of common treatments for {number(first['common_list_genes_with_one'])}")
    return ("On the published records of the CDG genes themselves, which is not blind because some of the rules were written after those records were read: " + "; ".join(said) + ".")


def silent(facts: dict) -> str | None:
    names = facts["methods"]["that_speak_for_no_cdg_gene"]
    if not names:
        return None
    of = facts["report"]["cards"][0]["of_cdg_genes"]
    titled = [named(facts, name) for name in names]
    joined = titled[0] if len(titled) == 1 else ", ".join(titled[:-1]) + " and " + titled[-1]
    return (f"{joined[0].upper() + joined[1:]} made no lead at all for any of the {number(of)} genes behind these disorders, "
            "so whatever they scored on other diseases says nothing about CDG.")


def lines(facts: dict) -> dict:
    """Every statement of the result, by name. A statement that cannot be made from the facts is absent, and the pages leave its place out."""
    out: dict = {"standard": standard(facts), "upper_limits": upper_limits(facts), "published_records": published_records(facts), "flagged": flagged(facts)}
    out["together"] = {track: together(facts, track) for track in blind_tracks(facts)}
    out["adds_to_the_common_list"] = {track: adds_to_the_common_list(facts, track) for track in blind_tracks(facts)}
    out["plain_comparison"] = {track: plain_comparison(facts, track) for track in blind_tracks(facts)}
    out["standout"] = {track: said for track in blind_tracks(facts) if (said := standout(facts, track))}
    out["too_small"] = {track: too_small(facts, track) for track in unblind_tracks(facts)}
    out["counts_of_the_labels"] = {track: question_one_counts(facts, BLIND, track) for track in blind_tracks(facts)}
    said = silent(facts)
    if said:
        out["silent"] = said
    return out
