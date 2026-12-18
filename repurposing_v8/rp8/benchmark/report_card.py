#!/usr/bin/env python3
"""One card per method, in counts a reader can check, and one line per kind of lead.

This module only rearranges what the scorer wrote. It recomputes no rate, no range, no lift and no test: every figure on a card is a figure of `results.json`, copied.
That is what lets the freeze leave it out (the code that only shows a score is written after the score, and cannot change it), and it is what `scripts/recount_rates.py` checks:
a displayed base rate is recounted from the leads and the answers by a second implementation, and it must agree with the scorer's.

A card says, for one method, the same few things in the same order, with the counts in them:

- what it does, what it was learned on, and which resources its inputs come from;
- how many of the 198 genes it speaks for;
- question one, *is it better than guessing*: the base rate of its leads for other genetic diseases, with its range, what picking at random would have found, and the lift;
- question two, *does it add something the common treatments lack*: the slot swap, the answers particular to one disease, and the split by how many disease groups use an answer;
- the same on each of the three families of lists, side by side: the list the methods were built on, the lists opened in earlier versions, and the list built after the methods were frozen;
- whether a resource of its inputs also made the answers (possible leakage), and whether it reads the answer lists itself;
- how it does on the published records of CDG, which is not blind;
- how often a lead of each of its kinds turned out to be a known treatment, with the section of the gene page that kind sits in.

Nothing here is a score on a scale nobody can picture.
"""
from __future__ import annotations

import json
from collections.abc import Mapping

from .. import io, nominate, order, paths

# The lists a reader should trust most first. The first look is the only one that can be called blind, and only on a track that is large enough.
FAMILIES = ("first_look", "seen_before", "development")
TRACKS = ("drug", "nutrient")

# What each method is called in front of a reader. The key is what the code calls it; the value is what everybody else sees. A method is called one thing everywhere.
TITLES = {
    "supply": "Give back what the broken step made",
    "bypass": "Feed a route around the block",
    "donor": "Raise the sugar donor",
    "borrowed": "Borrow from a gene next door",
    "transcription": "Raise the gene itself in cells",
    "target": "Act on the gene's own protein",
    "suppressor": "Act on a protein linked to the gene's protein",
    "proximity": "Act on a protein a few steps away",
    "lookalike": "Use a look-alike of the natural substrate",
    "rescue": "Copy a rescue found in a model organism",
    "matrix": "Use the scores of a public drug-matching model",
    "upstream": "Block a step before the broken one",
    "phenotype": "Borrow from genes with alike clinical features",
}
# A short handle for the same method, for a chip beside a lead where a sentence will not fit.
SHORT = {
    "supply": "direct supply",
    "bypass": "a route around",
    "donor": "sugar donor",
    "borrowed": "borrowed",
    "transcription": "raised in cells",
    "target": "acts on the protein",
    "suppressor": "acts on a linked protein",
    "proximity": "acts a few steps away",
    "lookalike": "look-alike",
    "rescue": "model-organism rescue",
    "matrix": "model scores",
    "upstream": "blocks upstream",
    "phenotype": "alike features",
}
# What each method is, in a sentence, for a reader who has never seen the package.
WHAT_IT_DOES = {
    "supply": "Gives the cell what the broken step would have made: the product of its reaction, a cofactor it needs, or something it carries.",
    "bypass": "Feeds a route around the blocked step, so the cell reaches the same end another way.",
    "donor": "Raises the sugar donor that a weakened transferase or carrier is short of, so the enzyme that is left can work harder.",
    "borrowed": "Takes a treatment that is established for a gene close by: a partner in the same complex, one running the same reaction, or one on the same short pathway.",
    "transcription": "Raises the amount of the broken gene in cells, or of a gene that can cover for it, using measurements made in cancer cell lines.",
    "target": "Finds an approved drug that acts on the gene's own protein, or on a partner of it, in the direction the disease needs.",
    "suppressor": "Finds a drug that acts on a protein the curated pathways, or protein-binding experiments, connect to the gene's protein, in the direction that would make up for the loss.",
    "proximity": "Finds a drug that acts on a protein a few steps from the gene's protein in the curated signalling network, following the direction of each step.",
    "lookalike": "Finds a compound whose shape is close to something the gene's enzyme makes or acts on, so that it may stand in for it or bind where it binds.",
    "rescue": "Finds a drug that acts on a gene which, in a model organism, rescued or suppressed the defect of the gene's counterpart.",
    "matrix": "Reads the scores of a public model, trained by others, that rates how well each drug fits each disease, and takes the drugs it puts first for the diseases a gene causes.",
    "upstream": "Finds a drug that blocks an enzyme which makes what the gene's own enzyme takes up, so that less of it piles up behind the broken step.",
    "phenotype": "Takes the treatments that are established for the genes whose recorded clinical features are closest to this gene's, and proposes them here.",
}
# The tag beside an answer to question one. The class is the one the pages style.
LABEL_TAG = {
    "better than guessing": "tag-ok",
    "not distinguishable from guessing": "tag-caution",
    "worse than guessing": "tag-bad",
    "too few to tell": "tag-soft",
    "cannot be tested": "tag-soft",
}


def headline(by_family: Mapping[str, Mapping], blind: Mapping[str, bool]) -> dict:
    """The one figure to read for a kind of lead, or for a method, on one track, chosen by how far each list can be trusted and never by how large the figure is.

    The first look counts only when its track is large enough to be called blind. After it come the lists opened in earlier versions, and last the list the methods were built on.
    A list counts when the figure has enough leads, from enough disease groups, to be told (`enough_to_tell`); then `family` is that list and the figure can be read.
    When no list counts, `family` is `None` and nothing can be read: the counts shown are those of the list that holds the most leads (`counted_on`), the more trusted of two that hold the same number,
    so that a reader sees the most that was counted. A kind that no list holds a lead of leaves `counted_on` empty.
    The choice is made once, here, so that a table, a gene page and a slide cannot choose differently; it was fixed before any page was first built and after the score was taken.
    """
    for family in FAMILIES:
        found = by_family.get(family)
        if found and found["enough_to_tell"] and (family != "first_look" or blind.get(family, False)):
            return {"family": family, "counted_on": family, "figures": dict(found)}
    held = [(by_family[family]["leads"], -place, family) for place, family in enumerate(FAMILIES) if family in by_family and by_family[family]["leads"]]
    if held:
        family = max(held)[2]
        return {"family": None, "counted_on": family, "figures": dict(by_family[family])}
    first = by_family.get(FAMILIES[0]) or next(iter(by_family.values()), {})
    return {"family": None, "counted_on": None, "figures": dict(first)}


def overlap_on(card: Mapping, family: str | None, track: str) -> list[dict]:
    """Where what a method reads meets the answers of the list a figure was counted on, as the card of the method holds it, for the list and the track of that figure.

    Nothing where the figure was counted on no list (`family` is None), because there is no list to meet. A copy, so that a reader of it cannot change the card.
    This is the one definition: a table, a chart, a slide and a gene page all ask it, so that none of them can disagree with the others about which figure carries the caution.
    """
    return list(card["by_list"][family][track]["leakage"]) if family else []


def methods_that_overlap(cards, family: str, track: str) -> list[str]:
    """The methods that made at least one lead on a list and track and read a source that the answers of that list also draw on, in the order of the cards.

    A figure counted on every method together is partly theirs, and a method that made no lead on the list has no part in it, so it is not named however much its inputs overlap.
    """
    return [card["method"] for card in cards if card["by_list"][family][track]["leads"] and overlap_on(card, family, track)]


def _read(path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _the_lists(results: Mapping) -> dict:
    """What each family of lists is, in the scorer's own words, and what each track of it holds."""
    out = {}
    for family in FAMILIES:
        found = results["lists"][family]
        tracks = {}
        for track in TRACKS:
            held = found["tracks"][track]
            tracks[track] = {
                "genes_tested": held["genes_tested"], "disease_groups": held["disease_groups"],
                "known_treatments": held["known_treatments"], "distinct_treatments": held["distinct_treatments"],
                "harmful_pairs": held["harmful_pairs"], "catalogue_size": held["catalogue_size"], "chance_of_ten": held["chance_of_ten"],
                "what_guessing_means": held["catalogue"]["what_guessing_means"],
                "floor": held["floor"], "can_be_called_blind": held["can_be_called_blind"], "blind": held["blind"],
                "every_method_together": held["every method together"],
                "the_common_list": held["the treatments other diseases use"],
            }
        out[family] = {
            "status": found["status"], "says": found["says"], "lists": found["lists"],
            "how_each_list_was_used": found["how_each_list_was_used"], "answer_key": found["answer_key"], "popularity_over": found["popularity_over"],
            "tracks": tracks,
        }
    return out


def _blind(results: Mapping, track: str) -> dict:
    return {family: results["lists"][family]["tracks"][track]["can_be_called_blind"] for family in FAMILIES}


def _method_by_list(results: Mapping, method: str) -> dict:
    """What the scorer found for one method on every family and track, copied, with the pairs known to be harmful that it put in the first ten."""
    out = {}
    for family in FAMILIES:
        out[family] = {}
        for track in TRACKS:
            held = results["lists"][family]["tracks"][track]
            card = dict(held["methods"][method])
            card["harmful_pairs"] = held["harmful_pairs"]
            card["harmful_shown_in_the_first_ten"] = held["harmful_shown_in_the_first_ten"][method]
            card["leakage"] = held["ancestry"][method]
            out[family][track] = card
    return out


def _cdg_check(results: Mapping, method: str) -> dict:
    """How the method does on the published records of CDG, beside the common list and every method together, in counts. It is not blind, and it says so."""
    out = {}
    for track in TRACKS:
        held = results["the_published_cdg_records"]["tracks"][track]
        mine = held["methods"][method]
        out[track] = {
            "genes": mine["share_in_first_ten"]["genes"], "disease_groups": mine["share_in_first_ten"]["groups"],
            "genes_with_one_in_the_first_ten": mine["share_in_first_ten"]["genes_with_one"],
            "share": mine["share_in_first_ten"]["share"], "low": mine["share_in_first_ten"]["low"], "high": mine["share_in_first_ten"]["high"],
            "common_list_genes_with_one": held["the treatments other diseases use"]["share_in_first_ten"]["genes_with_one"],
            "every_method_together_genes_with_one": held["every method together"]["share_in_first_ten"]["genes_with_one"],
            "label": results["the_published_cdg_records"]["label"],
        }
    return out


def _kinds(results: Mapping, module) -> list[dict]:
    """Every kind of lead of a method: what it says, the section of the page it sits in, and what the scorer found on each family and track."""
    out = []
    for grade in module.GRADES:
        kind = f"{module.METHOD}/{grade}"
        by_list = {family: {track: results["lists"][family]["tracks"][track]["kinds"][kind] for track in TRACKS} for family in FAMILIES}
        out.append({
            "kind": kind, "grade": grade, "means": module.MEANING[grade],
            "section": {track: "exploratory" if order.is_exploratory(kind, track) else "main list" for track in TRACKS},
            "place": {track: order.kind_rank(kind, track) for track in TRACKS},
            "by_list": by_list,
            "headline": {track: headline({family: by_list[family][track] for family in FAMILIES}, _blind(results, track)) for track in TRACKS},
        })
    return out


def build(results: Mapping | None = None, speaks_for: Mapping | None = None, cdg_genes: int | None = None, methods=None) -> dict:
    """The report card, from what the scorer wrote. The arguments are for a test that feeds it a made-up score and the made-up methods that score is for."""
    if results is None:
        results = _read(paths.BENCHMARK_OUTPUTS / "results.json")
    if speaks_for is None:
        summary = _read(paths.RANK_OUTPUTS / "summary.json")["cdg_genes"]
        speaks_for, cdg_genes = summary["genes_per_method"], summary["genes"]
    cards = []
    for module in (nominate.METHODS if methods is None else methods):
        method = module.METHOD
        by_list = _method_by_list(results, method)
        cards.append({
            "method": method,
            "title": TITLES[method], "short": SHORT[method], "what_it_does": WHAT_IT_DOES[method],
            "can_be_tested": module.CAN_BE_TESTED,
            "why_not": "" if module.CAN_BE_TESTED else "The table this method reads was built for the 198 CDG genes and for no others, so there is no other disease to test it on.",
            "inputs": [getattr(resource, "name", str(resource)) for resource in module.INPUT_RESOURCES],
            "learned_on": results["lists"][FAMILIES[0]]["learned_on"][method],
            "reads_the_list_itself": nominate.reads_the_answers(module),
            "cannot": getattr(module, "CANNOT", ""),
            "speaks_for_cdg_genes": speaks_for.get(method, 0), "of_cdg_genes": cdg_genes,
            "by_list": by_list,
            "headline": {track: headline({family: by_list[family][track]["base_rate"] for family in FAMILIES}, _blind(results, track)) for track in TRACKS},
            "cdg_check": _cdg_check(results, method),
            "kinds_of_lead": _kinds(results, module),
        })
    for card in cards:
        card["has_a_main_kind"] = {track: any(kind["section"][track] == "main list" for kind in card["kinds_of_lead"]) for track in TRACKS}

    report = {
        "constants": {"top": results["top"], "draws": results["draws"], "seed": results["seed"], "slot_swap_k": results["slot_swap_k"], "first_look_floor": results["first_look_floor"]},
        "lists": _the_lists(results),
        "cards": cards,
        "the_published_records_of_cdg": {"label": results["the_published_cdg_records"]["label"], "records": results["the_published_cdg_records"]["records"]},
        "order_of_the_kinds": {"basis": results["order_of_the_kinds"]["basis"], "what_this_is": results["order_of_the_kinds"]["what_this_is"]},
        "limits": LIMITS,
    }
    return report


LIMITS = [
    "No list of answers contains a gene behind one of these disorders, so nothing measured here is about CDG itself: every figure comes from genes behind other genetic diseases whose treatments a published source records, with the disease being asked about held out.",
    "Only the list that was built after the methods were frozen can be called blind, and only on a track where it is large enough to say anything. Every figure on the other lists is an upper limit.",
    "A list of answers holds what somebody has written down, so a lead that is not on it is not known to be wrong, and every share of leads that turned out right is a lower bound.",
    "Most known treatments are used by more than one disease, so a list that simply knows which treatments are common does well. The methods are measured against that list as well as against chance.",
    "The standard these figures were measured against was written after the result of version 7 was known, and was registered before anything in this version was scored.",
    # The three below were added on 17 December 2026, after the score, from a review of it: `KNOWN_DEFECTS.md` says what each rests on, and `tests/test_v8_review_after_the_score.py` holds to the published tables what can be recounted from them.
    "On the first look, most of the hits come from leads that only three methods proposed: the public drug-matching model, which may have been given some of its answers, and two that make no lead for any CDG gene. The leads of all the other methods together cannot be told apart from guessing.",
    ("Some of the known medicines on the first look are ones that the rules never offer for any gene, chemotherapy for cancers among them, so no method could find them, and the figure for chance counts them all the same. "
     "Counted over only what can be offered, the figure of the first look on medicines would be somewhat higher, and counted over the medicines that are not also nutrients, a little lower, "
     "so the printed figure lies between the two."),
    ("A review after the score found mistakes that are listed in the known defects of the package and are not corrected here, because a list is scored once. "
     "Among them: salts were linked to the wrong parent medicine in the sources of the first look, genes whose proteins work together were sometimes put in different disease groups, "
     "and the ranges of figures that rest on hits in a few disease groups can be too narrow, with no allowance made for the number of figures looked at."),
]


def _freeze_and_score() -> dict:
    """When the freeze was taken and when the score was, from the two records that say so, and never from the release file."""
    frozen = _read(paths.FREEZE_RECORD)
    scored = _read(paths.SCORED_MARKER)
    return {"frozen": frozen["when"], "frozen_at_commit": frozen["commit"][:7], "scored": scored["when"], "rows_scored": scored["rows_scored"]}


def run() -> dict:
    report = build()
    report["when"] = _freeze_and_score()
    io.write_json(paths.BENCHMARK_OUTPUTS / "report_card.json", report)
    return {
        "methods": len(report["cards"]),
        "kinds_of_lead": sum(len(card["kinds_of_lead"]) for card in report["cards"]),
        "with_a_main_kind": sum(1 for card in report["cards"] if any(card["has_a_main_kind"].values())),
        "cannot_be_tested": sum(1 for card in report["cards"] if not card["can_be_tested"]),
    }


__all__ = ["build", "run", "headline", "TITLES", "SHORT", "WHAT_IT_DOES", "LABEL_TAG", "FAMILIES", "TRACKS", "LIMITS"]
