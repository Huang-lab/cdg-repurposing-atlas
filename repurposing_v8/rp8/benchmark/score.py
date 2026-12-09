#!/usr/bin/env python3
"""What each method is worth, measured on what is actually shown, and said in counts a reader can check.

This module, `paths.py` and the builder of the new answer list are the only code in the package allowed to name an answer list that was opened in an earlier version, or the one that no earlier
version opened. Nothing else can see them, so nothing else can be fitted to them. `tests/test_v8_scaffold.py` holds the package to that.

**Which list may be read, and when.** Before the freeze record exists the development list is the only one that can be read, and every function that reads a list asks `readable_now`, so no method
can be tuned on another list by accident or by habit. After the freeze the lists of earlier versions can be read. The new list can be read only once it has been built, which is after the freeze.

**What is measured is what is shown.** The same `nominate` that builds a gene page is what is scored, with the published-evidence overlay switched off, the gene's own disease group held out, and the leads
in the order a reader sees them (`order.display_order`). Version 6 scored a ranker that never decided what appeared on a page, so no figure on the pages had been tested.

**Two questions for every method and every kind of lead, and no single score.** Is it better than guessing? Does it add something that knowing the common treatments does not? What the figures are,
how each is counted and what is printed beside it are in `measure.py` and `estimators.py`. The list of common treatments is context for the second question and is never a gate.

**Three families of list, said beside every figure.** The development list was used to build the methods. Blocks B, C and D were opened in earlier versions. The new list was built after the methods were
frozen. The first two are upper limits and none of them is blind; only the third can be called blind, and only when it is large enough to say anything.

**What this cannot tell anyone.** No CDG gene is in any answer list, so nothing measured here is about CDG, apart from the check on the published CDG records, which is labelled not blind.
"""
from __future__ import annotations

import datetime as dt
import json
import os
from dataclasses import dataclass
from functools import lru_cache

import pandas as pd

from .. import inputs, io, known, library, nominate, order, paths, resources, universe
from . import ancestry, cdg_check, freeze, measure, truth
from . import estimators as est

DEVELOPMENT = "development"
SEEN_BEFORE = ("block_b", "block_c", "block_d")
FIRST_LOOK = "block_e"

# Where each answer list lives. This module is the only one that may name the ones that were opened, and the one that was not.
LISTS = {
    DEVELOPMENT: paths.TRUTH / "development.csv",
    "block_b": paths.TRUTH / "block_b.csv",
    "block_c": paths.USED_BLOCKS / "block_c.csv",
    "block_d": paths.USED_BLOCKS / "block_d.csv",
    FIRST_LOOK: paths.BLOCK_E_ANSWERS,
}
# A row that sits in a list and is not a row of it, left out whenever the list is read, by its identifier and with the reason. The files are as version 7 had them.
# This is a deviation from version 7, and the protocol and the known defects of version 7 say so.
NOT_A_ROW = {
    "block_d": {"T5D_0007": "its gene cell holds the word \"and\", which is not a gene; the genes of that disorder have rows of their own"},
}
HOW_EACH_LIST_WAS_USED = {
    DEVELOPMENT: "used to build the methods",
    "block_b": "used to judge the fixes between versions",
    "block_c": "opened in version 4",
    "block_d": "opened in version 5",
    FIRST_LOOK: "built after the methods were frozen, and opened here for the first time",
}
# The lists that a method can read as an input, by the name `resources.py` gives each one.
NAMED_AS_AN_INPUT = {DEVELOPMENT: resources.THE_DEVELOPMENT_LIST, "block_b": resources.BLOCK_B}

# The smallest the new list can be and still be called blind on a track: at least this many genes in at least this many disease groups. Registered in the protocol before anything is scored.
# The plan proposed 60 and 40. The rehearsal then showed 34 genes in 25 groups on the drug track and 15 in 11 on the nutrient track, and the owner set 30 and 20 on 8 December 2026,
# after the size was known and before any method was scored, which the protocol says in those words.
FIRST_LOOK_FLOOR = {"genes": 30, "groups": 20}


class NotYet(PermissionError):
    """Raised when something asks for an answer list that may not be read at this point."""


@dataclass(frozen=True)
class Family:
    """A set of lists that are measured together, because they share how they stand: what was done with them before this score."""

    name: str
    lists: tuple[str, ...]
    popularity_over: tuple[str, ...]   # the lists that popularity is counted over, which includes older lists for a newer family, so a treatment's popularity is how often it was used anywhere
    status: str
    says: str


FAMILIES = (
    Family(
        "development", (DEVELOPMENT,), (DEVELOPMENT,), "used to build the methods",
        "The methods were written while looking at this list, so every figure on it is an upper limit and none of it is blind.",
    ),
    Family(
        "seen_before", SEEN_BEFORE, (DEVELOPMENT, *SEEN_BEFORE), "seen before",
        "These lists were opened in earlier versions, so every figure on them is an upper limit and none of it is blind.",
    ),
    Family(
        "first_look", (FIRST_LOOK,), (DEVELOPMENT, *SEEN_BEFORE, FIRST_LOOK), "first look",
        "This list was built after the methods were frozen and nobody had opened it before, so it is the only place a figure can be called blind, when the list is large enough to say anything.",
    ),
)
BY_NAME = {family.name: family for family in FAMILIES}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Which list may be read, and when
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def readable_now() -> tuple[str, ...]:
    """The lists that may be opened at this moment, decided by what exists and by nothing else.

    No freeze record: the development list alone. A freeze record: the lists of earlier versions as well. The new list as well only once it exists, which it does only after the freeze.
    """
    if not paths.FREEZE_RECORD.is_file():
        return (DEVELOPMENT,)
    names = [DEVELOPMENT, *SEEN_BEFORE]
    if paths.BLOCK_E_ANSWERS.is_file():
        names.append(FIRST_LOOK)
    return tuple(names)


def _require_readable(names: tuple[str, ...]) -> None:
    refused = [name for name in names if name not in readable_now()]
    if refused:
        raise NotYet(
            f"{', '.join(refused)} may not be read yet: before the freeze record exists only the development list may be read, "
            "so that no method can be tuned on a list it will be scored on, and the new list may be read only once it has been built after the freeze"
        )


def _genes_of(path, left_out=()) -> tuple[str, ...]:
    """The genes a list names, sorted and once each, without the rows that are not rows of it. Nothing else of the list is read."""
    return tuple(sorted({row["gene"].strip() for row in truth.rows_of(path, left_out) if row.get("gene", "").strip()}))


def genes_already_named() -> dict[str, tuple[str, ...]]:
    """Every gene that the catalogue of CDG genes or any list of an earlier version names, by the list that names it, which is what the list built after the freeze leaves out.

    The builder of that list may not name the lists that were opened, so it asks here. It is refused before the freeze, like every other way to read them.
    """
    _require_readable((DEVELOPMENT, *SEEN_BEFORE))
    return {"CDG": tuple(sorted(set(universe.cdg_genes()))), **{name: _genes_of(LISTS[name], NOT_A_ROW.get(name, {})) for name in (DEVELOPMENT, *SEEN_BEFORE)}}


def answer_key(family: Family) -> tuple[truth.Key, truth.Key]:
    """The key of one family of lists, and the key that popularity is counted over, which for a newer family includes the older lists.

    Refuses a list that may not be read now, and does so before any file is opened.
    """
    names = tuple(dict.fromkeys(family.lists + family.popularity_over))
    _require_readable(names)
    popularity_from = {name: LISTS[name] for name in family.popularity_over}
    key = truth.build({name: LISTS[name] for name in family.lists}, popularity_from=popularity_from, own_groups=(FIRST_LOOK,), not_rows=NOT_A_ROW)
    popularity = truth.build(popularity_from, own_groups=(FIRST_LOOK,), not_rows=NOT_A_ROW)
    return key, popularity


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What is shown
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def _held_out(group: str):
    """The package as it would be if one disease group had never been recorded: the borrowing method may not use it, and nothing else reads the key at all."""
    def established(gene: str):
        return frozenset() if known.group(gene) == group else known.established(gene)
    return established


@lru_cache(maxsize=None)
def _shown(gene: str) -> tuple:
    """Every lead that would be shown for a gene, with its own disease group held out and the published-evidence overlay off. Taken once, because both tracks ask for the same thing."""
    return tuple(nomination for nomination in nominate.nominate(gene, established=_held_out(known.group(gene))) if nomination.shown)


def leads_for(gene: str, track: str) -> list:
    return [nomination for nomination in _shown(gene) if nomination.candidate.track == track]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# One family of lists
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def floor_of(key: truth.Key, track: str) -> dict:
    """Whether a list is large enough to be called blind on a track. A list below the floor is reported in counts and nothing about it is called blind."""
    genes, groups = len(key.genes(track)), len(key.groups(track))
    return {
        "genes": genes, "groups": groups, "needs_genes": FIRST_LOOK_FLOOR["genes"], "needs_groups": FIRST_LOOK_FLOOR["groups"],
        "large_enough": genes >= FIRST_LOOK_FLOOR["genes"] and groups >= FIRST_LOOK_FLOOR["groups"],
    }


def blind_on(family: Family, floor: dict) -> tuple[bool, str]:
    """Whether a figure on one track of one family can be called blind, and the same in words that a row of a table read alone cannot be mistaken about.

    Only the list that no earlier version opened can be blind, and only on a track where it is large enough. A track where it is not says so with its counts and what it needs, and nothing on it
    is called blind, which is what the protocol says of it. The flag that the pages read and the words that every row carries come out of this one decision, so they cannot disagree.
    """
    if family.name != "first_look":
        return False, f"no: every figure on {'this list' if len(family.lists) == 1 else 'these lists'} is an upper limit"
    if floor["large_enough"]:
        return True, "yes: the list was built after the methods were frozen, and the scorecard flags where the inputs of a method overlap it"
    return False, (f"too few to tell: the list holds {floor['genes']} genes in {floor['groups']} disease groups on this track, and at least {floor['needs_genes']} genes in at least {floor['needs_groups']} disease groups are needed, "
                   "so nothing on this track is called blind")


def measure_family(family: Family) -> dict:
    """Every figure for one family of lists, with the table of leads and of answers it came from, and each method's flags and what it was learned on."""
    key, popularity = answer_key(family)
    measured = measure.measure(key, popularity, leads_for, nominate.METHODS)
    report = measured["report"]
    for track, found in report["tracks"].items():
        by_resource = key.resource_counts(track)
        # The lists a method may read as an input, and how many of this family's answers each one contributed: a method that reads block B has read block B and not the other lists of its family.
        lists_read = {NAMED_AS_AN_INPUT[name]: key.block_counts(track).get(name, 0) for name in family.lists if name in NAMED_AS_AN_INPUT}
        found["ancestry"] = ancestry.for_methods(nominate.METHODS, by_resource, lists_read)
        found["catalogue"] = ancestry.the_catalogue(f"{track}s", len(library.items(track)), library.catalogue_sources(track), by_resource)
        found["floor"] = floor_of(key, track)
        found["can_be_called_blind"], found["blind"] = blind_on(family, found["floor"])
    report.update({
        "family": family.name, "status": family.status, "says": family.says, "lists": list(family.lists), "popularity_over": list(family.popularity_over),
        "how_each_list_was_used": {name: HOW_EACH_LIST_WAS_USED[name] for name in family.lists},
        "learned_on": {module.METHOD: module.LEARNED_ON for module in nominate.METHODS},
    })
    return {"report": report, "popularity": popularity, "leads": [{**row, "family": family.name} for row in measured["leads"]],
            "answers": [{**row, "family": family.name} for row in measured["answers"]]}


def estimates_for_the_order(report: dict) -> dict:
    """What the order of the kinds is made from: for each track, each kind's label, rate and the low end of its range. Nothing else of the list reaches it."""
    return {
        track: {kind: {"label": found["label"], "rate": found["rate"], "low": found["low"]} for kind, found in found_track["kinds"].items()}
        for track, found_track in report["tracks"].items()
    }


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Before the freeze: the development list alone
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def run_development() -> dict:
    """Measure every method on the development list, and fix the order of the kinds of lead from it.

    The development list is the one list that was used to build the methods, so this can be taken as often as the methods change, before the freeze. It writes `kinds_order.json`, which the freeze names,
    and `development.json`. The order is worked out first and the list is then measured in that order, so what is written is what the pages will show. After the freeze a rerun writes the same bytes,
    and the writer refuses to write any others.
    """
    family = BY_NAME["development"]
    first = measure_family(family)
    io.write_json(paths.KINDS_ORDER, order.fixed_order(estimates_for_the_order(first["report"])))
    order.reload()
    final = measure_family(family)
    check = cdg_check.check(final["popularity"], leads_for, nominate.METHODS, popularity_lists=family.popularity_over)
    leads = final["leads"] + [{**row, "family": cdg_check.BLOCK} for row in check["leads"]]
    answers = final["answers"] + [{**row, "family": cdg_check.BLOCK} for row in check["answers"]]
    io.write_table(paths.BENCHMARK_OUTPUTS / "development_leads.csv.gz", pd.DataFrame(leads), sort_by=["family", "track", "gene", "place", "item"])
    io.write_table(paths.BENCHMARK_OUTPUTS / "development_answers.csv.gz", pd.DataFrame(answers), sort_by=["family", "track", "gene", "item"])
    io.write_json(paths.BENCHMARK_OUTPUTS / "development.json", {
        "what_this_is": (
            "Every method measured on the development list alone, before anything is frozen. This is the list the methods were built on, so every figure here is an upper limit and none of it is blind. "
            "The order of the kinds of lead is fixed from these figures and from no other list."
        ),
        "order_of_the_kinds": json.loads(paths.KINDS_ORDER.read_text(encoding="utf-8")),
        "list": final["report"],
        "the_published_cdg_records": {key: check[key] for key in ("label", "lists", "popularity_over", "records", "tracks")},
    })
    tracks = final["report"]["tracks"]
    return {
        "methods": len(nominate.METHODS), "kinds_of_lead": len(tracks[library.DRUG]["kinds"]),
        "drug_genes": tracks[library.DRUG]["genes_tested"], "nutrient_genes": tracks[library.NUTRIENT]["genes_tested"],
    }


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The score, once
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def refusal_reason() -> str:
    """Why a score may not be taken right now, or nothing when it may.

    A pure function of what exists, so a test can check every guard without ever starting a score. Version 6 had a test that spawned its scorer and was safe only because a marker file happened to exist.
    """
    if os.environ.get("PYTEST_CURRENT_TEST"):
        return "a score is taken by a person, not by a test"
    if not paths.FREEZE_RECORD.is_file():
        return "nothing has been frozen yet: run freeze first, so that what is scored is fixed before the score is taken"
    changed = freeze.verify()["changed"]
    if changed:
        return f"something that was frozen has changed since the freeze ({freeze.named(changed, ', ')}): a score is taken on exactly what was frozen, so restore it, or say so in the documents and begin a new release"
    unlike = inputs.problems()
    if unlike:
        return f"what the package reads is not what the manifest records ({freeze.named(unlike, '; ')}): a score is taken on exactly what was frozen, so restore it, or say so in the documents and begin a new release"
    if not paths.BLOCK_E_ANSWERS.is_file():
        return "the answer list that no earlier version opened has not been built yet: run block_e first, after the freeze, and then score"
    if order.provisional():
        return "the order of the kinds of lead was never fixed, so the score would measure a list that is not the one that will be shown"
    if paths.SCORED_MARKER.is_file():
        return f"this has already been scored once, on {_marker().get('when', 'an earlier day')}; a benchmark that can be scored again until it looks good measures the person running it"
    return ""


def _marker() -> dict:
    return json.loads(paths.SCORED_MARKER.read_text(encoding="utf-8")) if paths.SCORED_MARKER.is_file() else {}


def everything() -> dict:
    """Every measure for every family of lists, and the check on the published CDG records, with the flat tables every figure is a sum of.

    Nothing here decides anything; it reports. What counts as a pass is written in the protocol before any of this is run.
    """
    measured = {family.name: measure_family(family) for family in FAMILIES}
    check = cdg_check.check(measured["development"]["popularity"], leads_for, nominate.METHODS, popularity_lists=BY_NAME["development"].popularity_over)
    report = {
        "top": est.TOP, "draws": est.DRAWS, "seed": est.SEED, "slot_swap_k": est.SLOT_SWAP_K,
        "order_of_the_kinds": json.loads(paths.KINDS_ORDER.read_text(encoding="utf-8")),
        "first_look_floor": FIRST_LOOK_FLOOR,
        "lists": {name: found["report"] for name, found in measured.items()},
        "the_published_cdg_records": {key: check[key] for key in ("label", "lists", "popularity_over", "records", "tracks")},
    }
    return {
        "report": report,
        "leads": [row for found in measured.values() for row in found["leads"]] + [{**row, "family": cdg_check.BLOCK} for row in check["leads"]],
        "answers": [row for found in measured.values() for row in found["answers"]] + [{**row, "family": cdg_check.BLOCK} for row in check["answers"]],
    }


NOT_APPLICABLE = "not applicable"


def _cell(value, why: str):
    """A figure, or the reason there is none. No cell of a table of results is left empty, because an empty cell cannot tell a figure that does not exist from one that was lost."""
    return value if value is not None else why


def possible_leakage(found: dict, name: str) -> str:
    """What a row of the scorecard says about where its inputs and the list meet, in the words of the card.

    A method says what its own inputs share with the list. Every method together says what any method says, each sentence once, because the pooled figure rests on all their inputs.
    Every row then says what the shared catalogue has in common with the list, because a source that the catalogue and the list share is shared by every method.
    A part with nothing to say says what was looked at, and never just "none", which could be a result or a lost cell.
    """
    if name == measure.TOGETHER:
        own = list(dict.fromkeys(flag["says"] for flags in found["ancestry"].values() for flag in flags)) or ["none found in the inputs of any method"]
    else:
        own = [flag["says"] for flag in found["ancestry"][name]] or ["none found in the inputs of this method"]
    through_the_catalogue = [flag["says"] for flag in found["catalogue"]["flags"]] or ["none found in the catalogue every method chooses from"]
    return " | ".join(own + through_the_catalogue)


def scorecard_rows(report: dict) -> list[dict]:
    """One row for every method, for every method together and for the comparison list, on each track of each family, in plain columns.

    A figure that does not exist says why in its place: a range is "too few to tell" when the leads behind it are too few, and a method that cannot be tested says so.
    """
    rows = []
    for family, found_family in report["lists"].items():
        for track, found in found_family["tracks"].items():
            for name, card in {**found["methods"], measure.TOGETHER: found[measure.TOGETHER]}.items():
                base, swap, particular = card["base_rate"], card["slot_swap"], card["particular"]
                why = base["label"]
                rows.append({
                    "family": family, "track": track, "list_status": found_family["status"], "blind": found["blind"],
                    "entry": name, "kind": "method" if name != measure.TOGETHER else "every method together",
                    "question_one": base["label"], "leads": base["leads"], "known_treatments": base["hits"], "disease_groups": base["groups"],
                    "base_rate": _cell(base["rate"], why), "range_low": _cell(base["low"], why), "range_high": _cell(base["high"], why),
                    "chance_rate": _cell(base["chance_rate"], why), "lift": _cell(base["lift"], why), "lift_low": _cell(base["lift_low"], why), "lift_high": _cell(base["lift_high"], why),
                    "genes_with_a_lead": card["genes_with_a_lead"],
                    "genes_with_one_in_the_first_ten": card["share_in_first_ten"]["genes_with_one"],
                    "share_with_one_in_the_first_ten": _cell(card["share_in_first_ten"]["share"], "no genes"),
                    "slot_swap_genes_gained": swap["gained"], "slot_swap_genes_lost": swap["lost"], "slot_swap_net": swap["net"],
                    "slot_swap_p_not_a_gate": swap["p"], "slot_swap_smallest_gap_detectable": _cell(swap["smallest_gap_detectable"], "too few to tell"),
                    "genes_with_an_answer_particular_to_them": particular["genes"], "those_found_in_the_first_ten": particular["found"],
                    "possible_leakage": possible_leakage(found, name),
                })
            common = found[measure.COMMON]
            rows.append({
                "family": family, "track": track, "list_status": found_family["status"], "blind": found["blind"],
                "entry": measure.COMMON, "kind": "comparison list",
                "question_one": NOT_APPLICABLE, "leads": NOT_APPLICABLE, "known_treatments": NOT_APPLICABLE, "disease_groups": NOT_APPLICABLE,
                "base_rate": NOT_APPLICABLE, "range_low": NOT_APPLICABLE, "range_high": NOT_APPLICABLE, "chance_rate": NOT_APPLICABLE,
                "lift": NOT_APPLICABLE, "lift_low": NOT_APPLICABLE, "lift_high": NOT_APPLICABLE,
                "genes_with_a_lead": common["genes_with_a_lead"],
                "genes_with_one_in_the_first_ten": common["share_in_first_ten"]["genes_with_one"],
                "share_with_one_in_the_first_ten": _cell(common["share_in_first_ten"]["share"], "no genes"),
                "slot_swap_genes_gained": NOT_APPLICABLE, "slot_swap_genes_lost": NOT_APPLICABLE, "slot_swap_net": NOT_APPLICABLE,
                "slot_swap_p_not_a_gate": NOT_APPLICABLE, "slot_swap_smallest_gap_detectable": NOT_APPLICABLE,
                "genes_with_an_answer_particular_to_them": common["particular"]["genes"], "those_found_in_the_first_ten": common["particular"]["found"],
                "possible_leakage": NOT_APPLICABLE,
            })
    return rows


def kind_rows(report: dict) -> list[dict]:
    """One row for every kind of lead on each track of each family: how often a lead of that kind is a known treatment, counting every lead, with its range, its lift and what it is called."""
    rows = []
    for family, found_family in report["lists"].items():
        for track, found in found_family["tracks"].items():
            for kind, figures in found["kinds"].items():
                why = figures["label"]
                rows.append({
                    "family": family, "track": track, "list_status": found_family["status"], "blind": found["blind"],
                    "kind": kind, "method": figures["method"], "grade": figures["grade"], "means": figures["means"],
                    "question_one": figures["label"], "leads": figures["leads"], "known_treatments": figures["hits"], "disease_groups": figures["groups"],
                    "base_rate": _cell(figures["rate"], why), "range_low": _cell(figures["low"], why), "range_high": _cell(figures["high"], why),
                    "chance_rate": _cell(figures["chance_rate"], why), "lift": _cell(figures["lift"], why), "lift_low": _cell(figures["lift_low"], why), "lift_high": _cell(figures["lift_high"], why),
                    "lowered_by_the_register": figures["lowered_by_the_register"],
                })
    return rows


def run() -> dict:
    """Take the score, once."""
    reason = refusal_reason()
    if reason:
        raise PermissionError(reason)

    result = everything()
    report = result["report"]
    io.write_json(paths.BENCHMARK_OUTPUTS / "results.json", report)
    rows = scorecard_rows(report)
    io.write_csv(paths.BENCHMARK_OUTPUTS / "scorecard.csv", pd.DataFrame(rows))
    io.write_csv(paths.BENCHMARK_OUTPUTS / "kinds_of_lead.csv", pd.DataFrame(kind_rows(report)))
    io.write_table(paths.BENCHMARK_OUTPUTS / "test_leads.csv.gz", pd.DataFrame(result["leads"]), sort_by=["family", "track", "gene", "place", "item"])
    io.write_table(paths.BENCHMARK_OUTPUTS / "test_answers.csv.gz", pd.DataFrame(result["answers"]), sort_by=["family", "track", "gene", "item"])

    when = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    io.write_json(paths.SCORED_MARKER, {
        "when": when,
        "freeze": json.loads(paths.FREEZE_RECORD.read_text(encoding="utf-8"))["sha256_of_the_record"],
        "rows_scored": len(rows),
        "note": "A benchmark is scored once. Remove this file and the next score is a different benchmark, which has to be frozen again and said so in the documents.",
    })
    return {"rows_scored": len(rows), "scored_at": when}


__all__ = ["DEVELOPMENT", "SEEN_BEFORE", "FIRST_LOOK", "LISTS", "FAMILIES", "BY_NAME", "FIRST_LOOK_FLOOR", "Family", "NotYet", "readable_now", "answer_key", "leads_for",
           "floor_of", "blind_on", "measure_family", "run_development", "refusal_reason", "everything", "scorecard_rows", "kind_rows", "run", "genes_already_named"]
