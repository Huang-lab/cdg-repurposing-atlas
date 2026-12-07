"""One key says when two catalogue entries are the same thing, and everything downstream uses it.

Two entries of one drug let that drug take two places on a gene's list, and make a benchmark that ranks a library look harder than it is.
Two things merged into one entry lose a real answer: glucose, galactose and mannose are three different answers to a gene, and so are cytarabine and cytidine.
The cases below are the ones where getting it wrong has been seen to matter.
"""
from __future__ import annotations

import csv
from collections import defaultdict

import pytest

from rp7 import library, paths


def named(track: str, name: str) -> set[str]:
    return {key for key, item in library.items(track).items() if item.name.lower() == name.lower()}


def test_the_two_libraries_come_out_the_size_that_was_measured():
    drugs, nutrients = library.items(library.DRUG), library.items(library.NUTRIENT)
    assert (sum(len(i.entries) for i in drugs.values()), len(drugs)) == (4375, 3232)
    assert (sum(len(i.entries) for i in nutrients.values()), len(nutrients)) == (1078, 1043)


@pytest.mark.parametrize("one, other", [
    ("cytarabine", "cytidine"),       # a cancer drug and a nucleoside, under one catalogue identifier
    ("glucose", "galactose"),
    ("glucose", "mannose"),
    ("galactose", "mannose"),
])
def test_things_that_are_different_answers_stay_different_items(one, other):
    first, second = named(library.DRUG, one) | named(library.NUTRIENT, one), named(library.DRUG, other) | named(library.NUTRIENT, other)
    assert first and second, (one, other)
    assert not (first & second), f"{one} and {other} came out as one item"


def test_a_drug_written_many_ways_is_one_item():
    for name in ("acarbose", "saxagliptin"):
        assert len(named(library.DRUG, name)) == 1, name


def test_every_curated_group_is_exactly_one_item():
    """Giving iron is giving iron, whichever salt the bottle holds, and galactose is galactose in either ring form."""
    with open(paths.LIBRARY / "equivalence.csv", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    members = defaultdict(set)
    for row in rows:
        members[row["group_id"]].add(row["therapeutic_id"])
    key = dict(library.key_of_entry(library.DRUG))
    key.update(library.key_of_entry(library.NUTRIENT))
    absent = []
    for group, entries in members.items():
        keys = {key[entry] for entry in entries if entry in key}
        if not keys:
            absent.append(group)          # a group whose members are in neither of the two libraries has nothing to merge
            continue
        assert len(keys) == 1, f"{group} is split across {len(keys)} items"
    assert len(absent) <= 2, f"curated groups with no member in either library: {absent}"


def test_an_entry_belongs_to_exactly_one_item():
    for track in (library.DRUG, library.NUTRIENT):
        seen: set[str] = set()
        for item in library.items(track).values():
            assert not (seen & set(item.entries)), item.key
            seen |= set(item.entries)
        assert seen == set(library.key_of_entry(track))


def test_the_base_name_is_worked_out_one_way_only():
    """Version 6 had two of these, in two modules, and they disagreed about hydrates and sugar rings."""
    assert library.base_name("Magnesium Carbonate") == "magnesium"
    assert library.base_name("amoxicillin sodium") == "amoxicillin"
    assert library.base_name("amoxicillin trihydrate") == "amoxicillin"
    assert library.base_name("D-galactose") == "d galactose"
    assert library.base_name("ZINC") == "zinc"


@pytest.mark.parametrize("actions, activator, inhibitor", [
    ("AGONIST", True, False),
    ("INVERSE AGONIST", False, True),       # the case that reads as an agonist unless the words are taken whole
    ("ANTAGONIST", False, True),
    ("POSITIVE ALLOSTERIC MODULATOR;INHIBITOR", True, True),
    ("", False, False),
])
def test_an_action_is_read_as_a_whole_word(actions, activator, inhibitor):
    assert library.is_activator(actions) is activator
    assert library.is_inhibitor(actions) is inhibitor


def test_an_entry_that_borrows_an_identifier_is_marked_rather_than_dropped():
    """Cytidine carries cytarabine's catalogue identifier, so none of cytarabine's records are cytidine's; version 6 deleted such entries from the lists for CDG genes instead."""
    cytidine = named(library.DRUG, "cytidine")
    assert len(cytidine) == 1
    item = library.items(library.DRUG)[next(iter(cytidine))]
    assert item.borrows_an_identifier or item.identity_from_structure_only, "the entry says how its identity was arrived at"


def test_an_item_that_can_be_eaten_is_found_in_both_tracks():
    both = library.same_item_across_tracks()
    assert 100 < len(both) < 300, len(both)
    drugs, nutrients = library.items(library.DRUG), library.items(library.NUTRIENT)
    for drug_key, nutrient_key in both.items():
        assert library.base_name(drugs[drug_key].name) == library.base_name(nutrients[nutrient_key].name)
