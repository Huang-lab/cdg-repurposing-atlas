"""One key says when two catalogue entries are the same thing, and everything downstream uses it.

Two entries of one drug let that drug take two places on a gene's list, and make a benchmark that ranks a library look harder than it is.
Two things merged into one entry lose a real answer: glucose, galactose and mannose are three different answers to a gene, and so are cytarabine and cytidine.
The cases below are the ones where getting it wrong has been seen to matter.
"""
from __future__ import annotations

import csv
from collections import defaultdict

import pytest

from rp8 import library, paths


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


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# One thing on both lists is one item: the drug item and the nutrient item that are the same thing
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

DRUG, NUTRIENT = library.DRUG, library.NUTRIENT


def an_item(track: str, key: str, name: str) -> library.Item:
    return library.Item(key=key, name=name, track=track, entries=(key,), chembl_id="", atc_codes=(), oral=True, withdrawn=False, boxed_warning=False,
                        identity_from_structure_only=False, borrows_an_identifier=False)


@pytest.fixture
def cache_cleared():
    library.same_item_across_tracks.cache_clear()
    yield
    library.same_item_across_tracks.cache_clear()


@pytest.fixture
def matched(monkeypatch, cache_cleared):
    """What `same_item_across_tracks` makes of two small made-up lists, by name: the name of the nutrient item that each drug item is matched to."""
    def match(drugs: list[str], nutrients: list[str]) -> dict[str, str]:
        lists = {DRUG: {f"D{n}": an_item(DRUG, f"D{n}", name) for n, name in enumerate(drugs)}, NUTRIENT: {f"N{n}": an_item(NUTRIENT, f"N{n}", name) for n, name in enumerate(nutrients)}}
        monkeypatch.setattr(library, "items", lambda track: lists[track])
        library.same_item_across_tracks.cache_clear()
        return {lists[DRUG][drug].name: lists[NUTRIENT][nutrient].name for drug, nutrient in library.same_item_across_tracks().items()}
    return match


# Salts of calcium, a conjugate of a steroid, three forms of vitamin C and a salt of a drug, each beside the other nutrient items that share its base name.
SALTS = ["calcium carbonate", "calcium chloride", "calcium atom", "calcium gluconate", "testosterone", "ascorbate", "sodium ascorbate", "sodium-ascorbate", "sapropterin dihydrochloride", "zinc sulfate", "potassium iodide"]
THE_NUTRIENTS = ["calcium citrate", "calcium atom", "calcium gluconate", "testosterone sulfate", "testosterone", "sodium ascorbate", "ascorbate", "sapropterin dihydrochloride", "sapropterin", "zinc atom", "iodide", "magnesium(2+)"]


@pytest.mark.parametrize("reverse", [False, True])
def test_a_drug_item_is_matched_to_the_same_compound_when_the_nutrients_hold_it_and_otherwise_to_its_parent_and_never_to_another_salt_or_conjugate_that_shares_its_base_name(matched, reverse):
    """The nutrient list holds `calcium atom`, `calcium citrate` and `calcium gluconate`, `testosterone` and `testosterone sulfate`, `ascorbate` and `sodium ascorbate`. Which of them a drug item was matched to used to be whichever came
    last, in the order of the keys, so a salt of calcium became `calcium citrate` and testosterone became `testosterone sulfate`. A drug item is the nutrient item that is spelled like it, apart from the water, when there is one:
    `sodium ascorbate` is not `ascorbate` and `calcium gluconate` is not the element, because the item of that name would be left a second item for the same compound. When there is none, it is the parent, which is
    the base name itself: the free form, the element or the ion. The order of the list decides nothing, so the same answer has to come out of the list written either way round."""
    found = matched(SALTS, list(reversed(THE_NUTRIENTS)) if reverse else THE_NUTRIENTS)
    assert found == {
        "calcium carbonate": "calcium atom", "calcium chloride": "calcium atom", "calcium atom": "calcium atom", "calcium gluconate": "calcium gluconate",
        "testosterone": "testosterone", "ascorbate": "ascorbate", "sodium ascorbate": "sodium ascorbate", "sodium-ascorbate": "sodium ascorbate",
        "sapropterin dihydrochloride": "sapropterin dihydrochloride", "zinc sulfate": "zinc atom", "potassium iodide": "iodide",
    }


@pytest.mark.parametrize("reverse", [False, True])
def test_a_salt_of_a_mineral_that_has_no_parent_among_the_nutrients_is_matched_to_nothing(matched, reverse):
    """Ten sodium salts, sodium benzoate among them, used to become `sodium succinate hexahydrate`, because it was the one nutrient item whose base name is sodium. A drug that is not that item is a different drug."""
    nutrients = ["sodium succinate hexahydrate", "calcium citrate"]
    found = matched(["sodium benzoate", "sodium chloride", "sodium citrate", "calcium carbonate", "SODIUM PHENYLBUTYRATE"], list(reversed(nutrients)) if reverse else nutrients)
    assert found == {}


@pytest.mark.parametrize("drug, nutrient, parent", [
    ("SODIUM SUCCINATE", "sodium succinate hexahydrate", None),   # the same compound, with and without its water
    ("sodium succinate", "Sodium Succinate Hexahydrate", None),
    ("morphine sulfate pentahydrate", "morphine sulfate anhydrous", "morphine"),
    ("sodium-ascorbate", "sodium ascorbate", "ascorbate"),        # one name spelled two ways, and its parent beside it
    ("calcium gluconate", "calcium gluconate", "calcium atom"),
])
@pytest.mark.parametrize("parent_first", [False, True])
def test_two_names_that_differ_only_in_the_water_or_the_spelling_are_the_same_item_with_or_without_a_parent_beside_it(matched, drug, nutrient, parent, parent_first):
    nutrients = [nutrient] if parent is None else ([parent, nutrient] if parent_first else [nutrient, parent])
    assert matched([drug], nutrients) == {drug: nutrient}


def test_a_name_that_only_looks_alike_is_not_the_same_item(matched):
    assert matched(["sodium succinate", "morphine sulfate", "cortisone acetate", "arginine hydrochloride"], ["sodium succinate phosphate", "morphine", "cortisone", "arginine"]) == {
        "morphine sulfate": "morphine", "cortisone acetate": "cortisone", "arginine hydrochloride": "arginine"}, "a salt goes to its parent, a different compound goes nowhere"


def test_a_parent_is_the_item_that_is_the_base_name_and_nothing_more(matched):
    """`calcium atom` and `magnesium(2+)` are the elements, and the words that say so are not part of the name."""
    assert matched(["magnesium sulfate", "calcium chloride", "sulfur", "barium sulfate"], ["magnesium(2+)", "calcium atom", "sulfur atom", "barium(2+)"]) == {
        "magnesium sulfate": "magnesium(2+)", "calcium chloride": "calcium atom", "sulfur": "sulfur atom", "barium sulfate": "barium(2+)"}


def test_a_drug_item_that_has_several_equally_good_parents_is_spelled_like_one_of_them_or_the_match_is_refused(matched):
    """Two nutrient items can be the free form of one base name. The drug item is matched to the one it is spelled like, and when none is, nothing is guessed: the list has to say."""
    assert matched(["zinc"], ["zinc atom", "zinc(2+)"]) == {"zinc": "zinc(2+)"}, "`zinc(2+)` is spelled zinc once its charge is taken off"
    assert matched(["zinc"], ["zinc(2+)", "zinc atom"]) == {"zinc": "zinc(2+)"}
    for nutrients in (["zinc atom", "zinc(2+)"], ["zinc(2+)", "zinc atom"]):
        with pytest.raises(ValueError, match="'zinc chloride'.*zinc atom.*zinc\\(2\\+\\)"):
            matched(["zinc chloride"], nutrients)   # the names come in their own order, whichever way the list is written


def test_every_drug_item_that_cannot_be_told_from_several_nutrient_items_is_named_in_the_one_refusal(matched):
    """The refusal comes once and names every such item, so that a list that has several is mended in one pass and not one pass for each."""
    with pytest.raises(ValueError) as refused:
        matched(["zinc chloride", "zinc sulfate", "magnesium sulfate", "iron sulfate"], ["zinc atom", "zinc(2+)", "magnesium(2+)", "magnesium atom", "iron atom"])
    said = str(refused.value)
    assert all(name in said for name in ("'zinc chloride'", "'zinc sulfate'", "'magnesium sulfate'")), said
    assert "iron sulfate" not in said, "an item with one parent is not refused"
    assert said.index("'magnesium sulfate'") < said.index("'zinc chloride'"), "in the order of the names, so that the message does not depend on the order of the list"


def test_two_nutrient_items_spelled_alike_leave_the_drug_item_spelled_like_them_refused(matched):
    with pytest.raises(ValueError, match="'sodium ascorbate'.*sodium ascorbate.*sodium ascorbate hydrate"):
        matched(["sodium ascorbate"], ["sodium ascorbate", "sodium ascorbate hydrate", "ascorbate"])


def test_the_words_that_say_how_much_water_and_the_word_that_says_an_element_is_meant_are_taken_off_by_one_function_each():
    assert library.without_water("Sodium Succinate Hexahydrate") == "sodium succinate"
    assert library.without_water("calcium(2+) chloride dihydrate") == "calcium chloride"
    assert library.without_water("anhydrous glucose") == "glucose"
    assert library.without_water("morphine hydrate sulfate") == "morphine sulfate", "a word in the middle leaves one space and not two"
    assert library.free_form("calcium atom") == "calcium" and library.free_form("magnesium(2+)") == "magnesium" and library.free_form("Barium(2+)") == "barium"
    assert library.free_form("calcium citrate") == "calcium citrate", "only the word that says the element is meant"
    assert library.free_form("atomoxetine") == "atomoxetine", "a whole word"
    assert library.without_water("sodium chloride") == "sodium chloride"


def test_every_word_that_says_how_much_water_is_also_a_salt_word_so_that_the_two_lists_cannot_drift_apart():
    for word in ("hydrate", "monohydrate", "dihydrate", "trihydrate", "tetrahydrate", "pentahydrate", "hexahydrate", "heptahydrate", "anhydrous"):
        assert library.HYDRATE_WORDS_RX.fullmatch(word), word
        assert library.SALT_WORDS_RX.fullmatch(word), word
    assert library.base_name("x hexahydrate") == "x" and not library.HYDRATE_WORDS_RX.search("hydrochloride")
    assert library.HYDRATE_WORDS_RX.search("Sodium Hexahydrate") and library.FREE_FORM_WORDS_RX.search("Calcium ATOM"), "as the salt words are, whatever the case they are written in"


def test_one_track_moves_a_drug_item_that_is_matched_and_leaves_one_that_is_not(matched, monkeypatch):
    lists = {DRUG: {"D1": an_item(DRUG, "D1", "magnesium carbonate"), "D2": an_item(DRUG, "D2", "sodium benzoate")}, NUTRIENT: {"N1": an_item(NUTRIENT, "N1", "magnesium(2+)")}}
    monkeypatch.setattr(library, "items", lambda track: lists[track])
    library.same_item_across_tracks.cache_clear()
    assert library.one_track(DRUG, "D1") == (NUTRIENT, "N1")
    assert library.one_track(DRUG, "D2") == (DRUG, "D2"), "a drug that is not on the list of things that can be eaten stays a drug"
    assert library.one_track(NUTRIENT, "N1") == (NUTRIENT, "N1")


NINE_SODIUM_SALTS = ("SODIUM ACETATE", "SODIUM BENZOATE", "SODIUM BICARBONATE", "SODIUM CARBONATE", "SODIUM CHLORIDE", "SODIUM CITRATE", "SODIUM GLUCONATE", "SODIUM LACTATE", "sodium sulfate")
WHAT_CHANGED_FROM_VERSION_7 = {
    **{name: ("sodium succinate hexahydrate", None) for name in NINE_SODIUM_SALTS},
    **{name: ("calcium citrate", "calcium atom") for name in ("CALCIUM ACETATE", "CALCIUM CARBONATE", "CALCIUM CHLORIDE", "calcium atom")},
    "calcium gluconate": ("calcium citrate", "calcium gluconate"),
    "ascorbate": ("sodium ascorbate", "ascorbate"),
    "sapropterin dihydrochloride": ("sapropterin", "sapropterin dihydrochloride"),
    "testosterone": ("testosterone sulfate", "testosterone"),
    "dehydroepiandrosterone": ("dehydroepiandrosterone sulfate", "dehydroepiandrosterone"),
}


def test_the_matching_differs_from_version_7s_in_eighteen_drug_items_and_in_no_other(version_7_matching):
    """The deviation from version 7, item by item: nine sodium salts that are matched to nothing, three salts of calcium that are matched to the element and not to one salt of it, the element and calcium gluconate that are
    matched to themselves and not to calcium citrate, ascorbate that is matched to itself and not to its sodium salt, sapropterin dihydrochloride that is matched to itself and not to sapropterin, and testosterone and
    dehydroepiandrosterone, which were matched to their sulfates. Every other drug item that was matched is matched as it was, and none is matched that was not."""
    drugs, nutrients, was, now = library.items(DRUG), library.items(NUTRIENT), version_7_matching(), library.same_item_across_tracks()
    changed = {drugs[key].name: (nutrients[was[key]].name if key in was else None, nutrients[now[key]].name if key in now else None) for key in set(was) | set(now) if was.get(key) != now.get(key)}
    assert changed == WHAT_CHANGED_FROM_VERSION_7
    assert (len(was), len(now)) == (149, 140) and set(now) <= set(was), "nine are no longer matched, and nothing is matched that was not"


def test_the_drugs_that_were_taken_for_foods_are_drugs_again_and_the_intended_matches_are_kept():
    drugs, nutrients = library.items(DRUG), library.items(NUTRIENT)

    def where(name: str) -> str:
        key = next(key for key, item in drugs.items() if item.name == name)
        track, found = library.one_track(DRUG, key)
        return f"{track}: {(nutrients if track == NUTRIENT else drugs)[found].name}"

    assert where("SODIUM BENZOATE") == "drug: SODIUM BENZOATE" and where("SODIUM CHLORIDE") == "drug: SODIUM CHLORIDE"
    assert where("SODIUM SUCCINATE") == "nutrient: sodium succinate hexahydrate", "the same compound with its water"
    assert where("CALCIUM CARBONATE") == "nutrient: calcium atom" and where("calcium gluconate") == "nutrient: calcium gluconate"
    assert where("MAGNESIUM CARBONATE") == "nutrient: magnesium(2+)" and where("ZINC SULFATE") == "nutrient: zinc atom"
    assert where("sapropterin dihydrochloride") == "nutrient: sapropterin dihydrochloride" and where("SODIUM PHENYLACETATE") == "nutrient: phenylacetate"
    assert where("sodium ascorbate") == "nutrient: sodium ascorbate" and where("sodium-ascorbate") == "nutrient: sodium ascorbate" and where("ascorbate") == "nutrient: ascorbate"
    assert where("POTASSIUM IODIDE") == "nutrient: iodide" and where("ARGININE HYDROCHLORIDE") == "nutrient: arginine" and where("testosterone") == "nutrient: testosterone"


def test_every_match_is_to_the_same_name_apart_from_water_or_to_the_parent_when_no_nutrient_is_spelled_like_the_drug():
    drugs, nutrients = library.items(DRUG), library.items(NUTRIENT)
    spelled = {}
    for key, item in nutrients.items():
        spelled.setdefault(library.without_water(item.name), []).append(key)
    for drug_key, nutrient_key in library.same_item_across_tracks().items():
        drug, nutrient = drugs[drug_key], nutrients[nutrient_key]
        assert library.base_name(drug.name) == library.base_name(nutrient.name)
        if library.without_water(drug.name) in spelled:
            assert nutrient_key in spelled[library.without_water(drug.name)], f"{drug.name} has a nutrient item of its own name, and is matched to {nutrient.name}"
        else:
            assert library.free_form(nutrient.name) == library.base_name(drug.name), (drug.name, nutrient.name)


def test_every_drug_item_that_has_a_nutrient_item_of_its_own_name_is_matched_to_that_item_in_the_real_catalogue():
    """The review found `sodium ascorbate` sent to `ascorbate` while a nutrient item of that name stood beside it, which left one compound as two items. There are a hundred such names, and none may be matched elsewhere."""
    drugs, nutrients, found = library.items(DRUG), library.items(NUTRIENT), library.same_item_across_tracks()
    spelled = {}
    for key, item in nutrients.items():
        spelled.setdefault(library.without_water(item.name), []).append(key)
    same_name = {key: spelled[library.without_water(item.name)] for key, item in drugs.items() if library.without_water(item.name) in spelled}
    assert len(same_name) > 100, "the catalogue has about a hundred drug items that are also nutrient items by name"
    assert all(len(keys) == 1 for keys in same_name.values()), "no name is held by two nutrient items"
    assert {key: found.get(key) for key in same_name} == {key: keys[0] for key, keys in same_name.items()}
