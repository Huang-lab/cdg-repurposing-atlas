"""How alike two compounds are, from the structure keys PubChem records for them.

The arithmetic is checked on keys small enough to count by hand: the same keys, none in common, half in common, exactly at the threshold and one answer short of it, a compound and its mirror image,
an item with two entries. The files that were fetched are then read as they are, and two known cases are asked of them: a steroid that looks like cortisol, and the sugar with a nitrogen in the ring that does not,
which is the limit the module says it has.
"""
from __future__ import annotations

import base64

import numpy as np
import pytest

from rp8 import library, paths, structures

DRUG, NUTRIENT = library.DRUG, library.NUTRIENT


def keys(*on: int) -> np.ndarray:
    bits = np.zeros(structures.KEYS, dtype=np.uint8)
    bits[list(on)] = 1
    return bits


def written(bits: np.ndarray, count: int = structures.KEYS) -> str:
    """The keys as PubChem writes them: four bytes that say how many there are, then the answers, the first in the top bit of the first byte."""
    return base64.b64encode(count.to_bytes(4, "big") + np.packbits(bits).tobytes()).decode()


@pytest.fixture
def made_up(monkeypatch):
    """A compound, number 1, and a catalogue of entries with keys of their own. `put(...)` adds an entry to a track."""
    structures.alike.cache_clear()
    structures._entries.cache_clear()
    catalogue: dict[str, np.ndarray] = {}
    owned: dict[str, dict[str, tuple[str, ...]]] = {DRUG: {}, NUTRIENT: {}}
    metabolites: dict[str, np.ndarray] = {"1": keys(*range(10))}

    class World:
        def put(self, track: str, item: str, *entries: tuple[str, np.ndarray]) -> None:
            for inchikey, bits in entries:
                catalogue[inchikey] = bits
            owned[track][item] = tuple(inchikey for inchikey, _bits in entries)

        metabolite = metabolites

    monkeypatch.setattr(structures, "catalogue_keys", lambda: catalogue)
    monkeypatch.setattr(structures, "metabolite_keys", lambda: metabolites)
    monkeypatch.setattr(library, "inchikeys_of_items", lambda track: owned[track])
    yield World()
    structures.alike.cache_clear()
    structures._entries.cache_clear()


def test_the_keys_are_read_as_pubchem_writes_them():
    bits = keys(0, 1, 7, 8, 100, 880)
    assert np.array_equal(structures.decode(written(bits)), bits)
    assert len(structures.decode(written(bits))) == structures.KEYS
    with pytest.raises(ValueError, match="881"):
        structures.decode(written(bits, count=800))


def test_how_alike_two_sets_of_keys_are_is_the_share_both_answer_yes_to():
    assert structures.similarity(keys(1, 2, 3), keys(1, 2, 3)) == 1.0
    assert structures.similarity(keys(1, 2), keys(3, 4)) == 0.0
    assert structures.similarity(keys(1, 2, 3, 4), keys(3, 4, 5, 6)) == pytest.approx(2 / 6)
    assert structures.similarity(keys(), keys()) == 0.0, "two compounds that answer no to everything are not alike"


def test_an_item_is_alike_from_eight_tenths_up_and_the_closest_comes_first(made_up):
    made_up.put(DRUG, "exactly_at_the_threshold", ("A", keys(*range(8))))                   # 8 of 10: 0.80
    made_up.put(DRUG, "one_short", ("B", keys(*range(7), 50, 51)))                          # 7 in common, 9 either answers yes to... 7/12
    made_up.put(DRUG, "very_close", ("C", keys(*range(9))))                                 # 9 of 10: 0.90
    made_up.put(DRUG, "just_below", ("D", keys(*range(8), 60)))                             # 8 in common, 11 either: 0.727
    made_up.put(NUTRIENT, "a_nutrient_close", ("E", keys(*range(10), 70)))                  # 10 of 11: 0.909
    found = structures.alike("1")
    assert [(a.track, a.item, a.similarity) for a in found] == [
        (NUTRIENT, "a_nutrient_close", round(10 / 11, 6)), (DRUG, "very_close", 0.9), (DRUG, "exactly_at_the_threshold", 0.8)]


def test_an_item_whose_keys_are_the_compounds_own_is_the_compound_and_not_a_look_alike_of_it(made_up):
    """The keys do not see handedness, so a compound and its mirror image have the same keys. An item that has such an entry is left out whole, even if another of its entries is alike."""
    made_up.put(DRUG, "the_mirror_image", ("A", keys(*range(10))))
    made_up.put(DRUG, "a_salt_of_it_and_a_relative", ("B", keys(*range(10))), ("C", keys(*range(9))))
    made_up.put(DRUG, "a_relative", ("D", keys(*range(9))))
    assert [a.item for a in structures.alike("1")] == ["a_relative"]


def test_an_item_with_several_entries_is_alike_at_its_closest_entry_once(made_up):
    made_up.put(DRUG, "two_forms", ("A", keys(*range(8))), ("B", keys(*range(9))))
    found = structures.alike("1")
    assert [(a.item, a.similarity) for a in found] == [("two_forms", 0.9)]


def test_the_same_compound_in_the_two_catalogues_is_found_in_each(made_up):
    made_up.put(DRUG, "x", ("A", keys(*range(9))))
    made_up.put(NUTRIENT, "x", ("A", keys(*range(9))))
    assert [(a.track, a.item) for a in structures.alike("1")] == [(DRUG, "x"), (NUTRIENT, "x")], "ties are settled by track and item, so the order never depends on a dictionary"


def test_a_compound_without_keys_is_alike_to_nothing(made_up):
    made_up.put(DRUG, "x", ("A", keys(*range(9))))
    assert structures.alike("not a compound") == ()


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The files that were fetched, as they are
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_every_fetched_record_is_881_answers_and_the_two_tables_say_what_they_hold():
    catalogue, metabolites = structures.catalogue_keys(), structures.metabolite_keys()
    assert len(catalogue) > 5000 and len(metabolites) > 2000
    assert all(len(bits) == structures.KEYS for bits in list(catalogue.values()) + list(metabolites.values()))
    empty = [name for name, bits in list(catalogue.items()) + list(metabolites.items()) if bits.sum() == 0]
    assert len(empty) < 10, f"a single atom or ion answers no to every question, and these are rare: {empty}"
    assert all(len(key) == 27 for key in list(catalogue)[:300]), "the catalogue is by InChIKey"
    assert all(cid.isdigit() for cid in metabolites), "the metabolites are by PubChem compound number"


def test_most_of_the_catalogue_has_keys_and_what_does_not_is_left_out_and_not_guessed():
    owners, matrix = structures._entries()
    items = {track: set(library.items(track)) for track in (DRUG, NUTRIENT)}
    for track in (DRUG, NUTRIENT):
        have = {item for t, item in owners if t == track}
        assert have <= items[track]
        assert len(have) / len(items[track]) > 0.95, f"{track}: {len(have)} of {len(items[track])} items have structure keys"
    assert matrix.shape == (len(owners), structures.KEYS)


def test_a_steroid_that_looks_like_cortisol_is_found_and_so_is_nothing_that_is_cortisol():
    names = {(a.track, library.items(a.track)[a.item].name.lower()): a.similarity for a in structures.alike("657311")}
    assert names[(DRUG, "prednisolone")] >= structures.CLOSE and names[(DRUG, "dexamethasone")] >= structures.CLOSE
    assert not [name for (track, name) in names if name in ("cortisol", "hydrocortisone")], "an item that is cortisol is cortisol"


def test_the_sugar_with_a_nitrogen_in_its_ring_is_not_found_and_the_module_says_so():
    """Migalastat imitates galactose and is the best-known look-alike treatment. These keys put it at about 0.5, and `structures.py` and `lookalike.py` both say they miss it."""
    galactose = structures.alike("439357")
    assert "migalastat" not in {library.items(a.track)[a.item].name.lower() for a in galactose}
    migalastat = next(key for key, item in library.items(DRUG).items() if item.name.lower() == "migalastat")
    owners, matrix = structures._entries()
    mine = [i for i, owner in enumerate(owners) if owner == (DRUG, migalastat)]
    assert mine, "migalastat has structure keys, so what is missing is the likeness and not the record"
    assert max(structures.similarity(structures.metabolite_keys()["439357"], matrix[i].astype(np.uint8)) for i in mine) < structures.FAIRLY_CLOSE


def test_the_same_keys_give_the_same_answer_in_the_same_order_every_time():
    structures.alike.cache_clear()
    first = structures.alike("657311")
    structures.alike.cache_clear()
    assert structures.alike("657311") == first
    assert list(first) == sorted(first, key=lambda a: (-a.similarity, a.track, a.item))


def test_the_thresholds_are_the_ones_the_module_says_they_are():
    assert (structures.CLOSE, structures.FAIRLY_CLOSE) == (0.90, 0.80)
    assert paths.LIBRARY.joinpath("catalogue_structure_keys.csv.gz").is_file() and paths.MODEL.joinpath("metabolite_structure_keys.csv.gz").is_file()


def test_the_hexoses_that_differ_only_in_where_a_hydroxyl_points_have_the_same_keys_and_are_not_offered_as_look_alikes_of_one_another():
    """Glucose (5793), galactose (439357) and mannose (18950) are three compounds to a chemist and one to these keys, so an item that is one of them is left out as a look-alike of another. The module says so."""
    from rp8.engines import lookalike

    keys = structures.metabolite_keys()
    assert (keys["5793"] == keys["439357"]).all() and (keys["5793"] == keys["18950"]).all()
    offered = {library.items(a.track)[a.item].name.lower() for cid in ("5793", "439357", "18950") for a in structures.alike(cid)}
    assert not offered & {"glucose", "galactose", "mannose"}, offered
    assert "stereoisomer" in structures.__doc__ and "stereoisomer" in structures.alike.__doc__ and "stereoisomer" in lookalike.CANNOT
