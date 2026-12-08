#!/usr/bin/env python3
"""The two candidate libraries, and the one key that says when two entries are the same thing.

A drug appears in a catalogue many times over: as a salt, as a hydrate, under a trade name, as one stereoisomer of a pair.
Counting those as separate candidates would let one drug fill a gene's list on its own, and would make a benchmark that ranks 4,355 items look harder than it is.
So every entry gets an **item key**, and everything downstream speaks in item keys: the methods, the ranking, the public tables and the scorer.
Version 6 had two different ways of reducing a name to its base, one in the shared module and one in the table builder, and they disagreed about sugar rings and hydrates.
There is one here.

Two entries share a key when they are the same compound. They do not when they are stereoisomers that matter: glucose, galactose and mannose are three different answers to a gene,
and so are cytarabine and cytidine, so a catalogue identifier shared between two such entries does not merge them.

This module says what a thing **is**. It says nothing about whether a thing may be nominated, which is the business of the rule register:
an exclusion that lives inside the definition of an item is an exclusion nobody can find later.
"""
from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache

import pandas as pd

from . import paths, resources

SALT_WORDS_RX = re.compile(
    r"\b(hydrochloride|dihydrochloride|hcl|sodium|disodium|potassium|calcium|magnesium|"
    r"sulfate|sulphate|phosphate|tartrate|ditartrate|maleate|fumarate|mesylate|besylate|"
    r"tosylate|citrate|acetate|diacetate|succinate|bromide|chloride|nitrate|lactate|"
    r"benzoate|gluconate|malate|oxalate|pamoate|napsylate|esylate|edisylate|hydrate|"
    r"monohydrate|dihydrate|trihydrate|tetrahydrate|pentahydrate|hexahydrate|heptahydrate|anhydrous|"
    r"tromethamine|meglumine|olamine|carbonate|bicarbonate|atom)\b",
    re.I,
)
# The words that say only how much water a salt holds, all of them salt words as well, so that two spellings of one compound that differ in nothing else are one.
HYDRATE_WORDS_RX = re.compile(r"\b(hydrate|monohydrate|dihydrate|trihydrate|tetrahydrate|pentahydrate|hexahydrate|heptahydrate|anhydrous)\b", re.I)
# The word that says the element is meant, as in `calcium atom`; `magnesium(2+)` says that the ion is meant with a charge, which `plain_name` takes off.
FREE_FORM_WORDS_RX = re.compile(r"\batom\b", re.I)
MINERAL_CATION_RX = re.compile(r"\b(calcium|magnesium|sodium|potassium|zinc|manganese|copper|iron|lithium|selenium)\b", re.I)
# A charge written after the element, as in `magnesium(2+)` or `iron(3+)`. It says nothing about which product is in the bottle.
CHARGE_RX = re.compile(r"\(\s*\d+\s*[+-]\s*\)")

ACTIVATOR_TOKENS = frozenset({"ACTIVATOR", "AGONIST", "PARTIAL AGONIST", "OPENER", "POSITIVE ALLOSTERIC MODULATOR", "POSITIVE MODULATOR"})
INHIBITOR_TOKENS = frozenset({"INHIBITOR", "ANTAGONIST", "BLOCKER", "INVERSE AGONIST", "ALLOSTERIC ANTAGONIST", "NEGATIVE ALLOSTERIC MODULATOR", "NEGATIVE MODULATOR", "DEGRADER"})

SKELETON_SOURCE = "chembl_approved_conn14"
CHEMBL_RECORD_SOURCE = "chembl_approved_v4"

DRUG, NUTRIENT = "drug", "nutrient"


@dataclass(frozen=True)
class Item:
    """One candidate, as the rest of the package sees it."""
    key: str
    name: str
    track: str
    entries: tuple[str, ...]          # the catalogue rows that share this key
    chembl_id: str
    atc_codes: tuple[str, ...]
    oral: bool
    withdrawn: bool
    boxed_warning: bool
    identity_from_structure_only: bool   # the entry is known by its skeleton, with no approval record of its own
    borrows_an_identifier: bool          # it carries another approved drug's catalogue identifier, so none of that drug's records are its own


def strip_html(text: str) -> str:
    return re.sub(r"<[^>]+>", "", text or "")


def clean_text(text: str) -> str:
    return strip_html(text or "").replace("—", "-").replace("–", "-").strip()


def plain_name(name: str) -> str:
    text = CHARGE_RX.sub(" ", strip_html(name)).lower().replace("-", " ")
    text = re.sub(r"[^a-z0-9\s]", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def base_name(name: str) -> str:
    """The name with salt, hydrate and carbonate words taken off, which is how two spellings of one drug are recognised as one.

    A pure mineral salt leaves nothing behind once those words are gone, so the metal itself is the base name.
    `magnesium carbonate` leaves nothing and `magnesium(2+)` leaves only a charge, and both have to come back as `magnesium`,
    or a safeguard written about magnesium reaches the carbonate and not the ion.
    """
    stripped = re.sub(r"\s+", " ", SALT_WORDS_RX.sub(" ", plain_name(name))).strip()
    if any(character.isalpha() for character in stripped):
        return stripped
    found = MINERAL_CATION_RX.search(plain_name(name))
    return found.group(1) if found else plain_name(name)


def _without(words: re.Pattern, name: str) -> str:
    return re.sub(r"\s+", " ", words.sub(" ", plain_name(name))).strip()


def without_water(name: str) -> str:
    """The name without the words that say how much water a salt holds: `sodium succinate hexahydrate` is `sodium succinate`, and two names that come to the same are one compound."""
    return _without(HYDRATE_WORDS_RX, name)


def free_form(name: str) -> str:
    """The name without the word that says that the element is meant and without the charge that says that the ion is: `calcium atom` and `magnesium(2+)` are `calcium` and `magnesium`.

    The free form is what every salt of a base name is a salt of, so a nutrient item whose free form is a base name is the parent of that name.
    """
    return _without(FREE_FORM_WORDS_RX, name)


def _stereo_preserving_name(name: str) -> str:
    text = clean_text(name).lower().replace("-", " ")
    return re.sub(r"\s+", " ", SALT_WORDS_RX.sub(" ", text)).strip()


def _stereo_block(inchikey: str) -> str:
    parts = (inchikey or "").strip().split("-")
    return parts[1] if len(parts) >= 2 and len(parts[1]) == 10 else ""


def action_tokens(action_types: str) -> list[str]:
    """The recorded actions of a drug on a target, one at a time, so that `INVERSE AGONIST` is never read as `AGONIST`."""
    return [token.strip().upper() for token in (action_types or "").split(";") if token.strip()]


def is_activator(action_types: str) -> bool:
    return any(token in ACTIVATOR_TOKENS for token in action_tokens(action_types))


def is_inhibitor(action_types: str) -> bool:
    return any(token in INHIBITOR_TOKENS for token in action_tokens(action_types))


def _read(track: str) -> pd.DataFrame:
    name = "drug_library.csv" if track == DRUG else "nutrient_library.csv"
    return pd.read_csv(paths.LIBRARY / name, dtype=str, keep_default_na=False)


@lru_cache(maxsize=1)
def _equivalence() -> dict[str, str]:
    """Catalogue rows a person curated as one treatment, whatever their structures say.

    Giving iron is giving iron, whether the bottle holds the sulfate or the citrate, and galactose is galactose in either ring form.
    These groups were written for the benchmark of an earlier version and are kept, so that what is nominated and what is scored are counted the same way.
    """
    frame = pd.read_csv(paths.LIBRARY / "equivalence.csv", dtype=str, keep_default_na=False)
    return {row.therapeutic_id: row.group_id for row in frame.itertuples(index=False) if row.therapeutic_id and row.group_id}


def _item_keys(frame: pd.DataFrame) -> dict[str, str]:
    """Which catalogue rows are the same thing.

    Rows that carry one catalogue identifier are the same thing, unless that identifier covers entries whose structures differ in their stereochemistry and whose names differ too.
    That exception is what keeps glucose apart from galactose, and cytarabine apart from cytidine, while leaving acarbose in one piece.
    On top of that, rows a person grouped as one treatment are one item, which is what puts the salts of a metal and the ring forms of a sugar together.
    """
    stereo_blocks: dict[tuple[str, str], set[str]] = defaultdict(set)
    names: dict[str, set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        if not row.chembl_id:
            continue
        names[row.chembl_id].add(_stereo_preserving_name(row.name))
        parts = (row.inchikey or "").strip().split("-")
        if len(parts) >= 2 and len(parts[0]) == 14 and len(parts[1]) == 10 and parts[1] != "UHFFFAOYSA":
            stereo_blocks[(row.chembl_id, parts[0])].add(parts[1])
    split = {cid for (cid, _skeleton), blocks in stereo_blocks.items() if len(blocks) > 1 and len(names[cid]) > 1}

    keys: dict[str, str] = {}
    for row in frame.itertuples(index=False):
        if not row.chembl_id:
            keys[row.therapeutic_id] = row.therapeutic_id
        elif row.chembl_id in split:
            block = _stereo_block(row.inchikey)
            keys[row.therapeutic_id] = f"{row.chembl_id}::{block}" if block and block != "UHFFFAOYSA" else f"{row.chembl_id}::{row.therapeutic_id}"
        else:
            keys[row.therapeutic_id] = row.chembl_id

    # A curated group wins: every row of one group becomes one item, and so does every row that shares a key with any of them.
    curated = _equivalence()
    group_of_key: dict[str, str] = {}
    for entry, group in sorted(curated.items()):
        if entry in keys:
            group_of_key.setdefault(keys[entry], group)
    for entry, key in keys.items():
        if key in group_of_key:
            keys[entry] = group_of_key[key]
    return keys


def _borrowed(frame: pd.DataFrame) -> set[str]:
    """Entries known only by their skeleton that carry another approved drug's catalogue identifier.

    Such an entry inherits none of that drug's records: cytidine is not cytarabine, whatever identifier the catalogue gave it.
    """
    skeleton = {
        row.therapeutic_id for row in frame.itertuples(index=False)
        if SKELETON_SOURCE in {s.strip() for s in (row.sources or "").split(";")} and CHEMBL_RECORD_SOURCE not in {s.strip() for s in (row.sources or "").split(";")}
    }
    real_keys: dict[str, set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        if row.therapeutic_id not in skeleton and row.chembl_id:
            real_keys[row.chembl_id].add(row.inchikey)
    return {
        row.therapeutic_id for row in frame.itertuples(index=False)
        if row.therapeutic_id in skeleton and row.chembl_id in real_keys and row.inchikey not in real_keys[row.chembl_id]
    }


@lru_cache(maxsize=2)
def inchikeys_of_items(track: str) -> dict[str, tuple[str, ...]]:
    """The InChIKey of every catalogue entry of every item, by item key: an item that groups several entries (the salts of a metal, the ring forms of a sugar) has one key for each."""
    frame = _read(track)
    keys = _item_keys(frame)
    found: dict[str, set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        if row.inchikey:
            found[keys[row.therapeutic_id]].add(row.inchikey)
    return {item: tuple(sorted(inchikeys)) for item, inchikeys in sorted(found.items())}


@lru_cache(maxsize=1)
def entries_that_borrow() -> frozenset[str]:
    """The catalogue rows of the drug catalogue that carry another approved drug's identifier while being a different structure, so that none of the records under that identifier are theirs.

    A method that reads records written against a catalogue identifier, such as the recorded mechanism of a drug, leaves these rows out: cytidine does not act the way cytarabine does.
    """
    return frozenset(_borrowed(_read(DRUG)))


@lru_cache(maxsize=2)
def items(track: str) -> dict[str, Item]:
    """Every candidate of one track, by item key."""
    frame = _read(track)
    keys = _item_keys(frame)
    borrowed = _borrowed(frame) if track == DRUG else set()
    grouped: dict[str, list] = defaultdict(list)
    for row in frame.itertuples(index=False):
        grouped[keys[row.therapeutic_id]].append(row)

    out: dict[str, Item] = {}
    for key, rows in sorted(grouped.items()):
        sources_of = {row.therapeutic_id: {s.strip() for s in (row.sources or "").split(";") if s.strip()} for row in rows}
        skeleton_only = all(SKELETON_SOURCE in sources_of[row.therapeutic_id] and CHEMBL_RECORD_SOURCE not in sources_of[row.therapeutic_id] for row in rows)
        atc = sorted({code.strip().upper() for row in rows for code in (getattr(row, "atc_codes", "") or "").split(";") if code.strip()})
        out[key] = Item(
            key=key,
            name=clean_text(sorted(rows, key=lambda r: (len(r.name), r.name))[0].name),
            track=track,
            entries=tuple(sorted(row.therapeutic_id for row in rows)),
            chembl_id=next((row.chembl_id for row in rows if row.chembl_id), ""),
            atc_codes=tuple(atc),
            oral=any(getattr(row, "oral", "") == "True" for row in rows),
            withdrawn=any(getattr(row, "withdrawn_flag", "") == "True" for row in rows),
            boxed_warning=any(getattr(row, "black_box_warning", "") == "True" for row in rows),
            identity_from_structure_only=skeleton_only,
            borrows_an_identifier=any(row.therapeutic_id in borrowed for row in rows),
        )
    return out


@lru_cache(maxsize=2)
def catalogue_sources(track: str) -> dict[str, int]:
    """For each resource, how many candidates of a track have an entry that came from it, largest first.

    A candidate built from entries of several sources counts once for every one of them, so the counts can add up to more than the catalogue holds.
    """
    frame = _read(track)
    keys = _item_keys(frame)
    sources_of_item: dict[str, set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        sources_of_item[keys[row.therapeutic_id]] |= {resources.of_catalogue_source(token) for token in (row.sources or "").split(";") if token.strip()}
    counts: dict[str, int] = defaultdict(int)
    for names in sources_of_item.values():
        for name in names:
            counts[name] += 1
    return dict(sorted(counts.items(), key=lambda pair: (-pair[1], pair[0])))


@lru_cache(maxsize=2)
def key_of_entry(track: str) -> dict[str, str]:
    """The item key of each catalogue row, which is how a table written in catalogue identifiers is read."""
    return {entry: item.key for item in items(track).values() for entry in item.entries}


def one_track(track: str, key: str) -> tuple[str, str]:
    """Where a thing belongs when it is in both catalogues: on the nutrient track.

    Mannose is in both, and offering it twice, once as a drug and once as something to eat, is offering one answer as two.
    A method says what it found; this says where the finding belongs, so that no method has to think about it.
    """
    if track == DRUG and key in same_item_across_tracks():
        return NUTRIENT, same_item_across_tracks()[key]
    return track, key


@lru_cache(maxsize=1)
def same_item_across_tracks() -> dict[str, str]:
    """Items of the drug track that are also in the nutrient track: each is matched to the nutrient item that is the same compound, and failing that to the nutrient item that is the parent of its base name.

    An item that can be eaten belongs to the nutrient track, so that one thing is not offered twice as two different kinds of answer.

    **The same compound comes first.** A drug item and a nutrient item that are spelled alike, apart from the water they hold, are one thing whatever else shares their base name: `sodium ascorbate` is the nutrient
    `sodium ascorbate` and not `ascorbate`, and `calcium gluconate` is not the element. Matched to the parent instead, the nutrient item of that very name would be left standing as a second item for the same compound.

    **Then the parent.** Several nutrient items can share one base name: `calcium atom`, `calcium citrate` and `calcium gluconate`, `testosterone` and `testosterone sulfate`, `ascorbate` and `sodium ascorbate`.
    Version 7 took the last of them in the order of the keys, which is an accident of how the keys are written, and it made ten sodium salts, sodium benzoate among them, into `sodium succinate hexahydrate`,
    and testosterone into its sulfate. A drug item that no nutrient item is spelled like is matched to the parent of its base name, which is the nutrient item that is that name and nothing more: the free form,
    the element or the ion. A salt of calcium is calcium, a hydrochloride of arginine is arginine. Where there is no parent either it is matched to nothing, because a salt of sodium is not a different salt of sodium.

    The words that make a salt are those of `base_name`, which cannot tell a salt from an ester or a conjugate. Where the nutrient list holds the compound under its own name the first rule finds it, as it finds
    `testosterone` and not its sulfate. Where it does not, the compound is matched as a salt would be: `cortisone acetate` is matched to `cortisone`, which version 7 did as well and which is left as it was.

    When two nutrient items are equally good, nothing is guessed: a wrong guess puts one drug in another's place on every gene's list. The matching stops once and names every drug item that the list has to settle.
    """
    nutrients = items(NUTRIENT)
    by_free_form: dict[str, list[str]] = defaultdict(list)
    by_spelling: dict[str, list[str]] = defaultdict(list)
    for key, item in nutrients.items():
        by_free_form[free_form(item.name)].append(key)
        by_spelling[without_water(item.name)].append(key)
    found: dict[str, str] = {}
    undecided: dict[str, list[str]] = {}
    for key, item in items(DRUG).items():
        candidates = by_spelling.get(without_water(item.name)) or by_free_form.get(base_name(item.name)) or []
        if len(candidates) > 1:
            undecided[item.name] = sorted(nutrients[other].name for other in candidates)
        elif candidates:
            found[key] = candidates[0]
    if undecided:
        raise ValueError("a drug item that can also be eaten is matched to one nutrient item, and nothing says which for "
                         + "; ".join(f"{name!r} (equally well matched to {', '.join(names)})" for name, names in sorted(undecided.items())))
    return found
