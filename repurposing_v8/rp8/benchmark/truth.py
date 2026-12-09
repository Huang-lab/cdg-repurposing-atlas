#!/usr/bin/env python3
"""The answer keys, in one shape, with nothing judged and nothing thrown away.

Lists of what is used for a genetic disease were built at different times, under different conventions, and version 6 scored them as they came.
Three consequences followed, and all three are repaired here, on the label side only: no row is added, no row is removed, and nothing is decided by looking at what a method said.
The one exception is a row that a caller names, by its identifier and with the reason, as not being a row of its list (`not_rows`); the files are never changed.

**One item key.** The lists name a treatment by a catalogue identifier, and the same treatment appears under several. Reading every row through the same item key the methods use
is what makes "the method ranked 3,232 things and the answer key names one of them" a sentence about one scale instead of two.

**One track per item.** A thing that can be eaten was counted on both tracks, so 154 of the 328 drug-track answers on the development list were also nutrient answers,
and the two tracks were measuring overlapping things.

**One disease group.** Two genes causing one disorder must never be used to answer each other. Three different notions of a group were in use; there is one here,
and genes that share a complex are brought into one group, because a treatment for one subunit is not independent evidence for another.

Every answer also says how popular it is: how many disease groups use the item, its own included. An answer that no other disease group uses is **particular** to its disease, and the rest are **shared**.
The answer keys record what has been tried, so a treatment that many diseases use is a treatment that has been tried many times, and a list that simply knows which treatments are common does well
without knowing anything about the disease in front of it. Popularity is counted over the lists a caller names, which need not be the lists the answers come from:
the answers of a new list are tiered by the popularity of the same items in the older lists as well as in the new one.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path

from .. import known, library, resources
from . import estimators

# What a row of an answer key says about a pair.
KNOWN_TREATMENT = ("positive_strict", "positive_weak")
HARMFUL_OR_FAILED = ("contraindicated", "no_benefit")
SYMPTOM_RELIEF = ("symptomatic",)


@dataclass(frozen=True)
class Answer:
    block: str
    gene: str
    group: str
    track: str
    item: str
    says: str                  # known_treatment, harmful_or_failed, symptom_relief
    strength: str              # the label as the list wrote it
    in_the_catalogue: bool     # whether the thing is something a method could have proposed at all
    shared: bool = False       # whether some other disease group uses this item too
    groups_using_it: int = 0   # how many disease groups use this item, its own included, over the lists popularity was counted on
    resource: str = ""         # where the list got this answer from, read from the source it recorded (`resources.of_source`)

    @property
    def tier(self) -> str:
        return estimators.tier_of(self.groups_using_it) if self.groups_using_it else ""


@dataclass(frozen=True)
class Key:
    answers: tuple[Answer, ...]

    def treatments(self, track: str) -> tuple[Answer, ...]:
        return tuple(a for a in self.answers if a.says == "known_treatment" and a.track == track and a.in_the_catalogue)

    def harmful(self, track: str) -> tuple[Answer, ...]:
        return tuple(a for a in self.answers if a.says == "harmful_or_failed" and a.track == track and a.in_the_catalogue)

    def genes(self, track: str) -> tuple[str, ...]:
        return tuple(sorted({a.gene for a in self.treatments(track)}))

    def groups(self, track: str) -> tuple[str, ...]:
        return tuple(sorted({a.group for a in self.treatments(track)}))

    def group_of(self) -> dict[str, str]:
        """The disease group of every gene that has an answer, as this list recorded it."""
        return {a.gene: a.group for a in self.answers}

    def by_gene(self, track: str) -> dict[str, frozenset[str]]:
        out: dict[str, set[str]] = defaultdict(set)
        for answer in self.treatments(track):
            out[answer.gene].add(answer.item)
        return {gene: frozenset(items) for gene, items in sorted(out.items())}

    def particular_by_gene(self, track: str) -> dict[str, frozenset[str]]:
        """For each gene, the known treatments that no other disease group uses."""
        out: dict[str, set[str]] = defaultdict(set)
        for answer in self.treatments(track):
            if not answer.shared:
                out[answer.gene].add(answer.item)
        return {gene: frozenset(items) for gene, items in sorted(out.items())}

    def by_gene_and_tier(self, track: str) -> dict[str, dict[str, frozenset[str]]]:
        out: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
        for answer in self.treatments(track):
            out[answer.gene][answer.tier].add(answer.item)
        return {gene: {tier: frozenset(items) for tier, items in tiers.items()} for gene, tiers in sorted(out.items())}

    def groups_using(self, track: str) -> dict[str, frozenset[str]]:
        """For each item, the disease groups that use it as a known treatment, over the lists this key counts popularity on."""
        out: dict[str, set[str]] = defaultdict(set)
        for answer in self.treatments(track):
            out[answer.item].add(answer.group)
        return {item: frozenset(groups) for item, groups in sorted(out.items())}

    def resource_counts(self, track: str) -> dict[str, int]:
        """How many of the known treatments on a track came from each resource, which is what a method's inputs are compared with to see whether the two share a source."""
        out: dict[str, int] = defaultdict(int)
        for answer in self.treatments(track):
            out[answer.resource] += 1
        return dict(sorted(out.items()))

    def block_counts(self, track: str) -> dict[str, int]:
        """How many of the known treatments on a track each list of the key contributed, which is what says how much of the key a method that reads one of the lists has seen."""
        out: dict[str, int] = defaultdict(int)
        for answer in self.treatments(track):
            out[answer.block] += 1
        return dict(sorted(out.items()))

    def counts(self) -> dict:
        tracks = (library.DRUG, library.NUTRIENT)
        return {
            "answers": len(self.answers),
            "by_block": {block: sum(1 for a in self.answers if a.block == block) for block in sorted({a.block for a in self.answers})},
            "known_treatments": {track: len(self.treatments(track)) for track in tracks},
            "harmful_or_failed": {track: len(self.harmful(track)) for track in tracks},
            "genes": {track: len(self.genes(track)) for track in tracks},
            "disease_groups": {track: len(self.groups(track)) for track in tracks},
            "distinct_items": {track: len({a.item for a in self.treatments(track)}) for track in tracks},
            "particular_to_their_disease": {track: sum(1 for a in self.treatments(track) if not a.shared) for track in tracks},
            "by_tier": {track: {tier: sum(1 for a in self.treatments(track) if a.tier == tier) for tier in estimators.TIERS} for track in tracks},
            "named_but_not_in_the_catalogue": sum(1 for a in self.answers if not a.in_the_catalogue),
        }


def _says(label: str) -> str:
    if label in KNOWN_TREATMENT:
        return "known_treatment"
    if label in HARMFUL_OR_FAILED:
        return "harmful_or_failed"
    if label in SYMPTOM_RELIEF:
        return "symptom_relief"
    return "other"


def rows_of(path: Path, left_out: Iterable[str] = ()) -> list[dict]:
    """The rows of one list, without the rows that are named as not being rows of it. Every reader of a list goes through here, so that none of them reads a row that another leaves out.

    A row that is named and is not in the file stops the reading, so that an exception written for one file cannot outlive it.
    The names are asked about every row and again at the end, so they are kept as they are given, whatever they are given in: an iterator read once would leave nothing out and say nothing.
    """
    left_out = frozenset(left_out)
    kept: list[dict] = []
    found: set[str] = set()
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("truth_id") in left_out:
                found.add(row["truth_id"])
            else:
                kept.append(row)
    if found != set(left_out):
        raise ValueError(f"{path.name}: {sorted(set(left_out) - found)} named as not a row of the list is not in it, so this is not the file that the exception was written for")
    return kept


def _rows(blocks: dict[str, Path], not_rows: Mapping[str, Mapping[str, str]] | None = None) -> list[dict]:
    raw: list[dict] = []
    for name, path in sorted(blocks.items()):
        raw += [{**row, "block": name} for row in rows_of(path, (not_rows or {}).get(name, {}))]
    return raw


def _resolve(row: dict, keys: dict) -> tuple[str | None, str | None]:
    for candidate_track in (library.NUTRIENT, library.DRUG):
        found = keys[candidate_track].get(row.get("intervention_id") or row.get("therapeutic_id", ""))
        if found is not None:
            return library.one_track(candidate_track, found)
    return None, None


def build(blocks: dict[str, Path], popularity_from: dict[str, Path] | None = None, own_groups: tuple[str, ...] = (), not_rows: Mapping[str, Mapping[str, str]] | None = None) -> Key:
    """One answer key from however many lists, each named so that every result can say which list it came from.

    `popularity_from` names the lists that popularity is counted over. It defaults to the lists the answers come from. A new list passes the older lists as well,
    so that an answer is tiered by how often the same treatment was used anywhere, and not only by how often the new list happens to use it.
    `own_groups` names the lists that record the disease group of each row themselves, and are read with those groups and not with the ones this package knows. The older lists
    leave it to the package, which brings genes that share a complex into one group; the new list does that when it is built, for the genes of its own, and a gene that sits in a complex
    would otherwise have a group of its own here, and split a disease that two such genes cause.
    `not_rows` names, by list and by identifier, the rows that are not rows of it, each with the reason. They are left out wherever the list is read, popularity included, and a row that is named
    and is not in the file stops the reading, so that an exception written for one file cannot outlive it.
    """
    keys = {library.DRUG: library.key_of_entry(library.DRUG), library.NUTRIENT: library.key_of_entry(library.NUTRIENT)}
    groups = known.group_of_gene()

    def group_of(row: dict) -> str:
        if row["block"] in own_groups:
            return row.get("cluster_id") or row["gene"]
        return groups.get(row["gene"], row.get("cluster_id") or row["gene"])

    # Which disease groups use each item, so that a treatment particular to one disease can be told from one that many diseases use.
    used_by: dict[str, set[str]] = defaultdict(set)
    for row in _rows(popularity_from if popularity_from is not None else blocks, not_rows):
        track, item = _resolve(row, keys)
        if track is not None and _says(row["label"]) == "known_treatment":
            used_by[item].add(group_of(row))

    seen: dict[tuple[str, str], dict] = {}
    for row in _rows(blocks, not_rows):
        track, item = _resolve(row, keys)
        gene = row["gene"]
        says = _says(row["label"])
        at = (gene, item or f"not-in-the-catalogue:{row.get('intervention', '')}")
        if at not in seen or says == "known_treatment":
            seen[at] = {"row": row, "track": track, "item": item, "gene": gene, "group": group_of(row), "says": says}

    answers = []
    for entry in sorted(seen.values(), key=lambda e: (e["gene"], str(e["item"]))):
        item = entry["item"]
        users = used_by.get(item, set()) | {entry["group"]} if item else set()
        answers.append(Answer(
            block=entry["row"]["block"], gene=entry["gene"], group=entry["group"],
            track=entry["track"] or library.DRUG, item=item or "",
            says=entry["says"], strength=entry["row"]["label"],
            in_the_catalogue=item is not None,
            shared=bool(item and len(users - {entry["group"]}) > 0),
            groups_using_it=len(users) if entry["says"] == "known_treatment" and item else 0,
            resource=entry["row"].get("resource") or resources.of_source(entry["row"].get("source", "")),
        ))
    return Key(tuple(answers))
