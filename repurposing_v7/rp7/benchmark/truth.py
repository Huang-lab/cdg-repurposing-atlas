#!/usr/bin/env python3
"""The answer keys, in one shape, with nothing judged and nothing thrown away.

Four lists of what is used for a genetic disease were built at different times, under different conventions, and version 6 scored them as they came.
Three consequences followed, and all three are repaired here, on the label side only: no row is added, no row is removed, and nothing is decided by looking at what a method said.

**One item key.** The lists name a treatment by a catalogue identifier, and the same treatment appears under several. Reading every row through the same item key the methods use
is what makes "the method ranked 3,232 things and the answer key names one of them" a sentence about one scale instead of two.

**One track per item.** A thing that can be eaten was counted on both tracks, so 154 of the 328 drug-track answers on the development list were also nutrient answers,
and the two tracks were measuring overlapping things.

**One disease group.** Two genes causing one disorder must never be used to answer each other. Three different notions of a group were in use; there is one here,
and genes that share a complex are brought into one group, because a treatment for one subunit is not independent evidence for another.

Every answer is also marked as **shared** or **particular to its disease**. Three quarters of the drug answers are treatments that some other disease also uses,
so a list that simply knows which treatments are common does well without knowing anything about the disease in front of it. Measuring both is the only way to see past that.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from .. import known, library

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

    def by_gene(self, track: str) -> dict[str, frozenset[str]]:
        out: dict[str, set[str]] = defaultdict(set)
        for answer in self.treatments(track):
            out[answer.gene].add(answer.item)
        return {gene: frozenset(items) for gene, items in sorted(out.items())}

    def counts(self) -> dict:
        return {
            "answers": len(self.answers),
            "by_block": {block: sum(1 for a in self.answers if a.block == block) for block in sorted({a.block for a in self.answers})},
            "known_treatments": {track: len(self.treatments(track)) for track in (library.DRUG, library.NUTRIENT)},
            "harmful_or_failed": {track: len(self.harmful(track)) for track in (library.DRUG, library.NUTRIENT)},
            "genes": {track: len(self.genes(track)) for track in (library.DRUG, library.NUTRIENT)},
            "disease_groups": {track: len(self.groups(track)) for track in (library.DRUG, library.NUTRIENT)},
            "particular_to_their_disease": {
                track: sum(1 for a in self.treatments(track) if not a.shared) for track in (library.DRUG, library.NUTRIENT)
            },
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


def build(blocks: dict[str, Path]) -> Key:
    """One answer key from however many lists, each named so that every result can say which list it came from."""
    keys = {library.DRUG: library.key_of_entry(library.DRUG), library.NUTRIENT: library.key_of_entry(library.NUTRIENT)}
    groups = known.group_of_gene()

    raw: list[dict] = []
    for name, path in sorted(blocks.items()):
        with open(path, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                raw.append({**row, "block": name})

    # Which disease groups use each item, so that a treatment particular to one disease can be told from one that many diseases use.
    used_by: dict[str, set[str]] = defaultdict(set)
    seen: dict[tuple[str, str], dict] = {}
    for row in raw:
        track, item = None, None
        for candidate_track in (library.NUTRIENT, library.DRUG):
            found = keys[candidate_track].get(row.get("intervention_id") or row.get("therapeutic_id", ""))
            if found is not None:
                track, item = library.one_track(candidate_track, found)
                break
        gene = row["gene"]
        group = groups.get(gene, row.get("cluster_id") or gene)
        says = _says(row["label"])
        if track is not None and says == "known_treatment":
            used_by[item].add(group)
        at = (gene, item or f"not-in-the-catalogue:{row.get('intervention', '')}")
        if at not in seen or says == "known_treatment":
            seen[at] = {"row": row, "track": track, "item": item, "gene": gene, "group": group, "says": says}

    answers = []
    for entry in sorted(seen.values(), key=lambda e: (e["gene"], str(e["item"]))):
        item = entry["item"]
        answers.append(Answer(
            block=entry["row"]["block"], gene=entry["gene"], group=entry["group"],
            track=entry["track"] or library.DRUG, item=item or "",
            says=entry["says"], strength=entry["row"]["label"],
            in_the_catalogue=item is not None,
            shared=bool(item and len(used_by.get(item, set()) - {entry["group"]}) > 0),
        ))
    return Key(tuple(answers))
