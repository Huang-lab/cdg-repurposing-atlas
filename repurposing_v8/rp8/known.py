#!/usr/bin/env python3
"""What is already established for a gene, and which disease group a gene belongs to.

Three readers need this and nothing else does: the two methods that borrow a treatment, from a disease close by in the biology (`borrowed`) and from one whose clinical features look alike (`phenotype`), and the benchmark.
It is kept apart from both so that a reader can see, in one place, exactly what the package treats as a known answer and where each one came from.

Three sources, and the difference between them matters:

- the **answer keys** for other genetic diseases, which say what is used for a gene and how strongly that is supported;
- the **published CDG records**, which say what has been reported for a CDG gene in patients or in the laboratory;
- the **disease groups**, which say which genes belong to the same disorder, so that a method cannot borrow an answer from the very disease it is being asked about.

Blocks C and D are not read here, nor anywhere but the scorer. They were opened in earlier versions and a method that could see them could be fitted to them without anyone noticing.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from functools import lru_cache

from . import library, paths

# A row of an answer key counts as established when it is one of these. The weak kind is most of them, and that is a limit on everything built on it.
ESTABLISHED_LABELS = ("positive_strict", "positive_weak")
# A published CDG record counts when it reports a benefit in patients or a rescue in the laboratory. Group 4 is symptom relief and group 3 was an earlier version's own predictions.
ESTABLISHED_CDG_GROUPS = ("1", "2")


@lru_cache(maxsize=1)
def _answer_keys() -> list[dict]:
    rows: list[dict] = []
    for name in ("development.csv", "block_b.csv"):
        path = paths.TRUTH / name
        paths.assert_not_used_block(path)
        with open(path, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                rows.append({**row, "from_block": name.replace(".csv", "")})
    return rows


@lru_cache(maxsize=1)
def established_for_other_diseases() -> dict[str, frozenset[tuple[str, str]]]:
    """For each gene of the answer keys, the items established for it, as (track, item key)."""
    keys = {library.DRUG: library.key_of_entry(library.DRUG), library.NUTRIENT: library.key_of_entry(library.NUTRIENT)}
    out: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for row in _answer_keys():
        if row["label"] not in ESTABLISHED_LABELS:
            continue
        for track in (library.NUTRIENT, library.DRUG):
            key = keys[track].get(row["intervention_id"])
            if key is not None:
                out[row["gene"]].add(library.one_track(track, key))
                break
    return {gene: frozenset(items) for gene, items in sorted(out.items())}


@lru_cache(maxsize=1)
def established_for_cdg() -> dict[str, frozenset[tuple[str, str]]]:
    """For each CDG gene, the items reported to help in patients or in the laboratory."""
    keys = {library.DRUG: library.key_of_entry(library.DRUG), library.NUTRIENT: library.key_of_entry(library.NUTRIENT)}
    out: dict[str, set[tuple[str, str]]] = defaultdict(set)
    with open(paths.CDG_EVIDENCE / "treatments.csv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["group"] not in ESTABLISHED_CDG_GROUPS:
                continue
            for track in (library.NUTRIENT, library.DRUG):
                key = keys[track].get(row["library_id"])
                if key is not None:
                    out[row["gene"]].add(library.one_track(track, key))
                    break
    return {gene: frozenset(items) for gene, items in sorted(out.items())}


@lru_cache(maxsize=1)
def group_of_gene() -> dict[str, str]:
    """Which disease group each gene belongs to.

    For a gene of the answer keys it is the group recorded there, so that two genes causing one disorder are never used to answer each other.
    For a CDG gene it is the gene itself, because each CDG form is named after its gene; genes that share a complex are brought together as well,
    since a treatment for one subunit of a complex is not independent evidence for another.
    """
    out: dict[str, str] = {}
    for row in _answer_keys():
        out.setdefault(row["gene"], row["cluster_id"] or row["gene"])

    from . import relations                      # imported here: only this function needs to know which genes share a complex
    partners = relations._complex_partners()
    for gene in sorted(set(established_for_cdg()) | set(partners)):
        out.setdefault(gene, gene)
    for gene in sorted(partners):
        members = sorted({gene} | set(partners[gene]))
        leader = members[0]
        if all(out.get(member, member) == member for member in members):
            for member in members:
                out[member] = leader
    return out


def established(gene: str) -> frozenset[tuple[str, str]]:
    """Everything established for one gene, from either source."""
    return established_for_other_diseases().get(gene, frozenset()) | established_for_cdg().get(gene, frozenset())


def group(gene: str) -> str:
    return group_of_gene().get(gene, gene)
