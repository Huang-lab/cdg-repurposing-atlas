#!/usr/bin/env python3
"""Raise the amount of the broken gene, or of a gene that can cover for it.

When a patient has some working enzyme left, more of it may be enough. A drug that raises the amount of that gene's messenger RNA in cells is therefore a hypothesis,
and so is a drug that raises a second gene able to do the same job.

This is the method with the weakest record in the whole package, and saying so is half of what it is for.
In version 6 it produced 1,281 of the 1,376 drug rows a reader saw, while on the answer keys it got 8 of about 5,800 leads right and placed a known treatment in its top ten for no block at all.
Nothing here hides that. It keeps its place, it is graded, and the number beside it will say what it is worth.

What it measures is a change in messenger RNA in a cancer cell line, which is several steps away from more working protein in a patient's cells:
more message is not always more protein, protein made is not always folded, and folded protein is not always in the right compartment.
That sentence goes on every lead this method produces.

| Grade | The drug raises |
| --- | --- |
| `T1` | the gene itself, and two sources agree |
| `T2` | the gene itself, on one source |
| `T3` | a gene that can stand in for it, graded `P1` by the record of backups |
| `T4` | a gene that partly covers for it, graded `P2` |

A drug that lowers the gene somewhere else is never proposed for it, whatever else it does.
A backup graded `P3`, which means the two genes are related and nothing is recorded about one covering for the other, is not used: relatedness on its own is not a reason to raise a gene.
"""
from __future__ import annotations

import math
from collections import defaultdict
from functools import lru_cache

import pandas as pd

from .. import library, paths, relations, resources
from ..candidates import Candidate

METHOD = "transcription"
# Whether this method says anything about genes outside the 198, which is what decides whether it can be put to the benchmark at all.
CAN_BE_TESTED = True
# What this method reads and what it was fitted on, in the names of `resources.py`, so that the benchmark can say when its inputs and an answer list share a source.
INPUT_RESOURCES = (resources.COMPLEX_PORTAL, resources.HGNC, resources.LINCS, resources.UNIPROT)
LEARNED_ON = "nothing: no parameter was fitted, and the reasoning is a rule applied to what a drug does to the genes of a cell line"

GRADES = ("T1", "T2", "T3", "T4")
MEANING = {
    "T1": "raises the gene itself, and two sources of cell-line measurements agree",
    "T2": "raises the gene itself, on one source of cell-line measurements",
    "T3": "raises a gene that can stand in for the broken one",
    "T4": "raises a gene that partly covers for the broken one",
}
CAVEAT = ("this is a change in messenger RNA in cancer cell lines, which is several steps from more working protein in a patient: "
          "more message is not always more protein, protein made is not always folded, and folded protein is not always where it is needed")

# A lead needs this many separate studies behind it before it is worth showing at all.
MIN_STUDIES = 1


@lru_cache(maxsize=1)
def _signatures() -> tuple[dict[str, dict[str, tuple[frozenset[str], int, int]]], dict[str, set[str]]]:
    """Which drugs raise each gene, on how many sources, in how many studies and in how many of those a human cell line was used; and which drugs lower it.

    A drug that lowers a gene anywhere is kept apart, because raising a gene with something that also lowers it is not a hypothesis, it is a contradiction.
    The counts are kept because they are the only thing that separates one lead of this method from another: without them every lead of a grade would be equally good,
    and a measure that asks what is in the top ten would be reading an arbitrary order.
    """
    frame = pd.read_csv(paths.ENGINE_CACHES / "perturbation_signatures.csv.gz", dtype=str, keep_default_na=False)
    frame = frame[frame["n_studies"].astype(int) >= MIN_STUDIES]
    sources: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    studies: dict[tuple[str, str], int] = defaultdict(int)
    human: dict[tuple[str, str], int] = defaultdict(int)
    lowers: dict[str, set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        if row.direction != "up":
            lowers[row.gene].add(row.group_key)
            continue
        sources[row.gene][row.group_key].add(row.source)
        studies[(row.gene, row.group_key)] += int(row.n_studies)
        human[(row.gene, row.group_key)] += int(row.human_hits)
    raises = {
        gene: {drug: (frozenset(found), studies[(gene, drug)], human[(gene, drug)]) for drug, found in by_drug.items()}
        for gene, by_drug in sources.items()
    }
    return raises, dict(lowers)


def _studies(count: int) -> str:
    return "1 study" if count == 1 else f"{count} studies"


def _weight(studies: int, human: int) -> float:
    """How much there is behind one lead: more studies and more of them in human cells, with each extra study worth less than the one before."""
    return math.log2(1 + studies) + 0.5 * math.log2(1 + human)


@lru_cache(maxsize=1)
def _item_of_drug_group() -> dict[str, str]:
    """The signatures name a drug by its catalogue identifier; this is which item that is."""
    out: dict[str, str] = {}
    for key, item in library.items(library.DRUG).items():
        if item.chembl_id:
            out[item.chembl_id] = key
    return out


def _backups(gene: str) -> list[relations.Backup]:
    return [backup for backup in relations.backups_for(gene) if backup.grade in ("P1", "P2")]


def for_gene(gene: str) -> list[Candidate]:
    raises, lowers = _signatures()
    of_group = _item_of_drug_group()
    out: list[Candidate] = []
    seen: set[str] = set()

    def add(grade: str, group: str, because: str, strength: float, via: str = "") -> None:
        key = of_group.get(group)
        if key is None or key in seen or group in lowers.get(gene, set()):
            return
        seen.add(key)
        track, key = library.one_track(library.DRUG, key)
        name = library.items(track)[key].name
        out.append(Candidate(gene=gene, track=track, item=key, method=METHOD, grade=grade,
                             because=f"{name} {because}; {CAVEAT}", strength=strength, via=via))

    for group, (sources, studies, human) in sorted(raises.get(gene, {}).items()):
        grade = "T1" if len(sources) > 1 else "T2"
        add(grade, group, f"raises the amount of {gene} in cells, in {_studies(studies)} ({' and '.join(sorted(sources))})", _weight(studies, human))

    for backup in _backups(gene):
        grade = "T3" if backup.grade == "P1" else "T4"
        for group, (_sources, studies, human) in sorted(raises.get(backup.backup, {}).items()):
            add(grade, group,
                f"raises the amount of {backup.backup} in cells in {_studies(studies)}, and {backup.backup} can cover for {gene} because {backup.because}",
                _weight(studies, human), via=backup.backup)
    return out


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


def reachable_genes() -> frozenset[str]:
    raises, _lowers = _signatures()
    return frozenset(raises)
