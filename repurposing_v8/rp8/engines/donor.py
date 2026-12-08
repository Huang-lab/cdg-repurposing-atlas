#!/usr/bin/env python3
"""Raise the sugar donor a weakened transferase or carrier is short of.

Many CDG genes are transferases: they take a sugar from a donor and put it on a growing glycan, or they carry that donor into the compartment where it is used.
A patient with some enzyme left may be limited by how much donor the enzyme can find rather than by the enzyme itself, so raising the donor can raise the flow through a weakened step.
That is the reasoning behind giving galactose in PGM1-CDG, and it is why it is written down as its own idea with its own record rather than folded into direct supply.

Two grades, because the two cases are not equally direct:

| Grade | The gene is |
| --- | --- |
| `D1` | a carrier that brings the donor into the compartment, so more donor outside means more inside |
| `D2` | a transferase that uses the donor, so more donor helps only if the enzyme has some activity left |

What this cannot do is stated beside every lead: it cannot help when no enzyme is left at all, and it depends on the thing being absorbed when swallowed,
on the enzymes that turn it into the donor still working, and on the donor reaching the right compartment.
"""
from __future__ import annotations

from functools import lru_cache

import pandas as pd

from .. import library, paths, resources
from ..candidates import Candidate

METHOD = "donor"
# Whether this method says anything about genes outside the 198, which is what decides whether it can be put to the benchmark at all.
# The table of sugar donors was built for the 198 CDG genes and for no others, so this method has nothing to say about any other disease.
# It can therefore never be put to the benchmark here, and every lead it produces has to carry that: it has found a treatment that is already known,
# the fucose for SLC35C1, and it has no measured record, and those two facts belong next to each other rather than one of them quietly.
CAN_BE_TESTED = False
# What this method reads and what it was fitted on, in the names of `resources.py`, so that the benchmark can say when its inputs and an answer list share a source.
INPUT_RESOURCES = (resources.CURATED_DONOR_TABLE,)
LEARNED_ON = "nothing: no parameter was fitted, and the donors were written down by hand for the CDG genes"

GRADES = ("D1", "D2")
MEANING = {
    "D1": "the gene carries the donor into the compartment where it is used",
    "D2": "the gene is a transferase that uses the donor",
}
CANNOT = ("this cannot help when no enzyme activity is left, and it depends on the thing being absorbed, "
          "on the enzymes that turn it into the donor still working, and on the donor reaching the right compartment")


@lru_cache(maxsize=1)
def _pairs() -> dict[str, list[dict]]:
    """Gene and nutrient pairs where raising the nutrient would raise a sugar donor the gene needs.

    A pair marked disqualified is one where the gene is itself on the route that turns the nutrient into the donor, so giving it cannot work; those are left out here
    and recorded by `rp8.rules` instead, which is where a reader looks for what was ruled out.
    """
    frame = pd.read_csv(paths.ENGINE_CACHES / "donor_pairs.csv", dtype=str, keep_default_na=False)
    out: dict[str, list[dict]] = {}
    for row in frame.to_dict("records"):          # `class` is a keyword, so the rows are read as plain dictionaries
        if row["status"] != "candidate" or row["library"] != "nutrient":
            continue
        out.setdefault(row["gene"], []).append({"entry": row["therapeutic_id"], "donor": row["donor"], "precursor": row["precursor"], "kind": row["class"]})
    return {gene: rows for gene, rows in sorted(out.items())}


def for_gene(gene: str) -> list[Candidate]:
    keys = library.key_of_entry(library.NUTRIENT)
    out: list[Candidate] = []
    seen: set[str] = set()
    for pair in _pairs().get(gene, ()):
        key = keys.get(pair["entry"])
        if key is None or key in seen:
            continue
        seen.add(key)
        carrier = "transporter" in pair["kind"] or "carrier" in pair["kind"]
        grade = "D1" if carrier else "D2"
        name = library.items(library.NUTRIENT)[key].name
        role = "carries" if carrier else "uses"
        out.append(Candidate(
            gene=gene, track=library.NUTRIENT, item=key, method=METHOD, grade=grade,
            because=f"{gene} {role} the sugar donor {pair['donor']}, and {name} raises it; {CANNOT}",
            strength=4.2 if carrier else 2.4, via=pair["donor"],
        ))
    return out


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


def reachable_genes() -> frozenset[str]:
    return frozenset(_pairs())
