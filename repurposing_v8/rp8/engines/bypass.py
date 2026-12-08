#!/usr/bin/env python3
"""Feed a route around the blocked step.

Supplying what the broken enzyme would have made is one idea; going round it is another, and they are not the same.
When a cell can reach the same end by a second route, a nutrient that feeds that route can carry the traffic the blocked step cannot.
This is the reasoning that recovers mannose for MPI: MPI cannot turn fructose-6-phosphate into mannose-6-phosphate, and swallowed mannose enters the pathway past the block.

Whether a route exists was worked out once, on the metabolic model, by asking whether the model can still reach the end product with the gene's reaction switched off and the nutrient allowed in.
That answer is read here rather than recomputed, because the model and the method that searched it are both frozen inputs.

Two grades:

| Grade | The lead is |
| --- | --- |
| `B1` | a nutrient that feeds a route reaching the whole of what the blocked step would have produced |
| `B2` | a nutrient that feeds a route reaching part of it |

On the answer keys this method put forward 103 leads of which 10 were known treatments.
"""
from __future__ import annotations

from functools import lru_cache

import pandas as pd

from .. import library, paths, resources
from ..candidates import Candidate

METHOD = "bypass"
# Whether this method says anything about genes outside the 198, which is what decides whether it can be put to the benchmark at all.
CAN_BE_TESTED = True
# What this method reads and what it was fitted on, in the names of `resources.py`, so that the benchmark can say when its inputs and an answer list share a source.
INPUT_RESOURCES = (resources.HUMAN_GEM,)
LEARNED_ON = "nothing: no parameter was fitted, and the routes were worked out once on the metabolic model"

GRADES = ("B1", "B2")
MEANING = {
    "B1": "feeds a route that reaches the whole of what the blocked step would have made",
    "B2": "feeds a route that reaches part of it",
}
_GRADE_OF_LAYER = {"FB_full": "B1", "FB_partial": "B2"}


@lru_cache(maxsize=1)
def _routes() -> dict[str, list[tuple[str, str, float]]]:
    frame = pd.read_csv(paths.ENGINE_CACHES / "flux_bypass_scores.csv.gz", dtype=str, keep_default_na=False)
    out: dict[str, list[tuple[str, str, float]]] = {}
    for row in frame.itertuples(index=False):
        grade = _GRADE_OF_LAYER.get(row.layer)
        if grade is None:
            continue
        out.setdefault(row.gene, []).append((row.intervention_id, grade, float(row.score)))
    return {gene: sorted(rows, key=lambda r: (-r[2], r[0])) for gene, rows in sorted(out.items())}


def for_gene(gene: str) -> list[Candidate]:
    keys = library.key_of_entry(library.NUTRIENT)
    out: list[Candidate] = []
    seen: set[str] = set()
    for entry, grade, score in _routes().get(gene, ()):
        key = keys.get(entry)
        if key is None or key in seen:
            continue
        seen.add(key)
        name = library.items(library.NUTRIENT)[key].name
        whole = "the whole of what the blocked step would have made" if grade == "B1" else "part of what the blocked step would have made"
        out.append(Candidate(
            gene=gene, track=library.NUTRIENT, item=key, method=METHOD, grade=grade,
            because=f"with {gene} switched off in the metabolic model, {name} feeds a route that still reaches {whole}",
            strength=score, supplies_a_product=True,
        ))
    return out


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


def reachable_genes() -> frozenset[str]:
    return frozenset(_routes())
