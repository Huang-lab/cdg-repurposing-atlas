#!/usr/bin/env python3
"""Which genes are scored, and which candidates they are scored against.

Two lists decide the size of every number in the package, so they are settled here, once, and written down.

The **genes** are every gene any method can say something about, plus the 198 CDG genes whether a method can speak for them or not.
Leaving out a gene no method reaches would flatter every coverage figure, because a gene nobody can help would never appear in the denominator.

The **candidates** are the two catalogues, counted in items rather than in catalogue rows, because that is what a reader is offered and what the benchmark ranks.
Version 6 ranked 4,355 drug entries in its benchmark while its tables offered about 3,241 items, so the two numbers described different things.
"""
from __future__ import annotations

import csv
from functools import lru_cache
from pathlib import Path

from . import io, library, paths
from .engines import ALL as METHODS


@lru_cache(maxsize=1)
def cdg_genes() -> tuple[str, ...]:
    with open(paths.CDG_CATALOG / "gene_catalog.csv", newline="", encoding="utf-8") as handle:
        return tuple(row["gene"] for row in csv.DictReader(handle))


def scored_genes(methods: tuple | None = None) -> tuple[str, ...]:
    """Every gene a method can reach, and every CDG gene, whether reachable or not. `methods` is for a comparison that needs only some of the methods; left out, it is all of them."""
    return _scored_genes(tuple(METHODS if methods is None else methods))


@lru_cache(maxsize=4)
def _scored_genes(methods: tuple) -> tuple[str, ...]:
    reachable: set[str] = set(cdg_genes())
    for module in methods:
        reachable |= set(module.reachable_genes())
    return tuple(sorted(reachable))


def run(methods: tuple | None = None, into: Path | None = None) -> dict:
    """Written to `outputs` of this package. `methods` and `into` are for the check that the five methods of version 7 alone still write what version 7 wrote: that run writes to a folder of its own."""
    methods = tuple(METHODS if methods is None else methods)
    genes = scored_genes(methods)
    cdg = set(cdg_genes())
    reach = {module.METHOD: len(module.reachable_genes()) for module in methods}
    cdg_reach = {module.METHOD: len(set(module.reachable_genes()) & cdg) for module in methods}
    report = {
        "genes_scored": len(genes),
        "cdg_genes": len(cdg),
        "cdg_genes_no_method_reaches": len(cdg - {gene for module in methods for gene in module.reachable_genes()}),
        "drug_items": len(library.items(library.DRUG)),
        "nutrient_items": len(library.items(library.NUTRIENT)),
        "genes_each_method_reaches": reach,
        "cdg_genes_each_method_reaches": cdg_reach,
        "methods_that_can_be_tested": sorted(module.METHOD for module in methods if module.CAN_BE_TESTED),
        "methods_that_cannot_be_tested": sorted(module.METHOD for module in methods if not module.CAN_BE_TESTED),
    }
    io.write_json((paths.OUTPUTS if into is None else into) / "universe.json", report)
    return report
