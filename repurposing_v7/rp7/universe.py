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

from . import io, library, paths
from .engines import borrowed, bypass, donor, supply, transcription

METHODS = (supply, bypass, donor, borrowed, transcription)


@lru_cache(maxsize=1)
def cdg_genes() -> tuple[str, ...]:
    with open(paths.CDG_CATALOG / "gene_catalog.csv", newline="", encoding="utf-8") as handle:
        return tuple(row["gene"] for row in csv.DictReader(handle))


@lru_cache(maxsize=1)
def scored_genes() -> tuple[str, ...]:
    """Every gene a method can reach, and every CDG gene, whether reachable or not."""
    reachable: set[str] = set(cdg_genes())
    for module in METHODS:
        reachable |= set(module.reachable_genes())
    return tuple(sorted(reachable))


def run() -> dict:
    genes = scored_genes()
    cdg = set(cdg_genes())
    reach = {module.METHOD: len(module.reachable_genes()) for module in METHODS}
    cdg_reach = {module.METHOD: len(set(module.reachable_genes()) & cdg) for module in METHODS}
    report = {
        "genes_scored": len(genes),
        "cdg_genes": len(cdg),
        "cdg_genes_no_method_reaches": len(cdg - {gene for module in METHODS for gene in module.reachable_genes()}),
        "drug_items": len(library.items(library.DRUG)),
        "nutrient_items": len(library.items(library.NUTRIENT)),
        "genes_each_method_reaches": reach,
        "cdg_genes_each_method_reaches": cdg_reach,
        "methods_that_can_be_tested": sorted(module.METHOD for module in METHODS if module.CAN_BE_TESTED),
        "methods_that_cannot_be_tested": sorted(module.METHOD for module in METHODS if not module.CAN_BE_TESTED),
    }
    io.write_json(paths.OUTPUTS / "universe.json", report)
    return report
