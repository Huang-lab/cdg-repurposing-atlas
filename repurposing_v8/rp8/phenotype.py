#!/usr/bin/env python3
"""What the Human Phenotype Ontology says of the clinical features of the diseases of each gene, and how alike two genes are by them.

Two genes whose diseases look alike in the clinic (the same seizures, the same enlarged liver, the same low blood sugar) are often close in the biology, and a treatment that is established for one is a reason to ask about the other.
The HPO is the vocabulary that clinicians use to say what a patient has, arranged so that each feature is a kind of a broader one (a febrile seizure is a seizure, which is an abnormality of the nervous system), and its annotation file
says which features the diseases of a gene are recorded with. `scripts/fetch_v8_inputs.py phenotype` made two tables of the release: which features are recorded for each gene, and the features themselves, with what each is a kind of,
how many genes show it and its weight.

**What a gene shows.** Every feature recorded for any disease of the gene, however rare it is in the disease, and every broader feature that each one is a kind of, within the branch of phenotypic abnormalities.
A gene annotated to a seizure also shows an abnormality of the nervous system, so two genes that differ in what kind of seizure they have still have the broader feature in common.

**How alike two genes are.** The weight of what they both show over the weight of what either shows: the weighted Jaccard index of the two sets of features, which the literature on phenotype similarity calls simGIC.
A feature that few genes show weighs a lot and a feature that most genes show weighs little, so two genes that both show an abnormality of the nervous system are not alike by that alone, and two genes that share a rare feature are.
The weights are whole numbers (the table's `weight`: the logarithm of how many times rarer than the whole population of genes the feature is, in millionths), so every sum is exact and the same on every machine,
and the one division is the last step. The index is 1 for a gene and itself, 0 for two genes that share nothing that weighs anything, and it does not depend on the order of the two.

**What it cannot see.** The features are merged over every disease of a gene, so a gene with two unrelated diseases looks like both, and a feature that is rare in its disease counts like one that every patient has.
A gene that has been studied more has more features written down and is alike more genes for that reason. What is compared is what has been written down, which says as much about the literature as about the biology.
"""
from __future__ import annotations

import csv
import gzip
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from functools import lru_cache

from . import paths


@dataclass(frozen=True)
class Term:
    """One feature of the ontology, as the table of terms records it."""

    id: str
    name: str
    parents: tuple[str, ...]     # the features it is a kind of, within the branch of phenotypic abnormalities
    genes: int                   # how many genes show it, directly or through a feature below it
    weight: int                  # how much it says that two genes both show it, in millionths


class Annotations:
    """The features of every gene, with the weight of each, and how alike two genes are by them.

    It is built from the terms and from the pairs of a gene and a feature as the annotations give them (the ones the table holds), and it adds, for each pair, every feature that the feature is a kind of.
    The tables of this package are read by `held()`; a test builds one of its own from a few made-up terms.
    """

    def __init__(self, terms: Mapping[str, Term], pairs: Iterable[tuple[str, str]]):
        self.terms: dict[str, Term] = dict(terms)
        above: dict[str, frozenset[str]] = {}

        def climb(term: str) -> frozenset[str]:
            if term not in above:
                above[term] = frozenset()       # a loop would end here and not run for ever
                found: set[str] = set()
                for parent in self.terms[term].parents:
                    if parent not in self.terms:
                        raise ValueError(f"{term} is a kind of {parent}, which the table of terms does not hold")
                    found |= {parent} | climb(parent)
                above[term] = frozenset(found)
            return above[term]

        direct: dict[str, set[str]] = {}
        for gene, term in pairs:
            if term not in self.terms:
                raise ValueError(f"{gene} is annotated to {term}, which the table of terms does not hold")
            direct.setdefault(gene, set()).add(term)
        self.features: dict[str, frozenset[str]] = {gene: frozenset(found.union(*(climb(term) for term in found))) for gene, found in sorted(direct.items())}
        self._weight = {term: found.weight for term, found in self.terms.items()}
        self._total = {gene: sum(self._weight[term] for term in features) for gene, features in self.features.items()}

    def _overlap(self, mine: frozenset[str], total: int, other: str) -> float:
        """How alike a gene that shows `mine` (which weigh `total`) is to another. A gene with no feature recorded shares nothing, so it is alike nothing, and the one division is the last step."""
        shared = sum(map(self._weight.__getitem__, mine & self.features.get(other, frozenset())))
        return shared / (total + self._total[other] - shared) if shared else 0.0

    def similarity(self, one: str, other: str) -> float:
        """How alike two genes are, from 0 to 1. A gene with no feature recorded is alike nothing."""
        mine = self.features.get(one)
        return self._overlap(mine, self._total[one], other) if mine else 0.0

    def alike(self, gene: str, among: Iterable[str], most: int) -> list[tuple[str, float]]:
        """The `most` genes of `among` that are most alike this one, the closest first, with how alike each is. A tie goes to the symbol that sorts first, so nothing depends on the order `among` is given in;
        the gene itself is never one of them, and a gene that shares nothing that weighs anything is not alike at all, so there may be fewer than `most`."""
        mine = self.features.get(gene)
        if not mine:
            return []
        total = self._total[gene]
        found = [(other, similarity) for other in set(among) - {gene} if (similarity := self._overlap(mine, total, other)) > 0]
        found.sort(key=lambda pair: (-pair[1], pair[0]))
        return found[:most]

    def in_common(self, one: str, other: str, most: int) -> list[str]:
        """The names of the features that two genes both show and that weigh most, at most `most`, a tie going to the name."""
        shared = self.features.get(one, frozenset()) & self.features.get(other, frozenset())
        return [self.terms[term].name for term in sorted(shared, key=lambda term: (-self._weight[term], self.terms[term].name, term))[:most]]


@lru_cache(maxsize=1)
def held() -> Annotations:
    """The annotations of the release this package holds."""
    with gzip.open(paths.NETWORKS / "phenotype_terms.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        terms = {row["term"]: Term(row["term"], row["name"], tuple(parent for parent in row["parents"].split(";") if parent), int(row["genes"]), int(row["weight"])) for row in csv.DictReader(handle)}
    with gzip.open(paths.NETWORKS / "phenotype_gene_terms.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        pairs = [(row["gene"], row["term"]) for row in csv.DictReader(handle)]
    return Annotations(terms, pairs)


def genes() -> frozenset[str]:
    """The genes with at least one feature recorded."""
    return frozenset(held().features)
