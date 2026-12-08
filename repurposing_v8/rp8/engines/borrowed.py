#!/usr/bin/env python3
"""Borrow a treatment from a disease that is close by.

When something is established for a gene, the genes nearest it are worth asking about: a partner in the same complex, another gene running the same reaction,
another gene on the same short pathway. This is how galactose moves between PGM1 and SLC35A2 in the literature, and it is the reasoning a clinician uses first.

It is also the only method here that reads the answers. That makes two rules non-negotiable.

**The gene's own disease group is always left out.** A treatment is only ever borrowed from a disease other than the one being asked about, at release as well as in the benchmark.
Without that the method would hand back the answer it was given and call it a prediction.

**It is measured against the same list without the relatedness.** A list of the treatments used by the most other diseases is a strong one: on the answer keys it puts a known treatment
in the top ten for 37 of every 100 genes on the drug track. The question this method has to answer is not whether it beats chance, which is easy, but whether knowing
*which* diseases are close by beats simply knowing which treatments are common. That comparison is the benchmark's primary test, and this method exists to be held to it.

| Grade | The treatment is established for |
| --- | --- |
| `R1` | a gene in the same complex, or one that runs the same reaction |
| `R2` | a gene that shares a specific metabolite |
| `R3` | a gene on the same short pathway |
"""
from __future__ import annotations

from collections import defaultdict
from functools import lru_cache

import pandas as pd

from .. import humangem, library, paths, relations, resources
from ..candidates import Candidate

METHOD = "borrowed"
# Whether this method says anything about genes outside the 198, which is what decides whether it can be put to the benchmark at all.
CAN_BE_TESTED = True
# What this method reads and what it was fitted on, in the names of `resources.py`, so that the benchmark can say when its inputs and an answer list share a source.
# It reads the answers of the development list and of block B, for the diseases other than the one it is asked about, and that is stated here so that it is stated beside every figure of those two lists.
INPUT_RESOURCES = (resources.THE_DEVELOPMENT_LIST, resources.BLOCK_B, resources.COMPLEX_PORTAL, resources.HGNC, resources.HUMAN_GEM, resources.REACTOME, resources.UNIPROT)
LEARNED_ON = "the answers of the development list and of block B for other diseases, which it copies to the genes nearest them"

GRADES = ("R1", "R2", "R3")
MEANING = {
    "R1": "established for a gene in the same complex, or one that runs the same reaction",
    "R2": "established for a gene that shares a specific metabolite",
    "R3": "established for a gene on the same short pathway",
}

# A pathway with more genes than this says too little about any one of them to carry a treatment across.
MAX_PATHWAY_GENES = 25
# A metabolite shared by more genes than this is a currency of the cell, not a thing two diseases have in common.
MAX_GENES_PER_METABOLITE = 20


@lru_cache(maxsize=1)
def _same_pathway() -> dict[str, frozenset[str]]:
    frame = pd.read_csv(paths.NETWORKS / "reactome_gene_pathways.csv.gz", dtype=str, keep_default_na=False)
    frame = frame[frame["is_metabolic_or_transport"] == "1"]
    members: dict[str, set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        members[row.pathway_id].add(row.gene)
    out: dict[str, set[str]] = defaultdict(set)
    for genes in members.values():
        if len(genes) <= MAX_PATHWAY_GENES:
            for gene in genes:
                out[gene] |= genes - {gene}
    return {gene: frozenset(others) for gene, others in sorted(out.items())}


@lru_cache(maxsize=1)
def _shares_a_metabolite() -> dict[str, frozenset[str]]:
    model = humangem.read()
    genes_of: dict[str, set[str]] = defaultdict(set)
    for rid, reaction in model.reactions.items():
        for species in reaction.substrates | reaction.products:
            genes_of[species] |= set(reaction.genes)
    out: dict[str, set[str]] = defaultdict(set)
    for genes in genes_of.values():
        if len(genes) <= MAX_GENES_PER_METABOLITE:
            for gene in genes:
                out[gene] |= genes - {gene}
    return {gene: frozenset(others) for gene, others in sorted(out.items())}


@lru_cache(maxsize=1)
def _same_step() -> dict[str, frozenset[str]]:
    """A partner in a small complex, or a gene that runs the same reaction. The closest two genes get."""
    out: dict[str, set[str]] = defaultdict(set)
    for gene, partners in relations._complex_partners().items():
        out[gene] |= set(partners)
    model = humangem.read()
    for reaction in model.reactions.values():
        if len(reaction.genes) <= 10:
            for gene in reaction.genes:
                out[gene] |= set(reaction.genes) - {gene}
    return {gene: frozenset(others) for gene, others in sorted(out.items())}


def _neighbours(gene: str) -> list[tuple[str, str, str]]:
    """Every gene close to this one, with the grade that closeness earns and how to say it."""
    out: list[tuple[str, str, str]] = []
    seen: set[str] = set()
    for grade, how, neighbours in (
        ("R1", "is in the same complex as {0}, or runs the same reaction", _same_step().get(gene, frozenset())),
        ("R2", "shares a specific metabolite with {0}", _shares_a_metabolite().get(gene, frozenset())),
        ("R3", "is on the same short pathway as {0}", _same_pathway().get(gene, frozenset())),
    ):
        for other in sorted(neighbours):
            if other not in seen:
                seen.add(other)
                out.append((other, grade, how))
    return out


def for_gene(gene: str, established=None, group_of=None) -> list[Candidate]:
    """Leads borrowed for one gene.

    `established` says, for a gene, which items are established treatments for it; `group_of` says which disease group a gene belongs to.
    Both can be passed in, because the benchmark runs this method with one disease group held out and has to be able to say so;
    left out, they are what `rp8.known` records, which is what a release uses.
    """
    from .. import known

    established = established or known.established
    group_of = group_of or known.group
    own_group = group_of(gene)
    out: list[Candidate] = []
    seen: set[str] = set()
    for other, grade, how in _neighbours(gene):
        if group_of(other) == own_group:
            continue              # never borrow from the gene's own disease group, at release or in the benchmark
        for track, key in established(other):
            if key in seen:
                continue
            seen.add(key)
            name = library.items(track)[key].name
            out.append(Candidate(
                gene=gene, track=track, item=key, method=METHOD, grade=grade,
                because=f"{name} is established for {other}, which {how.format(gene)}",
                strength={"R1": 3.0, "R2": 2.0, "R3": 1.0}[grade], via=other,
            ))
    return out


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


def reachable_genes() -> frozenset[str]:
    """Genes with at least one neighbour that has an established treatment; anywhere else this method has nothing to say."""
    from .. import known

    with_an_answer = set(known.established_for_other_diseases()) | set(known.established_for_cdg())
    close = frozenset(_same_step()) | frozenset(_shares_a_metabolite()) | frozenset(_same_pathway())
    return frozenset(gene for gene in close if any(other in with_an_answer for other, _g, _h in _neighbours(gene)))
