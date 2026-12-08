#!/usr/bin/env python3
"""Give the cell what the broken step would have made.

This is the oldest and the best-supported idea in the package. If an enzyme cannot make a thing, give the thing.
It is also the method with the strongest record on the answer keys: on the development and spent sets, about a quarter of the leads it put forward turned out to be known treatments.
That is why its leads sit above everything else.

Two sources say what a gene makes, needs or carries, and this method reads both.
One is a table of signed relations between a gene and a metabolite, built from the metabolic model and from pathway annotation.
The other is a table of parts, which records for each gene and each nutrient whether the nutrient is a product of one of its reactions, something it carries,
something it needs as a cofactor, or something that would raise a substrate the enzyme is struggling to bind.

Four grades, in the order of how directly the lead answers the shortage:

| Grade | The lead is |
| --- | --- |
| `S1` | what the gene's own reaction makes, or something it carries |
| `S2` | a cofactor the gene needs |
| `S3` | something that would raise a substrate a weakened enzyme is struggling to bind |
| `S4` | something that takes part in a small pathway the gene is in |

A lead from this method claims to supply a product, so the register checks it against two facts: a leaving group is never what a blocked enzyme is short of,
and when the broken enzyme is one that breaks things down, the patient has too much substrate rather than too little product.
"""
from __future__ import annotations

from collections import defaultdict
from functools import lru_cache

import pandas as pd

from .. import humangem, library, paths, resources
from ..candidates import Candidate

METHOD = "supply"
# Whether this method says anything about genes outside the 198, which is what decides whether it can be put to the benchmark at all.
CAN_BE_TESTED = True
# What this method reads and what it was fitted on, in the names of `resources.py`, so that the benchmark can say when its inputs and an answer list share a source.
INPUT_RESOURCES = (resources.HUMAN_GEM, resources.REACTOME)
LEARNED_ON = "nothing: no parameter was fitted, and the reasoning is a rule applied to the metabolic model and to pathway annotation"

GRADES = ("S1", "S2", "S3", "S4")
MEANING = {
    "S1": "what the gene's own reaction makes, or something it carries",
    "S2": "a cofactor the gene needs in order to work at all",
    "S3": "something that would raise a substrate a weakened enzyme is struggling to bind",
    "S4": "something that takes part in a small pathway the gene is in",
}

# A pathway with more genes than this says too little about any one of them for its metabolites to be a lead for that gene.
MAX_PATHWAY_GENES = 25
# A metabolite that takes part in more pathways than this is a currency of the cell, not an answer to one gene.
MAX_PATHWAYS_PER_METABOLITE = 25


@lru_cache(maxsize=1)
def _adjacency() -> pd.DataFrame:
    frame = pd.read_csv(paths.NETWORKS / "signed_adjacency.csv.gz", dtype=str, keep_default_na=False)
    for column in ("adj_product", "adj_cofactor_transport", "adj_substrate_only", "adj_pathway_substrate"):
        frame[column] = frame[column] == "1"
    return frame


@lru_cache(maxsize=1)
def _parts() -> dict[str, list[dict]]:
    """For each gene, what each nutrient is to it: a product of one of its reactions, something it carries, a cofactor it needs, or something that would help a weakened enzyme bind.

    This is the table that holds the answers already known for several CDG genes, which is why the method reads it as well as the signed relations.
    """
    frame = pd.read_csv(paths.ENGINE_CACHES / "cofactor_components.csv.gz", dtype=str, keep_default_na=False)
    out: dict[str, list[dict]] = defaultdict(list)
    for row in frame.itertuples(index=False):
        out[row.gene].append({
            "entry": row.intervention_id,
            "name": row.name,
            "product": bool(row.product),
            "transported": bool(row.transported),
            "cofactor_tier": row.tier,
            "helps_binding": bool(row.km),
            "pathway_product": bool(row.pathway_product),
            "is_metal": row.is_metal == "True",
            "notes": row.notes,
        })
    return {gene: rows for gene, rows in sorted(out.items())}


@lru_cache(maxsize=1)
def _pathway_metabolites() -> dict[str, list[tuple[str, int]]]:
    """For each gene, the metabolites of the small pathways it is in, with how many genes that pathway has."""
    genes = pd.read_csv(paths.NETWORKS / "reactome_gene_pathways.csv.gz", dtype=str, keep_default_na=False)
    metabolites = pd.read_csv(paths.NETWORKS / "reactome_metabolite_pathways.csv.gz", dtype=str, keep_default_na=False)
    # Only a pathway that is about metabolism or transport. An audit of version 4 found a seizure medicine proposed for three trafficking genes
    # because their vesicle pathways were read as metabolic.
    genes = genes[genes["is_metabolic_or_transport"] == "1"]
    metabolites = metabolites[metabolites["pathway_id"].isin(set(genes["pathway_id"]))]
    gene_column = "gene"
    size = genes.groupby("pathway_id")[gene_column].nunique().to_dict()
    appears_in = metabolites.groupby("chebi_id")["pathway_id"].nunique().to_dict()

    by_pathway: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for row in metabolites.itertuples(index=False):
        if size.get(row.pathway_id, 10 ** 6) <= MAX_PATHWAY_GENES and appears_in.get(row.chebi_id, 10 ** 6) <= MAX_PATHWAYS_PER_METABOLITE:
            by_pathway[row.pathway_id].append((row.chebi_id, size[row.pathway_id]))

    out: dict[str, list[tuple[str, int]]] = defaultdict(list)
    for row in genes.itertuples(index=False):
        for pair in by_pathway.get(row.pathway_id, ()):
            out[getattr(row, gene_column)].append(pair)
    return {gene: sorted(set(pairs)) for gene, pairs in sorted(out.items())}


@lru_cache(maxsize=1)
def _chebi_of_item() -> dict[str, frozenset[str]]:
    """Which metabolite each catalogue item is, so that a rule about a leaving group can recognise one."""
    out: dict[str, set[str]] = defaultdict(set)
    for track in (library.DRUG, library.NUTRIENT):
        frame = pd.read_csv(paths.LIBRARY / ("drug_library.csv" if track == library.DRUG else "nutrient_library.csv"), dtype=str, keep_default_na=False)
        keys = library.key_of_entry(track)
        for row in frame.itertuples(index=False):
            for chebi in (row.chebi_id or "").replace(" ", "").split(";"):
                if chebi.startswith("CHEBI:") and row.therapeutic_id in keys:
                    out[keys[row.therapeutic_id]].add(chebi)
    return {key: frozenset(ids) for key, ids in sorted(out.items())}


@lru_cache(maxsize=1)
def _item_of_chebi() -> dict[str, list[tuple[str, str]]]:
    """Which catalogue items are a given metabolite, as (track, item key)."""
    out: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for track in (library.DRUG, library.NUTRIENT):
        for key in library.items(track):
            for chebi in _chebi_of_item().get(key, ()):
                out[chebi].append((track, key))
    return {chebi: sorted(set(pairs)) for chebi, pairs in sorted(out.items())}


def _metal(name: str) -> str:
    found = library.MINERAL_CATION_RX.search(library.plain_name(name))
    return found.group(1) if found else ""


def for_gene(gene: str) -> list[Candidate]:
    """Everything this method has to say about one gene."""
    out: list[Candidate] = []
    seen: set[tuple[str, str]] = set()
    keys = {library.DRUG: library.key_of_entry(library.DRUG), library.NUTRIENT: library.key_of_entry(library.NUTRIENT)}

    rows = _adjacency()
    for row in rows[rows["gene"] == gene].itertuples(index=False):
        for track in (library.NUTRIENT, library.DRUG):
            key = keys[track].get(row.therapeutic_id)
            if key is None or (track, key) in seen:
                continue
            item = library.items(track)[key]
            if row.adj_product and row.adj_cofactor_transport:
                grade, because, strength = "S1", f"{item.name} is both what a reaction of {gene} makes and something {gene} needs or carries", 3.8
            elif row.adj_product:
                grade, because, strength = "S1", f"{item.name} is what a reaction of {gene} makes", 3.0
            elif row.adj_cofactor_transport:
                grade, because, strength = "S2", f"{gene} needs {item.name} as a cofactor, or carries it", 3.4
            else:
                continue
            seen.add((track, key))
            out.append(Candidate(
                gene=gene, track=track, item=key, method=METHOD, grade=grade, because=because, strength=strength,
                supplies_a_product=True, chebi_ids=_chebi_of_item().get(key, frozenset()), metal_element=_metal(item.name),
            ))

    for part in _parts().get(gene, ()):
        track = library.NUTRIENT
        key = keys[track].get(part["entry"])
        if key is None or (track, key) in seen:
            continue
        name = library.items(track)[key].name
        if part["product"] or part["transported"]:
            what = "what a reaction of %s makes" % gene if part["product"] else "something %s carries" % gene
            grade, strength = "S1", 3.6
        elif part["cofactor_tier"]:
            what, grade, strength = f"a cofactor {gene} needs", "S2", 3.0
        elif part["helps_binding"]:
            what, grade, strength = f"something that would raise a substrate a weakened {gene} is struggling to bind", "S3", 2.4
        elif part["pathway_product"]:
            what, grade, strength = f"made by a pathway {gene} is in", "S4", 2.0
        else:
            continue
        seen.add((track, key))
        out.append(Candidate(
            gene=gene, track=track, item=key, method=METHOD, grade=grade,
            because=f"{name} is {what}", strength=strength, supplies_a_product=True,
            chebi_ids=_chebi_of_item().get(key, frozenset()),
            metal_element=_metal(name) if part["is_metal"] else "",
        ))

    for chebi, pathway_size in _pathway_metabolites().get(gene, ()):
        for track, key in _item_of_chebi().get(chebi, ()):
            if (track, key) in seen:
                continue
            seen.add((track, key))
            item = library.items(track)[key]
            out.append(Candidate(
                gene=gene, track=track, item=key, method=METHOD, grade="S4",
                because=f"{item.name} takes part in a pathway of {pathway_size} genes that {gene} is in",
                strength=3.4 / max(1.0, pathway_size) ** 0.5, supplies_a_product=True,
                chebi_ids=frozenset({chebi}), metal_element=_metal(item.name), via=chebi,
            ))
    return sorted(out, key=lambda c: (GRADES.index(c.grade), -c.strength, c.item))


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


def reachable_genes() -> frozenset[str]:
    """The genes this method can say anything about at all, which is what its coverage is measured against."""
    return frozenset(_adjacency()["gene"]) | frozenset(_parts()) | frozenset(_pathway_metabolites())


__all__ = ["METHOD", "GRADES", "MEANING", "for_gene", "for_all", "reachable_genes"]
# The metabolic model is read by the method that lowers a supply, not by this one; it is imported here so that one reader serves both.
_ = humangem
