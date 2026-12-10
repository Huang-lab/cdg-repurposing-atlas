#!/usr/bin/env python3
"""The trail behind a lead of the method `donor`: the sugar donor that the gene carries or uses, and the nutrient that raises it.

The sentence of a lead (`engines/donor.py`) says that the gene carries a sugar donor (a transporter that brings it into the compartment where it is used) or uses it (a transferase that puts the sugar on a growing glycan),
and that the nutrient raises it. The donors were written down by hand for the CDG genes, in a table of an earlier version of this work, and that table is all the method reads: it names the gene, the kind of gene it is,
the donor and the nutrient. Nobody recorded those links in a database, so a trail cannot cite one for them, and it says so. What a trail can cite is where the model and ChEBI agree with the table. The steps are:

1. **The table lists the gene** as carrying or using the donor (the method's own step: the table was written by hand for this work, and the note says so).
2. **The reaction of the model** in which the gene carries or uses the donor (a record of Human-GEM, cited by the identifier the model gives the reaction), where the model has one. A carrier is cited by a reaction that has
   the donor on both sides (a transport reaction), and a transferase by a reaction that takes the donor up; a reaction that the model lists as running both ways, and writes with the donor on the other side, is cited for a
   transferase too, and the step says it is written the other way round. Where the model has no such reaction for the gene (the model lists no reaction of this gene with this donor, or the reaction it lists makes the donor
   rather than uses it), no reaction is cited, and the table's step stands alone: the trail does not cite what the model does not say.
3. **The donor is a compound** (a record of ChEBI, cited by the number the model gives the compound).
4. **The table lists the nutrient** as raising the donor (the method's own step again, and the note says what the sentence says the method cannot do: it cannot help where no activity is left, and it depends on
   the nutrient being absorbed, on the enzymes that turn it into the donor still working, and on the donor reaching the right compartment).
5. **The nutrient is a compound** (a record of ChEBI, as for every method that ends in a nutrient).

**The donor is named as the table names it, and the model names it as it does.** The table writes `UDP-alpha-D-galactose` where the model writes `UDP-galactose`, and `GDP-beta-L-fucose` where it writes `GDP-L-fucose`, so
the donor is found in the model by its name with the signs that tell the stereoisomer apart (alpha, beta, D and L) and the punctuation taken out. The step says what the model calls it, so that a reader who opens the model finds it.
Where the model gives the compound in more than one compartment, the number of the species of the cited reaction is cited, and otherwise that of the cytosolic species.

**Held to the sentence.** The pair is found again in the table the method reads (the first for the nutrient, as the method reads it), the kind of gene is read as the method reads it, and the sentence, the grade and the donor
must be what the method writes for that pair, or no trail is made.
"""
from __future__ import annotations

import re
from collections import defaultdict
from functools import lru_cache

from ... import humangem, library
from ...candidates import Candidate
from ...engines import donor as engine
from ..trail import CannotTrace, Link
from ..trail_map import COMPOUND, LEFT, LINK, REACTION_ARROW, RIGHT, THE_GENES_PROTEIN, Arrow, Box, Map, genes_on, plain
from .supply import chebi_entry, in_chebi
from .common import in_the_model, the_reaction
from .upstream import THE_OTHER_WAY_ROUND, genes_listed, reaction_step

THE_TABLE_WAS_WRITTEN_BY_HAND = "the table was written by hand for the genes of this work, and is not a database"
WHAT_THE_NUTRIENT_CANNOT_DO = "it cannot help when no activity is left, and it depends on absorption, on the enzymes that make the donor, and on the donor reaching the right compartment"
# What tells a stereoisomer apart in the name of a donor, which the model leaves out or writes differently.
STEREOISOMER = re.compile(r"\b(?:alpha|beta)-|(?<![A-Za-z])[DL]-")


def _core(name: str) -> str:
    """The name of a donor with what tells the stereoisomer apart and the punctuation taken out, so that the names of the table and of the model are compared as one."""
    return re.sub(r"[^a-z0-9]", "", STEREOISOMER.sub("", name).lower())


@lru_cache(maxsize=1)
def _species_by_donor() -> dict[str, tuple[str, ...]]:
    """The species of the model by the core of the name of the compound, in the order of the identifiers."""
    found: dict[str, list[str]] = defaultdict(list)
    for species, name in sorted(humangem.read().metabolite_name.items()):
        found[_core(name)].append(species)
    return {core: tuple(species) for core, species in found.items()}


def _reaction_of_the_gene(gene: str, donor: str, carrier: bool) -> tuple[str, str, bool] | None:
    """The reaction of the model in which the gene carries or uses the donor, the species of the donor in it, and whether the model writes the reaction the other way round.

    The reaction is the one that the fewest genes can run, and then the first by identifier. A carrier is cited by a reaction with the donor on both sides, a transferase by a reaction that takes it up, and, where there is
    none, by a reaction that the model lists as running both ways and writes with the donor among its products.
    """
    model = humangem.read()
    species = frozenset(_species_by_donor().get(_core(donor), ()))
    ordered = sorted(model.gene_reactions.get(gene, ()), key=lambda rid: (len(model.reactions[rid].genes), rid))
    for rid in ordered:
        taking, making = species & model.reactions[rid].substrates, species & model.reactions[rid].products
        if taking and (making or not carrier):
            return rid, min(taking), False
    if not carrier:
        for rid in ordered:
            if model.reactions[rid].reversible and species & model.reactions[rid].products:
                return rid, min(species & model.reactions[rid].products), True
    return None


def _chebi_of_the_donor(donor: str, near: str | None) -> str:
    """The ChEBI number the model gives the donor: that of the species of the cited reaction, and otherwise that of the cytosolic species, or the first by identifier. Nothing where the model gives none."""
    model = humangem.read()
    species = sorted(_species_by_donor().get(_core(donor), ()), key=lambda one: (not one.endswith("c"), one))
    return next((model.metabolite_chebi[one] for one in ([near] if near else []) + species if one in model.metabolite_chebi), "")


def trace(candidate: Candidate) -> list[Link]:
    """The steps from the gene to the nutrient: the table's step for the gene, the model's reaction, the donor and the nutrient as compounds, and the table's step for the nutrient."""
    gene, keys = candidate.gene, library.key_of_entry(library.NUTRIENT)
    pair = next((found for found in engine._pairs().get(gene, ()) if keys.get(found["entry"]) == candidate.item), None)
    if pair is None:
        raise CannotTrace(f"the table of donors has no pair of {gene} and {candidate.item}")
    donor, carrier = pair["donor"], "transporter" in pair["kind"] or "carrier" in pair["kind"]
    name = library.items(candidate.track)[candidate.item].name
    said = f"{gene} {'carries' if carrier else 'uses'} the sugar donor {donor}, and {name} raises it; {engine.CANNOT}"
    if (candidate.because, candidate.via, candidate.grade) != (said, donor, "D1" if carrier else "D2"):
        raise CannotTrace(f"donor {candidate.grade}: {gene} / {candidate.item}: the lead is not the one the table gives: {candidate.because!r} against {said!r}")

    links = [Link(start=gene, says="is listed, in a table of sugar donors, as carrying" if carrier else "is listed, in a table of sugar donors, as using", end=f"the sugar donor {donor}", note=THE_TABLE_WAS_WRITTEN_BY_HAND)]
    found = _reaction_of_the_gene(gene, donor, carrier)
    near = None
    if found is not None:
        rid, near, backwards = found
        called = humangem.read().metabolite_name[near]
        links.append(reaction_step(
            gene, "carries" if carrier else "uses", f"{donor} (which the model calls {called}), in {the_reaction(rid)}", rid, THE_OTHER_WAY_ROUND if backwards else "", genes_listed(rid),
        ))
    if chebi := _chebi_of_the_donor(donor, near):
        links.append(chebi_entry(donor, chebi))
    links.append(Link(start=name, says="is listed, in the same table, as a precursor that raises", end=f"the sugar donor {donor}", note=WHAT_THE_NUTRIENT_CANNOT_DO))
    return links + in_chebi(candidate.item, name)


def picture(candidate: Candidate, links: tuple[Link, ...]) -> Map | None:
    """The map of the donor: the nutrient on the left raising the sugar donor, and the donor going into the gene's protein, which carries it or uses it. None where the model has no reaction of the gene with the donor, as the trail cites none."""
    gene, donor, carrier = candidate.gene, candidate.via, candidate.grade == "D1"
    found = _reaction_of_the_gene(gene, donor, carrier)
    if found is None:
        return None
    rid, near, _ = found
    return Map(
        LEFT, Arrow(LINK, "raises"),
        (Box(COMPOUND, plain(humangem.read().metabolite_name[near]), "the sugar donor"), Box(THE_GENES_PROTEIN, gene, "carries it" if carrier else "uses it")),
        (Arrow(REACTION_ARROW, genes_on(rid, {gene}), RIGHT, in_the_model(rid)),),
    )
