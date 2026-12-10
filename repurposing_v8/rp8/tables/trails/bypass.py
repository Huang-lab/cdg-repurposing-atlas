#!/usr/bin/env python3
"""The trail behind a lead of the method `bypass`: the reactions that the gene runs in the metabolic model, and the screen that found a nutrient whose route goes round them.

The sentence of a lead (`engines/bypass.py`) says that, with the gene switched off in the metabolic model, the nutrient feeds a route that still reaches the whole of what the blocked step would have made, or part of it.
Whether such a route exists was worked out once, by a screen of the model that switched the gene off and let the nutrient in, and the method reads the answer. What the screen kept is a score for each gene and nutrient and
nothing else: the route is not in any table, and neither is the reaction that was blocked. So a trail cannot cite the route, and it does not pretend to. It has these steps:

1. **The gene runs reactions of the model** (records of Human-GEM, cited by the identifiers the model gives them): the reactions that the model cannot run without the gene, which are the blocked steps when the gene is
   switched off, the ones that the fewest genes can run first, and at most three. A reaction can be run without the gene when the model lists another way to run it (an isoenzyme, or another complex); only a reaction
   with no such way is stopped. Where the gene has no such reaction, the reactions the model lists against it are cited instead, and the step says so. The note says how many there are, because the screen does not say
   which of them the route goes round.
2. **The nutrient is a compound** (a record of ChEBI, cited by the ChEBI number of the catalogue entry).
3. **The screen's answer** (the method's own step: nobody recorded it, the screen worked it out on the model). It is the sentence of the lead, and its note says what the score is: the average share of what the blocked reactions
   make that the route restores, on a scale where 1 is all of it, and that the route itself was not kept. The first grade is a score of 0.99 or more.

**The reactions are read as the model reads them.** A reaction's rule over genes is read by `humangem` as a list of the ways to run it, each way a set of genes that are all needed; a reaction is stopped without the gene when
every way includes it, and a rule that is too large to be read as a list of ways is not used. The reactions are listed in the order of how few genes can run them and then by identifier, so that nothing depends on the order
of a table.

**Held to the sentence.** The lead is found again in the table of the screen (the first score for the nutrient, as the method reads it) and its grade and score must be the lead's, and its sentence must be the one the method
writes for that grade, or no trail is made.
"""
from __future__ import annotations

from functools import lru_cache

from ... import humangem, library
from ...candidates import Candidate
from ...engines import bypass as engine
from ..trail import CannotTrace, Link
from ..trail_map import COMPOUND, LINK, REACTION_ARROW, RIGHT, STOPPED, THE_GENES_PROTEIN, Arrow, Box, Map, compounds_of, genes_on
from .supply import in_chebi
from .common import in_the_model, the_reaction
from .upstream import genes_listed, reaction_step

# The most reactions of the gene that a trail cites.
MOST_REACTIONS = 3
WHAT_THE_ROUTE_REACHES = {
    "B1": "the whole of what the blocked step would have made",
    "B2": "part of what the blocked step would have made",
}


@lru_cache(maxsize=None)
def _reactions_of(gene: str) -> tuple[tuple[str, ...], bool]:
    """The reactions of the gene that the model cannot run without it, or all it lists against the gene where there is none, the ones that the fewest genes can run first, and which of the two these are."""
    model = humangem.read()
    listed = sorted(model.gene_reactions.get(gene, ()), key=lambda rid: (len(model.reactions[rid].genes), rid))
    stopped = tuple(rid for rid in listed if not model.reactions[rid].too_many_ways and model.reactions[rid].ways and all(gene in way for way in model.reactions[rid].ways))
    return (stopped, True) if stopped else (tuple(listed), False)


def _the_screen(candidate: Candidate) -> float:
    """The score of the nutrient for the gene, as the method reads the table of the screen, and the sentence it writes for it."""
    keys = library.key_of_entry(library.NUTRIENT)
    for entry, grade, score in engine._routes().get(candidate.gene, ()):
        if keys.get(entry) == candidate.item:
            break
    else:
        raise CannotTrace(f"the screen has no score of {candidate.item} for {candidate.gene}")
    name = library.items(candidate.track)[candidate.item].name
    said = f"with {candidate.gene} switched off in the metabolic model, {name} feeds a route that still reaches {WHAT_THE_ROUTE_REACHES[grade]}"
    if (candidate.grade, candidate.strength, candidate.because) != (grade, score, said):
        raise CannotTrace(f"bypass {candidate.grade}: {candidate.gene} / {candidate.item}: the lead is not the one the screen gives: {candidate.because!r} against {said!r}")
    return score


def trace(candidate: Candidate) -> list[Link]:
    """The steps from the gene to the nutrient: the reactions of the model that the gene runs, the nutrient as a compound, and the screen's answer."""
    gene = candidate.gene
    score = _the_screen(candidate)
    name = library.items(candidate.track)[candidate.item].name
    reactions, stopped = _reactions_of(gene)
    if not reactions:
        raise CannotTrace(f"the model lists no reaction against {gene}")
    how_many = f"one of the {len(reactions)} reactions" if len(reactions) > 1 else "the only reaction"
    links = [
        reaction_step(
            gene, "is needed, in the model, to run" if stopped else "is one of the genes that the model lists against", the_reaction(rid), rid,
            f"{how_many} that the model cannot run without the gene" if stopped else f"{how_many} that the model lists for the gene", genes_listed(rid),
        )
        for rid in reactions[:MOST_REACTIONS]
    ]
    links += in_chebi(candidate.item, name)
    links.append(Link(
        start=f"With {gene} switched off in the metabolic model, {name}", says="feeds a route that still reaches", end=WHAT_THE_ROUTE_REACHES[candidate.grade],
        note=f"score {score:.2f} of 1, the average share of what the blocked reactions make that the route restores; a screen of the model worked it out once and kept no route",
    ))
    return links


def picture(candidate: Candidate, links: tuple[Link, ...]) -> Map:
    """The map of the first reaction the trail cites: what it takes, the gene's protein, and what it makes, with the nutrient joining what it makes from the right, by a route that the screen found and kept no record of.

    Where the model cannot run the reaction without the gene, the arrow out of the gene is stopped; where it only lists the gene against it, the arrow is drawn as any other. The gene may have more such reactions, and the note says how many.
    """
    gene = candidate.gene
    reactions, stopped = _reactions_of(gene)
    rid = reactions[0]
    takes, makes = compounds_of(rid, "substrates"), compounds_of(rid, "products")
    many = f"1 of {len(reactions)} reactions that stop without it" if stopped and len(reactions) > 1 else ("this reaction stops without it" if stopped else "listed against this reaction")
    boxes, arrows = [], []
    if takes:
        boxes.append(Box(COMPOUND, takes))
        arrows.append(Arrow(REACTION_ARROW, genes_on(rid, {gene}), RIGHT, in_the_model(rid)))
    boxes.append(Box(THE_GENES_PROTEIN, gene, many))
    if makes:
        arrows.append(Arrow(STOPPED if stopped else REACTION_ARROW, "", RIGHT, in_the_model(rid)))
        boxes.append(Box(COMPOUND, makes, "what the reaction makes"))
    return Map(RIGHT, Arrow(LINK, "feeds a route to"), tuple(boxes), tuple(arrows))
