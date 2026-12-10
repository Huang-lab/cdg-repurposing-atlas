#!/usr/bin/env python3
"""The trail behind a look-alike lead: the reaction of the metabolic model that the enzyme runs, how alike the two compounds are, and what the method makes of that.

A look-alike lead (`engines/lookalike.py`) says that a drug or a nutrient resembles a compound that the enzyme of the gene makes or acts on, in the human metabolic model, and that it may stand in for the compound
or bind where the compound binds. Three things are behind that sentence, and each is a step:

1. **The enzyme runs a reaction that makes the compound, or acts on it** (a record of Human-GEM, cited by the identifier the model gives the reaction). The compound is the one that the model names in the reaction and
   that PubChem has a number for, and the numbers are not said in the note: nobody reads them, and the step names the compound. A few reactions of the model (code starting `MCX_`) are not in the public Human-GEM:
   this project added them to it, and the note says so.
2. **The item is a look-alike of the compound** (a record of PubChem, cited by the compound number of the item's own structure). The likeness is the number of the sentence, worked out from the structure keys that
   PubChem records for the two compounds, and the step names the compound that the item is alike to.
3. **What the method makes of that** (its own step, which nobody recorded): that the item may stand in for what is missing, or may bind where the compound binds, which can steady the enzyme or block it.
   The sentence says in both cases that this has not been shown or that the direction is not judged, and so does the step.

**The trail is found again from the lead, and checked against its sentence.** A lead carries the name of the compound (`via`) and not its number, and the model gives the same name to compounds that PubChem tells apart,
so the compound is the one of the enzyme's compounds that the method's own reading of the model (`lookalike.ligands`) names so and whose likeness to the item, weighted as the method weighs it, is the lead's strength.
The reaction is the first, in the order of the model's identifiers, in which the enzyme has the compound in the role the sentence gives it, under the name the sentence gives the reaction: that is the reaction the method
recorded, because the method records the first. And the sentence itself is held to what was found: it must be, word for word, what the method writes from the item, how alike, the compound, the gene, the role and the name of the reaction,
and the grade must be the one that how close the likeness is and which role the enzyme has give, or no trail is made.

**Which structure is cited.** An item that groups several catalogue entries (the salts of a metal) is alike to the compound at its closest entry, and that entry is the one cited. Its PubChem number is the one in the table
of structure keys, which is what the likeness was worked out from, and not the number in the catalogue, which is empty for many entries and is not always the compound that the structure keys were fetched for.
Where two entries are as close, the lower number is cited, so that nothing depends on an order.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import pandas as pd

from ... import humangem, library, paths, structures
from ...candidates import Candidate
from ...engines import lookalike as engine
from .. import trail_sources as sources
from ..trail import CannotTrace, Link
from ..trail_map import COMPOUND, LEFT, LINK, REACTION_ARROW, RIGHT, THE_GENES_PROTEIN, Arrow, Box, Map, compounds_of, genes_on, plain
from .common import added_by_this_project, in_the_model, the_reaction


@dataclass(frozen=True)
class Found:
    """What the sentence of a look-alike lead is made of, found again in the data the method read."""

    compound: str           # the compound, in the model's words
    cid: str                # the PubChem compound number of the compound
    role: str               # what the enzyme does to it: `makes` or `acts on`
    reaction: str           # the name of the reaction, as the sentence gives it
    similarity: float       # how alike the item and the compound are, from 0 to 1
    structure: structures.Alike
    start: str              # the sentence of the lead up to its colon: the item, how alike, the compound, the enzyme, its role and the reaction


@lru_cache(maxsize=1)
def _pubchem_number_of_entry() -> dict[str, str]:
    """The PubChem compound number of every catalogue entry that has structure keys, by InChIKey, from the table the keys are in."""
    frame = pd.read_csv(paths.LIBRARY / "catalogue_structure_keys.csv.gz", dtype=str, keep_default_na=False, usecols=["inchikey", "cid"])
    return dict(zip(frame["inchikey"], frame["cid"]))


def _found(candidate: Candidate) -> Found:
    """The compound the lead is a look-alike of, and the likeness: the one of the enzyme's compounds that gives the lead its strength and is said in its sentence as found."""
    lead = (candidate.track, candidate.item)
    item = library.items(candidate.track)[candidate.item].name
    for cid, (name, role, reaction) in engine.ligands(candidate.gene).items():
        if name != candidate.via:
            continue
        for alike in structures.alike(cid):
            if library.one_track(alike.track, alike.item) != lead or round(alike.similarity * engine.specificity(cid), 6) != candidate.strength:
                continue
            start = (f"{item} is {'a close' if alike.similarity >= structures.CLOSE else 'a'} look-alike of {name} (alike by {alike.similarity:.2f} on a scale of 0 to 1, by PubChem's structure keys), "
                     f"which the enzyme of {candidate.gene} {role} in the reaction '{reaction}'")
            if candidate.because.startswith(f"{start}: "):
                return Found(compound=name, cid=cid, role=role, reaction=reaction, similarity=alike.similarity, structure=alike, start=start)
    raise CannotTrace(f"lookalike {candidate.grade}: {candidate.gene} / {candidate.item}: no compound of the enzyme gives {candidate.via!r} at the strength of the lead, as its sentence says it")


def _reaction_of(gene: str, found: Found) -> str:
    """The reaction the method recorded, by the identifier the model gives it: the first reaction of the enzyme, in the order of the identifiers, that has the compound in the
    role of the sentence under the name of the sentence. The role is read as the method reads it: the compound is made where it is a product of a reaction that runs one way and does not also take it in."""
    model = humangem.read()
    for rid in sorted(model.gene_reactions.get(gene, ())):
        reaction = model.reactions[rid]
        if (reaction.name or rid) != found.reaction:
            continue
        taken_in = {model.metabolite_pubchem[species] for species in reaction.substrates if species in model.metabolite_pubchem}
        for side, species_of_side in (("products", reaction.products), ("substrates", reaction.substrates)):
            for species in sorted(species_of_side):
                if model.metabolite_pubchem.get(species) != found.cid or (model.metabolite_name.get(species) or species) != found.compound:
                    continue
                if (side == "products" and found.cid not in taken_in and not reaction.reversible) == (found.role == "makes"):
                    return rid
    raise CannotTrace(f"{gene}: no reaction of the model named {found.reaction!r} has {found.compound!r} in the role of {found.role!r}")


def _closest_entry(found: Found) -> str:
    """The PubChem compound number of the entry of the item that is as alike to the compound as the sentence says: the item's own structure, and the lower number where two entries are as close."""
    keys = structures.catalogue_keys()
    compound = structures.metabolite_keys()[found.cid]
    numbers = _pubchem_number_of_entry()
    closest = sorted(
        (numbers[inchikey] for inchikey in library.inchikeys_of_items(found.structure.track)[found.structure.item]
         if inchikey in keys and round(structures.similarity(keys[inchikey], compound), 6) == found.structure.similarity),
        key=int,
    )
    if not closest:
        raise CannotTrace(f"no entry of {found.structure.item} is as alike to {found.compound!r} as {found.similarity}")
    return closest[0]


def trace(candidate: Candidate) -> list[Link]:
    """The steps from the gene to the look-alike: the reaction, the likeness, and the method's reading of what it means."""
    found = _found(candidate)
    rid = _reaction_of(candidate.gene, found)
    item = library.items(candidate.track)[candidate.item].name
    entry = _closest_entry(found)
    close = found.similarity >= structures.CLOSE
    grade = ("L1" if found.role == "makes" else "L2") if close else "L3"
    if candidate.grade != grade:
        raise CannotTrace(f"lookalike {candidate.grade}: {candidate.gene} / {candidate.item}: a look-alike {'that is close' if close else 'that is not close'} of a compound that the enzyme {found.role} is a lead of grade {grade}")
    if grade == "L1":
        reading = Link(start=item, says="may stand in for", end=f"what is missing, {found.compound}", note="the method's own reading, which has not been shown")
        said = "it may stand in for what is missing, which has not been shown"
    else:
        reading = Link(start=item, says="may bind where", end=f"{found.compound} binds, which can steady the enzyme or block it", note="the direction is not judged, so this may help or harm")
        said = f"it may bind where {found.compound} binds, which can steady the enzyme or block it, so the direction is not judged and this may help or harm"
    if candidate.because != f"{found.start}: {said}":
        raise CannotTrace(f"lookalike {candidate.grade}: {candidate.gene} / {candidate.item}: the sentence does not end as a lead of this grade does")
    return [
        Link(start=f"The enzyme of {candidate.gene}", says=found.role, end=f"{found.compound}, in {the_reaction(rid)}",
             source="human_gem", record=in_the_model(rid), url=sources.HUMAN_GEM, note=added_by_this_project(rid)),
        Link(start=item, says=f"is {'a close' if close else 'a'} look-alike of", end=found.compound,
             source="pubchem", record=entry, url=sources.pubchem(entry),
             note=f"alike by {found.similarity:.2f} on a scale of 0 to 1, by PubChem's structure keys"),
        reading,
    ]


def picture(candidate: Candidate, links: tuple[Link, ...]) -> Map:
    """The map of the reaction: the compound the item looks like, the gene's protein that makes it or acts on it, and the other compounds of the reaction on the far side of the protein. The item joins the compound, by a look-alike link.

    A compound that the enzyme makes has the item on the right of it, and the reaction runs from the left; a compound that it acts on has the item on the left, and the reaction runs from the compound.
    """
    found = _found(candidate)
    rid, gene = _reaction_of(candidate.gene, found), candidate.gene
    makes = found.role == "makes"
    record = in_the_model(rid)
    others = compounds_of(rid, "substrates" if makes else "products", {plain(found.compound)})
    compound = Box(COMPOUND, plain(found.compound), f"which the enzyme {found.role}")
    own = Box(THE_GENES_PROTEIN, gene, "this gene's enzyme")
    around = (Box(COMPOUND, others),) if others else ()
    pair = (Arrow(REACTION_ARROW, genes_on(rid, {gene}), RIGHT, record),)
    if makes:
        return Map(RIGHT, Arrow(LINK, "is a look-alike of"), (*around, own, compound), (*(pair if around else ()), Arrow(REACTION_ARROW, "", RIGHT, record)))
    return Map(LEFT, Arrow(LINK, "is a look-alike of"), (compound, own, *around), (Arrow(REACTION_ARROW, "", RIGHT, record), *(pair if around else ())))
