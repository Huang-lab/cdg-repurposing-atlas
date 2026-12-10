#!/usr/bin/env python3
"""The trail behind a lead of the method `upstream`: the walk through the metabolic model from the gene to an enzyme that a drug blocks, and the record of the drug blocking it.

The sentence of a lead (`engines/upstream.py`) is one run-on line: a drug is recorded as blocking an enzyme, the enzyme makes a compound, the compound is turned into other compounds, and the last of them is what the
gene's own enzyme uses up, so that blocking the enzyme should lower the supply of what the gene has to deal with. A trail takes it apart into what each part rests on, in the order a reader would check it,
from the gene to the drug.

**Two ways to a gene, and the steps tell them apart in words.** A lead of the first two grades goes by a *lever*: an enzyme up to three steps back from what the gene takes up. A lead of the third goes by a *rival*:
another enzyme that takes up the same compound as the gene, so that blocking it leaves more of the compound for the gene. The first assumes that the harm is a pile-up and the second that it is a shortage,
and the last step of each says so, as the sentence does.

**A lead by a lever** (grades `U1` and `U2`) has these steps:

1. The gene takes up a compound, in a reaction of the model (a record of Human-GEM, cited by the identifier the model gives the reaction).
2. Each compound of the walk is made from the one before it, in a reaction of the model (a record of Human-GEM each). One step back has none of these.
3. The lever makes the first compound of the walk, in a reaction of the model (a record of Human-GEM).
4. Lowering the lever should lower the supply of what the gene takes up (the method's own step: nobody recorded it, the method worked it out by walking the model). Its note says what the sentence says, that this helps
   only where the harm is that the compound piles up, and deepens a shortage where the gene builds something that needs it.
5. The drug is recorded as lowering or blocking the lever (a record of ChEMBL, as `common.drug_acts_on` cites it for every method that ends in a drug on a protein).

**A lead by a rival** (grade `U3`) has the gene taking up a compound (a record of Human-GEM), the rival taking up the same compound in a reaction of its own (a record of Human-GEM), the method's own step that
lowering the rival should leave more of the compound for the gene, and the drug blocking the rival (a record of ChEMBL).

**The walk is found again from the lead, and checked against its sentence.** A lead carries the lever (`via`) and not the way back, and the reaction of each step is not kept with it, so the walk is read again from the
model by the functions the method uses (`engine.levers`, `engine.shunts`, and the model by compound name that they read), and not by a search of its own. The lever, the compounds of its walk and the compounds the gene
takes up are the method's own; only the reaction of each step is found, and it is found as the walk found it. The walk reaches a compound from the one after it by the first reaction in the order of the model that makes the
compound out of the one before, leaving out the gene's own reactions and the reaction that has just been taken, so the same rule is applied again, from what the gene takes up back to the lever. The gene's own reaction is the
one of its reactions that takes the compound up and that the fewest genes can run, and at a tie the first by identifier, which is the one the method counts on (a reaction that fewer genes can run says more). And the
sentence is held to what was found: the walk, the lever and the rival named in it must stand in the sentence as found, and the grade must be the one the number of steps gives, or no trail is made.

**A reaction the model writes the other way round.** A reaction that the model lists as running both ways can make a compound from what it writes as its products. The step then says so in its note, because a reader who
opens the model finds the compound on the other side of the equation.

**What the notes say.** Only what a reader needs beside a step: that this project added a reaction to the model (code starting `MCX_`, which the public Human-GEM does not have), that the model writes a reaction the
other way round, and how many genes the model lists against the reaction of the lever and of the gene, which is what the method weighs (a reaction that fewer genes can run says more about its enzyme).

**What this module also holds.** The steps that rest on a reaction of the metabolic model are the same for the four methods that read it (`bypass`, `donor`, `supply` and this one), so the words that name a reaction and the one place
that cites it are here (`reaction_step`) and the other three builders import it, and a reaction is cited the same way wherever it is cited. The words that name a reaction, its code without the `R_` that the file format puts in front of it,
and what a note says of a reaction that this project added are shared by every builder that cites the model, and are in `common.py`.
"""
from __future__ import annotations

from functools import lru_cache

from ... import humangem
from ...candidates import Candidate
from ...engines import upstream as engine
from .. import trail_sources as sources
from ..trail import CannotTrace, Link
from ..trail_map import BLOCKS, COMPOUND, ENZYME, LEFT, REACTION_ARROW, RIGHT, THE_GENES_PROTEIN, Arrow, Box, Map, genes_on
from . import common
from .common import added_by_this_project, in_the_model, notes, plain, the_reaction

# The identifier of a reaction that this project added to the model, as the model writes it (the public Human-GEM has none of them), and what a reader is told about one.
THE_OTHER_WAY_ROUND = "the model writes this reaction the other way round, and it can run both ways"
CAN_BE_PILING_UP = "this helps where the harm is that it piles up behind the broken step, and would deepen a shortage where the gene builds something that needs it"
CAN_BE_A_SHORTAGE = "this helps only where the gene still has some activity and the harm is a shortage of what it makes, and would deepen a pile-up"


def reaction_step(start: str, says: str, end: str, rid: str, *beside: str) -> Link:
    """A step that rests on a reaction of the model: a record of Human-GEM, which has no page for one reaction, so that the address is the page of the model, and the identifier is that of the reaction."""
    return Link(start=start, says=says, end=end, source="human_gem", record=in_the_model(rid), url=sources.HUMAN_GEM, note=notes(added_by_this_project(rid), *beside))


def genes_listed(rid: str) -> str:
    """How many genes the model lists against a reaction, where it lists more than one: the more there are, the less the reaction says about any of them."""
    n = len(humangem.read().reactions[rid].genes)
    return f"the model lists {n} genes against it" if n > 1 else ""


@lru_cache(maxsize=None)
def _levers(gene: str) -> dict[str, engine.Lever]:
    return engine.levers(gene)


@lru_cache(maxsize=None)
def _shunts(gene: str) -> dict[str, engine.Shunt]:
    return engine.shunts(gene)


def _takes_up(gene: str, compound: str) -> str:
    """The reaction of the gene that takes a compound up: the one that the fewest genes can run, and at a tie the first by identifier."""
    graph = engine._graph()
    found = [rid for rid in graph.of_gene.get(gene, ()) if compound in graph.steps[rid].substrates]
    if not found:
        raise CannotTrace(f"no reaction of {gene} takes up {compound}")
    return min(found, key=lambda rid: (len(graph.steps[rid].genes), rid))


def _reactions_along(gene: str, lever: engine.Lever) -> list[str]:
    """The reaction that turns each compound of the walk into the next one, from the compound the lever makes to the one the gene takes up: found as the walk found it, from the compound the gene takes up back.

    The walk reaches a compound from the one after it by the first reaction that makes that one out of it, and does not use the gene's own reactions or the reaction that it has just come by.
    """
    graph = engine._graph()
    own = set(graph.of_gene.get(gene, ()))
    chain = lever.chain
    came_by: dict[str, str | None] = {chain[-1]: None}
    for position in range(len(chain) - 2, -1, -1):
        earlier, later = chain[position], chain[position + 1]
        for rid, takes_in in graph.producers.get(later, ()):
            if rid not in own and rid != came_by[later] and earlier in takes_in:
                came_by[earlier] = rid
                break
        else:
            raise CannotTrace(f"{gene}: no reaction of the model turns {earlier} into {later}")
    return [came_by[compound] for compound in chain[:-1]]


def _written_the_other_way_round(rid: str, compound: str, as_a: str) -> str:
    """What a reader is told where the model writes the compound on the other side of the reaction than the step says (`as_a` is `products` or `substrates`)."""
    return "" if compound in getattr(engine._graph().steps[rid], as_a) else THE_OTHER_WAY_ROUND


def _by_a_lever(candidate: Candidate) -> list[Link]:
    gene, lever = candidate.gene, _levers(candidate.gene).get(candidate.via)
    if lever is None:
        raise CannotTrace(f"{candidate.via} is not an enzyme upstream of {gene}")
    if candidate.grade != ("U1" if lever.steps == 1 else "U2"):
        raise CannotTrace(f"{candidate.via} is {lever.steps} steps back from {gene}, and the grade of the lead is {candidate.grade}")
    chain = lever.chain
    last = chain[-1]
    said = f"{engine._the_way_back(gene, lever)}, so lowering {lever.gene} should lower the supply of {last} that {gene} has to deal with"
    if said not in candidate.because:
        raise CannotTrace(f"the sentence of the lead is not the walk from {lever.gene} to {gene}: {candidate.because!r} does not say {said!r}")
    taking = _takes_up(gene, last)
    links = [reaction_step(gene, "uses up", f"{plain(last)}, in {the_reaction(taking)}", taking, genes_listed(taking))]
    for position, rid in reversed(list(enumerate(_reactions_along(gene, lever)))):
        made = chain[position + 1]
        links.append(reaction_step(plain(made), "is made from", f"{plain(chain[position])}, in {the_reaction(rid)}", rid, _written_the_other_way_round(rid, made, "products")))
    links.append(reaction_step(lever.gene, "makes", f"{plain(chain[0])}, in {the_reaction(lever.reaction)}", lever.reaction, _written_the_other_way_round(lever.reaction, chain[0], "products"), genes_listed(lever.reaction)))
    links.append(Link(start=f"Lowering {lever.gene}", says="should lower the supply of", end=f"{plain(last)} that {gene} has to deal with", note=CAN_BE_PILING_UP))
    links.append(common.drug_acts_on(candidate, lever.gene))
    return links


def _by_a_rival(candidate: Candidate) -> list[Link]:
    gene, rival = candidate.gene, _shunts(candidate.gene).get(candidate.via)
    if rival is None:
        raise CannotTrace(f"{candidate.via} is not an enzyme that competes with {gene}")
    said = f"{rival.gene} also uses up {rival.compound}, which {gene} uses, so lowering {rival.gene} should leave more of it for {gene}"
    if said not in candidate.because:
        raise CannotTrace(f"the sentence of the lead is not the competition of {rival.gene} with {gene}: {candidate.because!r} does not say {said!r}")
    taking = _takes_up(gene, rival.compound)
    return [
        reaction_step(gene, "uses up", f"{plain(rival.compound)}, in {the_reaction(taking)}", taking, genes_listed(taking)),
        reaction_step(rival.gene, "also uses up", f"{plain(rival.compound)}, in {the_reaction(rival.reaction)}", rival.reaction,
                      _written_the_other_way_round(rival.reaction, rival.compound, "substrates"), genes_listed(rival.reaction)),
        Link(start=f"Lowering {rival.gene}", says="should leave more of", end=f"{plain(rival.compound)} for {gene}", note=CAN_BE_A_SHORTAGE),
        common.drug_acts_on(candidate, rival.gene),
    ]


def trace(candidate: Candidate) -> list[Link]:
    """The steps from the gene to the drug: what the gene takes up, the walk back to the enzyme the drug blocks (or the rival that takes up the same compound), and the record of the drug blocking that enzyme."""
    return _by_a_rival(candidate) if candidate.grade == "U3" else _by_a_lever(candidate)


THE_ENZYME_THE_DRUG_BLOCKS = "the enzyme the drug blocks"


def _arrow(rid: str, own: str) -> Arrow:
    """A reaction of the walk, with the genes that can run it other than the enzyme the box beside it already names."""
    return Arrow(REACTION_ARROW, genes_on(rid, {own}), RIGHT, in_the_model(rid))


def picture(candidate: Candidate, links: tuple[Link, ...]) -> Map:
    """The map of the walk: the drug on the left, blocking the enzyme, and from it the compounds of the walk to the enzyme of the gene (a lever), or the enzyme that competes for the compound, and the gene's on the other side of it (a rival)."""
    gene = candidate.gene
    if candidate.grade == "U3":
        rival = _shunts(gene).get(candidate.via)
        taking = _takes_up(gene, rival.compound)
        return Map(
            LEFT, Arrow(BLOCKS, "blocks"),
            (Box(ENZYME, rival.gene, THE_ENZYME_THE_DRUG_BLOCKS), Box(COMPOUND, plain(rival.compound)), Box(THE_GENES_PROTEIN, gene, "this gene's enzyme")),
            (Arrow(REACTION_ARROW, genes_on(rival.reaction, {rival.gene}), "left", in_the_model(rival.reaction)), _arrow(taking, gene)),
        )
    lever = _levers(gene).get(candidate.via)
    taking = _takes_up(gene, lever.chain[-1])
    along = _reactions_along(gene, lever)
    return Map(
        LEFT, Arrow(BLOCKS, "blocks"),
        (Box(ENZYME, lever.gene, THE_ENZYME_THE_DRUG_BLOCKS), *(Box(COMPOUND, plain(compound)) for compound in lever.chain), Box(THE_GENES_PROTEIN, gene, "this gene's enzyme")),
        (_arrow(lever.reaction, lever.gene), *(_arrow(rid, "") for rid in along), _arrow(taking, gene)),
    )
