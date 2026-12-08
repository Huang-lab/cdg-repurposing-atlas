#!/usr/bin/env python3
"""One record for one candidate, whatever proposed it.

Every method produces these and nothing else, so the rule register, the ranking, the benchmark and the public tables all read one shape.
In version 6 each engine wrote its own file in its own columns, and the table builder read four of them in four different ways; a method that wanted to say something new had nowhere to put it.

A candidate carries three things a reader needs and version 6 did not keep together: **what** is proposed, **why**, in a sentence that can be checked, and **how it was arrived at**, so the same lead
found by two methods can be recognised as one lead with two reasons behind it.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace


@dataclass(frozen=True)
class Candidate:
    """One thing a method proposes for one gene."""

    gene: str
    track: str                      # drug or nutrient
    item: str                       # the item key, which is how two spellings of one thing are one candidate
    method: str                     # which method proposed it
    grade: str                      # the method's own grade for this lead, which is what its track record is measured by
    because: str                    # why, in a sentence a reader can check
    strength: float = 0.0           # the method's own number, used only to order within a grade, never shown on its own
    via: str = ""                   # the gene, reaction or partner the reasoning went through
    lowers_a_supply: bool = False   # the lead works by lowering what flows into the blocked step
    supplies_a_product: bool = False  # the lead works by giving what the blocked step would have made
    chebi_ids: frozenset[str] = frozenset()   # the metabolite this lead is, where the lead is a metabolite
    metal_element: str = ""         # the element, where the lead is a metal
    also_by: tuple[str, ...] = ()   # the other methods and grades that proposed this same lead
    claim: str = ""                 # what the rule register reads where it must not read all of `because`: what the lead says the item is or does, without the context the sentence gives it

    @property
    def read_by_the_register(self) -> str:
        """The words the register reads for this reason: the claim where a method gives one, and the whole sentence where it does not, which is how version 7 read every method's."""
        return self.claim or self.because

    @property
    def bin(self) -> str:
        """The method and grade together, which is the unit a track record is measured for."""
        return f"{self.method}/{self.grade}"


@dataclass
class Nomination:
    """A candidate after the rule register has looked at it: what is shown, at what grade, with what beside it."""

    candidate: Candidate
    grade: str
    removed_because: list[str] = field(default_factory=list)
    lowered_because: list[str] = field(default_factory=list)
    marks: list[str] = field(default_factory=list)
    rules_fired: list[str] = field(default_factory=list)

    @property
    def shown(self) -> bool:
        return not self.removed_because


def merge(one: Candidate, other: Candidate, rank_of_grade) -> Candidate:
    """Two methods proposing the same thing for the same gene is one lead with two reasons.

    Which method the lead is attributed to cannot be settled by comparing the two methods' own numbers: they are on different scales and mean different things.
    It is settled by how direct each method's reasoning is, which is what that method's grades are ordered by, so a first grade from any method beats a fourth grade from any other.
    This is a statement about reasoning and not about evidence, and it only says which method is named beside the lead: both reasons are kept, `also_by` names the other, and the benchmark measures each method on
    everything it proposed, credited or not (`benchmark/measure.py`). The order a reader sees the leads of a gene in is a separate matter, fixed once from the development list (`order.py`).
    """
    if (one.gene, one.track, one.item) != (other.gene, other.track, other.item):
        raise ValueError("these are not the same lead")
    first, second = sorted((one, other), key=lambda c: (rank_of_grade(c), c.method))
    claim = f"{first.read_by_the_register}; and the method that looks for {second.method} says: {second.read_by_the_register}" if first.claim or second.claim else ""
    return replace(
        first,
        because=f"{first.because}; and the method that looks for {second.method} says: {second.because}",
        claim=claim,
        lowers_a_supply=one.lowers_a_supply or other.lowers_a_supply,
        supplies_a_product=one.supplies_a_product or other.supplies_a_product,
        chebi_ids=one.chebi_ids | other.chebi_ids,
        metal_element=one.metal_element or other.metal_element,
        also_by=tuple(sorted(set(first.also_by) | set(second.also_by) | {second.bin})),
    )
