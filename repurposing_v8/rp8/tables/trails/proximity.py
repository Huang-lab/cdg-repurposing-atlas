#!/usr/bin/env python3
"""The trail of a lead of network proximity: the path from the gene to the protein the drug acts on, edge by edge, and the drug's recorded action on it.

The sentence of a lead (`engines/proximity.py`) names the protein and the number of steps and not the path, because the method keeps the shortest length and not the proteins along it, so the trail finds a path again.
**`N1` and `N2`** (two and three steps of signed edges of the curated pathway): the paths of that length between the gene and the protein are followed the way the engine follows them, from either side, never through
a hub or back to a protein already on the path; the one whose weakest edge is best curated is the one shown (the ties by the names), each edge is a record of the pathway, the method's own step says what the signs
multiply to and so which way a drug has to move the protein, and the sign is held to the direction of the disease and to the drug's recorded action. **`N3`** (the unsigned neighbourhood): the interactions seen in experiments, one
step or two, each at the score the method asks for; the path of the best closeness is shown, and its closeness is held to the one the engine gives the protein.
"""
from __future__ import annotations

import math

from ... import pharmacology as pharm, relations
from ...candidates import Candidate
from ...engines import proximity as engine
from ..trail import CannotTrace, Link
from . import common

THE_STEPS = {"N1": 2, "N2": 3}


def _signed_paths(gene: str, protein: str, steps: int) -> list[tuple[bool, tuple[str, ...], tuple[int, ...], tuple[int, ...]]]:
    """Every path of `steps` signed edges between the gene and the protein, followed as `engine._signed_reach` follows them: as (forward, the proteins along it, the sign of each edge, how well curated each edge is)."""
    if pharm.is_a_hub(gene):
        return []
    acts_on, acted_on_by = pharm.signed_edges()
    found = []
    for forward in (False, True):
        edges = acts_on if forward else acted_on_by
        frontier: list[tuple[tuple[str, ...], tuple[int, ...], tuple[int, ...]]] = [((gene,), (), ())]
        for length in range(1, steps + 1):
            following = []
            for path, signs, efforts in frontier:
                for neighbour, sign, effort in edges.get(path[-1], ()):
                    if neighbour in path or pharm.is_a_hub(neighbour):
                        continue
                    if length == steps and neighbour == protein:
                        found.append((forward, (*path, neighbour), (*signs, sign), (*efforts, effort)))
                    if length < steps:
                        following.append(((*path, neighbour), (*signs, sign), (*efforts, effort)))
            frontier = following
    return found


def _signed(candidate: Candidate) -> list[Link]:
    gene, protein = candidate.gene, candidate.via
    steps = THE_STEPS[candidate.grade]
    direction = pharm.directions().get(gene)
    if direction not in ("LoF", "GoF"):
        raise CannotTrace(f"{gene} has no direction that a signed path can be judged by")
    paths = _signed_paths(gene, protein, steps)
    if not paths:
        raise CannotTrace(f"no path of {steps} signed edges joins {gene} and {protein}")
    forward, path, signs, efforts = min(paths, key=lambda p: (-min(p[3]), p[1], p[0]))
    product = math.prod(signs)
    needs = (1 if direction == "LoF" else -1) * product
    record, _ = common.the_record_of(candidate, protein)
    if (record.raises if needs > 0 else record.lowers) is not True:
        raise CannotTrace(f"the signs of the path from {gene} to {protein} want a drug that {'raises' if needs > 0 else 'lowers'} it, and the drug of the lead does not")
    edges = []
    for number, sign in enumerate(signs):
        one, other = path[number], path[number + 1]
        edges.append(common.switches(one, other, sign) if forward else common.switches(other, one, sign))
    wanted = "raises or props up" if needs > 0 else "lowers or blocks"
    own = Link(
        start="The signs along the path", says="multiply to", end="plus" if product > 0 else "minus",
        note=f"so a drug that {wanted} {protein} moves it the way the disease needs, which is {'a loss' if direction == 'LoF' else 'a gain'} of the gene's function",
    )
    return [common.the_disease_needs(gene), *edges, own, common.drug_acts_on(candidate, protein)]


def _closest_in_experiments(gene: str, protein: str, skip: set[str]) -> tuple[float, tuple[str, ...]]:
    """The path of one step or two in the experimental network to the protein with the best closeness, as the engine scores it, and that closeness.

    `skip` is what the engine leaves out of every step: the gene itself, the partners of its complex and the genes of its family, which a path may not go through any more than it may end in them.
    """
    bound = pharm.bound()
    best: tuple[float, tuple[str, ...]] | None = None
    direct = dict(bound.get(gene, ())).get(protein)
    if direct is not None and direct >= engine.STRONG and protein not in skip:
        best = (direct / 1000, (gene, protein))
    for middle, first in bound.get(gene, ()):
        if first < engine.STRONG or middle in skip or middle == protein or pharm.is_a_hub_of_the_network(middle):
            continue
        second = dict(bound.get(middle, ())).get(protein)
        if second is not None and second >= engine.STRONG:
            closeness = 0.5 * math.sqrt(first * second) / 1000
            if best is None or closeness > best[0] or (closeness == best[0] and (gene, middle, protein) < best[1]):
                best = (closeness, (gene, middle, protein))
    if best is None:
        raise CannotTrace(f"no path in the experimental network joins {gene} and {protein} at the score the method asks for")
    return best


def _unsigned(candidate: Candidate) -> list[Link]:
    gene, protein = candidate.gene, candidate.via
    skip = {gene} | relations.complex_partners_of(gene) | relations.family_of(gene)
    closeness, path = _closest_in_experiments(gene, protein, skip)
    held = engine._near_in_experiments(gene, skip).get(protein)
    if held is None or not math.isclose(held, closeness, abs_tol=1e-9):
        raise CannotTrace(f"the closeness of {protein} to {gene} is {held} in the engine and {closeness} in the path found")
    edges = [common.binds(path[number], path[number + 1])[0] for number in range(len(path) - 1)]
    return [*edges, common.drug_acts_in_any_way(candidate, protein), common.direction_not_judged()]


def trace(candidate: Candidate) -> list[Link]:
    if candidate.grade in THE_STEPS:
        return _signed(candidate)
    if candidate.grade == "N3":
        return _unsigned(candidate)
    raise CannotTrace(f"network proximity has no grade {candidate.grade}")
