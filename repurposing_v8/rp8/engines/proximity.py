#!/usr/bin/env python3
"""A drug whose protein is near the broken one in the network of what is known about proteins, with the direction judged where the network says it.

Network proximity was the first method of this work: score a drug by how close its targets are to the disease gene in a network of protein interactions. It was abandoned because the network has no direction,
so a drug that blocks a protein one step from a protein that has lost its function scored as well as a drug that props it up, and because thousands of drugs tied. It is restored here as an exploratory method
in two parts, so that its base rate can be read for each of them.

**Signed paths, the direction judged (grades `N1` and `N2`).** The curated pathway records, for some pairs of proteins, whether one switches the other on or off. Along a path of such pairs the signs multiply,
and the sign of the whole path says whether moving the first protein moves the last one up or down. A drug is a lead when it moves its protein the way the disease needs: for a path that ends at the gene, the way
that moves the gene's protein up for a loss of function and down for a gain; for a path that starts at the gene, the way that a corrected gene would have moved the drug's protein. The two come to one rule: the
drug should raise its protein when the disease's need times the sign of the path is plus, and lower it when it is minus. A protein reached by paths of both signs at its shortest length is skipped, because
the network does not say which way it moves. Paths of one step are what `target` and `suppressor` already use, so they are not taken again, and a protein one step from the gene is left out when it is reached
by a longer path as well. Only paths of two steps (`N1`) and three steps (`N2`) are used, from a gene that is not itself a hub and through proteins that are not hubs (more than thirty curated partners, in either direction).

**Unsigned neighbourhood, the direction not judged (grade `N3`).** A drug whose protein binds the gene's protein in experiments, or binds a protein that does, with the strongest interaction scores, whatever the
drug does to it. This is the old method as it was, kept so that its base rate can be read. It cannot tell a drug that helps from one that harms, and its leads say so.

**No score against random networks.** The old method turned closeness into a z-score against random sets of proteins of the same degree. A z-score ranks drugs and says nothing about whether a lead is a treatment,
and the question here is the share of leads that are, so nothing is simulated. The strongest thirty leads of each grade for a gene are kept, by the weakest curated edge on the path and the drug's specificity.

| Grade | The drug |
| --- | --- |
| `N1` | acts, the way the disease needs, on a protein two steps from the gene along signed edges of the curated pathway |
| `N2` | the same, three steps away |
| `N3` | acts on a protein that binds the gene's protein, or a protein that binds it, in experiments; the direction is not judged |
"""
from __future__ import annotations

import math
from functools import lru_cache

from .. import library, pharmacology as pharm, relations, resources
from ..candidates import Candidate

METHOD = "proximity"
# This method says something about genes of every disease, not only about the 198, so it can be put to the benchmark.
CAN_BE_TESTED = True
INPUT_RESOURCES = (resources.CHEMBL, resources.OMNIPATH, resources.STRING, resources.COMPLEX_PORTAL, resources.HGNC, resources.UNIPROT)
LEARNED_ON = "nothing: no parameter was fitted; the direction of each gene was read from UniProt and the action of each drug from ChEMBL"

GRADES = ("N1", "N2", "N3")
MEANING = {
    "N1": "acts, the way the disease needs, on a protein two steps from the gene along signed edges of the curated pathway",
    "N2": "the same, three steps away",
    "N3": "acts on a protein that binds the gene's protein, or a protein that binds it, in experiments; the direction is not judged",
}
CANNOT = ("this cannot tell a drug that helps from one that harms where the direction is not judged, the paths are through a curated pathway that records what is known and not what happens in the affected tissue, "
          "and a drug that acts on a protein in a cell type or at a dose that is not the one the disease needs does nothing")

# The experimental score of the interaction network, out of 1000, that each step of the unsigned grade needs. Stricter than the suppressor's, because nothing else judges these leads.
STRONG = 700
# The most leads kept for one gene in one grade, and how many steps of signed edges are followed.
MOST_PER_GRADE = 30
LONGEST_PATH = 3


def _signed_reach(gene: str, forward: bool) -> dict[str, tuple[int, set[int], int]]:
    """The proteins reached from a gene along signed edges in two or three steps, as (shortest length, the signs of the paths of that length, the weakest edge on any of them).

    `forward` follows what the gene acts on and `False` follows what acts on the gene. A step never returns to a protein already on the path and never goes through or ends at a hub,
    and a protein one step from the gene is not reached at all, because the methods that use one step have it. A gene that is itself a hub reaches nothing: everything is two steps from it,
    so no path says anything about one protein in particular.
    """
    if pharm.is_a_hub(gene):
        return {}
    acts_on, acted_on_by = pharm.signed_edges()
    edges = acts_on if forward else acted_on_by
    reach: dict[str, tuple[int, set[int], int]] = {}
    one_step = {n for n, _s, _e in acts_on.get(gene, ())} | {n for n, _s, _e in acted_on_by.get(gene, ())}
    frontier = [((gene,), 1, 5)]
    for length in range(1, LONGEST_PATH + 1):
        following = []
        for path, sign, weakest in frontier:
            for neighbour, edge_sign, effort in edges.get(path[-1], ()):
                if neighbour in path or pharm.is_a_hub(neighbour):
                    continue
                signed, weak = sign * edge_sign, min(weakest, effort)
                if length >= 2 and neighbour not in one_step:
                    held = reach.get(neighbour)
                    if held is None:
                        reach[neighbour] = (length, {signed}, weak)
                    elif length == held[0]:
                        reach[neighbour] = (length, held[1] | {signed}, min(held[2], weak))
                if length < LONGEST_PATH:
                    following.append(((*path, neighbour), signed, weak))
        frontier = following
    return reach


def _what_a_drug_must_do(gene: str, direction: str) -> dict[str, tuple[int, int, int]]:
    """For a gene whose direction is `LoF` or `GoF`: each protein reached by a signed path whose sign is unambiguous, as (steps, +1 if a drug must raise it or -1 if it must lower it, the weakest edge).

    The drug should raise its protein when the disease's need (plus for a loss, minus for a gain) times the sign of the path is plus, and lower it when it is minus, for a path that ends at the gene
    and for one that starts at it alike. Only the shortest paths count, whichever side they come from: a protein reached in two steps from one side is settled by that, and a longer path of the other
    sign from the other side is not asked about. A protein whose shortest paths, from either side, say both ways is left out, because the network does not say which way it moves.
    """
    needed = 1 if direction == "LoF" else -1
    shortest: dict[str, tuple[int, set[int], int]] = {}
    for forward in (False, True):
        for protein, (length, signs, weak) in _signed_reach(gene, forward).items():
            wanted = {needed * sign for sign in signs}
            held = shortest.get(protein)
            if held is None or length < held[0]:
                shortest[protein] = (length, wanted, weak)
            elif length == held[0]:
                shortest[protein] = (length, held[1] | wanted, min(held[2], weak))
    return {protein: (length, next(iter(wanted)), weak) for protein, (length, wanted, weak) in sorted(shortest.items()) if len(wanted) == 1}


def _kept(found: dict[str, Candidate]) -> list[Candidate]:
    """The strongest `MOST_PER_GRADE` of each grade, the ties settled by the item so that nothing depends on the order of a dictionary."""
    out = []
    for grade in GRADES:
        of_grade = sorted((c for c in found.values() if c.grade == grade), key=lambda c: (-c.strength, c.item))
        out += of_grade[:MOST_PER_GRADE]
    return out


def _near_in_experiments(gene: str, skip: set[str]) -> dict[str, float]:
    """The proteins one step or two from a gene's protein in experiments, each step at `STRONG` or more, with how close: the score of one step, half the geometric mean of the scores of two."""
    bound = pharm.bound()
    near: dict[str, float] = {}
    for first_protein, first in bound.get(gene, ()):
        if first < STRONG or first_protein in skip:
            continue
        near[first_protein] = max(near.get(first_protein, 0.0), first / 1000)
        if pharm.is_a_hub_of_the_network(first_protein):
            continue
        for second_protein, second in bound.get(first_protein, ()):
            if second < STRONG or second_protein in skip or second_protein == first_protein:
                continue
            near[second_protein] = max(near.get(second_protein, 0.0), 0.5 * math.sqrt(first * second) / 1000)
    return {protein: closeness for protein, closeness in sorted(near.items()) if not pharm.is_a_hub_of_the_network(protein)}


def for_gene(gene: str) -> list[Candidate]:
    direction = pharm.directions().get(gene)
    records = pharm.records()
    skip = {gene} | relations.complex_partners_of(gene) | relations.family_of(gene)
    found: dict[str, Candidate] = {}

    def offer(candidate: Candidate) -> None:
        held = found.get(candidate.item)
        if held is None or (GRADES.index(candidate.grade), -candidate.strength) < (GRADES.index(held.grade), -held.strength):
            found[candidate.item] = candidate

    # A drug recorded as acting on the gene's own protein the wrong way round would make the disease worse, so it is not offered through any route. Where the direction is not one thing, nothing is the wrong way.
    worse = {r.item for r in records.get(gene, ()) if (r.lowers if direction == "LoF" else r.raises)} if direction in ("LoF", "GoF") else set()
    if direction in ("LoF", "GoF"):
        for protein, (steps, wanted, weakest) in sorted(_what_a_drug_must_do(gene, direction).items()):
            if protein in skip:
                continue
            for record in records.get(protein, ()):
                if record.item not in worse and (record.raises if wanted > 0 else record.lowers):
                    offer(Candidate(
                        gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="N1" if steps == 2 else "N2",
                        because=(f"{protein} is {steps} steps from {gene} along signed edges of the curated pathway, and the signs say that a drug that {pharm.verb(record)} {protein} moves it "
                                 f"the way the disease needs; {pharm.name(record.item)} is recorded as {pharm.acting(record)} {protein} ({record.note})"),
                        strength=pharm.drug_strength(record, min(1.0, weakest / 5.0) / (steps - 1)), via=protein,
                    ))

    # The unsigned neighbourhood: strong interactions in experiments, one step or two, and whatever the drug does to the protein it does.
    for protein, closeness in _near_in_experiments(gene, skip).items():
        for item, specificity in pharm.targets().get(protein, ()):
            if item in worse:
                continue
            offer(Candidate(
                gene=gene, track=library.DRUG, item=item, method=METHOD, grade="N3",
                because=(f"{protein} binds {gene}, or a protein that binds {gene}, in experiments, and {pharm.name(item)} is recorded as acting on {protein}; "
                         f"the direction is not judged, so this may help or harm"),
                strength=round(specificity * closeness / math.log2(2.0 + pharm.targets_of_each_drug().get(item, 1)), 6), via=protein,
            ))
    return _kept(found)


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


@lru_cache(maxsize=1)
def reachable_genes() -> frozenset[str]:
    """Genes this method can say something about: it has a lead for them, which is a signed path or an experimental interaction that leads to a protein with a drug on it."""
    acts_on, acted_on_by = pharm.signed_edges()
    return frozenset(gene for gene in sorted(set(pharm.bound()) | set(acts_on) | set(acted_on_by)) if for_gene(gene))
