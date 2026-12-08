#!/usr/bin/env python3
"""Reach a broken protein through the proteins that regulate it or bind it, instead of the protein itself.

In genetics a loss of one gene can be suppressed by a second change elsewhere, usually in something that regulates the first or binds it, and a drug can be that second change: it blocks a brake on the broken protein,
or props up a partner that carries part of its load. This method looks for drugs acting on such proteins. It was in versions 4 to 6 of this work, where its share of known treatments among its leads was 2.1% in version 6
and where it gave 8 leads for the CDG genes in version 4 and none in version 6, so it is restored here as an exploratory method: its base rate is measured on every gene of every answer list, and the page says what it is.

**What is not here.** Version 6 also looked for partners through modules of proteins that Reactome files under vesicle traffic, the Golgi, protein folding and lysosomes. That rule keyed on words in the names of
pathways, which were chosen for the CDG genes, so what it measured on other diseases would have been the list of words and not the reasoning. It is left out, and `target` already takes the partners in one complex.
Raising an upstream activator for a gain of function, and lowering a driver for a loss, are no one's reasoning here, and nobody proposes the first of those.

**Direction is judged, and a drug that works the wrong way is not a lead.** A drug on a partner is wanted when it moves that partner the way the disease needs: raised for a loss of function, lowered for a gain.
A drug that is recorded as acting on the gene's own protein the wrong way round is not offered, because it would make the disease worse. A gene whose direction depends on the variant gets nothing here.

**Hubs say nothing.** A regulator that acts on more than thirty proteins in the curated pathway (`pharmacology.MAX_DEGREE`) is a hub, and so is a protein with more than forty partners in the experimental interaction network
(`pharmacology.MAX_PARTNERS`): its link to any one protein is a fact about hubs. The first test is for the regulators of the first grade, which come from the curated pathway, and the second for the partners of the others, which come from the experimental network.
Pairs inside one complex are the business of `target`, and pairs of one gene family are the business of the backup grades of `relations.py`, so neither is taken again here.

**The strongest thirty of each grade.** A gene can have hundreds of partners with a drug on one of them, and the thirty with the strongest evidence for each grade are kept, which is a rule of the method and not of the display.

| Grade | The drug |
| --- | --- |
| `I1` | acts on a protein that the curated pathway records as regulating the gene's protein, so as to raise the gene's protein (loss of function only) |
| `I2` | acts, the way the disease needs, on a protein that binds the gene's protein in experiments, outside its complex and its family |
| `I3` | the same, through one more protein in between: the drug's protein binds a protein that binds the gene's protein |
"""
from __future__ import annotations

import math
from functools import lru_cache

from .. import library, pharmacology as pharm, relations, resources
from ..candidates import Candidate

METHOD = "suppressor"
# This method says something about genes of every disease, not only about the 198, so it can be put to the benchmark.
CAN_BE_TESTED = True
INPUT_RESOURCES = (resources.CHEMBL, resources.OMNIPATH, resources.STRING, resources.COMPLEX_PORTAL, resources.HGNC, resources.UNIPROT)
LEARNED_ON = "nothing: no parameter was fitted; the direction of each gene was read from UniProt, the action of each drug from ChEMBL, and the thresholds were taken from version 6 and are written below"

GRADES = ("I1", "I2", "I3")
MEANING = {
    "I1": "acts on a protein the curated pathway records as regulating the gene's protein, so as to raise it (loss of function only)",
    "I2": "acts, the way the disease needs, on a protein that binds the gene's protein in experiments, outside its complex and its family",
    "I3": "the same, through one more protein in between",
}
CANNOT = ("this cannot help when the broken protein is missing altogether, it rests on interactions seen in the laboratory and in cell lines that may not hold in the affected tissue, "
          "and a drug that acts on a protein in a cell type or at a dose that is not the one the disease needs does nothing")

# The experimental score of the interaction network, out of 1000, which both steps of a two-step path need. One step needs `pharmacology.BOUND_FROM`.
TWO_STEPS = 600
# The most leads kept for one gene in one grade.
MOST_PER_GRADE = 30


def _kept(found: dict[str, Candidate]) -> list[Candidate]:
    """The strongest `MOST_PER_GRADE` of each grade, the ties settled by the item so that nothing depends on the order of a dictionary."""
    out = []
    for grade in GRADES:
        of_grade = sorted((c for c in found.values() if c.grade == grade), key=lambda c: (-c.strength, c.item))
        out += of_grade[:MOST_PER_GRADE]
    return out


def for_gene(gene: str) -> list[Candidate]:
    direction = pharm.directions().get(gene)
    if direction not in ("LoF", "GoF"):
        return []
    records = pharm.records()
    own = records.get(gene, ())
    # A drug recorded as acting on the gene's own protein the wrong way round would make the disease worse, so it is not offered through anything else either.
    worse = {r.item for r in own if (r.lowers if direction == "LoF" else r.raises)}
    wanted = "raises" if direction == "LoF" else "lowers"
    skip = {gene} | relations.complex_partners_of(gene) | relations.family_of(gene)
    found: dict[str, Candidate] = {}

    def offer(candidate: Candidate) -> None:
        held = found.get(candidate.item)
        if candidate.item in worse:
            return
        if held is None or (GRADES.index(candidate.grade), -candidate.strength) < (GRADES.index(held.grade), -held.strength):
            found[candidate.item] = candidate

    # I1: a regulator of the gene's protein, acted on so that the gene's protein goes up.
    if direction == "LoF":
        acts_on, acted_on_by = pharm.signed_edges()
        for regulator, sign, effort in acted_on_by.get(gene, ()):
            if regulator in skip or len(acts_on.get(regulator, ())) > pharm.MAX_DEGREE:
                continue
            for record in records.get(regulator, ()):
                if (record.lowers if sign < 0 else record.raises):
                    how = "switches off" if sign < 0 else "switches on"
                    offer(Candidate(
                        gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="I1",
                        because=(f"{regulator} {how} {gene} in the curated pathway, so {pharm.name(record.item)}, which is recorded as {pharm.acting(record)} {regulator} ({record.note}), "
                                 f"raises {gene}"),
                        strength=pharm.drug_strength(record, min(1.0, effort / 5.0)), via=regulator,
                    ))

    # I2: a protein that binds the gene's protein in experiments, outside its complex and its family.
    bound = pharm.bound()
    for partner, score in bound.get(gene, ()):
        if partner in skip or pharm.is_a_hub_of_the_network(partner):
            continue
        for record in records.get(partner, ()):
            if getattr(record, wanted):
                offer(Candidate(
                    gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="I2",
                    because=(f"{partner} binds {gene} in experiments (interaction score {score / 1000:.2f} of 1), and {pharm.name(record.item)} is recorded as {pharm.acting(record)} {partner} "
                             f"({record.note}), the way the disease needs"),
                    strength=pharm.drug_strength(record, score / 1000), via=partner,
                ))

    # I3: through one more protein in between, where both steps are well supported and the protein in between is not a hub.
    for middle, first in bound.get(gene, ()):
        if middle in skip or first < TWO_STEPS or pharm.is_a_hub_of_the_network(middle):
            continue
        for partner, second in bound.get(middle, ()):
            if partner in skip or partner == middle or second < TWO_STEPS or pharm.is_a_hub_of_the_network(partner):
                continue
            for record in records.get(partner, ()):
                if getattr(record, wanted):
                    offer(Candidate(
                        gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="I3",
                        because=(f"{partner} binds {middle}, which binds {gene}, in experiments, and {pharm.name(record.item)} is recorded as {pharm.acting(record)} {partner} "
                                 f"({record.note}), the way the disease needs"),
                        strength=round(pharm.drug_strength(record, math.sqrt(first * second) / 1000), 6), via=f"{middle}, {partner}",
                    ))
    return _kept(found)


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


@lru_cache(maxsize=1)
def reachable_genes() -> frozenset[str]:
    """Genes this method can say something about: a loss or gain is recorded, and a protein that regulates it or binds it has a drug acting on it, the way the disease needs."""
    return frozenset(gene for gene in _could_have_a_lead() if for_gene(gene))


def _could_have_a_lead() -> list[str]:
    """The genes worth asking: those with a recorded direction and a regulator or a bound protein, or a protein two steps away, that has any drug recorded on it at all."""
    with_a_drug = set(pharm.records())
    _acts_on, acted_on_by = pharm.signed_edges()
    bound = pharm.bound()
    out = []
    for gene, direction in sorted(pharm.directions().items()):
        if direction not in ("LoF", "GoF"):
            continue
        near = {n for n, _s in bound.get(gene, ())}
        if (direction == "LoF" and any(r in with_a_drug for r, _s, _e in acted_on_by.get(gene, ()))) or near & with_a_drug or any({n for n, _s in bound.get(m, ())} & with_a_drug for m in near):
            out.append(gene)
    return out
