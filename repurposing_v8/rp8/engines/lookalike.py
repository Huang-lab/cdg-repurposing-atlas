#!/usr/bin/env python3
"""A drug or nutrient that looks like something the broken enzyme makes or acts on.

An enzyme is made to hold one shape, and a compound that resembles it can stand in for it: in the place of what the enzyme makes, when the enzyme is lost, or in the place of what it acts on, where it can
steady the enzyme's fold. Carglumic acid is the case that gave this method its name. It resembles N-acetylglutamate, which the enzyme that is lost in one urea cycle disease makes, and it takes the
place of it. This method looks for such resemblance across both catalogues, drug by drug and nutrient by nutrient, without asking whether anyone has recorded the compound as acting on the enzyme, which is
what `target` asks and why the two find different things.

**What is compared.** For each gene, the compounds of the reactions its enzyme runs in the human metabolic model, which the model writes as what goes in and what comes out. The compounds that nearly every enzyme
uses (water, protons, ATP, the coenzymes: those in more than a hundred reactions of the model, `CURRENCY`) say nothing about one enzyme and are left out. Each is compared with every item of the two catalogues
by their structure keys at PubChem (`structures.py`): how alike two compounds are, from 0 to 1.

**What the enzyme makes and what it acts on.** A compound is made where it is a product of a reaction that runs one way and does not also take it in. The model writes a reversible reaction in a direction
that is a convention, and a transport as the same compound on both sides, so a compound met only in those is one the enzyme acts on: a stand-in for "what the enzyme makes" is not a thing to say of a carrier
or of an enzyme whose product is only one end of a balance.

**What is not a look-alike.** An item whose structure keys are the compound's own is left out. The keys do not see handedness, so they cannot tell the compound from its mirror image or from its stereoisomers:
glucose, galactose and mannose have the same keys. Such an item may be the compound itself, or one of the sugars that differ from it only in where a hydroxyl points, and which of the two it is cannot be said,
so it is not offered as a look-alike of the compound. A stereoisomer of what the body makes is what the methods that give or take away such a compound look for (supply, donor, bypass).

**What the register reads.** The reason of a lead says which reaction it went through, which is context. The register reads only the claim, that the item is a look-alike of that compound, so that a rule
that names a compound for a gene (lactose for `B4GALT1`, the steroids for `SRD5A3`) removes the look-alikes of that compound, as it should, and not a look-alike of another compound that happens to
be taken in a reaction whose name contains the word.

**Direction is judged only where it can be.** A stand-in for what an enzyme makes helps where the enzyme is lost and does nothing where it is overactive, so for a gain of function the products are not
looked at. A look-alike of what the enzyme acts on can steady the enzyme or block it, which is the opposite, and nothing here can tell which, so those leads say that the direction is not judged.

**What it cannot see.** The structure keys are coarse and do not see handedness, so the sugars with a nitrogen in the ring, which are the best-known look-alike treatments, are not found (they come out at
about 0.5 against the sugar they imitate), and no stereoisomer is found, as above. A compound that resembles the substrate in how it binds and not in how it is built is not found either.

| Grade | The compound |
| --- | --- |
| `L1` | is close (0.90 or more) to something the gene's enzyme makes, and may stand in for it (not for a gain of function) |
| `L2` | is close (0.90 or more) to something the gene's enzyme acts on, and may bind where it binds, to steady the enzyme or to block it |
| `L3` | is alike (0.80 up to 0.90) to either; the direction is not judged |

A thing that is on both catalogues is one lead, on the nutrient track, as everywhere else (`library.one_track`), so that it is not counted twice and does not take two of the thirty places.

The strongest thirty leads of each grade are kept for a gene, by how alike they are, weighted by how few enzymes use the compound they are alike to: a compound that sixty enzymes use says less about one of them
than a compound that two use, and the model gives an enzyme some side reactions on other compounds, which this keeps from crowding out its main one.
"""
from __future__ import annotations

import math
from collections import Counter, defaultdict
from functools import lru_cache

from .. import humangem, library, pharmacology as pharm, resources, structures
from ..candidates import Candidate

METHOD = "lookalike"
# This method says something about genes of every disease, not only about the 198, so it can be put to the benchmark.
CAN_BE_TESTED = True
INPUT_RESOURCES = (resources.HUMAN_GEM, resources.PUBCHEM, resources.UNIPROT)
LEARNED_ON = "nothing: no parameter was fitted; the two thresholds are PubChem's own default for similar compounds and a step below it, and the direction of each gene was read from UniProt"

GRADES = ("L1", "L2", "L3")
MEANING = {
    "L1": "is close to something the gene's enzyme makes, and may stand in for it",
    "L2": "is close to something the gene's enzyme acts on, and may bind where it binds, to steady the enzyme or to block it",
    "L3": "is alike to something the enzyme makes or acts on, less closely; the direction is not judged",
}
CANNOT = ("this cannot see handedness or a nitrogen in place of an oxygen, so it misses the best-known look-alike treatments and every stereoisomer of a compound (glucose, galactose and mannose are the same to it), "
          "and a compound that resembles the substrate only in how it binds is not found; it cannot say whether a look-alike of what the enzyme acts on steadies the enzyme or blocks it")

# A compound that takes part in more reactions of the model than this is what every enzyme uses.
CURRENCY = 100
# The most leads kept for one gene in one grade.
MOST_PER_GRADE = 30


@lru_cache(maxsize=1)
def _use_of_each_compound() -> tuple[Counter, dict[str, int]]:
    """How many reactions of the model each compound takes part in, and how many genes run a reaction that it takes part in, by PubChem number."""
    model = humangem.read()
    reactions: Counter = Counter()
    users: dict[str, set[str]] = defaultdict(set)
    for reaction in model.reactions.values():
        for cid in {model.metabolite_pubchem[s] for s in reaction.substrates | reaction.products if s in model.metabolite_pubchem}:
            reactions[cid] += 1
            users[cid] |= reaction.genes
    return reactions, {cid: len(genes) for cid, genes in users.items()}


def specificity(cid: str) -> float:
    """How much it says about one enzyme that a compound is among its compounds: 1 over the logarithm of how many enzymes use it, so a compound of two enzymes says more than one of sixty."""
    return 1.0 / math.log2(2.0 + _use_of_each_compound()[1].get(cid, 1))


def ligands(gene: str) -> dict[str, tuple[str, str, str]]:
    """The compounds of the reactions the gene's enzyme runs, by PubChem number, as (name, whether the enzyme makes it or acts on it, the reaction).

    Only compounds with structure keys, and not the compounds that every enzyme uses. A compound is one the enzyme makes only where it is a product of a reaction that runs one way and that does not
    also take it in: the model writes a reversible reaction in a direction that is a convention, and writes a transport as the same compound on both sides, so in neither is the compound made.
    Those are compounds the enzyme acts on. A compound that is made in one reaction of the gene is a product even where another of its reactions uses it.
    """
    model = humangem.read()
    common = _use_of_each_compound()[0]
    found: dict[str, tuple[str, str, str]] = {}
    for rid in sorted(model.gene_reactions.get(gene, ())):
        reaction = model.reactions[rid]
        taken_in = {model.metabolite_pubchem[s] for s in reaction.substrates if s in model.metabolite_pubchem}
        for side, species_of_side in (("products", reaction.products), ("substrates", reaction.substrates)):
            for species in sorted(species_of_side):
                cid = model.metabolite_pubchem.get(species)
                if cid is None or common[cid] > CURRENCY or cid not in structures.metabolite_keys():
                    continue
                role = "makes" if side == "products" and cid not in taken_in and not reaction.reversible else "acts on"
                held = found.get(cid)
                if held is None or (role == "makes" and held[1] == "acts on"):
                    found[cid] = (model.metabolite_name.get(species) or species, role, reaction.name or rid)
    return dict(sorted(found.items(), key=lambda kv: int(kv[0])))


def _kept(found: dict[tuple[str, str], Candidate]) -> list[Candidate]:
    """The strongest `MOST_PER_GRADE` of each grade, the ties settled by the track and the item so that nothing depends on the order of a dictionary."""
    out = []
    for grade in GRADES:
        of_grade = sorted((c for c in found.values() if c.grade == grade), key=lambda c: (-c.strength, c.track, c.item))
        out += of_grade[:MOST_PER_GRADE]
    return out


def for_gene(gene: str) -> list[Candidate]:
    gain = pharm.directions().get(gene) == "GoF"
    found: dict[tuple[str, str], Candidate] = {}
    for cid, (name, role, reaction) in ligands(gene).items():
        if gain and role == "makes":
            continue
        for alike in structures.alike(cid):
            close = alike.similarity >= structures.CLOSE
            grade = ("L1" if role == "makes" else "L2") if close else "L3"
            at = library.one_track(alike.track, alike.item)
            what = library.items(at[0])[at[1]].name
            if grade == "L1":
                because = (f"{what} is a close look-alike of {name} (alike by {alike.similarity:.2f} on a scale of 0 to 1, by PubChem's structure keys), which the enzyme of {gene} makes in the reaction "
                           f"'{reaction}': it may stand in for what is missing, which has not been shown")
            else:
                because = (f"{what} is {'a close' if close else 'a'} look-alike of {name} (alike by {alike.similarity:.2f} on a scale of 0 to 1, by PubChem's structure keys), which the enzyme of {gene} "
                           f"{'acts on' if role == 'acts on' else 'makes'} in the reaction '{reaction}': it may bind where {name} binds, which can steady the enzyme or block it, "
                           f"so the direction is not judged and this may help or harm")
            strength = round(alike.similarity * specificity(cid), 6)
            held = found.get(at)
            if held is None or (GRADES.index(grade), -strength) < (GRADES.index(held.grade), -held.strength):
                found[at] = Candidate(gene=gene, track=at[0], item=at[1], method=METHOD, grade=grade, because=because, strength=strength, via=name,
                                      claim=f"{what} is a look-alike of {name}")
    return _kept(found)


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


@lru_cache(maxsize=1)
def reachable_genes() -> frozenset[str]:
    """Genes this method has a lead for: an enzyme of the model with a compound that a catalogue item looks like."""
    return frozenset(gene for gene in sorted(humangem.read().gene_reactions) if for_gene(gene))
