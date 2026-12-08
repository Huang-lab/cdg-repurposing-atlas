#!/usr/bin/env python3
"""A drug that blocks an enzyme which makes what the gene's own enzyme uses, so that less of it piles up behind the broken step.

When an enzyme is lost, what it used to take up piles up behind it, and where the pile is the harm (a child with alkaptonuria, whose homogentisate piles up, or with Gaucher disease, whose
glucosylceramide does) the oldest treatment there is lowers the supply: nitisinone blocks the enzyme that makes homogentisate, and miglustat and eliglustat block the one that makes glucosylceramide.
This method asks the metabolic model for the enzymes that make what the gene's enzyme takes up, walks back up to three steps, and offers the drugs recorded as blocking them. It was in versions 4 to 6 of
this work, as the layers of the metabolic engine that read the model, and it was left out of version 7 by mistake: the reader of the model was kept, and the method that used it was not.
It is restored here as an exploratory method, with its base rate measured on every gene of every answer list.

**It helps only where the harm is the pile.** Where the gene builds something, the harm is a shortage of what it makes, and lowering what flows into it deepens the shortage. The method cannot tell which
kind of gene it has, and no table here says: the register has a rule for it (`caution.builds_rather_than_breaks_down`) that needs to be told, and nothing can tell it, so it does not fire. So every lead says
what it assumes, and the benchmark measures the leads of the genes that break something down and of those that build together, which is what a reader meets.

**Two ways to a gene, and they assume the opposite.** The first is the one above. The second is a competitor: another enzyme that takes the same substrate, which a drug can block so that more of the
substrate stays for the gene. It helps where the gene still has some activity and the harm is a shortage of what it makes, and it would deepen a pile. The grades keep the two apart.

**Where the walk stops.** It does not start from, or go through, a compound that nearly every reaction uses (the cofactors and the central metabolites, `CURRENCY`), a compound that more than sixty reactions
use, a compound that more than twenty-five reactions make, a compound that is a shared building block (a sugar donor, the inositol pool, a dolichol or isoprenoid carrier, a hexose phosphate: starving one of
those starves every pathway that builds from it, `SHARED_BUILDING_BLOCKS`), or a compound that the model has no chemical identifier for. The last is new in this version: the model names proteins
and pools as if they were compounds (plasminogen and prothrombin are two), and through them version 6 offered a thrombin inhibitor for phenylketonuria. A compound is one compound in every compartment of
the model, by its name. A gene is read by its specific reactions, those that fifteen genes or fewer can run, because the model lists unrelated enzymes against a few lumped reactions, and by the lumped
one only where it has no other. A compound that the gene makes in one reaction and takes up in another is an intermediate and not something that piles up.

**Who is not a lever.** The gene itself, its relatives, and an enzyme that can run one of its own reactions where twelve genes or fewer can: a drug that blocks one of those lowers the gene's own activity as well.
Where more than twelve genes are listed against one reaction the model is listing a family, or a lump, and the others of that reaction are not stand-ins for the gene (they can still be levers through another
reaction); the reaction itself is the gene's own all the same, and is never a way to its substrate. A drug that is recorded as acting on the gene's own protein the wrong way round (lowering a protein that is
already lost) is not offered either.
A gene that gains function has no lost step to relieve and gets nothing here; a gene whose direction depends on the variant, or is not known, is asked, because some of its variants are a loss.

**The list that was written for the CDG genes.** `SHARED_BUILDING_BLOCKS` was written in version 6 after reading false leads for CDG genes (a drug that empties the inositol pool for a gene of the GPI anchor,
one that empties the farnesyl pool for a gene of dolichol), and the register keeps those removals for the genes it was written for. What it does to the genes a benchmark scores is measured in the tests:
of the 269 leads for the genes of the development list that have a known treatment it takes away 4, and none of them is a known treatment; of the 110 for the 198 CDG genes it takes away 52.
So what the list changes is what a reader sees for the CDG genes, and the base rate of this method is hardly changed by it.

**The thirty are chosen before the register.** As for every method added in version 8, the cap is applied before the register removes anything, so where a grade is cut the register can remove some of the
thirty (chemotherapy, withdrawn drugs) and leave a gene with fewer although more were available. A grade is cut for 40 of the 1,079 genes that have a lead, and for none of the 198 CDG genes or of the genes of
the development list that have a known treatment, so nothing that is shown or scored here is affected; for the 40 it leaves 54 of 1,338 places empty.

**What it cannot see.** The model is a model: some of its reactions are lumped from many enzymes, and some enzymes are listed against reactions they do not run. A drug that blocks an enzyme does so in
the tissue and at the dose that the drug is used in, which are not the disease's, and the model does not know in which tissue an enzyme works. Only the enzymes that have a drug recorded against them
are levers, so a pile with no drug upstream gets nothing. It does not weigh how much of a compound's supply an enzyme gives, so where a compound has several ways of being made, and above all where it is at
the centre of metabolism (phosphoenolpyruvate, oxaloacetate, dihydroxyacetone phosphate), a route in the model is not a route that matters, and blocking one of the ways to such a compound lowers it little.
That is left as it is, and measured: for the genes of the development list that have a known treatment, the leads of the first two grades that run through a compound of glycolysis, the citric acid cycle or the
pentose phosphate pathway are known treatments in 1 of 19 cases, against 3 of 212 for the others, so the data gave no reason to treat them differently, and a list of such compounds would be one more written
by hand after reading false leads.

The strongest thirty leads of each grade are kept for a gene, by how near the enzyme is and how few genes can run its reaction.

| Grade | The drug |
| --- | --- |
| `U1` | blocks an enzyme that makes what the gene's own enzyme takes up (one step back): less of it should pile up behind the broken step |
| `U2` | the same, two or three steps back |
| `U3` | blocks an enzyme that competes with the gene's enzyme for its substrate, so that more of the substrate stays for the gene: it assumes the opposite of the first two |
"""
from __future__ import annotations

import math
from collections import defaultdict, deque
from dataclasses import dataclass
from functools import lru_cache

from .. import humangem, library, pharmacology as pharm, relations, resources
from ..candidates import Candidate

METHOD = "upstream"
# This method says something about genes of every disease, not only about the 198, so it can be put to the benchmark.
CAN_BE_TESTED = True
INPUT_RESOURCES = (resources.HUMAN_GEM, resources.CHEMBL, resources.UNIPROT)

# How far back the walk goes, and what makes a reaction, a compound or a gene too common to say anything. They were set by reasoning about the model and by no answer list.
MOST_STEPS = 3
MOST_GENES_IN_A_SPECIFIC_REACTION = 15
STAND_IN_REACTION = 12
HUB_REACTIONS = 60
MOST_PRODUCING_REACTIONS = 25
MOST_CONSUMING_REACTIONS = 12
# The most leads kept for one gene in one grade.
MOST_PER_GRADE = 30
LEARNED_ON = (
    "nothing: no parameter was fitted; the direction of each gene was read from UniProt, the action of each drug from ChEMBL and the reactions from the human metabolic model. Seven values were set by "
    f"reasoning about the model and by no answer list: at most {MOST_STEPS} steps back, a reaction that {MOST_GENES_IN_A_SPECIFIC_REACTION} genes or fewer can run is specific, a reaction that "
    f"{STAND_IN_REACTION} genes or fewer can run makes them stand-ins for one another, a compound that more than {HUB_REACTIONS} reactions use is a hub, a compound that more than "
    f"{MOST_PRODUCING_REACTIONS} reactions make is not asked who makes it, a substrate that more than {MOST_CONSUMING_REACTIONS} reactions take has no competitor to find, and at most "
    f"{MOST_PER_GRADE} leads are kept for a gene in a grade. Two lists were written by hand in version 6, after reading false leads for CDG genes: the compounds that nearly every reaction uses, and the shared "
    "building blocks, which this version keeps and measures"
)

GRADES = ("U1", "U2", "U3")
MEANING = {
    "U1": "blocks an enzyme that makes what the gene's own enzyme takes up, one step back: less of it should pile up behind the broken step",
    "U2": "the same, two or three steps back",
    "U3": "blocks an enzyme that competes with the gene's enzyme for its substrate, so that more of the substrate stays for the gene; it assumes the opposite of the first two",
}
CANNOT = ("this helps only where the harm is that the substrate piles up, and the method does not know whether it does: where the gene builds something the harm is a shortage and lowering its supply deepens it, "
          "and the register's rule about that cannot fire, because no table says which genes build; the metabolic model lumps some reactions from many enzymes and lists some enzymes against reactions they do not "
          "run, and it does not know in which tissue an enzyme works, nor at what dose the drug that blocks it is used")

# What nearly every reaction uses, and the central metabolites that every pathway touches. Written in version 6; a walk through any of them reaches everything.
CURRENCY = frozenset({
    "H2O", "H+", "O2", "CO2", "HCO3-", "Pi", "PPi", "ATP", "ADP", "AMP", "GTP", "GDP", "GMP", "UTP", "UDP", "UMP", "CTP", "CDP", "CMP",
    "NAD+", "NADH", "NADP+", "NADPH", "FAD", "FADH2", "CoA", "acetyl-CoA",
    "NH3", "NH4+", "Na+", "K+", "Cl-", "Ca2+", "Mg2+", "Fe2+", "Fe3+",
    "glutamate", "glutamine", "AKG", "pyruvate", "lactate", "glucose",
    "S-adenosyl-L-methionine", "S-adenosyl-L-homocysteine", "ubiquinone", "ubiquinol",
    "thioredoxin", "oxidized thioredoxin", "glutathione", "glutathione disulfide",
})

# Sugar donors, the sulfate donor, the inositol pool, the lipid carriers (dolichol and the isoprenoids) and the central hexose phosphates: compounds that many pathways build from, and that a drug which lowers
# their supply starves every one of. Written in version 6 after reading false leads for CDG genes, under the names the model gives them.
SHARED_BUILDING_BLOCKS = frozenset({
    "PI pool", "inositol", "myo-inositol", "1-phosphatidyl-1D-myo-inositol",
    "UDP-glucose", "UDP-D-glucose", "UDP-alpha-D-glucose",
    "UDP-galactose", "UDP-D-galactose", "UDP-alpha-D-galactose",
    "UDP-N-acetylglucosamine", "UDP-N-acetyl-D-glucosamine", "UDP-N-acetyl-alpha-D-glucosamine",
    "UDP-N-acetylgalactosamine", "UDP-N-acetyl-D-galactosamine",
    "GDP-mannose", "GDP-D-mannose", "GDP-alpha-D-mannose",
    "GDP-L-fucose", "GDP-beta-L-fucose", "GDP-fucose",
    "CMP-N-acetylneuraminate", "CMP-Neu5Ac",
    "UDP-glucuronate", "UDP-D-glucuronate", "UDP-xylose", "UDP-D-xylose", "UDP-alpha-D-xylose",
    "PAPS", "3'-phosphoadenylyl sulfate", "PAP", "IDP",
    "dolichyl phosphate", "dolichyl-phosphate", "dolichol", "polyprenol",
    "di-trans,poly-cis-dolichal", "farnesyl-PP", "geranylgeranyl-PP", "trans,trans,cis-geranyl-geranyl-pp",
    "geranyl-PP", "isopentenyl-pPP", "dimethylallyl-PP",
    "dolichyl-beta-D-glucosyl-phosphate", "dolichyl-beta-D-mannosyl-phosphate",
    "fructose-6-phosphate", "D-fructose-6-phosphate",
    "glucose-6-phosphate", "D-glucose-6-phosphate",
    "glucose-1-phosphate", "D-glucose-1-phosphate",
    "mannose-6-phosphate", "D-mannose-6-phosphate", "mannose-1-phosphate",
    "glucosamine-6-phosphate", "N-acetylglucosamine-6-phosphate", "N-acetylmannosamine-6-phosphate",
})


@dataclass(frozen=True)
class Step:
    """One reaction as the walk sees it: the compounds by name, without what every reaction uses."""

    substrates: frozenset[str]
    products: frozenset[str]
    genes: frozenset[str]
    reversible: bool


@dataclass(frozen=True)
class Graph:
    steps: dict[str, Step]
    of_gene: dict[str, tuple[str, ...]]                                      # the reactions of each gene, that the walk sees
    hubs: frozenset[str]                                                     # the compounds that more than sixty reactions use (what every reaction uses is left out of every reaction already)
    producers: dict[str, tuple[tuple[str, frozenset[str]], ...]]             # a compound: the reactions that make it, each with what it takes in to do so
    consumers: dict[str, tuple[str, ...]]                                    # a compound: the reactions that take it up
    identified: frozenset[str]                                               # the compounds that have a chemical identifier in the model


@dataclass(frozen=True)
class Lever:
    """An enzyme upstream of a gene: how many steps back, the compounds on the way (what the enzyme makes first, then what it is turned into, down to what the gene takes up), and the reaction."""

    gene: str
    steps: int
    chain: tuple[str, ...]
    reaction: str
    genes_in_reaction: int


@dataclass(frozen=True)
class Shunt:
    """An enzyme that competes with the gene for one of its substrates."""

    gene: str
    compound: str
    reaction: str
    genes_in_reaction: int


@lru_cache(maxsize=1)
def _graph() -> Graph:
    """The model by compound name: the species of one compound in the compartments of the cell are one compound, and what every reaction uses is left out of every reaction."""
    model = humangem.read()
    name = model.metabolite_name
    identified = frozenset(name[s] for s in sorted(name) if name[s] and (s in model.metabolite_chebi or s in model.metabolite_inchi))
    steps: dict[str, Step] = {}
    reactions_of: dict[str, set[str]] = defaultdict(set)
    for rid in sorted(model.reactions):
        reaction = model.reactions[rid]
        substrates = frozenset(name.get(s, "") for s in reaction.substrates) - CURRENCY - {""}
        products = frozenset(name.get(p, "") for p in reaction.products) - CURRENCY - {""}
        # A reaction that moves a compound from one compartment to another has the same compounds on both sides, and says nothing about a supply.
        if not substrates or not products or substrates == products:
            continue
        steps[rid] = Step(substrates, products, reaction.genes, reaction.reversible)
        for compound in substrates | products:
            reactions_of[compound].add(rid)
    hubs = frozenset(compound for compound, rids in reactions_of.items() if len(rids) > HUB_REACTIONS)
    producers: dict[str, list[tuple[str, frozenset[str]]]] = defaultdict(list)
    consumers: dict[str, list[str]] = defaultdict(list)
    of_gene: dict[str, list[str]] = defaultdict(list)
    for rid, step in steps.items():
        for gene in sorted(step.genes):
            of_gene[gene].append(rid)
        for compound in sorted(step.products):
            producers[compound].append((rid, step.substrates))
        for compound in sorted(step.substrates):
            consumers[compound].append(rid)
        if step.reversible:
            # Run backwards, a reaction makes its substrates out of its products and takes its products up.
            # The enzyme of such a reaction is never a competitor for what it makes the other way round (`shunts` leaves it out for that), but the reaction is one more that can take the compound up, and it counts toward the crowd.
            for compound in sorted(step.substrates):
                producers[compound].append((rid, step.products))
            for compound in sorted(step.products):
                consumers[compound].append(rid)
    return Graph(
        steps=steps, of_gene={gene: tuple(rids) for gene, rids in sorted(of_gene.items())}, hubs=hubs,
        producers={compound: tuple(found) for compound, found in sorted(producers.items())},
        consumers={compound: tuple(found) for compound, found in sorted(consumers.items())}, identified=identified,
    )


def _what_the_gene_takes_and_makes(graph: Graph, own: tuple[str, ...]) -> tuple[set[str], set[str]]:
    """What the gene's specific reactions take up, without the hubs, and what they make. A gene is read by its specific reactions, and by the lumped ones only where it has no other."""
    specific = [rid for rid in own if len(graph.steps[rid].genes) <= MOST_GENES_IN_A_SPECIFIC_REACTION] or list(own)
    taken: set[str] = set()
    made: set[str] = set()
    for rid in specific:
        taken |= graph.steps[rid].substrates - graph.hubs
        made |= graph.steps[rid].products
    return taken, made


def _stand_ins(gene: str, graph: Graph, own: tuple[str, ...]) -> frozenset[str]:
    """The relatives of the gene and every gene that can run one of its own reactions where few can: a drug that blocks one of them lowers the gene's own activity as well.
    The gene itself is not listed, for every reaction it runs is its own, and the walk and the search for a competitor skip those."""
    sharing = {other for rid in own if len(graph.steps[rid].genes) <= STAND_IN_REACTION for other in graph.steps[rid].genes}
    return frozenset(relations.family_of(gene) | sharing)


def levers(gene: str) -> dict[str, Lever]:
    """Every enzyme up to `MOST_STEPS` steps back from what the gene's enzyme takes up, by gene, each at the nearest, whether or not any drug is recorded against it."""
    graph = _graph()
    own = graph.of_gene.get(gene, ())
    if not own:
        return {}
    taken, made = _what_the_gene_takes_and_makes(graph, own)
    start = sorted(compound for compound in taken - made - SHARED_BUILDING_BLOCKS if compound in graph.identified)
    stand_ins = _stand_ins(gene, graph, own)
    depth = {compound: 1 for compound in start}
    came_from: dict[str, str | None] = {compound: None for compound in start}
    came_by: dict[str, str | None] = {compound: None for compound in start}
    queue = deque(start)
    found: dict[str, Lever] = {}
    while queue:
        compound = queue.popleft()
        edges = graph.producers.get(compound, ())
        if len(edges) > MOST_PRODUCING_REACTIONS:
            continue
        chain = [compound]
        while came_from[chain[-1]] is not None:
            chain.append(came_from[chain[-1]])
        for rid, takes_in in edges:
            # A reaction that runs both ways is not run backwards to undo the step that has just been taken: that would reach what the reaction makes alongside the compound, and call it a way to it.
            if rid in own or rid == came_by[compound]:
                continue
            step = graph.steps[rid]
            for enzyme in sorted(step.genes - stand_ins):
                # Breadth first, so the first distance at which an enzyme is found is the nearest. At that distance the reaction that fewer genes can run is the one that says most, and at a tie the first the walk meets stays.
                held = found.get(enzyme)
                if held is None or (depth[compound], len(step.genes)) < (held.steps, held.genes_in_reaction):
                    found[enzyme] = Lever(enzyme, depth[compound], tuple(chain), rid, len(step.genes))
            if depth[compound] < MOST_STEPS:
                for earlier in sorted(takes_in):
                    if earlier not in graph.hubs and earlier not in SHARED_BUILDING_BLOCKS and earlier in graph.identified and earlier not in depth:
                        depth[earlier] = depth[compound] + 1
                        came_from[earlier] = compound
                        came_by[earlier] = rid
                        queue.append(earlier)
    return found


def shunts(gene: str) -> dict[str, Shunt]:
    """Every enzyme that takes up one of the gene's substrates in another reaction, where few reactions take it up, unless the enzyme also makes something the gene takes up: blocking it would starve the gene."""
    graph = _graph()
    own = graph.of_gene.get(gene, ())
    if not own:
        return {}
    taken, _made = _what_the_gene_takes_and_makes(graph, own)
    stand_ins = _stand_ins(gene, graph, own)
    found: dict[str, Shunt] = {}
    for compound in sorted(taken):
        users = graph.consumers.get(compound, ())
        if compound not in graph.identified or len(users) > MOST_CONSUMING_REACTIONS:
            continue
        for rid in users:
            if rid in own:
                continue
            for rival in sorted(graph.steps[rid].genes - stand_ins):
                if any(graph.steps[other].products & taken for other in graph.of_gene.get(rival, ())):
                    continue
                # The reaction that fewer genes can run says most; at a tie the first found stays, which is the first compound by name.
                held = found.get(rival)
                if held is None or len(graph.steps[rid].genes) < held.genes_in_reaction:
                    found[rival] = Shunt(rival, compound, rid, len(graph.steps[rid].genes))
    return found


def _the_way_back(gene: str, lever: Lever) -> str:
    text = f"{lever.gene} makes {lever.chain[0]}"
    for compound in lever.chain[1:]:
        text += f", which is turned into {compound}"
    return text + f", which {gene} uses up"


def _kept(found: dict[str, Candidate]) -> list[Candidate]:
    """The strongest `MOST_PER_GRADE` of each grade, the ties settled by the item so that nothing depends on the order of a dictionary."""
    out = []
    for grade in GRADES:
        of_grade = sorted((c for c in found.values() if c.grade == grade), key=lambda c: (-c.strength, c.item))
        out += of_grade[:MOST_PER_GRADE]
    return out


def for_gene(gene: str) -> list[Candidate]:
    if pharm.directions().get(gene) == "GoF":
        return []
    records = pharm.records()
    # A drug recorded as acting on the gene's own protein the wrong way round would deepen the loss, so it is not offered through another enzyme either.
    worse = {r.item for r in records.get(gene, ()) if r.lowers}
    found: dict[str, Candidate] = {}

    def offer(candidate: Candidate) -> None:
        held = found.get(candidate.item)
        if held is None or (GRADES.index(candidate.grade), -candidate.strength) < (GRADES.index(held.grade), -held.strength):
            found[candidate.item] = candidate

    for lever in levers(gene).values():
        near = 1.0 / (0.6 + 0.55 * lever.steps)
        alone = 1.0 / math.sqrt(max(1, lever.genes_in_reaction))
        for record in records.get(lever.gene, ()):
            if not record.lowers or record.item in worse:
                continue
            acts = f"{pharm.name(record.item)} is recorded as {pharm.acting(record)} {lever.gene} ({record.note})"
            offer(Candidate(
                gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="U1" if lever.steps == 1 else "U2",
                because=(f"{acts}; {_the_way_back(gene, lever)}, so lowering {lever.gene} should lower the supply of {lever.chain[-1]} that {gene} has to deal with. "
                         f"This helps where the harm is that {lever.chain[-1]} piles up behind the broken step, and would deepen a shortage where {gene} builds something that needs it"),
                strength=pharm.drug_strength(record, near * alone), via=lever.gene, lowers_a_supply=True, claim=acts,
            ))

    for rival in shunts(gene).values():
        alone = 1.0 / math.sqrt(max(1, rival.genes_in_reaction))
        for record in records.get(rival.gene, ()):
            if not record.lowers or record.item in worse:
                continue
            acts = f"{pharm.name(record.item)} is recorded as {pharm.acting(record)} {rival.gene} ({record.note})"
            offer(Candidate(
                gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade="U3",
                because=(f"{acts}; {rival.gene} also uses up {rival.compound}, which {gene} uses, so lowering {rival.gene} should leave more of it for {gene}. "
                         f"This helps only where {gene} still has some activity and the harm is a shortage of what it makes, and would deepen a pile-up of {rival.compound}"),
                strength=pharm.drug_strength(record, alone), via=rival.gene, claim=acts,
            ))
    return _kept(found)


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


@lru_cache(maxsize=1)
def reachable_genes() -> frozenset[str]:
    """Genes this method has a lead for: a reaction in the model, an enzyme up to three steps back or a competitor that has a drug recorded as blocking it, and a direction that is not a gain."""
    return frozenset(gene for gene in sorted(_graph().of_gene) if for_gene(gene))
