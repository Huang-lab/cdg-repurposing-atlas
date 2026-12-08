"""Lowering a supply: a drug is a lead for a gene when it blocks an enzyme that makes what the gene's own enzyme uses, so that less of it piles up behind the broken step.

The reasoning is checked on a world small enough to work out on paper: a made-up metabolic model of a chain of reactions, one gene to each, with a drug that blocks each of the genes. Every case is a sentence
in this file: how many steps back the drug's enzyme is, what the walk may not go through (what every reaction uses, a compound that more than sixty reactions use, a compound that is a shared building block,
a protein that the model has no identifier for), which enzymes are not levers (a relative, a stand-in), which of a gene's reactions are its own, what is a step backwards in a reaction that runs both ways,
and the second way of reaching a gene: blocking the competing enzyme that takes the same substrate. The real model and the real drug records are then held to the same reading by a check that shares no code
with the method: every lead of every gene is a path that exists in the model.
"""
from __future__ import annotations

import inspect
from collections import Counter, defaultdict
from unittest import mock

import pytest

from rp8 import humangem, library, nominate, pharmacology as pharm, resources, universe
from rp8.benchmark import score
from rp8.engines import ADDED_IN_VERSION_8
from rp8.engines import upstream as engine

DRUG = library.DRUG


def clear() -> None:
    engine._graph.cache_clear()
    engine.reachable_genes.cache_clear()


class World:
    """A made-up metabolic model. `reaction` adds one, `called` gives a compound a name that is not its id (two ids with one name are one compound in two compartments), `has_no_identifier` says that the
    model has no chemical identifier for a compound, which is what it is like for a protein or a pool, and `has_only_a_structure_key` that the only one it has is a structure key (an InChI) and not a database
    identifier."""

    def __init__(self, made_up) -> None:
        self.made_up = made_up
        self.reactions: dict[str, humangem.Reaction] = {}
        self.names: dict[str, str] = {}
        self.unidentified: set[str] = set()
        self.only_a_structure_key: set[str] = set()
        self.letters = dict(zip("ABCDEFGH", made_up.items[:8]))
        self.spare = made_up.items[8:]

    def reaction(self, rid: str, genes: set[str], substrates: set[str], products: set[str], reversible: bool = False) -> None:
        self.reactions[rid] = humangem.Reaction(rid=rid, name=rid, substrates=frozenset(substrates), products=frozenset(products), genes=frozenset(genes), ways=(frozenset(genes),), reversible=reversible, too_many_ways=False)

    def called(self, species: str, name: str) -> None:
        self.names[species] = name

    def has_no_identifier(self, *species: str) -> None:
        self.unidentified |= set(species)

    def has_only_a_structure_key(self, *species: str) -> None:
        self.only_a_structure_key |= set(species)

    def blocks(self, gene: str, letter: str) -> None:
        self.made_up.drug(gene, self.letters[letter], "INHIBITOR")

    def model(self) -> humangem.Model:
        every = {s for r in self.reactions.values() for s in r.substrates | r.products}
        names = {s: self.names.get(s, s) for s in sorted(every)}
        gene_reactions: dict[str, set[str]] = defaultdict(set)
        for rid, r in self.reactions.items():
            for gene in r.genes:
                gene_reactions[gene].add(rid)
        return humangem.Model(
            reactions=dict(self.reactions), gene_reactions={gene: frozenset(rids) for gene, rids in sorted(gene_reactions.items())},
            metabolite_name=names, metabolite_inchi={s: "InChI=1S/C" for s in names if s in self.only_a_structure_key},
            metabolite_chebi={s: "CHEBI:1" for s in names if s not in self.unidentified and s not in self.only_a_structure_key},
            metabolite_pubchem={}, producers={}, consumers={}, rules_too_large=(),
        )


@pytest.fixture
def world(made_up, monkeypatch):
    """GENE has a loss of function and runs SUB into PRO. L1 makes SUB from P1, L2 makes P1 from P2, L3 makes P2 from P3, L4 makes P3 from P4: so L1 is one step back, L2 two, L3 three and L4 four.
    The drugs A, B, C and D block L1, L2, L3 and L4, and E raises L1. Every compound has an identifier."""
    made = World(made_up)
    made.reaction("R_G", {"GENE"}, {"SUB"}, {"PRO"})
    made.reaction("R_1", {"L1"}, {"P1"}, {"SUB"})
    made.reaction("R_2", {"L2"}, {"P2"}, {"P1"})
    made.reaction("R_3", {"L3"}, {"P3"}, {"P2"})
    made.reaction("R_4", {"L4"}, {"P4"}, {"P3"})
    for number, letter in enumerate("ABCD", start=1):
        made.blocks(f"L{number}", letter)
    made_up.drug("L1", made.letters["E"], "ACTIVATOR")
    made_up.directions.update({"GENE": "LoF"})
    monkeypatch.setattr(humangem, "read", made.model)
    clear()
    yield made
    clear()


def graded(gene: str = "GENE") -> dict[str, str]:
    """The grade of every lead for a gene, by item."""
    return {c.item: c.grade for c in engine.for_gene(gene)}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the method says it is
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_method_says_what_it_is_and_what_it_reads():
    assert engine.METHOD == "upstream" and engine.CAN_BE_TESTED is True and engine in ADDED_IN_VERSION_8
    assert engine.GRADES == ("U1", "U2", "U3") and set(engine.MEANING) == set(engine.GRADES)
    assert set(engine.INPUT_RESOURCES) == {resources.HUMAN_GEM, resources.CHEMBL, resources.UNIPROT}
    assert engine.LEARNED_ON.startswith("nothing") and engine.CANNOT


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# How many steps back
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_drug_that_blocks_the_enzyme_one_step_back_is_the_first_grade_two_or_three_steps_back_the_second_and_four_steps_back_nothing(world):
    a, b, c = (world.letters[x] for x in "ABC")
    assert graded() == {a: "U1", b: "U2", c: "U2"}, "the drug D blocks the enzyme four steps back, which is further than the method goes"


def test_a_lead_is_graded_by_the_nearest_way_to_it_when_the_enzyme_is_reached_in_more_than_one_way(world):
    """LX makes SUB from PX, and also makes P1 from P2: one step back by one reaction and two by another."""
    world.reaction("R_X1", {"LX"}, {"PX"}, {"SUB"})
    world.reaction("R_X2", {"LX"}, {"P2"}, {"P1"})
    world.blocks("LX", "F")
    assert graded()[world.letters["F"]] == "U1"


@pytest.mark.parametrize("crowded, alone", [("R_X1", "R_X2"), ("R_X2", "R_X1")])
def test_an_enzyme_in_two_reactions_that_make_the_substrate_is_read_through_the_one_that_fewer_genes_can_run_whatever_the_reactions_are_called(world, crowded, alone):
    """LX runs two reactions that make SUB: one that three genes can run and one that it runs alone. The lead is as strong as one through an enzyme alone in its reaction, whichever of the two the walk meets first,
    so what a lead is worth does not depend on how the model names its reactions."""
    world.reaction(crowded, {"LX", "LX2", "LX3"}, {"PX"}, {"SUB"})
    world.reaction(alone, {"LX"}, {"PY"}, {"SUB"})
    world.blocks("LX", "F")
    lever = engine.levers("GENE")["LX"]
    assert (lever.reaction, lever.genes_in_reaction, lever.steps) == (alone, 1, 1)
    by_strength = {c.item: c.strength for c in engine.for_gene("GENE")}
    assert by_strength[world.letters["F"]] == by_strength[world.letters["A"]] > 0, "A blocks L1, which is alone in its reaction one step back"


def test_the_nearest_way_to_an_enzyme_is_kept_even_when_a_further_one_is_through_a_reaction_that_fewer_genes_can_run(world):
    """LX makes SUB in a reaction that three genes can run, and makes P1, a step further back, in one that it runs alone. The first is the nearer, so the lead is of the first grade."""
    world.reaction("R_X1", {"LX", "LX2", "LX3"}, {"PX"}, {"SUB"})
    world.reaction("R_X2", {"LX"}, {"PY"}, {"P1"})
    world.blocks("LX", "F")
    lever = engine.levers("GENE")["LX"]
    assert (lever.steps, lever.reaction, lever.genes_in_reaction) == (1, "R_X1", 3)
    assert graded()[world.letters["F"]] == "U1"


def test_where_two_reactions_that_equally_many_genes_run_reach_an_enzyme_at_one_distance_the_one_the_walk_meets_first_is_read(world):
    """GENE takes SUB1 and SUB2, and the walk starts from SUB1 first, so LX is met first through R_B, which makes SUB1, and is not read through R_A, which makes SUB2, for the same number of genes run each."""
    world.reactions.pop("R_G")
    world.reaction("R_G", {"GENE"}, {"SUB1", "SUB2"}, {"PRO"})
    world.reaction("R_B", {"LX"}, {"PB"}, {"SUB1"})
    world.reaction("R_A", {"LX"}, {"PA"}, {"SUB2"})
    lever = engine.levers("GENE")["LX"]
    assert (lever.reaction, lever.chain) == ("R_B", ("SUB1",))


def test_the_nearer_the_enzyme_and_the_fewer_genes_that_run_its_reaction_the_stronger_the_lead(world):
    """Within a grade, to order the leads: one enzyme alone in its reaction beats three that can each run it, and the nearer of two beats the further."""
    world.reaction("R_X", {"LX"}, {"PX"}, {"SUB"})
    world.reaction("R_M", {"LM1", "LM2", "LM3"}, {"PM"}, {"SUB"})
    world.blocks("LX", "F")
    world.blocks("LM1", "G")
    by_strength = {c.item: c.strength for c in engine.for_gene("GENE")}
    a, b, c, f, g = (world.letters[x] for x in "ABCFG")
    assert by_strength[a] == by_strength[f] > by_strength[g] > 0, "both A and F are one step back from one gene alone in its reaction; G is one of three"
    assert by_strength[b] > by_strength[c] > 0, "two steps back is stronger than three"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Which genes it is for, and which drugs
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("direction, offered", [("LoF", True), ("mixed", True), ("unresolved", True), ("GoF", False)])
def test_a_gain_of_function_has_no_lost_step_to_relieve_and_every_other_direction_is_offered_the_leads(world, direction, offered):
    world.made_up.directions["GENE"] = direction
    assert bool(graded()) is offered


def test_a_drug_that_raises_the_protein_is_not_a_lead(world):
    assert world.letters["E"] not in graded()


@pytest.mark.parametrize("action, offered", [("INHIBITOR", False), ("ACTIVATOR", True)])
def test_a_drug_recorded_as_lowering_the_genes_own_protein_would_deepen_the_loss_and_is_not_offered_but_one_that_raises_it_is(world, action, offered):
    world.made_up.drug("GENE", world.letters["B"], action)
    assert (world.letters["B"] in graded()) is offered
    assert world.letters["A"] in graded(), "the other drugs are untouched"


def test_a_relative_of_the_gene_and_an_enzyme_that_can_run_its_own_reaction_are_not_levers(world):
    """A relative is the business of the backups, and an enzyme that can run the gene's own reaction is its stand-in: a drug that blocks either lowers the gene's own activity as well."""
    world.reaction("R_F", {"FAM"}, {"PF"}, {"SUB"})
    world.reaction("R_I", {"ISO"}, {"PI"}, {"SUB"})
    world.reaction("R_G", {"GENE", "ISO"}, {"SUB"}, {"PRO"})
    world.made_up.family("GENE", "FAM")
    world.blocks("FAM", "F")
    world.blocks("ISO", "G")
    assert graded() == {world.letters["A"]: "U1", world.letters["B"]: "U2", world.letters["C"]: "U2"}


def test_an_enzyme_that_shares_a_reaction_with_so_many_genes_that_it_is_a_family_and_not_a_stand_in_is_still_a_lever(world):
    """Only a reaction of twelve genes or fewer makes its genes stand-ins for one another; beyond that the reaction is a family the model lists together."""
    crowd = {f"CROWD{n}" for n in range(engine.STAND_IN_REACTION)}
    world.reaction("R_G", {"GENE", "ISO"} | crowd, {"SUB"}, {"PRO"})
    world.reaction("R_I", {"ISO"}, {"PI"}, {"SUB"})
    world.blocks("ISO", "G")
    assert world.letters["G"] in graded()


@pytest.mark.parametrize("genes, stand_in", [(engine.STAND_IN_REACTION, True), (engine.STAND_IN_REACTION + 1, False)])
def test_the_other_genes_of_a_reaction_of_twelve_are_stand_ins_and_those_of_a_reaction_of_thirteen_are_not(world, genes, stand_in):
    assert engine.STAND_IN_REACTION == 12
    world.reaction("R_G", {"GENE", "ISO"} | {f"CROWD{n}" for n in range(genes - 2)}, {"SUB"}, {"PRO"})
    world.reaction("R_I", {"ISO"}, {"PI"}, {"SUB"})
    world.blocks("ISO", "G")
    assert (world.letters["G"] not in graded()) is stand_in


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the walk may not go through
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_what_every_reaction_uses_is_not_a_compound_to_lower(world):
    """ATP is what nearly every enzyme uses, so an enzyme that makes it is upstream of everything and of nothing in particular."""
    world.called("ATPX", "ATP")
    world.reaction("R_G", {"GENE"}, {"SUB", "ATPX"}, {"PRO"})
    world.reaction("R_A", {"LA"}, {"PA"}, {"ATPX"})
    world.blocks("LA", "F")
    assert world.letters["F"] not in graded() and {"ATP", "ADP", "H2O", "NAD+"} <= engine.CURRENCY
    assert graded() == {world.letters["A"]: "U1", world.letters["B"]: "U2", world.letters["C"]: "U2"}


@pytest.mark.parametrize("fillers, hub", [(engine.HUB_REACTIONS - 2, False), (engine.HUB_REACTIONS - 1, True)])
def test_a_compound_that_more_than_sixty_reactions_use_is_a_hub_and_is_not_walked_through(world, fillers, hub):
    """P1 is in two reactions of the chain, and each filler adds it to one more: sixty is not a hub, sixty-one is."""
    for n in range(fillers):
        world.reaction(f"R_H{n}", {f"HG{n}"}, {"P1"}, {f"HOUT{n}"})
    assert engine.HUB_REACTIONS == 60
    b = world.letters["B"]
    assert (b not in graded()) is hub and world.letters["A"] in graded(), "the enzyme that makes the hub is not found through it, and the enzyme one step back is"


@pytest.mark.parametrize("producers, walked", [(engine.MOST_PRODUCING_REACTIONS, True), (engine.MOST_PRODUCING_REACTIONS + 1, False)])
def test_a_compound_that_more_than_twenty_five_reactions_make_is_not_asked_who_makes_it(world, producers, walked):
    """R_1 is one of the producers of SUB, and each filler adds one more. A compound with this many makers is made everywhere, so which of them to block says nothing."""
    assert engine.MOST_PRODUCING_REACTIONS == 25
    for n in range(producers - 1):
        world.reaction(f"R_X{n}", {f"XG{n}"}, {f"XIN{n}"}, {"SUB"})
    assert bool(graded()) is walked


def test_a_compound_the_model_has_no_identifier_for_is_not_walked_through(world):
    """The model names proteins and pools as if they were compounds (plasminogen, prothrombin), and has no chemical identifier for them: an enzyme that makes one is not a lever on anything that is made from it."""
    a, b, c = (world.letters[x] for x in "ABC")
    world.has_no_identifier("P2")
    assert graded() == {a: "U1", b: "U2"}, "C makes P2, which is no compound, so it is not reached; B makes P1, which is, and is"
    world.has_no_identifier("P1")
    clear()
    assert graded() == {a: "U1"}


def test_a_compound_that_has_a_structure_key_and_no_database_identifier_is_a_compound_all_the_same(world):
    world.has_only_a_structure_key("P1", "P2")
    assert graded() == {world.letters["A"]: "U1", world.letters["B"]: "U2", world.letters["C"]: "U2"}


def test_a_reaction_that_moves_a_compound_between_compartments_has_it_on_both_sides_and_says_nothing_about_a_supply(world):
    """The model writes a transport as the same compound, in two compartments, on both sides. T carries SUB in, and is not an enzyme that makes it."""
    world.called("SUBc", "SUB")
    world.reaction("R_T", {"T"}, {"SUBc"}, {"SUB"})
    world.blocks("T", "F")
    assert world.letters["F"] not in graded()


def test_a_substrate_the_model_has_no_identifier_for_is_where_no_walk_starts_and_no_competitor_is_looked_for(world):
    world.reaction("R_C", {"CG"}, {"SUB"}, {"OTHER"})
    world.blocks("CG", "F")
    world.has_no_identifier("SUB")
    assert graded() == {}


def test_a_compound_in_two_compartments_is_one_compound_by_its_name_and_is_known_by_any_of_its_identifiers(world):
    """The model has a species for a compound in each compartment and names them alike. The gene takes SUBc and L1 makes SUBm, and only SUBm has an identifier."""
    world.reactions.clear()
    world.reaction("R_G", {"GENE"}, {"SUBc"}, {"PRO"})
    world.reaction("R_1", {"L1"}, {"P1"}, {"SUBm"})
    world.called("SUBc", "the substrate")
    world.called("SUBm", "the substrate")
    world.has_no_identifier("SUBc")
    assert graded() == {world.letters["A"]: "U1"}


def test_a_shared_building_block_is_neither_where_a_walk_starts_nor_something_it_goes_through(world):
    """Starving the pool of a sugar donor that many pathways build from is not lowering a supply, it is lowering all of them. UDP-glucose is one that is listed."""
    assert "UDP-glucose" in engine.SHARED_BUILDING_BLOCKS and "GDP-mannose" in engine.SHARED_BUILDING_BLOCKS
    world.called("P1", "UDP-glucose")
    assert graded() == {world.letters["A"]: "U1"}, "L2 and L3 are only reached through UDP-glucose"
    world.called("SUB", "GDP-mannose")
    clear()
    assert graded() == {}


def test_a_gene_whose_reaction_has_more_than_fifteen_genes_is_read_by_its_specific_reactions_and_by_that_one_only_where_it_has_no_other(world):
    """The model lists a crowd of unrelated enzymes against a few lumped reactions, and a start from one of those would offer a drug for each of the crowd."""
    crowd = {f"CROWD{n}" for n in range(engine.MOST_GENES_IN_A_SPECIFIC_REACTION)}
    world.reaction("R_BIG", {"GENE"} | crowd, {"SUB2"}, {"PRO2"})
    world.reaction("R_L", {"LX"}, {"PX"}, {"SUB2"})
    world.blocks("LX", "F")
    assert world.letters["F"] not in graded(), "GENE has a reaction of its own that is specific, so the lumped one is not read"
    world.reactions.pop("R_G")
    clear()
    assert graded() == {world.letters["F"]: "U1"}, "with no other, the lumped reaction is the gene's"


@pytest.mark.parametrize("genes, specific", [(engine.MOST_GENES_IN_A_SPECIFIC_REACTION, True), (engine.MOST_GENES_IN_A_SPECIFIC_REACTION + 1, False)])
def test_a_reaction_of_fifteen_genes_is_specific_and_one_of_sixteen_is_lumped(world, genes, specific):
    """GENE has a specific reaction of its own, so a reaction that more than fifteen genes can run is not read, and one that fifteen can is."""
    assert engine.MOST_GENES_IN_A_SPECIFIC_REACTION == 15
    world.reaction("R_BIG", {"GENE"} | {f"CROWD{n}" for n in range(genes - 1)}, {"SUB2"}, {"PRO2"})
    world.reaction("R_L", {"LX"}, {"PX"}, {"SUB2"})
    world.blocks("LX", "F")
    assert (world.letters["F"] in graded()) is specific


def test_a_compound_the_gene_makes_in_one_of_its_reactions_and_uses_in_another_is_not_where_the_walk_starts(world):
    """A multifunctional enzyme runs SUB into MID and MID into PRO: MID is not piling up behind a block, it is an intermediate, and an enzyme that makes MID is not upstream of anything."""
    world.reactions.pop("R_G")
    world.reaction("R_G1", {"GENE"}, {"SUB"}, {"MID"})
    world.reaction("R_G2", {"GENE"}, {"MID"}, {"PRO"})
    world.reaction("R_M", {"LM"}, {"PM"}, {"MID"})
    world.blocks("LM", "F")
    assert world.letters["F"] not in graded() and world.letters["A"] in graded()


@pytest.mark.parametrize("reversible", [True, False])
def test_a_reaction_that_runs_both_ways_makes_its_substrate_as_well_as_its_product_and_one_that_runs_one_way_does_not(world, reversible):
    """LX takes SUB into WASTE. If it runs the other way it makes SUB, and blocks a supply of it; if it does not, it only competes for SUB, which is the other way a gene is reached."""
    world.reaction("R_X", {"LX"}, {"SUB"}, {"WASTE"}, reversible=reversible)
    world.blocks("LX", "F")
    assert graded()[world.letters["F"]] == ("U1" if reversible else "U3")


def test_a_walk_does_not_go_back_through_the_reaction_it_has_just_come_through(world):
    """RD runs X into SUB and ACET and runs both ways. The walk comes from SUB to X through it, and run backwards it would make X out of SUB and ACET: a step that undoes the one just taken, which would make the enzyme
    that makes ACET a lever for SUB, three steps back, though ACET is only a by-product of making SUB. The enzyme of RD itself is a lever, one step back."""
    world.reaction("R_D", {"LD"}, {"X"}, {"SUB", "ACET"}, reversible=True)
    world.reaction("R_E", {"LE"}, {"ETH"}, {"ACET"})
    world.blocks("LD", "F")
    world.blocks("LE", "G")
    found = graded()
    assert found[world.letters["F"]] == "U1" and world.letters["G"] not in found
    assert "LE" not in engine.levers("GENE")


def test_a_reaction_that_is_the_way_to_a_compound_by_one_route_and_a_way_back_to_the_gene_by_another_is_still_used(world):
    """The same reaction may be met twice in two different chains. Only going straight back through it, in the same chain, is refused: LY makes SUB from Y and, run backwards, Y from SUB; and Y is also made
    from Z by LZ, which is a way to SUB that does not use the reaction twice."""
    world.reaction("R_Y", {"LY"}, {"SUB2"}, {"Y"}, reversible=True)
    world.reaction("R_Z", {"LZ"}, {"Z"}, {"Y"})
    world.reaction("R_S2", {"LS"}, {"Y"}, {"SUB"})
    world.blocks("LZ", "F")
    assert graded()[world.letters["F"]] == "U2"


def test_a_reaction_of_the_gene_itself_is_never_a_way_to_its_substrate_even_when_it_runs_backwards(world):
    """The gene's reaction runs both ways in the model, so run backwards it makes SUB. The other genes that can run it are not twelve or fewer, so they are not stand-ins by that rule; but it is the gene's own
    reaction, and a drug that blocks one of them blocks the step that is already lost."""
    crowd = {f"CROWD{n}" for n in range(engine.STAND_IN_REACTION + 1)}
    world.reaction("R_G", {"GENE"} | crowd, {"SUB"}, {"PRO"}, reversible=True)
    world.blocks("CROWD0", "F")
    assert world.letters["F"] not in graded()


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The second way: blocking the competitor
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_drug_that_blocks_an_enzyme_that_competes_for_the_genes_substrate_is_the_third_grade(world):
    world.reaction("R_C", {"CG"}, {"SUB"}, {"OTHER"})
    world.blocks("CG", "F")
    assert graded()[world.letters["F"]] == "U3"
    assert engine.shunts("GENE")["CG"].compound == "SUB"


def test_a_competitor_that_also_makes_something_the_gene_uses_is_not_a_competitor(world):
    """The enzyme takes SUB and makes SUB2 for the same gene, as the enzyme that makes farnesyl diphosphate from isopentenyl diphosphate does for the next step: blocking it starves the gene."""
    world.reactions.pop("R_G")
    world.reaction("R_G", {"GENE"}, {"SUB", "SUB2"}, {"PRO"})
    world.has_no_identifier("SUB2")
    world.reaction("R_C1", {"CG1"}, {"SUB"}, {"OTHER1"})
    world.reaction("R_C2", {"CG2"}, {"SUB"}, {"OTHER2"})
    world.reaction("R_C2b", {"CG2"}, {"Z"}, {"SUB2"})
    world.blocks("CG1", "F")
    world.blocks("CG2", "G")
    assert graded()[world.letters["F"]] == "U3" and world.letters["G"] not in graded()


@pytest.mark.parametrize("others, taken", [(engine.MOST_CONSUMING_REACTIONS - 2, True), (engine.MOST_CONSUMING_REACTIONS - 1, False)])
def test_a_substrate_that_more_than_twelve_reactions_take_is_not_one_to_find_a_competitor_for(world, others, taken):
    """R_G and R_C are two of the consumers of SUB, and each filler adds one more."""
    assert engine.MOST_CONSUMING_REACTIONS == 12
    world.reaction("R_C", {"CG"}, {"SUB"}, {"OTHER"})
    world.blocks("CG", "F")
    for n in range(others):
        world.reaction(f"R_S{n}", {f"SG{n}"}, {"SUB"}, {f"SOUT{n}"})
    assert (world.letters["F"] in graded()) is taken


def test_a_reaction_that_runs_both_ways_is_one_more_that_can_take_the_compound_up_and_is_never_a_competitor_for_it(world):
    """Twelve reactions take SUB up: R_G, R_C and ten more. A thirteenth that runs both ways makes SUB when it runs forwards and takes it up when it runs backwards, so it makes SUB a compound that more than twelve
    reactions can take up, and no competitor is looked for. The enzyme of that reaction is a lever and not a competitor: it makes SUB."""
    assert engine.MOST_CONSUMING_REACTIONS == 12
    world.reaction("R_C", {"CG"}, {"SUB"}, {"OTHER"})
    world.blocks("CG", "F")
    for n in range(engine.MOST_CONSUMING_REACTIONS - 2):
        world.reaction(f"R_S{n}", {f"SG{n}"}, {"SUB"}, {f"SOUT{n}"})
    assert world.letters["F"] in graded()
    world.reaction("R_Y", {"YG"}, {"Y"}, {"SUB"}, reversible=True)
    world.blocks("YG", "G")
    clear()     # the model is read once and kept, so the one with the thirteenth reaction has to be read again
    found = graded()
    assert world.letters["F"] not in found
    assert found[world.letters["G"]] == "U1" and "YG" not in engine.shunts("GENE")


def test_a_competitor_for_two_substrates_is_named_by_the_first_of_them(world):
    """The compounds are taken in the order of their names, and the first one found is the one the sentence says."""
    world.reactions.pop("R_G")
    world.reaction("R_G", {"GENE"}, {"SUB", "SUB2"}, {"PRO"})
    world.reaction("R_C2", {"CG"}, {"SUB2"}, {"OTHER2"})
    world.reaction("R_C1", {"CG"}, {"SUB"}, {"OTHER1"})
    world.blocks("CG", "F")
    rival = engine.shunts("GENE")["CG"]
    assert (rival.compound, rival.reaction) == ("SUB", "R_C1")


def test_the_fewer_genes_that_run_the_competitors_reaction_the_stronger_the_lead(world):
    world.reaction("R_C", {"CG"}, {"SUB"}, {"OTHER"})
    world.reaction("R_D", {"DG1", "DG2", "DG3"}, {"SUB"}, {"OTHER2"})
    world.blocks("CG", "F")
    world.blocks("DG1", "G")
    by_strength = {c.item: c.strength for c in engine.for_gene("GENE")}
    assert by_strength[world.letters["F"]] > by_strength[world.letters["G"]] > 0, "F blocks the only gene of its reaction, G one of three"


@pytest.mark.parametrize("crowded, alone", [("R_C1", "R_C2"), ("R_C2", "R_C1")])
def test_a_competitor_in_two_reactions_that_take_the_substrate_is_read_through_the_one_that_fewer_genes_can_run_whatever_the_reactions_are_called(world, crowded, alone):
    world.reaction(crowded, {"CG", "CG2", "CG3"}, {"SUB"}, {"OTHER1"})
    world.reaction(alone, {"CG"}, {"SUB"}, {"OTHER2"})
    world.blocks("CG", "F")
    rival = engine.shunts("GENE")["CG"]
    assert (rival.reaction, rival.genes_in_reaction) == (alone, 1)


def test_a_competitor_for_two_substrates_is_read_through_the_reaction_that_fewer_genes_can_run_even_for_the_later_substrate(world):
    world.reactions.pop("R_G")
    world.reaction("R_G", {"GENE"}, {"SUB", "SUB2"}, {"PRO"})
    world.reaction("R_C1", {"CG", "CG2", "CG3"}, {"SUB"}, {"OTHER1"})
    world.reaction("R_C2", {"CG"}, {"SUB2"}, {"OTHER2"})
    world.blocks("CG", "F")
    rival = engine.shunts("GENE")["CG"]
    assert (rival.compound, rival.reaction, rival.genes_in_reaction) == ("SUB2", "R_C2", 1)


def test_a_relative_of_the_gene_is_not_a_competitor(world):
    world.reaction("R_C", {"CG"}, {"SUB"}, {"OTHER"})
    world.blocks("CG", "F")
    world.made_up.family("GENE", "CG")
    assert world.letters["F"] not in graded()


def test_the_competitor_is_not_stopped_by_a_shared_building_block_as_the_walk_is(world):
    """Where the substrate is a sugar donor the walk does not start, but a competitor for it is a different hypothesis: more of the donor stays for the gene."""
    world.called("SUB", "GDP-mannose")
    world.reaction("R_C", {"CG"}, {"SUB"}, {"OTHER"})
    world.blocks("CG", "F")
    assert graded() == {world.letters["F"]: "U3"}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What a lead is
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_drug_that_is_a_lead_in_two_ways_is_kept_in_the_better_grade(world):
    """A also blocks L2, so it is a lead for being two steps back as well as one: it stays the first grade, once."""
    world.blocks("L2", "A")
    leads = engine.for_gene("GENE")
    assert [c.grade for c in leads if c.item == world.letters["A"]] == ["U1"]


def test_a_drug_that_is_a_lead_through_two_enzymes_of_one_grade_is_kept_at_the_stronger_and_not_the_first_found(world):
    """F blocks LX, one of three genes that run a reaction, and LY, alone in its own: both are one step back. The reaction of LX is met first, and the lead is as strong as the one of a drug that blocks LY alone."""
    world.reaction("R_X1", {"LX", "LX2", "LX3"}, {"PX"}, {"SUB"})
    world.reaction("R_X2", {"LY"}, {"PY"}, {"SUB"})
    world.blocks("LX", "F")
    world.blocks("LY", "F")
    world.blocks("LY", "G")
    world.blocks("LX", "H")
    by_strength = {c.item: c.strength for c in engine.for_gene("GENE")}
    f, g, h = (world.letters[x] for x in "FGH")
    assert by_strength[f] == by_strength[g] > by_strength[h] > 0


def one_lever_for_each_of_thirty_one_substrates(world, weak_first: bool) -> list[str]:
    """Thirty-one enzymes one step back, one for each of the thirty-one substrates of the gene's reaction (a compound that more than twenty-five reactions make is not asked), each with a drug of its own.
    When `weak_first`, the first of them, by item, shares its reaction with two other genes and so is weaker than the rest. The enzymes of the fixture's chain are taken out, or their drugs would be leads of the first grade too."""
    items = world.made_up.items[:engine.MOST_PER_GRADE + 1]
    for rid in ("R_1", "R_2", "R_3", "R_4"):
        world.reactions.pop(rid)
    world.reaction("R_G", {"GENE"}, {"SUB"} | {f"SN{n}" for n in range(len(items))}, {"PRO"})
    for n, item in enumerate(items):
        world.reaction(f"R_N{n}", {f"LN{n}"} | ({"LX", "LY"} if weak_first and n == 0 else set()), {f"PN{n}"}, {f"SN{n}"})
        world.made_up.drug(f"LN{n}", item, "INHIBITOR")
    return items


def test_a_gene_keeps_the_thirty_strongest_leads_of_a_grade_and_drops_the_weakest(world):
    items = one_lever_for_each_of_thirty_one_substrates(world, weak_first=True)
    kept = [c for c in engine.for_gene("GENE") if c.grade == "U1" and c.item in items]
    assert engine.MOST_PER_GRADE == 30 and len(kept) == 30
    assert sorted(c.item for c in kept) == sorted(items)[1:], "the first by item is the weakest, so it is the one that goes, and not the last"


def test_where_thirty_one_leads_are_equally_strong_the_ties_are_settled_by_the_item_and_not_by_the_order_of_anything(world):
    items = one_lever_for_each_of_thirty_one_substrates(world, weak_first=False)
    kept = [c for c in engine.for_gene("GENE") if c.grade == "U1" and c.item in items]
    assert len(kept) == 30 and sorted(c.item for c in kept) == sorted(items)[:30]


def test_every_lead_names_the_drug_the_enzyme_and_the_way_the_enzyme_is_connected_to_the_gene_and_says_what_it_assumes(world):
    """L1 makes SUB. L2 makes P1, which is turned into SUB. L3 makes P2, which is turned into P1, which is turned into SUB."""
    world.called("P1", "one step back")
    world.called("P2", "two steps back")
    world.called("SUB", "the substrate")
    by_item = {c.item: c for c in engine.for_gene("GENE")}
    a, b, c = (by_item[world.letters[x]] for x in "ABC")
    for lead, lever in ((a, "L1"), (b, "L2"), (c, "L3")):
        assert pharm.name(lead.item) in lead.because and lead.because.index(lever) < lead.because.index("the substrate") < lead.because.index("GENE", lead.because.index("the substrate"))
    assert a.because.index("L1") < a.because.index("the substrate") and "one step back" not in a.because
    assert b.because.index("L2") < b.because.index("one step back") < b.because.index("the substrate") and "two steps back" not in b.because
    assert c.because.index("L3") < c.because.index("two steps back") < c.because.index("one step back") < c.because.index("the substrate")
    for lead in (a, b, c):
        assert "piles up" in lead.because and "shortage" in lead.because, "the assumption is part of what is said: it helps only where the harm is the build-up of the substrate"
    assert (a.via, b.via, c.via) == ("L1", "L2", "L3")


def test_what_the_register_reads_is_what_the_drug_is_recorded_as_doing_to_the_enzyme_and_none_of_the_path(world):
    """The register matches the names of drugs and enzymes against known harms (lithium and IMPA1 for a gene of the GPI anchor), and must not match the names of compounds on the way."""
    world.called("P1", "one step back")
    lead = next(c for c in engine.for_gene("GENE") if c.item == world.letters["B"])
    assert lead.claim == f"{pharm.name(world.letters['B'])} is recorded as lowering or blocking L2 (inhibitor of L2)"
    assert "one step back" not in lead.claim and "GENE" not in lead.claim


def test_a_lead_says_it_lowers_a_supply_unless_it_is_the_third_grade_and_none_says_it_gives_a_product(world):
    world.reaction("R_C", {"CG"}, {"SUB"}, {"OTHER"})
    world.blocks("CG", "F")
    for lead in engine.for_gene("GENE"):
        assert lead.method == "upstream" and lead.track == DRUG and not lead.supplies_a_product
        assert lead.lowers_a_supply is (lead.grade != "U3"), lead
        assert lead.chebi_ids == frozenset() and lead.metal_element == ""


def test_a_gene_the_model_does_not_know_has_no_lead_and_is_not_reached_and_a_gene_with_a_lead_is(world):
    assert engine.for_gene("NOBODY") == [] and "NOBODY" not in engine.reachable_genes()
    assert engine.reachable_genes() == {"GENE", "L1", "L2", "L3"}, "L4 has nothing upstream, and the others have an enzyme upstream with a drug on it"
    assert engine.for_all(["GENE", "NOBODY"]) == engine.for_gene("GENE")


def test_the_nominate_path_judges_every_reason_and_credits_the_lead_to_this_method(world):
    """Through the one path that everything a reader sees comes through: the lead is shown, in the method's grade, with what it lowers marked."""
    shown = [n for n in nominate.nominate("GENE", methods=(engine,)) if n.shown]
    assert {n.candidate.item: n.grade for n in shown} == {world.letters["A"]: "U1", world.letters["B"]: "U2", world.letters["C"]: "U2"}
    assert all(n.candidate.bin.startswith("upstream/") for n in shown)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The real model and the real drug records
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def everywhere():
    """Every gene the model has a reaction for: what the method says about it and the levers it found, computed once."""
    clear()
    out = {gene: (engine.for_gene(gene), engine.levers(gene)) for gene in sorted(humangem.read().gene_reactions)}
    yield out
    clear()


def names_in(model: humangem.Model, species) -> set[str]:
    return {model.metabolite_name[s] for s in species}


def test_on_the_real_model_the_textbook_substrate_reductions_are_found(everywhere):
    """Alkaptonuria: homogentisate piles up behind the lost step and nitisinone blocks the enzyme just before it. Gaucher disease: glucosylceramide piles up and the inhibitors of its synthase lower it."""
    def one(gene: str, lever: str):
        return {library.items(DRUG)[c.item].name.lower(): c.grade for c in everywhere[gene][0] if c.via == lever}

    assert one("HGD", "HPD").get("nitisinone") == "U1"
    gaucher = one("GBA1", "UGCG")
    assert gaucher and set(gaucher.values()) == {"U1"} and {"eliglustat", "miglustat"} <= set(gaucher)


def test_on_the_real_model_no_lead_goes_through_a_protein_that_the_model_names_as_if_it_were_a_compound(everywhere):
    """Version 4 to 6 offered a thrombin inhibitor for phenylketonuria through plasminogen and prothrombin, which the model has no chemical identifier for."""
    model = humangem.read()
    identified = {model.metabolite_name[s] for s in model.metabolite_name if s in model.metabolite_chebi or s in model.metabolite_inchi}
    assert "plasminogen" not in identified and "prothrombin" not in identified
    for gene, (_leads, levers) in everywhere.items():
        for lever in levers.values():
            assert set(lever.chain) <= identified, (gene, lever)
    assert not any("plasminogen" in c.because or "prothrombin" in c.because for leads, _ in everywhere.values() for c in leads)
    assert not {pharm.name(c.item).lower() for c in everywhere["PAH"][0]} & {"dabigatran", "argatroban", "dabigatran etexilate", "bivalirudin"}


def test_every_lead_on_the_real_model_is_a_path_that_exists_in_it(everywhere):
    """A second reading that shares no code with the method. For every lever of every gene: the enzyme runs a reaction that makes the first compound of the chain, each compound of the chain is turned into the next
    by some reaction of the model, and the last is taken in by a reaction of the gene's own; the chain is as long as the steps say and no longer than the method goes."""
    model = humangem.read()
    becomes: set[tuple[str, str]] = set()
    for reaction in model.reactions.values():
        for s in names_in(model, reaction.substrates):
            for p in names_in(model, reaction.products):
                becomes.add((s, p))
                if reaction.reversible:
                    becomes.add((p, s))
    checked = 0
    for gene, (_leads, levers) in everywhere.items():
        own = [model.reactions[r] for r in model.gene_reactions[gene]]
        for lever in levers.values():
            reaction = model.reactions[lever.reaction]
            assert lever.gene in reaction.genes and lever.gene != gene and lever.reaction not in model.gene_reactions[gene]
            makes = names_in(model, reaction.products) | (names_in(model, reaction.substrates) if reaction.reversible else set())
            assert lever.chain[0] in makes, (gene, lever)
            assert all((earlier, later) in becomes for earlier, later in zip(lever.chain, lever.chain[1:])), (gene, lever)
            assert any(lever.chain[-1] in names_in(model, r.substrates) for r in own), (gene, lever)
            assert 1 <= lever.steps == len(lever.chain) <= engine.MOST_STEPS and lever.genes_in_reaction == len(reaction.genes)
            checked += 1
    assert checked > 1000, "the second reading has something to check"


def test_on_the_real_model_a_lead_is_a_drug_recorded_as_lowering_the_enzyme_and_not_a_drug_recorded_as_lowering_the_gene(everywhere):
    records = pharm.records()
    for gene, (leads, levers) in everywhere.items():
        own_lowering = {r.item for r in records.get(gene, ()) if r.lowers}
        for lead in leads:
            assert lead.item not in own_lowering, (gene, lead.item)
            if lead.grade != "U3":
                assert any(r.item == lead.item and r.lowers for r in records[lead.via]) and lead.via in levers
            else:
                assert lead.via in engine.shunts(gene) and any(r.item == lead.item and r.lowers for r in records[lead.via])


def test_on_the_real_model_a_gene_that_gains_function_has_no_lead_and_every_lead_has_a_gene_the_model_knows(everywhere):
    gain = {gene for gene, direction in pharm.directions().items() if direction == "GoF"}
    assert gain & set(everywhere), "the model has genes of this direction, so the test has something to check"
    assert not [gene for gene in gain & set(everywhere) if everywhere[gene][0]]
    assert engine.reachable_genes() == {gene for gene, (leads, _l) in everywhere.items() if leads}


def test_on_the_real_model_the_leads_of_a_gene_are_graded_by_steps_and_capped_by_grade(everywhere):
    for gene, (leads, levers) in everywhere.items():
        for grade in engine.GRADES:
            assert sum(1 for c in leads if c.grade == grade) <= engine.MOST_PER_GRADE
        assert len({c.item for c in leads}) == len(leads), f"{gene}: a drug is one lead, in its best grade"
        for lead in leads:
            if lead.grade != "U3":
                best = min(levers[v].steps for v in levers if any(r.item == lead.item and r.lowers for r in pharm.records().get(v, ())))
                assert lead.grade == ("U1" if best == 1 else "U2"), (gene, lead.item)


def places_the_cap_leaves_empty(genes: list[str]) -> tuple[int, int]:
    """For genes: how many places a cap applied after the register would fill, and how many of those the cap applied before it leaves empty (chemotherapy and withdrawn drugs held them, and the register removed them)."""
    def shown(gene: str) -> Counter:
        return Counter(n.candidate.grade for n in nominate.nominate(gene, methods=[engine]) if n.shown)

    empty = filled = 0
    for gene in genes:
        with_the_cap = shown(gene)
        with mock.patch.object(engine, "MOST_PER_GRADE", 10 ** 9):
            without = shown(gene)
        for grade in engine.GRADES:
            places = min(engine.MOST_PER_GRADE, without.get(grade, 0))
            empty += places - with_the_cap.get(grade, 0)
            filled += places
    return empty, filled


def test_the_thirty_are_chosen_before_the_register_and_that_leaves_no_place_empty_for_the_genes_that_are_shown_or_scored(everywhere):
    """What the docstring of the method says of the cap, measured. The register removes chemotherapy and withdrawn drugs after the thirty are chosen, so a gene can show fewer than thirty in a grade."""
    key, _popularity = score.answer_key(score.BY_NAME["development"])
    development = sorted(set(key.genes(DRUG)) | set(key.genes(library.NUTRIENT)))
    cdg = sorted(universe.cdg_genes())
    assert places_the_cap_leaves_empty(cdg) == (0, 41) and places_the_cap_leaves_empty(development) == (0, 214)
    limit, reached = engine.MOST_PER_GRADE, sorted(engine.reachable_genes())
    with mock.patch.object(engine, "MOST_PER_GRADE", 10 ** 9):
        cut = [gene for gene in reached if any(n > limit for n in Counter(c.grade for c in engine.for_gene(gene)).values())]
    assert (len(reached), len(cut)) == (1079, 40) and not set(cut) & (set(cdg) | set(development))
    assert places_the_cap_leaves_empty(cut) == (54, 1338)
    source = inspect.getsource(engine)
    assert "40 of the 1,079 genes that have a lead" in source and "54 of 1,338 places empty" in source


# The compounds of glycolysis, the citric acid cycle and the pentose phosphate pathway, as the model names them (two of the textbook ones, 6-phosphogluconate and xylulose 5-phosphate, are under other names).
CENTRAL_COMPOUNDS = frozenset({
    "fructose-1,6-bisphosphate", "DHAP", "D-glyceraldehyde 3-phosphate", "2-phospho-D-glycerate", "3-phospho-D-glycerate", "PEP",
    "citrate", "isocitrate", "OAA", "malate", "fumarate", "succinate", "succinyl-CoA",
    "erythrose-4-phosphate", "ribose-5-phosphate", "ribulose-5-phosphate", "sedoheptulose-7-phosphate",
})


def test_the_leads_that_run_through_the_compounds_of_central_metabolism_are_known_treatments_about_as_often_as_the_others(everywhere):
    """What the docstring of the method says of them, measured: no reason in the data to treat them differently, so no list of them is written."""
    key, _popularity = score.answer_key(score.BY_NAME["development"])
    known: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for track in (library.DRUG, library.NUTRIENT):
        for gene, items in key.by_gene(track).items():
            known[gene] |= {(track, item) for item in items}
    leads, known_ones = Counter(), Counter()
    for gene in sorted(known):
        found, levers = everywhere.get(gene, ([], {}))     # a gene the model has no reaction for has no lead
        for lead in found:
            if lead.grade != "U3":
                central = any(compound in CENTRAL_COMPOUNDS for compound in levers[lead.via].chain)
                leads[central] += 1
                known_ones[central] += (lead.track, lead.item) in known[gene]
    assert (leads[True], known_ones[True], leads[False], known_ones[False]) == (19, 1, 212, 3)
    assert "known treatments in 1 of 19 cases, against 3 of 212" in inspect.getsource(engine).replace("\n", " ")


def test_the_list_of_shared_building_blocks_takes_almost_nothing_from_the_genes_a_benchmark_scores_and_nearly_half_from_the_cdg_genes(everywhere, monkeypatch):
    """The list was written in version 6 after reading false leads for CDG genes, and what it does to the genes that a benchmark scores is stated in the method and held to the tables here: of the 269 leads
    for the genes of the development list that have a known treatment it takes away 4, none of them a known treatment (they are drugs for two enzymes of the hexose phosphates, FBP1 and HK1); of the
    110 for the 198 CDG genes it takes away 52. So the base rate of this method is not measured on the list, and what the list changes is what a reader sees for the CDG genes."""
    key, _popularity = score.answer_key(score.BY_NAME["development"])
    known: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for track in (library.DRUG, library.NUTRIENT):
        for gene, items in key.by_gene(track).items():
            known[gene] |= {(track, item) for item in items}

    def counts(genes):
        return {(g, c.item) for g in genes for c in engine.for_gene(g)}

    development, cdg = sorted(known), sorted(universe.cdg_genes())
    with_list = counts(development), counts(cdg)
    monkeypatch.setattr(engine, "SHARED_BUILDING_BLOCKS", frozenset())
    clear()
    without = counts(development), counts(cdg)
    clear()
    taken_from_development = without[0] - with_list[0]
    taken_from_cdg = without[1] - with_list[1]
    assert with_list[0] <= without[0] and with_list[1] <= without[1], "a list that only takes away"
    assert (len(taken_from_development), len(without[0])) == (4, 269) and (len(taken_from_cdg), len(without[1])) == (52, 110)
    assert not [1 for gene, item in taken_from_development if library.one_track(DRUG, item) in known[gene]]
