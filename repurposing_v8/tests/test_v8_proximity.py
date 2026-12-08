"""Network proximity: a drug whose protein is near the broken one, with the direction judged where the network records signs and flagged where it does not.

The reasoning is worked out on paper first. Along a path of signed edges the signs multiply. For a path that ends at the gene, a drug on the first protein moves the gene by the sign of the path times what the drug
does to its protein; for a path that starts at the gene, a corrected gene would have moved the last protein by the sign of the path. Both come to one rule, checked below in every case: the drug must raise its
protein when the disease's need (plus for a loss, minus for a gain) times the sign of the path is plus, and lower it when it is minus.
"""
from __future__ import annotations

import pytest

from rp8 import library, pharmacology as pharm, resources
from rp8.engines import proximity

DRUG = library.DRUG


@pytest.fixture
def world(made_up):
    """G with a loss of function and nothing else. Each test draws the paths it needs. Items A to P are drugs, one for each protein and action the tests use."""
    made_up.letters = dict(zip("ABCDEFGHIJKLMNOP", made_up.items[:16]))
    made_up.directions.update({"G": "LoF", "H": "GoF", "MIXED": "mixed", "NONE": "unresolved"})
    return made_up


def graded(gene: str) -> dict[str, str]:
    return {c.item: c.grade for c in proximity.for_gene(gene)}


def two_ways(world, protein: str, up: str, down: str) -> None:
    """A drug that raises the protein, `up`, and one that lowers it, `down`."""
    world.drug(protein, world.letters[up], "AGONIST")
    world.drug(protein, world.letters[down], "ANTAGONIST")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The sign of a path, in each of its cases
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("direction,first,second,raise_it", [
    ("LoF", 1, 1, True),       # T switches on M, M switches on G: raising T raises G, which a lost gene needs
    ("LoF", -1, 1, False),     # T switches off M, M switches on G: lowering T raises G
    ("LoF", 1, -1, False),     # T switches on M, M switches off G: lowering T raises G
    ("LoF", -1, -1, True),     # two minus signs make a plus
    ("GoF", 1, 1, False),      # an overactive gene needs less: lowering T lowers G
    ("GoF", -1, 1, True),
    ("GoF", 1, -1, True),
    ("GoF", -1, -1, False),
])
def test_a_path_that_ends_at_the_gene_asks_for_the_drug_that_moves_the_gene_the_way_the_disease_needs(world, direction, first, second, raise_it):
    world.directions["G"] = direction
    world.edge("T", "M", first)
    world.edge("M", "G", second)
    two_ways(world, "T", "A", "B")
    found = graded("G")
    assert found == {world.letters["A" if raise_it else "B"]: "N1"}, (direction, first, second, found)


@pytest.mark.parametrize("direction,first,second,raise_it", [
    ("LoF", 1, 1, True),       # G switches on M, M switches on T: a lost G lets T fall, so raise T
    ("LoF", -1, 1, False),     # G switches off M, M switches on T: a lost G lets M rise and T with it, so lower T
    ("LoF", 1, -1, False),
    ("LoF", -1, -1, True),
    ("GoF", 1, 1, False),      # an overactive G pushes T up, so lower T
    ("GoF", -1, 1, True),
    ("GoF", 1, -1, True),
    ("GoF", -1, -1, False),
])
def test_a_path_that_starts_at_the_gene_asks_for_the_drug_that_does_what_a_corrected_gene_would_have_done(world, direction, first, second, raise_it):
    world.directions["G"] = direction
    world.edge("G", "M", first)
    world.edge("M", "T", second)
    two_ways(world, "T", "A", "B")
    found = graded("G")
    assert found == {world.letters["A" if raise_it else "B"]: "N1"}, (direction, first, second, found)


def test_a_path_of_three_steps_is_the_second_grade(world):
    world.edge("T", "M1", 1)
    world.edge("M1", "M2", 1)
    world.edge("M2", "G", 1)
    two_ways(world, "T", "A", "B")
    assert graded("G") == {world.letters["A"]: "N2"}


def test_a_path_of_four_steps_is_not_followed(world):
    world.edge("T", "M1", 1)
    world.edge("M1", "M2", 1)
    world.edge("M2", "M3", 1)
    world.edge("M3", "G", 1)
    two_ways(world, "T", "A", "B")
    assert graded("G") == {}


def test_a_protein_one_step_from_the_gene_is_left_to_the_methods_that_use_one_step_even_when_a_longer_path_reaches_it(world):
    world.edge("T", "G", 1)
    world.edge("T", "M", 1)
    world.edge("M", "G", 1)
    two_ways(world, "T", "A", "B")
    assert graded("G") == {}, "T acts on G directly, so `target` and `suppressor` have it"


def test_a_protein_reached_by_paths_of_both_signs_at_its_shortest_length_is_not_a_lead(world):
    world.edge("T", "M1", 1)
    world.edge("M1", "G", 1)
    world.edge("T", "M2", 1)
    world.edge("M2", "G", -1)
    two_ways(world, "T", "A", "B")
    assert graded("G") == {}, "the network says T moves G both ways"


def test_a_shorter_path_settles_a_protein_that_a_longer_path_of_the_other_sign_would_contradict(world):
    world.edge("T", "M", 1)
    world.edge("M", "G", 1)
    world.edge("T", "N1", 1)
    world.edge("N1", "N2", 1)
    world.edge("N2", "G", -1)
    two_ways(world, "T", "A", "B")
    assert graded("G") == {world.letters["A"]: "N1"}


def test_a_longer_path_that_cannot_decide_does_not_cancel_a_shorter_path_that_can(world):
    """T reaches G in two steps by one path, from the side that acts on G. From the side that G acts on it is three steps away by two paths of opposite signs. The shortest length counts, from either side,
    so the two-step path settles it and the three-step ambiguity is not asked about."""
    world.edge("T", "M", 1)
    world.edge("M", "G", 1)
    world.edge("G", "R1", 1)
    world.edge("G", "R2", 1)
    world.edge("R1", "S", 1)
    world.edge("R2", "S", -1)
    world.edge("S", "T", 1)
    two_ways(world, "T", "A", "B")
    assert graded("G") == {world.letters["A"]: "N1"}
    assert proximity._what_a_drug_must_do("G", "LoF")["T"][:2] == (2, 1)


def test_paths_of_opposite_signs_at_the_same_length_from_the_two_sides_are_not_a_lead(world):
    world.edge("T", "M", 1)
    world.edge("M", "G", 1)                    # raising T raises G: a drug that raises T helps a loss
    world.edge("G", "R", 1)
    world.edge("R", "T", -1)                   # G switches T off in two steps through R: the other side says a drug that lowers T helps
    two_ways(world, "T", "A", "B")
    assert graded("G") == {}, "the two sides disagree at the same length"


def test_a_gene_that_is_itself_a_hub_of_the_curated_pathway_gets_no_signed_path(world):
    for n in range(pharm.MAX_DEGREE + 1):
        world.edge("G", f"OTHER{n}", 1)
    world.edge("T", "M", 1)
    world.edge("M", "G", 1)
    two_ways(world, "T", "A", "B")
    assert graded("G") == {}
    assert proximity._signed_reach("G", True) == {} and proximity._signed_reach("G", False) == {}


def test_a_drug_that_works_the_wrong_way_on_the_genes_own_protein_is_not_offered_through_the_neighbourhood_either(world):
    world.binds("G", "P", 800)
    world.drug("P", world.letters["A"], "MODULATOR")
    world.drug("G", world.letters["A"], "INHIBITOR")            # blocks G itself, which a lost gene cannot afford
    world.drug("P", world.letters["B"], "MODULATOR")
    assert graded("G") == {world.letters["B"]: "N3"}
    world.directions["G"] = "mixed"                             # where the direction depends on the variant nothing is known to be the wrong way
    assert graded("G") == {world.letters["A"]: "N3", world.letters["B"]: "N3"}


def test_a_path_through_a_hub_or_ending_at_one_is_not_followed(world):
    for n in range(pharm.MAX_DEGREE + 1):
        world.edge("CROWD", f"OTHER{n}", 1)
    world.edge("T", "CROWD", 1)
    world.edge("CROWD", "G", 1)
    two_ways(world, "T", "A", "B")
    world.edge("G", "M", 1)
    world.edge("M", "CROWD", 1)
    world.drug("CROWD", world.letters["C"], "AGONIST")
    assert graded("G") == {}, "a hub on the path, or a hub at the end of it, says nothing about this gene"


def test_a_path_never_returns_to_a_protein_it_has_already_been_through(world):
    world.edge("G", "M", 1)
    world.edge("M", "G", 1)
    two_ways(world, "G", "A", "B")
    two_ways(world, "M", "C", "D")
    assert graded("G") == {}, "M is one step away, and G is the gene itself"
    for forward in (True, False):
        assert "G" not in proximity._signed_reach("G", forward), "G to M and back to G is a loop and is not a path to anywhere"


def test_the_drug_that_acts_on_the_genes_own_protein_the_wrong_way_round_is_not_offered_through_a_path(world):
    world.edge("T", "M", 1)
    world.edge("M", "G", 1)
    world.drug("T", world.letters["A"], "AGONIST")
    world.drug("G", world.letters["A"], "ANTAGONIST")
    assert graded("G") == {}, "A raises T, which would raise G, but it also blocks G itself"


def test_a_protein_in_the_genes_complex_or_family_is_left_to_the_methods_that_own_it_even_two_steps_away(world):
    world.edge("MATE", "M1", 1)
    world.edge("M1", "G", 1)
    world.complex("G", "MATE")
    two_ways(world, "MATE", "A", "B")
    world.edge("COUSIN", "M2", 1)
    world.edge("M2", "G", 1)
    world.family("G", "COUSIN")
    two_ways(world, "COUSIN", "C", "D")
    world.edge("STRANGER", "M3", 1)
    world.edge("M3", "G", 1)
    two_ways(world, "STRANGER", "E", "F")
    assert graded("G") == {world.letters["E"]: "N1"}


def test_a_gene_whose_direction_depends_on_the_variant_gets_no_signed_lead(world):
    world.edge("T", "M", 1)
    world.edge("M", "MIXED", 1)
    two_ways(world, "T", "A", "B")
    assert graded("MIXED") == {}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The unsigned neighbourhood
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_drug_on_a_protein_that_binds_the_gene_strongly_is_a_lead_of_the_last_grade_whatever_the_drug_does(world):
    world.binds("G", "P", 800)
    world.drug("P", world.letters["A"], "MODULATOR")
    world.drug("P", world.letters["B"], "ANTAGONIST")
    world.drug("P", world.letters["C"], "AGONIST")
    assert graded("G") == {world.letters["A"]: "N3", world.letters["B"]: "N3", world.letters["C"]: "N3"}, "a lead with no direction is the point of the grade, and it says so"
    lead = next(c for c in proximity.for_gene("G") if c.item == world.letters["B"])
    assert "direction is not judged" in lead.because and "may help or harm" in lead.because


def test_an_interaction_below_the_strong_score_is_not_used_and_a_protein_two_steps_away_is_if_both_steps_are_strong(world):
    world.binds("G", "WEAK", 650)
    world.drug("WEAK", world.letters["A"], "AGONIST")
    world.binds("G", "M", 750)
    world.binds("M", "FAR", 750)
    world.drug("FAR", world.letters["B"], "AGONIST")
    world.binds("M", "WEAKER", 650)
    world.drug("WEAKER", world.letters["C"], "AGONIST")
    assert graded("G") == {world.letters["B"]: "N3"}


def test_a_closer_protein_gives_a_stronger_lead_than_a_farther_one(world):
    world.binds("G", "NEAR", 800)
    world.drug("NEAR", world.letters["A"], "AGONIST")
    world.binds("G", "M", 800)
    world.binds("M", "FAR", 800)
    world.drug("FAR", world.letters["B"], "AGONIST")
    near, far = (next(c for c in proximity.for_gene("G") if c.item == world.letters[x]) for x in "AB")
    assert near.strength > far.strength


def test_the_unsigned_grade_applies_to_every_gene_and_leaves_out_the_complex_the_family_and_hubs(world):
    for gene in ("MIXED", "NONE", "G"):
        world.binds(gene, "P", 800)
    world.drug("P", world.letters["A"], "MODULATOR")
    assert graded("MIXED") == {world.letters["A"]: "N3"} and graded("NONE") == {world.letters["A"]: "N3"}
    world.binds("G", "MATE", 900)
    world.drug("MATE", world.letters["B"], "MODULATOR")
    world.complex("G", "MATE")
    world.binds("G", "COUSIN", 900)
    world.drug("COUSIN", world.letters["C"], "MODULATOR")
    world.family("G", "COUSIN")
    world.binds("G", "CROWD", 900)
    world.drug("CROWD", world.letters["D"], "MODULATOR")
    world.hubs.add("CROWD")
    assert graded("G") == {world.letters["A"]: "N3"}


def test_a_drug_reached_by_a_signed_path_and_by_the_neighbourhood_is_one_lead_at_the_better_grade(world):
    world.edge("T", "M", 1)
    world.edge("M", "G", 1)
    world.drug("T", world.letters["A"], "AGONIST")
    world.binds("G", "T", 900)
    leads = [c for c in proximity.for_gene("G") if c.item == world.letters["A"]]
    assert len(leads) == 1 and leads[0].grade == "N1"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# How many, in what order, and what is said
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_only_the_strongest_thirty_leads_of_a_grade_are_kept(world):
    for k in range(5):                              # five proteins in between, so that neither G nor any of them is a hub
        world.edge(f"M{k}", "G", 1)
    for n in range(40):
        protein = f"T{n:02d}"
        world.edge(protein, f"M{n % 5}", 1, effort=2 + n % 4)
        world.drug(protein, world.items[20 + n], "AGONIST")
    first = [c for c in proximity.for_gene("G") if c.grade == "N1"]
    assert len(first) == proximity.MOST_PER_GRADE == 30
    assert {c.via for c in first} == {f"T{n:02d}" for n in range(40) if n % 4 != 0}, "the ten leads through the weakest edges (a curation effort of 2) are the ten that go"
    assert first == sorted(first, key=lambda c: (-c.strength, c.item)), "strongest first, ties settled by the item, so nothing depends on the order of a dictionary"
    assert first == [c for c in proximity.for_gene("G") if c.grade == "N1"], "the same leads in the same order every time"


def test_a_lead_says_the_gene_the_steps_the_drug_and_the_recorded_mechanism(world):
    world.edge("T", "M", 1)
    world.edge("M", "G", 1)
    two_ways(world, "T", "A", "B")
    lead = proximity.for_gene("G")[0]
    assert lead.via == "T" and "T is 2 steps from G" in lead.because and "agonist of T" in lead.because
    assert library.items(DRUG)[world.letters["A"]].name in lead.because


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it declares, and what the real records give
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_method_declares_its_grades_where_its_inputs_come_from_and_that_it_can_be_tested():
    assert proximity.METHOD == "proximity" and proximity.CAN_BE_TESTED
    assert set(proximity.MEANING) == set(proximity.GRADES) == {"N1", "N2", "N3"}
    assert set(proximity.INPUT_RESOURCES) <= set(resources.IN_THE_INPUTS)
    assert proximity.LEARNED_ON.startswith("nothing")
    assert "direction is not judged" in proximity.MEANING["N3"], "the grade that does not judge direction says so in its own meaning"


def test_on_the_real_records_the_leads_of_a_gene_are_the_leads_of_a_reachable_gene_and_say_where_they_came_from():
    reachable = proximity.reachable_genes()
    assert reachable
    for gene in sorted(reachable)[:60]:
        leads = proximity.for_gene(gene)
        assert leads, gene
        for lead in leads:
            assert lead.gene == gene and lead.grade in proximity.GRADES and lead.track == DRUG and lead.via and lead.strength > 0
            assert (lead.grade == "N3") == ("direction is not judged" in lead.because)
    assert not any(proximity.for_gene(gene) for gene in sorted(set(pharm.directions()) - set(reachable))[:200])


def test_on_the_real_records_no_signed_lead_is_for_a_gene_whose_direction_is_not_one_thing():
    for gene in sorted(proximity.reachable_genes()):
        if pharm.directions().get(gene) not in ("LoF", "GoF"):
            assert {c.grade for c in proximity.for_gene(gene)} <= {"N3"}
