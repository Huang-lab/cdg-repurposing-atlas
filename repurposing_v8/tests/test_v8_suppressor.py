"""The interaction-based suppressor: a drug on a protein that regulates the broken one or binds it, instead of on the broken protein.

Every case is checked on a world small enough to work out on paper: a regulator in each of its signs, a partner that binds in experiments, a partner that is a hub, in the same complex or in the same family,
a path through one more protein, a drug that would make the disease worse, the strongest thirty of a grade. A few facts are then read off the real records, so that the method is not checked only against a world
it was written for.
"""
from __future__ import annotations

import pytest

from rp8 import library, pharmacology as pharm, resources
from rp8.engines import suppressor

DRUG = library.DRUG


@pytest.fixture
def world(made_up):
    """G has a loss of function. It has a regulator that switches it off (BRAKE), one that switches it on (GAS), partners that bind it in experiments and one more step away."""
    letters = dict(zip("ABCDEFGHIJKLMNOP", made_up.items[:16]))
    made_up.letters = letters
    made_up.directions.update({"G": "LoF", "H": "GoF", "MIXED": "mixed", "NONE": "unresolved"})
    # regulators of G
    made_up.edge("BRAKE", "G", -1)
    made_up.drug("BRAKE", letters["A"], "INHIBITOR")
    made_up.drug("BRAKE", letters["B"], "AGONIST")
    made_up.edge("GAS", "G", 1)
    made_up.drug("GAS", letters["C"], "AGONIST")
    made_up.drug("GAS", letters["D"], "BLOCKER")
    # partners that bind G in experiments
    made_up.binds("G", "PARTNER", 800)
    made_up.drug("PARTNER", letters["E"], "ACTIVATOR")
    made_up.drug("PARTNER", letters["F"], "INHIBITOR")
    # one more step: G binds MIDDLE, and MIDDLE binds FAR
    made_up.binds("G", "MIDDLE", 650)
    made_up.binds("MIDDLE", "FAR", 650)
    made_up.drug("FAR", letters["G"], "AGONIST")
    return made_up


def graded(gene: str) -> dict[str, str]:
    return {c.item: c.grade for c in suppressor.for_gene(gene)}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A regulator of the gene
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_drug_that_blocks_what_switches_the_gene_off_and_a_drug_that_props_up_what_switches_it_on_both_raise_the_gene(world):
    found = graded("G")
    assert found[world.letters["A"]] == "I1", "BRAKE switches G off, so blocking BRAKE raises G"
    assert found[world.letters["C"]] == "I1", "GAS switches G on, so raising GAS raises G"
    assert world.letters["B"] not in found and world.letters["D"] not in found, "the other action of each is the wrong way for a loss of function"


def test_a_regulator_is_only_asked_about_for_a_loss_of_function(world):
    world.directions["G"] = "GoF"
    assert not [c for c in suppressor.for_gene("G") if c.grade == "I1"], "a gene that is already overactive is not helped by this reasoning"


def test_a_regulator_that_is_a_hub_or_is_in_the_genes_complex_or_family_is_not_used(world):
    letters = world.letters
    for n in range(pharm.MAX_DEGREE + 1):
        world.edge("CROWD", f"OTHER{n}", 1)
    world.edge("CROWD", "G", -1)
    world.drug("CROWD", letters["H"], "INHIBITOR")
    world.edge("MATE", "G", -1)
    world.drug("MATE", letters["I"], "INHIBITOR")
    world.complex("G", "MATE")
    world.edge("COUSIN", "G", -1)
    world.drug("COUSIN", letters["J"], "INHIBITOR")
    world.family("G", "COUSIN")
    found = graded("G")
    assert letters["H"] not in found, "CROWD acts on more than thirty proteins, so its link to G says nothing about G"
    assert letters["I"] not in found, "a member of the complex is the business of `target`"
    assert letters["J"] not in found, "a member of the family is the business of the backup grades"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A protein that binds the gene in experiments
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_for_a_loss_of_function_a_drug_that_raises_a_binding_partner_is_a_lead_and_one_that_lowers_it_is_not(world):
    found = graded("G")
    assert found[world.letters["E"]] == "I2" and world.letters["F"] not in found


def test_for_a_gain_of_function_a_drug_that_lowers_a_binding_partner_is_a_lead_and_one_that_raises_it_is_not(world):
    world.binds("H", "PARTNER", 800)
    found = graded("H")
    assert found == {world.letters["F"]: "I2"}


def test_a_binding_partner_that_is_a_hub_or_in_the_complex_or_the_family_is_not_used(world):
    letters = world.letters
    world.binds("G", "CROWD", 900)
    world.hubs.add("CROWD")
    world.drug("CROWD", letters["H"], "ACTIVATOR")
    world.binds("G", "MATE", 900)
    world.drug("MATE", letters["I"], "ACTIVATOR")
    world.complex("G", "MATE")
    world.binds("G", "COUSIN", 900)
    world.drug("COUSIN", letters["J"], "ACTIVATOR")
    world.family("G", "COUSIN")
    found = graded("G")
    assert not ({letters["H"], letters["I"], letters["J"]} & set(found))


def test_a_drug_that_acts_on_the_genes_own_protein_the_wrong_way_round_is_not_offered_through_anything_else(world):
    """E raises the partner, which is wanted, but it is also recorded as blocking G itself, which would make a loss of function worse."""
    e = world.letters["E"]
    world.drug("G", e, "INHIBITOR")
    assert e not in graded("G")
    world.drug("G", world.letters["C"], "AGONIST")
    assert graded("G")[world.letters["C"]] == "I1", "a drug that acts on the gene's own protein the right way is no reason to leave it out"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# One more step
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_drug_on_a_protein_that_binds_a_protein_that_binds_the_gene_is_a_lead_of_the_last_grade_when_both_steps_are_strong(world):
    assert graded("G")[world.letters["G"]] == "I3"
    world.bound["MIDDLE"]["FAR"] = 590
    world.bound["FAR"]["MIDDLE"] = 590
    assert world.letters["G"] not in graded("G"), "both steps need a score of 600"


def test_the_protein_in_between_may_not_be_a_hub_and_the_far_protein_may_not_be_a_hub_either(world):
    world.hubs.add("MIDDLE")
    assert world.letters["G"] not in graded("G")
    world.hubs.clear()
    world.hubs.add("FAR")
    assert world.letters["G"] not in graded("G")


def test_a_drug_reached_one_step_away_and_two_steps_away_is_one_lead_at_the_nearer_grade(world):
    g = world.letters["G"]
    world.drug("PARTNER", g, "AGONIST")
    leads = [c for c in suppressor.for_gene("G") if c.item == g]
    assert len(leads) == 1 and leads[0].grade == "I2"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Whose direction, and how many
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_gene_whose_direction_depends_on_the_variant_or_is_not_recorded_gets_nothing(world):
    for gene in ("MIXED", "NONE", "A GENE NOBODY RECORDED"):
        world.binds(gene, "PARTNER", 900)
    assert suppressor.for_gene("MIXED") == [] and suppressor.for_gene("NONE") == [] and suppressor.for_gene("A GENE NOBODY RECORDED") == []


def test_only_the_strongest_thirty_leads_of_a_grade_are_kept_and_the_order_does_not_depend_on_a_dictionary(world):
    for n in range(40):
        partner = f"BOUND{n:02d}"
        world.binds("G", partner, 700 + n)
        world.drug(partner, world.items[20 + n], "ACTIVATOR")
    second = [c for c in suppressor.for_gene("G") if c.grade == "I2"]
    assert len(second) == suppressor.MOST_PER_GRADE == 30
    assert [c.item for c in second] == [c.item for c in suppressor.for_gene("G") if c.grade == "I2"]
    kept = {c.via for c in second}
    assert "BOUND39" in kept and "BOUND00" not in kept, "the strongest evidence stays: the stronger the interaction score, the stronger the lead"


def test_a_lead_says_the_gene_the_protein_the_drug_the_recorded_mechanism_and_the_strength_of_the_evidence(world):
    lead = next(c for c in suppressor.for_gene("G") if c.item == world.letters["E"])
    assert lead.via == "PARTNER" and "PARTNER binds G" in lead.because and "0.80" in lead.because and "activator of PARTNER" in lead.because
    assert library.items(DRUG)[world.letters["E"]].name in lead.because
    through = next(c for c in suppressor.for_gene("G") if c.item == world.letters["G"])
    assert through.via == "MIDDLE, FAR" and "MIDDLE" in through.because and "FAR" in through.because


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it declares, and what the real records give
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_method_declares_its_grades_where_its_inputs_come_from_and_that_it_can_be_tested():
    assert suppressor.METHOD == "suppressor" and suppressor.CAN_BE_TESTED
    assert set(suppressor.MEANING) == set(suppressor.GRADES) == {"I1", "I2", "I3"}
    assert set(suppressor.INPUT_RESOURCES) <= set(resources.IN_THE_INPUTS)
    assert resources.STRING in suppressor.INPUT_RESOURCES and resources.OMNIPATH in suppressor.INPUT_RESOURCES
    assert suppressor.LEARNED_ON.startswith("nothing")


def test_no_grade_letter_is_used_by_two_methods():
    from rp8 import nominate

    seen: dict[str, str] = {}
    for module in nominate.METHODS:
        for grade in module.GRADES:
            assert grade not in seen, f"{grade} is the grade of both {seen[grade]} and {module.METHOD}"
            seen[grade] = module.METHOD


def test_on_the_real_records_every_lead_is_for_a_gene_with_a_direction_and_a_lead_never_puts_the_gene_in_its_own_path():
    reachable = suppressor.reachable_genes()
    assert reachable and all(pharm.directions()[gene] in ("LoF", "GoF") for gene in reachable)
    for gene in sorted(reachable)[:60]:
        for lead in suppressor.for_gene(gene):
            assert lead.gene == gene and lead.grade in suppressor.GRADES and lead.track == DRUG
            assert gene not in lead.via.split(", "), "the gene is not its own partner"
            assert lead.because and lead.strength > 0


def test_a_gene_the_method_reaches_has_a_lead_and_a_gene_it_does_not_reach_has_none():
    reachable = suppressor.reachable_genes()
    assert all(suppressor.for_gene(gene) for gene in sorted(reachable)[:80])
    assert not any(suppressor.for_gene(gene) for gene in sorted(set(pharm.directions()) - set(reachable))[:200])
