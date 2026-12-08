"""Target matching: a drug is a lead for a gene when what it is recorded to do to a protein is what the disease needs, and not when it is the opposite.

The reasoning is checked on a world small enough to work out on paper, with the data the method reads replaced by a few made-up records, so that every case is a sentence in this file: a loss of function
matched with a drug that raises, a gain matched with a drug that lowers, a direction that depends on the variant, an activator that does not travel to a paralog, a signed neighbour in each of its four
cases, a hub that is not used. A few known cases are then read off the real records, because a method that passes every made-up case and misses migalastat for the gene it was made for has been
checked against the wrong thing.
"""
from __future__ import annotations

import pytest

from rp8 import library, pharmacology as pharm, relations, resources
from rp8.engines import target

DRUG = library.DRUG


@pytest.fixture
def world(made_up, monkeypatch):
    """Genes and what is recorded about them, made up. OWN has an activator (A) and an inhibitor (B) recorded against itself."""
    items = made_up.items
    a, b, c, d, e, f, g, h, i, j, k, lo, m = items[:13]
    made_up.letters = dict(zip("ABCDEFGHIJKLM", items[:13]))
    made_up.drug("OWN", a, "ACTIVATOR")
    made_up.drug("OWN", b, "INHIBITOR")
    made_up.drug("PARTNER", c, "STABILISER")
    made_up.drug("PARTNER", d, "BLOCKER")
    made_up.drug("RELATIVE", e, "ACTIVATOR")
    made_up.drug("RELATIVE", f, "ANTAGONIST")
    made_up.drug("FAR", g, "ANTAGONIST")
    made_up.drug("DOWN", h, "AGONIST")
    made_up.drug("DOWN", i, "INHIBITOR")
    made_up.drug("UP", j, "AGONIST")
    made_up.drug("UP", k, "BLOCKER")
    made_up.drug("HUB", lo, "INHIBITOR")
    made_up.drug("HUB", m, "ACTIVATOR")
    made_up.directions.update({"LOF": "LoF", "GOF": "GoF", "MIXED": "mixed", "NONE": "unresolved", "OWN": "LoF"})
    made_up.edge("LOF", "DOWN", -1)
    made_up.edge("LOF", "HUB", 1)
    made_up.edge("GOF", "DOWN", 1)
    made_up.edge("MIXED", "DOWN", 1)
    made_up.edge("NONE", "DOWN", 1)
    made_up.edge("UP", "GOF", 1)
    made_up.edge("UP", "LOF", 1)
    for n in range(pharm.MAX_DEGREE + 1):
        made_up.edge(f"SOURCE{n}", "HUB", 1)
    made_up.complex("LOF", "PARTNER")
    made_up.complex("GOF", "PARTNER")
    made_up.complex("MIXED", "PARTNER")
    monkeypatch.setattr(relations, "backups_for", lambda gene: [relations.Backup(gene, "RELATIVE", "P2", "close relatives"), relations.Backup(gene, "FAR", "P3", "same family, nothing recorded")])
    return made_up


def graded(gene: str) -> dict[str, str]:
    """The grade of every lead for a gene, by item."""
    return {c.item: c.grade for c in target.for_gene(gene)}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Direction is judged
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_loss_of_function_is_matched_with_a_drug_that_raises_the_protein_and_never_with_one_that_lowers_it(world):
    a, b = world.letters["A"], world.letters["B"]
    assert {item: grade for item, grade in graded("OWN").items() if item in (a, b)} == {a: "M1"}, "the inhibitor of a protein that has lost its function is not a lead"


def test_a_gain_of_function_is_matched_with_a_drug_that_lowers_the_protein_and_never_with_one_that_raises_it(world):
    a, b = world.letters["A"], world.letters["B"]
    world.directions["OWN"] = "GoF"
    assert {item: grade for item, grade in graded("OWN").items() if item in (a, b)} == {b: "M1"}


def test_a_direction_that_depends_on_the_variant_gets_either_action_as_the_last_grade_and_nothing_further(world):
    a, b = world.letters["A"], world.letters["B"]
    world.directions["OWN"] = "mixed"
    assert graded("OWN") == {a: "M4", b: "M4"}
    assert graded("MIXED") == {}, "a partner and a signed neighbour are not asked about when the direction is not one thing"


def test_a_gene_whose_direction_is_not_recorded_gets_nothing_and_so_does_a_gene_that_is_not_known(world):
    assert graded("NONE") == {} and graded("A GENE NOBODY RECORDED") == {}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A relative: a partner in a complex, and a paralog
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_for_a_loss_of_function_the_activator_of_a_complex_partner_is_a_lead_and_the_activator_of_a_paralog_is_not(world):
    found = graded("LOF")
    assert found[world.letters["C"]] == "M2", "the stabiliser of a partner in the same complex"
    assert world.letters["E"] not in found, "an activator acts at a site particular to its own protein, so it does not travel to a paralog"
    assert world.letters["D"] not in found, "the blocker of a partner is the wrong way for a loss of function"


def test_for_a_gain_of_function_the_blocker_of_a_complex_partner_or_a_close_relative_is_a_lead_and_a_distant_relative_is_not(world):
    found = graded("GOF")
    assert found[world.letters["D"]] == "M2" and found[world.letters["F"]] == "M2"
    assert world.letters["G"] not in found, "a relative of the third grade is only the same family, with nothing recorded about it"
    assert world.letters["C"] not in found and world.letters["E"] not in found, "raising a protein is the wrong way for a gain of function"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A signed neighbour, in each of its four cases
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_loss_of_function_that_switches_off_a_neighbour_leaves_it_too_high_and_the_drug_that_lowers_it_is_the_lead(world):
    """LOF represses DOWN (sign -1). Lose LOF and DOWN rises, so a drug that lowers DOWN, here I, undoes it, and a drug that raises it, H, makes it worse."""
    found = graded("LOF")
    assert found[world.letters["I"]] == "M3" and world.letters["H"] not in found


@pytest.mark.parametrize("direction,sign,wanted,wrong", [
    ("LoF", -1, "I", "H"),    # represses: lost, so the neighbour rises, so lower it
    ("LoF", 1, "H", "I"),     # switches on: lost, so the neighbour falls, so raise it
    ("GoF", 1, "I", "H"),     # switches on: overactive, so the neighbour rises, so lower it
    ("GoF", -1, "H", "I"),    # switches off: overactive, so the neighbour falls, so raise it
])
def test_the_drug_wanted_on_a_signed_neighbour_is_the_opposite_of_how_the_neighbour_moves(world, monkeypatch, direction, sign, wanted, wrong):
    world.acts_on.clear()
    world.acted_on_by.clear()
    world.complexes.clear()
    world.directions["LOF"] = direction
    world.edge("LOF", "DOWN", sign)
    monkeypatch.setattr(relations, "backups_for", lambda gene: [])
    found = graded("LOF")
    assert found == {world.letters[wanted]: "M3"}, (direction, sign, found)
    assert world.letters[wrong] not in found


def test_a_neighbour_that_is_a_hub_says_nothing_about_one_gene_and_is_not_used(world):
    assert world.letters["L"] not in graded("LOF") and world.letters["M"] not in graded("LOF"), "HUB is acted on by more than thirty genes, so neither its activator nor its inhibitor is a lead"


def test_for_a_gain_of_function_the_driver_of_the_gene_is_a_neighbour_and_for_a_loss_it_is_not(world):
    """UP switches on GOF (sign +1), so blocking UP, here K, turns GOF down. For a loss of function the same edge asks for nothing: raising a driver is not what this method looks for."""
    j, k = world.letters["J"], world.letters["K"]
    assert graded("GOF")[k] == "M3"
    assert j not in graded("GOF"), "raising a driver of a gene that is already overactive is the wrong way"
    assert k not in graded("LOF") and j not in graded("LOF")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# One lead for one drug, at the best grade, in an order that does not depend on a dictionary
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_drug_that_works_the_wrong_way_on_the_genes_own_protein_is_not_offered_through_a_partner_or_a_neighbour(world):
    """B blocks OWN itself, which is the wrong way round for a lost function. It also raises a partner of OWN and lowers a protein that OWN switches off, and both of those would make it a lead
    for a gene it does not act on. For OWN, which it harms, it is neither."""
    b = world.letters["B"]
    world.complex("OWN", "PARTNER")
    world.drug("PARTNER", b, "STABILISER")
    world.edge("OWN", "DOWN", -1)
    world.drug("DOWN", b, "BLOCKER")
    assert b not in graded("OWN")
    world.directions["OWN"] = "GoF"            # for a gain, blocking OWN is right, and the same drug is a lead at the first grade through its own protein
    assert graded("OWN")[b] == "M1"
    world.complex("LOF", "PARTNER")
    world.edge("LOF", "DOWN", -1)
    assert graded("LOF")[b] in ("M2", "M3"), "the same routes are open for a gene whose own protein the drug does not touch"


def test_a_drug_found_by_two_routes_is_one_lead_at_the_more_direct_grade(world):
    a = world.letters["A"]
    world.drug("PARTNER", a, "STABILISER")
    world.complex("OWN", "PARTNER")
    leads = [c for c in target.for_gene("OWN") if c.item == a]
    assert len(leads) == 1 and leads[0].grade == "M1" and leads[0].via == "", "A acts on the gene's own protein and on a partner, and the own protein is the more direct"


def test_within_a_grade_a_drug_recorded_against_fewer_proteins_comes_first(world, monkeypatch):
    a, c = world.letters["A"], world.letters["C"]
    world.drug("OWN", c, "ACTIVATOR")
    world.how_many_targets.update({a: 1, c: 30})
    by_strength = sorted((x for x in target.for_gene("OWN") if x.grade == "M1"), key=lambda x: -x.strength)
    assert [x.item for x in by_strength] == [a, c]


def test_a_lead_says_the_gene_the_drug_the_recorded_mechanism_and_the_way_it_went(world):
    c, a = world.letters["C"], world.letters["A"]
    lead = next(x for x in target.for_gene("LOF") if x.item == c and x.grade == "M2")
    assert lead.via == "PARTNER" and "PARTNER" in lead.because and "LOF" in lead.because and "stabiliser" in lead.because.lower()
    assert library.items(DRUG)[c].name in lead.because
    own = next(x for x in target.for_gene("OWN") if x.item == a)
    assert "OWN itself" in own.because and "loss of the protein's function" in own.because and own.via == ""


def test_the_same_leads_come_in_the_same_order_every_time(world):
    assert [c.item for c in target.for_gene("LOF")] == [c.item for c in target.for_gene("LOF")]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it declares, and what the real records give
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_method_declares_its_grades_where_its_inputs_come_from_and_that_it_can_be_tested():
    assert target.METHOD == "target" and target.CAN_BE_TESTED
    assert set(target.MEANING) == set(target.GRADES) == {"M1", "M2", "M3", "M4"}
    assert set(target.INPUT_RESOURCES) <= set(resources.IN_THE_INPUTS)
    assert target.LEARNED_ON.startswith("nothing")


@pytest.mark.parametrize("gene,drug_name,why", [
    ("GLA", "MIGALASTAT", "the pharmacological chaperone of alpha-galactosidase A, for Fabry disease"),
    ("GAA", "DUVOGLUSTAT", "a stabiliser of acid alpha-glucosidase"),
    ("CFTR", "IVACAFTOR", "a potentiator of the channel the gene encodes"),
    ("CPS1", "CARGLUMIC ACID", "the activator of carbamoyl-phosphate synthetase 1"),
    ("PAH", "sapropterin", "the activator of phenylalanine hydroxylase"),
])
def test_the_known_matches_are_found_on_the_real_records_at_the_first_grade(gene, drug_name, why):
    leads = {library.items(DRUG)[c.item].name: c.grade for c in target.for_gene(gene)}
    assert leads.get(drug_name) == "M1", f"{drug_name} is {why}; found {sorted(leads)}"


def test_a_gain_of_function_gene_with_a_drug_that_lowers_it_is_matched_and_a_loss_of_function_gene_with_only_a_blocker_is_not():
    assert {library.items(DRUG)[c.item].name for c in target.for_gene("AVPR2") if c.grade == "M1"} >= {"TOLVAPTAN"}
    blockers_only = [gene for gene, records in pharm.records().items() if pharm.directions().get(gene) == "LoF" and records and not any(r.raises for r in records)]
    assert blockers_only, "this check needs at least one such gene"
    assert all(not [c for c in target.for_gene(gene) if c.grade == "M1"] for gene in blockers_only[:25])


def test_a_gene_is_reached_when_it_has_a_lead_and_a_gene_whose_only_drugs_push_it_the_wrong_way_is_not():
    reachable = target.reachable_genes()
    assert not [gene for gene in reachable if pharm.directions().get(gene) not in pharm.DIRECTIONS], "a gene with no recorded direction cannot be reached"
    assert all(target.for_gene(gene) for gene in sorted(reachable)[:200]), "every gene it says it reaches has a lead"
    # ABAT has a loss of function and a drug recorded on it, but the drug blocks it, which is the wrong way round for a lost gene. It is the case the first version of the reach counted wrongly.
    assert pharm.directions()["ABAT"] == "LoF" and "ABAT" in pharm.records() and all(r.lowers for r in pharm.records()["ABAT"])
    assert "ABAT" not in reachable and target.for_gene("ABAT") == []
