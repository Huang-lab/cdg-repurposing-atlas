"""Look-alikes of what an enzyme makes or acts on: a compound that resembles one of the enzyme's own compounds, offered where the enzyme is broken.

Each case is checked on a world small enough to count by hand: a made-up model with a few reactions, a made-up list of which items are alike to which compound, and a gene of each direction.
The things this method decides are the ones tested: what counts as one of an enzyme's compounds (not the ones every enzyme uses, not the ones with no keys), the role of a compound (made, or acted on),
which grade a likeness gets, that a gain of function is not offered a stand-in for what is already overproduced, that the weight of how few enzymes use a compound orders the leads and the cap cuts them,
and that a gene counts as reached only when it has a lead. A few facts are then read off the real model and the real keys.
"""
from __future__ import annotations

import pytest

from rp8 import humangem, library, nominate, pharmacology as pharm, resources, structures
from rp8.engines import lookalike

DRUG, NUTRIENT = library.DRUG, library.NUTRIENT


def reaction(rid: str, genes: set[str], substrates: set[str], products: set[str], name: str = "", reversible: bool = False) -> humangem.Reaction:
    return humangem.Reaction(rid=rid, name=name or rid, substrates=frozenset(substrates), products=frozenset(products), genes=frozenset(genes), ways=(frozenset(genes),), reversible=reversible, too_many_ways=False)


@pytest.fixture
def world(monkeypatch):
    """Gene G runs one reaction that takes SUB (compound 1) and the coin COIN (compound 99) and makes PRO (compound 2). H has the same reaction and a gain of function.
    S takes SUB and BOTH (compound 4), so SUB is used by four genes (G, H, S and B4GALT1) and BOTH by two (B and S), and PRO by three (G, H and B4GALT1). T carries compound 5 from outside to inside, V runs a reversible
    reaction between compounds 6 and 7, and B4GALT1 (which a rule of the register is about) runs two reactions: one makes PRO and has the words N-acetyl-D-glucosamine in its name, one makes lactose (compound 8).

    OTHERS are a hundred and one reactions of other genes that use COIN, which makes it what every enzyme uses. NOKEYS (compound 3) has no structure keys. Who is alike to whom is `likeness`.
    """
    species = {"SUB": "1", "PRO": "2", "NOKEYS": "3", "COIN": "99", "BOTH": "4", "OUTSIDE": "5", "INSIDE": "5", "REVA": "6", "REVB": "7", "LACTOSE": "8"}
    reactions = {"R_G": reaction("R_G", {"G"}, {"SUB", "COIN"}, {"PRO"}, "the reaction of G"),
                 "R_H": reaction("R_H", {"H"}, {"SUB", "COIN"}, {"PRO"}, "the reaction of H"),
                 "R_N": reaction("R_N", {"N"}, {"NOKEYS"}, {"COIN"}),
                 "R_B1": reaction("R_B1", {"B"}, {"BOTH"}, {"COIN"}, "B uses it up"),
                 "R_B2": reaction("R_B2", {"B"}, {"COIN"}, {"BOTH"}, "B makes it"),
                 "R_S": reaction("R_S", {"S"}, {"SUB", "BOTH"}, {"COIN"}, "the reaction of S"),
                 "R_T": reaction("R_T", {"T"}, {"OUTSIDE"}, {"INSIDE"}, "transport of compound five"),
                 "R_V": reaction("R_V", {"V"}, {"REVA"}, {"REVB"}, "a balance", reversible=True),
                 "R_B4A": reaction("R_B4A", {"B4GALT1"}, {"SUB"}, {"PRO"}, "UDP-galactose:N-acetyl-D-glucosamine 4-beta-galactosyltransferase"),
                 "R_B4B": reaction("R_B4B", {"B4GALT1"}, {"SUB", "COIN"}, {"LACTOSE"}, "lactose synthase")}
    for n in range(101):
        reactions[f"R_OTHER{n}"] = reaction(f"R_OTHER{n}", {f"OTHER{n}"}, {"COIN"}, {"COIN"})
    gene_reactions: dict[str, set[str]] = {}
    for rid, r in reactions.items():
        for gene in r.genes:
            gene_reactions.setdefault(gene, set()).add(rid)
    model = humangem.Model(
        reactions=reactions, gene_reactions={g: frozenset(r) for g, r in gene_reactions.items()},
        metabolite_name={"SUB": "the substrate", "PRO": "the product", "NOKEYS": "a compound with no keys", "COIN": "the coin", "BOTH": "the compound both ways", "OUTSIDE": "the carried compound",
                         "INSIDE": "the carried compound", "REVA": "one end of the balance", "REVB": "the other end", "LACTOSE": "lactose"},
        metabolite_inchi={}, metabolite_chebi={}, metabolite_pubchem=species, producers={}, consumers={}, rules_too_large=(),
    )
    likeness: dict[str, list[structures.Alike]] = {}

    class World:
        def alike(self, cid: str, item: str, similarity: float, track: str = DRUG) -> None:
            likeness.setdefault(cid, []).append(structures.Alike(track, item, similarity))

    world = World()
    world.items = [key for key in sorted(library.items(DRUG)) if key not in library.same_item_across_tracks()][:80]     # drug items that are not also something to eat
    world.nutrients = sorted(library.items(NUTRIENT))[:10]
    world.directions = {"G": "LoF", "H": "GoF", "B": "LoF"}
    world.likeness = likeness
    lookalike._use_of_each_compound.cache_clear()
    monkeypatch.setattr(humangem, "read", lambda: model)
    monkeypatch.setattr(structures, "metabolite_keys", lambda: {cid: None for cid in ("1", "2", "4", "5", "6", "7", "8", "99")})      # compound 3 has none
    monkeypatch.setattr(structures, "alike", lambda cid: tuple(sorted(likeness.get(cid, ()), key=lambda a: (-a.similarity, a.track, a.item))))
    monkeypatch.setattr(pharm, "directions", lambda: dict(world.directions))
    yield world
    lookalike._use_of_each_compound.cache_clear()


def graded(gene: str) -> dict[tuple[str, str], str]:
    return {(c.track, c.item): c.grade for c in lookalike.for_gene(gene)}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What is one of an enzyme's compounds, and what role it has
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_compounds_of_an_enzyme_are_what_its_reactions_make_and_act_on_without_what_every_enzyme_uses_and_without_what_has_no_keys(world):
    found = lookalike.ligands("G")
    assert {cid: (name, role) for cid, (name, role, _reaction) in found.items()} == {"1": ("the substrate", "acts on"), "2": ("the product", "makes")}
    assert found["2"][2] == "the reaction of G", "and the reaction is the one that says so"
    assert lookalike.ligands("N") == {}, "the only compounds of N are the coin and a compound with no keys"


def test_a_compound_that_a_gene_makes_in_one_reaction_and_uses_in_another_is_one_that_it_makes(world):
    assert {cid: role for cid, (_name, role, _r) in lookalike.ligands("B").items()} == {"4": "makes"}


def test_a_compound_a_carrier_moves_or_a_reversible_reaction_runs_both_ways_is_one_the_enzyme_acts_on_and_not_one_it_makes(world):
    """The model writes a transport as the same compound on both sides, and a reversible reaction in a direction that is a convention. Neither makes a compound."""
    assert {cid: role for cid, (_n, role, _r) in lookalike.ligands("T").items()} == {"5": "acts on"}
    assert {cid: role for cid, (_n, role, _r) in lookalike.ligands("V").items()} == {"6": "acts on", "7": "acts on"}
    a, b = world.items[:2]
    world.alike("5", a, 0.95)
    world.alike("7", b, 0.95)
    assert graded("T") == {(DRUG, a): "L2"} and graded("V") == {(DRUG, b): "L2"}, "a stand-in for what is made is not said of a carrier or of one end of a balance"


def test_on_the_real_model_a_carrier_or_a_flippase_makes_nothing():
    for gene in ("MPDU1", "RFT1"):
        roles = {role for _name, role, _reaction in lookalike.ligands(gene).values()}
        assert roles <= {"acts on"}, f"{gene}: {roles}"


def test_a_gene_the_model_does_not_know_has_no_compounds(world):
    assert lookalike.ligands("NOBODY") == {} and lookalike.for_gene("NOBODY") == []


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Grades
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_close_look_alike_of_what_the_enzyme_makes_is_the_first_grade_and_of_what_it_acts_on_the_second_and_a_less_close_one_the_third(world):
    a, b, c, d = world.items[:4]
    world.alike("2", a, 0.95)                      # of the product, close
    world.alike("1", b, 0.93)                      # of the substrate, close
    world.alike("2", c, 0.85)                      # of the product, less close
    world.alike("1", d, 0.81)                      # of the substrate, less close
    assert graded("G") == {(DRUG, a): "L1", (DRUG, b): "L2", (DRUG, c): "L3", (DRUG, d): "L3"}


def test_the_boundary_of_a_close_look_alike_is_the_structure_threshold_and_not_a_number_of_this_module(world):
    a, b = world.items[:2]
    world.alike("2", a, structures.CLOSE)
    world.alike("2", b, round(structures.CLOSE - 0.000001, 6))
    assert graded("G") == {(DRUG, a): "L1", (DRUG, b): "L3"}


def test_a_gain_of_function_is_not_offered_a_stand_in_for_what_is_already_made_too_much_of_but_may_be_offered_a_look_alike_of_what_the_enzyme_acts_on(world):
    a, b = world.items[:2]
    world.alike("2", a, 0.95)
    world.alike("1", b, 0.95)
    assert graded("H") == {(DRUG, b): "L2"}
    world.directions["H"] = "mixed"
    assert graded("H") == {(DRUG, a): "L1", (DRUG, b): "L2"}, "where the direction is not one thing, or not known, nothing is ruled out"
    del world.directions["H"]
    assert graded("H") == {(DRUG, a): "L1", (DRUG, b): "L2"}


def test_an_item_that_is_alike_to_two_compounds_is_one_lead_at_the_better_grade(world):
    a = world.items[0]
    world.alike("1", a, 0.95)                      # close to the substrate: second grade
    world.alike("2", a, 0.82)                      # less close to the product: third grade
    leads = [c for c in lookalike.for_gene("G") if c.item == a]
    assert len(leads) == 1 and leads[0].grade == "L2" and leads[0].via == "the substrate"


def test_both_catalogues_are_offered_and_an_item_in_both_is_a_lead_in_each(world):
    a = world.items[0]
    world.alike("2", a, 0.95)
    world.alike("2", world.nutrients[0], 0.95, NUTRIENT)
    assert graded("G") == {(DRUG, a): "L1", (NUTRIENT, world.nutrients[0]): "L1"}


def test_a_thing_on_both_catalogues_is_one_lead_on_the_nutrient_track_and_is_counted_once(world):
    """Galactose is a drug entry and a nutrient entry. The two are one answer, which every other method offers once and on the nutrient track, so it is one lead here at the better of the two likenesses."""
    drug_entry = sorted(library.same_item_across_tracks())[0]
    nutrient_entry = library.same_item_across_tracks()[drug_entry]
    world.alike("2", drug_entry, 0.95)
    world.alike("2", nutrient_entry, 0.84, NUTRIENT)
    leads = lookalike.for_gene("G")
    assert [(c.track, c.item, c.grade) for c in leads] == [(NUTRIENT, nutrient_entry, "L1")], "one lead, at the closer likeness, on the nutrient track"
    assert library.items(NUTRIENT)[nutrient_entry].name in leads[0].because


def test_the_register_reads_the_claim_and_not_the_name_of_the_reaction(world):
    """B4GALT1 has a rule that removes a lead that says lactose, and another that says N-acetylglucosamine. One of its reactions has the second in its name. A look-alike of a compound of that reaction is not
    a look-alike of N-acetylglucosamine and stays; a look-alike of lactose, which the rule is about, goes."""
    a, b = world.items[:2]
    world.alike("2", a, 0.95)                      # of the product of the reaction whose name has N-acetyl-D-glucosamine in it
    world.alike("8", b, 0.95)                      # of lactose
    found = {n.candidate.item: n for n in nominate.nominate("B4GALT1", methods=(lookalike,))}
    assert found[a].shown, found[a].removed_because
    assert "N-acetyl-D-glucosamine" in found[a].candidate.because, "the reader still sees the reaction"
    assert not found[b].shown and "harm.makes_the_block_worse" in found[b].rules_fired
    assert found[a].candidate.claim == f"{library.items(DRUG)[a].name} is a look-alike of the product"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Order, the cap, and what is said
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_compound_that_fewer_enzymes_use_says_more_and_comes_first_at_equal_likeness(world):
    """S acts on SUB, which four genes use, and on BOTH, which two do. An item as alike to the one as another is to the other comes after it."""
    common, rare = world.items[:2]
    world.alike("1", common, 0.95)
    world.alike("4", rare, 0.95)
    second = [c for c in lookalike.for_gene("S") if c.grade == "L2"]
    assert [c.item for c in second] == [rare, common]
    assert second[0].strength > second[1].strength
    assert lookalike.specificity("4") == pytest.approx(1 / 2, abs=1e-9), "two enzymes: one over the logarithm of four to the base two"
    assert lookalike.specificity("1") == pytest.approx(1 / 2.584962500721156, abs=1e-9), "four enzymes: one over the logarithm of six"
    assert lookalike.specificity("99") < lookalike.specificity("1"), "the coin is used by more than a hundred"


def test_how_alike_still_counts_for_more_than_a_little_rarity_within_a_grade(world):
    close, far = world.items[:2]
    world.alike("1", close, 0.99)                  # SUB, used by four genes
    world.alike("4", far, 0.82)                    # BOTH, used by two
    second_and_third = {c.item: c.grade for c in lookalike.for_gene("S")}
    assert second_and_third == {close: "L2", far: "L3"}, "grades are by likeness; the weight orders leads within a grade and never moves one between grades"


def test_only_the_strongest_thirty_leads_of_a_grade_are_kept_and_the_order_never_depends_on_a_dictionary(world):
    for n in range(40):
        world.alike("1", world.items[n], round(0.80 + n * 0.001, 6))             # forty less close look-alikes
    first = [c for c in lookalike.for_gene("G") if c.grade == "L3"]
    assert len(first) == lookalike.MOST_PER_GRADE == 30
    assert [c.item for c in first] == [world.items[n] for n in range(39, 9, -1)], "the thirty closest, closest first"
    assert [c.item for c in first] == [c.item for c in lookalike.for_gene("G") if c.grade == "L3"]


def test_leads_of_equal_strength_come_in_the_order_of_their_track_and_item_whatever_order_they_were_found_in(world, monkeypatch):
    """The module is given the items worst order first (the last of the tie first), and the ties are settled by what the leads are and not by when they were found."""
    a, b, c = world.items[:3]
    nutrient = world.nutrients[0]
    for item in (c, a, b):
        world.alike("2", item, 0.95)
    world.alike("2", nutrient, 0.95, NUTRIENT)
    monkeypatch.setattr(structures, "alike", lambda cid: tuple(sorted(world.likeness.get(cid, ()), key=lambda x: (x.similarity, x.track, x.item), reverse=True)))
    first = [(lead.track, lead.item) for lead in lookalike.for_gene("G") if lead.grade == "L1"]
    assert first == [(DRUG, a), (DRUG, b), (DRUG, c), (NUTRIENT, nutrient)]


def test_what_a_lead_says_is_the_compound_the_role_the_reaction_and_how_alike_and_never_more_than_is_known(world):
    a, b, c = world.items[:3]
    world.alike("2", a, 0.95)
    world.alike("1", b, 0.93)
    world.alike("1", c, 0.84)
    by_item = {x.item: x for x in lookalike.for_gene("G")}
    first, second, third = by_item[a], by_item[b], by_item[c]
    name = lambda item: library.items(DRUG)[item].name   # noqa: E731
    assert name(a) in first.because and "the product" in first.because and "0.95" in first.because and "the reaction of G" in first.because
    assert "stand in for what is missing" in first.because and "has not been shown" in first.because
    assert "direction is not judged" in second.because and "steady the enzyme or block it" in second.because and "the substrate" in second.because and "acts on" in second.because
    assert "direction is not judged" in third.because and "0.84" in third.because and "a close" not in third.because
    assert first.via == "the product" and second.via == "the substrate"


def test_no_lead_is_made_where_nothing_is_alike(world):
    assert lookalike.for_gene("G") == []


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it declares, and what the real model and keys give
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_method_declares_its_grades_where_its_inputs_come_from_and_that_it_can_be_tested():
    assert lookalike.METHOD == "lookalike" and lookalike.CAN_BE_TESTED
    assert set(lookalike.MEANING) == set(lookalike.GRADES) == {"L1", "L2", "L3"}
    assert set(lookalike.INPUT_RESOURCES) == {resources.HUMAN_GEM, resources.PUBCHEM, resources.UNIPROT} <= set(resources.IN_THE_INPUTS)
    assert lookalike.LEARNED_ON.startswith("nothing")
    assert "direction is not judged" in lookalike.MEANING["L3"] or "not judged" in lookalike.MEANING["L3"]
    assert lookalike.CURRENCY == 100 and lookalike.MOST_PER_GRADE == 30


def test_the_method_registered_is_this_one_and_adds_to_the_methods_of_version_7():
    from rp8 import engines

    assert lookalike in engines.ADDED_IN_VERSION_8 and lookalike not in engines.CARRIED_FROM_VERSION_7


def test_on_the_real_model_a_gene_is_reached_exactly_when_it_has_a_lead():
    reachable = lookalike.reachable_genes()
    model = humangem.read()
    assert reachable and reachable <= set(model.gene_reactions)
    assert {gene for gene in sorted(model.gene_reactions) if lookalike.for_gene(gene)} == set(reachable)


def test_on_the_real_model_the_stand_in_for_what_the_enzyme_makes_is_found_for_the_genes_it_was_made_for():
    """Fosdenopterin is cPMP, the compound MOCS1 makes, given by mouth: the textbook stand-in."""
    leads = {library.items(c.track)[c.item].name.lower(): c for c in lookalike.for_gene("MOCS1")}
    assert leads["fosdenopterin"].grade == "L1" and leads["fosdenopterin"].via == "cPMP" and leads["fosdenopterin"].strength > 0.4
    assert any(c.item for c in lookalike.for_gene("NAGS") if library.items(c.track)[c.item].name.lower() == "carglumic acid"), "N-acetylglutamate, which NAGS makes, and the drug that takes its place"
    steroids = {library.items(c.track)[c.item].name.lower() for c in lookalike.for_gene("CYP21A2")}
    assert {"prednisolone", "dexamethasone"} <= steroids


def test_on_the_real_model_the_sugar_with_a_nitrogen_in_the_ring_is_missed_and_the_module_says_it_is():
    names = {library.items(c.track)[c.item].name.lower() for c in lookalike.for_gene("GLA")}
    assert "migalastat" not in names, "if this fails the keys have changed and the sentence in the module about what it cannot see is no longer true"
    assert "migalastat" in lookalike.CANNOT or "nitrogen in place of an oxygen" in lookalike.CANNOT


def test_every_real_lead_has_a_grade_a_compound_to_name_and_a_positive_strength():
    for gene in sorted(lookalike.reachable_genes())[:120]:
        for lead in lookalike.for_gene(gene):
            assert lead.gene == gene and lead.method == "lookalike" and lead.grade in lookalike.GRADES and lead.track in (DRUG, NUTRIENT)
            assert lead.via and lead.because and lead.strength > 0
