"""One path from a gene to a list of leads, and the treatments that are already known coming out of it.

The first test here is the one the whole package rests on: the leads that are published for a CDG gene are found by a method, not placed there by hand and not read off the evidence table.
Version 6 showed mannose first for MPI because its evidence overlay put it there; what this asks is whether a method would have found it with the overlay switched off.
"""
from __future__ import annotations

import csv
from types import SimpleNamespace

import pytest

from rp8 import curation, engines, library, nominate, paths, rules, universe
from rp8.candidates import Candidate


def cdg_genes() -> list[str]:
    with open(paths.CDG_CATALOG / "gene_catalog.csv", newline="", encoding="utf-8") as handle:
        return [row["gene"] for row in csv.DictReader(handle)]


def lead_for(gene: str, name: str):
    """The lead for one gene whose item is exactly this one. Matching on part of a name would confuse galactose with 6-deoxy-L-galactose."""
    for nomination in nominate.shown_for(gene):
        if library.items(nomination.candidate.track)[nomination.candidate.item].name.lower() == name.lower():
            return nomination
    return None


@pytest.mark.parametrize("gene, name, bin_name", [
    ("MPI", "mannose", "bypass/B1"),                 # swallowed mannose enters the pathway past the block
    ("PGM1", "galactose", "bypass/B1"),
    ("SLC35C1", "6-deoxy-L-galactose", "donor/D1"),  # fucose under its catalogue name, for the carrier of the fucose donor
    ("CAD", "uridine", "bypass/B2"),
    ("SLC35A2", "galactose", "donor/D1"),
])
def test_a_treatment_that_is_already_known_is_found_by_a_method(gene, name, bin_name):
    found = lead_for(gene, name)
    assert found is not None, f"no method proposed {name} for {gene}"
    assert found.candidate.bin == bin_name, f"{gene}: {found.candidate.bin} ({found.candidate.because[:90]})"


def test_a_lead_two_methods_agree_on_is_one_lead_with_both_reasons():
    found = lead_for("MPI", "mannose")
    assert found.candidate.also_by, "the second method is recorded"
    assert "and the method that looks for" in found.candidate.because


def test_which_method_a_shared_lead_belongs_to_is_decided_by_how_direct_it_is():
    """Not by comparing two methods' own numbers, which are on different scales: a first grade from any method beats a fourth grade from any other."""
    found = lead_for("MPI", "mannose")
    assert found.candidate.method == "bypass" and "supply/S4" in found.candidate.also_by


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A reason is judged on its own, and a lead stands while one of its reasons does
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def made_up_methods(monkeypatch):
    """B4GALT1 has a rule that removes a lead whose sentence says lactose. Three made-up methods propose the same nutrient for it, each saying what a test puts in its mouth.

    `says` maps a method's name to the sentence it gives (or to nothing, for a method that proposes nothing), `gives_a_product` holds the names of the methods whose reason is that the item is what the
    enzyme makes, and `metal` maps a method's name to the element it says the item is. The first method's grades are more direct than the second's, and the third's are as direct as the first's.
    """
    nutrient = next(key for key, item in sorted(library.items(library.NUTRIENT).items()) if "lactose" not in item.name.lower() and "glucosamine" not in item.name.lower())
    says: dict[str, str] = {}
    gives_a_product: set[str] = set()
    metal: dict[str, str] = {}

    def method(name: str, grades: tuple[str, ...]):
        def for_gene(gene: str):
            return [Candidate(gene=gene, track=library.NUTRIENT, item=nutrient, method=name, grade=grades[0], because=says[name], strength=1.0,
                              supplies_a_product=name in gives_a_product, metal_element=metal.get(name, ""))] if name in says else []
        module = SimpleNamespace(METHOD=name, GRADES=grades, for_gene=for_gene)
        monkeypatch.setitem(nominate.BY_NAME, name, module)
        return module

    one, two, three = method("madeupone", ("X1", "X2")), method("madeuptwo", ("Y1", "Y2")), method("madeupthree", ("Z1", "Z2"))
    return SimpleNamespace(says=says, gives_a_product=gives_a_product, metal=metal, one=one, two=two, three=three, methods=(one, two), nutrient=nutrient)


def test_a_reason_that_a_rule_removes_does_not_remove_the_other_reason_for_the_same_lead(made_up_methods):
    made_up_methods.says.update({"madeupone": "it raises a donor that the enzyme uses", "madeuptwo": "it is a look-alike of lactose, which the enzyme makes"})
    found = nominate.nominate("B4GALT1", methods=made_up_methods.methods)
    shown = [n for n in found if n.shown]
    removed = [n for n in found if not n.shown]
    assert len(shown) == 1 and shown[0].candidate.method == "madeupone" and shown[0].candidate.also_by == (), "the lead stands on the reason no rule removed, and does not carry the other's words"
    assert "lactose" not in shown[0].candidate.because and not shown[0].rules_fired
    assert len(removed) == 1 and removed[0].candidate.method == "madeuptwo" and "harm.makes_the_block_worse" in removed[0].rules_fired, "the reason that was removed is written as a removal of its own"
    assert "lactose" in removed[0].candidate.because


def test_the_lead_is_credited_to_the_reason_that_stands_even_when_the_one_removed_was_the_more_direct(made_up_methods):
    made_up_methods.says.update({"madeupone": "it is a look-alike of lactose, which the enzyme makes", "madeuptwo": "it raises a donor that the enzyme uses"})
    found = nominate.nominate("B4GALT1", methods=made_up_methods.methods)
    assert [(n.candidate.method, n.shown) for n in found] == [("madeupone", False), ("madeuptwo", True)]


def test_a_lead_all_of_whose_reasons_are_removed_is_one_removal_with_both_reasons(made_up_methods):
    made_up_methods.says.update({"madeupone": "a look-alike of lactose", "madeuptwo": "lactose, which the enzyme makes"})
    found = nominate.nominate("B4GALT1", methods=made_up_methods.methods)
    assert len(found) == 1 and not found[0].shown and found[0].candidate.method == "madeupone" and found[0].candidate.also_by == ("madeuptwo/Y1",)
    assert "a look-alike of lactose" in found[0].candidate.because and "which the enzyme makes" in found[0].candidate.because


def test_two_reasons_that_no_rule_removes_are_one_lead_as_before(made_up_methods):
    made_up_methods.says.update({"madeupone": "the first reason", "madeuptwo": "the second reason"})
    found = nominate.nominate("B4GALT1", methods=made_up_methods.methods)
    assert len(found) == 1 and found[0].shown and found[0].candidate.method == "madeupone"
    assert found[0].candidate.also_by == ("madeuptwo/Y1",) and found[0].candidate.because.endswith("and the method that looks for madeuptwo says: the second reason")


def test_what_is_known_of_the_lead_as_a_whole_is_shared_so_that_a_rule_that_rests_on_it_removes_every_reason(made_up_methods):
    """GANAB breaks down glucose-trimmed glycans, so what it makes is too much and not too little. That the item is what the enzyme makes is a fact about the lead, whichever method said so, and it removes the reason
    of the method that did not say it too, as it did in version 7. A sentence is each method's own; this is not."""
    made_up_methods.says.update({"madeupone": "it is what a reaction of the gene makes", "madeuptwo": "it is established for a gene that shares a metabolite"})
    made_up_methods.gives_a_product.add("madeupone")
    found = nominate.nominate("GANAB", methods=made_up_methods.methods)
    assert len(found) == 1 and not found[0].shown and "artefact.product_of_a_degrading_enzyme" in found[0].rules_fired
    assert found[0].candidate.also_by == ("madeuptwo/Y1",), "one removal with both reasons, and not a lead on the second reason alone"


def test_what_a_dropped_reason_found_about_the_item_is_still_known_of_the_lead(made_up_methods, monkeypatch):
    """The metal an item is belongs to the item and not to the sentence that said so. If the reason that named it is removed, the lead that stands on another reason is still a lead on that metal,
    and a register that lowers a lead in that metal for that gene lowers it."""
    monkeypatch.setitem(curation.STRUCTURAL_METAL, ("B4GALT1", "zinc"), "the zinc is held in the fold")
    made_up_methods.says.update({"madeupone": "the first reason", "madeuptwo": "a look-alike of lactose"})
    made_up_methods.metal["madeuptwo"] = "zinc"
    shown = [n for n in nominate.nominate("B4GALT1", methods=made_up_methods.methods) if n.shown]
    assert len(shown) == 1 and shown[0].candidate.method == "madeupone"
    assert shown[0].lowered_because == ["the zinc is held in the fold"] and shown[0].grade == "X2", "one step down in its own method's order"


def test_three_reasons_are_merged_in_the_order_the_methods_were_given(made_up_methods):
    """The first two are merged, and the result with the third, as version 7 merged what several methods said: so what is said, in which order, is fixed by the order of the methods."""
    made_up_methods.says.update({"madeupone": "the first reason", "madeuptwo": "the second reason", "madeupthree": "the third reason"})
    found = nominate.nominate("B4GALT1", methods=(made_up_methods.two, made_up_methods.one, made_up_methods.three))
    assert len(found) == 1
    assert found[0].candidate.method == "madeupone" and found[0].candidate.also_by == ("madeupthree/Z1", "madeuptwo/Y1")
    assert found[0].candidate.because == ("the first reason; and the method that looks for madeuptwo says: the second reason; and the method that looks for madeupthree says: the third reason")


def test_the_register_reads_the_claim_where_a_method_gives_one_and_the_whole_sentence_where_it_does_not(made_up_methods):
    """A claim is what a lead says the item is or does, without the context the sentence gives it. Two reasons keep both, and no claim at all is no claim, which is how version 7's methods were read."""
    from rp8.candidates import merge

    plain = Candidate(gene="G", track=library.NUTRIENT, item=made_up_methods.nutrient, method="madeupone", grade="X1", because="the whole sentence")
    with_claim = Candidate(gene="G", track=library.NUTRIENT, item=made_up_methods.nutrient, method="madeuptwo", grade="Y1", because="a long sentence about a reaction", claim="the claim")
    assert plain.read_by_the_register == "the whole sentence" and with_claim.read_by_the_register == "the claim"
    another_plain = Candidate(gene="G", track=library.NUTRIENT, item=made_up_methods.nutrient, method="madeupthree", grade="Z1", because="another sentence")
    assert merge(plain, another_plain, nominate.how_direct).claim == "", "no claim in either: nothing to carry"
    merged = merge(plain, with_claim, nominate.how_direct)
    assert merged.read_by_the_register == "the whole sentence; and the method that looks for madeuptwo says: the claim"
    assert merged.because == "the whole sentence; and the method that looks for madeuptwo says: a long sentence about a reaction", "the reader still sees all of it"
    assert merge(with_claim, plain, nominate.how_direct) == merged, "the same two reasons in the other order are the same lead"


def test_a_reason_removed_for_a_gene_that_has_no_such_rule_is_not_removed(made_up_methods):
    made_up_methods.says.update({"madeupone": "the first reason", "madeuptwo": "a look-alike of lactose"})
    assert all(n.shown for n in nominate.nominate("MPI", methods=made_up_methods.methods)), "the rule is about B4GALT1 and is read for no other gene"


def test_on_the_real_pipeline_the_sugar_that_raises_the_donor_is_not_removed_for_a_look_alike_of_lactose():
    """B4GALT1 uses the donor UDP-galactose, so galactose raises it. The look-alike method also finds galactose alike to lactose, which the model says B4GALT1 makes, and the register removes that reason
    (lactose is not what is missing). Version 8's first run had it remove the donor's reason for galactose with it, because the two sentences were read as one.

    The two methods on their own show the donor's lead and remove the look-alike's. With every method the same lead is credited to the phenotype method, because galactose is established for two genes whose diseases look
    like B4GALT1-CDG in the clinic and that is a grade more direct than the second of the donor (`candidates.merge` settles it by the grades and not by which method is newer); the donor's reason is kept beside it,
    and the one reason that is removed is still the look-alike's."""
    def galactose(methods=None):
        return [n for n in nominate.nominate("B4GALT1", methods=methods) if library.items(n.candidate.track)[n.candidate.item].name.lower() == "galactose"]

    alone = {(n.candidate.method, n.shown) for n in galactose([engines.donor, engines.lookalike])}
    assert ("donor", True) in alone and ("lookalike", False) in alone, alone
    every = galactose()
    shown = [n.candidate for n in every if n.shown]
    assert len(shown) == 1 and any(name.startswith("donor/") for name in (shown[0].bin, *shown[0].also_by)), "the lead is shown, and the donor's reason is one of its reasons"
    assert [n.candidate.method for n in every if not n.shown] == ["lookalike"], "the reason that is removed is the look-alike's and no other"


def test_a_thing_that_can_be_eaten_is_offered_once():
    for gene in ("MPI", "PGM1", "GALE"):
        shown = [(n.candidate.track, library.base_name(library.items(n.candidate.track)[n.candidate.item].name)) for n in nominate.shown_for(gene)]
        bases = [base for _track, base in shown]
        assert len(bases) == len(set(bases)), f"{gene} offers the same thing twice: {sorted(bases)}"


def test_every_method_grades_its_leads_from_the_most_direct_down():
    for module in nominate.METHODS:
        assert module.GRADES == tuple(sorted(module.GRADES)), module.METHOD
        assert set(module.MEANING) == set(module.GRADES), module.METHOD
        for grade in module.GRADES:
            assert len(module.MEANING[grade]) > 25, (module.METHOD, grade)


def test_nothing_is_removed_without_a_rule_that_says_so():
    for gene in ("PMM2", "ALG1", "CAD", "MPI", "B4GALT1"):
        for nomination in nominate.nominate(gene):
            if not nomination.shown:
                assert nomination.removed_because, nomination.candidate.item
                assert any(rules.BY_ID[rule].does == rules.REMOVES for rule in nomination.rules_fired)


CARRIED_BINS = {
    "borrowed/R1", "borrowed/R2", "borrowed/R3", "bypass/B1", "bypass/B2", "donor/D1", "donor/D2",
    "supply/S1", "supply/S2", "supply/S4", "transcription/T1", "transcription/T2", "transcription/T3", "transcription/T4",
}


def test_what_the_five_carried_methods_say_about_the_cdg_genes_is_what_version_7_measured():
    """A count, so that a change to any method or rule shows up here rather than quietly changing what is nominated. These are version 7's figures, from the methods it had."""
    found = nominate.summary(cdg_genes(), methods=nominate.CARRIED_FROM_VERSION_7)
    assert found["genes"] == 198
    assert (found["genes_with_a_lead"], found["leads_shown"]) == (189, 9561), found
    assert found["genes_per_method"] == {"borrowed": 103, "bypass": 10, "donor": 28, "supply": 145, "transcription": 146}, found["genes_per_method"]
    assert set(found["shown_by_bin"]) == CARRIED_BINS


ADDED_BINS = {"lookalike/L1", "lookalike/L2", "lookalike/L3", "matrix/X1", "matrix/X2", "matrix/X3", "phenotype/F1", "phenotype/F2", "proximity/N1", "proximity/N2", "rescue/G2", "rescue/G3", "upstream/U1", "upstream/U2", "upstream/U3"}


def test_what_every_method_says_about_the_cdg_genes_is_what_was_measured():
    """The same count with the methods version 8 added. Target matching and the interaction-based suppressor reach none of the 198 genes, which is a finding about them and not a defect: they reason from
    drugs and proteins that are recorded, and these genes are mostly enzymes of glycosylation that no drug is recorded against the right way round. Network proximity reaches four, and three get leads shown
    (the one lead for the fourth is removed by the register: a drug withdrawn from the market). The look-alike method reaches 111 and shows leads for 108, which is most of what the added methods add.
    The genetic-rescue method reaches 14 and shows leads for 12: all the leads of the other two are chemotherapy, which the register removes, and the leads it shows are the last two of its three grades,
    because a first grade needs a finding about one or two human genes and a drug that acts the way the experiment needs, and none of the 198 has both.
    The MATRIX method reaches 183 genes and shows leads for all of them, which is most of what the added methods add (4,098 of the 6,237 leads that only they propose): it does not reason from the gene, it reads
    what a model of drugs and diseases says about the diseases the gene causes, so it has something to say wherever Monarch links the gene to a disease that MATRIX scores. Its first grade, the drugs that stand out
    for a disease and not for every disease, is the smallest (313 leads); the grade of the drugs that MATRIX puts first for a great many diseases is the second largest (1,762).
    The phenotype method reaches 184 genes and shows leads for all of them: a gene needs a clinical feature recorded in the Human Phenotype Ontology and, among the five genes of other disease groups whose features are
    closest, one that has something established. 105 leads are credited to it in its first grade (two or more other diseases lend the item) and 1,036 in its second (one does).
    72 of the 1,141 are leads that a carried method proposes too and that the rule of `candidates.merge` credits to the phenotype method, which is how the genes of borrowed, donor and supply that have a lead credited
    to them come to be fewer than for the carried methods alone (95, 27 and 142 where those were 103, 28 and 145); no lead is lost by it, and the rest are 1,045 leads that no other method proposes.
    The method that lowers a supply makes 58 leads for 18 of the genes, and the register removes 17 of them (nine of chemotherapy, three that block the making of glucosylceramide for a gene that puts sugars on
    proteins, three that would deepen the very block, two of a drug withdrawn from the market), which leaves nothing for three of the genes (B4GALT1, CAD and TREX1) and shows 41 leads for the other 15.
    39 are credited to it (6, 20 and 13 in its three grades); the other two are leads that a method of a more direct grade proposes too.
    The total is 15,798. Without the phenotype method it is 14,753, which was 14,776 before the matching of drug items to nutrient items was corrected, which is 23 fewer, and all of them are leads of the MATRIX method. A lead is one gene, one item and one method,
    so entries that were one nutrient item under the old matching and are not now, or the other way round, change the count, and the method keeps the strongest thirty leads of a grade for a gene, so a lead at the edge
    of those thirty moves with them. It lost 31 leads and gained 8. The leads on the sulfates of testosterone and of dehydroepiandrosterone (18, and one on testosterone) are on the two nutrients themselves now, where the method
    proposed them already; the calcium items no longer become `calcium citrate` (6) and nine sodium salts no longer become `sodium succinate hexahydrate` (4); the sodium salts are leads of their own again (7 gained);
    and three leads at the edge of the strongest thirty moved (two lost, one gained). The other methods show as many leads as before, 21 of them on another item (`test_v8_faithful_port.py` holds what else changed)."""
    found = nominate.summary(cdg_genes())
    assert found["genes"] == 198
    assert (found["genes_with_a_lead"], found["leads_shown"]) == (198, 15798), found
    assert found["genes_per_method"] == {"borrowed": 95, "bypass": 10, "donor": 27, "lookalike": 108, "matrix": 183, "phenotype": 184, "proximity": 3, "rescue": 12, "supply": 142, "transcription": 146, "upstream": 15}, found["genes_per_method"]
    assert set(found["shown_by_bin"]) == CARRIED_BINS | ADDED_BINS
    assert {name: found["shown_by_bin"][name] for name in ("matrix/X1", "matrix/X2", "matrix/X3")} == {"matrix/X1": 313, "matrix/X2": 2098, "matrix/X3": 1762}
    assert {name: found["shown_by_bin"][name] for name in ("phenotype/F1", "phenotype/F2")} == {"phenotype/F1": 105, "phenotype/F2": 1036}
    without = nominate.summary(cdg_genes(), methods=[module for module in nominate.METHODS if module.METHOD != "phenotype"])
    assert without["leads_shown"] == 14753 and found["leads_shown"] - without["leads_shown"] == 1045, "the phenotype method adds 1,045 leads that no other method proposes"
    assert {name: found["shown_by_bin"][name] for name in ("upstream/U1", "upstream/U2", "upstream/U3")} == {"upstream/U1": 6, "upstream/U2": 20, "upstream/U3": 13}


def test_the_methods_added_take_nothing_away_from_the_cdg_genes_and_only_add():
    """No lead that the five carried methods showed is lost, and every other lead is one that only the added methods propose. Where an added method and a carried one propose the same lead it is credited to the more direct
    of the two (which the grades decide, and not which method is newer), so a few move to the added method; they are still shown, with both reasons, and each method is still measured on everything it proposed.

    153 of the 9,561 are credited to a method added since: 75 to the MATRIX method (a lead that supply or the raising of a gene proposes and that MATRIX puts first for one of the gene's diseases, in a grade that is more
    direct than theirs), 72 to the phenotype method (a lead that a carried method proposes and that the genes whose diseases look alike in the clinic lend as well, where the grade of the phenotype method is the more direct:
    15 in its first grade and 57 in its second), 4 to the look-alike method and 2 to the method that lowers a supply.
    That is the rule of `candidates.merge` for every method, and it was checked, and chosen to be kept, that it is not applied differently to a method that reads a model's score and not a mechanism: the lead is still
    shown with the reason of the method of mechanism beside it, and the benchmark counts that method's figures on it all the same (`benchmark/measure.py`). The numbers are asserted so that a change to them is seen."""
    carried, everything, credited = set(), set(), {}
    for gene in cdg_genes():
        carried |= {(gene, n.candidate.track, n.candidate.item) for n in nominate.nominate(gene, methods=nominate.CARRIED_FROM_VERSION_7) if n.shown}
        for n in nominate.nominate(gene):
            if n.shown:
                everything.add((gene, n.candidate.track, n.candidate.item))
                credited[(gene, n.candidate.track, n.candidate.item)] = n.candidate.bin
    assert len(carried) == 9561 and carried <= everything, f"{len(carried - everything)} leads the carried methods showed are gone"
    assert len(everything - carried) == 6237 and {credited[lead] for lead in everything - carried} <= ADDED_BINS
    moved = [credited[lead].split("/")[0] for lead in carried if credited[lead] in ADDED_BINS]
    assert {method: moved.count(method) for method in sorted(set(moved))} == {"lookalike": 4, "matrix": 75, "phenotype": 72, "upstream": 2}, "a method added since proposes some leads that a carried method proposes too, and where its grade is the more direct it is credited"


def test_the_weakest_method_still_produces_most_of_what_is_proposed():
    """Stated as a measured fact rather than left for a reader to discover.

    Raising the amount of a gene in a cancer cell line is the method with no measured record. It proposes more than nine of every ten leads that the five carried methods show for the CDG genes,
    and still more than half (56 in 100) with the methods version 8 added, which show 6,237 more, 4,098 of them credited to the MATRIX method and 1,069 to the phenotype method. Nothing here hides that or deletes it; what the public tables do
    with it is a matter of caps and of showing the track record beside every lead.
    """
    def share(found: dict) -> float:
        return sum(count for name, count in found["shown_by_bin"].items() if name.startswith("transcription/")) / found["leads_shown"]

    assert share(nominate.summary(cdg_genes(), methods=nominate.CARRIED_FROM_VERSION_7)) > 0.9
    assert 0.5 < share(nominate.summary(cdg_genes())) < 0.7


def test_what_was_removed_is_counted_by_the_rule_that_removed_it():
    found = nominate.summary(cdg_genes())
    removed = found["removed_by_rule"]
    assert removed, "the record of what was removed is not empty"
    for rule_id, count in removed.items():
        assert rules.BY_ID[rule_id].does == rules.REMOVES and count > 0
    assert "harm.already_tried_or_to_be_avoided" in removed, "the safeguard about what was already tried is doing something"


def test_a_method_either_speaks_beyond_the_cdg_genes_or_says_that_it_cannot():
    """The benchmark scores other genetic diseases through this same path, so a method that knows only about CDG genes can never be tested, and has to say so.

    The method that raises a sugar donor is in that position: the table it reads was built for the 198 genes and for no others.
    It has found a treatment that is already known, and it has no measured record, and both of those have to be shown together rather than one of them quietly.
    """
    for module in nominate.METHODS:
        beyond = module.reachable_genes() - set(cdg_genes())
        if module.CAN_BE_TESTED:
            assert len(beyond) > 10, f"{module.METHOD} claims it can be tested but says nothing beyond the CDG genes"
        else:
            assert not beyond, f"{module.METHOD} says it cannot be tested, yet it does speak beyond the CDG genes"


@pytest.mark.parametrize("module", engines.ADDED_IN_VERSION_8, ids=lambda module: module.METHOD)
def test_a_method_added_in_version_8_reaches_exactly_the_genes_it_has_a_lead_for(module):
    """Checked on every gene of the universe and not on a sample, because a count that says a method reaches a gene it has nothing to offer for flatters its coverage.

    The first version of target matching counted a gene as reached when a drug was recorded on its protein, whichever way the drug acts, and so counted more than a thousand genes it had no lead for
    (a loss of function with only inhibitors recorded). The five methods of version 7 keep the looser reach they had, because they are carried unchanged.
    """
    has_a_lead = {gene for gene in universe.scored_genes() if module.for_gene(gene)}
    assert has_a_lead == set(module.reachable_genes())
