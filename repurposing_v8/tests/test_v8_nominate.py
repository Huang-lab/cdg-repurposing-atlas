"""One path from a gene to a list of leads, and the treatments that are already known coming out of it.

The first test here is the one the whole package rests on: the leads that are published for a CDG gene are found by a method, not placed there by hand and not read off the evidence table.
Version 6 showed mannose first for MPI because its evidence overlay put it there; what this asks is whether a method would have found it with the overlay switched off.
"""
from __future__ import annotations

import csv

import pytest

from rp8 import engines, library, nominate, paths, rules, universe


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


def test_what_every_method_says_about_the_cdg_genes_is_what_was_measured():
    """The same count with the methods version 8 added. They reach few of the 198 genes, which is a finding about them and not a defect: they reason from drugs and proteins that are recorded,
    and these genes are mostly enzymes of glycosylation that no drug is recorded against the right way round. Target matching and the interaction-based suppressor reach none of the 198.
    Network proximity reaches four and adds every lead that is added: three genes get leads shown, and the one lead for the fourth is removed by the register (a drug withdrawn from the market)."""
    found = nominate.summary(cdg_genes())
    assert found["genes"] == 198
    assert (found["genes_with_a_lead"], found["leads_shown"]) == (189, 9601), found
    assert found["genes_per_method"] == {"borrowed": 103, "bypass": 10, "donor": 28, "proximity": 3, "supply": 145, "transcription": 146}, found["genes_per_method"]
    assert set(found["shown_by_bin"]) == CARRIED_BINS | {"proximity/N1", "proximity/N2"}
    assert found["leads_shown"] - 9561 == found["shown_by_bin"]["proximity/N1"] + found["shown_by_bin"]["proximity/N2"], "every lead added is a lead of a method version 8 added"


def test_the_weakest_method_still_produces_most_of_what_is_proposed():
    """Stated as a measured fact rather than left for a reader to discover.

    Raising the amount of a gene in a cancer cell line is the method with no measured record, and it proposes more than nine of every ten leads for the CDG genes.
    Nothing here hides that or deletes it; what the public tables do with it is a matter of caps and of showing the track record beside every lead.
    """
    found = nominate.summary(cdg_genes())
    from_transcription = sum(count for name, count in found["shown_by_bin"].items() if name.startswith("transcription/"))
    assert from_transcription / found["leads_shown"] > 0.9, from_transcription / found["leads_shown"]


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
