"""What the package treats as a known answer, and the one method that is allowed to read those answers.

Borrowing a treatment from a disease close by is the only method here that looks at the answer keys, so it is the one that can most easily fool everybody, including itself.
Two things have to hold, and both are tested: it never borrows from the gene's own disease group, and it can be asked to pretend it has never seen a given group,
which is what the benchmark will do to it.
"""
from __future__ import annotations

import pytest

from rp7 import known, library, paths
from rp7.engines import borrowed


def test_the_answer_keys_that_were_opened_are_never_read_here():
    """Blocks C and D were opened in earlier versions, so a method that could see them could be fitted to them."""
    for name in ("block_c.csv", "block_d.csv"):
        with pytest.raises(paths.NotForYou):
            paths.assert_not_used_block(paths.USED_BLOCKS / name)
    assert len(known._answer_keys()) == 814 + 312, "the development set and the spent block, and nothing else"
    assert {row["from_block"] for row in known._answer_keys()} == {"development", "block_b"}


def test_only_a_reported_benefit_counts_as_established():
    assert known.ESTABLISHED_LABELS == ("positive_strict", "positive_weak")
    assert known.ESTABLISHED_CDG_GROUPS == ("1", "2"), "a benefit in patients or a rescue in the laboratory, not symptom relief and not an earlier version's predictions"
    assert len(known.established_for_other_diseases()) > 150
    assert len(known.established_for_cdg()) > 25


def test_a_gene_is_in_exactly_one_disease_group():
    groups = known.group_of_gene()
    assert len(groups) == len(set(groups)), "a gene cannot be in two groups"
    assert known.group("PMM2") and known.group("MPI")
    assert known.group("PMM2") != known.group("MPI"), "two different CDG forms are two different diseases"


def test_two_genes_of_one_complex_are_one_disease_group():
    """A treatment for one subunit of a complex is not independent evidence for another, so borrowing between them would be borrowing from itself."""
    assert known.group("POMT1") == known.group("POMT2")


def test_a_treatment_is_never_borrowed_from_the_gene_s_own_disease_group():
    for gene in ("PMM2", "ALG1", "POMT1", "A4GALT", "SLC35A2"):
        own = known.group(gene)
        for candidate in borrowed.for_gene(gene):
            assert known.group(candidate.via) != own, f"{gene} borrowed from {candidate.via}, which is the same disease group"


def test_the_method_can_be_asked_to_pretend_it_has_not_seen_a_group():
    """This is what the benchmark does to it: hold out the group being scored, then ask what it would have said."""
    gene = next(g for g in ("A4GALT", "ALDOB", "PMM2") if borrowed.for_gene(g))
    donors = {candidate.via for candidate in borrowed.for_gene(gene)}
    blinded = known.group(next(iter(donors)))

    def established(other):
        return frozenset() if known.group(other) == blinded else known.established(other)

    after = {candidate.via for candidate in borrowed.for_gene(gene, established=established, group_of=known.group)}
    assert not {donor for donor in after if known.group(donor) == blinded}, "a group that was held out still came through"
    assert after < donors, "holding a group out should take something away"


def test_a_borrowed_lead_says_which_disease_it_came_from():
    found = [candidate for gene in ("A4GALT", "ALDOB") for candidate in borrowed.for_gene(gene)]
    assert found
    for candidate in found:
        assert candidate.via and candidate.via in candidate.because
        assert "is established for" in candidate.because
        assert candidate.grade in borrowed.GRADES


def test_closeness_is_graded_from_the_same_step_outwards():
    assert borrowed.GRADES == ("R1", "R2", "R3")
    assert set(borrowed.MEANING) == set(borrowed.GRADES)


def test_the_item_a_lead_names_exists_in_the_catalogue_it_says():
    for gene in ("A4GALT", "ALDOB", "SLC35A2"):
        for candidate in borrowed.for_gene(gene):
            assert candidate.item in library.items(candidate.track), candidate.item
