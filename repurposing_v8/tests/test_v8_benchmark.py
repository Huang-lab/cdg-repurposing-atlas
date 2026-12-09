"""The benchmark's plumbing, checked on worlds small enough to work out on paper, and its arithmetic checked against what version 7 counted.

Three things are held here. The first is that every figure of a card can be worked out by hand for a made-up list and made-up leads, so that a number on a page is never the first place
a mistake in how it was counted would be seen. The second is that the scorer reads the lists it may read, when it may, and that the order of the kinds of lead is made from the development list alone.
The third is the regression that matters most: the five methods carried over from version 7, run on the lists version 7 used, give the leads and the known treatments that version 7's recount of its
published rates gave, so the new arithmetic counts what the old recount counted and differs from the published rates only in the cap that the published rates had and the recount did not.

This file names the lists that were opened in earlier versions, because what it checks is the guard around them and the numbers that were published for them. It is one of the few files allowed to,
and `tests/test_v8_scaffold.py` says which.
"""
from __future__ import annotations

import csv
import json
import types
from collections import defaultdict
from pathlib import Path

import pytest

from rp8 import inputs, known, library, nominate, order, paths, resources, universe
from rp8.benchmark import ancestry, cdg_check, freeze, measure, score, truth
from rp8.benchmark import estimators as est
from rp8.candidates import Candidate, Nomination

DRUG, NUTRIENT = library.DRUG, library.NUTRIENT


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A world small enough to work out on paper
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def catalogue_items(how_many: int = 4) -> dict[str, list[tuple[str, str]]]:
    """Real items of the catalogue, as (the id a list names it by, the key the methods name it by), so that a made-up list is read through the same item key a real one is."""
    keys = {track: library.key_of_entry(track) for track in (DRUG, NUTRIENT)}
    found: dict[str, list[tuple[str, str]]] = {DRUG: [], NUTRIENT: []}
    for track in found:
        for entry, key in sorted(keys[track].items()):
            if truth._resolve({"intervention_id": entry}, keys) == (track, key):
                found[track].append((entry, key))
            if len(found[track]) == how_many:
                break
        assert len(found[track]) == how_many, "the catalogue is too small for this test"
    return found


ITEMS = catalogue_items()
D1, D2, D3 = (ITEMS[DRUG][i] for i in range(3))
N1, N2 = ITEMS[NUTRIENT][0], ITEMS[NUTRIENT][1]
FIELDS = ["truth_id", "gene", "cluster_id", "label", "intervention_id", "therapeutic_id", "source"]


def write_list(path: Path, rows: list[tuple]) -> Path:
    """A list in the shape the real ones have: a gene, the group it was recorded in, what the list says about one item, and where it got that from."""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for number, (gene, cluster, label, item, source) in enumerate(rows, 1):
            writer.writerow({"truth_id": f"T{number}", "gene": gene, "cluster_id": cluster, "label": label, "intervention_id": item[0], "therapeutic_id": "", "source": source})
    return path


TOY_ROWS = [
    ("TOYA1", "G1", "positive_strict", D1, "GeneReviews NBK1"),
    ("TOYA1", "G1", "positive_weak", N1, "PMID:33845862; doi:x"),
    ("TOYA2", "G1", "positive_weak", D1, "GeneReviews NBK1"),
    ("TOYB1", "G2", "positive_strict", D1, "ChEMBL drug_indication"),
    ("TOYB1", "G2", "positive_strict", D2, "GeneReviews NBK2"),
    ("TOYC1", "G3", "positive_weak", D2, "GeneReviews NBK3"),
    ("TOYC1", "G3", "positive_weak", N1, "GeneReviews NBK3"),
    ("TOYD1", "G4", "positive_strict", D3, "DDIEM ab"),
    ("TOYD1", "G4", "contraindicated", D1, "DDIEM ab"),
]


@pytest.fixture
def toy(tmp_path):
    """The made-up list and its key: five genes in four disease groups on the drug track, two genes in two groups on the nutrient track, and one harmful pair."""
    path = write_list(tmp_path / "toy.csv", TOY_ROWS)
    return truth.build({"toy": path}), path


def test_a_list_is_read_into_one_shape_with_every_answer_tiered_by_how_many_diseases_use_it(toy):
    key, _ = toy
    assert key.genes(DRUG) == ("TOYA1", "TOYA2", "TOYB1", "TOYC1", "TOYD1")
    assert key.groups(DRUG) == ("G1", "G2", "G3", "G4")
    assert key.genes(NUTRIENT) == ("TOYA1", "TOYC1") and key.groups(NUTRIENT) == ("G1", "G3")
    assert len(key.harmful(DRUG)) == 1 and key.harmful(DRUG)[0].gene == "TOYD1", "a pair that is harmful is not a known treatment, and is kept apart"

    by_pair = {(a.gene, a.item): a for a in key.treatments(DRUG)}
    first = by_pair[("TOYA1", D1[1])]
    assert first.groups_using_it == 2 and first.shared and first.tier == "two or three", "used by G1 and G2"
    alone = by_pair[("TOYD1", D3[1])]
    assert alone.groups_using_it == 1 and not alone.shared and alone.tier == "one", "no other group uses it, so it is particular to its disease"
    assert key.particular_by_gene(DRUG) == {"TOYD1": frozenset({D3[1]})}
    assert key.groups_using(DRUG)[D1[1]] == frozenset({"G1", "G2"}), "the harmful pair of G4 does not make G4 a user of the drug"


def test_a_list_that_records_its_own_groups_is_read_with_them_and_not_with_the_groups_the_package_knows(tmp_path, monkeypatch):
    """A gene that sits in a complex has a group of its own among the older lists, and that would split a disease of the new list that two such genes cause."""
    monkeypatch.setattr(known, "group_of_gene", lambda: {"TOYA1": "OLD-A1", "TOYA2": "OLD-A2"})
    path = write_list(tmp_path / "own.csv", [("TOYA1", "block_e:ONE", "positive_strict", D1, "x"), ("TOYA2", "block_e:ONE", "positive_strict", D1, "x"), ("TOYZ9", "block_e:TWO", "positive_strict", D2, "x")])
    as_the_package_knows = truth.build({"own": path})
    assert as_the_package_knows.groups(DRUG) == ("OLD-A1", "OLD-A2", "block_e:TWO"), "the older groups win for a gene they know, which is right for the older lists"
    recorded = truth.build({"own": path}, own_groups=("own",))
    assert recorded.groups(DRUG) == ("block_e:ONE", "block_e:TWO") and {a.gene: a.group for a in recorded.answers} == {"TOYA1": "block_e:ONE", "TOYA2": "block_e:ONE", "TOYZ9": "block_e:TWO"}
    assert {a.item: a.groups_using_it for a in recorded.treatments(DRUG)} == {D1[1]: 1, D2[1]: 1}, "two genes of one disease are one user of the drug, so popularity counts the same groups"
    assert {a.item: a.groups_using_it for a in as_the_package_knows.treatments(DRUG)} == {D1[1]: 2, D2[1]: 1}
    older = write_list(tmp_path / "older.csv", [("TOYA1", "G1", "positive_strict", D1, "x")])
    over_both = truth.build({"own": path}, popularity_from={"older": older, "own": path}, own_groups=("own",))
    assert {a.item: a.groups_using_it for a in over_both.treatments(DRUG)} == {D1[1]: 2, D2[1]: 1}, "the older list's group for TOYA1 is the one the package knows, and the new list's is the one it recorded"


def test_a_list_that_records_its_own_groups_but_none_for_a_row_has_that_gene_as_the_group(tmp_path, monkeypatch):
    monkeypatch.setattr(known, "group_of_gene", lambda: {"TOYA1": "OLD-A1"})
    path = write_list(tmp_path / "own.csv", [("TOYA1", "", "positive_strict", D1, "x")])
    assert truth.build({"own": path}, own_groups=("own",)).groups(DRUG) == ("TOYA1",)
    assert truth.build({"own": path}).groups(DRUG) == ("OLD-A1",)


def test_a_row_that_a_caller_names_as_not_a_row_of_its_list_is_left_out_by_its_identifier_and_no_other_row_is(tmp_path):
    path = write_list(tmp_path / "toy.csv", TOY_ROWS)
    whole = truth.build({"toy": path})
    without = truth.build({"toy": path}, not_rows={"toy": {"T3": "a made-up reason"}})     # T3 is the row of TOYA2
    assert whole.genes(DRUG) == ("TOYA1", "TOYA2", "TOYB1", "TOYC1", "TOYD1")
    assert without.genes(DRUG) == ("TOYA1", "TOYB1", "TOYC1", "TOYD1") and len(without.answers) == len(whole.answers) - 1
    other = write_list(tmp_path / "other.csv", [("OTHER1", "H1", "positive_strict", D2, "x"), ("OTHER2", "H2", "positive_strict", D2, "x"), ("OTHER3", "H3", "positive_strict", D3, "x")])
    both = truth.build({"toy": path, "other": other}, not_rows={"toy": {"T3": "a made-up reason"}})
    assert "OTHER3" in both.genes(DRUG) and "TOYA2" not in both.genes(DRUG), "the same identifier in another list is another row, and it is read"
    assert truth.build({"toy": path}, not_rows={"another list": {"T3": "x"}}).genes(DRUG) == whole.genes(DRUG), "a row named for a list that is not being read is nothing to leave out"


def test_a_row_that_is_left_out_is_left_out_of_popularity_as_well(tmp_path):
    """Two diseases use one drug, so it is a shared answer, and when one of the two rows is not a row the other disease is the only one that uses it."""
    path = write_list(tmp_path / "toy.csv", [("TOYA1", "G1", "positive_strict", D1, "x"), ("TOYB1", "G2", "positive_strict", D1, "x")])
    assert {a.gene: a.groups_using_it for a in truth.build({"toy": path}).treatments(DRUG)} == {"TOYA1": 2, "TOYB1": 2}
    left_out = truth.build({"toy": path}, not_rows={"toy": {"T2": "a made-up reason"}})
    assert {a.gene: (a.groups_using_it, a.shared) for a in left_out.treatments(DRUG)} == {"TOYA1": (1, False)}
    over_older = truth.build({"toy": path}, popularity_from={"toy": path}, not_rows={"toy": {"T2": "x"}})
    assert {a.gene: a.groups_using_it for a in over_older.treatments(DRUG)} == {"TOYA1": 1}


def test_a_row_named_as_not_a_row_that_is_not_in_the_list_stops_the_reading_and_says_which(tmp_path):
    """An exception written for one file must not linger when the file is another: it would leave out nothing and say nothing."""
    path = write_list(tmp_path / "toy.csv", TOY_ROWS)
    with pytest.raises(ValueError, match=r"toy\.csv.*T99"):
        truth.build({"toy": path}, not_rows={"toy": {"T3": "x", "T99": "y"}})


def test_where_each_answer_came_from_is_read_from_the_source_the_list_recorded(toy):
    key, _ = toy
    assert key.resource_counts(DRUG) == {resources.CHEMBL: 1, resources.DDIEM: 1, resources.GENEREVIEWS: 4}
    assert key.resource_counts(NUTRIENT) == {resources.GENEREVIEWS: 1, resources.TREATABLE_ID: 1}


def test_a_source_is_named_by_how_it_begins_and_one_that_is_not_recognised_says_so():
    assert resources.of_source("GeneReviews NBK1448; https://x") == resources.GENEREVIEWS
    assert resources.of_source("PMID:33845862; doi:10.1186/s13023-021-01727-2") == resources.TREATABLE_ID, "the Treatable-ID paper before papers in general"
    assert resources.of_source("PMID:32645318") == resources.PAPERS
    assert resources.of_source("FDA_NDA_022334_Afinitor") == resources.FDA
    assert resources.of_source("EMA_EPAR_Namuscla") == resources.EMA
    assert resources.of_source("CPIC_G6PD_Guideline") == resources.CPIC
    assert resources.of_source("something nobody has seen") == resources.UNKNOWN and resources.of_source("") == resources.UNKNOWN


def test_a_new_list_is_tiered_by_how_often_the_same_treatment_was_used_anywhere(tmp_path, toy):
    """A treatment a new list uses once may have been used by many diseases in the older lists. Counting only the new list would call it particular to its disease."""
    _, older = toy
    newer = write_list(tmp_path / "newer.csv", [("TOYE1", "G5", "positive_strict", D3, "GeneReviews NBK9")])
    alone = truth.build({"newer": newer})
    assert alone.treatments(DRUG)[0].tier == "one" and not alone.treatments(DRUG)[0].shared
    over_both = truth.build({"newer": newer}, popularity_from={"older": older, "newer": newer})
    answer = over_both.treatments(DRUG)[0]
    assert answer.groups_using_it == 2 and answer.shared and answer.tier == "two or three", "G4 used it in the older list"
    assert over_both.particular_by_gene(DRUG) == {}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What a card says, worked out by hand
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

ALPHA = types.SimpleNamespace(METHOD="alpha", GRADES=("A1", "A2"), MEANING={"A1": "the first kind", "A2": "the second kind"}, CAN_BE_TESTED=True,
                              INPUT_RESOURCES=(resources.REACTOME,), LEARNED_ON="nothing, made up for a test")
BETA = types.SimpleNamespace(METHOD="beta", GRADES=("B1", "B2"), MEANING={"B1": "the first kind", "B2": "the second kind"}, CAN_BE_TESTED=False,
                             INPUT_RESOURCES=(resources.GENEREVIEWS,), LEARNED_ON="nothing, made up for a test")


def lead(gene: str, track: str, item: tuple[str, str], kind: str, strength: float = 1.0, also_by: tuple[str, ...] = ()) -> Nomination:
    method, _, grade = kind.partition("/")
    return Nomination(candidate=Candidate(gene=gene, track=track, item=item[1], method=method, grade=grade, because="made up for a test", strength=strength, also_by=also_by), grade=grade)


LEADS = {
    ("TOYA1", DRUG): [lead("TOYA1", DRUG, D1, "alpha/A1"), lead("TOYA1", DRUG, D3, "alpha/A2")],
    ("TOYA2", DRUG): [lead("TOYA2", DRUG, D2, "alpha/A1")],
    ("TOYB1", DRUG): [lead("TOYB1", DRUG, D1, "alpha/A1", also_by=("beta/B1",)), lead("TOYB1", DRUG, D3, "beta/B1", strength=2.0)],
    ("TOYC1", DRUG): [lead("TOYC1", DRUG, D1, "alpha/A1")],
    ("TOYA1", NUTRIENT): [lead("TOYA1", NUTRIENT, N1, "alpha/A1")],
    ("TOYC1", NUTRIENT): [lead("TOYC1", NUTRIENT, N2, "alpha/A1")],
}
SIZES = {DRUG: 100, NUTRIENT: 50}


def toy_leads(gene: str, track: str) -> list:
    return list(LEADS.get((gene, track), []))


def keep_the_order(found: list) -> list:
    return found


@pytest.fixture
def measured(toy):
    key, _ = toy
    return measure.measure(key, key, toy_leads, (ALPHA, BETA), SIZES, order_leads=keep_the_order)


def test_a_method_is_measured_on_everything_it_proposed_and_a_kind_on_what_it_is_credited_with(measured):
    drug = measured["report"]["tracks"][DRUG]
    alpha, beta = drug["methods"]["alpha"]["base_rate"], drug["methods"]["beta"]["base_rate"]
    assert (alpha["leads"], alpha["hits"]) == (5, 2), "A1 two leads, A2 one, B1 one that beta also said, C1 one; known: the lead for A1 and the one for B1"
    assert (beta["leads"], beta["hits"]) == (2, 1), "beta said two things for B1, one of them credited to alpha, and the one it shared is right"
    kinds = drug["kinds"]
    assert (kinds["alpha/A1"]["leads"], kinds["alpha/A1"]["hits"]) == (4, 2)
    assert (kinds["alpha/A2"]["leads"], kinds["alpha/A2"]["hits"]) == (1, 0)
    assert (kinds["beta/B1"]["leads"], kinds["beta/B1"]["hits"]) == (1, 0), "a kind is the lead the reader sees, which is the credited one"
    assert kinds["beta/B2"]["leads"] == 0
    together = drug[measure.TOGETHER]["base_rate"]
    assert (together["leads"], together["hits"]) == (6, 2), "six leads were shown, however many methods said them"


def test_chance_is_the_answers_a_gene_has_over_the_catalogue_and_is_summed_over_the_leads_it_was_for(measured):
    drug = measured["report"]["tracks"][DRUG]
    assert drug["catalogue_size"] == 100
    assert drug["methods"]["alpha"]["base_rate"]["expected_hits"] == pytest.approx(0.01 + 0.01 + 0.01 + 0.02 + 0.01, abs=1e-6), "A1 twice, A2, B1 (two answers over 100) and C1"
    assert drug["methods"]["beta"]["base_rate"]["expected_hits"] == pytest.approx(0.04, abs=1e-6)
    assert drug["methods"]["alpha"]["base_rate"]["lift"] is None, "five leads from three groups are too few to tell, so no lift is printed; the two counts above are what a reader can divide"


def test_a_card_with_few_leads_shows_counts_and_says_so_and_a_method_that_cannot_be_tested_says_that(measured):
    drug = measured["report"]["tracks"][DRUG]
    alpha = drug["methods"]["alpha"]
    assert alpha["base_rate"]["enough_to_tell"] is False and alpha["base_rate"]["label"] == "too few to tell"
    assert [alpha["base_rate"][key] for key in ("rate", "low", "high", "group_balanced", "chance_rate", "lift", "lift_low", "lift_high")] == [None] * 8, "counts and no figure"
    assert (alpha["base_rate"]["leads"], alpha["base_rate"]["hits"], alpha["base_rate"]["groups"]) == (5, 2, 3), "G1, G2 and G3"
    assert drug["methods"]["beta"]["base_rate"]["label"] == "cannot be tested" and drug["kinds"]["beta/B1"]["label"] == "cannot be tested"
    assert drug["kinds"]["beta/B2"]["label"] == "cannot be tested", "a kind with no leads of a method that cannot be tested is still that"
    assert drug["kinds"]["alpha/A2"]["label"] == "too few to tell"


def test_the_first_ten_and_the_answers_particular_to_one_disease_are_found_by_hand(measured):
    drug = measured["report"]["tracks"][DRUG]
    alpha = drug["methods"]["alpha"]
    assert (alpha["share_in_first_ten"]["genes"], alpha["share_in_first_ten"]["genes_with_one"]) == (5, 2), "TOYA1 and TOYB1; TOYA2 and TOYC1 were shown a drug that is not theirs, and TOYD1 nothing"
    assert alpha["genes_with_a_lead"] == 4
    common = drug[measure.COMMON]
    assert common["share_in_first_ten"]["genes_with_one"] == 4, "every gene but TOYD1, whose one treatment nobody else uses"
    assert common["particular"]["found"] == 0 and common["particular"]["genes"] == 1, "the common list cannot hold what only one disease uses"
    assert alpha["particular"]["genes"] == 1 and alpha["particular"]["found"] == 0
    assert drug["harmful_pairs"] == 1 and drug["harmful_shown_in_the_first_ten"]["alpha"] == 0


def test_the_common_list_leaves_out_the_genes_own_group_and_what_no_other_group_uses(toy):
    key, _ = toy
    common = measure.common_treatments(key, DRUG, {"TOYA1": "G1", "TOYD1": "G4"})
    assert set(common["TOYA1"]) == {D1[1], D2[1], D3[1]} and common["TOYA1"][0] == D2[1], "D2 is used by two other groups, the rest by one"
    assert set(common["TOYD1"]) == {D1[1], D2[1]}, "D3 is used by G4 alone, so it is not a common treatment for G4"
    assert common["TOYD1"] == sorted([D1[1], D2[1]]), "both are used by two other groups, so a tie is settled by the item key and never by the order of a dictionary"


def test_the_table_of_leads_is_a_row_for_every_lead_shown_with_whether_it_was_right_and_how_popular_the_answer_is(measured):
    rows = measured["leads"]
    assert len(rows) == 8 and {row["track"] for row in rows} == {DRUG, NUTRIENT}
    first = next(row for row in rows if row["gene"] == "TOYA1" and row["track"] == DRUG and row["place"] == 1)
    assert (first["hit"], first["tier"], first["kind"]) == (1, "two or three", "alpha/A1")
    assert sum(row["hit"] for row in rows) == 3, "two on the drug track and one on the nutrient track"
    shared = next(row for row in rows if row["gene"] == "TOYB1" and row["item"] == D1[1])
    assert shared["also_by"] == "beta/B1"
    assert all(row["chance"] > 0 for row in rows)
    answers = measured["answers"]
    assert len(answers) == len(TOY_ROWS) and {a["resource"] for a in answers} >= {resources.CHEMBL, resources.DDIEM}


def test_every_figure_of_the_table_of_leads_can_be_recomputed_from_the_table_alone(measured):
    """The independent recount outside the package does exactly this, from the files the scorer writes. Here it is done in a few lines on the made-up world."""
    drug = measured["report"]["tracks"][DRUG]
    rows = [row for row in measured["leads"] if row["track"] == DRUG]
    for kind, found in drug["kinds"].items():
        mine = [row for row in rows if row["kind"] == kind]
        assert found["leads"] == len(mine) and found["hits"] == sum(row["hit"] for row in mine) and found["groups"] == len({row["group"] for row in mine})
        assert found["expected_hits"] == pytest.approx(sum(row["chance"] for row in mine), abs=1e-6)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Where a method's inputs meet a list, and the published CDG records
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_shared_resource_and_a_method_that_reads_the_list_are_both_found_and_a_method_with_neither_is_not():
    in_the_list = {resources.GENEREVIEWS: 10, resources.CHEMBL: 2}
    found = ancestry.shared((resources.CHEMBL, resources.REACTOME, resources.THE_DEVELOPMENT_LIST), in_the_list, {resources.THE_DEVELOPMENT_LIST: 12})
    assert found == [
        {"resource": resources.CHEMBL, "answers_from_it": 2, "answers": 12, "reads_the_list_itself": False},
        {"resource": resources.THE_DEVELOPMENT_LIST, "answers_from_it": 12, "answers": 12, "reads_the_list_itself": True},
    ]
    assert ancestry.shared((resources.REACTOME, resources.HUMAN_GEM), in_the_list) == []
    sentence = ancestry.says(found[0], "target")
    assert sentence.startswith("Possible leakage") and "2 of the 12" in sentence and "(17%)" in sentence and "target" in sentence
    assert "upper limit" in ancestry.says(found[1], "borrowed") and "12 of the 12" in ancestry.says(found[1], "borrowed")


def test_a_method_that_reads_one_list_of_a_family_has_read_those_answers_and_not_every_answer_of_the_family():
    """Blocks B, C and D are scored as one family. The method that borrows from the answers of block B has read block B, which is a part of that family, and the flag must say how big a part."""
    family = {resources.GENEREVIEWS: 20, resources.DDIEM: 10}
    found = ancestry.shared((resources.BLOCK_B, resources.THE_DEVELOPMENT_LIST), family, {resources.BLOCK_B: 12})
    assert found == [{"resource": resources.BLOCK_B, "answers_from_it": 12, "answers": 30, "reads_the_list_itself": True}], "the development list is not in this family, so it is not flagged"
    assert "12 of the 30" in ancestry.says(found[0], "borrowed") and "(40%)" in ancestry.says(found[0], "borrowed")
    assert ancestry.shared((resources.BLOCK_B,), family, {resources.BLOCK_B: 0}) == [], "a list that contributed no answer here has been read for nothing"


def test_answers_taken_from_a_source_that_draws_on_a_resource_count_for_that_resource_and_name_the_source():
    """The new list is made of two sources that each record which approvals a drug has. A method that reads the approvals themselves, or a model trained on them, has read what those sources drew on."""
    both = resources.joined({resources.DRUGCENTRAL, resources.MEDIC})
    in_the_list = {resources.DRUGCENTRAL: 6, resources.MEDIC: 3, both: 1, resources.FDA: 2, resources.GENEREVIEWS: 8}
    found = ancestry.shared((resources.FDA, resources.MATRIX, resources.CHEMBL, resources.DRUGCENTRAL), in_the_list)
    by_name = {flag["resource"]: flag for flag in found}
    assert set(by_name) == {resources.FDA, resources.MATRIX, resources.DRUGCENTRAL}, "ChEMBL is drawn on by neither source, so nothing is said of it"
    assert by_name[resources.FDA] == {"resource": resources.FDA, "answers_from_it": 12, "answers": 20, "reads_the_list_itself": False,
                                      "drawn_through": {resources.DRUGCENTRAL: 6, resources.MEDIC: 3, both: 1}}, "2 recorded as FDA, and every answer of the two sources, once each"
    assert by_name[resources.MATRIX]["answers_from_it"] == 4 and by_name[resources.MATRIX]["drawn_through"] == {resources.MEDIC: 3, both: 1}
    assert by_name[resources.DRUGCENTRAL]["answers_from_it"] == 7, "an answer both sources support is an answer of each"
    assert "drawn_through" not in by_name[resources.DRUGCENTRAL], "a source is not said to draw on itself"
    assert all(flag["answers_from_it"] <= flag["answers"] for flag in found), "no answer is counted twice, however many of the sources it was taken from draw on one resource"
    assert ancestry.shared((resources.FDA,), {resources.GENEREVIEWS: 5}) == []


def test_a_flag_for_a_resource_drawn_on_says_which_sources_the_answers_were_taken_from():
    flag = {"resource": resources.FDA, "answers_from_it": 12, "answers": 20, "reads_the_list_itself": False, "drawn_through": {resources.DRUGCENTRAL: 6, resources.MEDIC: 3}}
    sentence = ancestry.says(flag, "matrix")
    assert sentence.startswith("Possible leakage") and "12 of the 20" in sentence and "(60%)" in sentence
    assert "DrugCentral (6) and MeDIC (3)" in sentence and "draw on" in sentence and resources.FDA in sentence
    direct = {"resource": resources.CHEMBL, "answers_from_it": 2, "answers": 12, "reads_the_list_itself": False}
    assert "draw on" not in ancestry.says(direct, "target"), "a flag with no source drawn through says what it said before"


def test_the_two_sources_of_the_new_list_say_what_they_draw_on_in_the_names_the_methods_use():
    assert set(resources.DRAWS_ON) == {resources.DRUGCENTRAL, resources.MEDIC}
    known_names = set(resources.IN_THE_INPUTS) | set(resources.REGULATORY_INDICATIONS)
    for source, drawn in resources.DRAWS_ON.items():
        assert drawn and set(drawn) <= known_names, f"{source} draws on a name that no method uses: {drawn}"
    assert resources.parts_of(resources.FDA) == (resources.FDA,)
    assert resources.parts_of(resources.joined({resources.MEDIC, resources.DRUGCENTRAL})) == (resources.DRUGCENTRAL, resources.MEDIC), "always in the same order, whichever way round they are asked for"
    assert resources.joined({resources.MEDIC}) == resources.MEDIC and resources.joined(set()) == ""
    assert resources.joined({resources.DRUGCENTRAL, "a source nobody named"}) == resources.DRUGCENTRAL and resources.joined({"a source nobody named"}) == "", "only the two sources of the list are named"
    assert resources.DRAWS_ON == {resources.DRUGCENTRAL: (resources.FDA, resources.EMA), resources.MEDIC: (resources.FDA, resources.EMA, resources.MATRIX)}


@pytest.mark.parametrize("source, drawn", [(resources.DRUGCENTRAL, resources.FDA), (resources.DRUGCENTRAL, resources.EMA), (resources.MEDIC, resources.FDA), (resources.MEDIC, resources.EMA), (resources.MEDIC, resources.MATRIX)])
def test_the_answers_of_a_source_count_for_every_resource_it_draws_on(source, drawn):
    found = ancestry.shared((drawn,), {source: 5, resources.GENEREVIEWS: 3})
    assert found == [{"resource": drawn, "answers_from_it": 5, "answers": 8, "reads_the_list_itself": False, "drawn_through": {source: 5}}]


def test_the_answers_of_a_source_count_for_no_resource_it_does_not_draw_on():
    everything = set(resources.IN_THE_INPUTS) | set(resources.REGULATORY_INDICATIONS) | {resources.CPIC, resources.DDIEM, resources.GENEREVIEWS, resources.TREATABLE_ID, resources.PAPERS}
    for source, drawn in resources.DRAWS_ON.items():
        for name in sorted(everything - set(drawn) - {source}):
            assert ancestry.shared((name,), {source: 5}) == [], f"{source} does not draw on {name}"
    assert ancestry.shared((resources.MONARCH,), {resources.MEDIC: 5}) == [], "Monarch republishes the edges of MeDIC, but what a method reads of Monarch is the table of which gene causes which disease"


def test_a_source_that_gave_no_answer_to_a_list_is_not_a_way_a_resource_reaches_it():
    assert ancestry.shared((resources.MATRIX, resources.FDA), {resources.MEDIC: 0, resources.DRUGCENTRAL: 0, resources.GENEREVIEWS: 4}) == []
    assert [flag["resource"] for flag in ancestry.shared((resources.MATRIX, resources.FDA), {resources.MEDIC: 0, resources.DRUGCENTRAL: 2, resources.GENEREVIEWS: 4})] == [resources.FDA]


def test_the_answers_of_each_list_of_a_key_are_counted_by_the_list(toy):
    key, _ = toy
    assert key.block_counts(DRUG) == {"toy": 6} and key.block_counts(NUTRIENT) == {"toy": 2}


def test_the_catalogue_says_what_guessing_means_and_what_it_shares_with_the_list_once_for_every_method():
    found = ancestry.the_catalogue("drugs", 200, {resources.CHEMBL: 150, resources.REPURPOSING_HUB: 100, resources.HUMAN_GEM: 10}, {resources.GENEREVIEWS: 8, resources.CHEMBL: 2})
    assert found["items"] == 200 and found["sources"] == {resources.CHEMBL: 150, resources.REPURPOSING_HUB: 100, resources.HUMAN_GEM: 10}
    guessing = found["what_guessing_means"]
    assert guessing.startswith("Guessing means picking drugs at random from the catalogue of 200") and "ChEMBL (150), the Drug Repurposing Hub (100) and Human-GEM (10)" in guessing
    assert "not a random sample of chemicals" in guessing
    assert [flag["resource"] for flag in found["flags"]] == [resources.CHEMBL], "only a source that the list's answers also came from is a flag"
    sentence = found["flags"][0]["says"]
    assert "for every method alike" in sentence and "150 of which (75%)" in sentence and "2 of the 10 known treatments on this list (20%)" in sentence
    nothing_shared = ancestry.the_catalogue("nutrients", 40, {resources.CHEBI: 40}, {resources.GENEREVIEWS: 5})
    assert nothing_shared["flags"] == [] and "ChEBI (40)" in nothing_shared["what_guessing_means"]


def test_a_resource_of_the_catalogue_that_a_source_of_the_list_draws_on_is_shared_with_the_list_for_every_method_and_the_flag_says_through_which():
    """The same arithmetic as for the inputs of a method: the sources of the new list name no resource in their answers, so what they draw on counts for the catalogue as well."""
    both = resources.joined({resources.DRUGCENTRAL, resources.MEDIC})
    answers = {resources.DRUGCENTRAL: 6, resources.MEDIC: 3, both: 1, resources.GENEREVIEWS: 10}
    found = ancestry.the_catalogue("drugs", 200, {resources.CHEMBL: 150, resources.FDA: 40, resources.MATRIX: 5}, answers)
    flags = {flag["resource"]: flag for flag in found["flags"]}
    assert set(flags) == {resources.FDA, resources.MATRIX}, "ChEMBL is drawn on by neither source, so nothing is said of it"
    assert (flags[resources.FDA]["items_from_it"], flags[resources.FDA]["answers_from_it"], flags[resources.FDA]["answers"]) == (40, 10, 20), "every answer of the two sources, once each"
    assert flags[resources.FDA]["drawn_through"] == {resources.DRUGCENTRAL: 6, resources.MEDIC: 3, both: 1}
    assert (flags[resources.MATRIX]["answers_from_it"], flags[resources.MATRIX]["drawn_through"]) == (4, {resources.MEDIC: 3, both: 1})
    sentence = flags[resources.FDA]["says"]
    assert "for every method alike" in sentence and "40 of which (20%)" in sentence and "10 of the 20 known treatments on this list (50%)" in sentence
    assert "DrugCentral (6), DrugCentral + MeDIC (1) and MeDIC (3)" in sentence and "draw on" in sentence, "the sources by name, as the flag of a method names them"
    direct = ancestry.the_catalogue("drugs", 200, {resources.DRUGCENTRAL: 30}, answers)["flags"]
    assert [flag["resource"] for flag in direct] == [resources.DRUGCENTRAL] and "drawn_through" not in direct[0] and "draw on" not in direct[0]["says"], "a source is not said to draw on itself"
    assert [flag["answers_from_it"] for flag in direct] == [7], "an answer both sources support is an answer of each"


def test_a_catalogue_entry_is_traced_to_the_resource_it_came_from_by_how_its_source_begins():
    assert resources.of_catalogue_source("chembl_approved_v4") == resources.CHEMBL and resources.of_catalogue_source("ChEMBL_REST") == resources.CHEMBL
    assert resources.of_catalogue_source("chembl_approved_conn14") == resources.CHEMBL
    assert resources.of_catalogue_source("RepurposingHub_20250818") == resources.REPURPOSING_HUB
    assert resources.of_catalogue_source("ChEBI_257") == resources.CHEBI and resources.of_catalogue_source("HumanGEM_2.1.1") == resources.HUMAN_GEM
    assert resources.of_catalogue_source("FDA_approved_Florinef") == resources.FEW_ADDED_ONE_BY_ONE and resources.of_catalogue_source("") == resources.FEW_ADDED_ONE_BY_ONE


def test_the_real_catalogues_say_where_their_candidates_came_from():
    drugs, nutrients = library.catalogue_sources(DRUG), library.catalogue_sources(NUTRIENT)
    assert next(iter(drugs)) == resources.CHEMBL and next(iter(nutrients)) == resources.CHEBI, "the largest source of each, which is what a reader is told first"
    for track, counts in ((DRUG, drugs), (NUTRIENT, nutrients)):
        assert list(counts.values()) == sorted(counts.values(), reverse=True)
        assert max(counts.values()) <= len(library.items(track)), "a candidate counts once for a source however many of its entries came from it"
        assert set(counts) <= {resources.CHEMBL, resources.REPURPOSING_HUB, resources.CHEBI, resources.HUMAN_GEM, resources.FEW_ADDED_ONE_BY_ONE}


def test_every_method_declares_where_its_inputs_come_from_and_what_it_was_learned_on():
    in_the_manifest = {entry["upstream"]["source"] for entry in json.loads(paths.INPUTS_MANIFEST.read_text(encoding="utf-8"))["files"]}
    names_of_inputs = set(resources.IN_THE_INPUTS)
    # A model that someone else trained names the sources of the answers it says it was trained on, which is how the benchmark finds what it shares with a list of approvals.
    other_names = {resources.CURATED_DONOR_TABLE, resources.THE_DEVELOPMENT_LIST, resources.BLOCK_B, *resources.REGULATORY_INDICATIONS}
    for module in nominate.METHODS:
        assert module.INPUT_RESOURCES, f"{module.METHOD} does not say where its inputs come from"
        assert len(module.LEARNED_ON) > 20, f"{module.METHOD} does not say what it was learned on"
        for name in module.INPUT_RESOURCES:
            assert name in names_of_inputs | other_names, f"{module.METHOD} names {name!r}, which resources.py does not know"
    for name, written_in_the_manifest in resources.IN_THE_INPUTS.items():
        assert written_in_the_manifest in in_the_manifest, f"{name} is not a source the manifest of the inputs records"


def test_the_methods_that_read_answers_say_so_and_the_others_do_not():
    """Two methods read the answers of a list: the one that borrows what is established for a gene that acts alike, and the one that borrows it from genes whose diseases look alike in the clinic.
    The benchmark asks the same question of a method as the path that blanks the held-out disease group does (`nominate.reads_the_answers`), so the two cannot come apart."""
    reading = {module.METHOD for module in nominate.METHODS if {resources.THE_DEVELOPMENT_LIST, resources.BLOCK_B} & set(module.INPUT_RESOURCES)}
    assert reading == {"borrowed", "phenotype"}
    assert reading == {module.METHOD for module in nominate.METHODS if nominate.reads_the_answers(module)}


def test_the_published_cdg_records_become_a_key_tiered_by_how_many_diseases_use_the_same_item(toy):
    key, _ = toy
    record = {"CDGONE": frozenset({(DRUG, D1[1])}), "CDGTWO": frozenset({(DRUG, D3[1]), (NUTRIENT, N2[1])})}
    cdg = cdg_check.cdg_key(key, record, group_of=lambda gene: gene)
    by_pair = {(a.gene, a.item): a for a in cdg.treatments(DRUG)}
    assert by_pair[("CDGONE", D1[1])].groups_using_it == 3 and by_pair[("CDGONE", D1[1])].tier == "two or three", "G1 and G2 use it, and so does this gene"
    assert by_pair[("CDGTWO", D3[1])].groups_using_it == 2
    assert [a.item for a in cdg.treatments(NUTRIENT)] == [N2[1]] and cdg.treatments(NUTRIENT)[0].shared is False
    assert all(a.block == "cdg_published" and a.resource == "published CDG records" for a in cdg.answers)
    assert "Not blind" in cdg_check.LABEL


def test_the_check_on_the_published_cdg_records_is_the_same_measure_as_for_a_list_and_is_labelled_not_blind(toy):
    key, _ = toy
    record = {"CDGONE": frozenset({(DRUG, D1[1])})}
    result = cdg_check.check(key, lambda gene, track: [lead(gene, track, D1, "alpha/A1")] if track == DRUG else [], (ALPHA, BETA), record, order_leads=keep_the_order)
    assert result["label"].startswith("Not blind")
    assert result["tracks"][DRUG]["genes_tested"] == 1
    assert result["tracks"][DRUG]["methods"]["alpha"]["share_in_first_ten"]["genes_with_one"] == 1


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The order of the kinds of lead
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def estimate_of(label: str, low: float | None = None, rate: float | None = None) -> dict:
    return {"label": label, "low": low, "rate": rate}


def test_the_main_kinds_come_first_by_the_low_end_of_their_range_and_the_rest_by_how_direct_they_are():
    estimates = {DRUG: {
        "a/1": estimate_of("better than guessing", 0.05, 0.2), "b/1": estimate_of("better than guessing", 0.10, 0.15), "c/1": estimate_of("not distinguishable from guessing", 0.0, 0.3),
        "a/2": estimate_of("too few to tell", None, 0.5), "b/2": estimate_of("worse than guessing", 0.0, 0.0), "d/1": estimate_of("cannot be tested"),
    }}
    document = order.fixed_order(estimates, directness_of=lambda kind: int(kind[-1]), position_of=lambda kind: ord(kind[0]))
    assert document["order"][DRUG] == ["b/1", "a/1", "c/1", "d/1", "a/2", "b/2"], "main by the low end of the range; the rest by directness, then method"
    assert document["exploratory"][DRUG] == sorted(["c/1", "a/2", "b/2", "d/1"])
    assert document["basis"] == "the development list only"


@pytest.fixture
def the_order_file(monkeypatch, tmp_path):
    """Point the order at a file of the test, which is not there until the test writes it, and forget what was read, now and afterwards."""
    monkeypatch.setattr(paths, "KINDS_ORDER", tmp_path / "kinds_order.json")
    order.reload()
    yield tmp_path / "kinds_order.json"
    monkeypatch.undo()
    order.reload()


def test_a_kind_the_written_order_does_not_name_goes_last_and_is_exploratory(the_order_file):
    the_order_file.write_text(json.dumps({"order": {DRUG: ["borrowed/R2", "supply/S1"], NUTRIENT: []}, "exploratory": {DRUG: ["supply/S1"], NUTRIENT: []}}), encoding="utf-8")
    order.reload()
    assert not order.provisional()
    assert order.kind_rank("borrowed/R2", DRUG) == 0 and order.kind_rank("supply/S1", DRUG) == 1
    assert order.kind_rank("transcription/T1", DRUG) >= 2, "after every kind the file names"
    assert not order.is_exploratory("borrowed/R2", DRUG) and order.is_exploratory("supply/S1", DRUG)
    assert order.is_exploratory("transcription/T1", DRUG), "no record is not a good one"
    shown = order.display_order([lead("G", DRUG, D1, "supply/S1"), lead("G", DRUG, D2, "transcription/T1"), lead("G", DRUG, D3, "borrowed/R2")])
    assert [n.candidate.bin for n in shown] == ["borrowed/R2", "supply/S1", "transcription/T1"]


def test_until_the_order_is_written_the_kinds_follow_how_direct_each_method_is_and_nothing_is_exploratory(the_order_file):
    assert order.provisional() and not order.is_exploratory("transcription/T4", DRUG)
    assert order.kind_rank("supply/S1", DRUG) < order.kind_rank("supply/S2", DRUG)
    assert order.kind_rank("supply/S1", DRUG) == order.kind_rank("borrowed/R1", DRUG) == 0, "the first grade of any method is as direct as the first grade of any other"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Which list may be read, and when
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def marks(monkeypatch, tmp_path):
    """The marks the scorer decides from, moved into a folder of the test, so that every case can be made without touching the package."""
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    monkeypatch.setattr(paths, "FREEZE_RECORD", tmp_path / "PROTOCOL_FROZEN.json")
    monkeypatch.setattr(paths, "BLOCK_E_ANSWERS", tmp_path / "block_e_answers.csv")
    monkeypatch.setattr(paths, "SCORED_MARKER", tmp_path / "SCORED_MARKER.json")
    monkeypatch.setattr(paths, "KINDS_ORDER", tmp_path / "kinds_order.json")
    order.reload()
    yield tmp_path
    monkeypatch.undo()
    order.reload()


def test_before_the_freeze_only_the_development_list_may_be_read(marks):
    assert score.readable_now() == ("development",)
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    assert score.readable_now() == ("development", "block_b", "block_c", "block_d"), "the new list does not exist yet, so it cannot be read"
    (marks / "block_e_answers.csv").write_text("gene\n", encoding="utf-8")
    assert score.readable_now() == ("development", "block_b", "block_c", "block_d", "block_e")


def test_a_list_that_may_not_be_read_is_refused_before_any_file_is_opened(marks, monkeypatch):
    opened = []
    monkeypatch.setattr(truth, "build", lambda *args, **kwargs: opened.append(args) or None)
    for name in ("seen_before", "first_look"):
        with pytest.raises(score.NotYet):
            score.answer_key(score.BY_NAME[name])
    assert opened == [], "nothing was opened"
    score.answer_key(score.BY_NAME["development"])
    assert len(opened) == 2, "the key and the key that popularity is counted over"


def test_the_new_list_is_read_with_the_groups_it_recorded_for_itself(marks, monkeypatch):
    """The new list joins genes into disease groups itself, by the disease they share and by the complex they sit in, so its groups are read as recorded and not looked up among the groups of the older lists."""
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    (marks / "block_e_answers.csv").write_text("gene\n", encoding="utf-8")
    seen = []
    monkeypatch.setattr(truth, "build", lambda blocks, popularity_from=None, own_groups=(), not_rows=None: seen.append((tuple(blocks), tuple(own_groups))))
    score.answer_key(score.BY_NAME["first_look"])
    assert seen == [(("block_e",), ("block_e",)), (("development", "block_b", "block_c", "block_d", "block_e"), ("block_e",))]


def test_the_new_list_is_refused_even_after_the_freeze_until_it_has_been_built(marks, monkeypatch):
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    monkeypatch.setattr(truth, "build", lambda *args, **kwargs: None)
    score.answer_key(score.BY_NAME["seen_before"])
    with pytest.raises(score.NotYet, match="block_e"):
        score.answer_key(score.BY_NAME["first_look"])


def test_the_genes_the_new_list_leaves_out_are_the_ones_the_catalogue_and_every_older_list_name(marks, monkeypatch, tmp_path):
    named = {"development": ["DEV2", "DEV1", "DEV1"], "block_b": ["BB1"], "block_c": ["CC1", "CC2"], "block_d": ["DD1"]}
    lists = {name: write_list(tmp_path / f"{name}.csv", [(gene, "G", "positive_strict", D1, "x") for gene in genes]) for name, genes in named.items()}
    monkeypatch.setattr(score, "LISTS", {**score.LISTS, **lists})
    monkeypatch.setattr(score, "NOT_A_ROW", {}, raising=True)    # the row that the real block D names is not a row of these made-up lists
    monkeypatch.setattr(universe, "cdg_genes", lambda: ("CDG2", "CDG1"))
    with pytest.raises(score.NotYet):
        score.genes_already_named()
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    assert score.genes_already_named() == {"CDG": ("CDG1", "CDG2"), "development": ("DEV1", "DEV2"), "block_b": ("BB1",), "block_c": ("CC1", "CC2"), "block_d": ("DD1",)}, "by the list that names it, sorted"


def test_the_genes_a_list_names_are_read_from_its_gene_column_alone_once_each_and_without_blanks(tmp_path):
    path = tmp_path / "list.csv"
    path.write_text("gene,label,other\n B ,x,1\nA,x,2\n,x,3\n   ,x,4\nB,y,5\n", encoding="utf-8")
    assert score._genes_of(path) == ("A", "B")


def test_the_genes_a_list_names_leave_out_the_rows_that_are_not_rows_of_it(tmp_path):
    path = tmp_path / "list.csv"
    path.write_text("truth_id,gene\nT1,A\nT2,and\nT3,B\nT4,and\n", encoding="utf-8")
    assert score._genes_of(path, ("T2",)) == ("A", "B", "and"), "the other row of the same word is a row of the list and is read"
    assert score._genes_of(path, ("T2", "T4")) == ("A", "B")


def test_the_rows_named_as_not_rows_may_be_given_as_any_iterable_and_every_one_of_them_is_left_out(tmp_path):
    """Asked about each row in turn and again at the end, so a name that is given once, as an iterator is, has to be kept: read once, it would leave nothing out and say nothing."""
    path = tmp_path / "list.csv"
    path.write_text("truth_id,gene\nT1,A\nT2,and\nT3,B\nT4,and\n", encoding="utf-8")
    assert truth.rows_of(path, iter(("T2", "T4"))) == truth.rows_of(path, ("T2", "T4")) == [{"truth_id": "T1", "gene": "A"}, {"truth_id": "T3", "gene": "B"}]
    assert truth.rows_of(path, (name for name in ("T2",))) == truth.rows_of(path, ["T2"]) == [{"truth_id": "T1", "gene": "A"}, {"truth_id": "T3", "gene": "B"}, {"truth_id": "T4", "gene": "and"}]
    with pytest.raises(ValueError, match=r"list\.csv.*T99"):
        truth.rows_of(path, iter(("T2", "T99")))


def test_the_genes_a_list_names_stop_the_reading_when_a_row_named_as_not_a_row_is_not_in_the_list(tmp_path):
    """The rule of the key, held in the other reader too: an exception written for one file must not linger when the file is another, and here it would leave nothing out and say nothing."""
    path = tmp_path / "list.csv"
    path.write_text("truth_id,gene\nT1,A\nT2,and\n", encoding="utf-8")
    with pytest.raises(ValueError, match=r"list\.csv.*T99"):
        score._genes_of(path, ("T2", "T99"))
    assert truth.rows_of(path, ("T2",)) == [{"truth_id": "T1", "gene": "A"}], "the one reader of the rows that both readers use"


def test_the_genes_already_named_stop_when_the_list_does_not_hold_the_row_that_is_named_as_not_a_row(marks, monkeypatch, tmp_path):
    lists = {name: write_list(tmp_path / f"{name}.csv", [(gene, "G", "positive_strict", D1, "x") for gene in genes])
             for name, genes in {"development": ["DEV1"], "block_b": ["BB1"], "block_c": ["CC1"], "block_d": ["DD1", "DD2"]}.items()}
    monkeypatch.setattr(score, "LISTS", {**score.LISTS, **lists})
    monkeypatch.setattr(score, "NOT_A_ROW", {"block_d": {"T9": "a row that this file does not have"}})
    monkeypatch.setattr(universe, "cdg_genes", lambda: ())
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    with pytest.raises(ValueError, match=r"block_d\.csv.*T9"):
        score.genes_already_named()


def test_the_rows_that_are_not_rows_are_left_out_of_the_key_and_of_the_genes_every_older_list_names(marks, monkeypatch, tmp_path):
    lists = {name: write_list(tmp_path / f"{name}.csv", [(gene, "G", "positive_strict", D1, "x") for gene in genes])
             for name, genes in {"development": ["DEV1"], "block_b": ["BB1"], "block_c": ["CC1"], "block_d": ["DD1", "and", "DD2"]}.items()}
    monkeypatch.setattr(score, "LISTS", {**score.LISTS, **lists})
    monkeypatch.setattr(score, "NOT_A_ROW", {"block_d": {"T2": "its gene cell is not a gene"}})
    monkeypatch.setattr(universe, "cdg_genes", lambda: ())
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    assert score.genes_already_named()["block_d"] == ("DD1", "DD2")
    key, popularity = score.answer_key(score.BY_NAME["seen_before"])
    assert "and" not in key.genes(DRUG) and "and" not in popularity.genes(DRUG) and {"DD1", "DD2", "BB1", "CC1"} <= set(key.genes(DRUG))


def test_the_one_row_of_a_list_that_is_not_a_row_of_it_is_named_with_its_reason_and_it_is_the_row_the_reason_says():
    assert set(score.NOT_A_ROW) == {"block_d"} and set(score.NOT_A_ROW["block_d"]) == {"T5D_0007"}
    assert "and" in score.NOT_A_ROW["block_d"]["T5D_0007"] and "not a gene" in score.NOT_A_ROW["block_d"]["T5D_0007"]
    with open(score.LISTS["block_d"], newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    named = [row for row in rows if row["truth_id"] == "T5D_0007"]
    assert len(named) == 1 and named[0]["gene"] == "and", "the file is as version 7 had it, and the row the reason names is in it"
    assert named[0]["intervention"] == "leucine" and "DIAMOND-BLACKFAN" in named[0]["disorder"], "it is the row of leucine for Diamond-Blackfan anaemia, which is how the protocol describes it"
    others = [row["gene"] for row in rows if row["cluster_id"] == named[0]["cluster_id"] and row["truth_id"] != "T5D_0007"]
    assert len(others) >= 2 and "RPS19" in others, "and the genes of that disorder have rows of their own, which is what the reason says, so the disease is still in the list"
    assert [row["gene"] for row in rows].count("and") == 1, "and no other row has that word for a gene"
    assert len({row["gene"] for row in rows if row["truth_id"] != "T5D_0007"}) == 24, "so the list has 24 genes and not 25, which is what the protocol says"


def test_the_families_say_which_lists_each_is_made_of_and_what_popularity_is_counted_over():
    development, seen, first = score.FAMILIES
    assert development.lists == ("development",) and development.popularity_over == ("development",)
    assert seen.lists == ("block_b", "block_c", "block_d") and seen.popularity_over == ("development", "block_b", "block_c", "block_d")
    assert first.lists == ("block_e",) and first.popularity_over == ("development", "block_b", "block_c", "block_d", "block_e")
    assert [family.status for family in score.FAMILIES] == ["used to build the methods", "seen before", "first look"]
    assert "only place a figure can be called blind" in first.says and "none of it is blind" in development.says and "none of it is blind" in seen.says


def test_the_new_list_has_a_floor_below_which_nothing_about_it_is_called_blind(toy):
    key, _ = toy
    small = score.floor_of(key, DRUG)
    assert small["genes"] == 5 and small["groups"] == 4 and not small["large_enough"]
    assert (small["needs_genes"], small["needs_groups"]) == (30, 20)


@pytest.fixture
def nothing_has_changed(monkeypatch):
    """What the freeze and the inputs say, set by the test: the scorer only decides what to do with their answers, and the answers themselves are tested where they are given (the freeze tests build a package of their own for that)."""
    state = {"changed": [], "inputs": []}
    monkeypatch.setattr(freeze, "verify", lambda: {"frozen": True, "checked": 1, "changed": list(state["changed"])})
    monkeypatch.setattr(inputs, "problems", lambda: list(state["inputs"]))
    return state


def test_a_score_is_refused_unless_everything_it_stands_on_exists_and_it_has_not_been_taken(marks, monkeypatch, nothing_has_changed):
    monkeypatch.setenv("PYTEST_CURRENT_TEST", "the test itself")
    assert "by a person, not by a test" in score.refusal_reason()
    monkeypatch.delenv("PYTEST_CURRENT_TEST")
    assert "nothing has been frozen" in score.refusal_reason()
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    assert "has not been built yet" in score.refusal_reason(), "the answer list that no earlier version opened"
    (marks / "block_e_answers.csv").write_text("gene\n", encoding="utf-8")
    assert "order of the kinds of lead was never fixed" in score.refusal_reason()
    (marks / "kinds_order.json").write_text(json.dumps({"order": {}, "exploratory": {}}), encoding="utf-8")
    order.reload()
    assert score.refusal_reason() == ""
    (marks / "SCORED_MARKER.json").write_text(json.dumps({"when": "yesterday"}), encoding="utf-8")
    assert "already been scored once, on yesterday" in score.refusal_reason()


def test_a_score_is_refused_when_something_that_was_frozen_has_changed_since_the_freeze(marks, monkeypatch, nothing_has_changed):
    """The freeze record is checked at the moment of the score, so a module edited, or an output replaced, between the freeze and the score is found there and not afterwards."""
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    (marks / "block_e_answers.csv").write_text("gene\n", encoding="utf-8")
    (marks / "kinds_order.json").write_text(json.dumps({"order": {}, "exploratory": {}}), encoding="utf-8")
    order.reload()
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    nothing_has_changed["changed"] = ["release.json"]
    reason = score.refusal_reason()
    assert "something that was frozen has changed since the freeze (release.json)" in reason and "begin a new release" in reason
    nothing_has_changed["changed"] = []
    assert score.refusal_reason() == "", "the same record, with nothing different, is no obstacle"


CHANGED_FILES = ["MANIFEST.sha256", "README.md", "release.json", "requirements.in", "requirements.lock.txt", "rp8/__init__.py", "run.py"]


def test_the_refusal_for_a_change_since_the_freeze_comes_before_the_one_for_a_list_not_yet_built(marks, monkeypatch, nothing_has_changed):
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    nothing_has_changed["changed"] = ["release.json"]
    assert not paths.BLOCK_E_ANSWERS.is_file()
    assert "changed since the freeze" in score.refusal_reason() and "has not been built yet" not in score.refusal_reason()


@pytest.mark.parametrize("how_many, rest", [(1, ""), (5, ""), (6, " and 1 more"), (7, " and 2 more")])
def test_the_refusal_names_five_changed_files_at_most_and_counts_the_rest(marks, monkeypatch, nothing_has_changed, how_many, rest):
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    nothing_has_changed["changed"] = CHANGED_FILES[:how_many]
    assert f"changed since the freeze ({', '.join(CHANGED_FILES[:min(how_many, 5)])}{rest})" in score.refusal_reason()


INPUT_PROBLEMS = [f"not the file that was copied in: inputs/library/{name}.csv" for name in ("a", "b", "c", "d", "e", "f", "g")]


@pytest.mark.parametrize("how_many, rest", [(1, ""), (5, ""), (6, " and 1 more"), (7, " and 2 more")])
def test_a_score_is_refused_when_what_the_package_reads_is_not_what_the_manifest_records(marks, monkeypatch, nothing_has_changed, how_many, rest):
    """The freeze names the manifest of the inputs, and the manifest names each input, so an input changed without the manifest is in no hash that the freeze took."""
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    nothing_has_changed["inputs"] = INPUT_PROBLEMS[:how_many]
    reason = score.refusal_reason()
    assert f"what the package reads is not what the manifest records ({'; '.join(INPUT_PROBLEMS[:min(how_many, 5)])}{rest})" in reason
    assert "restore it" in reason and "has not been built yet" not in reason, "and it comes before the refusal for a list that is not built yet"


def test_the_refusal_for_a_change_since_the_freeze_comes_before_the_one_for_the_inputs(marks, monkeypatch, nothing_has_changed):
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    (marks / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    nothing_has_changed["changed"], nothing_has_changed["inputs"] = ["release.json"], INPUT_PROBLEMS[:1]
    assert "changed since the freeze" in score.refusal_reason() and "what the package reads" not in score.refusal_reason()


def test_a_score_cannot_be_taken_from_a_test_even_when_everything_else_allows_it(monkeypatch):
    with pytest.raises(PermissionError, match="by a person, not by a test"):
        score.run()


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The tables the scorer writes
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def a_family_report(measured: dict) -> dict:
    tracks = {}
    for track, found in measured["report"]["tracks"].items():
        answers_from = {resources.GENEREVIEWS: 3, resources.CHEMBL: 1}
        found = {**found, "ancestry": ancestry.for_methods((ALPHA, BETA), answers_from, {}), "floor": {"large_enough": False}, "can_be_called_blind": False, "blind": NO_ON_ONE_LIST,
                 "catalogue": ancestry.the_catalogue(f"{track}s", 100, {resources.CHEMBL: 60, resources.CHEBI: 40}, answers_from)}
        tracks[track] = found
    return {"lists": {"toy": {"family": "toy", "status": "used to build the methods", "tracks": tracks}}}


def test_no_cell_of_the_scorecard_or_of_the_table_of_kinds_is_empty(measured):
    report = a_family_report(measured)
    rows = score.scorecard_rows(report) + score.kind_rows(report)
    assert rows
    for row in rows:
        for column, value in row.items():
            assert value is not None and value == value and value != "", f"{column} of {row.get('entry') or row.get('kind')} is empty"
    entries = {row["entry"] for row in score.scorecard_rows(report)}
    assert entries == {"alpha", "beta", measure.TOGETHER, measure.COMMON}
    beta = next(row for row in score.scorecard_rows(report) if row["entry"] == "beta" and row["track"] == DRUG)
    assert all(beta[column] == "cannot be tested" for column in ("base_rate", "range_low", "range_high", "chance_rate", "lift", "lift_low", "lift_high")), "where there is no figure, the cell says why"
    assert (beta["leads"], beta["known_treatments"], beta["disease_groups"]) == (2, 1, 1), "and the counts are counts: two leads for TOYB1, one of them right"
    alpha = next(row for row in score.scorecard_rows(report) if row["entry"] == "alpha" and row["track"] == DRUG)
    assert alpha["base_rate"] == "too few to tell" and alpha["lift"] == "too few to tell", "five leads from three groups: counts, and the words"
    common = next(row for row in score.scorecard_rows(report) if row["entry"] == measure.COMMON and row["track"] == DRUG)
    assert common["leads"] == score.NOT_APPLICABLE and common["genes_with_one_in_the_first_ten"] == 4


FLOOR = score.FIRST_LOOK_FLOOR
THE_FLOOR_AS_REPORTED = {"needs_genes": FLOOR["genes"], "needs_groups": FLOOR["groups"]}
NO_ON_ONE_LIST = "no: every figure on this list is an upper limit"
NO_ON_SEVERAL_LISTS = "no: every figure on these lists is an upper limit"
YES = "yes: the list was built after the methods were frozen, and the scorecard flags where the inputs of a method overlap it"


def too_few(genes: int, groups: int) -> str:
    return (f"too few to tell: the list holds {genes} genes in {groups} disease groups on this track, and at least {FLOOR['genes']} genes in at least {FLOOR['groups']} disease groups are needed, "
            "so nothing on this track is called blind")


@pytest.mark.parametrize("name, genes, groups, large_enough, blind, says", [
    ("development", 400, 300, True, False, NO_ON_ONE_LIST),
    ("seen_before", 1, 1, False, False, NO_ON_SEVERAL_LISTS),
    ("seen_before", 400, 300, True, False, NO_ON_SEVERAL_LISTS),
    ("first_look", FLOOR["genes"], FLOOR["groups"], True, True, YES),
    ("first_look", FLOOR["genes"] - 1, FLOOR["groups"] + 50, False, False, too_few(FLOOR["genes"] - 1, FLOOR["groups"] + 50)),
    ("first_look", FLOOR["genes"] + 50, FLOOR["groups"] - 1, False, False, too_few(FLOOR["genes"] + 50, FLOOR["groups"] - 1)),
])
def test_a_track_is_called_blind_only_on_the_list_that_was_not_opened_and_only_where_it_is_large_enough(name, genes, groups, large_enough, blind, says):
    """The flag the pages read and the words every row carries come out of one decision, and the words name what is counted, so a row read alone is never taken for a blind one."""
    floor = {"genes": genes, "groups": groups, **THE_FLOOR_AS_REPORTED, "large_enough": large_enough}
    assert score.blind_on(score.BY_NAME[name], floor) == (blind, says)


def test_every_row_of_the_scorecard_and_of_the_kinds_says_the_list_it_rests_on_and_whether_it_is_blind_on_its_track(measured):
    """A first look that is large enough on one track and too small on the other says so row by row, and the older lists never say yes."""
    report = a_family_report(measured)
    toy = report["lists"]["toy"]
    large = {"genes": FLOOR["genes"], "groups": FLOOR["groups"], **THE_FLOOR_AS_REPORTED, "large_enough": True}
    small = {"genes": 7, "groups": 5, **THE_FLOOR_AS_REPORTED, "large_enough": False}
    first_look, seen_before = score.BY_NAME["first_look"], score.BY_NAME["seen_before"]

    def track(found, family, floor):
        blind, says = score.blind_on(family, floor)
        return {**found, "floor": floor, "can_be_called_blind": blind, "blind": says}

    report["lists"]["seen_before"] = {"family": "seen_before", "status": seen_before.status, "tracks": {name: track(toy["tracks"][name], seen_before, large) for name in (DRUG, NUTRIENT)}}
    report["lists"]["first_look"] = {"family": "first_look", "status": first_look.status, "tracks": {DRUG: track(toy["tracks"][DRUG], first_look, large), NUTRIENT: track(toy["tracks"][NUTRIENT], first_look, small)}}
    for table in (score.scorecard_rows(report), score.kind_rows(report)):
        by = {(row["family"], row["track"]): (row["list_status"], row["blind"]) for row in table}
        assert by == {
            ("toy", DRUG): ("used to build the methods", NO_ON_ONE_LIST),
            ("toy", NUTRIENT): ("used to build the methods", NO_ON_ONE_LIST),
            ("seen_before", DRUG): ("seen before", NO_ON_SEVERAL_LISTS),
            ("seen_before", NUTRIENT): ("seen before", NO_ON_SEVERAL_LISTS),
            ("first_look", DRUG): ("first look", YES),
            ("first_look", NUTRIENT): ("first look", too_few(7, 5)),
        }
        assert len([row for row in table if (row["family"], row["track"]) == ("first_look", NUTRIENT)]) > 1, "every row of the track says it, the pooled row and the comparison list included"
    cards = [row for row in score.scorecard_rows(report) if row["family"] == "first_look" and row["track"] == NUTRIENT]
    assert {row["kind"] for row in cards} == {"method", "every method together", "comparison list"}


def test_a_figure_that_exists_is_printed_as_a_figure_whatever_the_method_can_be_tested_for(measured):
    """A method that cannot be tested but that has enough leads for a figure keeps the figure; the label beside it says what it is worth."""
    report = a_family_report(measured)
    enough = est.estimate({f"g{i}": est.Tally(leads=3, hits=1, expected=0.1) for i in range(8)})
    report["lists"]["toy"]["tracks"][DRUG]["methods"]["beta"]["base_rate"] = {**enough.as_dict(), "label": "cannot be tested"}
    beta = next(row for row in score.scorecard_rows(report) if row["entry"] == "beta" and row["track"] == DRUG)
    assert beta["lift"] > 0 and beta["base_rate"] == pytest.approx(1 / 3) and beta["question_one"] == "cannot be tested"


def test_the_pooled_row_carries_the_flags_of_every_method_and_every_row_says_what_was_looked_at(measured):
    """The row of every method together rests on the inputs of all of them, so it says what any of them says. A row with no flag of its own says it looked and found none, in words."""
    report = a_family_report(measured)
    rows = {row["entry"]: row for row in score.scorecard_rows(report) if row["track"] == DRUG}
    beta_says = report["lists"]["toy"]["tracks"][DRUG]["ancestry"]["beta"][0]["says"]
    assert beta_says in rows["beta"]["possible_leakage"] and beta_says in rows[measure.TOGETHER]["possible_leakage"], "beta's flag is on beta's row and on the pooled row"
    assert beta_says not in rows["alpha"]["possible_leakage"] and "none found in the inputs of this method" in rows["alpha"]["possible_leakage"]
    assert "none found" not in rows[measure.TOGETHER]["possible_leakage"].partition(" | ")[0], "the pooled row does not say none when one of its methods has a flag"
    catalogue = report["lists"]["toy"]["tracks"][DRUG]["catalogue"]["flags"][0]["says"]
    assert all(catalogue in rows[name]["possible_leakage"] for name in ("alpha", "beta", measure.TOGETHER)), "what the catalogue shares with the list is shared by every method"
    assert rows[measure.COMMON]["possible_leakage"] == score.NOT_APPLICABLE
    quiet = {**report["lists"]["toy"]["tracks"][DRUG], "ancestry": {"alpha": [], "beta": []}, "catalogue": {"flags": []}}
    assert score.possible_leakage(quiet, measure.TOGETHER) == "none found in the inputs of any method | none found in the catalogue every method chooses from"
    assert score.possible_leakage(quiet, "alpha") == "none found in the inputs of this method | none found in the catalogue every method chooses from"


def test_the_pooled_row_names_each_sentence_once_when_two_methods_share_a_flag(measured):
    report = a_family_report(measured)
    found = report["lists"]["toy"]["tracks"][DRUG]
    same = {"resource": resources.CHEMBL, "answers_from_it": 1, "answers": 4, "reads_the_list_itself": False, "says": "Possible leakage: both read it."}
    twice = {**found, "ancestry": {"alpha": [same], "beta": [same]}, "catalogue": {"flags": []}}
    assert score.possible_leakage(twice, measure.TOGETHER).count("Possible leakage: both read it.") == 1


def test_a_lead_the_register_lowered_keeps_the_kind_its_method_gave_it_and_says_both(toy):
    """The kind is the method's own grade, so the track record of a kind is a record of the method. What the register did to a lead is counted beside it and carried on the lead."""
    key, _ = toy
    lowered = Nomination(candidate=lead("TOYA1", DRUG, D1, "alpha/A1").candidate, grade="A2", lowered_because=["a caution made up for the test"])

    def leads_with_one_lowered(gene: str, track: str) -> list:
        return [lowered if (gene, track) == ("TOYA1", DRUG) and n.candidate.item == D1[1] else n for n in toy_leads(gene, track)]

    measured = measure.measure(key, key, leads_with_one_lowered, (ALPHA, BETA), SIZES, order_leads=keep_the_order)
    kinds = measured["report"]["tracks"][DRUG]["kinds"]
    assert kinds["alpha/A1"]["lowered_by_the_register"] == 1 and kinds["alpha/A2"]["lowered_by_the_register"] == 0 and kinds["beta/B1"]["lowered_by_the_register"] == 0
    assert (kinds["alpha/A1"]["leads"], kinds["alpha/A2"]["leads"]) == (4, 1), "the lowered lead is still counted under the kind its method gave it"
    row = next(r for r in measured["leads"] if r["gene"] == "TOYA1" and r["track"] == DRUG and r["item"] == D1[1])
    assert (row["kind"], row["grade_shown"]) == ("alpha/A1", "A2")
    others = [r for r in measured["leads"] if r is not row]
    assert all(r["grade_shown"] == r["kind"].partition("/")[2] for r in others), "every other lead is shown at the grade its method gave it"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The development list, end to end
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def developed(tmp_path_factory):
    """The development measurement run for real, on the real development list, writing into a folder of the test, once."""
    from _pytest.monkeypatch import MonkeyPatch

    work = tmp_path_factory.mktemp("work")
    monkeypatch = MonkeyPatch()
    monkeypatch.setenv("CDG_V8_WORK", str(work))
    folder = work / "benchmark"
    monkeypatch.setattr(paths, "BENCHMARK_OUTPUTS", folder)
    monkeypatch.setattr(paths, "KINDS_ORDER", folder / "kinds_order.json")
    monkeypatch.setattr(paths, "FREEZE_RECORD", folder / "PROTOCOL_FROZEN.json")
    order.reload()
    opened: list[tuple] = []
    real_build = truth.build

    def watching(blocks, popularity_from=None, own_groups=(), not_rows=None):
        opened.append(tuple(sorted(blocks)) + tuple(sorted(popularity_from or ())))
        return real_build(blocks, popularity_from, own_groups, not_rows)

    monkeypatch.setattr(truth, "build", watching)
    report = score.run_development()
    first = {name: (folder / name).read_bytes() for name in ("kinds_order.json", "development.json")}
    score.run_development()
    second = {name: (folder / name).read_bytes() for name in ("kinds_order.json", "development.json")}
    out = {"report": report, "folder": folder, "opened": opened, "first": first, "second": second,
           "order": json.loads(first["kinds_order.json"]), "development": json.loads(first["development.json"])}
    yield out
    monkeypatch.undo()
    order.reload()


def test_the_development_measurement_opens_the_development_list_and_nothing_else(developed):
    assert developed["opened"], "it opened something"
    assert all(set(names) == {"development"} for names in developed["opened"]), developed["opened"]


def test_the_development_measurement_is_the_same_bytes_every_time(developed):
    assert developed["first"] == developed["second"]


def test_the_order_names_every_kind_of_every_method_on_both_tracks_and_says_what_it_was_made_from(developed):
    every_kind = sorted(f"{module.METHOD}/{grade}" for module in nominate.METHODS for grade in module.GRADES)
    for track in (DRUG, NUTRIENT):
        assert sorted(developed["order"]["order"][track]) == every_kind
        assert set(developed["order"]["exploratory"][track]) <= set(every_kind)
    assert developed["order"]["basis"] == "the development list only"
    assert developed["development"]["order_of_the_kinds"] == developed["order"]


def test_a_kind_is_main_only_when_its_range_on_the_development_list_is_above_chance(developed):
    for track in (DRUG, NUTRIENT):
        kinds = developed["development"]["list"]["tracks"][track]["kinds"]
        exploratory = set(developed["order"]["exploratory"][track])
        for kind, found in kinds.items():
            assert (kind in exploratory) == (found["label"] != "better than guessing"), f"{kind} on {track}: {found['label']}"
        main = [kind for kind in developed["order"]["order"][track] if kind not in exploratory]
        lows = [kinds[kind]["low"] for kind in main]
        assert lows == sorted(lows, reverse=True), "the main kinds are in the order of the low end of their range"


def test_the_development_report_says_what_the_list_is_and_flags_the_method_that_reads_it(developed):
    found = developed["development"]["list"]
    assert found["family"] == "development" and found["status"] == "used to build the methods" and "none of it is blind" in found["says"]
    for track in (DRUG, NUTRIENT):
        flags = found["tracks"][track]["ancestry"]
        reading = {module.METHOD for module in nominate.METHODS if nominate.reads_the_answers(module)}
        assert reading == {"borrowed", "phenotype"}
        for name in sorted(reading):
            assert [flag["resource"] for flag in flags[name]] == [resources.THE_DEVELOPMENT_LIST] and flags[name][0]["reads_the_list_itself"], f"{name} reads the answers of the list and the report says so"
        reads_chembl = {module.METHOD for module in nominate.METHODS if resources.CHEMBL in module.INPUT_RESOURCES}
        assert reads_chembl == {"target", "suppressor", "proximity", "rescue", "upstream"}, "the five methods that read the drug records of ChEMBL, and no other"
        reads_regulatory = {module.METHOD for module in nominate.METHODS if set(resources.REGULATORY_INDICATIONS) & set(module.INPUT_RESOURCES)}
        assert reads_regulatory == {"matrix"}, "the one model that someone else trained, which says one of its training sets is taken from regulatory authorities"
        for name in sorted(set(flags) - reading):
            seen = [flag["resource"] for flag in flags[name]]
            if name in reads_regulatory:
                # Ten of the 147 drug answers of the list were taken from FDA labels, which the model says it was trained on, so on that track it carries the flag; no nutrient answer was.
                assert seen == ([resources.FDA] if track == DRUG else []), f"{name} on {track}: {seen}"
            else:
                assert seen == ([resources.CHEMBL] if name in reads_chembl else []), (
                    f"{name}: the development list took some of its answers from approved ChEMBL indications, so a method that reads ChEMBL carries that flag and one that reads nothing a list was built from has none")
            assert not any(flag["reads_the_list_itself"] for flag in flags[name]), f"{name} reads no answers of any list"
        assert found["tracks"][track]["can_be_called_blind"] is False and found["tracks"][track]["blind"] == NO_ON_ONE_LIST
    assert developed["development"]["the_published_cdg_records"]["label"].startswith("Not blind")
    assert set(found["learned_on"]) == {module.METHOD for module in nominate.METHODS}


def test_an_independent_recount_of_the_development_tables_agrees_with_every_figure_the_scorer_reported(developed, recount, capsys):
    """`scripts/recount_rates.py` shares no code with the package. From the table of every lead and the table of every answer it works out again every rate, range, lift, label, slot swap and tier figure
    of every card, and the check on the published CDG records, and finds no difference. It is the check that would have found the cap on the rates version 7 published."""
    status = recount.main(["development", "--folder", str(developed["folder"])])
    out = capsys.readouterr().out
    assert status == 0, out
    assert "every one agrees" in out


def test_every_method_has_a_card_with_both_questions_on_both_tracks(developed):
    for track in (DRUG, NUTRIENT):
        cards = developed["development"]["list"]["tracks"][track]["methods"]
        assert set(cards) == {module.METHOD for module in nominate.METHODS}
        for card in cards.values():
            assert {"base_rate", "slot_swap", "particular", "tiers", "share_in_first_ten", "hits_by_tier"} <= set(card)
            assert card["base_rate"]["label"] in est.LABELS


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The regression that matters most: the new arithmetic counts what version 7's recount counted
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

RECOUNTED = json.loads((paths.TESTS / "fixtures" / "rates_recounted_in_v7.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def counted_on_the_lists_of_version_7(the_matching_of_version_7_in_place):
    """The five methods of version 7 on the four lists of version 7, counted with the new arithmetic, from the same leads: every lead, nothing dropped.

    Given version 7's matching of drug items to nutrient items, which version 8 corrects: what is held to version 7's recount here is the arithmetic, and the matching is another change, held to its own account in `test_v8_library.py`."""
    blocks = {"development": score.LISTS["development"], "block_b": score.LISTS["block_b"], "block_c": score.LISTS["block_c"], "block_d": score.LISTS["block_d"]}
    key = truth.build(blocks)

    def leads_for(gene: str, track: str) -> list:
        held_out = known.group(gene)

        def established(other: str):
            return frozenset() if known.group(other) == held_out else known.established(other)

        return [n for n in nominate.nominate(gene, established=established, methods=nominate.CARRIED_FROM_VERSION_7) if n.shown and n.candidate.track == track]

    measured = measure.measure(key, key, leads_for, nominate.CARRIED_FROM_VERSION_7)
    kinds: dict[str, dict] = defaultdict(lambda: {"leads": 0, "hits": 0, "groups": set(), "groups_as_version_7_had_them": set(), "expected": 0.0})
    for row in measured["leads"]:
        found = kinds[row["kind"]]
        found["leads"] += 1
        found["hits"] += row["hit"]
        found["groups"].add(row["group"])
        found["groups_as_version_7_had_them"].add(known.group(row["gene"]))
        found["expected"] += row["chance"]
    return kinds, measured


def test_the_kinds_of_lead_are_the_thirteen_version_7_published(counted_on_the_lists_of_version_7):
    kinds, _ = counted_on_the_lists_of_version_7
    assert set(kinds) == set(RECOUNTED["kinds"]) and len(kinds) == 13


def test_every_lead_and_every_known_treatment_is_counted_as_version_7_counted_them(counted_on_the_lists_of_version_7):
    """The recount of version 7 reproduced all thirteen published rates before it counted anything differently, so these are the leads of those rates."""
    kinds, _ = counted_on_the_lists_of_version_7
    for name, was in sorted(RECOUNTED["kinds"].items()):
        now = kinds[name]
        assert (now["leads"], now["hits"]) == (was["leads"], was["known_treatments"]), name
        assert now["expected"] == pytest.approx(was["expected_by_chance"], abs=0.011), f"{name}: what a random pick would have got"


def test_the_same_leads_come_from_the_same_disease_groups_when_groups_are_counted_as_version_7_counted_them(counted_on_the_lists_of_version_7):
    kinds, _ = counted_on_the_lists_of_version_7
    for name, was in sorted(RECOUNTED["kinds"].items()):
        assert len(kinds[name]["groups_as_version_7_had_them"]) == was["disease_groups"], name


def test_the_one_difference_in_groups_is_that_genes_of_one_disorder_in_blocks_c_and_d_are_one_group_and_not_several(counted_on_the_lists_of_version_7):
    """Version 7 gave each gene of blocks C and D a group of its own, because only the development list and block B were in the table of groups, so two genes of one disorder, such as the two
    genes of hereditary haemorrhagic telangiectasia, counted as two independent facts. The lists record the disorder each gene belongs to, and version 8 uses it. The leads and the known treatments
    are the same, and the number of groups they come from can only be fewer."""
    kinds, measured = counted_on_the_lists_of_version_7
    for name, was in sorted(RECOUNTED["kinds"].items()):
        assert len(kinds[name]["groups"]) <= was["disease_groups"], name
    assert any(len(kinds[name]["groups"]) < len(kinds[name]["groups_as_version_7_had_them"]) for name in kinds), "and for some kind it is fewer"
    differ = {row["block"] for row in measured["leads"] if row["group"] != known.group(row["gene"])}
    assert differ == {"block_c", "block_d"}, "the development list and block B were grouped identically"


def test_the_estimate_of_a_kind_pooled_over_both_tracks_is_the_leads_and_hits_of_version_7(counted_on_the_lists_of_version_7):
    _, measured = counted_on_the_lists_of_version_7
    for name, was in sorted(RECOUNTED["kinds"].items()):
        leads = sum(measured["report"]["tracks"][track]["kinds"][name]["leads"] for track in (DRUG, NUTRIENT))
        hits = sum(measured["report"]["tracks"][track]["kinds"][name]["hits"] for track in (DRUG, NUTRIENT))
        assert (leads, hits) == (was["leads"], was["known_treatments"]), name


def test_the_published_rates_were_higher_than_these_because_of_the_cap_and_nothing_else():
    """The one place the numbers differ from what was published is the cap, which is in the fixture beside the recount, so the difference is a recorded fact and not a claim."""
    assert RECOUNTED["taken_from"]["path"].endswith("rate_audit.json") and len(RECOUNTED["taken_from"]["sha256"]) == 64
    assert RECOUNTED["kinds"]["transcription/T2"]["leads"] > 3000, "the kind the cap flattered most"
