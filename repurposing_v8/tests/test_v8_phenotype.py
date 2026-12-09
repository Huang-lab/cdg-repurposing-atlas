"""Phenotype neighbours: a treatment is a lead for a gene when it is established for one of the five genes of other diseases, among the genes that something is established for, whose recorded clinical features are most alike the gene's.

The likeness is checked on features small enough to work out on paper, the method on a world of a few made-up genes whose features are worked out the same way, so that every case is a sentence in this file: the grade that
counts disease groups and not genes, the five that are asked and the sixth that is not, the gene of the same disease that is never asked even where it is the closest, the gene that shares nothing and is not alike at all.
The tables of this package are then held to the same rules by a second reading that shares no code with the reader: every gene's features are worked out again from the two tables, and every term's count of genes against the table's.
"""
from __future__ import annotations

import csv
import gzip
import re
import types

import pytest

from rp8 import known, library, nominate, paths, resources
from rp8 import phenotype as reader
from rp8.engines import ADDED_IN_VERSION_8
from rp8.engines import borrowed
from rp8.engines import phenotype as engine

NAMES = {"f1": "Seizure", "f2": "Hepatomegaly", "f3": "Hypoglycemia", "f4": "Ataxia", "f5": "Anemia", "f6": "Hypotonia", "f7": "Cataract", "f8": "Deafness", "f9": "Alopecia"}


def terms_of(features: dict[str, set[str]], weights: dict[str, int] | None = None, parents: dict[str, tuple[str, ...]] | None = None) -> reader.Annotations:
    """The annotations of a few made-up genes. A feature weighs 1,000 unless it is given another weight, so with nothing else said the likeness of two genes is the share of their features that both show."""
    ids = sorted({term for found in features.values() for term in found} | set(parents or {}) | {parent for found in (parents or {}).values() for parent in found})
    terms = {term: reader.Term(term, NAMES.get(term, term), (parents or {}).get(term, ()), 0, (weights or {}).get(term, 1000)) for term in ids}
    return reader.Annotations(terms, [(gene, term) for gene, found in features.items() for term in found])


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What a gene shows, and how alike two genes are
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_gene_shows_the_features_recorded_for_it_and_every_feature_each_is_a_kind_of_once():
    nervous = terms_of({"G": {"seizure"}, "H": {"seizure", "delay"}}, parents={"seizure": ("nervous",), "delay": ("nervous",), "febrile": ("seizure",)})
    assert nervous.features["G"] == {"seizure", "nervous"} and nervous.features["H"] == {"seizure", "delay", "nervous"}
    deep = terms_of({"G": {"febrile"}}, parents={"febrile": ("seizure",), "seizure": ("nervous",), "nervous": ()})
    assert deep.features["G"] == {"febrile", "seizure", "nervous"}, "whatever the number of steps"
    both = terms_of({"G": {"a"}}, parents={"a": ("b", "c"), "b": ("d",), "c": ("d",)})
    assert both.features["G"] == {"a", "b", "c", "d"}, "a feature that is a kind of two, which are both a kind of a third, shows the third once"


def test_two_genes_are_alike_by_the_weight_of_what_they_both_show_over_the_weight_of_what_either_shows():
    """A is 1,000 and is above B (2,000) and C (4,000). G1 shows B, so A and B; G2 shows C, so A and C; G3 shows B and D (3,000), so A, B and D; G4 shows D."""
    world = terms_of({"G1": {"B"}, "G2": {"C"}, "G3": {"B", "D"}, "G4": {"D"}}, weights={"A": 1000, "B": 2000, "C": 4000, "D": 3000}, parents={"B": ("A",), "C": ("A",), "D": ()})
    assert world.similarity("G1", "G2") == 1000 / 7000, "they share A: 1,000 of the 1,000 + 2,000 + 4,000 that either shows"
    assert world.similarity("G1", "G3") == 3000 / 6000, "they share A and B"
    assert world.similarity("G3", "G2") == 1000 / 10000 and world.similarity("G3", "G4") == 3000 / 6000
    assert world.similarity("G1", "G4") == 0.0, "nothing shared"


def test_a_feature_that_few_genes_show_decides_more_than_one_that_most_show():
    world = terms_of({"G": {"rare", "common"}, "H": {"rare"}, "I": {"common"}}, weights={"rare": 9000, "common": 1000})
    assert world.similarity("G", "H") > world.similarity("G", "I"), "G is more like the gene that shares the rare feature"
    assert (world.similarity("G", "H"), world.similarity("G", "I")) == (9000 / 10000, 1000 / 10000)


def test_the_likeness_is_one_for_a_gene_and_itself_nothing_for_genes_that_share_nothing_and_the_same_in_either_order():
    world = terms_of({"G": {"f1", "f2"}, "H": {"f2", "f3"}, "I": {"f4"}}, weights={"f1": 1500, "f2": 700, "f3": 3100, "f4": 200})
    assert world.similarity("G", "G") == 1.0
    assert world.similarity("G", "I") == 0.0 and world.similarity("I", "G") == 0.0
    assert world.similarity("G", "H") == world.similarity("H", "G") == 700 / (1500 + 700 + 3100)


def test_a_feature_that_weighs_nothing_is_not_a_likeness():
    """A feature that every gene shows weighs nothing, so two genes that share only that are not alike, and a gene whose every feature weighs nothing is alike no gene."""
    world = terms_of({"G": {"all", "f1"}, "H": {"all", "f2"}, "I": {"all"}}, weights={"all": 0, "f1": 500, "f2": 500})
    assert world.similarity("G", "H") == 0.0 and world.similarity("I", "G") == 0.0 and world.similarity("I", "I") == 0.0
    assert world.alike("G", ["H", "I"], 5) == []


def test_a_gene_with_no_feature_recorded_and_a_gene_the_table_does_not_know_are_alike_nothing():
    world = terms_of({"G": {"f1"}, "H": {"f1"}})
    assert world.similarity("G", "UNKNOWN") == 0.0 and world.similarity("UNKNOWN", "G") == 0.0 and world.similarity("UNKNOWN", "UNKNOWN") == 0.0
    assert world.alike("UNKNOWN", ["G", "H"], 5) == [] and world.alike("G", ["UNKNOWN"], 5) == []


def test_the_most_alike_are_the_closest_first_a_tie_goes_to_the_symbol_and_the_gene_itself_and_a_gene_that_shares_nothing_are_never_among_them():
    world = terms_of({"Q": {"f1", "f2", "f3", "f4"}, "A": {"f1", "f2", "f3", "f4"}, "B": {"f1", "f2", "f3"}, "C": {"f1", "f2"}, "D": {"f1", "f2"}, "E": {"f9"}})
    found = world.alike("Q", ["Q", "E", "D", "C", "B", "A"], 4)
    assert found == [("A", 1.0), ("B", 0.75), ("C", 0.5), ("D", 0.5)], "C and D are as alike as each other, and C sorts first; Q is not its own neighbour and E shares nothing"
    assert world.alike("Q", ["A", "B", "C", "D", "E"], 2) == [("A", 1.0), ("B", 0.75)], "only as many as were asked for"
    assert world.alike("Q", ["A", "E"], 5) == [("A", 1.0)], "fewer where fewer are alike at all"


def test_the_answer_does_not_depend_on_the_order_the_genes_are_given_in():
    world = terms_of({"Q": {"f1", "f2"}, **{f"G{n}": {"f1", "f2", f"x{n}"} for n in range(8)}})
    forward = world.alike("Q", [f"G{n}" for n in range(8)], 5)
    assert forward == world.alike("Q", [f"G{n}" for n in reversed(range(8))], 5) == world.alike("Q", {f"G{n}" for n in range(8)}, 5)
    assert [gene for gene, _ in forward] == ["G0", "G1", "G2", "G3", "G4"], "eight genes alike by the same, and the symbols that sort first are the five"


def test_what_two_genes_share_is_named_heaviest_first_a_tie_going_to_the_name_and_at_most_as_many_as_asked_for():
    world = terms_of({"G": {"f1", "f2", "f3", "f4", "f5"}, "H": {"f1", "f2", "f3", "f4", "f6"}}, weights={"f1": 100, "f2": 900, "f3": 500, "f4": 500})
    assert world.in_common("G", "H", 3) == ["Hepatomegaly", "Ataxia", "Hypoglycemia"], "f2 weighs most, then f3 and f4 weigh the same and the name that sorts first (Ataxia) comes first"
    assert world.in_common("G", "H", 1) == ["Hepatomegaly"] and world.in_common("G", "H", 10) == ["Hepatomegaly", "Ataxia", "Hypoglycemia", "Seizure"]
    assert world.in_common("G", "UNKNOWN", 3) == [] and world.in_common("UNKNOWN", "G", 3) == []


def test_a_pair_that_names_a_feature_the_table_does_not_hold_stops_and_so_does_a_parent_it_does_not_hold():
    with pytest.raises(ValueError, match="G is annotated to f9, which the table of terms does not hold"):
        reader.Annotations({"f1": reader.Term("f1", "Seizure", (), 1, 100)}, [("G", "f9")])
    with pytest.raises(ValueError, match="f1 is a kind of f0, which the table of terms does not hold"):
        reader.Annotations({"f1": reader.Term("f1", "Seizure", ("f0",), 1, 100)}, [("G", "f1")])


def test_a_loop_in_the_terms_ends_and_does_not_run_for_ever():
    looped = reader.Annotations({"a": reader.Term("a", "A", ("b",), 1, 10), "b": reader.Term("b", "B", ("a",), 1, 10)}, [("G", "a")])
    assert looped.features["G"] == {"a", "b"}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The tables of this package, recounted by a second reading
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def tables():
    with gzip.open(paths.NETWORKS / "phenotype_terms.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        terms = list(csv.DictReader(handle))
    with gzip.open(paths.NETWORKS / "phenotype_gene_terms.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        pairs = list(csv.DictReader(handle))
    return terms, pairs


def test_the_reader_holds_every_term_and_every_gene_of_the_tables_and_the_weights_are_the_tables():
    terms, pairs = tables()
    held = reader.held()
    assert list(held.terms) == [row["term"] for row in terms] and len(terms) == 11818
    assert all(held.terms[row["term"]] == reader.Term(row["term"], row["name"], tuple(p for p in row["parents"].split(";") if p), int(row["genes"]), int(row["weight"])) for row in terms)
    assert reader.genes() == {row["gene"] for row in pairs} and len(reader.genes()) == 5225
    assert all(isinstance(term.weight, int) and term.weight >= 0 for term in held.terms.values()), "whole numbers, so every sum is exact"


def test_what_the_reader_says_every_gene_shows_agrees_with_the_count_of_genes_that_the_table_of_terms_gives_each_term():
    """The table of terms says how many genes show each term, which `scripts/fetch_v8_inputs.py` counted by its own walk up the ontology. The reader walks up it again, from the parents the table lists, and the two agree on every term."""
    held = reader.held()
    shown_by = {}
    for gene, features in held.features.items():
        for term in features:
            shown_by[term] = shown_by.get(term, 0) + 1
    assert shown_by == {term: found.genes for term, found in held.terms.items()}


def test_what_a_real_gene_shows_is_what_is_recorded_for_it_and_what_each_of_those_is_a_kind_of():
    terms, pairs = tables()
    parent_ids = {row["term"]: [p for p in row["parents"].split(";") if p] for row in terms}
    direct: dict[str, set[str]] = {}
    for row in pairs:
        direct.setdefault(row["gene"], set()).add(row["term"])
    for gene in ("PMM2", "MPI", "PGM1", "SLC35A2", "GALT", "PAH"):
        wanted, queue = set(direct[gene]), list(direct[gene])
        while queue:
            for parent in parent_ids[queue.pop()]:
                if parent not in wanted:
                    wanted.add(parent)
                    queue.append(parent)
        assert reader.held().features[gene] == wanted, gene
        assert direct[gene] < wanted, f"{gene} shows more than is recorded for it, because each feature stands for what it is a kind of"


def test_on_the_real_annotations_a_gene_is_most_alike_itself_and_the_likeness_does_not_depend_on_the_order():
    held = reader.held()
    for one, other in (("PMM2", "MPI"), ("PGM1", "SLC35A2"), ("GALT", "PAH"), ("MPI", "MPI")):
        assert held.similarity(one, other) == held.similarity(other, one)
    assert held.similarity("PMM2", "PMM2") == 1.0
    assert 0 < held.similarity("PMM2", "MPI") < 1


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The method, on a world small enough to work out on paper
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

DRUG, NUTRIENT = library.DRUG, library.NUTRIENT


@pytest.fixture
def world(monkeypatch):
    """QUERY shows f1 to f4. The genes that something is established for are alike it by 1 (ONE), 0.75 (TWO), 0.5 (THREE), 0.25 (FOUR), 1/6 (FIVE) and 1/8 (SIX); one shares nothing (NOTHING), and
    SAME is of the same disease as QUERY and is alike it by 0.8. Each gene is a disease group of its own except SAME. `world.established` says what is established for whom, and a test may change it.

    The drug items are drugs of the catalogue that cannot also be eaten, so that none of them is moved to the nutrient track."""
    movable = library.same_item_across_tracks()
    drugs = [key for key in sorted(library.items(DRUG)) if key not in movable][:10]
    nutrient = sorted(library.items(NUTRIENT))[0]
    features = {"QUERY": {"f1", "f2", "f3", "f4"}, "ONE": {"f1", "f2", "f3", "f4"}, "TWO": {"f1", "f2", "f3"}, "THREE": {"f1", "f2"}, "FOUR": {"f1"}, "FIVE": {"f1", "f5", "f6"},
                "SIX": {"f1", "f5", "f6", "f7", "f8"}, "NOTHING": {"f9"}, "SAME": {"f1", "f2", "f3", "f4", "f5"}}
    toy = terms_of(features)
    established = {
        "ONE": {(DRUG, drugs[0]), (NUTRIENT, nutrient)}, "TWO": {(DRUG, drugs[0])}, "THREE": {(DRUG, drugs[1])}, "FOUR": {(DRUG, drugs[2])},
        "FIVE": {(DRUG, drugs[3]), (DRUG, drugs[0])}, "SIX": {(DRUG, drugs[4])}, "NOTHING": {(DRUG, drugs[5])}, "SAME": {(DRUG, drugs[6])},
    }
    groups = {"QUERY": "own", "SAME": "own"}
    state = types.SimpleNamespace(drugs=drugs, nutrient=nutrient, established=established, groups=groups, toy=toy)
    monkeypatch.setattr(reader, "held", lambda: toy)
    monkeypatch.setattr(engine, "lenders", lambda: tuple(sorted(state.established)))
    monkeypatch.setattr(known, "established", lambda gene: frozenset(state.established.get(gene, ())))
    monkeypatch.setattr(known, "group", lambda gene: state.groups.get(gene, gene))
    return state


def graded(gene: str = "QUERY", **extra) -> dict[str, str]:
    return {candidate.item: candidate.grade for candidate in engine.for_gene(gene, **extra)}


def test_a_treatment_that_two_or_more_disease_groups_lend_is_the_first_grade_and_one_group_the_second(world):
    d = world.drugs
    assert graded() == {d[0]: "F1", world.nutrient: "F2", d[1]: "F2", d[2]: "F2", d[3]: "F2"}
    assert d[0] in graded() and len({"ONE", "TWO", "FIVE"}) == 3, "the first drug is established for three genes of three groups, the others for one gene each"


def test_genes_of_one_disease_group_are_one_witness_however_many_there_are(world):
    world.established["THREE"] = {(DRUG, world.drugs[7])}
    world.established["FOUR"] = {(DRUG, world.drugs[7])}
    world.groups.update({"THREE": "shared", "FOUR": "shared"})
    candidates = {c.item: c for c in engine.for_gene("QUERY")}
    assert candidates[world.drugs[7]].grade == "F2" and "genes of one other disease" in candidates[world.drugs[7]].because
    assert candidates[world.drugs[7]].strength == round(1 + 0.5, 6), "one group, and the closest of the two is alike by 0.5"
    world.groups["FOUR"] = "another"
    assert graded()[world.drugs[7]] == "F1", "the same two genes in two groups are two witnesses"


def test_only_the_five_closest_are_asked_and_the_sixth_lends_nothing(world):
    assert [gene for gene, _ in engine.alike_genes("QUERY")] == ["ONE", "TWO", "THREE", "FOUR", "FIVE"]
    assert world.drugs[4] not in graded(), "SIX is alike by 1/8, and the sixth place is not asked"
    assert engine.NEIGHBOURS == 5


def test_a_gene_of_the_same_disease_group_is_never_asked_even_where_it_is_the_closest_and_the_next_takes_its_place(world):
    assert world.toy.similarity("QUERY", "SAME") == 0.8 > world.toy.similarity("QUERY", "TWO")
    assert "SAME" not in [gene for gene, _ in engine.alike_genes("QUERY")] and world.drugs[6] not in graded()
    assert world.drugs[3] in graded(), "so it did not use one of the five places: FIVE, the fifth, is still asked"


def test_the_gene_itself_is_never_asked_even_when_it_has_something_established_for_it(world):
    world.established["QUERY"] = {(DRUG, world.drugs[8])}
    assert world.drugs[8] not in graded() and "QUERY" not in [gene for gene, _ in engine.alike_genes("QUERY")]


def test_a_gene_that_shares_nothing_is_not_alike_and_a_gene_with_no_feature_has_no_leads(world):
    assert world.toy.similarity("QUERY", "NOTHING") == 0.0 and world.drugs[5] not in graded()
    assert engine.for_gene("NOTHING") == [] or world.drugs[5] not in graded("NOTHING"), "NOTHING shares nothing with the others"
    assert engine.for_gene("A GENE WITH NO FEATURE") == []


def test_the_benchmark_holds_a_group_out_by_saying_nothing_is_established_for_it_and_that_gene_is_not_asked(world):
    held_out = lambda gene: frozenset() if gene == "ONE" else frozenset(world.established.get(gene, ()))      # noqa: E731
    found = graded(established=held_out)
    assert world.nutrient not in found, "only ONE established it"
    assert found[world.drugs[0]] == "F1", "TWO and FIVE still lend it, and they are in two groups"
    assert [gene for gene, _ in engine.alike_genes("QUERY", held_out)] == ["TWO", "THREE", "FOUR", "FIVE", "SIX"], "and SIX comes in, because the first was not asked"


def test_the_strength_is_how_many_groups_lend_a_treatment_and_then_how_alike_the_closest_is(world):
    by_item = {c.item: c for c in engine.for_gene("QUERY")}
    assert by_item[world.drugs[0]].strength == 3.0 + 1.0 and by_item[world.nutrient].strength == 1.0 + 1.0
    assert by_item[world.drugs[1]].strength == 1.0 + 0.5 and by_item[world.drugs[3]].strength == round(1.0 + 1 / 6, 6)
    assert by_item[world.drugs[0]].via == "ONE" and by_item[world.drugs[3]].via == "FIVE", "the closest of the genes that lend it"


def test_a_treatment_is_lent_on_the_track_it_is_established_on(world):
    tracks = {c.item: c.track for c in engine.for_gene("QUERY")}
    assert tracks[world.nutrient] == NUTRIENT and tracks[world.drugs[0]] == DRUG


def test_the_reason_names_who_lends_it_how_alike_the_closest_is_and_what_they_share_and_has_no_code_in_it(world):
    by_item = {c.item: c for c in engine.for_gene("QUERY")}
    first, single = by_item[world.drugs[0]], by_item[world.drugs[1]]
    name = library.items(DRUG)[world.drugs[0]].name
    assert first.because == (f"{name} is established for ONE, TWO and FIVE, genes of three other diseases, among the five genes with a treatment established whose recorded clinical features are closest to those of QUERY "
                             "(the closest of them, ONE, is alike by 1.00 on a scale of 0 to 1, by the Human Phenotype Ontology; in common: Ataxia, Hepatomegaly and Hypoglycemia): "
                             "a treatment of one may help the other, which has not been shown")
    assert "THREE, a gene of another disease, among the five genes with a treatment established" in single.because and "alike by 0.50 on a scale of 0 to 1" in single.because and "in common: Hepatomegaly and Seizure)" in single.because
    for candidate in by_item.values():
        assert not re.search(r"\b[A-Z]{2,}:\d+|\bf\d\b", candidate.because), "no identifier of the ontology and no code in a sentence that a reader sees"
        assert candidate.because.count("Human Phenotype Ontology") == 1


def test_the_register_reads_the_claim_which_is_who_it_is_established_for_and_not_the_features_in_the_sentence(world):
    first = {c.item: c for c in engine.for_gene("QUERY")}[world.drugs[0]]
    name = library.items(DRUG)[world.drugs[0]].name
    assert first.claim == f"{name} is established for ONE, TWO and FIVE" and "Seizure" not in first.claim and first.read_by_the_register == first.claim


def test_the_reason_counts_the_diseases_that_lend_a_treatment_and_not_the_genes(world):
    world.groups.update({"TWO": "pair", "FIVE": "pair"})
    first = {c.item: c for c in engine.for_gene("QUERY")}[world.drugs[0]]
    assert first.grade == "F1" and first.strength == 2.0 + 1.0, "three genes in two diseases: two witnesses"
    assert "is established for ONE, TWO and FIVE, genes of two other diseases, among the five genes" in first.because, "the number of diseases is said in words, as the number of genes asked is"


def test_a_gene_that_nothing_is_established_for_is_not_one_of_the_five_even_where_it_is_the_closest_of_all(world, monkeypatch):
    """The five are the closest of the genes that something is established for, which is what the reason and the grades say, and not the five closest genes of all: a gene with nothing to lend takes no place."""
    features = {gene: set(found) for gene, found in world.toy.features.items()}
    features["CLOSE"] = set(features["QUERY"])
    monkeypatch.setattr(reader, "held", lambda: terms_of(features))
    assert reader.held().alike("QUERY", [gene for gene in features if gene != "QUERY"], 1) == [("CLOSE", 1.0)], "CLOSE is the closest gene of all, as alike QUERY as ONE is, and sorts first"
    assert [gene for gene, _ in engine.alike_genes("QUERY")] == ["ONE", "TWO", "THREE", "FOUR", "FIVE"] and "CLOSE" not in engine.lenders()


def test_the_group_function_that_is_given_is_the_one_that_chooses_the_five_and_counts_the_diseases(world):
    assert engine.for_gene("QUERY", group_of=lambda gene: "everyone") == [], "every gene is of the disease of QUERY, so none is asked"
    each = lambda gene: gene      # noqa: E731
    assert [gene for gene, _ in engine.alike_genes("QUERY", group_of=each)] == ["ONE", "SAME", "TWO", "THREE", "FOUR"], "SAME is of another disease here, and it is the second closest, so FIVE is the sixth and is not asked"
    assert graded(group_of=each)[world.drugs[6]] == "F2", "and what is established for SAME is lent"


def test_the_leads_are_the_same_whatever_order_the_genes_that_something_is_established_for_come_in(world, monkeypatch):
    forward = engine.for_gene("QUERY")
    assert [(c.track, c.item) for c in forward] == sorted((c.track, c.item) for c in forward), "in the order of the track and then the item"
    monkeypatch.setattr(engine, "lenders", lambda: tuple(sorted(world.established, reverse=True)))
    assert engine.for_gene("QUERY") == forward


def test_the_genes_the_method_reaches_are_the_genes_with_a_lead(world):
    engine.reachable_genes.cache_clear()
    try:
        reached = engine.reachable_genes()
        assert reached == {gene for gene in world.toy.features if engine.for_gene(gene)}
        assert "NOTHING" not in reached and "QUERY" in reached and "ONE" in reached
    finally:
        engine.reachable_genes.cache_clear()


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Through the one path from a gene to a list of leads
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_benchmark_tells_this_method_what_it_may_have_seen_as_it_tells_borrowed_and_tells_no_other(world):
    """A method that names an answer list among its inputs is passed `established`, and any other method is not, so a method that does not read the answers need not know about them."""
    reading = {module.METHOD for module in nominate.METHODS if nominate.reads_the_answers(module)}
    assert reading == {"borrowed", "phenotype"}
    held_out = lambda gene: frozenset() if gene in ("ONE", "TWO", "THREE", "FOUR", "FIVE") else frozenset(world.established.get(gene, ()))      # noqa: E731
    found = nominate.reasons_for("QUERY", established=held_out, methods=(engine,))
    assert {key[2] for key in found} == {world.drugs[4]}, "with the five closest held out the sixth is the one that lends, and nothing else of the release's view reaches the method"
    unheld = nominate.reasons_for("QUERY", methods=(engine,))
    assert {key[2] for key in unheld} == set(graded()), "and with nothing held out it sees what a release sees"


def test_the_method_is_registered_after_the_methods_that_version_8_added_before_it_and_has_its_own_kinds_of_lead():
    assert ADDED_IN_VERSION_8[-1] is engine and nominate.BY_NAME["phenotype"] is engine and engine in nominate.METHODS
    assert [f"{engine.METHOD}/{grade}" for grade in engine.GRADES] == ["phenotype/F1", "phenotype/F2"]
    others = {grade for module in nominate.METHODS if module is not engine for grade in module.GRADES}
    assert not set(engine.GRADES) & others, "no grade of another method has the same name"


def test_the_method_says_what_it_reads_what_it_was_learned_on_and_what_it_cannot_do():
    assert set(engine.INPUT_RESOURCES) == {resources.THE_DEVELOPMENT_LIST, resources.BLOCK_B, resources.HPO} and engine.CAN_BE_TESTED
    assert set(engine.MEANING) == set(engine.GRADES) and all(engine.MEANING[grade] for grade in engine.GRADES)
    for words in ("the development list", "five", "three, ten and twenty", "the disease groups that lend it and not the genes", "better than guessing"):
        assert words in " ".join(engine.LEARNED_ON.split()), words
    for words in ("merged over every disease", "already established for some gene", "chosen among the genes that something is established for"):
        assert words in engine.CANNOT, words
    assert all("the five genes with a treatment established whose recorded clinical features are closest" in engine.MEANING[grade] for grade in engine.GRADES), "the meaning of a grade says whom the five are chosen from"
    assert "among the genes that something is established for" in " ".join(engine.LEARNED_ON.split()), "and so does what it was learned on"
    assert resources.HPO in resources.IN_THE_INPUTS and borrowed.METHOD == "borrowed"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# On the real annotations and the real answers
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_on_the_real_answers_the_lenders_are_the_genes_of_the_keys_and_of_the_published_records_that_have_a_feature_recorded():
    lenders = set(engine.lenders())
    assert {"PAH", "CFTR"} <= lenders, "genes of the answer keys"
    assert {"MPI", "PMM2", "GALT"} <= lenders, "genes of the published records of the CDG genes"
    assert not lenders & {"TTN", "HBB"}, "a gene that nothing is established for lends nothing"
    assert not lenders & {"LSR", "ZNF143", "GFUS", "NPL"}, "a gene that something is established for and that has no feature recorded is alike no gene, so it is not one"
    assert all(known.established(gene) and gene in reader.genes() for gene in lenders) and len(lenders) == 245


def test_asking_only_the_lenders_is_the_same_as_asking_every_gene_that_something_is_established_for():
    """`lenders()` saves looking at five thousand genes that nothing is established for; it never changes which genes are asked."""
    for gene in ("PMM2", "PAH", "GALT", "TTN"):
        everyone = [other for other in sorted(reader.genes()) if other != gene and known.group(other) != known.group(gene) and known.established(other)]
        assert engine.alike_genes(gene) == reader.held().alike(gene, everyone, engine.NEIGHBOURS), gene


def test_on_the_real_answers_no_gene_is_asked_about_a_gene_of_its_own_disease_group_and_the_five_are_in_order():
    genes = sorted({row["gene"] for row in known._answer_keys()})
    assert len(genes) > 100
    for gene in genes:
        near = engine.alike_genes(gene)
        assert len(near) <= engine.NEIGHBOURS and all(known.group(other) != known.group(gene) and other != gene for other, _ in near), gene
        assert [similarity for _other, similarity in near] == sorted((similarity for _other, similarity in near), reverse=True) and all(0 < similarity <= 1 for _other, similarity in near)
        assert set(other for other, _ in near) <= set(engine.lenders()), gene


def test_a_gene_of_a_group_that_is_held_out_is_not_asked_and_every_gene_still_has_five_where_it_can():
    hidden = known.group("GALT")
    held_out = lambda gene: frozenset() if known.group(gene) == hidden else known.established(gene)      # noqa: E731
    members = {gene for gene in engine.lenders() if known.group(gene) == hidden}
    assert "GALT" in members
    for gene in ("PMM2", "PAH", "SLC37A4"):
        assert not {other for other, _ in engine.alike_genes(gene, held_out)} & members, gene


def test_two_cdg_genes_that_look_alike_are_close_and_a_treatment_for_one_is_lent_to_the_other():
    """PMM2 and MPI are both disorders of glycosylation with the same blood-clotting and liver features, and mannose is established for MPI and for ALG1: the case this method exists for."""
    found = {c.item: c for c in engine.for_gene("PMM2")}
    mannose = next(c for c in found.values() if library.items(c.track)[c.item].name.lower() == "mannose")
    assert mannose.grade == "F1" and "MPI" in mannose.because and "ALG1" in mannose.because and mannose.via == "MPI"
    assert dict(engine.alike_genes("PMM2"))["MPI"] == reader.held().similarity("PMM2", "MPI")


def test_the_method_reaches_every_gene_that_has_a_feature_recorded_and_something_in_common_with_a_gene_that_has_an_answer():
    reached = engine.reachable_genes()
    assert reached <= reader.genes() and len(reached) > 5000
    assert {"PMM2", "MPI", "PGM1"} <= reached
