"""MATRIX: a drug is a lead for a gene when the model of Every Cure puts it among the first for a disease the gene causes, and the disease is among the first of the drug's own diseases.

The reasoning is checked on a world small enough to work out on paper, with the three tables replaced by a few made-up rows, so that every case is a sentence in this file: the edges of each grade, the best
place of a drug over the diseases of a gene, a drug that would make a loss worse, the cap on a grade. The real tables are then held to the same rules by a second reading that shares no code with the reader
or the method, and the statements the documents make about the tables are checked against the tables.
"""
from __future__ import annotations

import collections
import csv
import gzip
import inspect
import random
import types
from unittest import mock

import pytest

from rp8 import library, nominate, paths, pharmacology as pharm, resources
from rp8 import matrix as reader
from rp8.benchmark import ancestry, score
from rp8.engines import ADDED_IN_VERSION_8
from rp8.engines import matrix as engine

DRUG, NUTRIENT = library.DRUG, library.NUTRIENT
OF = 20_000          # how many diseases the made-up drugs have a list of


def entry_of(item: str, track: str = DRUG) -> str:
    return library.items(track)[item].entries[0]


def placing(row: int, column: int, of: int = OF) -> reader.Placing:
    return reader.Placing("MONDO:1", "EC:1", row, column, of, 3.0)


@pytest.fixture
def world(made_up, monkeypatch):
    """GENE has a loss of function and causes one disease, which MATRIX has a list of 1,000 drugs for. `world.place(disease, item, row, column)` puts a drug of the catalogue in the list of a disease."""
    table = types.SimpleNamespace(diseases={}, placings=collections.defaultdict(list), entries={})
    monkeypatch.setattr(reader, "diseases", lambda: {gene: tuple(found) for gene, found in sorted(table.diseases.items())})
    monkeypatch.setattr(reader, "placings", lambda: {disease: tuple(sorted(found, key=lambda p: p.row_rank)) for disease, found in sorted(table.placings.items())})
    monkeypatch.setattr(reader, "entries", lambda: dict(table.entries))
    engine.reachable_genes.cache_clear()

    def cause(gene: str, disease: str, name: str = "A toy disease", scored: int = 1000) -> None:
        table.diseases.setdefault(gene, []).append(reader.Disease(gene, disease, name, ("omim",), scored))

    def place(disease: str, item: str, row: int, column: int, name: str | None = None, track: str = DRUG, drug: str | None = None, of: int = OF) -> str:
        drug = drug or f"EC:{item}"
        table.placings[disease].append(reader.Placing(disease, drug, row, column, of, 4.0 - row / 100))
        entries = list(table.entries.get(drug, ()))
        entries.append(reader.Entry(drug, name or library.items(track)[item].name, track, entry_of(item, track), ("name",)))
        table.entries[drug] = tuple(entries)
        return drug

    made_up.table, made_up.cause, made_up.place = table, cause, place
    made_up.directions["GENE"] = "LoF"
    cause("GENE", "MONDO:1")
    yield made_up
    engine.reachable_genes.cache_clear()


def graded(gene: str = "GENE") -> dict[str, str]:
    """The grade of every lead for a gene, by item."""
    return {c.item: c.grade for c in engine.for_gene(gene)}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The edges of the three grades
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("row, column, grade", [
    (1, 1, "X1"), (10, 200, "X1"),            # the first ten, and the disease in the first hundredth of the drug's diseases (200 of 20,000 is exactly one in a hundred)
    (10, 201, "X2"), (11, 200, "X2"),         # one place past either edge of the first grade
    (30, 1000, "X2"), (10, 1000, "X2"),       # the first thirty with the disease in the first twentieth (1,000 of 20,000 is exactly one in twenty)
    (10, 1001, "X3"), (1, 20_000, "X3"),      # among the first ten, and the disease is not among the first twentieth of the drug's: a drug that is first for a great many diseases
    (30, 1001, None), (11, 1001, None),       # among the first thirty and not among the first ten, with the disease further back than the first twentieth: nothing
    (31, 1, None), (31, 200, None),           # past the first thirty, whatever the other place is
])
def test_the_grade_of_a_placing_is_set_by_its_two_places(row, column, grade):
    assert engine.grade_of(placing(row, column)) == grade


def test_the_edges_of_a_grade_are_shares_of_the_drugs_own_diseases_so_a_drug_with_fewer_diseases_has_a_smaller_number_of_places_for_the_same_share():
    assert engine.grade_of(placing(5, 100, of=10_000)) == "X1" and engine.grade_of(placing(5, 101, of=10_000)) == "X2"
    assert engine.grade_of(placing(5, 200, of=20_000)) == "X1" and engine.grade_of(placing(5, 201, of=20_000)) == "X2"


def test_each_grade_is_the_first_one_that_fits_in_the_order_of_directness():
    assert engine.GRADES == ("X1", "X2", "X3")
    assert set(engine.MEANING) == set(engine.GRADES)
    assert (engine.FIRST_TEN, engine.FIRST_THIRTY, engine.FIRST_HUNDREDTH, engine.FIRST_TWENTIETH) == (10, 30, 0.01, 0.05)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What a gene gets
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_gene_gets_the_drugs_among_the_first_of_the_diseases_it_causes_in_the_grade_of_each(world):
    a, b, c, d = world.items[:4]
    world.place("MONDO:1", a, 1, 5)
    world.place("MONDO:1", b, 20, 300)
    world.place("MONDO:1", c, 5, 15_000)
    world.place("MONDO:1", d, 25, 15_000)
    assert graded() == {a: "X1", b: "X2", c: "X3"}, "a drug among the first thirty and not the first ten, whose disease is far back in its list, is nothing"


def test_a_gene_that_causes_no_disease_with_a_list_has_nothing_and_is_not_reached(world):
    world.place("MONDO:1", world.items[0], 1, 1)
    assert engine.for_gene("NO_SUCH_GENE") == [] and "NO_SUCH_GENE" not in engine.reachable_genes()
    assert engine.reachable_genes() == {"GENE"}


def test_a_gene_with_a_disease_and_no_lead_is_not_reached_whatever_the_reason_it_has_none(world):
    """Three genes cause a disease that MATRIX has a list for, and each has no lead for a different reason. On the real tables every gene with a disease has a lead, so only a made-up world can tell the two apart."""
    world.place("MONDO:1", world.items[0], 1, 5)
    world.cause("PAST", "MONDO:2")
    world.place("MONDO:2", world.items[1], 20, 5_000)                      # among the first thirty and not the first ten, with the disease far back in the drug's list: no grade
    world.cause("NOENTRY", "MONDO:3")
    world.table.placings["MONDO:3"].append(reader.Placing("MONDO:3", "EC:NO_ENTRY", 1, 5, OF, 4.0))       # a grade, for a drug that no catalogue has an entry for
    world.cause("WORSE", "MONDO:4")
    world.directions["WORSE"] = "LoF"
    world.drug("WORSE", world.items[2], "INHIBITOR")
    world.place("MONDO:4", world.items[2], 1, 5)                           # a grade, for a drug that would make the loss worse
    assert set(reader.diseases()) == {"GENE", "PAST", "NOENTRY", "WORSE"}
    assert [engine.for_gene(gene) for gene in ("PAST", "NOENTRY", "WORSE")] == [[], [], []]
    assert engine.reachable_genes() == {"GENE"}


def test_a_drug_that_no_catalogue_has_an_entry_for_is_not_a_lead(world):
    world.place("MONDO:1", world.items[0], 1, 1)
    world.table.placings["MONDO:1"].append(reader.Placing("MONDO:1", "EC:NO_ENTRY", 2, 1, OF, 3.9))
    assert list(graded()) == [world.items[0]]


def test_an_entry_that_is_not_a_row_of_the_catalogue_is_passed_over(world):
    """The table of entries is made from the catalogue, so on the real tables there is none (the test of the reader below holds each entry to the catalogue); the other methods pass over such a row the same way."""
    world.place("MONDO:1", world.items[0], 1, 1)
    world.table.placings["MONDO:1"].append(reader.Placing("MONDO:1", "EC:STALE", 2, 1, OF, 3.9))
    world.table.entries["EC:STALE"] = (reader.Entry("EC:STALE", "Stale", DRUG, "T4:NOT-A-ROW", ("name",)),)
    assert list(graded()) == [world.items[0]]


def test_the_best_place_of_a_drug_over_the_diseases_a_gene_causes_and_over_the_drugs_that_stand_for_it_is_the_one_used(world):
    a, b = world.items[:2]
    world.cause("GENE", "MONDO:2", name="A second disease")
    world.place("MONDO:1", a, 8, 4_000)                                   # in the first ten, and the disease far back in the drug's list: a drug that is first for a great many
    world.place("MONDO:2", a, 3, 40, drug="EC:A")                          # the same item in another disease, with both places near the front
    world.place("MONDO:1", b, 28, 600, drug="EC:B1")
    world.place("MONDO:1", b, 6, 100, drug="EC:B2")                       # another drug of MATRIX that stands for the same item, better placed
    found = {c.item: c for c in engine.for_gene("GENE")}
    assert (found[a].grade, found[a].via) == ("X1", "A second disease"), "the first grade of the second disease, and the disease it came from"
    assert found[b].grade == "X1" and len(found) == 2, "one lead for an item, whichever drug of MATRIX it came from"


def test_the_grade_of_a_lead_is_that_of_its_best_placing_and_a_worse_placing_never_replaces_a_better_one(world):
    a = world.items[0]
    world.place("MONDO:1", a, 2, 10, drug="EC:ONE")
    world.place("MONDO:1", a, 9, 3_000, drug="EC:TWO")
    assert graded() == {a: "X1"}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Direction is not judged by MATRIX, and the one thing that can be judged without it is
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("direction, action, offered", [
    ("LoF", "INHIBITOR", False),       # lowering a protein that is already lost makes the disease worse
    ("LoF", "ACTIVATOR", True),
    ("GoF", "ACTIVATOR", False),       # raising a protein that is overactive makes the disease worse
    ("GoF", "INHIBITOR", True),
    ("mixed", "INHIBITOR", True),      # where the direction depends on the variant nothing can be said, so nothing is taken away
    ("mixed", "ACTIVATOR", True),
    ("unresolved", "INHIBITOR", True),
])
def test_a_drug_recorded_as_acting_on_the_genes_own_protein_the_wrong_way_round_is_not_offered(world, direction, action, offered):
    a = world.items[0]
    world.directions["GENE"] = direction
    world.drug("GENE", a, action)
    world.place("MONDO:1", a, 1, 5)
    assert (a in graded()) is offered


def test_a_drug_recorded_against_another_gene_is_not_held_against_this_one(world):
    a = world.items[0]
    world.drug("OTHER", a, "INHIBITOR")
    world.place("MONDO:1", a, 1, 5)
    assert graded() == {a: "X1"}


@pytest.mark.parametrize("entries", ["the drug entry", "the nutrient entry", "both"])
def test_an_item_on_both_catalogues_that_acts_the_wrong_way_round_is_not_offered_whichever_entry_of_it_matrix_has(world, entries):
    """The records of what a drug does are kept under the drug's key, and an item that is on both catalogues is offered under its nutrient key (`library.one_track`), so the rule has to see through the move.
    It is a move of the key for 41 of the 149 items that are on both (for the other 108 the two keys are the same string), so the test takes one of the 41."""
    drug_key, nutrient_key = next((drug, nutrient) for drug, nutrient in sorted(library.same_item_across_tracks().items()) if drug != nutrient)
    world.directions["GENE"] = "LoF"
    world.drug("GENE", drug_key, "INHIBITOR")
    if entries in ("the drug entry", "both"):
        world.place("MONDO:1", drug_key, 1, 5, drug="EC:AS_A_DRUG")
    if entries in ("the nutrient entry", "both"):
        world.place("MONDO:1", nutrient_key, 2, 5, drug="EC:AS_A_NUTRIENT", track=NUTRIENT)
    assert engine.for_gene("GENE") == []
    world.directions["GENE"] = "mixed"
    assert [(c.track, c.item) for c in engine.for_gene("GENE")] == [(NUTRIENT, nutrient_key)], "where the direction is not known the item is offered, once, on the nutrient track"


def test_every_reason_says_it_does_not_judge_the_direction_and_that_the_drug_may_help_or_harm(world):
    world.place("MONDO:1", world.items[0], 1, 5)
    world.place("MONDO:1", world.items[1], 5, 15_000)
    for lead in engine.for_gene("GENE"):
        assert "does not say whether the drug raises or lowers anything, so the direction is not judged and this may help or harm" in lead.because


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What a reason says
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("number, said", [(1, "1st"), (2, "2nd"), (3, "3rd"), (4, "4th"), (10, "10th"), (11, "11th"), (12, "12th"), (13, "13th"), (21, "21st"), (22, "22nd"), (23, "23rd"),
                                          (101, "101st"), (111, "111th"), (112, "112th"), (1001, "1,001st"), (22_472, "22,472nd")])
def test_a_place_is_said_as_an_ordinal_with_its_thousands_separated(number, said):
    assert engine._ordinal(number) == said


def test_a_reason_names_the_drug_the_disease_the_gene_and_both_places_and_says_which_kind_of_drug_it_is(world):
    a, b = world.items[:2]
    world.cause("GENE", "MONDO:3", name="Another disease")
    world.place("MONDO:1", a, 7, 178, of=22_480)
    world.place("MONDO:3", b, 3, 9_000, of=22_000)
    found = {c.item: c for c in engine.for_gene("GENE")}
    name_a, name_b = library.items(DRUG)[a].name, library.items(DRUG)[b].name
    assert (f"puts {name_a} 7th of 1,000 drugs for A toy disease, which GENE causes, and puts that disease 178th of 22,480 diseases for the drug, "
            "so the two lists agree and the drug stands out for this disease and not for every disease") in found[a].because
    assert (f"puts {name_b} 3rd of 1,000 drugs for Another disease, which GENE causes, and puts that disease 9,000th of 22,000 diseases for the drug, "
            "so MATRIX puts this drug high for a great many diseases and its place here says little about this one") in found[b].because
    assert found[a].via == "A toy disease" and found[b].via == "Another disease"


def test_the_name_matrix_gave_a_drug_is_said_beside_the_name_of_the_entry_only_where_they_differ(world):
    a, b = world.items[:2]
    world.place("MONDO:1", a, 1, 5, name="A Name Of Its Own")
    world.place("MONDO:1", b, 2, 5)
    found = {c.item: c for c in engine.for_gene("GENE")}
    assert f"puts {library.items(DRUG)[a].name} (MATRIX's name for it is A Name Of Its Own) 1st" in found[a].because
    assert "MATRIX's name for it" not in found[b].because
    same = world.items[2]
    world.place("MONDO:1", same, 3, 5, name=library.items(DRUG)[same].name.upper())
    assert "MATRIX's name for it" not in {c.item: c for c in engine.for_gene("GENE")}[same].because, "a difference of case is not a difference"


def test_the_register_reads_only_what_the_lead_claims_and_not_the_name_of_the_disease(world):
    """A disease can be named for a drug or an enzyme (a deficiency, a syndrome of a pathway), and a rule that reads the sentence for what a lead does must not read it there."""
    a = world.items[0]
    world.table.diseases["GENE"][0] = reader.Disease("GENE", "MONDO:1", "Inositol-depleting glucosylceramide synthase deficiency", ("omim",), 1000)
    world.place("MONDO:1", a, 1, 5)
    lead = engine.for_gene("GENE")[0]
    assert lead.claim == f"MATRIX puts {library.items(DRUG)[a].name} among the first drugs for a disease that GENE causes"
    assert "Inositol" in lead.because and "Inositol" not in lead.read_by_the_register


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Strength, and the cap
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_strength_is_one_minus_the_geometric_mean_of_the_two_shares():
    assert engine._strength(reader.Placing("D", "E", 1, 1, 10_000, 4.0), 1000) == pytest.approx(1 - (0.001 * 0.0001) ** 0.5, abs=1e-6)
    assert engine._strength(reader.Placing("D", "E", 10, 100, 10_000, 4.0), 1000) == pytest.approx(1 - (0.01 * 0.01) ** 0.5, abs=1e-6)
    assert engine._strength(reader.Placing("D", "E", 1000, 10_000, 10_000, 4.0), 1000) == 0.0, "last in both lists"
    near, far = engine._strength(placing(2, 10), 1000), engine._strength(placing(2, 400), 1000)
    assert near > far and engine._strength(placing(1, 10), 1000) > near, "a place further forward in either list is stronger"


def test_the_strongest_thirty_of_each_grade_are_kept_and_a_grade_does_not_crowd_out_another(world):
    many = world.items[:40]
    for rank, item in enumerate(many):
        world.place("MONDO:1", item, 1 + rank % 10, 300 + rank * 10)      # all X2 (the disease is between the first hundredth and the first twentieth of the drug's)
    world.place("MONDO:1", world.items[40], 5, 20)                         # one X1
    kept = engine.for_gene("GENE")
    by_grade = collections.Counter(c.grade for c in kept)
    assert by_grade == {"X1": 1, "X2": 30}
    strongest = sorted((-engine._strength(placing(1 + rank % 10, 300 + rank * 10), 1000), item) for rank, item in enumerate(many))[:30]
    assert [c.item for c in kept if c.grade == "X2"] == [item for _strength, item in strongest], "the thirty kept are the strongest thirty of the forty, the strongest first"


def test_the_ties_of_the_cap_are_settled_by_the_track_and_the_item_and_not_by_the_order_of_a_dictionary(world):
    for item in world.items[:35]:
        world.place("MONDO:1", item, 4, 300)
    first = [(c.track, c.item) for c in engine.for_gene("GENE")]
    world.table.placings["MONDO:1"].reverse()
    # An item that is on both catalogues is on the nutrient track, which sorts after the drug track.
    assert [(c.track, c.item) for c in engine.for_gene("GENE")] == first == sorted(library.one_track(DRUG, item) for item in world.items[:35])[:30]


def test_an_item_that_is_on_both_catalogues_is_one_lead_on_the_nutrient_track(world):
    drug_key, nutrient_key = next(iter(library.same_item_across_tracks().items()))
    world.place("MONDO:1", drug_key, 2, 5, drug="EC:BOTH")
    world.place("MONDO:1", nutrient_key, 2, 5, drug="EC:BOTH", track=NUTRIENT)
    found = engine.for_gene("GENE")
    assert [(c.track, c.item) for c in found] == [(NUTRIENT, nutrient_key)]


def places_the_cap_leaves_empty(genes: list[str]) -> tuple[int, int]:
    """For genes: how many places a cap applied after the register would fill, and how many of those the cap applied before it leaves empty (chemotherapy and withdrawn drugs held them, and the register removed them)."""
    def shown(gene: str) -> collections.Counter:
        return collections.Counter(n.candidate.grade for n in nominate.nominate(gene, methods=[engine]) if n.shown)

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


def test_the_thirty_are_chosen_before_the_register_and_that_leaves_under_one_place_in_a_hundred_empty_for_the_genes_that_are_shown_or_scored():
    """What the docstring of the method says of the cap, measured. The register removes chemotherapy and withdrawn drugs after the thirty are chosen, so a gene can show fewer than thirty in a grade."""
    from rp8.universe import cdg_genes

    key, _popularity = score.answer_key(score.BY_NAME["development"])
    development = sorted(set(key.genes(DRUG)) | set(key.genes(NUTRIENT)))
    for genes in (sorted(cdg_genes()), development):
        empty, filled = places_the_cap_leaves_empty([gene for gene in genes if gene in reader.diseases()])
        assert filled > 4000 and 0 < empty / filled < 0.01, (empty, filled)
    assert "under one place in a hundred empty" in inspect.getsource(engine)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The reader
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def rows_of(file: str) -> list[dict]:
    with gzip.open(paths.NETWORKS / file, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def test_the_diseases_of_a_gene_are_every_row_of_the_table_by_gene_in_the_order_of_the_table():
    rows = rows_of("matrix_gene_disease.csv.gz")
    found = reader.diseases()
    assert sum(len(v) for v in found.values()) == len(rows) and list(found) == sorted(found)
    assert [(d.gene, d.disease_id) for genes in found.values() for d in genes] == [(r["gene"], r["disease_id"]) for r in rows]
    sample = rows[777]
    one = next(d for d in found[sample["gene"]] if d.disease_id == sample["disease_id"])
    assert (one.name, one.sources, one.scored_drugs) == (sample["disease"], tuple(sample["sources"].split(";")), int(sample["scored_drugs"]))
    assert all(set(d.sources) <= {"omim", "orphanet", "clingen"} and d.sources for genes in found.values() for d in genes)


def test_every_disease_a_gene_causes_has_the_first_thirty_drugs_of_its_list_in_order_and_each_place_is_inside_its_list():
    found = reader.placings()
    nodes = {d.disease_id for genes in reader.diseases().values() for d in genes}
    assert set(found) == nodes, "a list for each disease a gene causes, and for no other"
    scored = {d.disease_id: d.scored_drugs for genes in reader.diseases().values() for d in genes}
    for disease, listed in found.items():
        assert [p.row_rank for p in listed] == list(range(1, 31)), disease
        assert all(1 <= p.column_rank <= p.column_of for p in listed) and listed[-1].row_rank <= scored[disease]
        assert [p.score for p in listed] == sorted((p.score for p in listed), reverse=True), "the better the place, the higher the score"
        assert len({p.drug_id for p in listed}) == 30, "a drug once in a list"


def test_the_entries_of_a_drug_are_entries_of_the_two_catalogues_and_each_was_reached_by_a_known_route():
    keys = {track: library.key_of_entry(track) for track in (DRUG, NUTRIENT)}
    found = reader.entries()
    assert list(found) == sorted(found)
    for drug, entries in found.items():
        assert [(e.track, e.therapeutic_id) for e in entries] == sorted({(e.track, e.therapeutic_id) for e in entries}), "each entry once, in order"
        for entry in entries:
            assert entry.therapeutic_id in keys[entry.track], f"{drug}: {entry.therapeutic_id} is not an entry of the {entry.track} catalogue"
            assert entry.routes and set(entry.routes) <= {"chebi", "inchikey", "name"}
    assert sum(len(v) for v in found.values()) == len(rows_of("matrix_drug_entries.csv.gz"))


def test_a_drug_that_comes_first_in_a_list_has_an_entry_for_most_but_not_all_of_the_drugs_that_do():
    placed = {p.drug_id for listed in reader.placings().values() for p in listed}
    with_an_entry = placed & set(reader.entries())
    assert 0.8 < len(with_an_entry) / len(placed) < 0.95, "biologics, vaccines and cell therapies have no entry in either catalogue"


# The three readers are put to a few made-up rows in the order the real files happen not to be in. They are the cached functions' own bodies (`__wrapped__`), so nothing made up is kept for another test.

@pytest.fixture
def out_of_order(tmp_path, monkeypatch):
    """The three tables with a few rows each, written in an order that is neither the order of the genes, of the places nor of the entries, in a folder that `paths.NETWORKS` points to."""
    def write(file: str, rows: list[tuple]) -> None:
        with gzip.open(tmp_path / file, "wt", encoding="utf-8", newline="") as handle:
            csv.writer(handle).writerows(rows)

    write("matrix_gene_disease.csv.gz", [("gene", "disease_id", "disease", "sources", "scored_drugs"),
                                         ("ZZZ1", "MONDO:9", "A last disease", "omim", 1500), ("AAA1", "MONDO:2", "A second disease", "omim;orphanet", 1743), ("AAA1", "MONDO:1", "A first disease", "clingen", 1700)])
    write("matrix_scores.csv.gz", [("disease_id", "drug_id", "row_rank", "column_rank", "column_of", "score"),
                                   ("MONDO:2", "EC:2", 2, 40, 20_000, "3.5"), ("MONDO:1", "EC:1", 3, 7, 21_000, "3.4"), ("MONDO:2", "EC:1", 1, 5, 21_000, "3.9"),
                                   ("MONDO:1", "EC:3", 1, 9, 19_000, "3.8"), ("MONDO:1", "EC:2", 2, 11, 20_000, "3.6")])
    write("matrix_drug_entries.csv.gz", [("drug_id", "drug", "track", "therapeutic_id", "routes"),
                                         ("EC:2", "Drug two", NUTRIENT, "N:2", "name"), ("EC:1", "Drug one", NUTRIENT, "N:9", "chebi+name"), ("EC:1", "Drug one", DRUG, "T4:5", "inchikey"),
                                         ("EC:1", "Drug one", DRUG, "T4:1", "chebi+inchikey+name")])
    monkeypatch.setattr(paths, "NETWORKS", tmp_path)


def test_the_diseases_of_a_gene_are_read_with_their_places_in_the_table_and_the_genes_in_order(out_of_order):
    found = reader.diseases.__wrapped__()
    assert list(found) == ["AAA1", "ZZZ1"]
    assert found["AAA1"] == (reader.Disease("AAA1", "MONDO:2", "A second disease", ("omim", "orphanet"), 1743), reader.Disease("AAA1", "MONDO:1", "A first disease", ("clingen",), 1700)), "the order of the table"
    assert found["ZZZ1"] == (reader.Disease("ZZZ1", "MONDO:9", "A last disease", ("omim",), 1500),)


def test_the_drugs_of_a_disease_are_read_with_the_first_of_its_list_first_whatever_the_order_of_the_table(out_of_order):
    found = reader.placings.__wrapped__()
    assert list(found) == ["MONDO:1", "MONDO:2"]
    assert [(p.row_rank, p.drug_id) for p in found["MONDO:1"]] == [(1, "EC:3"), (2, "EC:2"), (3, "EC:1")]
    assert found["MONDO:2"] == (reader.Placing("MONDO:2", "EC:1", 1, 5, 21_000, 3.9), reader.Placing("MONDO:2", "EC:2", 2, 40, 20_000, 3.5))


def test_the_entries_of_a_drug_are_read_by_track_and_row_of_the_catalogue_whatever_the_order_of_the_table(out_of_order):
    found = reader.entries.__wrapped__()
    assert list(found) == ["EC:1", "EC:2"]
    assert found["EC:1"] == (reader.Entry("EC:1", "Drug one", DRUG, "T4:1", ("chebi", "inchikey", "name")), reader.Entry("EC:1", "Drug one", DRUG, "T4:5", ("inchikey",)),
                             reader.Entry("EC:1", "Drug one", NUTRIENT, "N:9", ("chebi", "name")))
    assert found["EC:2"] == (reader.Entry("EC:2", "Drug two", NUTRIENT, "N:2", ("name",)),)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The real tables against a second reading
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def the_grades_worked_out_again(gene: str, diseases: dict, scores: dict, entries: dict) -> dict[tuple[str, str], str]:
    """The grade of every item for a gene, worked out from the three files read as plain rows, with the thresholds written out as numbers and no use of the reader or of the method."""
    keys = {track: library.key_of_entry(track) for track in (DRUG, NUTRIENT)}
    direction = pharm.directions().get(gene)
    worse = {library.one_track(DRUG, r.item) for r in pharm.records().get(gene, ()) if (direction == "LoF" and r.lowers) or (direction == "GoF" and r.raises)}
    best: dict[tuple[str, str], tuple[int, float]] = {}
    for disease in diseases.get(gene, ()):
        for row in scores[disease["disease_id"]]:
            rank, column, of = int(row["row_rank"]), int(row["column_rank"]), int(row["column_of"])
            share = column / of
            grade = 0 if rank <= 10 and share <= 0.01 else 1 if rank <= 30 and share <= 0.05 else 2 if rank <= 10 else None
            if grade is None:
                continue
            for entry in entries.get(row["drug_id"], ()):
                key = keys[entry["track"]].get(entry["therapeutic_id"])
                if key is None:
                    continue
                at = library.one_track(entry["track"], key)
                if at in worse:
                    continue
                strength = round(1.0 - ((rank / int(disease["scored_drugs"])) * share) ** 0.5, 6)
                if at not in best or (grade, -strength) < best[at]:
                    best[at] = (grade, -strength)
    out: dict[tuple[str, str], str] = {}
    for grade in range(3):
        of_grade = sorted((minus_strength, at) for at, (g, minus_strength) in best.items() if g == grade)      # the strongest first, a tie by the track and the item
        out.update({at: ("X1", "X2", "X3")[grade] for _minus_strength, at in of_grade[:30]})
    return out


def test_the_real_tables_give_the_grades_a_second_reading_gives_for_a_sample_of_genes_and_every_cdg_gene():
    diseases, scores, entries = collections.defaultdict(list), collections.defaultdict(list), collections.defaultdict(list)
    for row in rows_of("matrix_gene_disease.csv.gz"):
        diseases[row["gene"]].append(row)
    for row in rows_of("matrix_scores.csv.gz"):
        scores[row["disease_id"]].append(row)
    for row in rows_of("matrix_drug_entries.csv.gz"):
        entries[row["drug_id"]].append(row)
    from rp8.universe import cdg_genes
    genes = sorted(set(random.Random(8).sample(sorted(diseases), 250)) | (set(cdg_genes()) & set(diseases)))
    assert len(genes) > 300
    graded_leads = 0
    for gene in genes:
        expected = the_grades_worked_out_again(gene, diseases, scores, entries)
        found = {(c.track, c.item): c.grade for c in engine.for_gene(gene)}
        assert found == expected, gene
        graded_leads += len(found)
    assert graded_leads > 3000


def test_every_gene_with_a_disease_is_reached_exactly_when_it_has_a_lead():
    reached = engine.reachable_genes()
    assert reached <= set(reader.diseases()) and len(reached) > 4000
    for gene in random.Random(9).sample(sorted(reader.diseases()), 120):
        assert (gene in reached) == bool(engine.for_gene(gene)), gene


def test_a_lead_is_never_a_drug_recorded_as_acting_on_the_genes_own_protein_the_wrong_way_round_and_the_rule_does_something_on_the_real_tables():
    """Found on the real tables: a drug MATRIX puts first for a disease a gene causes that ChEMBL records as lowering that gene's protein, where the gene's loss is the disease. The guard must remove it."""
    removed = 0
    for gene, diseases in reader.diseases().items():
        direction = pharm.directions().get(gene)
        wrong = {library.one_track(DRUG, r.item) for r in pharm.records().get(gene, ()) if (direction == "LoF" and r.lowers) or (direction == "GoF" and r.raises)}
        if not wrong:
            continue
        offered = {(c.track, c.item) for c in engine.for_gene(gene)}
        assert not (offered & wrong), gene
        keys = {track: library.key_of_entry(track) for track in (DRUG, NUTRIENT)}
        placed = {library.one_track(e.track, keys[e.track][e.therapeutic_id]) for d in diseases for p in reader.placings()[d.disease_id] if engine.grade_of(p)
                  for e in reader.entries().get(p.drug_id, ())}
        removed += len(placed & wrong)
    assert removed > 0, "the real tables have a case the guard removes, so that this test is not one that nothing can fail"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the documents say of the tables is what the tables say
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_hundred_drugs_hold_three_places_in_five_of_the_first_thirty_of_the_diseases():
    counted = collections.Counter(p.drug_id for listed in reader.placings().values() for p in listed)
    share = sum(count for _drug, count in counted.most_common(100)) / sum(counted.values())
    assert 0.55 < share < 0.65 and len(counted) == 1410, (share, len(counted))
    assert "the hundred that come up most often hold three places in five" in " ".join(reader.__doc__.split()) and "1,410 drugs" in reader.__doc__
    assert "A hundred drugs hold three of every five places" in " ".join(engine.__doc__.split())


def test_the_two_lists_of_a_pair_agree_far_more_than_chance_which_is_why_the_first_grade_is_the_one_that_stands_out():
    first_ten = [p for listed in reader.placings().values() for p in listed if p.row_rank <= 10]
    share = sum(1 for p in first_ten if p.column_rank / p.column_of <= engine.FIRST_HUNDREDTH) / len(first_ten)
    assert 0.14 < share < 0.20, "about one in six, where unrelated lists would give one in a hundred"
    assert "about one in six" in inspect.getsource(engine), "the comment beside the constants says what this measures"


def test_some_diseases_have_fewer_drugs_than_the_list_holds_because_the_table_leaves_out_the_pairs_it_was_trained_on():
    scored = {d.disease_id: d.scored_drugs for genes in reader.diseases().values() for d in genes}
    fewer = sum(1 for n in scored.values() if n < max(scored.values()))
    assert (fewer, len(scored)) == (455, 7452) and "455 of the 7,452" in reader.__doc__


def test_what_the_method_says_it_was_learned_on_is_what_the_record_of_the_fetch_found_the_documentation_to_say():
    import json
    records = {entry["path"]: entry for entry in json.loads((paths.PACKAGE.parent / "scripts" / "v8_fetched_inputs.json").read_text(encoding="utf-8"))} if (paths.PACKAGE.parent / "scripts").is_dir() else None
    said = engine.LEARNED_ON
    assert "curated drug-disease pairs" in said and "taken from regulatory authorities" in said and "left out of the public table" in said
    assert f"the first {engine.FIRST_TEN} and the first {engine.FIRST_THIRTY}" in said and f"at most {engine.MOST_PER_GRADE} leads" in said
    if records is not None:
        checks = records["networks/matrix_scores.csv.gz"]["origin"]["checks"]
        assert checks["the documentation says that the pipeline trains models on curated drug-disease pairs"] == 1
        assert checks["the documentation says that one training set is taken from regulatory authorities"] == 1
        assert checks["the documentation says that the pairs used in training are left out of the table"] == 1
        assert checks["rows of an Every Cure drug marked as a known positive or a known negative"] == 0, "so the table itself says nothing of which pairs were trained on, and the claim rests on the documentation"


def test_the_method_declares_a_resource_it_shares_with_a_list_of_approvals_and_the_benchmark_flags_it_in_words():
    assert engine.INPUT_RESOURCES == (resources.MATRIX, resources.MONARCH, resources.FDA, resources.EMA)
    flags = ancestry.for_methods([engine], {resources.FDA: 10, resources.CHEMBL: 100, resources.GENEREVIEWS: 37})["matrix"]
    assert [flag["resource"] for flag in flags] == [resources.FDA]
    assert flags[0]["says"].startswith("Possible leakage: the inputs of matrix include FDA labels and approvals, and 10 of the 147 known treatments on this list")
    assert ancestry.for_methods([engine], {resources.CHEMBL: 100})["matrix"] == [], "a list that took nothing from a regulator shares nothing with it"


def test_the_method_is_added_in_version_8_says_what_it_cannot_do_and_can_be_put_to_the_benchmark():
    assert engine in ADDED_IN_VERSION_8 and engine.METHOD == "matrix" and engine.CAN_BE_TESTED
    assert "it does not say why the drug and the disease go together" in engine.CANNOT and "the direction is not judged" in engine.CANNOT
    assert "the public table leaves out the pairs MATRIX was trained on" in engine.CANNOT and "regulatory authorities" in engine.CANNOT
