"""What the methods that reason from drugs and proteins read, on files small enough to check by hand.

Three methods read these records, and each of them has to read them the same way. The tests write a few rows in the shape of the real files, point the reader at them, and check what comes out:
an action is one whole recorded token, an action with no direction is no record, an entry that borrows another drug's identifier holds none of that drug's records, and only a curated signed edge is an edge.
"""
from __future__ import annotations

import gzip

import pytest

from rp8 import library, paths, pharmacology as pharm

DRUG = library.DRUG
ITEMS = sorted(library.items(DRUG))[:16]


@pytest.fixture
def fresh():
    """The readers cache what they read, so a test that points them at a file of its own clears the caches before and after, and no other test sees it."""
    cached = [pharm._mechanisms, pharm.records, pharm.targets, pharm.targets_of_each_drug, pharm.signed_edges, pharm.bound, pharm._partners_in_the_network, pharm.directions]

    def clear() -> None:
        for function in cached:
            function.cache_clear()

    clear()
    yield
    clear()


def write_mechanisms(folder, rows: list[tuple]) -> None:
    header = "therapeutic_id,molecule_chembl_id,gene,target_chembl_id,target_type,n_components,action_type,direct_interaction,mechanism_of_action\n"
    body = "".join(f"{entry},CHEMBLX,{gene},CHEMBLT,{kind},{n},{action},1,{note}\n" for entry, gene, kind, n, action, note in rows)
    with gzip.open(folder / "chembl_mechanisms.csv.gz", "wt", encoding="utf-8") as handle:
        handle.write(header + body)


def test_an_action_is_a_whole_recorded_token_and_none_is_both():
    assert not (pharm.RAISES & pharm.LOWERS)
    assert "INVERSE AGONIST" in pharm.LOWERS and "INVERSE AGONIST" not in pharm.RAISES, "an inverse agonist is not an agonist"
    assert "ANTAGONIST" in pharm.LOWERS and "ANTAGONIST" not in pharm.RAISES
    assert {"AGONIST", "STABILISER", "CHAPERONE", "OPENER", "ACTIVATOR"} <= pharm.RAISES
    assert {"INHIBITOR", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR", "DEGRADER"} <= pharm.LOWERS


def test_records_are_read_by_whole_action_and_an_action_with_no_direction_is_a_record_of_nothing_but_a_target(fresh, monkeypatch, tmp_path):
    write_mechanisms(tmp_path, [
        ("E1", "GENE1", "SINGLE PROTEIN", 1, "INVERSE AGONIST", "an inverse agonist"),
        ("E2", "GENE1", "SINGLE PROTEIN", 1, "AGONIST", "an agonist"),
        ("E3", "GENE1", "SINGLE PROTEIN", 1, "MODULATOR", "a modulator which has no direction"),
        ("E4", "GENE1", "PROTEIN COMPLEX", 3, "STABILISER", "a stabiliser recorded against a small complex"),
        ("E5", "GENE1", "PROTEIN FAMILY", 40, "ACTIVATOR", "an activator recorded against a large family"),
    ])
    monkeypatch.setattr(paths, "NETWORKS", tmp_path)
    monkeypatch.setattr(library, "key_of_entry", lambda track: {f"E{n}": ITEMS[n] for n in range(1, 6)})
    monkeypatch.setattr(library, "entries_that_borrow", lambda: frozenset())
    found = {r.item: r for r in pharm.records()["GENE1"]}
    assert set(found) == {ITEMS[1], ITEMS[2], ITEMS[4], ITEMS[5]}, "the modulator has no direction and is not a record of a direction"
    assert (found[ITEMS[1]].raises, found[ITEMS[1]].lowers) == (False, True), "the inverse agonist lowers"
    assert (found[ITEMS[2]].raises, found[ITEMS[2]].lowers) == (True, False)
    assert [found[ITEMS[n]].specificity for n in (2, 4, 5)] == [1.0, 0.75, 0.45], "a drug recorded against one protein says more than one recorded against a group"
    assert {item for item, _s in pharm.targets()["GENE1"]} == {ITEMS[1], ITEMS[2], ITEMS[3], ITEMS[4], ITEMS[5]}, "the modulator does act on the protein, and that is all `targets` says"
    assert pharm.targets_of_each_drug()[ITEMS[3]] == 1


def test_the_records_of_an_entry_that_borrows_another_drugs_identifier_are_not_its_own(fresh, monkeypatch, tmp_path):
    write_mechanisms(tmp_path, [
        ("E1", "GENE1", "SINGLE PROTEIN", 1, "ACTIVATOR", "the drug itself"),
        ("E2", "GENE1", "SINGLE PROTEIN", 1, "ACTIVATOR", "a neighbour that carries the same identifier and is another structure"),
        ("E3", "GENE1", "SINGLE PROTEIN", 1, "ACTIVATOR", "an entry that is not in the catalogue"),
    ])
    monkeypatch.setattr(paths, "NETWORKS", tmp_path)
    monkeypatch.setattr(library, "key_of_entry", lambda track: {"E1": ITEMS[0], "E2": ITEMS[1]})
    monkeypatch.setattr(library, "entries_that_borrow", lambda: frozenset({"E2"}))
    assert [r.item for r in pharm.records()["GENE1"]] == [ITEMS[0]]
    assert [item for item, _s in pharm.targets()["GENE1"]] == [ITEMS[0]]


def test_a_record_that_only_an_entry_that_borrows_an_identifier_holds_is_not_a_record_on_the_real_files():
    """The catalogue has rows that carry another approved drug's identifier and are another structure. Where such a row is the only one behind a recorded action, the action is not that item's."""
    import pandas as pd

    frame = pd.read_csv(paths.NETWORKS / "chembl_mechanisms.csv.gz", dtype=str, keep_default_na=False)
    keys, borrowing = library.key_of_entry(DRUG), library.entries_that_borrow()
    assert borrowing
    frame["item"] = frame["therapeutic_id"].map(keys)
    frame["borrowed"] = frame["therapeutic_id"].isin(borrowing)
    own = {(r.gene, r.item, r.action_type) for r in frame[~frame["borrowed"]].itertuples()}
    only_borrowed = {(r.gene, r.item, r.action_type) for r in frame[frame["borrowed"]].itertuples() if (r.gene, r.item, r.action_type) not in own}
    only_borrowed = {row for row in only_borrowed if row[2] in pharm.RAISES | pharm.LOWERS}
    assert only_borrowed, "some recorded actions are held only by such rows, so leaving them out is not an empty rule"
    held = {(gene, record.item, record.action) for gene, records in pharm.records().items() for record in records}
    assert not (only_borrowed & held)


def test_only_curated_signed_edges_are_edges(fresh, monkeypatch, tmp_path):
    header = "source_gene,target_gene,sign,is_curated_core,curation_effort,n_refs,sources\n"
    rows = ["AA,BB,1,1,3,2,x", "AA,CC,-1,1,2,2,x", "AA,DD,1,0,5,2,x", "AA,EE,1,1,1,2,x", "AA,FF,0,1,4,2,x", "AA,AA,1,1,5,2,x"]
    with gzip.open(tmp_path / "omnipath_directed_human.csv.gz", "wt", encoding="utf-8") as handle:
        handle.write(header + "\n".join(rows) + "\n")
    monkeypatch.setattr(paths, "NETWORKS", tmp_path)
    acts_on, acted_on_by = pharm.signed_edges()
    assert acts_on == {"AA": (("BB", 1, 3), ("CC", -1, 2))}, "not curated core, curated by one source, unsigned, and a protein acting on itself are all left out"
    assert acted_on_by == {"BB": (("AA", 1, 3),), "CC": (("AA", -1, 2),)}


def test_a_protein_with_more_partners_than_the_limit_is_a_hub_in_the_direction_it_has_them(fresh, monkeypatch):
    many = tuple((f"X{n}", 1, 5) for n in range(pharm.MAX_DEGREE + 1))
    monkeypatch.setattr(pharm, "signed_edges", lambda: ({"OUT": many, "FEW": many[:3]}, {"IN": many}))
    assert pharm.is_a_hub("OUT") and pharm.is_a_hub("IN") and not pharm.is_a_hub("FEW") and not pharm.is_a_hub("NOBODY")


def test_the_interaction_network_is_read_from_the_experimental_score_and_a_crowded_protein_is_a_hub(fresh, monkeypatch, tmp_path):
    with gzip.open(tmp_path / "string_edges.csv.gz", "wt", encoding="utf-8") as handle:
        handle.write("gene_a,gene_b,experimental,database\nAA,BB,800,0\nAA,CC,499,900\nAA,DD,500,0\nAA,AA,900,0\nBB,AA,600,0\n")
    with gzip.open(tmp_path / "string_degrees.csv.gz", "wt", encoding="utf-8") as handle:
        handle.write("gene,string_deg\nAA,3\nBB,41\nCC,1\n")
    monkeypatch.setattr(paths, "ENGINE_CACHES", tmp_path)
    assert dict(pharm.bound()["AA"]) == {"BB": 800, "DD": 500}, "from 500 up on the experimental score alone, the strongest of two records of a pair, and never a protein with itself"
    assert dict(pharm.bound()["BB"]) == {"AA": 800}
    assert not pharm.is_a_hub_of_the_network("AA") and pharm.is_a_hub_of_the_network("BB"), "BB has 41 partners in the whole network"
    assert pharm.MAX_PARTNERS == 40 and pharm.BOUND_FROM == 500


def test_a_drug_recorded_against_fewer_proteins_has_the_stronger_lead(fresh, monkeypatch):
    one, many = pharm.Record(ITEMS[0], "ACTIVATOR", True, False, 1.0, "x"), pharm.Record(ITEMS[1], "ACTIVATOR", True, False, 1.0, "x")
    monkeypatch.setattr(pharm, "targets_of_each_drug", lambda: {ITEMS[0]: 1, ITEMS[1]: 30})
    assert pharm.drug_strength(one) > pharm.drug_strength(many)
    assert pharm.drug_strength(one, 0.5) == pytest.approx(pharm.drug_strength(one) / 2, abs=1e-5)
    weaker = pharm.Record(ITEMS[0], "ACTIVATOR", True, False, 0.45, "x")
    assert pharm.drug_strength(weaker) < pharm.drug_strength(one), "a drug recorded against a large family says less about one of its proteins"


def test_the_real_records_have_directions_and_the_gene_universe_names_them():
    assert pharm.records() and pharm.targets() and pharm.signed_edges()[0] and pharm.bound()
    assert set(pharm.directions().values()) >= {"LoF", "GoF", "mixed"}
    assert set(pharm.records()) <= set(pharm.targets()), "every protein with a directional record is a protein with a drug on it"
    assert all(pharm.name(record.item) for records in list(pharm.records().values())[:50] for record in records)


def test_what_a_drug_does_is_said_as_a_verb_for_a_clause_about_the_drug_and_as_a_phrase_after_recorded_as():
    raiser, lowerer = pharm.Record("X", "ACTIVATOR", True, False, 1.0, ""), pharm.Record("Y", "INHIBITOR", False, True, 1.0, "")
    assert (pharm.verb(raiser), pharm.verb(lowerer)) == ("raises or props up", "lowers or blocks"), "a drug that raises or props up the protein"
    assert (pharm.acting(raiser), pharm.acting(lowerer)) == ("raising or propping up", "lowering or blocking"), "is recorded as raising or propping up the protein"


def test_no_sentence_of_a_method_says_recorded_as_and_then_a_verb_that_does_not_follow_it():
    """Five methods write 'is recorded as ...' about what a drug does to a protein; a sentence that read 'is recorded as lowers or blocks' went unnoticed for two waves."""
    import pandas as pd

    candidates = pd.read_csv(paths.ENGINE_OUTPUTS / "candidates.csv.gz", dtype=str, keep_default_na=False, usecols=["method", "because"])
    said = candidates[candidates["because"].str.contains("is recorded as ")]
    assert set(said["method"]) == {"target", "suppressor", "proximity", "rescue", "upstream"}, "the check has something to read from each of the five methods that write it"
    assert not said["because"].str.contains(r"recorded as (?:raises|lowers)", regex=True).any()
