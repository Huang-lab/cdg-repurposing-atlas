"""The builder of the answer list that no earlier version opened, checked on a world small enough to work out on paper.

Nothing here reads a real source: every table is made by hand, with two or three rows for each rule, so that a rule that is wrong shows as a row that is where it should not be. The world is the same for every test,
and what it should make is written out in `EXPECTED`, row by row, from the rules and not from running the builder. The last tests read the real catalogues, to hold the formats of their identifiers to the ones the tables use,
and read the list the builder makes back through the same reader the scorer uses, so that what the builder says of its size is what the scorer will find.
"""
from __future__ import annotations

import csv
import gzip
import json
import re
from collections import defaultdict

import pandas as pd
import pytest

from rp8 import inputs, library, paths, resources
from rp8.benchmark import block_e, freeze, score, truth
from rp8.benchmark.block_e import Entry, Tables, World

DRUG, NUTRIENT = library.DRUG, library.NUTRIENT
CAUSAL, CAUSAL_LOF, CAUSAL_GOF = block_e.CAUSAL_ASSOCIATIONS
NOT_CAUSAL = "Candidate gene tested in"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A world small enough to work out on paper
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def hgnc(number: int, symbol: str, previous: str = "", alias: str = "") -> dict:
    return {"hgnc_id": f"HGNC:{number}", "symbol": symbol, "previous": previous, "alias": alias}


HGNC = (
    hgnc(1, "GENEA"), hgnc(2, "GENEB"), hgnc(3, "GENEC"), hgnc(4, "GENED"), hgnc(5, "GENEE"), hgnc(6, "GENEF"),
    hgnc(7, "NEWG", previous="OLDG"), hgnc(8, "CDGX"), hgnc(9, "PARTX"), hgnc(10, "GRPMATE"), hgnc(11, "DEVY"), hgnc(12, "GENEL"),
    *(hgnc(20 + n, f"GENEH{n}") for n in range(1, 7)),
)
# What the package knows: the genes that are named, the one that sits in a complex with a named gene, the one that shares an older group with a named gene, and the two that share a complex with each other.
NAMED = {"CDG": ("CDGX",), "development": ("DEVY", "OLDG", "NOSUCH")}
PARTNERS = {"CDGX": frozenset({"PARTX"}), "GENEC": frozenset({"GENED"}), "GENED": frozenset({"GENEC"})}
OLDER_GROUPS = {"DEVY": "cluster-Y", "GRPMATE": "cluster-Y"}

ENTRIES = (
    Entry(DRUG, "T1", "I1", "ALPHADRUG", chembl_id="CHEMBL1", pubchem_cid="11", inchikey="KEY1-AAAAAAAAAA-N"),
    Entry(DRUG, "T1b", "I1", "ALPHADRUG SODIUM", chembl_id="CHEMBL1B"),
    Entry(DRUG, "T2", "I2", "BETADRUG", chembl_id="CHEMBL2", chebi_id="CHEBI:2"),
    Entry(DRUG, "T3", "I3", "GAMMADRUG", inchikey="KEY3-AAAAAAAAAA-N"),
    Entry(DRUG, "T4", "I4", "LOOKALIKE", chembl_id="CHEMBL1", borrows=True),
    Entry(NUTRIENT, "N1", "NI1", "VITAMIN", chebi_id="CHEBI:99", pubchem_cid="99"),
)


def world(**changes) -> World:
    found = dict(entries=ENTRIES, named=NAMED, group_of=lambda symbol: OLDER_GROUPS.get(symbol, symbol), partners_of=lambda symbol: PARTNERS.get(symbol, frozenset()), one_track=lambda track, key: (track, key))
    return World(**{**found, **changes})


def drug(struct_id, approvals="FDA", atc="", chembl="", pubchem="", chebi="", inchikey="", parent=""):
    return {"struct_id": struct_id, "name": f"drug {struct_id}", "inchikey": inchikey, "parent_ids": parent, "approvals": approvals, "atc_codes": atc, "chembl_ids": chembl, "pubchem_cids": pubchem, "chebi_ids": chebi}


def indication(struct_id, concept, umls="", snomed="", relationship="indication", name=None):
    return {"struct_id": struct_id, "concept_id": concept, "relationship": relationship, "concept": name or f"disease {concept}", "umls_cui": umls, "snomed_id": snomed}


def edge(drug_id, disease, predicate="biolink:treats", reliability="HIGH", flags="", name=None):
    return {"drug": drug_id, "predicate": predicate, "disease": disease, "disease_name": name or f"disease {disease}", "reliability": reliability, "flags": flags}


def term(mondo, kind, value):
    return {"mondo_id": mondo, "kind": kind, "value": value}


def association(orpha, hgnc_id, symbol, kind=CAUSAL):
    return {"orpha": orpha, "association": kind, "hgnc_id": hgnc_id, "symbol": symbol}


DRUGCENTRAL_DRUGS = (
    drug("S1", "FDA;EMA", "A10BA02", chembl="CHEMBL1"),                                # an approved drug that is an entry, by its ChEMBL identifier
    drug("S2", "FDA", "N03AX09", chembl="CHEMBL2"),                                    # approved, and of a class that treats a symptom
    drug("S3", "", "", inchikey="KEY3-AAAAAAAAAA-N"),                                  # an entry by its InChIKey, but no authority approved it
    drug("S4", "PMDA", "", chembl="CHEMBLX", parent="S1"),                             # a salt, whose parent is an entry
    drug("S5", "FDA", "", chembl="CHEMBL404"),                                         # approved, but nothing in the catalogues is it
    drug("S6", "EMA", "A11CC05", chebi="CHEBI:99"),                                    # approved, a vitamin: an entry of the nutrient catalogue
)
DRUGCENTRAL_INDICATIONS = (
    indication("S1", "C1", umls="C0000001"), indication("S2", "C1", umls="C0000001"), indication("S3", "C1", umls="C0000001"), indication("S1", "C1", umls="C0000001", relationship="contraindication"),
    indication("S4", "C2", umls="C0000002", snomed="222"),
    indication("S5", "C3", umls="C0000003"),
    indication("S6", "C4", umls="C0000004"),
    indication("S1", "C5", umls="C0000005"),            # six causal genes
    indication("S1", "C6", umls="C0000006"),            # holds a gene that is left out
    indication("S1", "C7", umls="C0000007"),            # reaches no gene
    indication("S1", "C8", umls="C0000008"),            # holds a gene that shares an older group with a named gene
    indication("S1", "C9", umls="C0000009"),            # five causal genes, the most there may be
    indication("S1", "C10", umls="C0000010"),           # reaches a gene only through the exact match of Orphanet to UMLS
)
MEDIC_DRUGS = (
    {"drug": "D1", "name": "d1", "chembl_ids": "", "pubchem_cids": "", "chebi_ids": "CHEBI:2"},
    {"drug": "D2", "name": "d2", "chembl_ids": "", "pubchem_cids": "11", "chebi_ids": ""},
    {"drug": "D3", "name": "d3", "chembl_ids": "CHEMBL404", "pubchem_cids": "", "chebi_ids": ""},
    {"drug": "D4", "name": "d4", "chembl_ids": "CHEMBL2", "pubchem_cids": "", "chebi_ids": ""},         # the ChEMBL identifier of S2, which treats a symptom, so that DrugCentral says what D4 is
)
MEDIC_EDGES = (
    edge("D1", "MONDO:2"), edge("D2", "MONDO:2"),
    edge("D1", "MONDO:3", reliability="LOW"), edge("D1", "MONDO:4", flags="polarity_unverified"), edge("D1", "HP:1"), edge("D1", "MONDO:5", predicate="biolink:contraindicated_in"),
    edge("D3", "MONDO:6"),
    edge("D2", "UMLS:C0000001"), edge("D1", "UMLS:C0000001"),
    edge("D4", "MONDO:7"),                                                                              # the only drug of a disease that reaches a gene, and a drug that treats a symptom
)
ORPHANET_GENES = (
    association("100", "HGNC:2", "GENEB"), association("100", "HGNC:3", "GENEC", NOT_CAUSAL), association("100", "HGNC:99", "ONLYORPHA", CAUSAL_LOF),
    association("300", "HGNC:12", "GENEL", CAUSAL_GOF),
)
ORPHANET_MATCHES = ({"orpha": "300", "source": "UMLS", "reference": "C0000010"}, {"orpha": "999", "source": "MONDO", "reference": "MONDO:1"})
MONDO = (
    term("MONDO:1", "umls", "C0000001"), term("MONDO:1", "orphanet", "100"), term("MONDO:1", "germline_gene", "HGNC:1"), term("MONDO:1", "metabolic", "1"),
    term("MONDO:2", "germline_gene", "HGNC:4"),
    term("MONDO:20", "umls", "C0000002"), term("MONDO:20", "sctid", "222"), term("MONDO:20", "germline_gene", "HGNC:3"),
    term("MONDO:40", "umls", "C0000004"), term("MONDO:40", "germline_gene", "HGNC:6"),
    term("MONDO:50", "umls", "C0000005"), *(term("MONDO:50", "germline_gene", f"HGNC:{20 + n}") for n in range(1, 7)),
    term("MONDO:60", "umls", "C0000006"), term("MONDO:60", "germline_gene", "HGNC:5"), term("MONDO:60", "germline_gene", "HGNC:8"),
    term("MONDO:70", "umls", "C0000007"),
    term("MONDO:7", "germline_gene", "HGNC:6"),
    term("MONDO:80", "umls", "C0000008"), term("MONDO:80", "germline_gene", "HGNC:10"),
    term("MONDO:90", "umls", "C0000009"), *(term("MONDO:90", "germline_gene", f"HGNC:{20 + n}") for n in range(1, 6)),
)
TABLES = Tables(
    dc_indications=DRUGCENTRAL_INDICATIONS, dc_drugs=DRUGCENTRAL_DRUGS, medic_edges=MEDIC_EDGES, medic_drugs=MEDIC_DRUGS,
    orphanet_genes=ORPHANET_GENES, orphanet_matches=ORPHANET_MATCHES, orphanet_metabolic=({"orpha": "100"},), mondo=MONDO, hgnc=HGNC,
)

DC, ME, BOTH = resources.DRUGCENTRAL, resources.MEDIC, resources.joined({resources.DRUGCENTRAL, resources.MEDIC})
# What the rules make of that world, worked out by hand: (gene, entry of the item, the sources that say so, the group).
EXPECTED = {
    ("GENEA", "T1", BOTH, "block_e:GENEA"), ("GENEB", "T1", BOTH, "block_e:GENEA"), ("ONLYORPHA", "T1", BOTH, "block_e:GENEA"),
    ("GENEA", "T2", ME, "block_e:GENEA"), ("GENEB", "T2", ME, "block_e:GENEA"), ("ONLYORPHA", "T2", ME, "block_e:GENEA"),
    ("GENEC", "T1", DC, "block_e:GENEC"),
    ("GENED", "T1", ME, "block_e:GENEC"), ("GENED", "T2", ME, "block_e:GENEC"),
    ("GENEF", "N1", DC, "block_e:GENEF"),
    *((f"GENEH{n}", "T1", DC, "block_e:GENEH1") for n in range(1, 6)),
    ("GENEL", "T1", DC, "block_e:GENEL"),
}


@pytest.fixture(scope="module")
def made():
    rows, report = block_e.build(TABLES, world())
    return rows, report


def made_as_triples(rows) -> set[tuple]:
    return {(row["gene"], row["therapeutic_id"], row["resource"], row["cluster_id"]) for row in rows}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The rules, one at a time
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def counted(function, tables, entries=ENTRIES):
    steps: dict[str, int] = defaultdict(int)
    return function(tables, block_e.Index(entries), steps), dict(steps)


def test_a_drugcentral_treatment_is_an_indication_of_an_approved_drug_with_no_class_that_treats_a_symptom():
    records, steps = counted(block_e.drugcentral_records, TABLES)
    assert steps == {"indication rows": 12, "of a drug approved by the FDA, the EMA or the PMDA": 11, "of a drug with no ATC class that treats a symptom, and that is not a salt of one that has": 10}, (
        "13 rows, less the contraindication; less the drug no authority approved; less the drug of an antiepileptic class")
    assert sorted(records) == ["C1", "C10", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C9"]
    assert records["C1"].drugs == {"S1"}, "the other two rows of the disease are a drug that is not approved and a drug that treats a symptom, and neither is kept"
    assert {entry.entry_id for entry in records["C1"].entries} == {"T1"}, "by the ChEMBL identifier; the entry that borrows that identifier is not reached by it"
    assert records["C1"].keys == {"UMLS:C0000001"} and records["C2"].keys == {"UMLS:C0000002", "SCTID:222"}


def test_every_authority_that_approves_makes_a_drug_one_and_the_other_kinds_of_approval_do_not():
    tables = Tables(dc_indications=(indication("A", "X1"), indication("B", "X2"), indication("C", "X3"), indication("D", "X4")),
                    dc_drugs=(drug("A", "FDA", chembl="CHEMBL2"), drug("B", "EMA", chembl="CHEMBL2"), drug("C", "PMDA", chembl="CHEMBL2"), drug("D", "YEAR INTRODUCED;MHRA", chembl="CHEMBL2")))
    records, steps = counted(block_e.drugcentral_records, tables)
    assert sorted(records) == ["X1", "X2", "X3"] and steps["of a drug approved by the FDA, the EMA or the PMDA"] == 3


# The classes of the ATC that treat a symptom and not a disease, as `PROTOCOL.md` lists them. They are written out here and not read from the module, so that a class dropped from the module is a failing test.
SYMPTOMATIC_CLASSES = ("N01", "N02", "N03", "N04", "N05", "N06", "M01", "M03", "R05", "R06", "A02", "A03", "A04", "A06", "A07")


def test_the_classes_that_treat_a_symptom_are_the_fifteen_the_protocol_names():
    assert block_e.SYMPTOMATIC_ATC == SYMPTOMATIC_CLASSES


@pytest.mark.parametrize("prefix", SYMPTOMATIC_CLASSES)
def test_a_drug_of_each_class_that_treats_a_symptom_is_left_out(prefix):
    tables = Tables(dc_indications=(indication("A", "X1"),), dc_drugs=(drug("A", "FDA", atc=f"{prefix}AB01", chembl="CHEMBL2"),))
    assert counted(block_e.drugcentral_records, tables)[0] == {}


@pytest.mark.parametrize("code", ["A10BA02", "A11CC05", "L01XE01", "", "N07XX02", "R03AC02", "A05AA02", "A08AA10", "A09AA02", "A12AA04", "A16AA04", "M04AA01", "M05BA04", "R07AA02", "J01CA04", "B03AA01", "C01AA05", "H02AB09", "V03AB35"])
def test_a_drug_of_any_other_class_or_of_none_is_not_left_out(code):
    tables = Tables(dc_indications=(indication("A", "X1"),), dc_drugs=(drug("A", "FDA", atc=code, chembl="CHEMBL2"),))
    assert sorted(counted(block_e.drugcentral_records, tables)[0]) == ["X1"]


def test_one_class_that_treats_a_symptom_among_several_classes_of_a_drug_is_enough_to_leave_it_out():
    tables = Tables(dc_indications=(indication("A", "X1"),), dc_drugs=(drug("A", "FDA", atc="A10BA02;N03AX09", chembl="CHEMBL2"),))
    assert counted(block_e.drugcentral_records, tables)[0] == {}


def test_a_row_about_a_drug_that_drugcentral_does_not_list_is_not_a_treatment():
    records, steps = counted(block_e.drugcentral_records, Tables(dc_indications=(indication("GHOST", "X1"),), dc_drugs=()))
    assert records == {} and steps == {"indication rows": 1}


def test_a_drug_of_drugcentral_reaches_an_entry_by_each_of_the_identifiers_it_has_and_by_no_other_means():
    tables = Tables(dc_indications=tuple(indication(name, f"X{name}") for name in "ABCDE"),
                    dc_drugs=(drug("A", chembl="CHEMBL2"), drug("B", pubchem="11"), drug("C", chebi="CHEBI:2"), drug("D", inchikey="KEY3-AAAAAAAAAA-N"), drug("E", chembl="CHEMBL404", pubchem="404", chebi="CHEBI:404", inchikey="KEY404-AAAAAAAAAA-N")))
    records, _ = counted(block_e.drugcentral_records, tables)
    assert {concept: {entry.entry_id for entry in record.entries} for concept, record in records.items()} == {"XA": {"T2"}, "XB": {"T1"}, "XC": {"T2"}, "XD": {"T3"}, "XE": set()}


def test_a_drug_of_medic_reaches_an_entry_by_each_of_the_identifiers_it_has():
    medic_drugs = tuple({"drug": name, "name": name, "chembl_ids": chembl, "pubchem_cids": pubchem, "chebi_ids": chebi} for name, chembl, pubchem, chebi in
                        (("A", "CHEMBL2", "", ""), ("B", "", "11", ""), ("C", "", "", "CHEBI:99"), ("D", "CHEMBL404", "404", "CHEBI:404")))
    tables = Tables(medic_edges=tuple(edge(name, f"MONDO:{name}") for name in "ABCD"), medic_drugs=medic_drugs)
    records, _ = counted(block_e.medic_records, tables)
    assert {disease: {entry.entry_id for entry in record.entries} for disease, record in records.items()} == {"MONDO:A": {"T2"}, "MONDO:B": {"T1"}, "MONDO:C": {"N1"}, "MONDO:D": set()}


def structures_that_treat_a_symptom() -> tuple[dict, ...]:
    """P is an antiepileptic with a salt, S, that has no class of its own, and T is a salt of Q and of P. Q has no class, and a salt, C, that is a laxative. N is a vitamin. The identifiers of each are told apart by the number, and P has two of one kind."""
    return (
        drug("P", atc="N03AX09", chembl="CHEMBL10;CHEMBL12", pubchem="10", chebi="CHEBI:10"),
        drug("S", parent="P", chembl="CHEMBL11", pubchem="11", chebi="CHEBI:11"),
        drug("T", parent="Q;P", chembl="CHEMBL50", pubchem="50", chebi="CHEBI:50"),
        drug("Q", chembl="CHEMBL20", pubchem="20", chebi="CHEBI:20"),
        drug("C", atc="A06AD11", parent="Q", chembl="CHEMBL21", pubchem="21", chebi="CHEBI:21"),
        drug("N", atc="A11CC05", chembl="CHEMBL30", pubchem="30", chebi="CHEBI:30"),
    )


def test_a_structure_treats_a_symptom_when_it_has_a_class_that_does_or_is_a_salt_of_a_structure_that_has_and_not_when_one_of_its_salts_has():
    symptomatic = block_e.Symptomatic(structures_that_treat_a_symptom())
    assert [symptomatic.structure(name) for name in ("P", "S", "T", "Q", "C", "N", "GHOST")] == [True, True, True, False, True, False, False], (
        "P by its class and S by its parent, and T by the second of its two; Q is the parent of a salt that is used for a symptom, and an ion is the parent of salts that are used for different things, so Q is not; N has a class that treats a disease")
    assert block_e.Symptomatic(()).structure("P") is False and block_e.Symptomatic(()).drug(["CHEMBL10"], ["10"], ["CHEBI:10"]) is False


def test_a_salt_of_a_structure_that_treats_a_symptom_is_left_out_with_it_and_the_parent_of_a_salt_that_does_is_not():
    tables = Tables(dc_indications=tuple(indication(name, f"X{name}") for name in "PSTQCN"), dc_drugs=structures_that_treat_a_symptom())
    records, steps = counted(block_e.drugcentral_records, tables)
    assert sorted(records) == ["XN", "XQ"], "P and C by their classes, S and T by the class of a parent"
    assert steps["of a drug with no ATC class that treats a symptom, and that is not a salt of one that has"] == 2


@pytest.mark.parametrize("column, value", [
    ("chembl_ids", "CHEMBL10"), ("chembl_ids", "CHEMBL12"), ("pubchem_cids", "10"), ("chebi_ids", "CHEBI:10"),            # the structure that has the class, by each of its two ChEMBL identifiers
    ("chembl_ids", "CHEMBL99;CHEMBL12"), ("chembl_ids", "CHEMBL12;CHEMBL99"),                 # a drug that has two, one of them the structure's
    ("chembl_ids", "CHEMBL50"), ("pubchem_cids", "50"), ("chebi_ids", "CHEBI:50"),            # a salt of two structures, one of which has the class
    ("chembl_ids", "CHEMBL11"), ("pubchem_cids", "11"), ("chebi_ids", "CHEBI:11"),            # a salt of it
    ("chembl_ids", "CHEMBL21"), ("pubchem_cids", "21"), ("chebi_ids", "CHEBI:21"),            # a salt that has a class of its own
])
def test_a_drug_of_medic_that_shares_any_one_identifier_with_a_structure_that_treats_a_symptom_is_left_out(column, value):
    drugs = ({"drug": "M", "name": "m", "chembl_ids": "", "pubchem_cids": "", "chebi_ids": "", column: value},)
    tables = Tables(medic_edges=(edge("M", "MONDO:1"),), medic_drugs=drugs, dc_drugs=structures_that_treat_a_symptom())
    records, steps = counted(block_e.medic_records, tables)
    assert records == {} and steps["with the reliability of the pair HIGH and no flag"] == 1 and "of a drug that DrugCentral does not class as one that treats a symptom" not in steps


@pytest.mark.parametrize("chembl, pubchem, chebi", [
    ("CHEMBL20", "", ""), ("", "20", ""), ("", "", "CHEBI:20"),                                # Q, whose salt treats a symptom
    ("CHEMBL30", "30", "CHEBI:30"),                                                            # a vitamin
    ("CHEMBL99", "99", "CHEBI:99"), ("", "", ""),                                              # a drug that DrugCentral does not list, and one with no identifier
])
def test_a_drug_of_medic_that_shares_no_identifier_with_a_structure_that_treats_a_symptom_is_kept(chembl, pubchem, chebi):
    drugs = ({"drug": "M", "name": "m", "chembl_ids": chembl, "pubchem_cids": pubchem, "chebi_ids": chebi},)
    tables = Tables(medic_edges=(edge("M", "MONDO:1"),), medic_drugs=drugs, dc_drugs=structures_that_treat_a_symptom())
    records, steps = counted(block_e.medic_records, tables)
    assert sorted(records) == ["MONDO:1"] and steps["of a drug that DrugCentral does not class as one that treats a symptom"] == 1


def test_an_identifier_is_one_of_its_own_kind_and_never_one_of_another():
    drugs = ({"drug": "M", "name": "m", "chembl_ids": "CHEBI:10", "pubchem_cids": "CHEMBL10", "chebi_ids": "10"},
             {"drug": "K", "name": "k", "chembl_ids": "10", "pubchem_cids": "CHEBI:10", "chebi_ids": "CHEMBL10"})
    tables = Tables(medic_edges=(edge("M", "MONDO:1"), edge("K", "MONDO:2")), medic_drugs=drugs, dc_drugs=structures_that_treat_a_symptom())
    assert sorted(counted(block_e.medic_records, tables)[0]) == ["MONDO:1", "MONDO:2"], "the PubChem number of a drug is not its ChEMBL identifier, whatever the characters"


def test_a_drug_of_medic_with_one_identifier_of_a_structure_that_treats_a_symptom_and_one_of_another_is_left_out():
    drugs = ({"drug": "M", "name": "m", "chembl_ids": "CHEMBL20", "pubchem_cids": "10", "chebi_ids": "CHEBI:30"},)
    tables = Tables(medic_edges=(edge("M", "MONDO:1"),), medic_drugs=drugs, dc_drugs=structures_that_treat_a_symptom())
    assert counted(block_e.medic_records, tables)[0] == {}, "any one of the identifiers is enough"


def test_a_disease_of_medic_whose_only_drugs_treat_a_symptom_is_no_record_and_one_with_another_drug_keeps_that_one():
    drugs = tuple({"drug": name, "name": name, "chembl_ids": chembl, "pubchem_cids": "", "chebi_ids": ""} for name, chembl in (("P", "CHEMBL10"), ("S", "CHEMBL11"), ("Q", "CHEMBL20"), ("G", ""), ("X", "CHEMBL404")))
    edges = (edge("P", "MONDO:1"), edge("S", "MONDO:1"), edge("P", "MONDO:2"), edge("Q", "MONDO:2"), edge("G", "MONDO:3"), edge("X", "MONDO:3"))
    tables = Tables(medic_edges=edges, medic_drugs=drugs, dc_drugs=structures_that_treat_a_symptom())
    records, steps = counted(block_e.medic_records, tables)
    assert sorted(records) == ["MONDO:2", "MONDO:3"] and records["MONDO:2"].drugs == {"Q"} and records["MONDO:3"].drugs == {"G", "X"}
    assert steps["of a drug that DrugCentral does not class as one that treats a symptom"] == 3


def test_an_edge_of_a_drug_that_medic_does_not_list_is_kept_as_a_record_that_nothing_is_an_entry_of():
    records, steps = counted(block_e.medic_records, Tables(medic_edges=(edge("GHOST", "MONDO:1"),), medic_drugs=(), dc_drugs=structures_that_treat_a_symptom()))
    assert sorted(records) == ["MONDO:1"] and records["MONDO:1"].entries == set() and steps["of a drug that DrugCentral does not class as one that treats a symptom"] == 1


def test_a_disease_of_medic_is_held_to_the_classes_in_the_whole_list_and_the_drug_it_leaves_out_gives_no_answer(made):
    rows, _ = made
    assert ("GENEF", "T2") not in {(row["gene"], row["therapeutic_id"]) for row in rows}, "D4 is the drug of MONDO:7, which names GENEF, and D4 shares its ChEMBL identifier with S2, an antiepileptic"


def test_a_medic_disease_with_no_name_is_called_by_its_identifier_and_one_with_a_name_by_that():
    records, _ = counted(block_e.medic_records, Tables(medic_edges=({**edge("D1", "MONDO:9"), "disease_name": ""}, edge("D1", "MONDO:8", name="a name")), medic_drugs=MEDIC_DRUGS))
    assert records["MONDO:9"].name == "MONDO:9" and records["MONDO:8"].name == "a name"


def test_a_medic_disease_is_coded_in_mondo_or_umls_and_no_other_coding_counts():
    assert block_e.DISEASE_PREFIXES == ("MONDO:", "UMLS:")
    others = ("HP:1", "DOID:1", "MESH:D1", "OMIM:1", "ORPHA:1", "NCIT:C1", "SCTID:1", "mondo:1", "umls:C1", "")
    records, steps = counted(block_e.medic_records, Tables(medic_edges=tuple(edge("D1", disease) for disease in others), medic_drugs=MEDIC_DRUGS))
    assert records == {} and steps == {"treats edges": len(others)}


def test_a_medic_treatment_is_a_treats_edge_of_a_coded_disease_with_a_high_pair_and_no_flag():
    records, steps = counted(block_e.medic_records, TABLES)
    assert steps == {"treats edges": 9, "of a disease coded in MONDO or UMLS": 8, "with the reliability of the pair HIGH and no flag": 6, "of a drug that DrugCentral does not class as one that treats a symptom": 5}, (
        "10 edges, less the one that is not a treatment; less the phenotype; less the low pair and the flag; less the drug that treats a symptom")
    assert sorted(records) == ["MONDO:2", "MONDO:6", "UMLS:C0000001"], "MONDO:7 has no drug left, so it is no record"
    assert {entry.entry_id for entry in records["MONDO:2"].entries} == {"T2", "T1"}, "one drug by its ChEBI identifier, one by its PubChem number"
    assert records["MONDO:6"].entries == set() and records["MONDO:6"].drugs == {"D3"}, "a drug that no entry is, which is kept as a record and has nothing to offer"
    assert records["UMLS:C0000001"].keys == {"UMLS:C0000001"}


def test_a_drug_reaches_an_entry_by_an_exact_identifier_and_never_by_its_name():
    index = block_e.Index(ENTRIES)
    assert {e.entry_id for e in index.reach(chembl=["CHEMBL2"])} == {"T2"}
    assert {e.entry_id for e in index.reach(pubchem=["11"])} == {"T1"} and {e.entry_id for e in index.reach(pubchem=["99"])} == {"N1"}
    assert {e.entry_id for e in index.reach(chebi=["CHEBI:2"])} == {"T2"}
    assert {e.entry_id for e in index.reach(inchikey=["KEY3-AAAAAAAAAA-N"])} == {"T3"}
    assert {e.entry_id for e in index.reach(chembl=["CHEMBL2"], pubchem=["11"], chebi=["CHEBI:99"], inchikey=["KEY3-AAAAAAAAAA-N"])} == {"T2", "T1", "N1", "T3"}, "any one is enough"
    assert index.reach(chembl=["ALPHADRUG", "alphadrug"]) == set(), "the name of an entry is not an identifier of it"
    assert index.reach() == set() and index.reach(chembl=["CHEMBL404"]) == set()
    assert {e.entry_id for e in index.reach(chembl=["CHEMBL1"])} == {"T1"}, "T4 carries the ChEMBL identifier of T1 and is another structure, so it is not reached by it"
    assert {e.entry_id for e in index.reach(pubchem=["11"], chembl=["CHEMBL1B"])} == {"T1", "T1b"}, "two entries of one item are two entries"


def test_a_structure_with_two_parents_reaches_the_entries_of_both():
    tables = Tables(dc_indications=(indication("SALT", "X1"),), dc_drugs=(drug("SALT", chembl="CHEMBLX", parent="P1;P2"), drug("P1", chembl="CHEMBL2"), drug("P2", pubchem="11"), drug("P3", chembl="CHEMBL404")))
    records, _ = counted(block_e.drugcentral_records, tables)
    assert {entry.entry_id for entry in records["X1"].entries} == {"T2", "T1"}


def test_a_salt_reaches_the_entries_of_its_parent_as_well_as_its_own():
    records, _ = counted(block_e.drugcentral_records, TABLES)
    assert {entry.entry_id for entry in records["C2"].entries} == {"T1"}, "S4 is a salt with no entry of its own, and S1 is its parent"
    assert list(records["C2"].items()) == [(DRUG, "I1")] and records["C2"].items()[(DRUG, "I1")].entry_id == "T1"


def test_a_record_offers_one_entry_for_each_item_the_first_by_identifier():
    record = block_e.Record(DC, "X", "x", entries={ENTRIES[1], ENTRIES[0], ENTRIES[2], ENTRIES[5]})
    assert {key: entry.entry_id for key, entry in record.items().items()} == {(DRUG, "I1"): "T1", (DRUG, "I2"): "T2", (NUTRIENT, "NI1"): "N1"}


def test_a_disease_is_joined_to_its_causal_genes_by_every_exact_identifier_and_by_nothing_else():
    joins = block_e.Joins(TABLES)
    assert joins.of({"UMLS:C0000001"}).genes == {"HGNC:1", "HGNC:2", "HGNC:99"}, "the term names one gene, the disorder it cites names two causal ones, and the one that is only a candidate is not counted"
    assert joins.of({"MONDO:2"}).genes == {"HGNC:4"}
    assert joins.of({"SCTID:222"}).genes == {"HGNC:3"} and joins.of({"UMLS:C0000002", "SCTID:222"}).genes == {"HGNC:3"}
    assert joins.of({"UMLS:C0000010"}).genes == {"HGNC:12"}, "through the exact match of Orphanet to UMLS, with no MONDO term at all"
    assert joins.of({"MONDO:1"}).genes == {"HGNC:1", "HGNC:2", "HGNC:99"} and joins.of({"MONDO:1"}).metabolic and not joins.of({"MONDO:2"}).metabolic
    assert joins.of({"MONDO:999"}).genes == frozenset() and joins.of({"UMLS:C9999999", "MESH:D000001", "ORPHA:100"}).genes == frozenset(), "a kind of identifier that is not read reaches nothing"
    assert joins.of(set()).genes == frozenset()
    assert joins.of({"UMLS:C0000001", "MONDO:2"}).genes == {"HGNC:1", "HGNC:2", "HGNC:99", "HGNC:4"}, "the genes of every identifier of the disease"


def test_a_mondo_term_reaches_the_disorders_orphanet_matches_to_it_exactly_and_no_other_match():
    genes = (association("77", "HGNC:1", "GENEA"),)
    matched = Tables(orphanet_genes=genes, orphanet_matches=({"orpha": "77", "source": "MONDO", "reference": "MONDO:5"},), mondo=(term("MONDO:5", "umls", "C1"),))
    assert block_e.Joins(matched).of({"MONDO:5"}).genes == {"HGNC:1"}, "the term cites no disorder, and Orphanet matches one to it"
    assert block_e.Joins(matched).of({"UMLS:C1"}).genes == {"HGNC:1"}, "and through the UMLS concept of the term"
    for source in ("MeSH", "UMLS", "OMIM", "ICD-10"):
        other = Tables(orphanet_genes=genes, orphanet_matches=({"orpha": "77", "source": source, "reference": "MONDO:5"},), mondo=(term("MONDO:5", "umls", "C1"),))
        assert block_e.Joins(other).of({"MONDO:5"}).genes == frozenset(), f"a match to {source} is not a match to MONDO"


def test_a_disease_is_an_inborn_error_of_metabolism_by_the_classification_of_orphanet_or_by_mondo_and_either_is_enough():
    genes = (association("1", "HGNC:1", "GENEA"),)
    cited = term("MONDO:1", "orphanet", "1")
    by_orphanet = Tables(orphanet_genes=genes, orphanet_metabolic=({"orpha": "1"},), mondo=(cited,))
    by_mondo = Tables(orphanet_genes=genes, mondo=(cited, term("MONDO:1", "metabolic", "1")))
    by_neither = Tables(orphanet_genes=genes, orphanet_metabolic=({"orpha": "2"},), mondo=(cited, term("MONDO:2", "metabolic", "1")))
    assert block_e.Joins(by_orphanet).of({"MONDO:1"}).metabolic and block_e.Joins(by_mondo).of({"MONDO:1"}).metabolic
    assert not block_e.Joins(by_neither).of({"MONDO:1"}).metabolic
    assert block_e.Joins(by_orphanet).of({"MONDO:1"}).genes == {"HGNC:1"} == block_e.Joins(by_mondo).of({"MONDO:1"}).genes


@pytest.mark.parametrize("kind, causal", [(CAUSAL, True), (CAUSAL_LOF, True), (CAUSAL_GOF, True), (NOT_CAUSAL, False), ("Major susceptibility factor in", False), ("Modifying germline mutation in", False), ("Disease-causing somatic mutation(s) in", False)])
def test_only_the_associations_that_say_a_germline_mutation_causes_the_disease_are_causal(kind, causal):
    tables = Tables(orphanet_genes=(association("5", "HGNC:1", "GENEA", kind),), mondo=(term("MONDO:1", "orphanet", "5"),))
    assert (block_e.Joins(tables).of({"MONDO:1"}).genes == {"HGNC:1"}) is causal


def test_a_gene_is_known_by_its_hgnc_identifier_and_a_renamed_gene_is_still_the_gene():
    genes = block_e.read_genes(HGNC, ORPHANET_GENES)
    assert genes.ids_for("NEWG") == ("HGNC:7",) and genes.ids_for("OLDG") == ("HGNC:7",), "the old symbol of a gene that was renamed"
    assert genes.ids_for("NOSUCH") == () and genes.ids_for("") == ()
    assert genes.symbol_of["HGNC:99"] == "ONLYORPHA" and "ONLYORPHA" not in genes.by_approved, "a gene that only Orphanet names keeps the symbol Orphanet gives it, and is not an approved symbol"
    shared = block_e.read_genes((hgnc(1, "ONE", alias="SHARED"), hgnc(2, "TWO", previous="SHARED")))
    assert shared.ids_for("SHARED") == ("HGNC:1", "HGNC:2"), "a name that two genes have had is both of them, which leaves out more than it has to and never lets one through"
    assert shared.ids_for("ONE") == ("HGNC:1",)
    approved_and_old = block_e.read_genes((hgnc(1, "ONE"), hgnc(2, "TWO", previous="ONE")))
    assert approved_and_old.ids_for("ONE") == ("HGNC:1",), "a symbol that is approved is the gene it is approved for, whoever else has had it"


def test_an_association_of_orphanet_with_no_identifier_names_no_gene_and_the_disease_that_holds_one_is_left_out():
    genes = block_e.read_genes(HGNC, (association("1", "", "SYMBOLONLY"),))
    assert "" not in genes.symbol_of and genes.ids_for("SYMBOLONLY") == ()
    tables = Tables(**{**TABLES.__dict__, "orphanet_genes": (*ORPHANET_GENES, association("100", "", "SYMBOLONLY", CAUSAL))})
    rows, report = block_e.build(tables, world())
    assert {"GENEA", "GENEB", "ONLYORPHA"}.isdisjoint({row["gene"] for row in rows})
    assert report["together"]["left out: a causal gene that neither HGNC nor Orphanet names"] == 2


def test_a_gene_that_hgnc_names_keeps_the_symbol_hgnc_gives_it_whatever_orphanet_calls_it():
    genes = block_e.read_genes(HGNC, (association("1", "HGNC:7", "OLDG"), association("1", "HGNC:50", "ONLYORPHA")))
    assert genes.symbol_of["HGNC:7"] == "NEWG" and genes.symbol_of["HGNC:50"] == "ONLYORPHA"


def test_the_genes_that_are_left_out_are_the_named_genes_their_complex_partners_and_the_groups_of_the_older_lists():
    genes = block_e.read_genes(HGNC)
    out = block_e.leave_out(world(), genes)
    assert out.ids == {"HGNC:8", "HGNC:9", "HGNC:11", "HGNC:7"}, "CDGX and its partner PARTX, DEVY, and NEWG that a list calls OLDG"
    assert out.not_in_hgnc == (("development", "NOSUCH"),), "a symbol HGNC does not know cannot be left out by identifier, and is said so"
    assert out.groups == {"CDGX", "cluster-Y", "OLDG", "NOSUCH"}
    group = world().group_of
    assert out.holds("HGNC:10", "GRPMATE", group), "not named, not a partner, but it shares an older group with a gene that is named"
    assert not out.holds("HGNC:1", "GENEA", group)
    assert out.holds("HGNC:7", "NEWG", group) and out.holds("HGNC:9", "PARTX", group)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The list, as a whole
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_list_the_world_makes_is_the_one_worked_out_by_hand(made):
    rows, _ = made
    assert made_as_triples(rows) == EXPECTED and len(rows) == len(EXPECTED)
    assert [row["truth_id"] for row in rows] == [f"E{n:05d}" for n in range(1, len(rows) + 1)], "numbered in the order of the rows"
    assert [row["gene"] for row in rows] == sorted(row["gene"] for row in rows), "in the order of gene"
    assert {row["label"] for row in rows} == {"positive_strict"} and all(row["therapeutic_id"] == row["intervention_id"] for row in rows)
    assert set(rows[0]) == set(block_e.COLUMNS)


@pytest.mark.parametrize("concepts", [("X1", "X2"), ("X2", "X1")])
def test_when_two_records_offer_two_entries_of_one_item_for_the_same_gene_the_answer_names_the_first_by_identifier_whichever_record_comes_first(concepts):
    tables = Tables(dc_indications=(indication("S1", concepts[0], umls="C1"), indication("S2", concepts[1], umls="C2")), dc_drugs=(drug("S1", chembl="CHEMBL1"), drug("S2", chembl="CHEMBL1B")),
                    mondo=(term("MONDO:1", "umls", "C1"), term("MONDO:1", "germline_gene", "HGNC:1"), term("MONDO:2", "umls", "C2"), term("MONDO:2", "germline_gene", "HGNC:1")), hgnc=HGNC[:1])
    rows, _ = block_e.build(tables, world(named={}))
    assert [(row["gene"], row["therapeutic_id"]) for row in rows] == [("GENEA", "T1")], "one answer, for the item, and it names T1 and not T1b"


def test_a_disease_with_more_genes_than_the_most_is_left_out_and_one_with_exactly_the_most_is_not(made):
    rows, report = made
    assert block_e.MOST_GENES_IN_A_DISEASE == 5
    genes = {row["gene"] for row in rows}
    assert {f"GENEH{n}" for n in range(1, 6)} <= genes, "five genes: kept"
    assert "GENEH6" not in genes, "the sixth gene is in the disease of six, which is left out, and in no other"
    assert report["together"]["left out: more causal genes than the most a disease may have"] == 1


def test_the_most_is_counted_before_any_gene_is_taken_away():
    """A disease of six genes, one of which is left out, is a disease of six: it is not made smaller by what is taken from it, and it is also left out for the gene."""
    names = {"CDG": ("GENEH1",)}
    rows, report = block_e.build(TABLES, world(named=names))
    assert not {row["gene"] for row in rows} & {f"GENEH{n}" for n in range(1, 7)}
    assert report["together"]["left out: more causal genes than the most a disease may have"] == 1
    assert report["together"]["left out: the disease holds a gene that is left out"] == 1, "the disease of five holds GENEH1, so it is left out whole"


def test_a_disease_that_holds_a_gene_that_is_left_out_is_left_out_whole(made):
    rows, report = made
    genes = {row["gene"] for row in rows}
    assert "GENEE" not in genes, "the other gene of a disease that CDGX causes: the disease is in a list already"
    assert "GRPMATE" not in genes, "the disease holds a gene that shares an older group with a named gene"
    assert report["together"]["left out: the disease holds a gene that is left out"] == 2


def test_a_gene_that_is_left_out_is_not_in_the_list_in_any_other_disease_either():
    tables = Tables(**{**TABLES.__dict__, "mondo": (*MONDO, term("MONDO:20", "germline_gene", "HGNC:9"))})
    rows, report = block_e.build(tables, world())
    assert "GENEC" not in {row["gene"] for row in rows}, "the disease of GENEC now also holds PARTX, a partner of a named gene, so the disease is left out whole"
    assert report["together"]["left out: the disease holds a gene that is left out"] == 3


def test_a_disease_that_reaches_a_gene_no_one_names_is_left_out_rather_than_guessed_at():
    tables = Tables(**{**TABLES.__dict__, "orphanet_genes": (*ORPHANET_GENES, association("100", "HGNC:777", "", CAUSAL))})
    rows, report = block_e.build(tables, world())
    assert {"GENEA", "GENEB", "ONLYORPHA"}.isdisjoint({row["gene"] for row in rows}), "the disease holds a gene with no symbol anywhere, which cannot be checked against what is left out"
    assert report["together"]["left out: a causal gene that neither HGNC nor Orphanet names"] == 2, "both the records of the disease"


def test_a_disease_that_reaches_no_gene_and_a_drug_that_is_no_entry_are_counted_and_make_nothing(made):
    _, report = made
    assert report["steps"][DC]["disease records"] == 10 and report["steps"][DC]["disease records with a drug that is an entry of the catalogues"] == 9, "C3 is the drug that no entry is"
    assert report["steps"][ME]["disease records"] == 3 and report["steps"][ME]["disease records with a drug that is an entry of the catalogues"] == 2
    together = report["together"]
    assert together["disease records with a drug that is an entry of the catalogues"] == 11 and together["of them that reach a causal gene"] == 10, "C7 reaches no gene"
    assert together["kept"] == 7 and together["kept, of them an inborn error of metabolism"] == 2, "the disease of GENEA, in both sources"


def test_the_groups_are_the_sets_of_genes_that_share_a_disease_or_a_complex_and_are_named_by_their_first_symbol(made):
    rows, _ = made
    group = {row["gene"]: row["cluster_id"] for row in rows}
    assert group["GENEA"] == group["GENEB"] == group["ONLYORPHA"] == "block_e:GENEA", "one disease"
    assert group["GENEC"] == group["GENED"] == "block_e:GENEC", "two diseases, and the two genes sit in one complex"
    assert {group[f"GENEH{n}"] for n in range(1, 6)} == {"block_e:GENEH1"}
    assert len(set(group.values())) == 5


def test_two_genes_that_each_sit_in_a_complex_with_a_gene_that_is_not_in_the_list_are_not_one_group_for_that():
    partners = {"GENEC": frozenset({"ABSENT"}), "GENEF": frozenset({"ABSENT"})}
    rows, _ = block_e.build(TABLES, world(partners_of=lambda symbol: partners.get(symbol, frozenset())))
    group = {row["gene"]: row["cluster_id"] for row in rows}
    assert group["GENEC"] == "block_e:GENEC" and group["GENEF"] == "block_e:GENEF" and group["GENED"] == "block_e:GENED", "they share a complex with no one that is in the list, so they share nothing"


def test_an_answer_that_both_sources_support_is_recorded_under_both_names_and_one_that_only_one_supports_under_that_one(made):
    rows, _ = made
    by = {(row["gene"], row["therapeutic_id"]): row for row in rows}
    assert by[("GENEA", "T1")]["resource"] == "DrugCentral + MeDIC" and by[("GENEA", "T2")]["resource"] == "MeDIC" and by[("GENEC", "T1")]["resource"] == "DrugCentral"
    assert by[("GENEA", "T1")]["source"] == "DrugCentral C1; MeDIC UMLS:C0000001", "which records support it, sorted"
    assert by[("GENEA", "T1")]["disease_ids"] == "UMLS:C0000001" and by[("GENED", "T2")]["disease_ids"] == "MONDO:2"
    assert by[("GENEA", "T1")]["genes_in_the_disease"] == 3 and by[("GENEH1", "T1")]["genes_in_the_disease"] == 5


def test_the_nutrient_entry_a_drug_is_goes_to_the_nutrient_track_by_the_rule_the_package_has_for_it(made):
    rows, report = made
    assert report["by_track"][NUTRIENT] == {"genes": 1, "groups": 1, "answers": 1}
    assert report["by_track"][DRUG] == {"genes": 11, "groups": 4, "answers": 15}, "12 genes in 5 groups, less the one of the nutrient track; and 16 answers, less the one"
    merged = world(one_track=lambda track, key: (NUTRIENT, "N-ALL") if track == DRUG else (track, key))
    _, report = block_e.build(TABLES, merged)
    assert report["by_track"][DRUG] == {"genes": 0, "groups": 0, "answers": 0} and report["by_track"][NUTRIENT]["answers"] == 12, "every drug item on one nutrient item: one answer for each of the eleven genes, and the answer of the twelfth"


def test_the_report_says_how_large_the_list_is_against_the_floor_and_whether_it_is_large_enough(made):
    _, report = made
    assert report["floor"] == {"genes": score.FIRST_LOOK_FLOOR["genes"], "groups": score.FIRST_LOOK_FLOOR["groups"], "large_enough": {DRUG: False, NUTRIENT: False}}
    assert report["rules"]["most_genes_in_a_disease"] == 5 and report["answers"] == len(EXPECTED)
    assert report["answers_by_source"] == {BOTH: 3, ME: 5, DC: 8}


@pytest.mark.parametrize("floor, large", [({"genes": 11, "groups": 4}, True), ({"genes": 12, "groups": 4}, False), ({"genes": 11, "groups": 5}, False), ({"genes": 10, "groups": 3}, True), ({"genes": 0, "groups": 0}, True)])
def test_the_floor_is_met_at_exactly_the_floor_and_not_when_either_count_falls_short_of_it(monkeypatch, floor, large):
    monkeypatch.setattr(score, "FIRST_LOOK_FLOOR", floor)
    assert block_e.build(TABLES, world())[1]["floor"]["large_enough"][DRUG] is large, "the drug track has 11 genes in 4 groups"


def test_the_report_records_every_rule_it_was_built_by(made):
    _, report = made
    assert report["rules"] == {
        "most_genes_in_a_disease": 5, "approved_by": ["FDA", "EMA", "PMDA"], "no_atc_class_among": list(SYMPTOMATIC_CLASSES), "atc_classes_hold_for": ["DrugCentral", "MeDIC"], "medic_reliability": "HIGH",
        "causal_associations": [CAUSAL, CAUSAL_LOF, CAUSAL_GOF], "label": "positive_strict",
    }
    assert CAUSAL == "Disease-causing germline mutation(s) in" and CAUSAL_LOF == "Disease-causing germline mutation(s) (loss of function) in" and CAUSAL_GOF == "Disease-causing germline mutation(s) (gain of function) in"
    assert block_e.INDICATION == "indication" and block_e.TREATS == "biolink:treats" and block_e.GROUP_PREFIX == "block_e:" and block_e.REPORT_NAME == "block_e_report.json"


def test_the_report_counts_what_was_left_out_and_names_the_symbols_no_list_can_be_left_out_by(made):
    _, report = made
    assert report["left_out"] == {"genes_named_by_each_list": {"CDG": 1, "development": 3}, "identifiers_left_out": 4, "groups_left_out": 4, "symbols_of_a_list_that_hgnc_does_not_know": ["development: NOSUCH"]}


def test_the_report_holds_counts_and_no_pair_of_a_gene_and_a_drug(made):
    rows, report = made
    text = json.dumps(report)
    for row in rows:
        assert row["gene"] not in text, "no gene that is an answer is named"
        assert row["intervention"] not in text, "no drug that is an answer is named"
    assert not re.search(r"\bGENE[A-Z0-9]\b|ONLYORPHA", text)


def test_the_same_tables_in_any_order_make_the_same_list():
    rows, _ = block_e.build(TABLES, world())
    reversed_tables = Tables(**{name: tuple(reversed(getattr(TABLES, name))) for name in block_e.FILES})
    shuffled, _ = block_e.build(reversed_tables, world(entries=tuple(reversed(ENTRIES)), named={name: tuple(reversed(genes)) for name, genes in reversed(list(NAMED.items()))}))
    assert shuffled == rows


def test_nothing_is_written_by_building_the_list(monkeypatch):
    monkeypatch.setattr(block_e.io, "_put", lambda *args, **kwargs: pytest.fail("the builder wrote a file"))
    block_e.build(TABLES, world())


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Building it, once
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def frozen(monkeypatch, tmp_path):
    """The marks the builder decides from, moved into a folder of the test, with nothing changed and the inputs as the manifest says.

    A test is told apart from a person by the variable that pytest sets for each test, and pytest sets it again when the body of the test starts, so a test that builds the list removes it there.
    """
    monkeypatch.setenv("CDG_V8_WORK", str(tmp_path))
    folder = tmp_path / "benchmark"
    folder.mkdir()
    monkeypatch.setattr(paths, "BENCHMARK_OUTPUTS", folder)
    monkeypatch.setattr(paths, "FREEZE_RECORD", folder / "PROTOCOL_FROZEN.json")
    monkeypatch.setattr(paths, "BLOCK_E_ANSWERS", folder / "block_e_answers.csv")
    state = {"changed": [], "inputs": []}
    monkeypatch.setattr(freeze, "verify", lambda: {"frozen": True, "checked": 1, "changed": list(state["changed"])})
    monkeypatch.setattr(inputs, "problems", lambda: list(state["inputs"]))
    (folder / "PROTOCOL_FROZEN.json").write_text("{}", encoding="utf-8")
    return state, folder


def test_the_list_is_refused_under_a_test_before_the_freeze_when_anything_frozen_has_changed_and_once_it_is_built(frozen, monkeypatch):
    state, folder = frozen
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    assert block_e.refusal_reason() == ""
    monkeypatch.setenv("PYTEST_CURRENT_TEST", "the test itself")
    assert "by a person, not by a test" in block_e.refusal_reason()
    monkeypatch.delenv("PYTEST_CURRENT_TEST")
    state["changed"] = ["rp8/a.py", "rp8/b.py"]
    assert "something that was frozen has changed" in block_e.refusal_reason() and "rp8/a.py, rp8/b.py" in block_e.refusal_reason()
    state["changed"] = []
    state["inputs"] = ["not the file that was copied in: inputs/x"]
    assert "what the package reads is not what the manifest records" in block_e.refusal_reason()
    state["inputs"] = []
    (folder / "block_e_answers.csv").write_text("gene\n", encoding="utf-8")
    assert "has been built already" in block_e.refusal_reason()
    (folder / "block_e_answers.csv").unlink()
    (folder / "PROTOCOL_FROZEN.json").unlink()
    assert "nothing has been frozen yet" in block_e.refusal_reason()


def test_building_it_writes_the_list_and_the_report_and_says_how_large_it_is(frozen, monkeypatch):
    _, folder = frozen
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    monkeypatch.setattr(block_e, "read_tables", lambda: TABLES)
    monkeypatch.setattr(block_e, "real_world", world)
    monkeypatch.setattr(block_e, "sources_of_the_inputs", lambda: [{"path": "block_e_sources/x", "sha256": "0" * 64, "bytes": 1, "source": "x", "release": "y"}])
    said = block_e.run()
    assert said == {"answers": len(EXPECTED), "disease_records_kept": 7, "drug_genes": 11, "nutrient_genes": 1, "drug_groups": 4, "nutrient_groups": 1, "large_enough": {DRUG: False, NUTRIENT: False}}
    frame = pd.read_csv(folder / "block_e_answers.csv", dtype=str, keep_default_na=False)
    assert list(frame.columns) == list(block_e.COLUMNS) and len(frame) == len(EXPECTED)
    report = json.loads((folder / "block_e_report.json").read_text(encoding="utf-8"))
    assert report["answers"] == len(EXPECTED) and report["sources"][0]["sha256"] == "0" * 64
    with pytest.raises(PermissionError, match="has been built already"):
        block_e.run()


def test_a_refused_build_writes_nothing(frozen, monkeypatch):
    state, folder = frozen
    monkeypatch.delenv("PYTEST_CURRENT_TEST", raising=False)
    state["changed"] = ["rp8/a.py"]
    monkeypatch.setattr(block_e, "read_tables", lambda: pytest.fail("the sources were read although the build was refused"))
    with pytest.raises(PermissionError, match="has changed"):
        block_e.run()
    assert sorted(path.name for path in folder.iterdir()) == ["PROTOCOL_FROZEN.json"]


def test_the_stage_of_the_package_is_this_module_and_runs_by_name_only():
    from rp8 import stages

    assert stages.BY_NAME["block_e"].module == block_e.__name__ and stages.BY_NAME["block_e"].once and stages.BY_NAME["block_e"].built


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The real catalogues, and the reader the scorer uses
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def real_entries():
    return block_e.catalogue_entries()


def test_the_entries_of_the_real_catalogues_have_the_identifiers_in_the_formats_the_tables_use(real_entries):
    assert {entry.track for entry in real_entries} == {DRUG, NUTRIENT}
    assert len(real_entries) == sum(len(library.items(track)) and sum(len(item.entries) for item in library.items(track).values()) for track in (DRUG, NUTRIENT))
    for entry in real_entries:
        assert not entry.chembl_id or re.fullmatch(r"CHEMBL\d+", entry.chembl_id), entry
        assert not entry.chebi_id or re.fullmatch(r"CHEBI:\d+", entry.chebi_id), entry
        assert not entry.pubchem_cid or entry.pubchem_cid.isdigit(), entry
        assert re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", entry.inchikey), entry
    assert {entry.entry_id for entry in real_entries if entry.borrows} == set(library.entries_that_borrow()), "the entries that borrow another drug's identifier are the ones the package says"
    assert all(entry.track == DRUG for entry in real_entries if entry.borrows)


def test_the_list_is_read_back_by_the_scorers_reader_and_is_as_large_as_the_report_says(tmp_path, real_entries):
    """The builder says how many genes and groups the list has on each track. The scorer finds them by a different road (`truth.build`, which resolves every entry through the item key and the one-track rule), and the two must agree."""
    by_track = {track: [e for e in real_entries if e.track == track and e.chembl_id and not e.borrows and e.entry_id not in library.same_item_across_tracks()] for track in (DRUG, NUTRIENT)}
    first, second = by_track[DRUG][0], next(e for e in by_track[DRUG] if e.item != by_track[DRUG][0].item)
    nutrient = next(e for e in real_entries if e.track == NUTRIENT and e.chebi_id)
    mondo = (term("MONDO:1", "umls", "C0000001"), term("MONDO:1", "germline_gene", "HGNC:1"), term("MONDO:1", "germline_gene", "HGNC:2"),
             term("MONDO:2", "umls", "C0000002"), term("MONDO:2", "germline_gene", "HGNC:3"), term("MONDO:3", "umls", "C0000003"), term("MONDO:3", "germline_gene", "HGNC:4"))
    tables = Tables(
        dc_indications=(indication("S1", "C1", umls="C0000001"), indication("S2", "C2", umls="C0000002"), indication("S3", "C3", umls="C0000003")),
        dc_drugs=(drug("S1", "FDA", chembl=first.chembl_id), drug("S2", "FDA", chembl=second.chembl_id), drug("S3", "FDA", chebi=nutrient.chebi_id)),
        mondo=mondo, hgnc=HGNC[:4],
    )
    rows, report = block_e.build(tables, world(entries=real_entries, named={}, one_track=library.one_track, group_of=lambda symbol: symbol))
    path = tmp_path / "list.csv"
    pd.DataFrame(rows, columns=list(block_e.COLUMNS)).to_csv(path, index=False)
    key = truth.build({"block_e": path}, own_groups=("block_e",))
    for track in (DRUG, NUTRIENT):
        assert (len(key.genes(track)), len(key.groups(track)), len(key.treatments(track))) == tuple(report["by_track"][track][name] for name in ("genes", "groups", "answers")), track
    assert key.groups(DRUG) == ("block_e:GENEA", "block_e:GENEC") and key.groups(NUTRIENT) == ("block_e:GENEC",), "GENEC and GENED sit in one complex, so one group has an answer on each track"
    assert key.resource_counts(DRUG) == {DC: 3} and key.resource_counts(NUTRIENT) == {DC: 1}
    floor = score.floor_of(key, DRUG)
    assert floor["genes"] == 3 and floor["groups"] == 2 and not floor["large_enough"]


def test_the_tables_are_read_from_the_files_of_a_folder_as_the_rows_they_hold(tmp_path):
    written = {}
    for number, (name, file) in enumerate(block_e.FILES.items(), 1):
        columns = block_e.TABLE_COLUMNS[name]
        rows = [{column: f"{name} one" if place == 0 else "" for place, column in enumerate(columns)}, {column: f"two; with, a comma {number}" if place == 0 else str(number) for place, column in enumerate(columns)}]
        write_table(tmp_path / file, columns, rows)
        written[name] = tuple(rows)
    assert block_e.read_tables(tmp_path) == Tables(**written)
    (tmp_path / block_e.FILES["hgnc"]).unlink()
    with pytest.raises(FileNotFoundError):
        block_e.read_tables(tmp_path)


def write_table(path, columns, rows):
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


@pytest.mark.parametrize("name", sorted(block_e.FILES))
def test_a_table_with_other_columns_than_the_ones_the_builder_reads_is_not_read(tmp_path, name):
    """A column is read by its name, so a table another version of the script wrote would read as empty cells, and the answer list would be short without anything saying why."""
    for table, file in block_e.FILES.items():
        write_table(tmp_path / file, block_e.TABLE_COLUMNS[table], [])
    block_e.read_tables(tmp_path)
    columns = block_e.TABLE_COLUMNS[name]
    for other in ([*columns, "an_extra_one"], columns[:-1], [*reversed(columns)] if len(columns) > 1 else ["not_" + columns[0]]):
        write_table(tmp_path / block_e.FILES[name], other, [])
        with pytest.raises(ValueError) as refused:
            block_e.read_tables(tmp_path)
        assert block_e.FILES[name] in str(refused.value) and ", ".join(other) in str(refused.value) and ", ".join(columns) in str(refused.value)
    (tmp_path / block_e.FILES[name]).write_bytes(gzip.compress(b""))
    with pytest.raises(ValueError, match="has the columns none"):
        block_e.read_tables(tmp_path)


def test_the_files_of_the_inputs_the_list_is_made_from_are_named_with_their_hash_and_where_they_came_from(monkeypatch):
    listed = {"files": [
        {"path": "block_e_sources/a.csv.gz", "sha256": "1" * 64, "bytes": 2, "upstream": {"source": "S", "release": "R"}, "kind": "fetched"},
        {"path": "library/drug_library.csv", "sha256": "2" * 64, "bytes": 3, "upstream": {"source": "T", "release": "Q"}},
        {"path": "block_e_sources_not/b.csv.gz", "sha256": "3" * 64, "bytes": 4, "upstream": {"source": "U", "release": "P"}},
    ]}
    monkeypatch.setattr(inputs, "manifest", lambda: listed)
    assert block_e.sources_of_the_inputs() == [{"path": "block_e_sources/a.csv.gz", "sha256": "1" * 64, "bytes": 2, "source": "S", "release": "R"}]


def test_every_table_the_builder_reads_is_one_of_the_files_the_manifest_of_the_inputs_will_name():
    assert set(block_e.FILES) == set(Tables.__dataclass_fields__) == set(block_e.TABLE_COLUMNS)
    assert all(len(set(columns)) == len(columns) and all(re.fullmatch(r"[a-z_]+", column) for column in columns) for columns in block_e.TABLE_COLUMNS.values())
    assert len(set(block_e.FILES.values())) == len(block_e.FILES) and all(name.endswith(".csv.gz") for name in block_e.FILES.values())
