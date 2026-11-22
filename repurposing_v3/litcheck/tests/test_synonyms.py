"""Synonym rules: gene terms (UniProt) and intervention terms (ChEBI through OLS4).

The unit tests use saved real responses (tests/fixtures); the last tests check the built tables."""
import json

import pytest

import synonyms as syn
from common import SYN_DIR, load_equivalence, load_names, load_pairs, strip_html
from conftest import load_fixture


# ---- cleaning -------------------------------------------------------------------------------
def test_html_tags_are_removed_from_library_names():
    assert strip_html("(10<i>R</i>,17<i>S</i>)-dihydroxy") == "(10R,17S)-dihydroxy"
    assert strip_html("<small>D</small>-kynurenine") == "D-kynurenine"
    assert strip_html("13,14-dihydro-15-oxolipoxin A<small><sub>4</sub></small>") == \
        "13,14-dihydro-15-oxolipoxin A4"


def test_cleaned_library_names_equal_the_names_in_the_pairs_file():
    names = load_names()
    bad = [(p["pair_id"], p["intervention_name"]) for p in load_pairs()
           if strip_html(names[p["intervention_id"]]["name"]) != p["intervention_name"]]
    assert bad == []


def test_strip_charge():
    assert syn.strip_charge("coenzyme A(4-)") == "coenzyme A"
    assert syn.strip_charge("L-2-aminoadipate(2−)") == "L-2-aminoadipate"
    assert syn.strip_charge("protium(1+)") == "protium"
    assert syn.strip_charge("iron(2+) sulfate heptahydrate") == "iron(2+) sulfate heptahydrate"
    assert syn.strip_charge("water") == "water"


# ---- genes ----------------------------------------------------------------------------------
def test_ambiguous_bare_symbols_are_never_used_alone():
    assert syn.symbol_terms("MPI") == ["MPI gene", "MPI deficiency"]
    assert syn.symbol_terms("CAD") == ["CAD gene", "CAD deficiency"]
    assert syn.symbol_terms("GALT") == ["GALT gene", "GALT deficiency"]
    assert syn.symbol_terms("OGT") == ["OGT gene", "OGT deficiency"]  # fewer than 4 characters
    assert syn.symbol_terms("PMM2") == ["PMM2"]


def test_uniprot_parse_and_gene_terms_on_a_saved_response():
    parsed = syn.parse_uniprot(load_fixture("uniprot_G6PC3.json"), "G6PC3")
    assert parsed["match"] == "primary_gene_name"
    assert parsed["accession"] == "Q9BUM1"
    assert parsed["recommended"] == "Glucose-6-phosphatase 3"
    assert parsed["recommended_short"] == ["G-6-Pase 3", "G6Pase 3"]
    assert "Glucose-6-phosphatase beta" in parsed["alternative"]
    assert parsed["alternative_short"] == ["G6Pase-beta"]
    assert parsed["gene_synonyms"] == ["UGRP"]
    assert "Neutropenia, severe congenital 4, autosomal recessive" in parsed["disorders"]
    entry = syn.build_gene_entry("G6PC3", parsed)
    assert entry["terms"] == [
        "G6PC3", "Glucose-6-phosphatase 3", "UGRP", "G-6-Pase 3", "G6Pase 3",
        "Glucose-6-phosphatase beta",
        "Ubiquitous glucose-6-phosphatase catalytic subunit-related protein", "G6Pase-beta"]
    assert entry["condition_terms"][0] == "G6PC3"
    assert entry["symbol_ambiguous"] is False


def test_ambiguous_symbol_in_a_saved_response_is_combined_not_bare():
    parsed = syn.parse_uniprot(load_fixture("uniprot_MPI.json"), "MPI")
    entry = syn.build_gene_entry("MPI", parsed)
    assert entry["symbol_ambiguous"] is True
    assert "MPI" not in entry["terms"]
    assert entry["terms"][:3] == ["MPI gene", "MPI deficiency", "Mannose-6-phosphate isomerase"]
    assert "Phosphomannose isomerase" in entry["terms"]
    assert "PMI" not in entry["terms"]  # a 3 character short name is dropped
    assert any(d["term"] == "PMI" for d in entry["dropped"])
    assert "MPI" not in entry["condition_terms"]


def test_uniprot_entry_is_chosen_by_primary_gene_name():
    obj = {"results": [
        {"primaryAccession": "X1", "genes": [{"geneName": {"value": "OTHER"}, "synonyms": [{"value": "ABCD1"}]}]},
        {"primaryAccession": "X2", "genes": [{"geneName": {"value": "ABCD1"}}]}]}
    assert syn.parse_uniprot(obj, "ABCD1")["accession"] == "X2"
    assert syn.parse_uniprot({"results": []}, "ABCD1")["match"] == "none"


def test_gene_terms_are_capped_and_short_names_dropped():
    parsed = {"match": "primary_gene_name", "n_entries": 1, "accession": "X", "recommended": "Name one",
              "recommended_short": ["ab"], "alternative": [f"Alternative name number {i}" for i in range(30)],
              "alternative_short": [], "gene_synonyms": ["XYZ", "XYZW"], "disorders": []}
    entry = syn.build_gene_entry("ABCD9", parsed)
    assert len(entry["terms"]) == syn.MAX_GENE_TERMS
    assert "XYZ" not in entry["terms"] and "ab" not in entry["terms"]
    assert "XYZW" in entry["terms"]


# ---- interventions --------------------------------------------------------------------------
def test_chebi_synonyms_on_a_saved_response():
    ols = syn.parse_ols(load_fixture("ols_copper.json"), "CHEBI:28694")
    assert ols["found"] and ols["label"] == "copper atom"
    entry = syn.build_intervention_entry("N:863", "copper atom", "CHEBI:28694", "", ols)
    assert entry["terms"][0] == "copper atom"
    assert "copper" in entry["terms"]
    assert "Cu" not in entry["terms"] and "29Cu" not in entry["terms"]
    assert all(len(t) >= 4 for t in entry["terms"])
    chebi_names = [n for n in entry["term_sources"] if n["source"].startswith("chebi")]
    assert len(chebi_names) <= syn.MAX_CHEBI_NAMES


def test_short_library_name_is_dropped_when_other_names_exist():
    ols = syn.parse_ols(load_fixture("ols_proton.json"), "CHEBI:24636")
    entry = syn.build_intervention_entry("N:1062", "H+", "CHEBI:24636", "", ols)
    assert "H+" not in entry["terms"]
    assert "proton" in entry["terms"]
    ols = syn.parse_ols(load_fixture("ols_coa.json"), "CHEBI:57287")
    entry = syn.build_intervention_entry("N:851", "CoA", "CHEBI:57287", "", ols)
    assert "CoA" not in entry["terms"]
    assert entry["terms"][0] == "coenzyme A"  # the charge of the ChEBI label is not spelled in text


def test_equivalence_group_name_is_added_to_the_terms():
    ols = {"found": True, "label": "iron(2+) sulfate heptahydrate", "synonyms": ["ferrous sulfate heptahydrate"]}
    entry = syn.build_intervention_entry("N:1133", "iron(2+) sulfate heptahydrate", "CHEBI:75836", "iron", ols)
    assert entry["terms"] == ["iron(2+) sulfate heptahydrate", "iron", "ferrous sulfate heptahydrate"]


def test_only_name_is_never_used_alone():
    ols = {"found": True, "label": "Xy", "synonyms": ["Z"]}
    entry = syn.build_intervention_entry("N:0", "Xy", "CHEBI:0", "", ols)
    assert entry["only_name_fallback"] is True
    assert entry["terms"] == ["Xy supplementation", "Xy treatment"]


def test_at_most_eight_chebi_names_and_drop_rules():
    names = [f"synonym number {chr(97 + i)}" for i in range(20)]
    ols = {"found": True, "label": "label name", "synonyms": names + ["Cu", "D5W", "NSC-12345",
                                                                          "Levodopa component of sinemet"]}
    entry = syn.build_intervention_entry("N:2", "library name", "CHEBI:2", "", ols)
    chebi = [n["term"] for n in entry["term_sources"] if n["source"].startswith("chebi")]
    assert len(chebi) == syn.MAX_CHEBI_NAMES
    assert entry["terms"][0] == "library name"
    reasons = {d["term"]: d["reason"] for d in entry["dropped"]}
    assert reasons["Cu"] == "shorter than 4 characters"
    assert reasons["D5W"] == "shorter than 4 characters"
    assert reasons["NSC-12345"] in ("NSC number", "no word of at least 4 letters")
    assert "brand mixture" in reasons["Levodopa component of sinemet"]


def test_chebi_names_are_ranked_plain_names_first_and_label_first():
    rows = syn.rank_chebi_names("label", ["(2S)-2-amino-3-methylbutanoic acid", "valine", "L-valine", "L-Valine"])
    assert rows[0]["term"] == "label"
    assert [r["term"].lower() for r in rows[1:3]] == ["l-valine", "valine"]
    assert rows[-1]["term"].startswith("(2S)")


# ---- the built tables -----------------------------------------------------------------------
@pytest.fixture(scope="module")
def tables():
    return (json.loads((SYN_DIR / "genes.json").read_text(encoding="utf-8")),
            json.loads((SYN_DIR / "interventions.json").read_text(encoding="utf-8")))


def test_every_pair_has_gene_and_intervention_terms(tables):
    genes, ivs = tables
    for p in load_pairs():
        assert genes[p["gene"]]["terms"], p
        assert ivs[p["intervention_id"]]["terms"], p
        assert genes[p["gene"]]["uniprot_match"] == "primary_gene_name", p["gene"]


def test_built_tables_obey_the_rules(tables):
    genes, ivs = tables
    for g, e in genes.items():
        assert len(e["terms"]) <= syn.MAX_GENE_TERMS
        if e["symbol_ambiguous"]:
            assert g not in e["terms"], g
        for t in e["terms"]:
            assert '"' not in t
    for i, e in ivs.items():
        chebi = [n for n in e["term_sources"] if n["source"].startswith("chebi")]
        assert len(chebi) <= syn.MAX_CHEBI_NAMES, i
        if not e["only_name_fallback"]:
            assert all(len(t) >= syn.MIN_LEN for t in e["terms"]), (i, e["terms"])


def test_equivalence_group_names_are_in_the_terms(tables):
    _, ivs = tables
    eq = load_equivalence()
    wanted = {i for i in {p["intervention_id"] for p in load_pairs()} if i in eq}
    assert wanted
    for i in wanted:
        assert eq[i]["group_name"] in ivs[i]["terms"], i
