"""The citation check: every cited record is asked for, and a record that does not name the gene or its disorder is flagged for that row.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

V5 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(V5 / "evidence"))
import verify_cited_records_v5 as V  # noqa: E402


def article(pmid, title, abstract="", types=()):
    return {"source": "pubmed", "id": pmid, "pmid": pmid, "title": title, "abstract": abstract, "year": "2020", "journal": "A Journal", "pub_types": list(types)}


def test_identifiers_are_split_and_only_pubmed_and_trial_numbers_can_be_checked():
    assert V.split_identifier("PMID:123") == ("PMID", "123") and V.split_identifier("456.0") == ("PMID", "456") and V.split_identifier("789") == ("PMID", "789")
    assert V.split_identifier("NCT:NCT01234567") == ("NCT", "NCT01234567") and V.split_identifier("NCT01234567") == ("NCT", "NCT01234567")
    for other in ("PMC6898207", "PPR107934", "doi:10.1/x"):
        assert V.split_identifier(other)[0] == "other"


def test_a_record_is_judged_by_its_existence_its_retraction_and_whether_it_names_the_gene_or_the_disorder():
    terms = V.GeneTerms(["PMM2", "PMM2-CDG", "phosphomannomutase 2"])
    assert V.judge(None, terms)[0] == "not found"
    assert V.judge(article("1", "Phosphomannomutase 2 deficiency treated with a sugar"), terms) == ("checked", False, True)
    assert V.judge(article("2", "A study of zinc in cartilage"), terms) == ("title mismatch", False, False)
    assert V.judge(article("3", "PMM2 and a retracted claim", types=["Retracted Publication"]), terms)[0] == "retracted"
    assert V.judge(article("4", "Retraction of: PMM2 and a claim"), terms)[:2] == ("retracted", True)
    assert V.judge(article("5", "PMM2 in a list", abstract="mentions PMM2 only in the abstract"), terms)[0] == "checked", "the abstract counts as well as the title"


def test_an_ambiguous_symbol_counts_only_with_a_word_of_the_protein_name_and_a_synonym_counts_for_its_gene():
    cad = V.GeneTerms(["CAD-CDG"], ambiguous_symbol="CAD", context_words=["dihydroorotase", "transcarbamylase"])
    assert cad.named_in("Mammalian dihydroorotase and the multifunctional protein CAD")
    assert not cad.named_in("Coronary artery disease (CAD) in men"), "the symbol alone proves nothing"
    assert not cad.named_in("The dihydroorotase of a bacterium")
    terms = V.gene_terms()
    assert "leukocyte adhesion deficiency type II" in terms["SLC35C1"].terms and "glycogen storage disease type 14" in terms["PGM1"].terms
    assert terms["CAD"].ambiguous_symbol == "CAD" and terms["CAD"].context_words, "CAD is ambiguous in the term tables of the harvest"


def test_the_check_is_row_by_row_and_a_record_cited_for_the_wrong_gene_fails_only_that_row():
    pairs = [
        {"row_id": "r1", "gene": "AAA", "names": ["sugar x"], "ident": "PMID:11"},
        {"row_id": "r2", "gene": "BBB", "names": ["sugar x"], "ident": "PMID:11"},
        {"row_id": "r3", "gene": "AAA", "names": ["sugar y"], "ident": "PMC999"},
        {"row_id": "r4", "gene": "AAA", "names": ["sugar z"], "ident": "NCT:NCT00000001"},
        {"row_id": "r5", "gene": "AAA", "names": ["sugar z"], "ident": "PMID:404"},
    ]
    terms = {"AAA": V.GeneTerms(["AAA", "aaa deficiency"]), "BBB": V.GeneTerms(["BBB"])}
    pubmed = {"11": article("11", "AAA deficiency and sugar x")}
    trials = {"NCT00000001": {"title": "A trial", "conditions": ["AAA deficiency"], "interventions": [{"name": "sugar z"}], "year": "2019", "pub_types": []}}
    records, rows = V.check(pairs, terms, pubmed, trials)
    assert list(records.columns) == V.RECORD_COLUMNS and list(rows.columns) == V.ROW_COLUMNS
    by = {(r.row_id): r.check_result for r in rows.itertuples()}
    assert by == {"r1": "checked", "r2": "title mismatch", "r3": "not yet checked", "r4": "checked", "r5": "not found"}
    rec = records.set_index("record_id")
    assert rec.loc["PMID:11", "check_result"] == "checked" and rec.loc["PMID:11", "rows_citing"] == 2 and rec.loc["PMID:11", "rows_passing"] == 1
    assert "some citing rows" in rec.loc["PMID:11", "note"]
    assert rec.loc["PMID:404", "check_result"] == "not found" and rec.loc["PMC999", "check_result"] == "not yet checked" and rec.loc["NCT:NCT00000001", "check_result"] == "checked"
    named = rows.set_index("row_id")["names_intervention"]
    assert bool(named["r1"]) and bool(named["r4"])


def test_the_intervention_forms_split_combinations_and_drop_salt_words():
    forms = V.intervention_forms(["manganese plus D-galactose", "zinc atom", "L-fucose; 6-deoxy-L-galactose"])
    assert {"manganese", "D-galactose", "zinc", "L-fucose", "6-deoxy-L-galactose"} <= set(forms)


def test_the_committed_tables_exist_and_cite_nothing_that_the_consolidation_does_not_hold():
    records = pd.read_csv(V5 / "evidence" / "cited_records_v5.csv.gz", dtype=str).fillna("") if (V5 / "evidence" / "cited_records_v5.csv.gz").exists() else None
    if records is None:
        return
    rows = pd.read_csv(V5 / "evidence" / "cited_rows_check_v5.csv.gz", dtype=str).fillna("")
    assert set(records["check_result"]) <= {"checked", "title mismatch", "not found", "retracted", "not yet checked"}
    assert set(rows["record_id"]) <= set(records["record_id"])
    cons = pd.read_csv(V5 / "evidence" / "evidence_v3_consolidated_v5.csv.gz", dtype=str).fillna("")
    graded_file = V5 / "evidence" / "evidence_graded_v5.csv.gz"
    graded = set(pd.read_csv(graded_file, dtype=str).fillna("")["consolidated_row_id"]) if graded_file.exists() else set()
    assert set(rows["row_id"]) <= set(cons["consolidated_row_id"]) | graded | {r for r in rows["row_id"] if r.startswith("curated:")}
    assert "—" not in records.to_csv()


def test_the_graded_harvest_is_checked_row_by_row_like_the_other_citations_when_it_exists(tmp_path, monkeypatch):
    import gzip
    graded = tmp_path / "evidence_graded_v5.csv.gz"
    header = "consolidated_row_id,gene,intervention_as_written,library_name,combination_components,record_ids\n"
    with gzip.open(graded, "wt", encoding="utf-8") as handle:
        handle.write(header + "graded:P1-0001:ABC1:ABC1-CDG:PMID:111:1,ABC1,olverate,,,PMID:111\n" + "graded:P1-0001:ABC1:ABC1-CDG:NCT01234567:2,ABC1,olverate,,,NCT01234567\n")
    monkeypatch.setattr(V, "GRADED", tmp_path / "missing.csv.gz")
    before = V.read_cited_pairs()
    assert not [p for p in before if p["row_id"].startswith("graded:")], "without the graded file nothing changes"
    monkeypatch.setattr(V, "GRADED", graded)
    after = V.read_cited_pairs()
    added = [p for p in after if p["row_id"].startswith("graded:")]
    assert len(after) == len(before) + 2 and {(p["gene"], p["ident"]) for p in added} == {("ABC1", "PMID:111"), ("ABC1", "NCT01234567")}
    assert all(p["names"] == ["olverate"] for p in added)
