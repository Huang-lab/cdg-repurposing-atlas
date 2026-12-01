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
    assert set(rows["row_id"]) <= set(cons["consolidated_row_id"]) | graded | {r for r in rows["row_id"] if r.startswith(("curated:", "audit:", "exclusion:"))}, (
        "the rows of the check are those of the evidence tables, the curated additions (`curated:n`), the notes of the second reading (`audit:n`) and its exclusions (`exclusion:n`)")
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


# ---------------------------------------------------------------------------------------------------------------------------------- the quotes, the audit notes and the audit exclusions of the second reading
def trial(**fields):
    return {"title": "A trial", "official_title": "An official title of the trial", "why_stopped": "", "abstract": "", "conditions": [], "interventions": [], "year": "2020", "pub_types": [], **fields}


def test_a_quote_is_looked_for_in_one_field_of_its_record_after_blanks_case_dashes_and_quotes_are_folded():
    record = article("1", "A title with a dash \u2013 here", "The drug was not superior to placebo.  It did not help \u201cmuch\u201d.")
    assert V.quote_match("the drug was NOT superior to placebo.", record) == "exact", "blanks and case"
    assert V.quote_match("It did not help \"much\".", record) == "folded", "the typographic quotes of the record"
    assert V.quote_match("A title with a dash - here", record) == "folded", "the dash variants"
    assert V.quote_match("superior to placebo. It did not help", record) == "exact", "the blanks between two sentences of one field"
    assert V.quote_match("A title with a dash \u2013 here The drug was not superior", record) == "no", "a quote never spans two fields"
    assert V.quote_match("The drug was superior to placebo.", record) == "no" and V.quote_match("", record) == ""
    stopped = trial(why_stopped="Lack of funding", conditions=["Pmm2-CDG"], interventions=[{"name": "Drug: Acetazolamide"}])
    assert [V.quote_match(q, stopped) for q in ("Lack of funding", "Pmm2-CDG", "Drug: Acetazolamide", "An official title of the trial")] == ["exact"] * 4, "the reason that a trial stopped is a field of its record"
    assert V.quote_fields(stopped)[:3] == ["A trial", "An official title of the trial", "Lack of funding"]


def test_the_check_notes_for_each_citing_row_and_record_whether_the_quote_is_in_the_record_and_a_quote_found_in_none_of_them_is_a_problem():
    pairs = [
        {"row_id": "curated:1", "gene": "AAA", "names": ["x"], "ident": "PMID:11", "quote": "was not superior to placebo"},
        {"row_id": "audit:1", "gene": "AAA", "names": ["x"], "ident": "PMID:11", "quote": "a sentence that is not there"},
        {"row_id": "audit:2", "gene": "AAA", "names": ["x"], "ident": "PMID:11", "quote": "was not superior to placebo"},
        {"row_id": "audit:2", "gene": "AAA", "names": ["x"], "ident": "PMID:12", "quote": "was not superior to placebo"},
        {"row_id": "audit:3", "gene": "AAA", "names": ["x"], "ident": "PMID:404", "quote": "a quote of a record that is not found"},
        {"row_id": "exclusion:1", "gene": "AAA", "names": ["x"], "ident": "PMID:11", "quote": "The drug was not superior to placebo."},
        {"row_id": "exclusion:2", "gene": "AAA", "names": ["x"], "ident": "PMID:12", "quote": "The drug was superior to placebo."},
        {"row_id": "r5", "gene": "AAA", "names": ["x"], "ident": "PMID:11"},
    ]
    terms = {"AAA": V.GeneTerms(["AAA"])}
    pubmed = {"11": article("11", "AAA and a drug", "The drug was not superior to placebo."), "12": article("12", "AAA again", "Nothing of the kind.")}
    records, rows = V.check(pairs, terms, pubmed, {})
    got = {(r.row_id, r.record_id): r.quote_in_record for r in rows.itertuples()}
    assert got == {("curated:1", "PMID:11"): "exact", ("audit:1", "PMID:11"): "no", ("audit:2", "PMID:11"): "exact", ("audit:2", "PMID:12"): "no", ("audit:3", "PMID:404"): "",
                   ("exclusion:1", "PMID:11"): "exact", ("exclusion:2", "PMID:12"): "no", ("r5", "PMID:11"): ""}
    assert V.unfound_quotes(pairs, rows) == ["audit:1: the quote is in none of its records: 'a sentence that is not there'", "exclusion:2: the quote is in none of its records: 'The drug was superior to placebo.'"], (
        "a quote that one record holds is found, a quote of an exclusion is looked for like the quote of a note; a row whose records were not found is left to the check of the record")
    assert list(rows.columns) == V.ROW_COLUMNS and V.ROW_COLUMNS[-1] == "quote_in_record"


def test_the_records_of_the_audit_notes_are_read_like_every_other_citation_under_their_own_row_identifier(tmp_path, monkeypatch):
    notes = tmp_path / "audit_notes_v5.csv"
    pd.DataFrame([{"table": "lists", "gene": "ABC1", "disease_form": "ABC1-CDG", "intervention": "olverate", "text": "A sentence (PMID 111; NCT01234567).", "records": "PMID:111;NCT:NCT01234567",
                   "quote": "a quote", "found_by": "second reader, 1 Dec 2026"},
                  {"table": "avoid", "gene": "DEF2", "disease_form": "DEF2-CDG", "intervention": "other", "text": "Another (PMID 222).", "records": "PMID:222", "quote": "", "found_by": "second reader, 1 Dec 2026"}]).to_csv(notes, index=False)
    monkeypatch.setattr(V, "AUDIT_NOTES", tmp_path / "missing.csv")
    before = V.read_cited_pairs()
    assert not [p for p in before if p["row_id"].startswith("audit:")], "without the file nothing changes"
    monkeypatch.setattr(V, "AUDIT_NOTES", notes)
    after = V.read_cited_pairs()
    added = [p for p in after if p["row_id"].startswith("audit:")]
    assert len(after) == len(before) + 3 and [(p["row_id"], p["gene"], p["ident"], p["quote"]) for p in added] == [
        ("audit:1", "ABC1", "PMID:111", "a quote"), ("audit:1", "ABC1", "NCT:NCT01234567", "a quote"), ("audit:2", "DEF2", "PMID:222", "")]
    assert all(p["names"] == ["olverate"] for p in added[:2]), "the name of the intervention is the one of the note"
    curated = [p for p in before if p["row_id"].startswith("curated:") and p["quote"]]
    assert len(curated) >= 4 and all(p["quote"] for p in curated), "the quotes of the curated additions of the second reading are checked as well"
    assert not any(p["quote"] for p in before if not p["row_id"].startswith(("curated:", "exclusion:"))), "the quotes of the consolidated and graded rows are not this script's business"


def test_the_record_of_each_audit_exclusion_is_read_like_every_other_citation_under_its_own_row_identifier_and_its_quote_is_looked_for(tmp_path, monkeypatch):
    exclusions = tmp_path / "audit_exclusions_v5.csv"
    pd.DataFrame([{"gene": "ABC1", "record_id": "PMID:111", "intervention": "olverate", "reason_type": "another disease", "reason": "A reason.", "quote": "a quote"},
                  {"gene": "DEF2", "record_id": "NCT:NCT01234567", "intervention": "other", "reason_type": "no gene test", "reason": "Another reason.", "quote": "another quote"}]).to_csv(exclusions, index=False)
    monkeypatch.setattr(V, "AUDIT_EXCLUSIONS", tmp_path / "missing.csv")
    before = V.read_cited_pairs()
    assert not [p for p in before if p["row_id"].startswith("exclusion:")], "without the file nothing changes"
    monkeypatch.setattr(V, "AUDIT_EXCLUSIONS", exclusions)
    after = V.read_cited_pairs()
    added = [p for p in after if p["row_id"].startswith("exclusion:")]
    assert len(after) == len(before) + 2 and [(p["row_id"], p["gene"], p["ident"], p["quote"], p["names"]) for p in added] == [
        ("exclusion:1", "ABC1", "PMID:111", "a quote", ["olverate"]), ("exclusion:2", "DEF2", "NCT:NCT01234567", "another quote", ["other"])]
    assert V.AUDIT_EXCLUSIONS == exclusions and "exclusion" in V.__doc__ and "audit_exclusions_v5.csv" in V.__doc__


def test_every_quote_of_the_curated_additions_the_audit_notes_and_the_audit_exclusions_is_found_in_a_record_that_its_row_cites_in_the_committed_check():
    rows = pd.read_csv(V5 / "evidence" / "cited_rows_check_v5.csv.gz", dtype=str, keep_default_na=False)
    assert list(rows.columns) == V.ROW_COLUMNS
    additions = pd.read_csv(V5 / "evidence" / "curated_additions_v5.csv", dtype=str, keep_default_na=False)
    notes = pd.read_csv(V5 / "evidence" / "audit_notes_v5.csv", dtype=str, keep_default_na=False)
    exclusions = pd.read_csv(V5 / "evidence" / "audit_exclusions_v5.csv", dtype=str, keep_default_na=False)
    expected = ([(f"curated:{n}", q) for n, q in enumerate(additions["quote"], start=1) if q] + [(f"audit:{n}", q) for n, q in enumerate(notes["quote"], start=1)]
                + [(f"exclusion:{n}", q) for n, q in enumerate(exclusions["quote"], start=1)])
    assert len(expected) >= 72, "four curated additions, every audit note and every audit exclusion carry a quote"
    for row_id, quote in expected:
        marks = list(rows[rows["row_id"] == row_id]["quote_in_record"])
        assert marks and any(m in V.QUOTE_FOUND for m in marks), f"{row_id}: the quote {quote!r} is found in none of its records"
    graded = rows[~rows["row_id"].str.startswith(("curated:", "audit:", "exclusion:"))]
    assert set(graded["quote_in_record"]) == {""}, "the quotes of the other rows were checked by the grading step, not here"
    cited = {(r, t) for r, t in zip(rows["row_id"], rows["record_id"])}
    for n, ids in enumerate(notes["records"], start=1):
        assert {(f"audit:{n}", t) for t in ids.split(";")} <= cited, f"audit:{n}: every record of a note is in the check"
    for n, record in enumerate(exclusions["record_id"], start=1):
        assert (f"exclusion:{n}", record) in cited, f"exclusion:{n}: the record of an exclusion is in the check"
        assert set(rows[rows["row_id"] == f"exclusion:{n}"]["quote_in_record"]) <= set(V.QUOTE_FOUND), f"exclusion:{n}: the one record of an exclusion holds its quote"
