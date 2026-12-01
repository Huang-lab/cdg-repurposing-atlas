"""The five documents of version 5 and the notes next to them: their style, their links, and every figure that they quote against the file that it comes from.

A figure of a document is never typed from memory: each sentence below is built from a committed file (the facts of the table builder, the record of the grading run, the graded table, the
tables of version 4, the tables of the side analyses) and must stand word for word in the document.
When a table is rebuilt, a stale figure of a document fails here.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
for _folder in (V5 / "evidence" / "grading",):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))

import summarize_grading_v5 as G  # noqa: E402

DOCUMENTS = ("README.md", "METHODS.md", "TABLES.md", "CHANGES_FROM_V4.md", "KNOWN_DEFECTS.md")
NOTES = ("evidence/grading/MERGE_NOTES_V5.md", "benchmark/POST_FREEZE_LOG_V5.md", "benchmark/results/SIDE_ANALYSES_V5.md", "benchmark/results/CDG_LITERATURE_TEST_V5.md")
LONG_DASH = chr(0x2014)
BOUNDARY = re.compile(r"(?<![A-Za-z]\.[a-z])(?<!e\.g)(?<!i\.e)(?<!vs)[.!?][\"')\]]*\s+(?=[A-Z`(\"])")


def text_of(name: str) -> str:
    return (V5 / name).read_text(encoding="utf-8")


def flat(text: str) -> str:
    return " ".join(text.split())


def prose_lines(text: str):
    in_code = False
    for number, line in enumerate(text.split("\n"), 1):
        if line.strip().startswith("```"):
            in_code = not in_code
            continue
        if in_code or not line.strip() or line.startswith(("#", "|")):
            continue
        yield number, re.sub(r"^(?:\d+\.|[-*])\s+", "", re.sub(r"`[^`]*`", "X", line.strip()))      # the marker of a list item is not the end of a sentence


@pytest.mark.parametrize("name", DOCUMENTS + NOTES)
def test_a_document_has_no_em_dash_and_one_full_sentence_on_each_line(name):
    text = text_of(name)
    assert LONG_DASH not in text, f"{name} holds an em dash"
    two = [f"{name}:{n}: {line[:90]}" for n, line in prose_lines(text) if BOUNDARY.search(line)]
    assert not two, "two sentences on one line:\n" + "\n".join(two[:10])


@pytest.mark.parametrize("name", DOCUMENTS)
def test_a_document_carries_the_notice_and_every_relative_link_of_it_resolves(name):
    text = text_of(name)
    assert "non-commercial research use only" in text
    assert "never a recommendation" in text or "never a recommendation or medical advice" in text
    for target in re.findall(r"\]\(([^)#]+)(?:#[^)]*)?\)", text):
        if "://" in target:
            continue
        assert (V5 / target).exists(), f"{name} links to {target}, which does not exist"


# ---------------------------------------------------------------------------------------------------------------------------------- the files that the figures come from
@pytest.fixture(scope="module")
def facts():
    return json.loads((V5 / "atlas_v5" / "atlas_facts_v5.json").read_text(encoding="utf-8"))["counts"]


def value(facts, key):
    item = facts[key]
    return item["value"] if isinstance(item, dict) and "value" in item else item


@pytest.fixture(scope="module")
def summary():
    return json.loads((V5 / "evidence" / "grading" / "grading_run_summary_v5.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def graded():
    return pd.read_csv(V5 / "evidence" / "evidence_graded_v5.csv.gz", dtype=str, keep_default_na=False)


@pytest.fixture(scope="module")
def lists():
    return pd.read_csv(V5 / "atlas_v5" / "cdg_198_treatment_hypotheses_v5.csv", dtype=str, keep_default_na=False)


def says(name: str, sentence: str) -> None:
    assert flat(sentence) in flat(text_of(name)), f"{name} does not say: {sentence}"


def test_the_record_of_the_grading_run_agrees_with_the_graded_table_and_with_the_validator_summaries(summary, graded):
    assert summary["merged_table"] == G.merged_counts(graded), "the record of the run is stale: run summarize_grading_v5.py"
    work = G.Path(G.paths_v5.work_dir()) / "grading" / "validated"
    if (work / "summary_pass1.json").exists():
        assert G.summary()["passes"] == summary["passes"] and G.summary()["calibration_gate"] == summary["calibration_gate"]


def test_the_grading_figures_of_the_methods_are_those_of_the_record_of_the_run(summary):
    p1, p2, p3, gate, merged = summary["passes"]["1"], summary["passes"]["2"], summary["passes"]["3"], summary["calibration_gate"], summary["merged_table"]
    says("METHODS.md", f"The first pass read {p1['records_in_packets']:,} records in {p1['batches']} batches and wrote {p1['rows_ok']} rows that passed the hard checks; "
                       f"one more row was demoted to a mention and none was dropped.")
    assert (p1["rows_demoted"], p1["rows_dropped"]) == (1, 0)
    says("METHODS.md", f"{p1['records_with_rows']} of the records have a row, and the other {p1['records_without_an_intervention']:,} say nothing about an intervention.")
    says("METHODS.md", f"The second pass read the {p2['records_in_packets']} records that had a row at level E3 or higher or a negative row, "
                       f"and the third pass read the {p3['records_in_packets']} records on which the first two passes disagreed.")
    assert gate["gate_passed"] and gate["n_positive_pairs"] == 8 and sum(n for lv, n in gate["positive_pairs_by_level"].items() if lv in ("E4", "E5")) == 8
    assert gate["nonsense_at_E1_or_lower"] == gate["n_nonsense_pairs"] == 8
    says("METHODS.md", "The calibration gate passed: all 8 positive pairs reached E4 or higher and all 8 nonsense pairs stayed at E1 or lower.")
    says("METHODS.md", f"The merged table has {merged['rows']} rows for {merged['genes']} genes and {merged['records']} records, "
                       f"{merged['rows_at_e3_or_higher']} of them at level E3 or higher and {merged['rows_with_a_typed_negative']} with a typed negative.")


def test_the_counts_of_the_lists_are_those_of_the_facts_of_the_builder_wherever_a_document_quotes_them(facts, lists):
    rows, genes = value(facts, "rows_by_group"), value(facts, "genes_by_group")
    assert {g: int((lists["group"] == g).sum()) for g in "1234"} == rows, "the facts are not those of the committed table"
    avoid = value(facts, "avoid_rows")
    avoid_genes = value(facts, "genes_with_avoid_rows")
    none = value(facts, "genes_without_any_row")
    n_genes, n_forms = value(facts, "genes"), value(facts, "forms")
    conflicts = value(facts, "avoid_rows_by_reason")["conflicting evidence"]
    says("README.md", f"There is one list per gene and disease form ({n_forms} forms of {n_genes} genes), in an order that puts evidence first.")
    says("README.md", f"Group 1 holds what was used in patients with the condition, aimed at its cause, with benefit reported: {rows['1']} rows for {genes['1']} genes.")
    says("README.md", f"Group 2 holds what worked in a laboratory model of the condition: {rows['2']} rows for {genes['2']} genes.")
    says("README.md", f"Group 3 holds predictions by a rule that has a past record above a bar, and the supply of a sugar to a nucleotide-sugar transporter: {rows['3']} rows for {genes['3']} genes.")
    says("README.md", f"The symptom block holds treatments aimed at a symptom, reported in genotyped patients: {rows['4']} rows for {genes['4']} genes.")
    says("README.md", f"what must be restricted: {avoid} pairs for {avoid_genes} genes.")
    says("README.md", f"For {none} of the {n_genes} genes the lists have no row at all, and the pages say so.")
    says("METHODS.md", f"Group 1 has {rows['1']} rows for {genes['1']} genes, group 2 has {rows['2']} rows for {genes['2']} genes, group 3 has {rows['3']} rows for {genes['3']} genes "
                       f"and the symptom block has {rows['4']} rows for {genes['4']} genes.")
    says("METHODS.md", f"The tried-or-avoid table has {avoid} pairs for {avoid_genes} genes, {conflicts} of them conflicts.")
    says("METHODS.md", f"For {none} of the {n_genes} genes there is no row in any group.")
    basis = lists[lists["group"] == "1"]["evidence_basis"].value_counts().to_dict()
    graded_only, both, curated_only = basis.get("graded literature", 0), basis.get("both", 0), basis.get("curated record of version 3", 0)
    says("METHODS.md", f"Of the {rows['1']} rows of group 1, {graded_only} rest on the graded literature alone, {both} on the graded literature and a curated record of version 3, "
                       f"and {curated_only} on a curated record alone.")
    says("CHANGES_FROM_V4.md", f"In group 1, {graded_only} of the {rows['1']} rows rest on the graded literature alone")
    says("CHANGES_FROM_V4.md", f"The tried-or-avoid table holds {avoid} pairs on {avoid_genes} genes")
    says("CHANGES_FROM_V4.md", f"version 5 shows a predicted row for {genes['3']} genes")
    says("CHANGES_FROM_V4.md", f"There is no row in any group for {none} genes")
    grade = lists[lists["group"] == "1"]["safety_grade"].value_counts().to_dict()
    ungraded = int(lists[lists["group"] == "1"]["safety_sentences"].str.contains("no grade could be built").sum())
    says("METHODS.md", f"Of the {rows['1']} rows of group 1, {grade['S3']} have the safety grade S3 (caution) and {grade['S2']} has S2, because a missing label or intake reference counts as caution, "
                       f"and {ungraded} of them have no grade at all because their item is in no library.")
    says("KNOWN_DEFECTS.md", f"Of the {rows['1']} rows of group 1, {grade['S3']} are grade S3 (caution) and {grade['S2']} is S2, because a missing label or intake reference counts as caution, "
                             f"and {ungraded} of them have no grade at all because their item is in no library.")
    says("KNOWN_DEFECTS.md", f"A conflict is its own state, and {conflicts} pairs are in it (re-derived).")
    says("KNOWN_DEFECTS.md", f"The {rows['2']} rows of group 2 are the treatments that worked in a laboratory model of the condition")


def test_the_figures_of_the_known_defects_about_names_forms_and_records_are_those_of_the_files(graded, lists):
    basis = graded["library_basis"].value_counts().to_dict()
    unmapped, concept = basis.get("no_exact_name", 0), basis.get("concept", 0)
    aliases = pd.read_csv(V5 / "evidence" / "graded_name_aliases_v5.csv", dtype=str, keep_default_na=False)
    concepts = pd.read_csv(V5 / "evidence" / "graded_concepts_v5.csv", dtype=str, keep_default_na=False)
    forms = pd.read_csv(V5 / "evidence" / "graded_form_assignments_v5.csv", dtype=str, keep_default_na=False)
    genes_with_rows = graded["gene"].nunique()
    says("KNOWN_DEFECTS.md", f"Of the {len(graded)} graded rows, {unmapped} name an item that no library holds by its exact name")
    says("KNOWN_DEFECTS.md", f"and {concept} name one of the {concepts['concept'].nunique()} concepts of the curated table.")
    says("KNOWN_DEFECTS.md", f"The table of aliases has {len(aliases)} lines (a synonym of a compound that a library holds), and the table of concepts has {len(concepts)} names in {concepts['concept'].nunique()} concepts")
    says("KNOWN_DEFECTS.md", f"Of the 198 genes, {genes_with_rows} have at least one graded row and {198 - genes_with_rows} have none")
    says("KNOWN_DEFECTS.md", f"The builder assigned {len(forms)} records to a form by words that the records say")
    no_records = lists[(lists["group"].isin(["1", "2"])) & lists["caveats"].str.contains("No PubMed or trial number is stored")]
    says("KNOWN_DEFECTS.md", "Seven rows of groups 1 and 2 rest on a curated entry that stores no record number, and two rows cite a flagged record (re-derived).")
    assert len(no_records) == 7 and (no_records["group"] == "1").sum() == 3 and (no_records["group"] == "2").sum() == 4
    empty = no_records[no_records["evidence_records"] == ""]
    assert len(empty) == 6 and list(no_records[no_records["evidence_records"] != ""]["intervention"]) == ["sodium phenylbutyrate"], "six rows have no record at all, and the seventh (PIGM) lists two records that the second reading added"
    says("KNOWN_DEFECTS.md", "Six of them have no record at all, and the seventh (`PIGM` with sodium phenylbutyrate) lists two records that the second reading added.")
    says("KNOWN_DEFECTS.md", "The seven rows (3 in group 1 and 4 in group 2) rest on curated entries of version 3 that cite no PubMed or trial number, and each says so.")
    flagged = lists[lists["caveats"].str.contains("Records flagged")]
    assert len(flagged) == 2 and set(flagged["intervention"]) == {"D-galactose", "L-fucose"}
    kept = lists[lists["negative_note"].str.contains("weaker kind than the evidence")]
    assert list(kept["gene"]) == ["MPI"] and list(kept["intervention"]) == ["mannose"], "the dominance rule keeps exactly one pair in its group"
    says("KNOWN_DEFECTS.md", "It changed exactly one row of the lists: mannose for `MPI-CDG` stays in group 1 with the note \"harm or no benefit also reported\".")


def test_the_figures_of_the_changes_from_version_4_are_those_of_the_tables_of_version_4_and_of_the_side_analyses():
    drug = pd.read_csv(REPO / "repurposing_v4" / "atlas_v4" / "cdg_198_approved_drug_hypotheses_v4.csv", dtype=str, keep_default_na=False)
    nutrient = pd.read_csv(REPO / "repurposing_v4" / "atlas_v4" / "cdg_198_clean_nutrient_hypotheses_v4.csv", dtype=str, keep_default_na=False)
    from_paralog = int((drug["primary_engine"] == "paralog_tx_v4").sum())
    says("CHANGES_FROM_V4.md", f"Of the {len(drug):,} drug rows, {from_paralog:,} came from the transcript and paralog engine, which showed no skill on any block, and {len(drug) - from_paralog} came from the other engines (re-derived).")
    standard = int(nutrient["caveats"].eq("Research hypothesis for bench testing only; never clinical advice.").sum())
    first_manganese = nutrient[(nutrient["rank_within_gene"] == "1") & nutrient["nutrient_name"].str.contains("manganese", case=False)]["gene"].nunique()
    says("CHANGES_FROM_V4.md", f"Of the {len(nutrient)} nutrient rows, {standard} carried only the standard sentence")
    says("CHANGES_FROM_V4.md", f"and manganese was first for {first_manganese} genes (re-derived).")
    says("CHANGES_FROM_V4.md", f"Version 4 showed rows for {len(set(drug['gene']) | set(nutrient['gene']))} of the 198 genes")
    where = {"T01": ("MPI", "mannose", nutrient, "nutrient_name"), "T02": ("PGM1", "galactose", nutrient, "nutrient_name"), "T03": ("SLC35A2", "galactose", nutrient, "nutrient_name"),
             "T04": ("SLC35C1", "6-deoxy-L-galactose", nutrient, "nutrient_name"), "T05": ("GFUS", "6-deoxy-L-galactose", nutrient, "nutrient_name"), "T06": ("SLC39A8", "manganese", nutrient, "nutrient_name"),
             "T07": ("TMEM165", "manganese", nutrient, "nutrient_name"), "T08": ("CAD", "uridine", nutrient, "nutrient_name"), "T09": ("G6PC3", "gliflozin", drug, "drug_name"),
             "T10": ("SLC37A4", "gliflozin", drug, "drug_name"), "T11": ("PIGM", "butyrate", drug, "drug_name"), "T12": ("DHDDS", "miglustat", drug, "drug_name")}
    exact = {"mannose", "6-deoxy-L-galactose", "uridine"}
    ranks = []
    for gene, word, table, column in where.values():
        part = table[table["gene"] == gene]
        part = part[part[column].str.casefold() == word.casefold()] if word in exact else part[part[column].str.contains(word, case=False)]
        ranks.append(int(part["rank_within_gene"].astype(int).min()) if len(part) else None)
    first, top3, absent = sum(r == 1 for r in ranks), sum(r is not None and r <= 3 for r in ranks), sum(r is None for r in ranks)
    says("CHANGES_FROM_V4.md", f"In its tables {first} of the 12 were first for their gene, {top3} were in the first three, and {absent} were not in the tables at all (re-derived).")
    paired = pd.read_csv(V5 / "benchmark" / "results" / "side_analyses" / "paired_vs_v4_v5.csv", keep_default_na=False)
    pick = paired[(paired["version_5_model"] == "P1") & (paired["version_4_model"] == "V4_genespec")].set_index("track")
    d, n = pick.loc["drug"], pick.loc["nutrient"]
    says("CHANGES_FROM_V4.md", f"the difference of the average position of a true treatment is {float(d['mean_difference']):+.3f} on the drug track "
                               f"(interval from {float(d['interval_low']):+.3f} to {float(d['interval_high']):+.3f}) and {float(n['mean_difference']):+.3f} on the nutrient track")


def test_the_figures_of_the_literature_test_in_the_methods_are_those_of_its_tables_and_report(lists):
    folder = V5 / "benchmark" / "results" / "cdg_literature"
    family = pd.read_csv(folder / "family_test_v5.csv", dtype=str, keep_default_na=False).set_index("family")
    report = text_of("benchmark/results/CDG_LITERATURE_TEST_V5.md")
    f = {name: {k: float(v) if "." in v else int(v) for k, v in family.loc[name].items() if re.fullmatch(r"-?\d+(\.\d+)?", v)} for name in ("supply", "reduce", "direct", "indirect")}
    assert all(family.loc[name, "verdict"] == "not confirmed" for name in f), "no family is confirmed"
    parts = [f"{f[n]['leads_with_evidence']} of {f[n]['leads']} " for n in f]
    says("METHODS.md", "No family was confirmed.")
    says("METHODS.md", f"The supply family had evidence for {parts[0]}leads against {f['supply']['controls_with_evidence']} of {f['supply']['controls']:,} control pairs, "
                       f"the reduce family for {f['reduce']['leads_with_evidence']} of {f['reduce']['leads']} against {f['reduce']['controls_with_evidence']} of {f['reduce']['controls']:,}, "
                       f"the direct family for {f['direct']['leads_with_evidence']} of {f['direct']['leads']} against {f['direct']['controls_with_evidence']} of {f['direct']['controls']:,}, "
                       f"and the indirect family for {f['indirect']['leads_with_evidence']} of {f['indirect']['leads']} against {f['indirect']['controls_with_evidence']} of {f['indirect']['controls']:,}.")
    biggest = max(f[n]["risk_difference"] for n in f)
    assert biggest < 0.10
    says("METHODS.md", f"The largest difference in the shares is {biggest}, far below 0.10.")
    holds = re.search(r"holds (\d+) pairs of a gene and an item that qualify as evidence and are not curated, on (\d+) genes\.\s+Only (\d+) of those pairs carry a library identifier", flat(report))
    lead = re.search(r"(\d+) of the matchable pairs are a lead of some family", flat(report))
    assert holds and lead
    says("METHODS.md", f"the graded literature holds {holds.group(1)} pairs of a gene and an item that count as evidence and are not curated, only {holds.group(3)} of them carry a library identifier that a lead can match, "
                       f"and {lead.group(1)} of those {holds.group(3)} are a lead of a family.")
    says("KNOWN_DEFECTS.md", f"of the {holds.group(1)} pairs of a gene and an item that the graded literature counts as evidence and that are not curated, only {holds.group(3)} carry a library identifier, "
                             f"and {lead.group(1)} of those are a lead of a family.")
    more = re.search(r"(\d+) of the others name a drug or a nutrient that the exact-name mapping did not find", flat(report))
    says("KNOWN_DEFECTS.md", f"A further {more.group(1)} pairs name an approved drug or a nutrient that the exact-name mapping did not find in a library.")
    genes = re.search(r"(\d+) of (\d+) of them do, against (\d+) of (\d+) of the other harvested genes", flat(report))
    says("KNOWN_DEFECTS.md", f"{genes.group(1)} of {genes.group(2)} of them have evidence on some item, against {genes.group(3)} of {genes.group(4)} of the other harvested genes.")
    retro = re.search(r"Of the (\d+) items of the curated positive treatments, (\d+) are in a library of a track, (\d+) are leads, (\d+) are above the bar and (\d+) are shown", flat(report))
    donor = re.search(r"(\d+) of the (\d+) items that are shown are shown only through donor loading", flat(report))
    assert retro and donor and donor.group(2) == retro.group(5)
    says("METHODS.md", f"Of the {retro.group(1)} items of those treatments, {retro.group(2)} are in a library of a track, {retro.group(3)} are leads of some rule, {retro.group(4)} are above the bar and {retro.group(5)} would be shown by the display rule, "
                       f"and {donor.group(1)} of those {donor.group(2)} would be shown only through donor loading, a layer that was drawn from the curated successes.")
    says("METHODS.md", f"None of the {retro.group(5)} is a predicted row in the final lists, because each has a treatment in patients in group 1.")
    says("KNOWN_DEFECTS.md", "Two of the three known treatments that the display rule would show are shown only through donor loading, and none of the three is a predicted row in the final lists (re-derived).")
    for gene, item in (("SLC35A2", "D-galactose"), ("SLC35C1", "L-fucose"), ("GFUS", "L-fucose")):
        mine = lists[(lists["gene"] == gene) & (lists["intervention"] == item)]
        assert list(mine["group"]) == ["1"], (gene, item, "the pair that the display rule would show has a row in group 1 and no predicted row")
    assert donor.group(1) == "2" and retro.group(5) == "3"
    changed = re.findall(r"^- (T\d+) [A-Z0-9]+ [^\n]*left out: [^\n]*shown no to yes", report, flags=re.M)
    assert len(changed) == 2, "two curated items change their display status when the sugars are left out"
    stable = re.search(r"(\d+) of the (\d+) leads have a best rule above the bar in at least 95 percent of the resamples", flat(report))
    least = re.search(r"The least steady lead is ([A-Z]+) on ([A-Z0-9]+) \(drug track, rule \w+\), above the bar in ([\d.]+) percent of the resamples", flat(report))
    says("METHODS.md", f"{stable.group(1)} of the {stable.group(2)} shown leads that have a rule record keep their best rule above the bar in at least 95 percent of the resamples, "
                       f"and the least steady is {least.group(1).lower()} on `{least.group(2)}`, above the bar in {least.group(3)} percent.")


def test_the_figures_of_the_known_defects_about_approvals_and_quotes_are_those_of_the_tables(lists):
    avoid = pd.read_csv(V5 / "atlas_v5" / "cdg_198_tried_or_avoid_v5.csv", dtype=str, keep_default_na=False)
    looked_up = int(lists["caveats"].str.contains("did not look up the approval").sum())
    says("KNOWN_DEFECTS.md", f"{looked_up} rows say that this project did not look up their approval (re-derived).")
    empty = avoid[avoid["evidence_quote"] == ""]
    rule_only = int(empty["note"].str.contains("This is a rule of this project and not a published report.").sum())
    says("KNOWN_DEFECTS.md", f"{len(empty)} tried-or-avoid rows have no quote (re-derived).")
    words = ["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve"]
    says("KNOWN_DEFECTS.md", f"{words[rule_only].capitalize()} rest only on a rule of this project and cite no record, and {words[len(empty) - rule_only]} rest on curated entries that carry no quote.")


def test_the_figures_of_the_known_defects_about_the_third_reading_and_the_inheritance_are_those_of_the_facts(facts):
    inheritance = value(facts, "forms_by_inheritance")
    says("KNOWN_DEFECTS.md", f"Inheritance is not resolved for {inheritance['not resolved']} of the {value(facts, 'forms')} forms (re-derived).")
    set_aside = next(n for key, n in value(facts, "evidence_rows_set_aside").items() if "second reading" in key)
    notes = value(facts, "audit_notes_applied")
    says("KNOWN_DEFECTS.md", f"it set aside {set_aside} evidence rows and the tables now carry {sum(notes.values())} sentences of the two readings")
    says("METHODS.md", f"so that {sum(notes.values())} sentences in all are on rows of the tables, {notes['lists']} on rows of the lists and {notes['avoid']} on rows of the tried-or-avoid table")
    reasons = value(facts, "audit_exclusions_by_reason")
    says("METHODS.md", f"It also set aside {set_aside} evidence rows whose records do not bear them out, on {sum(reasons.values())} findings")
    says("METHODS.md", f"the record is about another disease ({reasons['another disease']}), it reports no gene test ({reasons['no gene test']}), it is not a model of this condition ({reasons['not a model of this condition']}), "
                       f"it does not show the effect that the row claims ({reasons['effect not shown']}) or the item names no drug ({reasons['item names no drug']})")
    says("benchmark/POST_FREEZE_LOG_V5.md", "The audit notes grew from 40 to 77 sentences, 60 on rows of the lists and 17 on rows of the tried-or-avoid table.")      # entry 14, as it stood
    says("benchmark/POST_FREEZE_LOG_V5.md", f"so that {sum(notes.values())} sentences remain, {notes['lists']} on rows of the lists and {notes['avoid']} on rows of the tried-or-avoid table")      # entry 15
    says("benchmark/POST_FREEZE_LOG_V5.md", f"The lists have {value(facts, 'rows_by_group')['3']} rows in group 3")
    says("benchmark/POST_FREEZE_LOG_V5.md", f"The audit exclusions now have {sum(reasons.values())} lines")


def test_the_figures_of_the_known_defects_about_the_audit_are_those_of_the_tables(lists):
    group1 = lists[lists["group"] == "1"]
    says("KNOWN_DEFECTS.md", f"{int((group1['negative_note'] != '').sum())} of its {len(group1)} rows carry a note of a weaker report of harm or no benefit")
    genes = {k: set(v["gene"]) for k, v in lists.groupby("group")}
    only_two = genes["2"] - genes["1"]
    says("KNOWN_DEFECTS.md", f"among them {len(only_two & genes['4'])} genes that also have a row in the symptom block")
