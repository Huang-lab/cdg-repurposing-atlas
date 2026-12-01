"""Tests of the blind grading pipeline (protocol sections 8.1 and 8.2): packets, brief, hard checks, assignments of the three passes and the calibration gate.

No network and no model: synthetic harvests, the examples of the brief and, where the stored harvest is in the work folder, the real tables.
Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_grading.py
"""
from __future__ import annotations

import ast
import csv
import gzip
import hashlib
import itertools
import json
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
GRADING = V5 / "evidence" / "grading"
HARVEST = V5 / "evidence" / "harvest"
for _folder in (V5 / "shared", GRADING, HARVEST, V5 / "atlas_v5", V5 / "evidence" / "litcheck" / "code"):
    sys.path.insert(0, str(_folder))

import build_packets_v5 as B  # noqa: E402
import calibration_gate_v5 as CAL  # noqa: E402
import common_v5  # noqa: E402
import make_assignments_v5 as MA  # noqa: E402
import mentions_v5  # noqa: E402
import ordering_v5  # noqa: E402
import paths_v5  # noqa: E402
import schema_v5 as S  # noqa: E402
import validate_grades_v5 as V  # noqa: E402

EM_DASH = chr(0x2014)
MACHINE_PATH_MARKERS = ("/" "Users" "/", "/" "home" "/", "C:" "\\" "Users")
BRIEF = GRADING / "GRADER_BRIEF_V5.md"
NOTES = GRADING / "GRADING_NOTES_V5.md"
GRADING_FILES = [GRADING / name for name in ("GRADER_BRIEF_V5.md", "GRADING_NOTES_V5.md", "build_packets_v5.py", "schema_v5.py", "validate_grades_v5.py", "make_assignments_v5.py",
                                             "calibration_gate_v5.py", "make_kits_v5.py", "merge_graded_v5.py", "MERGE_NOTES_V5.md", "packets_summary_v5.csv", "selection_summary_v5.csv",
                                             "summarize_grading_v5.py", "grading_run_summary_v5.json")] + [Path(__file__)]
# Treatment compounds and words that must not be in what a grader reads (the brief): the list of the harvest tests and the words of the other side of the experiment.
DENY_WORDS = ("mannose", "galactose", "uridine", "fucose", "manganese", "empagliflozin", "epalrestat", "acetazolamide", "zinc", "glucose", "riboflavin", "biotin", "vitamin", "citrate")
BLIND_WORDS = ("calibrat", "sealed", "truth", "ranker", "predict", "curated", "librar", "benchmark", "harvest", "version 3", "version 4", "freeze")
HARVEST_PRESENT = (paths_v5.work_dir() / "harvest" / "records_v5.jsonl.gz").exists()
needs_harvest = pytest.mark.skipif(not HARVEST_PRESENT, reason="the stored records of the harvest are not in the work folder")


@pytest.fixture()
def work(tmp_path, monkeypatch):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    (tmp_path / "work").mkdir()
    return tmp_path / "work"


# ---------------------------------------------------------------------------------------------
# the examples of the brief, read back as packets
# ---------------------------------------------------------------------------------------------
def brief_text() -> str:
    return BRIEF.read_text(encoding="utf-8")


def fenced_blocks(text: str) -> list[str]:
    return re.findall(r"```\n(.*?)```", text, flags=re.S)


def example_sections() -> list[tuple[str, str]]:
    text = brief_text()
    parts = re.split(r"^### (Example \d+)\n", text, flags=re.M)
    return [(parts[i], parts[i + 1]) for i in range(1, len(parts), 2)]


FIELD_LABELS = ("TITLE", "ABSTRACT", "OFFICIAL TITLE", "REGISTRY STATUS", "WHY STOPPED", "CONDITIONS", "INTERVENTIONS", "SUMMARY")


def parse_unit(text: str) -> dict:
    """Read the text of a unit as the brief shows it (the format of `schema_v5.render_unit`) back into a unit."""
    unit = {"gene": "", "form": "", "gene_names": [], "disease_names": [], "inheritance": "", "symbol_note": "", "records": []}
    declared = re.search(r"RECORDS IN THIS UNIT: (\d+)", text)
    unit["declared"] = int(declared.group(1)) if declared else -1
    record = None
    for line in text.splitlines():
        header = re.match(r"^\[RECORD (\S+) \| ([^|]*) \| ([^|]*?)(?: \| (.*))?\]$", line)
        if header:
            rid, year, journal, types = header.groups()
            record = {"id": rid, "source": "clinicaltrials" if rid.startswith("NCT") else "pubmed", "year": year.strip(), "journal": journal.strip(),
                      "types": [t.strip() for t in (types or "").split(";") if t.strip()], "fields": []}
            unit["records"].append(record)
            continue
        if record is not None:
            label, _, rest = line.partition(": ")
            if label in FIELD_LABELS:
                record["fields"].append([label, rest])
            continue
        for prefix, key in (("GENE: ", "gene"), ("DISEASE FORM: ", "form"), ("INHERITANCE OF THIS FORM: ", "inheritance")):
            if line.startswith(prefix):
                unit[key] = line[len(prefix):]
        if line.startswith("NAMES OF THE GENE: "):
            unit["gene_names"] = [n.strip() for n in line[len("NAMES OF THE GENE: "):].split(";")]
        if line.startswith("NAMES OF THE DISORDER: "):
            unit["disease_names"] = [n.strip() for n in line[len("NAMES OF THE DISORDER: "):].split(";")]
    return unit


def example_units_and_rows() -> list[tuple[dict, list[dict]]]:
    out = []
    for _, section in example_sections():
        blocks = fenced_blocks(section)
        rows = [json.loads(line) for line in blocks[1].splitlines() if line.strip()]
        out.append((parse_unit(blocks[0]), rows))
    return out


def unit_index_of(unit: dict) -> dict:
    return S.unit_index([unit])


def good_row() -> tuple[dict, dict]:
    """The first row of the first example, and its unit."""
    unit, rows = example_units_and_rows()[0]
    return unit, rows[0]


# ---------------------------------------------------------------------------------------------
# vocabulary and the level rule
# ---------------------------------------------------------------------------------------------
def test_the_design_words_are_those_of_the_lists():
    assert S.DESIGNS == ordering_v5.DESIGN_STRENGTH


def test_the_row_has_fifteen_fields_and_every_enumeration_is_clean():
    assert len(S.ROW_FIELDS) == 15 and len(set(S.ROW_FIELDS)) == 15
    for name, allowed in S.ENUMS.items():
        assert name in S.ROW_FIELDS and len(set(allowed)) == len(allowed) and all(v == v.strip() and (v == v.lower() or name == "e_level") for v in allowed), name
    assert S.E_LEVELS == ("E0", "E1", "E2", "E3", "E4", "E5") and S.CONTRA_VALUES == ("strong", "weak", "none")
    assert set(S.TYPED_NEGATIVES) <= set(S.NEGATIVE_TYPES) and set(S.NEGATIVE_DIRECTIONS) <= set(S.DIRECTIONS)
    assert len(S.NEGATIVE_TYPES) == 7 and len(S.KINDS) == 7 and len(S.SCOPES) == 3 and len(S.DIRECTIONS) == 5 and len(S.OUTCOME_KINDS) == 4 and len(S.DESIGNS) == 9
    assert S.DESIGNS.index("trial without results") == S.DESIGNS.index("case report or small series") + 1 == S.DESIGNS.index("patient cells or disease model") - 1


RUBRIC_EXAMPLES = [
    # the levels of `repurposing_v3/litcheck/RUBRIC.md` in the words of the design vocabulary
    ("guideline or consensus", "benefit", "none", "E5"),             # a guideline or consensus recommendation
    ("trial with results", "benefit", "clinical", "E5"),             # an interventional trial with reported results, reporting benefit
    ("trial with results", "mixed", "biochemical", "E5"),            # benefit means an improvement, even a partial one
    ("cohort of 5 or more", "benefit", "clinical", "E5"),            # a patient cohort of at least 5 followed with outcome reporting, reporting benefit
    ("trial with results", "no benefit", "clinical", "E4"),          # evidence in patients that is not benefit
    ("trial with results", "harm", "clinical", "E4"),
    ("cohort of 5 or more", "no benefit", "clinical", "E4"),
    ("cohort of 5 or more", "benefit", "none", "E4"),                # no outcome is reported
    ("trial with results", "not stated", "none", "E4"),              # a trial whose record states no direction is not benefit
    ("trial without results", "not stated", "none", "E4"),           # a registered interventional trial without reported results counts as E4, like a case report
    ("trial without results", "benefit", "clinical", "E4"),          # whatever the direction, because no outcome is reported
    ("trial without results", "harm", "biochemical", "E4"),
    ("case report or small series", "benefit", "clinical", "E4"),    # any outcome: benefit, no benefit or harm
    ("case report or small series", "no benefit", "clinical", "E4"),
    ("case report or small series", "harm", "clinical", "E4"),
    ("case report or small series", "not stated", "none", "E4"),     # descriptive reports without systematic outcomes
    ("patient cells or disease model", "benefit", "cellular", "E3"),
    ("patient cells or disease model", "no benefit", "biochemical", "E3"),
    ("mechanism only", "not stated", "biochemical", "E2"),
    ("review or hypothesis", "not stated", "none", "E1"),
    ("guideline or consensus", "not stated", "none", "E1"),          # a guideline that states no direction establishes nothing
    ("guideline or consensus", "harm", "none", "E4"),
    ("none", "not stated", "none", "E0"),
]


@pytest.mark.parametrize("design,direction,outcome,level", RUBRIC_EXAMPLES)
def test_e_level_from_follows_the_rubric(design, direction, outcome, level):
    assert S.e_level_from(design, direction, outcome) == level


def test_a_registered_trial_without_results_is_e4_whatever_the_direction_and_the_outcome():
    for direction, outcome in itertools.product(S.DIRECTIONS, S.OUTCOME_KINDS):
        assert S.e_level_from("trial without results", direction, outcome) == "E4", (direction, outcome)
    assert S.e_level_from("trial without results", "not stated", "none") == S.e_level_from("case report or small series", "not stated", "none")
    assert S.e_level_from("trial with results", "benefit", "clinical") == "E5", "a trial with reported results that shows benefit is still E5"


def test_e_level_from_rejects_a_word_that_is_not_allowed():
    for args in (("cohort", "benefit", "clinical"), ("trial with results", "good", "clinical"), ("trial with results", "benefit", "lab")):
        with pytest.raises(ValueError):
            S.e_level_from(*args)


def brief_level_table() -> list[tuple[str, str, str, str]]:
    section = brief_text().split("## 6 Design and evidence level")[1].split("## 7 ")[0]
    rows = []
    for line in section.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if line.startswith("|") and len(cells) == 4 and cells[0] not in ("design", "---"):
            rows.append(tuple(cells))
    return rows


def test_the_level_table_of_the_brief_is_the_function():
    """The table that the grader reads gives, for every combination of design, direction and outcome, the level that `e_level_from` gives."""
    table = brief_level_table()
    assert len(table) == 13

    def fits(spec: str, value: str) -> bool:
        return spec in ("any", "every other value") or value in [o.strip() for o in spec.split(" or ")]

    for design, direction, outcome in itertools.product(S.DESIGNS, S.DIRECTIONS, S.OUTCOME_KINDS):
        level = next(lv for d, di, o, lv in table if d == design and fits(di, direction) and fits(o, outcome))
        assert level == S.e_level_from(design, direction, outcome), (design, direction, outcome)
    assert {d for d, *_ in table} == set(S.DESIGNS)


def test_negative_rows():
    assert S.is_negative_row({"direction": "harm", "negative_evidence_type": "none"})
    assert S.is_negative_row({"direction": "mixed", "negative_evidence_type": "none"})
    assert S.is_negative_row({"direction": "benefit", "negative_evidence_type": "no effect on one organ"})
    assert not S.is_negative_row({"direction": "benefit", "negative_evidence_type": "none"})
    assert not S.is_negative_row({"direction": "not stated", "negative_evidence_type": "none"})


# ---------------------------------------------------------------------------------------------
# text checks
# ---------------------------------------------------------------------------------------------
def test_text_norm_is_the_one_of_the_harvest_except_for_greek_letters():
    for text in ("PMM2-CDG", "Glc3Man9GlcNAc2 in <i>Saccharomyces</i> &amp; yeast", "p < 0.05, n=3", "Caf\u00e9 au lait", "", None):
        assert S.text_norm(text) == common_v5.text_norm(text), text
    assert S.text_norm("PMM2-CDG") == S.text_norm("PMM2 CDG")
    assert S.text_norm("\u03b1-1,4-galactosyltransferase of Glucosidase I\u03b1") == " alpha 1 4 galactosyltransferase of glucosidase ialpha "
    assert common_v5.contains_term(S.text_norm("the PMM2-CDG case"), "pmm2") and S.contains_term(S.text_norm("the PMM2-CDG case"), "PMM2 CDG")
    assert not S.contains_term(S.text_norm("PMM25"), "PMM2")


def test_the_quote_is_found_after_whitespace_and_case_and_never_across_two_fields():
    record = {"id": "PMID:1", "fields": [["TITLE", "A title  about the PMM2-CDG case."], ["ABSTRACT", "We gave 5\u00a0mg of X \u2013 daily to patients. The \u201cresponse\u201d was good."]]}
    assert S.quote_match("a title about the pmm2-cdg CASE.", record) == "exact"
    assert S.quote_match("title about", record) == "exact"                     # a passage may start and end inside a word of the text
    assert S.quote_match("We gave 5 mg of X \u2013 daily", record) == "exact"  # a non-breaking space is a blank
    assert S.quote_match("We gave 5 mg of X - daily", record) == "folded"      # a dash is folded
    assert S.quote_match('The "response" was good.', record) == "folded"       # typographic quotes are folded
    assert S.quote_match("case. We gave", record) == ""                        # a quote does not span two fields
    assert S.quote_match("", record) == "" and S.quote_match("not in the record", record) == ""
    assert S.fold_text("Mn\u00b2\u207a") == "mn2+"


def test_listed_synonyms_name_the_intervention():
    assert {"galactose", "d galactose", "d gal"} <= set(S.candidate_names("D-galactose (D-Gal)"))
    assert S.quote_names_intervention("oral D-Gal was given to the patient", "D-galactose (D-Gal)")
    assert S.quote_names_intervention("fexofenadine was given", "fexofenadine hydrochloride")          # the form without its salt
    assert S.quote_names_intervention("L-fucose was given", "fucose")                                    # the name is a whole word of the quote
    assert S.quote_names_intervention("fucose was given", "L-fucose")                                    # the form without L-
    assert S.quote_names_intervention("Mn2+ was given", "manganese; Mn2+")                               # a name that the grader lists
    assert S.quote_names_intervention("manganese was given", "galactose plus manganese")                 # one part of a combination
    assert not S.quote_names_intervention("a sugar was given", "galactose plus manganese")
    assert not S.quote_names_intervention("galactosemia was found", "galactose")                         # whole words only
    assert S.candidate_names("therapy") == [] and S.candidate_names("  ") == [] and S.candidate_names("a") == []
    assert S.candidate_names("Mn") == ["mn"]


def test_a_combination_is_its_own_intervention():
    assert S.same_intervention("galactose", "D-galactose") and S.same_intervention("alpha-D-glucosamine hydrochloride", "alpha-D-glucosamine")
    assert not S.same_intervention("galactose", "galactose plus manganese")
    assert S.same_intervention("galactose plus manganese", "Manganese and D-galactose")
    assert not S.same_intervention("galactose", "manganese")


@pytest.mark.parametrize("name", ["fexofenadine hydrochloride", "L-fucose", "iron(2+) sulfate", "DL-tocopherol acetate", "sodium phenylbutyrate", "calcium folinate", "ab"])
def test_name_forms_agree_with_the_matcher_of_the_harvest(name):
    assert set(S._derived_forms(name)) == {" ".join(v) for v in mentions_v5.name_variants(name)}


def test_record_names_the_gene_or_its_disorder_by_whole_words():
    unit = {"gene_names": ["PMM2", "phosphomannomutase 2"], "disease_names": ["PMM2-CDG", "CDG-Ia"]}
    assert S.record_names_unit({"fields": [["TITLE", "Treatment of PMM2-CDG"]]}, unit)
    assert S.record_names_unit({"fields": [["ABSTRACT", "phosphomannomutase 2 deficiency"]]}, unit)
    assert S.record_names_unit({"fields": [["TITLE", "CDG-Ia"]]}, unit)
    assert not S.record_names_unit({"fields": [["TITLE", "PMM25 and CDG in general"]]}, unit)
    assert not S.record_names_unit({"fields": []}, unit)


def test_a_unit_is_never_twice_in_one_batch():
    unit, _ = good_row()
    assert list(S.unit_index([unit])) == [("qzx1", "qzx1-cdg")]
    with pytest.raises(ValueError, match="twice in one batch"):
        S.unit_index([unit, dict(unit, gene="QZX1", form="qzx1-CDG")])


def test_record_identifiers():
    assert S.canonical_record_id("PMID:0123") == "PMID:123" and S.canonical_record_id(" pmid 77 ") == "PMID:77" and S.canonical_record_id(4567) == "PMID:4567"
    assert S.canonical_record_id("nct01234567") == "NCT01234567" and S.canonical_record_id("NCT123") == ""
    assert S.canonical_record_id("") == "" and S.canonical_record_id(None) == "" and S.canonical_record_id("PPR12345") == ""


# ---------------------------------------------------------------------------------------------
# the brief
# ---------------------------------------------------------------------------------------------
def test_the_brief_follows_the_house_style_and_is_blind():
    text = brief_text()
    assert EM_DASH not in text and "\r" not in text
    in_code = False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code or not line.strip() or line.lstrip().startswith(("|", "#")):
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"
    lower = text.lower()
    for word in DENY_WORDS + BLIND_WORDS:
        assert word not in lower, word
    assert "non-commercial research use only" in lower


def test_the_brief_names_every_allowed_value_and_every_field():
    text = brief_text()
    for values in (S.KINDS, S.SCOPES, S.DESIGNS, S.DIRECTIONS, S.OUTCOME_KINDS, S.NEGATIVE_TYPES, S.CONTRA_VALUES):
        for value in values:
            assert f"`{value}`" in text, value
    for field in S.ROW_FIELDS:
        assert f"`{field}`" in text, field
    assert "no_intervention" in text and str(S.MAX_QUOTE_WORDS) in text and "SET A" in text and "SET B" in text
    table_fields = [m.group(1) for m in re.finditer(r"^\| `(\w+)` \|", text, flags=re.M)]
    assert tuple(table_fields) == S.ROW_FIELDS, "the table of the fields has the order of the schema"


def test_the_examples_of_the_brief_are_fabricated_and_pass_every_check():
    examples = example_units_and_rows()
    assert len(examples) == 2
    universe_genes = set(pd.read_csv(paths_v5.V3 / "shared" / "cdg_gene_universe_v2.csv", usecols=["gene"], dtype=str)["gene"])
    index = pd.read_csv(HARVEST / "harvest_index_v5.csv.gz", dtype=str, keep_default_na=False)
    library_names = set()
    for name in ("L_drug_approved_v4.csv", "L_nutr_clean_v4.csv"):
        frame = pd.read_csv(paths_v5.LIBRARY_V4 / name, usecols=["name"], dtype=str, keep_default_na=False)
        library_names |= {S.text_norm(n).strip() for n in frame["name"]}
    harvest_ids = set(index["record_id"])
    for unit, rows in examples:
        assert unit["gene"] not in universe_genes and unit["gene"] not in set(index["gene"])
        assert {rec["id"].split(":")[-1] for rec in unit["records"]}.isdisjoint(harvest_ids)
        units = unit_index_of(unit)
        assert len(unit["records"]) == unit["declared"], "the unit says how many records it has"
        for row in rows:
            if "no_intervention" in row:
                assert V.check_record_line(row, units)["status"] == "ok"
                continue
            assert list(row) == list(S.ROW_FIELDS), "the fields of an example are in the order of the schema"
            result = V.check_row(row, units, 1)
            assert result["status"] == "ok" and result["warnings"] == [] and result["row"]["e_level_final"] == row["e_level"], (row["record_id"], result["reasons"])
            assert S.text_norm(row["intervention"]).strip() not in library_names, "an invented compound must not be a library name"
            assert S.word_count(row["quote"]) <= S.MAX_QUOTE_WORDS
    # every record of the first example is accounted for: two rows and one no-intervention line
    rows_1 = examples[0][1]
    assert [r["record_id"] for r in rows_1] == ["PMID:90000001", "PMID:90000002", "PMID:90000003"] and "no_intervention" in rows_1[2]


# ---------------------------------------------------------------------------------------------
# a synthetic harvest
# ---------------------------------------------------------------------------------------------
def sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest() if text else ""


def pub(pmid, title, abstract="", types=("Journal Article",), year="2020", journal="J Inv"):
    return {"source": "pubmed", "kind": "article", "id": pmid, "pmid": pmid, "pmcid": "", "doi": "", "year": year, "journal": journal, "title": title, "abstract": abstract,
            "has_abstract": bool(abstract), "pub_types": list(types)}


def trial(nct, title, conditions, interventions, summary, official=""):
    return {"source": "clinicaltrials", "id": nct, "nct_id": nct, "title": title, "official_title": official, "overall_status": "COMPLETED", "why_stopped": "", "start_date": "2020-01",
            "completion_date": "2021-01", "year": "2020", "conditions": conditions, "interventions": interventions, "has_results": False, "phases": ["PHASE2"],
            "study_type": "INTERVENTIONAL", "abstract": summary, "has_abstract": bool(summary), "reference_pmids": []}


SYNTH_PAIRS = (
    {"pair_id": "T0001", "role": "positive", "gene": "AAA1", "form": "AAA1-CDG", "intervention": "olverate", "names": ("olverate",), "needed_record": "PMID:105"},
    {"pair_id": "T0002", "role": "positive", "gene": "BBB2", "form": "BBB2-CDG(ad)", "intervention": "olverate", "names": ("olverate",), "needed_record": "PMID:999"},
    {"pair_id": "T0003", "role": "nonsense", "gene": "AAA1", "form": "AAA1-CDG", "intervention": "zork", "names": ("zork",), "needed_record": ""},
)


def synthetic_harvest(work: Path) -> dict:
    """Two genes, three forms and 12 index rows: every rule, the names check, a record that no rule selects but a calibration pair needs, and one that the harvest lacks."""
    records = [
        pub("101", "Olverate in AAA1-CDG", "A case report of olverate in AAA1-CDG."),
        pub("102", "An unrelated paper about oats", "This paper mentions the oats disorder and nothing else."),
        pub("103", "AAA1 deficiency in a child", "A child with AAA1 deficiency.", types=("Case Reports", "Journal Article")),
        pub("104", "AAA1-CDG and iron", "A paper about iron and AAA1-CDG."),
        pub("105", "Olverate and AAA1-CDG again", "Olverate was given to patients with AAA1-CDG."),
        pub("106", "More AAA1-CDG", "Nothing about treatment in AAA1-CDG."),
        trial("NCT00000001", "A trial in AAA1-CDG", ["AAA1-CDG"], [{"type": "DRUG", "name": "olverate"}], "A trial."),
        trial("NCT00000002", "A trial in another disease", ["Oats disorder"], [], "Nothing here."),
        pub("201", "BBB2-CDG treatment", "Patients with BBB2-CDG were treated.", year="2021"),
        pub("202", "Beta bee synthase and a trial", "A trial of beta bee synthase deficiency.", types=("Randomized Controlled Trial",)),
    ]
    by_id = {(r["source"], r["id"]): r for r in records}
    work_harvest = work / "harvest"
    work_harvest.mkdir(parents=True, exist_ok=True)
    with gzip.GzipFile(work_harvest / "records_v5.jsonl.gz", mode="wb", mtime=0) as handle:
        for key in sorted(by_id):
            handle.write((json.dumps(by_id[key], sort_keys=True) + "\n").encode("utf-8"))
    rows = []

    def add(gene, form, source, rid, rank):
        rec = by_id[(source, rid)]
        rows.append({"gene": gene, "form": form, "source": source, "record_id": rid, "year": rec["year"], "journal": "j", "title": rec["title"],
                     "publication_types": "|".join(rec.get("pub_types", [rec.get("study_type", "")])), "query_id": f"{gene}:q", "abstract_sha256": sha(rec["abstract"]),
                     "rank": str(rank), "selected_by": "top"})
    for rid, rank in (("101", 1), ("102", 2), ("103", 15), ("104", 20), ("105", 25), ("106", 30)):
        add("AAA1", "AAA1-CDG", "pubmed", rid, rank)
    add("AAA1", "AAA1-CDG", "clinicaltrials", "NCT00000001", 1)
    add("AAA1", "AAA1-CDG", "clinicaltrials", "NCT00000002", 2)
    for form in ("BBB2-CDG(ad)", "BBB2-CDG(ar)"):
        add("BBB2", form, "pubmed", "201", 3)
        add("BBB2", form, "pubmed", "202", 12)
    terms = []
    for gene, form, official, label in (("AAA1", "AAA1-CDG", "alpha alpha synthase", "AAA1-CDG"), ("BBB2", "BBB2-CDG(ad)", "beta bee synthase", "BBB2-CDG"), ("BBB2", "BBB2-CDG(ar)", "beta bee synthase", "BBB2-CDG")):
        terms += [{"gene": gene, "form": form, "role": "gene", "origin": "symbol", "term": gene, "used": "True", "reason": "", "pubmed_hits": ""},
                  {"gene": gene, "form": form, "role": "gene", "origin": "official_name", "term": official, "used": "True", "reason": "", "pubmed_hits": ""},
                  {"gene": gene, "form": form, "role": "disease", "origin": "label", "term": label, "used": "True", "reason": "", "pubmed_hits": ""},
                  {"gene": gene, "form": form, "role": "disease", "origin": "phenotype", "term": "Oats disorder", "used": "False", "reason": "too general", "pubmed_hits": ""}]
    summary = [{"gene": "AAA1", "form": "AAA1-CDG", "form_inheritance": "BIALLELIC, autosomal or pseudoautosomal", "symbol_ambiguous": "True"},
               {"gene": "BBB2", "form": "BBB2-CDG(ad)", "form_inheritance": "ad", "symbol_ambiguous": "False"},
               {"gene": "BBB2", "form": "BBB2-CDG(ar)", "form_inheritance": "ar", "symbol_ambiguous": "False"}]
    mentions = [{"source": "pubmed", "record_id": "104", "matched_form": "iron", "libraries": "nutrient", "therapeutic_ids": "T4:1", "n_mentions": "1", "in_title": "False", "in_interventions": "False"}]
    tables = {"index": pd.DataFrame(rows), "mentions": pd.DataFrame(mentions), "terms": pd.DataFrame(terms), "summary": pd.DataFrame(summary)}
    v3 = work / "v3_store"
    v3.mkdir(exist_ok=True)
    stored = {"europepmc": {"records": [
        {"pmid": "999", "id": "999", "title": "Olverate in BBB2-CDG", "abstract": "Olverate was given to patients with BBB2-CDG.", "year": "2019", "journal": "J Old", "pub_types": ["Case Reports", "research-article", "Journal Article"]},
        {"pmid": "201", "id": "201", "title": "BBB2-CDG treatment", "abstract": "Patients with BBB2-CDG were treated.", "year": "2021", "journal": "j", "pub_types": ["Journal Article"]},
        {"pmid": "", "id": "PPR1", "title": "A preprint on BBB2-CDG", "abstract": "Text.", "year": "2022", "journal": "x", "pub_types": ["Preprint"]},
        {"pmid": "301", "id": "301", "title": "Not about the gene", "abstract": "Text about oats.", "year": "2018", "journal": "x", "pub_types": []},
    ]}}
    (v3 / "T0002.json").write_text(json.dumps(stored), encoding="utf-8")
    return {"tables": tables, "pairs": SYNTH_PAIRS, "v3_folder": v3, "records": by_id}


def build_synthetic(work: Path, budget: int = 100000) -> tuple[B.Build, dict]:
    data = synthetic_harvest(work)
    return B.build_all(work, tables=data["tables"], pairs=data["pairs"], v3_folder=data["v3_folder"], budget=budget), data


def selection_of(build: B.Build, gene: str, form: str, rid: str, origin: str = "harvest") -> pd.Series:
    sel = build.selection
    return sel[(sel["gene"] == gene) & (sel["form"] == form) & (sel["record_id"] == rid) & (sel["origin"] == origin)].iloc[0]


def test_every_rule_of_the_selection_is_applied_and_reported(work):
    build, _ = build_synthetic(work)
    by = lambda form, rid: selection_of(build, "AAA1" if form.startswith("AAA") else "BBB2", form, rid)    # noqa: E731
    assert by("AAA1-CDG", "PMID:101").selected_by == "top10"
    assert not by("AAA1-CDG", "PMID:102").names_unit and by("AAA1-CDG", "PMID:102").not_selected_reason == "the record does not name the gene or its disorder"
    assert by("AAA1-CDG", "PMID:103").selected_by == "type" and by("AAA1-CDG", "PMID:104").selected_by == "library_name"
    assert not by("AAA1-CDG", "PMID:106").selected and by("AAA1-CDG", "PMID:106").not_selected_reason == "no rule applies"
    assert by("AAA1-CDG", "NCT00000001").selected_by == "trial" and not by("AAA1-CDG", "NCT00000002").names_unit
    assert by("BBB2-CDG(ad)", "PMID:201").selected_by == "top10" and by("BBB2-CDG(ar)", "PMID:202").selected_by == "type"
    # a record that no rule selects but that carried the version 3 grade of a calibration pair is included, and counted
    forced = by("AAA1-CDG", "PMID:105")
    assert forced.selected and forced.forced_for_calibration and forced.selected_by == "calibration"
    summary = build.selection_summary.set_index("step")
    assert summary.loc["index_all", "n_rows"] == 12 and summary.loc["names_fail", "n_rows"] == 2 and summary.loc["names_ok", "n_rows"] == 10
    assert summary.loc["rule_trial", "n_rows"] == 1 and summary.loc["rule_type", "n_rows"] == 3 and summary.loc["rule_library_name", "n_rows"] == 1 and summary.loc["rule_top10", "n_rows"] == 3
    assert summary.loc["selected", "n_rows"] == 9 and summary.loc["ungraded_no_rule", "n_rows"] == 1 and summary.loc["forced_for_calibration", "n_rows"] == 1
    assert summary.loc["selected", "n_records"] == 7 and summary.loc["selected", "n_units"] == 3 and summary.loc["selected", "n_genes"] == 2, "a record of two forms is one record"
    assert summary.loc["index_all", "n_rows"] == summary.loc["names_fail", "n_rows"] + summary.loc["names_ok", "n_rows"]
    assert summary.loc["names_ok", "n_rows"] == summary.loc["selected", "n_rows"] + summary.loc["ungraded_no_rule", "n_rows"]


def test_a_term_that_was_not_used_does_not_make_a_record_name_the_gene(work):
    build, data = build_synthetic(work)
    assert "oats disorder" in S.text_norm(S.record_text(B.packet_record(data["records"][("pubmed", "102")])))
    assert not selection_of(build, "AAA1", "AAA1-CDG", "PMID:102").names_unit, "the term 'Oats disorder' was not used in the queries, so it does not count"


def test_the_separate_batch_comes_from_version_3_when_the_harvest_lacks_the_needed_record(work):
    build, _ = build_synthetic(work)
    report = {r["pair_id"]: r for r in build.calibration_report}
    assert report["T0001"]["held_and_graded"] and not report["T0002"]["held_and_graded"]
    cal_units = [(h, u) for h, units in build.batches for u in units if any(r["id"] == "PMID:999" for r in u["records"])]
    assert len(cal_units) == 1
    header, unit = cal_units[0]
    assert unit["gene"] == "BBB2" and unit["form"] == "BBB2-CDG(ad)"
    ids = [r["id"] for r in unit["records"]]
    assert sorted(ids) == ["PMID:201", "PMID:999"], "a preprint, a record that does not name the gene and a record without a PubMed identifier are left out"
    record = next(r for r in unit["records"] if r["id"] == "PMID:999")
    assert record["types"] == ["Case Reports"], "only publication types in the style of PubMed are kept"
    assert set(record) == {"id", "source", "year", "journal", "types", "fields"}
    # the record that the harvest selection holds too is graded once, in the separate batch
    placed = [(h["batch_id"], u["form"], r["id"]) for h, units in build.batches for u in units for r in u["records"]]
    assert len([p for p in placed if p[1] == "BBB2-CDG(ad)" and p[2] == "PMID:201"]) == 1
    assert len([p for p in placed if p[1] == "BBB2-CDG(ar)" and p[2] == "PMID:201"]) == 1, "the other form of the gene keeps its own record"
    summary = build.selection_summary.set_index("step")
    assert summary.loc["calibration_batch", "n_rows"] == 2 and summary.loc["calibration_batch", "n_units"] == 1 and summary.loc["calibration_batch_overlap", "n_rows"] == 1
    total_tasks = sum(h["n_records"] for h, _ in build.batches)
    assert total_tasks == summary.loc["selected", "n_rows"] - summary.loc["calibration_batch_overlap", "n_rows"] + summary.loc["calibration_batch", "n_rows"]


def test_a_batch_holds_what_the_rule_selected_and_nothing_that_says_why(work):
    build, _ = build_synthetic(work)
    allowed_batch = {"type", "schema", "batch_id", "pass", "n_units", "n_records", "approx_tokens"}
    allowed_unit = {"type", "gene", "form", "gene_names", "disease_names", "inheritance", "symbol_note", "records"}
    allowed_record = {"id", "source", "year", "journal", "types", "fields"}
    for batch_file in [n for n in build.files if n.endswith(".jsonl.gz")]:
        lines = [json.loads(line) for line in gzip.decompress(build.files[batch_file]).decode("utf-8").splitlines()]
        assert set(lines[0]) == allowed_batch
        for unit in lines[1:]:
            assert set(unit) == allowed_unit
            for rec in unit["records"]:
                assert set(rec) == allowed_record and all(isinstance(f, list) and len(f) == 2 for f in rec["fields"])
    text = "\n".join(build.files[n].decode("utf-8") for n in build.files if n.endswith(".txt"))
    for hint in ("selected_by", "library", "therapeutic", "calibration", "top10", "rank", "forced", "mention"):
        assert hint not in text.lower(), hint


def test_a_note_for_an_ambiguous_symbol_and_the_inheritance_of_a_form(work):
    build, _ = build_synthetic(work)
    units = {(u["gene"], u["form"]): u for _, batch in build.batches for u in batch}
    assert "also used for other things" in units[("AAA1", "AAA1-CDG")]["symbol_note"] and units[("BBB2", "BBB2-CDG(ad)")]["symbol_note"] == ""
    assert units[("BBB2", "BBB2-CDG(ad)")]["inheritance"] == "autosomal dominant" and units[("BBB2", "BBB2-CDG(ar)")]["inheritance"] == "autosomal recessive"
    assert units[("AAA1", "AAA1-CDG")]["gene_names"] == ["AAA1", "alpha alpha synthase"] and units[("AAA1", "AAA1-CDG")]["disease_names"] == ["AAA1-CDG"]
    assert B.inheritance_text("Not individually resolved in this catalog") == "" and B.inheritance_text("A | B") == "A; B"


def test_the_packets_are_the_same_bytes_every_time_and_the_text_is_the_packet(work):
    first, _ = build_synthetic(work)
    second, _ = build_synthetic(work)
    assert first.files == second.files and first.selection_bytes == second.selection_bytes
    assert first.summary.equals(second.summary) and first.selection_summary.equals(second.selection_summary)
    for name, data in first.files.items():
        if name.endswith(".jsonl.gz"):
            assert data[4:8] == b"\x00\x00\x00\x00", "a gzip file carries no time stamp"
            header, units = S.read_batch(_write_tmp(work, name, data))
            assert first.files[name.replace(".jsonl.gz", ".txt")] == S.render_batch(header, units).encode("utf-8")
    row = first.summary.iloc[0]
    assert row["sha256_jsonl_gz"] == hashlib.sha256(first.files[f"{row['batch_id']}.jsonl.gz"]).hexdigest() and row["sha256_txt"] == hashlib.sha256(first.files[f"{row['batch_id']}.txt"]).hexdigest()


def _write_tmp(work: Path, name: str, data: bytes) -> Path:
    path = work / "scratch" / name
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(data)
    return path


def test_every_field_of_a_record_is_in_the_text_without_change(work):
    build, data = build_synthetic(work)
    text = "".join(build.files[n].decode("utf-8") for n in sorted(build.files) if n.endswith(".txt"))
    for key in (("pubmed", "101"), ("pubmed", "103"), ("clinicaltrials", "NCT00000001")):
        packet = B.packet_record(data["records"][key])
        for label, field_text in packet["fields"]:
            assert f"{label}: {field_text}" in text
    trial_record = B.packet_record(data["records"][("clinicaltrials", "NCT00000001")])
    assert [label for label, _ in trial_record["fields"]] == ["TITLE", "REGISTRY STATUS", "CONDITIONS", "INTERVENTIONS", "SUMMARY"]
    assert dict(trial_record["fields"])["INTERVENTIONS"] == "DRUG: olverate" and "results posted: no" in dict(trial_record["fields"])["REGISTRY STATUS"]
    assert B.packet_record(data["records"][("pubmed", "103")])["types"] == ["Case Reports"], "Journal Article says nothing about the design"


def test_batches_are_even_and_keep_every_record_once(work):
    # many units of different sizes, and a small budget
    units = []
    for i in range(12):
        recs = [{"id": f"PMID:{i * 100 + j}", "source": "pubmed", "year": "2020", "journal": "J", "types": [], "fields": [["TITLE", f"Title {i} {j}"], ["ABSTRACT", "word " * (20 + 7 * ((i + j) % 5))]]} for j in range(1 + (i * 3) % 11)]
        units.append({"gene": f"G{i}", "form": f"G{i}-CDG", "gene_names": [f"G{i}"], "disease_names": [f"G{i}-CDG"], "inheritance": "", "symbol_note": "", "records": recs})
    batches = B.pack_units(units, 900)
    placed = [(u["gene"], r["id"]) for batch in batches for u in batch for r in u["records"]]
    expected = [(u["gene"], r["id"]) for u in units for r in u["records"]]
    assert sorted(placed) == sorted(expected) and len(set(placed)) == len(placed), "no record is lost or repeated"
    sizes = [S.batch_tokens([u for u in batch]) for batch in batches]
    assert len(batches) > 3 and max(sizes) <= 900 * 1.25 and min(sizes[:-1]) >= 900 * 0.6, sizes
    for batch in batches:                                                    # a unit that is cut keeps its header in every batch
        for unit in batch:
            assert unit["gene_names"] and unit["form"]
    assert B.pack_units([], 900) == [] or B.pack_units([], 900) == [[]]


def test_a_record_missing_from_the_work_folder_or_with_another_abstract_is_reported(work):
    data = synthetic_harvest(work)
    index = data["tables"]["index"]
    records = B.load_records(work)
    B.check_records_against_index(index, records)
    bad = index.copy()
    bad.loc[0, "abstract_sha256"] = "0" * 64
    with pytest.raises(SystemExit, match="does not match the committed index"):
        B.check_records_against_index(bad, records)
    missing = dict(records)
    del missing[("pubmed", "101")]
    with pytest.raises(SystemExit, match="missing from the stored harvest: 1"):
        B.check_records_against_index(index, missing)
    (work / "harvest" / "records_v5.jsonl.gz").unlink()
    with pytest.raises(SystemExit, match="not in the work folder"):
        B.load_records(work)


def test_the_files_are_written_to_the_work_folder_and_checked_against_a_fresh_build(work):
    build, data = build_synthetic(work)
    committed = work / "committed"
    B.write_all(build, work, committed)
    assert sorted(p.name for p in B.packets_dir(1, work).iterdir()) == sorted(build.files)
    assert (committed / "packets_summary_v5.csv").exists() and (committed / "selection_summary_v5.csv").exists()
    assert B.check_all(build, work, committed) == []
    (B.packets_dir(1, work) / "P1-0001.txt").write_text("changed", encoding="utf-8")
    (B.packets_dir(1, work) / "P1-0099.txt").write_text("extra", encoding="utf-8")
    problems = B.check_all(build, work, committed)
    assert any("P1-0001.txt differs" in p for p in problems) and any("P1-0099.txt is not part of the build" in p for p in problems)
    with pytest.raises(PermissionError):
        B.write_bytes(V5.parent / "repurposing_v4" / "x.txt", b"x")


# ---------------------------------------------------------------------------------------------
# the hard checks
# ---------------------------------------------------------------------------------------------
def batch_of(unit: dict, batch_id: str = "P1-0001") -> tuple[dict, list[dict]]:
    return {"type": "batch", "batch_id": batch_id, "pass": 1, "n_units": 1, "n_records": len(unit["records"]), "approx_tokens": 1}, [unit]


def run(unit: dict, rows: list, batch_id: str = "P1-0001", fold_quotes: bool = False) -> dict:
    header, units = batch_of(unit, batch_id)
    lines = [(i, r if isinstance(r, str) else json.dumps(r)) for i, r in enumerate(rows, 1)]
    return V.validate_lines(header, units, lines, fold_quotes)


def test_a_row_that_passes_every_check_is_kept_as_written():
    unit, row = good_row()
    result = run(unit, [row])
    kept = result["rows"][0]
    assert kept["status"] == "ok" and kept["e_level_final"] == "E4" and kept["fail_reasons"] == [] and kept["quote_match"] == "exact" and kept["negative_final"] is True
    assert kept["gene"] == "QZX1" and kept["record_id"] == "PMID:90000001" and kept["n_treated"] == 4 and kept["source"] == "pubmed" and kept["batch_id"] == "P1-0001"
    assert result["n_rows_ok"] == 1 and result["n_rows_demoted"] == 0 and result["n_rows_dropped"] == 0 and dict(result["counts"]) == {}


def test_a_value_is_read_in_any_case_and_a_record_identifier_in_any_style():
    unit, row = good_row()
    odd = dict(row, kind="Nutrient", e_level="e4", record_id="pmid 90000001", gene="qzx1", form=" QZX1-CDG ", direction="MIXED")
    result = run(unit, [odd])
    assert result["rows"][0]["status"] == "ok" and result["rows"][0]["record_id"] == "PMID:90000001" and result["rows"][0]["gene"] == "QZX1"


DROPPED_CASES = {
    "missing_field": lambda r: {k: v for k, v in r.items() if k != "quote"},
    "unit_not_in_batch": lambda r: {**r, "gene": "NOPE1"},
    "record_not_in_packet": lambda r: {**r, "record_id": "PMID:5"},
    "invalid_value:kind": lambda r: {**r, "kind": "small molecule"},
    "invalid_value:scope": lambda r: {**r, "scope": "everything"},
    "invalid_value:design": lambda r: {**r, "design": "cohort"},
    "invalid_value:direction": lambda r: {**r, "direction": "good"},
    "invalid_value:outcome_kind": lambda r: {**r, "outcome_kind": "lab"},
    "invalid_value:negative_evidence_type": lambda r: {**r, "negative_evidence_type": "bad"},
    "invalid_value:e_level": lambda r: {**r, "e_level": "E7"},
    "invalid_value:contra_evidence": lambda r: {**r, "contra_evidence": "medium"},
    "empty_intervention": lambda r: {**r, "intervention": "  "},
}


@pytest.mark.parametrize("reason", sorted(DROPPED_CASES))
def test_a_line_that_cannot_be_read_or_placed_is_dropped_and_counted(reason):
    unit, row = good_row()
    result = run(unit, [DROPPED_CASES[reason](row)])
    assert result["rows"] == [] and result["n_rows_dropped"] == 1
    assert result["counts"][(reason, "dropped")] == 1, dict(result["counts"])
    assert result["rejected"][0]["reasons"] == [reason]


def test_lines_that_are_not_rows_are_dropped_and_counted():
    unit, row = good_row()
    result = run(unit, ["not json", "[1, 2]", json.dumps({"hello": 1}), json.dumps({"gene": "QZX1", "form": "QZX1-CDG", "record_id": "PMID:90000001"}),
                        json.dumps({"gene": "QZX1", "form": "QZX1-CDG", "record_id": "PMID:90000001", "no_intervention": "yes"}), "", "   "])
    assert result["n_lines"] == 5 and result["rows"] == [] and result["n_other_lines_dropped"] == 5
    assert dict(result["counts"]) == {("not_json", "dropped"): 1, ("not_an_object", "dropped"): 1, ("unknown_line", "dropped"): 3}


def other_unit() -> dict:
    unit, _ = good_row()
    other = json.loads(json.dumps(unit))
    other["gene_names"], other["disease_names"] = ["OTHER9"], ["OTHER9-CDG"]
    return other


LONG_PASSAGE = " ".join(f"word{i}" for i in range(30))
DEMOTED_CASES = {
    "quote_missing": (lambda r: {**r, "quote": ""}, None),
    "quote_not_found": (lambda r: {**r, "quote": "olverate cured everyone completely"}, None),
    "quote_does_not_name_intervention": (lambda r: {**r, "quote": "One patient did not respond."}, None),
    "e_level_mismatch": (lambda r: {**r, "e_level": "E5"}, None),
    "cohort_n_below_5": (lambda r: {**r, "design": "cohort of 5 or more", "e_level": "E5", "n_treated": 3}, None),
    "record_does_not_name_gene_or_disorder": (lambda r: r, "other"),
    "quote_too_long": (lambda r: {**r, "quote": f"olverate {LONG_PASSAGE}"}, "long"),
}


@pytest.mark.parametrize("reason", sorted(DEMOTED_CASES))
def test_a_row_whose_content_fails_a_check_is_demoted_to_a_mention_at_most(reason):
    unit, row = good_row()
    change, special = DEMOTED_CASES[reason]
    if special == "other":
        unit = other_unit()
    if special == "long":
        unit["records"][0]["fields"][1][1] += f" olverate {LONG_PASSAGE}"
    result = run(unit, [change(row)])
    kept = result["rows"][0]
    assert kept["status"] == "demoted" and kept["e_level_final"] == "E1" and reason in kept["fail_reasons"], kept["fail_reasons"]
    assert result["counts"][(reason, "demoted")] == 1 and result["n_rows_demoted"] == 1
    assert kept["negative_final"] is False and kept["e_level"] in S.E_LEVELS, "a mention carries no negative evidence"


def test_a_row_that_fails_two_checks_is_counted_under_both_and_a_lower_claim_is_not_raised():
    unit, row = good_row()
    low = dict(row, design="mechanism only", e_level="E2", quote="not in the record")
    kept = run(unit, [low])["rows"][0]
    assert kept["status"] == "demoted" and kept["e_level_final"] == "E1" and kept["fail_reasons"] == ["quote_not_found"]
    both = dict(row, e_level="E5", quote="not in the record")
    result = run(unit, [both])
    assert result["rows"][0]["fail_reasons"] == ["quote_not_found", "e_level_mismatch"]
    assert result["counts"][("quote_not_found", "demoted")] == 1 and result["counts"][("e_level_mismatch", "demoted")] == 1
    e0 = dict(row, design="none", direction="not stated", outcome_kind="none", e_level="E0", scope="general care")
    assert run(unit, [e0])["rows"][0]["e_level_final"] == "E0"


def test_warnings_do_not_change_a_row():
    unit, row = good_row()
    result = run(unit, [dict(row, n_treated="a few", extra_field=1, negative_evidence_type="harm", contra_evidence="weak")])
    kept = result["rows"][0]
    assert kept["status"] == "ok" and kept["e_level_final"] == "E4" and kept["n_treated"] is None
    assert kept["warnings"] == ["n_treated_unparsed", "extra_fields", "contra_not_strong_for_typed_negative"]
    assert result["counts"][("extra_fields", "warning")] == 1 and result["n_rows_demoted"] == 0 and result["n_rows_dropped"] == 0
    assert V.parse_n_treated("7") == (7, True) and V.parse_n_treated(None) == (None, True) and V.parse_n_treated("not stated") == (None, True)
    assert V.parse_n_treated(-1) == (None, False) and V.parse_n_treated(2.5) == (None, False) and V.parse_n_treated(True) == (None, False) and V.parse_n_treated(3.0) == (3, True)


def test_a_trial_without_results_is_a_valid_design_with_the_level_e4():
    unit, rows = example_units_and_rows()[1]
    registry = rows[1]
    assert registry["design"] == "trial without results" and registry["record_id"] == "NCT90000005"
    result = run(unit, [registry])
    kept = result["rows"][0]
    assert kept["status"] == "ok" and kept["e_level_final"] == "E4" and kept["warnings"] == [] and kept["source"] == "clinicaltrials" and dict(result["counts"]) == {}
    # a level other than E4 does not follow from the design
    wrong = run(unit, [dict(registry, e_level="E5")])["rows"][0]
    assert wrong["status"] == "demoted" and wrong["fail_reasons"] == ["e_level_mismatch"] and wrong["e_level_final"] == "E1"
    assert run(unit, [dict(registry, e_level="E3")])["rows"][0]["fail_reasons"] == ["e_level_mismatch"]
    # whatever the direction, the level is E4; a direction or an outcome in a trial without results is a warning and no more
    for direction in ("benefit", "harm"):
        kept = run(unit, [dict(registry, direction=direction, outcome_kind="clinical")])["rows"][0]
        assert kept["status"] == "ok" and kept["e_level_final"] == "E4" and kept["warnings"] == ["trial_without_results_has_a_result"]
    assert "trial_without_results_has_a_result" in V.REASONS and V.REASONS["trial_without_results_has_a_result"][0] == "warning"
    # the design is not accepted in another spelling
    assert run(unit, [dict(registry, design="trial with no results")])["counts"][("invalid_value:design", "dropped")] == 1


def test_a_quote_that_matches_only_after_folding_is_not_verbatim_unless_the_owner_allows_it():
    unit, row = good_row()
    unit["records"][0]["fields"][1][1] = unit["records"][0]["fields"][1][1].replace("100 mg/kg/day", "100\u00a0mg/kg/day \u2013 daily")
    folded = dict(row, quote="We treated four patients, homozygous for p.Arg12Cys, with oral olverate, 100 mg/kg/day - daily")
    strict = run(unit, [folded])
    kept = strict["rows"][0]
    assert kept["status"] == "demoted" and kept["fail_reasons"] == ["quote_not_found"] and kept["e_level_final"] == "E1", "the registered check is verbatim after whitespace and case"
    assert kept["quote_match"] == "folded" and kept["warnings"] == ["quote_needed_folding"], "the warning counts what the option would accept"
    assert strict["counts"][("quote_needed_folding", "warning")] == 1
    lenient = run(unit, [folded], fold_quotes=True)["rows"][0]
    assert lenient["status"] == "ok" and lenient["fail_reasons"] == [] and lenient["quote_match"] == "folded" and lenient["warnings"] == ["quote_needed_folding"]
    still_wrong = run(unit, [dict(folded, quote="We treated four patients - with oral cure - daily")], fold_quotes=True)["rows"][0]
    assert still_wrong["fail_reasons"] == ["quote_not_found"], "the option never accepts words that are not in the record"
    unnamed = run(unit, [dict(folded, quote="homozygous for p.Arg12Cys, with oral olverate, 100 mg/kg/day - daily", intervention="zork")], fold_quotes=True)["rows"][0]
    assert unnamed["fail_reasons"] == ["quote_does_not_name_intervention"], "with the option a folded quote is still checked for the name"


def test_a_cohort_needs_five_treated_patients():
    unit, row = good_row()
    cohort = dict(row, design="cohort of 5 or more", direction="benefit", outcome_kind="clinical", e_level="E5", n_treated=9, negative_evidence_type="none")
    assert run(unit, [cohort])["rows"][0]["status"] == "ok"
    for n in (4, None):
        kept = run(unit, [dict(cohort, n_treated=n)])["rows"][0]
        assert kept["status"] == "demoted" and kept["fail_reasons"] == ["cohort_n_below_5"] and kept["e_level_final"] == "E1"


def test_two_rows_for_one_intervention_of_a_record_keep_the_strongest():
    unit, row = good_row()
    weak = dict(row, intervention="L-olverate", design="review or hypothesis", direction="not stated", outcome_kind="none", e_level="E1", n_treated=None, negative_evidence_type="none")
    result = run(unit, [weak, row])
    assert [r["e_level_final"] for r in result["rows"]] == ["E4"] and result["counts"][("duplicate_row", "dropped")] == 1
    assert result["rejected"][0]["reasons"] == ["duplicate_row"] and result["records"][0]["n_rows_dropped"] == 1
    combo = dict(row, intervention="olverate plus ZX-1", kind="combination", quote="We treated four patients, homozygous for p.Arg12Cys, with oral olverate, 100 mg/kg/day, for 6 months.")
    assert len(run(unit, [row, combo])["rows"]) == 2, "a combination is not a duplicate of its part"


def test_every_record_is_accounted_for_and_a_skipped_record_is_not_a_record_without_an_intervention():
    unit, rows = example_units_and_rows()[0]
    result = run(unit, rows[:2])
    status = {r["record_id"]: r["status"] for r in result["records"]}
    assert status == {"PMID:90000001": "rows", "PMID:90000002": "rows", "PMID:90000003": "unreviewed"}
    assert [r["reviewed"] for r in result["records"]] == [True, True, False]
    full = run(unit, rows)
    assert {r["record_id"]: r["status"] for r in full["records"]}["PMID:90000003"] == "none" and full["n_record_lines"] == 1
    both = run(unit, rows + [{"gene": "QZX1", "form": "QZX1-CDG", "record_id": "PMID:90000001", "no_intervention": True}])
    assert both["counts"][("record_has_rows_and_a_no_intervention_line", "warning")] == 1
    dropped_only = run(unit, [{**rows[0], "kind": "oops"}])
    assert {r["record_id"]: r["status"] for r in dropped_only["records"]}["PMID:90000001"] == "dropped_only"
    outside = run(unit, [{"gene": "QZX1", "form": "QZX1-CDG", "record_id": "PMID:1", "no_intervention": True}])
    assert outside["counts"][("record_not_in_packet", "dropped")] == 1 and outside["n_record_lines"] == 1


def test_the_record_table_keeps_what_the_second_pass_needs():
    unit, rows = example_units_and_rows()[0]
    result = run(unit, rows + [])
    table = {r["record_id"]: r for r in result["records"]}
    assert table["PMID:90000001"]["max_claimed_level"] == "E4" and table["PMID:90000001"]["any_negative_claimed"] is True and table["PMID:90000001"]["n_rows_ok"] == 1
    assert table["PMID:90000002"]["max_claimed_level"] == "E3" and table["PMID:90000002"]["any_negative_claimed"] is False
    assert table["PMID:90000003"]["max_final_level"] == "E0"
    demoted = run(unit, [dict(rows[0], quote="not there")])
    record = {r["record_id"]: r for r in demoted["records"]}["PMID:90000001"]
    assert record["max_claimed_level"] == "E4" and record["max_final_level"] == "E1" and record["any_negative_claimed"] is True and record["any_negative_final"] is False
    dropped = run(unit, [dict(rows[0], kind="oops")])
    record = {r["record_id"]: r for r in dropped["records"]}["PMID:90000001"]
    assert record["max_claimed_level"] == "E4" and record["any_negative_claimed"] is True, "a row that is dropped still shows what the grader claimed"


def test_the_report_counts_rows_by_reason():
    unit, row = good_row()
    result = run(unit, [row, dict(row, quote="not there"), dict(row, kind="x"), "bad", dict(row, e_level="E5", intervention="other", quote=row["quote"])])
    table = V.reason_table(result["counts"])
    reasons = {(t["reason"], t["action"]): t["n_rows"] for t in table}
    assert reasons[("quote_not_found", "demoted")] == 1 and reasons[("invalid_value:kind", "dropped")] == 1 and reasons[("not_json", "dropped")] == 1
    assert ("e_level_mismatch", "demoted") in reasons and all(t["description"] for t in table)
    summary = V.summarize([result])
    assert summary["row_lines"] == 4 and summary["rows_ok"] + summary["rows_demoted"] + summary["rows_dropped"] == 4 and summary["other_lines_dropped"] == 1
    text = V.format_report(summary, table)
    assert "quote_not_found" in text and "records unreviewed" in text
    assert set(V.REASONS) >= {reason.split(":")[0] for reason, _ in reasons}


def write_batch_file(folder: Path, batch_id: str, unit: dict, pass_no: int = 1) -> Path:
    header, gz, _ = B.make_batch_files(batch_id, pass_no, [unit])
    path = folder / f"{batch_id}.jsonl.gz"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gz)
    return path


def test_the_self_check_of_one_batch_reports_and_sets_the_exit_code(work, capsys):
    unit, rows = example_units_and_rows()[0]
    batch = write_batch_file(work / "mine", "P1-0001", unit)
    grades = work / "mine" / "grades_P1-0001.jsonl"
    grades.write_text("\n".join(json.dumps(r) for r in rows) + "\n", encoding="utf-8")
    assert V.main(["--batch", str(batch), "--grades", str(grades)]) == 0
    assert "rows ok: 2" in capsys.readouterr().out
    grades.write_text("\n".join(json.dumps(r) for r in rows[:2] + [dict(rows[0], quote="nothing")]) + "\nnot json\n", encoding="utf-8")
    assert V.main(["--batch", str(batch), "--grades", str(grades)]) == 1
    out = capsys.readouterr().out
    assert "line 4: dropped: not_json" in out and "quote_not_found" in out and "no line for the record PMID:90000003" in out
    missing = work / "mine" / "none.jsonl"
    assert V.main(["--batch", str(batch), "--grades", str(missing)]) == 1


def test_a_whole_pass_is_validated_from_the_work_folder(work):
    build, data = build_synthetic(work)
    B.write_all(build, work, work / "committed")
    first_batch = build.batches[0]
    header, units = first_batch
    unit = units[0]
    rec = unit["records"][0]
    word = re.sub(r"[^A-Za-z]", "", rec["fields"][0][1].split()[0])
    row = {"gene": unit["gene"], "form": unit["form"], "record_id": rec["id"], "intervention": word, "kind": "nutrient", "scope": "cause", "design": "review or hypothesis", "direction": "not stated",
           "outcome_kind": "none", "n_treated": None, "variants_concerned": "", "negative_evidence_type": "none", "e_level": "E1", "contra_evidence": "none", "quote": rec["fields"][0][1]}
    B.write_bytes(B.grades_dir(1, work) / f"grades_{header['batch_id']}.jsonl", (json.dumps(row) + "\n").encode("utf-8"))
    summary, table = V.validate_pass(1, work)
    folder = B.validated_dir(work)
    assert sorted(p.name for p in folder.iterdir()) == ["records_pass1.csv", "rejected_pass1.jsonl.gz", "report_pass1.csv", "rows_pass1.jsonl.gz", "summary_pass1.json"]
    assert summary["batches"] == len(build.batches) and summary["batches_with_a_grades_file"] == 1 and summary["records_in_packets"] == sum(h["n_records"] for h, _ in build.batches)
    assert summary["records_unreviewed"] == summary["records_in_packets"] - 1 and summary["rows_ok"] == 1
    rows_back = [json.loads(line) for line in gzip.open(folder / "rows_pass1.jsonl.gz", "rt", encoding="utf-8")]
    assert len(rows_back) == 1 and rows_back[0]["record_id"] == rec["id"] and rows_back[0]["batch_id"] == header["batch_id"]
    with open(folder / "records_pass1.csv", newline="", encoding="utf-8") as handle:
        records = list(csv.DictReader(handle))
    assert len(records) == summary["records_in_packets"] and list(records[0]) == V.RECORD_COLUMNS
    again, _ = V.validate_pass(1, work)
    assert again == summary and V.main(["--pass", "1", "--work", str(work)]) == 1, "records without a line make the exit code 1"


def test_the_validator_and_the_schema_need_nothing_but_the_standard_library():
    """The two files can be copied alone into the folder of a grader for a self-check: they import the standard library and each other only, at the top of the file."""
    stdlib = set(sys.stdlib_module_names)
    for name in ("schema_v5.py", "validate_grades_v5.py"):
        tree = ast.parse((GRADING / name).read_text(encoding="utf-8"))
        imported = set()
        for node in tree.body:
            if isinstance(node, ast.Import):
                imported |= {a.name.split(".")[0] for a in node.names}
            elif isinstance(node, ast.ImportFrom) and node.module:
                imported.add(node.module.split(".")[0])
        assert imported <= stdlib | {"schema_v5"}, (name, imported - stdlib)
        source = (GRADING / name).read_text(encoding="utf-8").lower()
        for pair in CAL.CALIBRATION_PAIRS:
            for word in pair["names"] + (pair["gene"].lower(),):
                assert not re.search(r"\b" + re.escape(word.lower()) + r"\b", source), (name, word)
        assert "calibration_gate" not in source


def test_a_grader_can_run_the_self_check_from_a_folder_that_holds_only_the_two_scripts_and_the_batch(tmp_path):
    import shutil
    import subprocess
    folder = tmp_path / "grader_folder"
    folder.mkdir()
    for name in ("schema_v5.py", "validate_grades_v5.py"):
        shutil.copy(GRADING / name, folder / name)
    unit, rows = example_units_and_rows()[0]
    write_batch_file(folder, "P1-0001", unit)
    (folder / "grades.jsonl").write_text("\n".join(json.dumps(r) for r in rows) + "\n", encoding="utf-8")
    command = [sys.executable, "-I", "validate_grades_v5.py", "--batch", "P1-0001.jsonl.gz", "--grades", "grades.jsonl"]
    done = subprocess.run(command, cwd=folder, capture_output=True, text=True, timeout=120)
    assert done.returncode == 0 and "rows ok: 2" in done.stdout and done.stderr == "", done.stderr
    (folder / "grades.jsonl").write_text(json.dumps(dict(rows[0], quote="a passage that the record does not hold")) + "\n", encoding="utf-8")
    done = subprocess.run(command, cwd=folder, capture_output=True, text=True, timeout=120)
    assert done.returncode == 1 and "quote_not_found" in done.stdout and "no line for the record PMID:90000002" in done.stdout


# ---------------------------------------------------------------------------------------------
# the three passes
# ---------------------------------------------------------------------------------------------
def make_row(unit: dict, rec: dict, intervention: str, design: str = "case report or small series", direction: str = "benefit", outcome: str = "clinical", n=2, negative: str = "none",
             contra: str = "none", quote: str | None = None) -> dict:
    return {"gene": unit["gene"], "form": unit["form"], "record_id": rec["id"], "intervention": intervention, "kind": "nutrient", "scope": "cause", "design": design, "direction": direction,
            "outcome_kind": outcome, "n_treated": n, "variants_concerned": "", "negative_evidence_type": negative, "e_level": S.e_level_from(design, direction, outcome),
            "contra_evidence": contra, "quote": quote or rec["fields"][0][1]}


def row_for(intervention: str, level: str, direction: str = "benefit", negative: str = "none") -> dict:
    return {"gene": "G", "form": "G-CDG", "record_id": "PMID:1", "intervention": intervention, "e_level_final": level, "direction": direction, "negative_evidence_type": negative, "e_level": level}


def test_the_two_sets_of_rows_disagree_in_four_ways_and_only_those():
    a = [row_for("olverate", "E4")]
    assert MA.compare_row_sets(a, [row_for("L-olverate", "E4")]) == [], "the same intervention under another name, the same direction, type and level"
    assert MA.compare_row_sets([], []) == [], "two graders who find no intervention agree"
    assert MA.compare_row_sets(a, []) == ["interventions"] and MA.compare_row_sets([], a) == ["interventions"]
    assert MA.compare_row_sets(a, [row_for("zork", "E4")]) == ["interventions"]
    assert MA.compare_row_sets(a, a + [row_for("zork", "E3")]) == ["interventions"], "an intervention that only one set names"
    assert MA.compare_row_sets(a, [row_for("olverate", "E4", direction="mixed")]) == ["direction"]
    assert MA.compare_row_sets(a, [row_for("olverate", "E4", negative="harm")]) == ["negative_type"]
    assert MA.compare_row_sets(a, [row_for("olverate", "E3")]) == ["e_level"], "levels that differ by 1 are a disagreement"
    assert MA.compare_row_sets(a, [row_for("olverate", "E5")]) == ["e_level"] and MA.compare_row_sets(a, [row_for("olverate", "E1")]) == ["e_level"]
    assert MA.compare_row_sets(a, [row_for("olverate", "E3", direction="harm", negative="harm")]) == ["direction", "e_level", "negative_type"]
    assert MA.compare_row_sets(a, [row_for("olverate plus zork", "E4")]) == ["interventions"], "a combination is not its part"
    two = [row_for("olverate", "E4"), row_for("zork", "E3")]
    assert MA.compare_row_sets(two, list(reversed(two))) == []


def test_pass_1_deals_the_batches_evenly_and_the_same_way_every_time():
    batches = [(f"P1-{i:04d}", 3, 50 + i, 1000 + i) for i in range(1, 71)]
    rows = MA.assign_pass1(batches, MA.grader_names(6))
    assert rows == MA.assign_pass1(batches, MA.grader_names(6)) and [r["batch_id"] for r in rows] == [b[0] for b in batches]
    counts = pd.Series([r["grader"] for r in rows]).value_counts()
    assert set(counts) <= {11, 12} and len(counts) == 6
    assert [r["grader"] for r in MA.assign_pass1(batches, MA.grader_names(6))] != [f"G{i % 6 + 1}" for i in range(70)], "not simply in order of the batch number"
    assert MA.grader_names(3) == ["G1", "G2", "G3"]


def test_the_second_pass_reads_what_the_first_grader_claimed():
    def rec(level, negative, reviewed=True):
        return {"max_claimed_level": level, "any_negative_claimed": negative, "reviewed": reviewed}
    assert MA.second_pass_reason(rec("E2", False)) == "" and MA.second_pass_reason(rec("E3", False)) == "level" and MA.second_pass_reason(rec("E5", False)) == "level"
    assert MA.second_pass_reason(rec("E1", True)) == "negative" and MA.second_pass_reason(rec("E4", True)) == "level+negative" and MA.second_pass_reason(rec("E0", "False")) == ""
    tasks = MA.pass2_tasks([{"gene": "G", "form": "G-CDG", "record_id": "PMID:1", "batch_id": "P1-0001", **rec("E4", "False")},
                            {"gene": "G", "form": "G-CDG", "record_id": "PMID:2", "batch_id": "P1-0001", **rec("E4", "False", False)},
                            {"gene": "G", "form": "G-CDG", "record_id": "PMID:3", "batch_id": "P1-0002", **rec("E1", "True")}], {"P1-0001": "G1", "P1-0002": "G2"})
    assert [(t["record_id"], t["first_grader"], t["reason"]) for t in tasks] == [("PMID:1", "G1", "level"), ("PMID:3", "G2", "negative")], "a record that was not read is not sent on"


def three_pass_world(work: Path, graders: int = 3):
    """A synthetic harvest in batches of about one unit, graded in pass 1 by script, with the grades validated, ready for the second pass."""
    build, data = build_synthetic(work, budget=300)
    B.write_all(build, work, work / "committed")
    assert len(build.batches) >= 3
    MA.make_pass1(work, MA.grader_names(graders))
    return build, data


def grade_batch(work: Path, pass_no: int, batch_id: str, rows_for_record) -> None:
    header, units = S.read_batch(B.packets_dir(pass_no, work) / f"{batch_id}.jsonl.gz")
    lines = []
    for unit in units:
        for rec in unit["records"]:
            rows = rows_for_record(unit, rec)
            lines += [json.dumps(r) for r in rows] or [json.dumps({"gene": unit["gene"], "form": unit["form"], "record_id": rec["id"], "no_intervention": True})]
    B.write_bytes(B.grades_dir(pass_no, work) / f"grades_{batch_id}.jsonl", ("\n".join(lines) + "\n").encode("utf-8"))


def olverate_row(unit, rec, **kw):
    text = " ".join(t for _, t in rec["fields"])
    if "olverate" not in text.lower():
        return []
    return [make_row(unit, rec, "olverate", quote=next(t for _, t in rec["fields"] if "olverate" in t.lower()), **kw)]


def test_a_second_grader_sees_the_same_packet_without_the_first_rows_and_is_another_grader(work):
    build, _ = three_pass_world(work)
    first = {r["batch_id"]: r["grader"] for r in MA.read_csv(B.assignments_dir(work) / "assignments_pass1.csv")}
    for header, _ in build.batches:
        grade_batch(work, 1, header["batch_id"], lambda unit, rec: olverate_row(unit, rec))
    V.validate_pass(1, work)
    result = MA.make_pass2(work, MA.grader_names(3), 300)
    tasks = MA.read_csv(B.assignments_dir(work) / "tasks_pass2.csv")
    assert result["records_sent_to_a_second_grader"] == len(tasks) > 0
    assert {t["reason"] for t in tasks} == {"level"}
    records_with_olverate = {(h["batch_id"], u["gene"], u["form"], r["id"]) for h, us in build.batches for u in us for r in u["records"] if "olverate" in S.record_text(r).lower()}
    assert {(t["first_batch"], t["gene"], t["form"], t["record_id"]) for t in tasks} == records_with_olverate
    for t in tasks:
        assert t["second_grader"] != t["first_grader"] == first[t["first_batch"]] and t["grader"] == t["second_grader"]
    for batch_file in B.packets_dir(2, work).glob("P2-*.jsonl.gz"):
        header, units = S.read_batch(batch_file)
        assert header["pass"] == 2
        for unit in units:
            for rec in unit["records"]:
                assert "review" not in rec and set(rec) == {"id", "source", "year", "journal", "types", "fields"}
        text = batch_file.with_suffix("").with_suffix(".txt").read_text(encoding="utf-8")
        assert "SET A" not in text and "EARLIER" not in text and "e_level" not in text
    assignments = MA.read_csv(B.assignments_dir(work) / "assignments_pass2.csv")
    assert all(a["grader"] != a["first_grader"] for a in assignments) and {a["batch_id"] for a in assignments} == {t["batch_id"] for t in tasks}
    again = MA.make_pass2(work, MA.grader_names(3), 300)
    assert again == result, "the same first-pass outputs give the same assignments"


def test_three_passes_end_to_end_with_a_disagreement_for_a_third_grader(work):
    build, _ = three_pass_world(work)
    for header, _ in build.batches:
        grade_batch(work, 1, header["batch_id"], lambda unit, rec: olverate_row(unit, rec))
    V.validate_pass(1, work)
    MA.make_pass2(work, MA.grader_names(3), 300)
    tasks2 = MA.read_csv(B.assignments_dir(work) / "tasks_pass2.csv")
    keys = sorted((t["gene"], t["form"], t["record_id"]) for t in tasks2)
    assert len(keys) >= 2
    # the second grader agrees on the first record, gives another level on the second and finds nothing on the others
    disagree = {keys[1]}

    def second(unit, rec):
        key = (unit["gene"], unit["form"], rec["id"])
        if key == keys[0]:
            return olverate_row(unit, rec)
        if key in disagree:
            return olverate_row(unit, rec, design="patient cells or disease model", outcome="cellular", n=None)
        return []
    for batch_file in sorted(B.packets_dir(2, work).glob("P2-*.jsonl.gz")):
        grade_batch(work, 2, batch_file.name[: -len(".jsonl.gz")], second)
    V.validate_pass(2, work)
    result = MA.make_pass3(work, MA.grader_names(3), 300)
    chosen = MA.read_csv(B.assignments_dir(work) / "tasks_pass3.csv")
    chosen_keys = {(t["gene"], t["form"], t["record_id"]) for t in chosen}
    assert keys[0] not in chosen_keys and keys[1] in chosen_keys and len(chosen_keys) == len(keys) - 1
    assert result["records_with_a_disagreement"] == len(chosen) and result["records_waiting_for_the_second_grader"] == 0
    by_key = {(t["gene"], t["form"], t["record_id"]): t for t in chosen}
    assert by_key[keys[1]]["reason"] == "e_level"
    assert any(t["reason"] == "interventions" for t in chosen)
    for t in chosen:
        assert t["grader"] not in (t["first_grader"], t["second_grader"]) and t["first_grader"] != t["second_grader"]
    seen = 0
    for batch_file in sorted(B.packets_dir(3, work).glob("P3-*.jsonl.gz")):
        header, units = S.read_batch(batch_file)
        assert header["pass"] == 3
        text = batch_file.with_suffix("").with_suffix(".txt").read_text(encoding="utf-8")
        assert "SET A:" in text and "SET B:" in text and "batch" not in text.lower().replace("batch p3", "").replace("end of batch", "")
        for unit in units:
            for rec in unit["records"]:
                seen += 1
                assert set(rec["review"]) == {"A", "B"}
                for row in rec["review"]["A"] + rec["review"]["B"]:
                    assert set(row) == set(S.REVIEW_FIELDS), "no grader, no batch and no verdict of the checks"
    assert seen == len(chosen)
    # both sets are there, in an order that is fixed by the record and not by the grader
    again = MA.make_pass3(work, MA.grader_names(3), 300)
    assert again == result


def test_a_third_grader_needs_a_third_person(work):
    with pytest.raises(SystemExit, match="use at least 3 graders"):
        MA.choose_grader(Counter(), ["G1", "G2"], {"G1", "G2"})
    assert MA.choose_grader(Counter({"G1": 5, "G2": 1}), ["G1", "G2", "G3"], {"G3"}) == "G2"


def test_a_step_stops_with_a_message_when_the_step_before_has_not_been_run(work):
    for call, message in ((lambda: MA.make_pass2(work, MA.grader_names(3), 300), "run make_assignments_v5.py --pass 1 first"),
                          (lambda: MA.make_pass3(work, MA.grader_names(3), 300), "run make_assignments_v5.py --pass 2 first"),
                          (lambda: MA.make_pass1(work, MA.grader_names(3)), "run build_packets_v5.py first"),
                          (lambda: V.validate_pass(1, work), "no batch of pass 1"),
                          (lambda: CAL.main([]), "run validate_grades_v5.py --pass 1 first")):
        with pytest.raises(SystemExit, match=message):
            call()
    build, _ = three_pass_world(work)
    with pytest.raises(SystemExit, match="run validate_grades_v5.py --pass 1 first"):
        MA.make_pass2(work, MA.grader_names(3), 300)
    assert len(build.batches) >= 3


def test_packets_that_graders_have_started_on_are_never_rewritten_with_other_content(work):
    build, data = build_synthetic(work, budget=300)
    committed_dir = work / "committed"
    B.write_all(build, work, committed_dir)
    before = {p.name: p.read_bytes() for p in B.packets_dir(1, work).iterdir()}
    B.write_all(build, work, committed_dir)                                   # the same bytes: allowed, with or without grades
    grade_batch(work, 1, build.batches[0][0]["batch_id"], lambda unit, rec: [])
    B.write_all(build, work, committed_dir)
    other = B.build_all(work, tables=data["tables"], pairs=data["pairs"], v3_folder=data["v3_folder"], budget=100000)
    assert other.files != build.files
    with pytest.raises(SystemExit, match="have been started and the packets would change"):
        B.write_all(other, work, committed_dir)
    assert {p.name: p.read_bytes() for p in B.packets_dir(1, work).iterdir()} == before, "nothing was written"
    B.write_all(other, work, committed_dir, force=True)
    assert {p.name for p in B.packets_dir(1, work).iterdir()} == set(other.files)
    # the assignment of pass 1 is kept too once graders have started
    assert len(MA.pass1_batches(work)) >= 2
    MA.make_pass1(work, MA.grader_names(1))
    MA.make_pass1(work, MA.grader_names(1))                                      # the same assignment: allowed
    with pytest.raises(SystemExit, match="assignment would change"):
        MA.make_pass1(work, MA.grader_names(2))
    MA.make_pass1(work, MA.grader_names(2), force=True)
    # the same for the batches of pass 2
    second = work / "second"
    build, _ = three_pass_world(second)
    for header, _ in build.batches:
        grade_batch(second, 1, header["batch_id"], lambda unit, rec: olverate_row(unit, rec))
    V.validate_pass(1, second)
    result = MA.make_pass2(second, MA.grader_names(3), 300)
    assert result["batches"] > 0
    batch_id = sorted(p.name for p in B.packets_dir(2, second).glob("P2-*.txt"))[0][: -len(".txt")]
    grade_batch(second, 2, batch_id, lambda unit, rec: [])
    assert MA.make_pass2(second, MA.grader_names(3), 300) == result, "the same first-pass outputs give the same batches, which is allowed"
    for header, _ in build.batches:                                           # the first grader changes their rows: the records that go on are other records
        grade_batch(second, 1, header["batch_id"], lambda unit, rec: [])
    V.validate_pass(1, second)
    with pytest.raises(SystemExit, match="have been started and the packets would change"):
        MA.make_pass2(second, MA.grader_names(3), 300)
    assert MA.make_pass2(second, MA.grader_names(3), 300, force=True)["batches"] == 0 and list(B.packets_dir(2, second).glob("P2-*")) == []


# ---------------------------------------------------------------------------------------------
# the calibration gate
# ---------------------------------------------------------------------------------------------
def gate_rows(positive_levels: list[str], nonsense_levels: list[str]) -> list[dict]:
    rows = []
    for pair, level in zip([p for p in CAL.CALIBRATION_PAIRS if p["role"] == "positive"], positive_levels, strict=True):
        if level != "E0":
            rows.append({"gene": pair["gene"], "form": pair["form"], "record_id": "PMID:1", "intervention": pair["intervention"], "e_level_final": level})
    for pair, level in zip([p for p in CAL.CALIBRATION_PAIRS if p["role"] == "nonsense"], nonsense_levels, strict=True):
        if level != "E0":
            rows.append({"gene": pair["gene"], "form": pair["form"], "record_id": "PMID:2", "intervention": pair["intervention"], "e_level_final": level})
    return rows


def test_the_calibration_pairs_are_the_sixteen_pairs_of_version_3():
    pairs = CAL.CALIBRATION_PAIRS
    assert len(pairs) == 16 and len({p["pair_id"] for p in pairs}) == 16
    assert sum(p["role"] == "positive" for p in pairs) == 8 and sum(p["role"] == "nonsense" for p in pairs) == 8
    assert all(p["needed_record"].startswith("PMID:") for p in pairs if p["role"] == "positive") and all(p["needed_record"] == "" for p in pairs if p["role"] == "nonsense")
    assert [p["gene"] for p in pairs if p["gene"] == "TMEM165"] == ["TMEM165", "TMEM165"]
    summary = pd.read_csv(HARVEST / "harvest_summary_v5.csv", dtype=str, keep_default_na=False)
    forms = set(zip(summary["gene"], summary["form"], strict=True))
    assert all((p["gene"], p["form"]) in forms for p in pairs), "every pair is a gene and form of the harvest"
    assert (CAL.GATE_POSITIVES_REQUIRED, CAL.GATE_POSITIVE_LEVEL, CAL.GATE_NONSENSE_REQUIRED, CAL.GATE_NONSENSE_LEVEL) == (6, "E4", 7, "E1")


def test_the_gate_is_at_least_six_of_eight_positives_at_e4_and_seven_of_eight_nonsense_at_e1():
    good = ["E4", "E5", "E4", "E4", "E5", "E4", "E4", "E4"]
    none = ["E0"] * 8
    assert CAL.evaluate(gate_rows(good, none))["gate_passed"]
    assert CAL.evaluate(gate_rows(["E4", "E4", "E4", "E4", "E4", "E4", "E3", "E0"], none))["gate_passed"], "6 of 8 is enough"
    failed = CAL.evaluate(gate_rows(["E4", "E4", "E4", "E4", "E4", "E3", "E3", "E0"], none))
    assert not failed["gate_passed"] and failed["positives_at_E4_or_higher"] == 5 and "unreliable" in failed["verdict"]
    assert CAL.evaluate(gate_rows(good, ["E1", "E1", "E0", "E0", "E0", "E0", "E0", "E2"]))["gate_passed"], "7 of 8 is enough, and E1 is not an error"
    failed = CAL.evaluate(gate_rows(good, ["E1", "E2", "E0", "E0", "E0", "E0", "E0", "E3"]))
    assert not failed["gate_passed"] and failed["nonsense_at_E1_or_lower"] == 6
    assert CAL.evaluate([])["positives_at_E4_or_higher"] == 0 and CAL.evaluate([])["nonsense_at_E1_or_lower"] == 8 and not CAL.evaluate([])["gate_passed"]


def test_a_pair_has_the_level_of_its_strongest_row_of_the_gene_that_names_the_compound():
    pair = next(p for p in CAL.CALIBRATION_PAIRS if p["pair_id"] == "Q0253")
    base = {"gene": "TMEM165", "form": "TMEM165-CDG", "record_id": "PMID:1", "intervention": "oral Mn2+", "e_level_final": "E3"}
    rows = [base, dict(base, intervention="manganese sulfate; MnSO4", e_level_final="E4", record_id="PMID:2"), dict(base, intervention="D-galactose", e_level_final="E5"),
            dict(base, gene="PGM1", form="PGM1-CDG", intervention="manganese", e_level_final="E5"), dict(base, intervention="manganism", e_level_final="E5")]
    matched = CAL.pair_rows(pair, rows)
    assert [r["record_id"] for r in matched] == ["PMID:1", "PMID:2"] and CAL.pair_level(matched) == "E4"
    other = next(p for p in CAL.CALIBRATION_PAIRS if p["pair_id"] == "Q0306")
    assert CAL.pair_level(CAL.pair_rows(other, rows)) == "E5", "the same gene with another compound is another pair"
    assert CAL.pair_level([]) == "E0"
    result = CAL.evaluate(rows)
    by = {p["pair_id"]: p for p in result["pairs"]}
    assert by["Q0253"]["level"] == "E4" and by["Q0253"]["best_records"] == ["PMID:2"] and by["Q0306"]["level"] == "E5" and by["Q0273"]["level"] == "E0"


def test_a_demoted_row_counts_at_its_final_level():
    rows = gate_rows(["E4"] * 8, ["E0"] * 8)
    rows[0]["e_level_final"] = "E1"
    result = CAL.evaluate(rows)
    assert result["positives_at_E4_or_higher"] == 7 and result["pairs"][0]["level"] == "E1"


def test_the_diagnostics_say_what_was_graded_and_which_nonsense_pair_could_not_be_tested():
    status = [{"gene": "SLC35A2", "form": "SLC35A2-CDG", "record_id": "PMID:42927181", "reviewed": "True"}, {"gene": "COG2", "form": "COG2-CDG", "record_id": "PMID:5", "reviewed": "True"},
              {"gene": "PGM1", "form": "PGM1-CDG", "record_id": "PMID:38968673", "reviewed": "False"}]
    result = CAL.evaluate([], status)
    by = {p["pair_id"]: p for p in result["pairs"]}
    assert by["Q0043"]["needed_record_reviewed"] is True and by["Q0273"]["needed_record_reviewed"] is False and by["Q0043"]["records_reviewed_for_the_gene"] == 1
    assert by["Q0145"]["untested"] is True and by["Q0013"]["untested"] is False and result["nonsense_pairs_with_no_graded_record"] == 7
    assert "no record of this gene was graded" in CAL.format_report(result)
    assert CAL.evaluate([])["pairs"][0]["records_reviewed_for_the_gene"] is None


def test_the_gate_is_run_from_the_validated_first_pass_rows(work, capsys):
    folder = B.validated_dir(work)
    rows = gate_rows(["E4"] * 8, ["E0"] * 8)
    B.write_bytes(folder / "rows_pass1.jsonl.gz", B.gzip_lines(rows))
    assert CAL.main([]) == 0
    out = capsys.readouterr().out
    assert "positive pairs at E4 or higher: 8 of 8" in out and "gate passed" in out
    assert json.loads((folder / "calibration_gate_pass1.json").read_text(encoding="utf-8"))["gate_passed"] is True
    B.write_bytes(folder / "rows_pass1.jsonl.gz", B.gzip_lines(gate_rows(["E3"] * 8, ["E0"] * 8)))
    assert CAL.main([]) == 2 and "unreliable" in capsys.readouterr().out


# ---------------------------------------------------------------------------------------------
# what is committed, and the real harvest
# ---------------------------------------------------------------------------------------------
def committed(name: str) -> pd.DataFrame:
    return pd.read_csv(GRADING / name, dtype=str, keep_default_na=False)


def test_the_committed_summary_of_the_packets_is_consistent():
    summary = committed("packets_summary_v5.csv")
    assert list(summary.columns) == B.SUMMARY_COLUMNS
    assert list(summary["batch_id"]) == [f"P1-{i:04d}" for i in range(1, len(summary) + 1)] and set(summary["pass"]) == {"1"}
    assert all(re.fullmatch(r"[0-9a-f]{64}", h) for h in list(summary["sha256_jsonl_gz"]) + list(summary["sha256_txt"])) and summary["sha256_txt"].is_unique
    tokens = summary["approx_tokens"].astype(int)
    assert tokens.max() <= B.BATCH_TOKENS * 1.1 and (tokens >= B.BATCH_TOKENS * 0.4).sum() >= len(tokens) - 2, "about even batches; the separate batch and the last one can be smaller"
    selection = committed("selection_summary_v5.csv").set_index("step")
    n = lambda step: int(selection.loc[step, "n_rows"])    # noqa: E731
    assert summary["n_records"].astype(int).sum() == n("selected") - n("calibration_batch_overlap") + n("calibration_batch")
    assert n("index_all") == n("names_fail") + n("names_ok") == 6244 and n("names_ok") == n("selected") + n("ungraded_no_rule")
    assert set(selection.index) >= {"index_all", "names_fail", "names_ok", "rule_trial", "rule_type", "rule_library_name", "rule_top10", "selected", "ungraded_no_rule", "forced_for_calibration",
                                    "calibration_batch", "calibration_batch_overlap", "selection_table_sha256"}
    assert re.fullmatch(r"[0-9a-f]{64}", selection.loc["selection_table_sha256", "description"])
    for name in ("packets_summary_v5.csv", "selection_summary_v5.csv"):
        assert (GRADING / name).stat().st_size < io_limit()


def io_limit() -> int:
    return B.io_v5.MAX_COMMITTED_BYTES


@needs_harvest
def test_the_committed_tables_are_what_a_fresh_build_from_the_stored_harvest_gives():
    build = B.build_all()
    assert build.summary.astype(str).equals(committed("packets_summary_v5.csv")), "packets_summary_v5.csv is stale: run build_packets_v5.py"
    assert build.selection_summary.astype(str).equals(committed("selection_summary_v5.csv")), "selection_summary_v5.csv is stale: run build_packets_v5.py"
    assert build.selection_summary.set_index("step").loc["forced_for_calibration", "n_rows"] == 0
    sel = build.selection
    assert sel[sel["origin"] == "harvest"].shape[0] == 6244 and (sel["selected"] | (sel["not_selected_reason"] != "")).all()
    # the flags that need no text are those of the committed index and mentions
    index = pd.read_csv(HARVEST / "harvest_index_v5.csv.gz", dtype=str, keep_default_na=False)
    mentions = pd.read_csv(HARVEST / "harvest_mentions_v5.csv.gz", dtype=str, keep_default_na=False)
    harvest = sel[sel["origin"] == "harvest"].sort_values(["gene", "form", "source", "rank"], kind="stable")
    mention_keys = set(zip(mentions["source"], mentions["record_id"], strict=True))
    assert harvest["has_library_name"].sum() == sum(((r.source, r.record_id) in mention_keys) for r in index.itertuples())
    assert harvest["in_top10"].sum() == sum(1 for r in index.itertuples() if r.source == "pubmed" and int(r.rank) <= B.TOP_RANK)
    assert harvest["is_trial"].sum() == (index["source"] == "clinicaltrials").sum()


@needs_harvest
def test_the_calibration_pairs_are_graded_in_the_packets_or_in_the_separate_batch():
    build = B.build_all()
    placed = {(u["gene"], u["form"], r["id"]) for _, units in build.batches for u in units for r in u["records"]}
    for pair in CAL.CALIBRATION_PAIRS:
        if pair["role"] == "positive":
            assert (pair["gene"], pair["form"], pair["needed_record"]) in placed, pair["pair_id"]
    report = {r["pair_id"]: r["held_and_graded"] for r in build.calibration_report}
    assert report["Q0043"] is False and report["Q0273"] is False and sum(report.values()) == 6, "the harvest holds the needed record of 6 of the 8 positive pairs"
    assert build.selection_summary.set_index("step").loc["calibration_batch", "n_units"] == 2
    # a nonsense pair has the records of its gene in the packets, except OSTC, for which the harvest has no record
    graded_units = {(g, f) for g, f, _ in placed}
    for pair in CAL.CALIBRATION_PAIRS:
        if pair["role"] == "nonsense":
            assert ((pair["gene"], pair["form"]) in graded_units) == (pair["gene"] != "OSTC"), pair["gene"]


@needs_harvest
def test_the_packets_of_the_work_folder_are_the_ones_of_the_committed_hashes():
    summary = committed("packets_summary_v5.csv")
    folder = B.packets_dir(1)
    if not folder.exists() or not (folder / "P1-0001.txt").exists():
        pytest.skip("the packets have not been built in the work folder")
    for row in summary.itertuples():
        assert hashlib.sha256((folder / f"{row.batch_id}.txt").read_bytes()).hexdigest() == row.sha256_txt, row.batch_id
        assert hashlib.sha256((folder / f"{row.batch_id}.jsonl.gz").read_bytes()).hexdigest() == row.sha256_jsonl_gz, row.batch_id
    assert len(list(folder.glob("P1-*.txt"))) == len(summary)


@needs_harvest
def test_every_record_of_a_real_batch_is_found_by_the_check_of_the_quote():
    """A passage that is copied from a real record is found, and a real record names the gene or its disorder (the rule of the selection)."""
    folder = B.packets_dir(1)
    if not (folder / "P1-0001.jsonl.gz").exists():
        pytest.skip("the packets have not been built in the work folder")
    header, units = S.read_batch(folder / "P1-0001.jsonl.gz")
    checked = 0
    for unit in units:
        for rec in unit["records"]:
            assert S.record_names_unit(rec, unit), (unit["gene"], rec["id"])
            text = rec["fields"][0][1]
            assert S.quote_match(" ".join(text.split()[:8]), rec) == "exact"
            checked += 1
    assert checked == header["n_records"]


# ---------------------------------------------------------------------------------------------
# house rules
# ---------------------------------------------------------------------------------------------
def test_the_new_files_follow_the_house_rules():
    for path in GRADING_FILES:
        assert path.exists(), path.name
        data = path.read_bytes()
        text = data.decode("utf-8")
        assert EM_DASH not in text, f"{path.name} has an em dash"
        assert text.isascii(), f"{path.name} has a character that is not ASCII: write a Unicode character as an escape in code and avoid it in text"
        assert "\r" not in text, f"{path.name} has a carriage return"
        assert not any(marker in text for marker in MACHINE_PATH_MARKERS), f"{path.name} has a machine path"
        assert len(data) < io_limit(), f"{path.name} is too large to commit"
        if path.suffix == ".py" and path.parent == GRADING:
            assert path.stem.endswith("_v5"), "module names end in _v5"
    notes = NOTES.read_text(encoding="utf-8")
    assert "This work is for non-commercial research use only." in notes
    assert sorted(p.name for p in GRADING.iterdir() if p.is_file()) == sorted(p.name for p in GRADING_FILES if p.parent == GRADING)


def test_the_notes_follow_the_house_style():
    text = NOTES.read_text(encoding="utf-8")
    in_code = False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code or not line.strip() or line.lstrip().startswith(("|", "#")):
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"


def test_the_numbers_of_the_notes_are_those_of_the_committed_tables():
    """The table of the notes repeats the committed selection summary and the summary of the batches, so a change of the rule changes the notes in the same commit."""
    text = NOTES.read_text(encoding="utf-8")
    selection = committed("selection_summary_v5.csv").set_index("step")
    found = 0
    for match in re.finditer(r"^\| `(\w+)` \| [^|]+ \| (\d+) \| (\d+) \| (\d+) \| (\d+) \| (\d+) \|$", text, flags=re.M):
        step, rows, records, units, genes, tokens = match.groups()
        found += 1
        assert [int(selection.loc[step, c]) for c in ("n_rows", "n_records", "n_units", "n_genes", "approx_tokens")] == [int(rows), int(records), int(units), int(genes), int(tokens)], step
    assert found >= 10
    summary = committed("packets_summary_v5.csv")
    tokens = summary["approx_tokens"].astype(int)
    records = summary["n_records"].astype(int)
    expected = f"{len(summary)} batches"
    assert expected in text and f"{records.sum()} (unit, record) pairs" in text
    assert f"median {int(records.median())} records" in text and f"median {int(tokens.median())} tokens" in text


FORBIDDEN_IN_CODE = ("cdg_predictions", "truth_set", "proposals_v5", "motivated_by_truth", "stack_v5", "sealed_c", "key_and_plan", "litcheck_key", "l_drug_approved", "l_nutr_clean", "rules_v5",
                     "curated_set", "ranker")


def test_the_code_reads_no_lead_no_prediction_no_curated_row_and_no_library():
    for name in ("schema_v5.py", "build_packets_v5.py", "validate_grades_v5.py", "make_assignments_v5.py", "calibration_gate_v5.py"):
        source = (GRADING / name).read_text(encoding="utf-8").lower()
        for needle in FORBIDDEN_IN_CODE:
            assert needle not in source, (name, needle)
    reads = re.findall(r'read_table\("([^"]+)"\)', (GRADING / "build_packets_v5.py").read_text(encoding="utf-8"))
    assert sorted(reads) == ["harvest_index_v5.csv.gz", "harvest_mentions_v5.csv.gz", "harvest_summary_v5.csv", "term_tables_v5.csv"], "the committed tables of the harvest, and nothing else"
    build_source = (GRADING / "build_packets_v5.py").read_text(encoding="utf-8")
    assert build_source.count("paths_v5.V3") == 1 and "litcheck" in build_source and "retrieval" in build_source, "version 3 is read only for the records of the pairs that need the separate batch"


def test_nothing_in_a_packet_comes_from_outside_the_harvest_and_the_calibration_store():
    build_source = (GRADING / "build_packets_v5.py").read_text(encoding="utf-8")
    assert "import requests" not in build_source and "urllib" not in build_source and "socket" not in build_source
    for name in ("schema_v5.py", "validate_grades_v5.py", "make_assignments_v5.py", "calibration_gate_v5.py"):
        source = (GRADING / name).read_text(encoding="utf-8")
        assert "import requests" not in source and "urllib" not in source and "socket" not in source, name



# ---------------------------------------------------------------------------------------------------------------------------------- the kit of a grader
import make_kits_v5 as KIT  # noqa: E402


def fake_packets(work: Path, pass_no: int = 1, batch: str = "P1-0001") -> None:
    folder = work / "grading" / "packets" / f"pass{pass_no}"
    folder.mkdir(parents=True)
    (folder / f"{batch}.txt").write_text("BATCH x\nUNITS: 0; RECORDS: 0\n", encoding="utf-8")
    with gzip.open(folder / f"{batch}.jsonl.gz", "wt", encoding="utf-8") as handle:
        handle.write("{}\n")


def test_a_kit_holds_exactly_five_files_that_are_the_files_of_the_repository_and_the_packet(tmp_path):
    fake_packets(tmp_path)
    folder = KIT.make_kit(1, "P1-0001", tmp_path)
    assert sorted(p.name for p in folder.iterdir()) == sorted(["GRADER_BRIEF_V5.md", "schema_v5.py", "validate_grades_v5.py", "P1-0001.txt", "P1-0001.jsonl.gz"])
    assert KIT.check_kit(1, "P1-0001", tmp_path) == []
    assert (folder / "GRADER_BRIEF_V5.md").read_bytes() == BRIEF.read_bytes()
    assert KIT.output_file(1, "P1-0001", tmp_path).parent.is_dir() and not KIT.output_file(1, "P1-0001", tmp_path).exists(), "the output folder exists and the output does not"
    KIT.make_kit(1, "P1-0001", tmp_path)   # a second run changes nothing
    assert KIT.check_kit(1, "P1-0001", tmp_path) == []


def test_a_kit_that_was_changed_or_has_an_extra_file_is_reported(tmp_path):
    fake_packets(tmp_path)
    folder = KIT.make_kit(1, "P1-0001", tmp_path)
    (folder / "notes.txt").write_text("x", encoding="utf-8")
    brief = folder / "GRADER_BRIEF_V5.md"
    brief.chmod(0o644)
    brief.write_text("changed", encoding="utf-8")
    problems = KIT.check_kit(1, "P1-0001", tmp_path)
    assert "extra: notes.txt" in problems and "changed: GRADER_BRIEF_V5.md" in problems and "writable: GRADER_BRIEF_V5.md" in problems
    assert KIT.check_kit(1, "P1-0002", tmp_path) == ["no kit for P1-0002"]
    assert KIT.main(["--pass", "1", "--check", "--work", str(tmp_path)]) == 1


def test_a_missing_packet_stops_the_kit(tmp_path):
    (tmp_path / "grading" / "packets" / "pass1").mkdir(parents=True)
    with pytest.raises(FileNotFoundError):
        KIT.make_kit(1, "P1-0009", tmp_path)


def test_no_file_of_a_kit_names_a_calibration_pair_a_gene_of_one_or_a_lead():
    texts = {name: (GRADING / name).read_text(encoding="utf-8") for name in KIT.SHARED_FILES}
    for pair in CAL.CALIBRATION_PAIRS:
        for name, text in texts.items():
            assert pair["pair_id"] not in text, (name, pair["pair_id"])
            assert not re.search(rf"(?<![A-Za-z0-9]){re.escape(pair['gene'])}(?![A-Za-z0-9])", text), (name, pair["gene"])
    for name, text in texts.items():
        assert not any(marker in text for marker in MACHINE_PATH_MARKERS), name
        assert EM_DASH not in text, name
    assert "calibration" not in texts["GRADER_BRIEF_V5.md"].lower() and "truth_set" not in texts["GRADER_BRIEF_V5.md"]
