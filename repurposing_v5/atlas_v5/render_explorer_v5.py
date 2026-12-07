#!/usr/bin/env python3
"""Render the explorer page of version 5 from the five tables of `TABLES_SPEC_V5.md`.

The page is one offline file: no script, font, image or style sheet is loaded from outside, the data are injected as JSON, and links leave the page only to
PubMed, a DOI resolver or ClinicalTrials.gov (a fixed allowlist, `ALLOWED_HOSTS`); an identifier that does not match its pattern is shown as text.
The page reads every number from the data it is given. The renderer checks the data first and stops with a clear message when a column is missing or unknown,
when a value is not one of the words of the spec, or when the tables disagree with each other (counts, forms, cited sources, order of a list).

usage (repository root):
    repurposing_v5/.venv/bin/python -I repurposing_v5/atlas_v5/render_explorer_v5.py [--tables DIR] [--scorecard FILE] [--out DIR] [--site-links] [--no-copy-tables]

--tables       folder with the five tables under the file names of the spec (default: the synthetic fixture folder, which carries a marker file)
--scorecard    the scorecard if it is not `<tables>/cdg_v5_method_scorecard.csv`
--out          folder for `CDG_v5_treatment_hypothesis_explorer.html` and a byte-exact copy of the five tables, so that the download links work
               (default: `explorer_v5` in the work folder; the renderer never writes into `standalone_reports/` unless that folder is named here)
--site-links   add the links to the landing page and the progression page of the site (use when rendering into `standalone_reports/`)

Plugging the real tables in: build the five tables under the file names below, run the command with `--tables` pointing at them and `--out` at the folder that is served.
A folder without the fixture marker (`fixture_v5.json`) is real data: the page carries no fixture banner, the reserved fake identifiers of the fixture are shown as text,
and the renderer refuses a table that still holds fixture rows. The bytes are deterministic; `SOURCE_DATE_EPOCH` sets the build date that the page shows.
To check the layout and the behaviour of a built page in the installed Chrome (1440 px and 390 px, light and dark, every view, every link):
    node repurposing_v5/atlas_v5/qa/check_pages_v5.mjs --page <out>/CDG_v5_treatment_hypothesis_explorer.html
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import io
import json
import math
import os
import re
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared"))
import ordering_v5 as ordering  # noqa: E402
import paths_v5  # noqa: E402

FIXTURES = HERE / "fixtures"
FIXTURE_MARKER = "fixture_v5.json"
TEMPLATE = HERE / "explorer_v5_template.html"
FONTS_CSS = REPO / "repurposing_v3" / "atlas" / "assets" / "fonts_embed.css"
OUTPUT_NAME = "CDG_v5_treatment_hypothesis_explorer.html"
FINDINGS_FILE = HERE.parent / "benchmark" / "results" / "side_analyses" / "findings_v5.json"   # the numbers of the side analyses of block D, written by `benchmark/side_analyses_v5.py`
LITERATURE_DIR = HERE.parent / "benchmark" / "results" / "cdg_literature"      # the tables of the CDG literature test, written by `benchmark/cdg_literature_test_v5.py`
LITERATURE_REPORT = HERE.parent / "benchmark" / "results" / "CDG_LITERATURE_TEST_V5.md"      # its report, which holds the counts of the matching of evidence to leads
EM_DASH = chr(0x2014)

N_GENES = 198
HYPOTHESIS = "A hypothesis for laboratory testing, not a recommendation."
NON_COMMERCIAL = "This work is for non-commercial research use only."
TRACK_RECORD_LIMIT = "not the chance that this lead works in CDG"
DONOR_NOTE_PHRASES = ("working protein", "no test on other diseases")
COULD_NOT_BE_BUILT = "block D could not be built"
MAX_QUOTE_WORDS = 25
MAX_PAGE_BYTES_WARNING = 4_500_000          # the hygiene check refuses a tracked file over 5 MB

# ---------------------------------------------------------------------------------------------------------------------------------- the contract: tables, columns, words

FILES = {
    "lists": "cdg_198_treatment_hypotheses_v5.csv",
    "avoid": "cdg_198_tried_or_avoid_v5.csv",
    "genes": "cdg_198_per_gene_summary_v5.csv",
    "scorecard": "cdg_v5_method_scorecard.csv",
    "sources": "cdg_v5_evidence_sources.csv",
}

COLUMNS = {
    "lists": ["gene", "disease_form", "inheritance", "cdg_status_of_gene", "group", "group_label", "rank_in_group", "intervention", "intervention_kind", "library_id",
              "approval_status", "evidence_level", "study_design", "direction", "outcome_kind", "number_treated", "variants_concerned", "scope", "evidence_records",
              "evidence_quote", "evidence_basis", "rule", "rule_family", "rule_track_record", "rule_tested", "k1_score", "donor_loading_note", "safety_grade",
              "safety_reasons", "safety_sentences", "organ_flags", "label_ids", "negative_note", "conflicting_evidence", "caveats", "hypothesis_statement"],
    "avoid": ["gene", "disease_form", "intervention", "library_id", "reason_type", "evidence_records", "evidence_quote", "note"],
    "genes": ["gene", "disease_forms", "cdg_status_of_gene", "n_group1", "n_group2", "n_group3", "n_symptom", "n_avoid", "first_group1", "first_group2", "first_group3",
              "status_statement"],
    "scorecard": ["track", "model", "block", "block_role", "covered", "top10_hits", "mean_percentile_rank", "reciprocal_rank", "verdict", "gene_shuffle_p", "power_class",
                  "registered_test_passed"],
    "sources": ["record_id", "record_type", "title", "year", "check_result", "rows_citing"],
}

VERDICTS = ("validated", "validated on the secondary endpoint (MRR against popularity)", "partly validated", "not validated", "inconclusive (power)")

ENUMS = {
    "lists": {
        "inheritance": ("recessive", "dominant", "somatic", "X-linked", "not resolved"),
        "group": ("1", "2", "3", "4"),
        "intervention_kind": ("approved drug", "investigational", "nutrient", "diet", "biologic", "gene or cell therapy", "combination"),
        "approval_status": ("approved for humans (ChEMBL phase 4)", "approved somewhere, not confirmed", "dietary supplement", "investigational", "not a medicine"),
        "evidence_level": ("E0", "E1", "E2", "E3", "E4", "E5"),
        "study_design": tuple(ordering.DESIGN_STRENGTH),
        "direction": ("benefit", "no benefit", "harm", "mixed", "not stated"),
        "outcome_kind": ("clinical", "biochemical", "cellular", "none"),
        "scope": ("aimed at the cause", "aimed at a symptom in genotyped patients", "general care"),
        "evidence_basis": ("graded literature", "curated record of version 3", "curated record of version 3, records not confirmed", "both"),
        "rule_family": ("supply", "reduce", "direct", "indirect", "donor loading"),
        "rule_tested": ("tested", "untested"),
        "safety_grade": ("S1", "S2", "S3", "S4"),
        "conflicting_evidence": ("True", "False"),
    },
    "avoid": {
        "reason_type": ("harm", "futility in a controlled trial", "documented mechanistic reason", "does not transfer between forms", "conflicting evidence"),
    },
    "scorecard": {
        "track": ("drug", "nutrient"),
        "block_role": ("training", "used before", "blind"),
        "power_class": ("confirmatory", "low power", "inconclusive (power)"),
        "registered_test_passed": ("True", "False"),
        "verdict": VERDICTS + (COULD_NOT_BE_BUILT,),
    },
    "sources": {
        "record_type": ("PMID", "NCT"),
        "check_result": ("checked", "title mismatch", "not found", "retracted", "not yet checked"),
    },
}

SYMPTOM_SCOPE = "aimed at a symptom in genotyped patients"
DEFAULT_GROUP_LABELS = {
    1: "Used in patients with this condition, aimed at its cause, with benefit reported and no typed negative evidence",
    2: "Worked in a laboratory model of this condition",
    3: "Predicted, by a rule above the bar or by donor loading of transporters",
    4: "Aimed at a symptom, reported in genotyped patients (kept apart, never mixed into the groups)",
}

# Numbers that the text of the page quotes from the protocol (they are rules and not results); a test finds each one in `benchmark/PROTOCOL_V5.md`.
PROTOCOL_FACTS = {
    "bar": 0.05, "tested_min_pairs": 20, "tested_min_clusters": 8, "shrinkage": 10,
    "generic_breadth": 100, "universe_genes": 20012,
    "confirmatory_covered": 40, "confirmatory_clusters": 25, "low_power_covered": 20,
    "registered_min_covered": 20, "registered_shuffle_p": 0.005, "registered_popularity_p": 0.025, "family_min_pairs": 30,
    "quote_words": MAX_QUOTE_WORDS, "title_similarity": 0.85,
}

# ---------------------------------------------------------------------------------------------------------------------------------- links: a fixed allowlist

ALLOWED_HOSTS = ("pubmed.ncbi.nlm.nih.gov", "doi.org", "clinicaltrials.gov")
FIXTURE_HOST = "fixture.invalid"            # reserved by RFC 2606: it can never resolve
PMID_RE = re.compile(r"[1-9][0-9]{0,8}")    # a real identifier has no leading zero, so PMID:00000001 is never turned into a link
NCT_RE = re.compile(r"NCT[0-9]{8}")
DOI_RE = re.compile(r"10\.[0-9]{4,9}/[-._;()/:A-Za-z0-9]+")
FIXTURE_ID_RE = re.compile(r"FX[0-9]{6}")   # the reserved fake pattern of the fixture; a link in fixture mode only


def parse_identifier(raw: str, fixture: bool = False) -> tuple[str, str] | None:
    """(type, identifier) of a record named in a table, or None when it does not match a pattern of the allowlist.

    Accepted forms: `PMID:123`, `NCT:NCT01234567`, `NCT:01234567`, `NCT01234567` and `DOI:10.1000/x`; the fixture pattern only when `fixture` is true.
    """
    text = raw.strip()
    kind, _, body = text.partition(":")
    kind, body = kind.strip().upper(), body.strip()
    if not _:
        if NCT_RE.fullmatch(text):
            return "NCT", text
        return None
    if kind == "PMID":
        if PMID_RE.fullmatch(body) or (fixture and FIXTURE_ID_RE.fullmatch(body)):
            return "PMID", body
    elif kind == "NCT":
        if NCT_RE.fullmatch(body):
            return "NCT", body
        if re.fullmatch(r"[0-9]{8}", body):
            return "NCT", "NCT" + body
        if fixture and FIXTURE_ID_RE.fullmatch(body):
            return "NCT", body
    elif kind == "DOI":
        if DOI_RE.fullmatch(body):
            return "DOI", body
    return None


def link_for(raw: str, fixture: bool = False) -> str | None:
    """The address that an identifier may link to, or None (the page then shows the identifier as text)."""
    parsed = parse_identifier(raw, fixture)
    if parsed is None:
        return None
    kind, ident = parsed
    if fixture and FIXTURE_ID_RE.fullmatch(ident):
        return f"https://{FIXTURE_HOST}/{kind.lower()}/{ident}"
    if kind == "PMID":
        return f"https://pubmed.ncbi.nlm.nih.gov/{ident}/"
    if kind == "NCT":
        return f"https://clinicaltrials.gov/study/{ident}"
    return f"https://doi.org/{ident}"


def split_list(text: str) -> list[str]:
    return [part.strip() for part in text.split(";") if part.strip()]


# ---------------------------------------------------------------------------------------------------------------------------------- plain words for the rules

RULE_WORDS = {
    "M1_humangem": "an approved drug that blocks an enzyme just before the broken step, in a map of human metabolism, to lower what piles up",
    "M1_reactome": "an approved drug that blocks an enzyme that shares a small pathway with the gene (from a pathway database)",
    "M2_humangem": "an approved drug that blocks a competing use of a precursor that the gene's pathway also needs",
    "M3_approved": "an approved drug that is the product, a cofactor or the carried molecule of the gene's reaction, or a vitamin that the enzyme needs",
    "M3_reactome": "an approved small molecule that takes part in a small pathway of the gene (from a pathway database)",
    "T1a": "an approved drug that acts on the gene's own protein in the direction that suits the disease (a stabiliser, an activator or an inhibitor)",
    "T1c": "a drug that binds the gene's protein reversibly in laboratory records, so it might act as a stabiliser (a chaperone idea)",
    "T1_mixed": "a drug that acts on the gene's own protein, for a gene whose disease mechanism is mixed or depends on the variant",
    "T1_unresolved": "a drug that acts on the gene's own protein, though it is not settled in which direction the disease works",
    "T2": "a drug that acts on a partner of the gene's protein in the same complex",
    "T3": "a drug that acts on a signalling step downstream of the gene",
    "S0": "an approved drug that blocks a known suppressor of the gene",
    "S1": "an approved drug that acts on a protein that was shown to interact with the gene's protein or to sit in its complex",
    "S3": "an approved drug that acts on a protein two interaction steps away from the gene's protein",
    "FA_lever": "an approved drug that blocks a reaction upstream of a metabolite that piles up when the gene is lost, in a computer model of metabolism (from version 3)",
    "FB_full": "a nutrient that, in a computer model of metabolism, restores everything that losing the gene blocks (from version 3)",
    "FB_partial": "a nutrient that, in a computer model of metabolism, restores part of what losing the gene blocks (from version 3)",
    "donor loading of a transporter": "gives the precursor of a sugar donor to a transporter that carries that donor",
}
COFACTOR_WORDS = {
    "cofactor_comment": "a protein database names the item as a cofactor of the gene's protein",
    "cosubstrate_cofactor": "the item is a cosubstrate or a cofactor of the gene's reaction",
    "binding_ligand": "the item binds the gene's protein",
    "transported_substance": "the item is a substance that the gene's transporter carries",
    "precursor_of_transported": "the item is the precursor of a substance that the gene's transporter carries",
    "activity_activator": "the item is known to activate the gene's enzyme",
    "ctd_increase": "a toxicogenomics database records that the item raises the gene's expression",
    "km": "disease-causing changes lie near the binding site of the item, so more of the item might help a weakened enzyme",
    "pathway": "the item is a cofactor of the gene's pathway",
    "keyword": "a protein database names the item in a keyword of the gene's protein",
    "product": "the item is a product of the gene's reaction",
    "substrate": "the item is a substrate of the gene's reaction",
    "pathway_product": "the item is a product of a reaction downstream in the gene's pathway",
    "transported": "the item is carried by the gene's protein",
    "pathway_substrate": "the item is a substrate of a reaction in the gene's pathway",
}
COFACTOR_RULE_RE = re.compile(r"CF[KC]_(?P<kind>[a-z_]+?)_(?P<form>metal|organic)")


def rule_words(rule: str) -> str | None:
    """A plain-English reading of a rule, or None when the page has none (the page then shows the rule as it is written in the table)."""
    if rule in RULE_WORDS:
        return RULE_WORDS[rule]
    match = COFACTOR_RULE_RE.fullmatch(rule)
    if match and match["kind"] in COFACTOR_WORDS:
        return COFACTOR_WORDS[match["kind"]] + (" (a metal or trace element)" if match["form"] == "metal" else " (an organic item)")
    return None


# ---------------------------------------------------------------------------------------------------------------------------------- reading and checking the tables

class ContractError(Exception):
    """The tables do not follow the spec; the message lists the problems."""

    def __init__(self, problems: list[str]):
        self.problems = problems
        shown = problems[:40]
        extra = f"\n... and {len(problems) - len(shown)} more" if len(problems) > len(shown) else ""
        super().__init__(f"the tables do not follow TABLES_SPEC_V5.md ({len(problems)} problem{'s' if len(problems) != 1 else ''}):\n  " + "\n  ".join(shown) + extra)


class Table:
    def __init__(self, key: str, path: Path):
        self.key, self.path, self.name = key, path, path.name
        self.rows: list[dict[str, str]] = []
        self.lines: list[int] = []

    def where(self, i: int, column: str) -> str:
        return f"{self.name} line {self.lines[i]}, column '{column}'"


def read_table(key: str, path: Path, problems: list[str]) -> Table | None:
    table = Table(key, path)
    if not path.exists():
        problems.append(f"{path.name}: the file is missing from {path.parent}")
        return None
    try:
        text = path.read_bytes().decode("utf-8")
    except UnicodeDecodeError as err:
        problems.append(f"{path.name}: not valid UTF-8 ({err})")
        return None
    if text.startswith("\ufeff"):
        text = text[1:]
    reader = csv.reader(io.StringIO(text, newline=""))
    try:
        header = next(reader)
    except StopIteration:
        problems.append(f"{path.name}: the file is empty")
        return None
    expected = COLUMNS[key]
    duplicates = sorted({c for c in header if header.count(c) > 1})
    missing = [c for c in expected if c not in header]
    unknown = [c for c in header if c not in expected]
    if duplicates:
        problems.append(f"{path.name}: duplicate column(s) {', '.join(duplicates)}")
    if missing:
        problems.append(f"{path.name}: missing column(s) {', '.join(missing)}")
    if unknown:
        problems.append(f"{path.name}: unknown column(s) {', '.join(unknown)} (the spec lists: {', '.join(expected)})")
    if duplicates or missing or unknown:
        return None
    while True:
        start = reader.line_num + 1
        try:
            fields = next(reader)
        except StopIteration:
            break
        if not fields:
            continue
        if len(fields) != len(header):
            problems.append(f"{path.name} line {start}: {len(fields)} fields but the header has {len(header)}")
            continue
        table.rows.append(dict(zip(header, fields)))
        table.lines.append(start)
    return table


def _int(text: str) -> int | None:
    """A whole number. A count that a table writer has turned into a float on the way (`12.0`, which pandas does for a column with gaps) is still a whole number."""
    match = re.fullmatch(r"([0-9]+)(?:\.0+)?", text)
    return int(match.group(1)) if match else None


def _float(text: str) -> float | None:
    try:
        value = float(text)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def check_enum(problems: list[str], table: Table, i: int, column: str, allow_empty: bool = False) -> None:
    value = table.rows[i][column]
    allowed = ENUMS[table.key][column]
    if value == "" and allow_empty:
        return
    if value not in allowed:
        shown = "an empty value" if value == "" else f"'{value}'"
        problems.append(f"{table.where(i, column)}: {shown} is not one of: {', '.join(allowed)}")


def check_text(problems: list[str], table: Table, i: int, column: str, required: bool = True) -> None:
    if required and table.rows[i][column].strip() == "":
        problems.append(f"{table.where(i, column)}: a value is required")


def check_quote(problems: list[str], table: Table, i: int) -> None:
    words = len(table.rows[i]["evidence_quote"].split())
    if words > MAX_QUOTE_WORDS:
        problems.append(f"{table.where(i, 'evidence_quote')}: the quote has {words} words, at most {MAX_QUOTE_WORDS} are allowed")


def check_key_cells(problems: list[str], table: Table, columns: list[str]) -> None:
    for i, row in enumerate(table.rows):
        for column in columns:
            if row[column] != row[column].strip():
                problems.append(f"{table.where(i, column)}: leading or trailing space in '{row[column]}'")


def check_em_dashes(problems: list[str], table: Table, skip: tuple[str, ...] = ()) -> None:
    for i, row in enumerate(table.rows):
        for column, value in row.items():
            if EM_DASH in value and column not in skip:
                problems.append(f"{table.where(i, column)}: the text holds an em dash (use a plain hyphen)")


def leaves_main_list(row: dict) -> bool:
    """A predicted row of an excluded class (S4) or with the reason LEAVES_MAIN_LIST is not in the main list of its group (protocol section 10, safety rules section 10)."""
    return int(row["group"]) == 3 and (row["safety_grade"] == "S4" or "LEAVES_MAIN_LIST" in split_list(row["safety_reasons"]))


def validate_lists(table: Table, problems: list[str]) -> None:
    for i, r in enumerate(table.rows):
        for column in ("inheritance", "group", "intervention_kind", "approval_status", "safety_grade", "conflicting_evidence"):
            check_enum(problems, table, i, column)
        for column in ("gene", "disease_form", "cdg_status_of_gene", "group_label", "intervention", "library_id", "hypothesis_statement"):
            check_text(problems, table, i, column)
        check_quote(problems, table, i)
        if r["hypothesis_statement"] != HYPOTHESIS:
            problems.append(f"{table.where(i, 'hypothesis_statement')}: must be the constant sentence '{HYPOTHESIS}'")
        group = r["group"]
        rank = _int(r["rank_in_group"])
        if rank is None or rank < 1:
            problems.append(f"{table.where(i, 'rank_in_group')}: '{r['rank_in_group']}' is not a whole number from 1")
        if r["number_treated"] != "" and _int(r["number_treated"]) is None:
            problems.append(f"{table.where(i, 'number_treated')}: '{r['number_treated']}' is not a whole number")
        if r["k1_score"] != "" and _float(r["k1_score"]) is None:
            problems.append(f"{table.where(i, 'k1_score')}: '{r['k1_score']}' is not a number")
        if group in ("1", "2", "4"):
            for column in ("evidence_level", "study_design", "direction", "outcome_kind", "scope", "evidence_basis"):
                check_enum(problems, table, i, column)
            for column in ("rule", "rule_family", "rule_tested", "rule_track_record", "donor_loading_note"):
                if r[column] != "":
                    problems.append(f"{table.where(i, column)}: only a predicted row (group 3) has a rule, a track record or a donor loading note")
        if group == "4" and r["scope"] != SYMPTOM_SCOPE:
            problems.append(f"{table.where(i, 'scope')}: the symptom block (group 4) holds only rows with the scope '{SYMPTOM_SCOPE}'")
        if group in ("1", "2", "3") and r["scope"] == SYMPTOM_SCOPE:
            problems.append(f"{table.where(i, 'scope')}: a row aimed at a symptom belongs in the separate block (group 4), not in group {group}")
        if group == "3":
            if r["evidence_level"] != "":
                problems.append(f"{table.where(i, 'evidence_level')}: empty for group 3 (a predicted row has no evidence level)")
            for column in ("study_design", "direction", "outcome_kind", "scope", "evidence_basis"):
                check_enum(problems, table, i, column, allow_empty=True)
            for column in ("rule", "rule_family"):
                check_text(problems, table, i, column)
            check_enum(problems, table, i, "rule_family")
            check_enum(problems, table, i, "rule_tested", allow_empty=r["rule_family"] == "donor loading")
            if r["k1_score"] == "":
                problems.append(f"{table.where(i, 'k1_score')}: a predicted row needs the score that orders its group")
            if r["rule_family"] == "donor loading":
                note = r["donor_loading_note"].lower()
                if not all(phrase in note for phrase in DONOR_NOTE_PHRASES):
                    problems.append(f"{table.where(i, 'donor_loading_note')}: a donor loading row must say that it needs some working protein and that no test on other diseases supports it")
                if r["rule_track_record"] != "":
                    problems.append(f"{table.where(i, 'rule_track_record')}: donor loading has no record and this must be empty")
                if r["rule_tested"] == "tested":
                    problems.append(f"{table.where(i, 'rule_tested')}: donor loading has no test on other diseases, so it cannot be 'tested'")
            else:
                if r["rule_track_record"] == "":
                    problems.append(f"{table.where(i, 'rule_track_record')}: a predicted row needs the sentence about the past record of its rule")
                elif TRACK_RECORD_LIMIT not in r["rule_track_record"]:
                    problems.append(f"{table.where(i, 'rule_track_record')}: the sentence must say that this is '{TRACK_RECORD_LIMIT}'")
                if r["donor_loading_note"] != "":
                    problems.append(f"{table.where(i, 'donor_loading_note')}: only a donor loading row has this note")
        if r["safety_grade"] in ("S3", "S4") and (not split_list(r["safety_reasons"]) or r["safety_sentences"].strip() == ""):
            problems.append(f"{table.where(i, 'safety_reasons')}: grade {r['safety_grade']} is a caution and must name its reasons and carry their fixed sentences")
        if r["safety_grade"] == "S4" and group != "3":
            problems.append(f"{table.where(i, 'safety_grade')}: S4 applies to predicted rows (group 3) only; an evidence row of an excluded class is at least S3")
    check_key_cells(problems, table, ["gene", "disease_form", "intervention", "library_id"])
    check_em_dashes(problems, table)
    seen: dict[tuple[str, str, str], int] = {}
    for i, r in enumerate(table.rows):
        key = (r["gene"], r["disease_form"], r["intervention"])
        if key in seen:
            problems.append(f"{table.where(i, 'intervention')}: '{r['intervention']}' is listed twice for {r['gene']} {r['disease_form']} (first on line {table.lines[seen[key]]}); one row per gene, form and intervention")
        seen.setdefault(key, i)
    labels: dict[str, str] = {}
    for i, r in enumerate(table.rows):
        if r["group"] in ("1", "2", "3", "4") and r["group_label"] != "":
            first = labels.setdefault(r["group"], r["group_label"])
            if first != r["group_label"]:
                problems.append(f"{table.where(i, 'group_label')}: group {r['group']} has two labels ('{first}' and '{r['group_label']}')")
    inheritance: dict[tuple[str, str], str] = {}
    for i, r in enumerate(table.rows):
        first = inheritance.setdefault((r["gene"], r["disease_form"]), r["inheritance"])
        if first != r["inheritance"]:
            problems.append(f"{table.where(i, 'inheritance')}: {r['gene']} {r['disease_form']} has two inheritance values ('{first}' and '{r['inheritance']}')")
    # the order inside a group: the rank must run from 1 without gaps, and follow the evidence level and design (groups 1, 2, 4) or the safety grade (group 3)
    by_group: dict[tuple[str, str, str], list[int]] = defaultdict(list)
    for i, r in enumerate(table.rows):
        if r["group"] in ENUMS["lists"]["group"]:
            by_group[(r["gene"], r["disease_form"], r["group"])].append(i)
    for (gene, form, group), idx in sorted(by_group.items()):
        ranks = sorted(_int(table.rows[i]["rank_in_group"]) or 0 for i in idx)
        if ranks != list(range(1, len(idx) + 1)):
            problems.append(f"{table.name}: {gene} {form} group {group} has the ranks {ranks}; they must be 1 to {len(idx)} with no gap or repeat")
            continue
        ordered = sorted(idx, key=lambda i: _int(table.rows[i]["rank_in_group"]))
        keys = [_primary_order_key(table.rows[i]) for i in ordered]
        for a, b, ia, ib in zip(keys, keys[1:], ordered, ordered[1:]):
            if a > b:
                problems.append(f"{table.where(ib, 'rank_in_group')}: the order of {gene} {form} group {group} breaks the rule of the spec (evidence level and study design for groups 1, 2 and 4, safety grade for group 3): "
                                f"'{table.rows[ib]['intervention']}' is ranked after '{table.rows[ia]['intervention']}'")
                break


def _primary_order_key(row: dict) -> tuple:
    """The first parts of the sort key of `ordering_v5` (the score and the name break ties, and a rounded score in a file could make them differ, so they are not checked)."""
    level = row["evidence_level"][1:] if re.fullmatch(r"E[0-5]", row["evidence_level"]) else "0"
    keyed = {"group": row["group"], "evidence_level": level, "design": row["study_design"], "k1_score": 0, "name": row["intervention"], "safety_grade": row["safety_grade"]}
    return ordering.sort_key(keyed)[:2] if row["group"] in ("1", "2", "4") else ordering.sort_key(keyed)[:1]


def validate_avoid(table: Table, problems: list[str]) -> None:
    for i, r in enumerate(table.rows):
        check_enum(problems, table, i, "reason_type")
        for column in ("gene", "disease_form", "intervention", "library_id", "note"):
            check_text(problems, table, i, column)
        check_quote(problems, table, i)
    check_key_cells(problems, table, ["gene", "disease_form", "intervention", "library_id"])
    check_em_dashes(problems, table)
    seen: dict[tuple[str, str, str], int] = {}
    for i, r in enumerate(table.rows):
        key = (r["gene"], r["disease_form"], r["intervention"])
        if key in seen:
            problems.append(f"{table.where(i, 'intervention')}: '{r['intervention']}' is listed twice for {r['gene']} {r['disease_form']} (first on line {table.lines[seen[key]]})")
        seen.setdefault(key, i)


def validate_genes(table: Table, problems: list[str]) -> None:
    for i, r in enumerate(table.rows):
        for column in ("gene", "disease_forms", "cdg_status_of_gene", "status_statement"):
            check_text(problems, table, i, column)
        for column in ("n_group1", "n_group2", "n_group3", "n_symptom", "n_avoid"):
            if _int(r[column]) is None:
                problems.append(f"{table.where(i, column)}: '{r[column]}' is not a whole number")
    check_key_cells(problems, table, ["gene"])
    check_em_dashes(problems, table)
    genes = [r["gene"] for r in table.rows]
    if len(genes) != N_GENES:
        problems.append(f"{table.name}: {len(genes)} rows, the spec says one row per gene ({N_GENES} rows)")
    for gene in sorted({g for g in genes if genes.count(g) > 1}):
        problems.append(f"{table.name}: the gene {gene} is listed more than once")


def validate_scorecard(table: Table, problems: list[str]) -> None:
    for i, r in enumerate(table.rows):
        for column in ("track", "block_role", "verdict"):
            check_enum(problems, table, i, column)
        check_enum(problems, table, i, "power_class", allow_empty=True)
        check_enum(problems, table, i, "registered_test_passed", allow_empty=True)
        for column in ("model", "block"):
            check_text(problems, table, i, column)
        built = r["verdict"] != COULD_NOT_BE_BUILT
        for column in ("covered", "top10_hits"):
            if built and _int(r[column]) is None:
                problems.append(f"{table.where(i, column)}: '{r[column]}' is not a whole number")
        for column in ("mean_percentile_rank", "reciprocal_rank"):       # a scorer that covered no true treatment has no rank figure: the page then says "not given"
            value = _float(r[column])
            if r[column] != "" and (value is None or not 0 <= value <= 1):
                problems.append(f"{table.where(i, column)}: '{r[column]}' is not a number from 0 to 1")
        if r["gene_shuffle_p"] != "":
            value = _float(r["gene_shuffle_p"])
            if value is None or not 0 <= value <= 1:
                problems.append(f"{table.where(i, 'gene_shuffle_p')}: '{r['gene_shuffle_p']}' is not a p value from 0 to 1")
        if built and _int(r["covered"]) is not None and _int(r["top10_hits"]) is not None and _int(r["top10_hits"]) > _int(r["covered"]):
            problems.append(f"{table.where(i, 'top10_hits')}: more top-10 hits ({r['top10_hits']}) than covered pairs ({r['covered']})")
        if not built:
            if r["block_role"] != "blind":
                problems.append(f"{table.where(i, 'verdict')}: '{COULD_NOT_BE_BUILT}' can only describe the blind block")
            for column in ("covered", "top10_hits", "mean_percentile_rank", "reciprocal_rank", "gene_shuffle_p", "power_class", "registered_test_passed"):
                if r[column] != "":
                    problems.append(f"{table.where(i, column)}: must be empty when the verdict is '{COULD_NOT_BE_BUILT}'")
        if r["registered_test_passed"] != "" and r["block_role"] != "blind":
            problems.append(f"{table.where(i, 'registered_test_passed')}: the registered test is run on the blind block only")
    check_em_dashes(problems, table)


def validate_sources(table: Table, problems: list[str]) -> None:
    for i, r in enumerate(table.rows):
        check_enum(problems, table, i, "record_type")
        check_enum(problems, table, i, "check_result")
        check_text(problems, table, i, "record_id")
        if r["year"] != "" and not (_int(r["year"]) is not None and 1800 <= _int(r["year"]) <= 2099):
            problems.append(f"{table.where(i, 'year')}: '{r['year']}' is not a four-digit year")
        if _int(r["rows_citing"]) is None:
            problems.append(f"{table.where(i, 'rows_citing')}: '{r['rows_citing']}' is not a whole number")
    check_em_dashes(problems, table, skip=("title",))   # a title is as the record stores it; the page shows it without an em dash


VALIDATORS = {"lists": validate_lists, "avoid": validate_avoid, "genes": validate_genes, "scorecard": validate_scorecard, "sources": validate_sources}


class Tables:
    def __init__(self, folder: Path, tables: dict[str, Table], fixture: bool):
        self.folder, self.tables, self.fixture = folder, tables, fixture

    def __getitem__(self, key: str) -> Table:
        return self.tables[key]


def source_key(raw: str, fixture: bool) -> tuple[str, str] | None:
    return parse_identifier(raw, fixture)


def source_id_key(record_type: str, record_id: str, fixture: bool) -> tuple[str, str] | None:
    """The key of a row of the sources table: the identifier may be written bare (`123`) or with its type (`PMID:123`)."""
    text = record_id.strip()
    if ":" not in text and record_type == "PMID":
        text = "PMID:" + text
    elif ":" not in text and record_type == "NCT" and not text.startswith("NCT"):
        text = "NCT:" + text
    return parse_identifier(text, fixture)


def cross_check(tables: Tables, problems: list[str]) -> None:
    lists, avoid, genes, sources = tables["lists"], tables["avoid"], tables["genes"], tables["sources"]
    summary = {r["gene"]: r for r in genes.rows}
    forms: dict[str, list[str]] = {g: [f for f in re.split(r"\s*;\s*", r["disease_forms"]) if f] for g, r in summary.items()}
    for table in (lists, avoid):
        for i, r in enumerate(table.rows):
            gene = r["gene"]
            if gene not in summary:
                problems.append(f"{table.where(i, 'gene')}: '{gene}' is not one of the genes of {genes.name}")
                continue
            if r["disease_form"] not in forms[gene]:
                problems.append(f"{table.where(i, 'disease_form')}: '{r['disease_form']}' is not among the disease forms of {gene} in {genes.name} ({'; '.join(forms[gene])}); the forms are joined by ';'")
            if table is lists and r["cdg_status_of_gene"] != summary[gene]["cdg_status_of_gene"]:
                problems.append(f"{table.where(i, 'cdg_status_of_gene')}: '{r['cdg_status_of_gene']}' differs from '{summary[gene]['cdg_status_of_gene']}' in {genes.name}")
    count = {"1": Counter(), "2": Counter(), "3": Counter(), "3main": Counter(), "4": Counter()}
    for r in lists.rows:
        count[r["group"]][r["gene"]] += 1
        if r["group"] == "3" and not leaves_main_list(r):
            count["3main"][r["gene"]] += 1
    avoids = Counter(r["gene"] for r in avoid.rows)
    for i, r in enumerate(genes.rows):
        gene = r["gene"]
        for column, group in (("n_group1", "1"), ("n_group2", "2"), ("n_symptom", "4")):
            if _int(r[column]) is not None and _int(r[column]) != count[group][gene]:
                problems.append(f"{genes.where(i, column)}: {r[column]} but {lists.name} has {count[group][gene]} group {group} rows for {gene}")
        if _int(r["n_group3"]) is not None and _int(r["n_group3"]) not in (count["3"][gene], count["3main"][gene]):
            problems.append(f"{genes.where(i, 'n_group3')}: {r['n_group3']} but {lists.name} has {count['3main'][gene]} group 3 rows for {gene} in the main list ({count['3'][gene]} with the rows that left it)")
        if _int(r["n_avoid"]) is not None and _int(r["n_avoid"]) != avoids[gene]:
            problems.append(f"{genes.where(i, 'n_avoid')}: {r['n_avoid']} but {avoid.name} has {avoids[gene]} rows for {gene}")
        for column, group in (("first_group1", "1"), ("first_group2", "2"), ("first_group3", "3")):
            names = {x["intervention"] for x in lists.rows if x["gene"] == gene and x["group"] == group}
            if r[column] == "" and names and not (group == "3" and not count["3main"][gene]):
                problems.append(f"{genes.where(i, column)}: empty, but {gene} has group {group} rows")
            if r[column] != "" and r[column] not in names:
                problems.append(f"{genes.where(i, column)}: '{r[column]}' is not an intervention of group {group} of {gene} in {lists.name}")
    # the cited sources: every identifier that matches a pattern is in the sources table, and the count of citing rows is the count of rows of the two tables
    fixture = tables.fixture
    cited: Counter = Counter()
    for table in (lists, avoid):
        for r in table.rows:
            keys = {k for k in (source_key(token, fixture) for token in split_list(r["evidence_records"])) if k}
            cited.update(keys)
    listed: dict[tuple[str, str], int] = {}
    for i, r in enumerate(sources.rows):
        key = source_id_key(r["record_type"], r["record_id"], fixture)
        if key is None:
            problems.append(f"{sources.where(i, 'record_id')}: '{r['record_id']}' does not match the pattern of a {r['record_type']} identifier")
            continue
        if key in listed:
            problems.append(f"{sources.where(i, 'record_id')}: '{r['record_id']}' is listed twice")
        listed[key] = i
        if _int(r["rows_citing"]) is not None and _int(r["rows_citing"]) != cited[key]:
            problems.append(f"{sources.where(i, 'rows_citing')}: {r['rows_citing']} but the two tables of lists cite it in {cited[key]} rows")
    for key in sorted(cited):
        if key not in listed:
            problems.append(f"{sources.name}: the record {key[0]}:{key[1]} is cited in the lists but is not in the table of sources")


def check_real_mode(tables: Tables, problems: list[str]) -> None:
    """A folder without the fixture marker is real data: it must hold no fixture row, so that a made-up table is never published as a result."""
    for key in ("lists", "avoid"):
        table = tables[key]
        for i, r in enumerate(table.rows):
            if r["intervention"].startswith("Fixture ") or r["library_id"].startswith("FX:") or FIXTURE_ID_RE.search(r["evidence_records"]):
                problems.append(f"{table.where(i, 'intervention')}: this row is fixture data but the folder has no {FIXTURE_MARKER}")
                return


def load_tables(folder: Path, scorecard: Path | None = None) -> Tables:
    problems: list[str] = []
    fixture = (folder / FIXTURE_MARKER).exists()
    loaded: dict[str, Table] = {}
    for key, name in FILES.items():
        path = scorecard if key == "scorecard" and scorecard is not None else folder / name
        table = read_table(key, path, problems)
        if table is not None:
            loaded[key] = table
    for key, table in loaded.items():
        VALIDATORS[key](table, problems)
    if problems:                                      # the checks between the tables assume that each table is valid, so they run only when every table is
        raise ContractError(problems)
    tables = Tables(folder, loaded, fixture)
    if not fixture:
        check_real_mode(tables, problems)             # a made-up row in real tables is reported alone: every other check would only repeat it
        if problems:
            raise ContractError(problems)
    cross_check(tables, problems)
    if problems:
        raise ContractError(problems)
    return tables


# ---------------------------------------------------------------------------------------------------------------------------------- the data of the page

def display_title(text: str) -> str:
    """A title is shown as the record stores it, except that an em dash becomes a spaced hyphen (the pages never show an em dash)."""
    return re.sub(r"\s+", " ", text.replace(EM_DASH, " - ")).strip()


def to_bool(text: str) -> bool | None:
    return {"True": True, "False": False}.get(text)


def source_token(source: dict) -> str:
    """The identifier of a row of the sources table in the form that the lists use (`PMID:123`)."""
    return source["record_id"] if ":" in source["record_id"] else f"{source['record_type']}:{source['record_id']}"


def canonical_key(token: str, fixture: bool) -> str:
    parsed = parse_identifier(token, fixture)
    return f"{parsed[0]}:{parsed[1]}" if parsed else ""


def number_or_none(text: str, cast):
    return cast(text) if text != "" else None


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def build_facts(rows: list[dict], avoid: list[dict], genes: list[dict], sources: list[dict]) -> dict:
    main = [r for r in rows if not r["left_out"]]
    by_group = Counter(r["group"] for r in main)
    gene_groups: dict[str, set[int]] = defaultdict(set)
    form_groups: dict[tuple[str, str], set[int]] = defaultdict(set)
    for r in main:
        gene_groups[r["gene"]].add(r["group"])
        form_groups[(r["gene"], r["disease_form"])].add(r["group"])
    n_forms = sum(len(g["disease_forms"]) for g in genes)
    group1 = [r for r in main if r["group"] == 1]
    group3 = [r for r in main if r["group"] == 3]
    gene_names = [g["gene"] for g in genes]
    return {
        "n_genes": len(genes), "n_forms": n_forms,
        "rows_by_group": {str(k): by_group.get(k, 0) for k in (1, 2, 3, 4)},
        "rows_left_out": sum(1 for r in rows if r["left_out"]),
        "genes_group1": sum(1 for g in gene_names if 1 in gene_groups[g]),
        "genes_group2_only": sum(1 for g in gene_names if 2 in gene_groups[g] and 1 not in gene_groups[g]),
        "genes_group3": sum(1 for g in gene_names if 3 in gene_groups[g]),
        "genes_no_group3": sum(1 for g in gene_names if 3 not in gene_groups[g]),
        "genes_group4": sum(1 for g in gene_names if 4 in gene_groups[g]),
        "genes_no_row": sum(1 for g in gene_names if not gene_groups[g]),
        "genes_with_avoid": len({a["gene"] for a in avoid}),
        "forms_no_group3": n_forms - sum(1 for groups in form_groups.values() if 3 in groups),
        "group1_by_design": dict(Counter(r["study_design"] for r in group1)),
        "group1_patient_reports": sum(1 for r in group1 if r["evidence_level"] == "E4"),
        "group3_untested": sum(1 for r in group3 if r["rule_tested"] == "untested" and r["rule_family"] != "donor loading"),
        "group3_donor": sum(1 for r in group3 if r["rule_family"] == "donor loading"),
        "rows_conflicting": sum(1 for r in main if r["conflicting_evidence"]),
        "grades": dict(Counter(r["safety_grade"] for r in rows)),
        "grades_group3": dict(Counter(r["safety_grade"] for r in group3)),
        "avoid_pairs": len(avoid), "avoid_by_reason": dict(Counter(a["reason_type"] for a in avoid)),
        "sources_total": len(sources), "sources_by_check": dict(Counter(s["check_result"] for s in sources)),
    }


FINDINGS_TRACK_COUNTS = ("known", "listed", "listed_above_bar", "leads", "lead_hits", "above_leads", "above_hits", "shown_leads", "shown_hits", "generic_leads", "generic_hits", "covered", "clusters")
FINDINGS_TRACK_NUMBERS = ("chance", "mean_position", "mean_position_low", "mean_position_high", "p_shuffle", "p_cluster")


def check_findings(data) -> list[str]:
    """Problems of the findings of the side analyses of block D: a missing key, a number that is not one, or counts that cannot be true together."""
    problems: list[str] = []
    if not isinstance(data, dict) or data.get("block") != "D":
        return ["the findings must be an object for block D"]
    for key in ("tracks", "families", "version_4", "safety"):
        if key not in data:
            problems.append(f"findings: {key} is missing")
    if problems:
        return problems
    for track in ("drug", "nutrient"):
        f = data["tracks"].get(track)
        if not isinstance(f, dict):
            problems.append(f"findings: no {track} track")
            continue
        for key in FINDINGS_TRACK_COUNTS:
            if not isinstance(f.get(key), int) or isinstance(f.get(key), bool) or f[key] < 0:
                problems.append(f"findings {track}: {key} must be a whole number of 0 or more")
        for key in FINDINGS_TRACK_NUMBERS:
            if not isinstance(f.get(key), (int, float)) or isinstance(f.get(key), bool) or not math.isfinite(f[key]):
                problems.append(f"findings {track}: {key} must be a number")
        if problems:
            continue
        if not (f["known"] >= f["listed"] >= f["listed_above_bar"] and f["leads"] >= f["lead_hits"] >= f["above_hits"] and f["above_leads"] >= f["above_hits"]):
            problems.append(f"findings {track}: the counts of known treatments, leads and hits cannot be true together")
        if f["shown_leads"] + f["generic_leads"] != f["above_leads"] or f["shown_hits"] + f["generic_hits"] != f["above_hits"]:
            problems.append(f"findings {track}: the leads above the bar are not the shown leads plus the generic ones")
        if f["above_leads"] > f["leads"] or f["lead_hits"] > f["leads"] or f["listed"] > f["known"]:
            problems.append(f"findings {track}: a part is larger than its whole")
        if not (0 <= f["p_shuffle"] <= 1 and 0 <= f["p_cluster"] <= 1 and 0 < f["chance"] < 1 and f["mean_position_low"] <= f["mean_position"] <= f["mean_position_high"]):
            problems.append(f"findings {track}: a p value, a chance rate or an interval is out of range")
        s = data["safety"].get(track) if isinstance(data["safety"], dict) else None
        if not isinstance(s, dict) or not all(isinstance(s.get(k), (int, float)) for k in ("auc", "low", "high")) or not s["low"] <= s["auc"] <= s["high"]:
            problems.append(f"findings {track}: the safety interval is missing or does not hold the estimate")
    fam = data["families"]
    if not isinstance(fam, dict) or not all(isinstance(fam.get(k), int) for k in ("judged", "leaving", "min_pairs", "largest_pairs")):
        problems.append("findings: the family check needs whole numbers for judged, leaving, min_pairs and largest_pairs")
    elif fam["min_pairs"] != PROTOCOL_FACTS["family_min_pairs"] or fam["leaving"] > fam["judged"]:
        problems.append("findings: the family check does not follow the protocol")
    versions = data["version_4"]
    if not isinstance(versions, list) or not versions or not all(isinstance(v, dict) and all(k in v for k in ("track", "with_popularity_term", "difference", "low", "high")) for v in versions):
        problems.append("findings: version_4 must list comparisons with track, with_popularity_term, difference, low and high")
    if EM_DASH in json.dumps(data, ensure_ascii=False):
        problems.append("findings: an em dash")
    return problems


def load_findings(path: Path) -> dict:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    problems = check_findings(data)
    if problems:
        raise ContractError(problems)
    return data


LITERATURE_FAMILIES = ("supply", "reduce", "direct", "indirect")      # the families that the protocol judges, in the order of the report
LITERATURE_FAMILY_INTS = ("leads", "leads_with_evidence", "controls", "controls_with_evidence")


def _report_numbers(report: str, pattern: str, what: str) -> tuple[str, ...]:
    found = re.search(pattern, " ".join(report.split()))
    if not found:
        raise SystemExit(f"the report of the literature test no longer says {what}: the explorer reads its counts from that sentence")
    return found.groups()


def load_literature(folder: Path = LITERATURE_DIR, report_path: Path = LITERATURE_REPORT) -> dict:
    """The numbers of the test on the CDG literature, for the test results view: the table of the families from its csv file, and the counts of the matching of evidence to leads, of the
    retrodiction and of the stability from the sentences of the report that the test module writes (a test pins those sentences)."""
    with (folder / "family_test_v5.csv").open(encoding="utf-8", newline="") as handle:
        rows = {r["family"]: r for r in csv.DictReader(handle)}
    report = report_path.read_text(encoding="utf-8")
    families = [{"family": f, **{k: int(rows[f][k]) for k in LITERATURE_FAMILY_INTS}, "risk_difference": float(rows[f]["risk_difference"]), "interval_low": float(rows[f]["interval_low"]),
                 "interval_high": float(rows[f]["interval_high"]), "p": float(rows[f]["fisher_p_one_sided"]), "verdict": rows[f]["verdict"]} for f in LITERATURE_FAMILIES]
    qualifying, genes, matchable = _report_numbers(report, r"holds (\d+) pairs of a gene and an item that qualify as evidence and are not curated, on (\d+) genes\. Only (\d+) of those pairs carry a library identifier", "how many pairs qualify")
    (lead,) = _report_numbers(report, r"(\d+) of the matchable pairs are a lead of some family", "how many matchable pairs are a lead")
    items, in_library, leads, above, shown = _report_numbers(report, r"Of the (\d+) items of the curated positive treatments, (\d+) are in a library of a track, (\d+) are leads, (\d+) are above the bar and (\d+) are shown", "the retrodiction")
    donor_only, donor_of = _report_numbers(report, r"(\d+) of the (\d+) items that are shown are shown only through donor loading", "how many shown items come from donor loading")
    steady, resampled = _report_numbers(report, r"(\d+) of the (\d+) leads have a best rule above the bar in at least 95 percent of the resamples", "the stability")
    least_item, least_gene, least_share = _report_numbers(report, r"The least steady lead is ([A-Za-z0-9-]+) on ([A-Za-z0-9]+) \(\w+ track, rule \w+\), above the bar in ([\d.]+) percent of the resamples", "the least steady lead")
    changed = len(re.findall(r"^- T\d+ [^\n]*left out: [^\n]*shown no to yes", report, flags=re.M))
    draws = _report_numbers(report, r"scored again in ([\d,]+) resamples of the training disease clusters", "the number of resamples")[0]
    return {
        "families": families, "bar": {"risk_difference": 0.10, "p": 0.05},
        "evidence_pairs": {"qualifying": int(qualifying), "genes": int(genes), "with_library_id": int(matchable), "leads": int(lead)},
        "retrodiction": {"items": int(items), "in_library": int(in_library), "leads": int(leads), "above_bar": int(above), "shown": int(shown), "shown_donor_only": int(donor_only), "shown_of": int(donor_of)},
        "left_out": {"changed_items": changed},
        "stability": {"resampled": int(resampled), "steady": int(steady), "least_item": least_item.lower(), "least_gene": least_gene, "least_share": float(least_share), "draws": int(draws.replace(",", ""))},
    }


def check_literature(data) -> list[str]:
    """Problems of the numbers of the literature test: a missing key, a number out of range, or counts that cannot be true together."""
    if not isinstance(data, dict):
        return ["literature: the numbers must be an object"]
    problems: list[str] = []
    fams = data.get("families")
    if not isinstance(fams, list) or [f.get("family") for f in fams] != list(LITERATURE_FAMILIES):
        return ["literature: the families must be supply, reduce, direct and indirect, in that order"]
    bar = data.get("bar", {})
    for f in fams:
        name = f["family"]
        if not all(isinstance(f.get(k), int) and not isinstance(f.get(k), bool) and f[k] >= 0 for k in LITERATURE_FAMILY_INTS):
            problems.append(f"literature {name}: the counts must be whole numbers of 0 or more")
            continue
        if f["leads_with_evidence"] > f["leads"] or f["controls_with_evidence"] > f["controls"] or f["leads"] == 0 or f["controls"] == 0:
            problems.append(f"literature {name}: a part is larger than its whole, or a total is empty")
        if not (0 <= f.get("p", -1) <= 1 and f.get("interval_low", 0) <= f.get("interval_high", 0)):
            problems.append(f"literature {name}: a p value or an interval is out of range")
        confirmed = f.get("risk_difference", 0) >= bar.get("risk_difference", 0.10) and f.get("p", 1) < bar.get("p", 0.05)
        if f.get("verdict") != ("confirmed" if confirmed else "not confirmed"):
            problems.append(f"literature {name}: the verdict does not follow the rule of the protocol")
    e, r, st = data.get("evidence_pairs", {}), data.get("retrodiction", {}), data.get("stability", {})
    if not (e.get("qualifying", 0) >= e.get("with_library_id", 1) >= e.get("leads", 2) >= 0):
        problems.append("literature: the pairs of evidence, the pairs with a library identifier and the leads cannot be true together")
    if not (r.get("items", 0) >= r.get("in_library", 1) >= r.get("leads", 2) >= r.get("above_bar", 3) >= 0 and r.get("shown", 0) <= r.get("items", 0) and r.get("shown_donor_only", 0) <= r.get("shown", 0) and r.get("shown_of") == r.get("shown")):
        problems.append("literature: the counts of the retrodiction cannot be true together")
    if not (0 < st.get("steady", -1) + 1 and st.get("steady", 0) <= st.get("resampled", -1) and 0 <= st.get("least_share", -1) <= 100 and st.get("draws", 0) > 0):
        problems.append("literature: the counts of the stability cannot be true together")
    if EM_DASH in json.dumps(data, ensure_ascii=False):
        problems.append("literature: an em dash")
    return problems


def build_payload(tables: Tables, built: str | None, findings: dict | None = None, literature: dict | None = None) -> dict:
    fixture = tables.fixture
    lists, avoid, genes, scorecard, sources = (tables[k] for k in FILES)
    rows = []
    for r in lists.rows:
        row = {
            "gene": r["gene"], "disease_form": r["disease_form"], "inheritance": r["inheritance"], "cdg_status_of_gene": r["cdg_status_of_gene"],
            "group": int(r["group"]), "rank_in_group": _int(r["rank_in_group"]), "intervention": r["intervention"], "intervention_kind": r["intervention_kind"],
            "library_id": r["library_id"], "approval_status": r["approval_status"], "evidence_level": r["evidence_level"], "study_design": r["study_design"],
            "direction": r["direction"], "outcome_kind": r["outcome_kind"], "number_treated": number_or_none(r["number_treated"], _int),
            "variants_concerned": r["variants_concerned"], "scope": r["scope"], "evidence_records": split_list(r["evidence_records"]), "evidence_quote": r["evidence_quote"],
            "evidence_basis": r["evidence_basis"], "rule": r["rule"], "rule_family": r["rule_family"], "rule_track_record": r["rule_track_record"],
            "rule_tested": r["rule_tested"], "k1_score": number_or_none(r["k1_score"], float), "donor_loading_note": r["donor_loading_note"],
            "safety_grade": r["safety_grade"], "safety_reasons": split_list(r["safety_reasons"]), "safety_sentences": r["safety_sentences"],
            "organ_flags": split_list(r["organ_flags"]), "label_ids": r["label_ids"], "negative_note": r["negative_note"],
            "conflicting_evidence": r["conflicting_evidence"] == "True", "caveats": r["caveats"], "left_out": leaves_main_list(r),
        }
        rows.append(row)
    rows.sort(key=lambda r: (r["gene"], r["disease_form"], r["group"], r["rank_in_group"]))
    strings = compact_strings(rows)
    avoid_rows = [{
        "gene": r["gene"], "disease_form": r["disease_form"], "intervention": r["intervention"], "library_id": r["library_id"], "reason_type": r["reason_type"],
        "evidence_records": split_list(r["evidence_records"]), "evidence_quote": r["evidence_quote"], "note": r["note"],
    } for r in avoid.rows]
    avoid_rows.sort(key=lambda r: (r["gene"], r["disease_form"], r["intervention"]))
    gene_rows = [{
        "gene": r["gene"], "disease_forms": [f for f in re.split(r"\s*;\s*", r["disease_forms"]) if f], "cdg_status_of_gene": r["cdg_status_of_gene"],
        "n_group1": _int(r["n_group1"]), "n_group2": _int(r["n_group2"]), "n_group3": _int(r["n_group3"]), "n_symptom": _int(r["n_symptom"]), "n_avoid": _int(r["n_avoid"]),
        "first_group1": r["first_group1"], "first_group2": r["first_group2"], "first_group3": r["first_group3"], "status_statement": r["status_statement"],
    } for r in genes.rows]
    gene_rows.sort(key=lambda r: r["gene"])
    score_rows = [{
        "track": r["track"], "model": r["model"], "block": r["block"], "block_role": r["block_role"], "covered": number_or_none(r["covered"], _int),
        "top10_hits": number_or_none(r["top10_hits"], _int), "mean_percentile_rank": number_or_none(r["mean_percentile_rank"], float),
        "reciprocal_rank": number_or_none(r["reciprocal_rank"], float), "verdict": r["verdict"], "gene_shuffle_p": number_or_none(r["gene_shuffle_p"], float),
        "power_class": r["power_class"], "registered_test_passed": to_bool(r["registered_test_passed"]),
    } for r in scorecard.rows]
    source_rows = [{
        "record_id": r["record_id"], "record_type": r["record_type"], "title": display_title(r["title"]), "year": number_or_none(r["year"], _int),
        "check_result": r["check_result"], "rows_citing": _int(r["rows_citing"]),
    } for r in sources.rows]
    # one entry per identifier that matches a pattern of the allowlist: its key (so that the page can find the check of the record) and its address; the page links
    # only what is in this map and shows every other identifier as text
    tokens = sorted({t for r in rows + avoid_rows for t in r["evidence_records"]} | {source_token(s) for s in source_rows})
    refs = {t: {"key": canonical_key(t, fixture), "url": link_for(t, fixture)} for t in tokens if parse_identifier(t, fixture)}
    for s in source_rows:
        s["key"] = canonical_key(source_token(s), fixture)
    labels = {str(g): next((r["group_label"] for r in lists.rows if r["group"] == str(g) and r["group_label"]), DEFAULT_GROUP_LABELS[g]) for g in (1, 2, 3, 4)}
    rules = sorted({r["rule"] for r in rows if r["rule"]})
    files = {}
    for key, name in FILES.items():
        table = tables[key]
        data = table.path.read_bytes()
        files[key] = {"file": name, "rows": len(table.rows), "bytes": len(data), "sha256": sha256_bytes(data), "columns": COLUMNS[key]}
    return {
        "meta": {
            "version": "5", "fixture": fixture, "built": built, "hypothesis_statement": HYPOTHESIS, "non_commercial": NON_COMMERCIAL, "group_labels": labels,
            "files": files, "allowed_hosts": list(ALLOWED_HOSTS), "fixture_host": FIXTURE_HOST if fixture else "",
            "compact_columns": list(COMPACT_COLUMNS), "rule_words": {r: rule_words(r) for r in rules if rule_words(r)}, "protocol": PROTOCOL_FACTS,
            "enums": {key: {c: list(v) for c, v in cols.items()} for key, cols in ENUMS.items()},
        },
        "strings": strings, "genes": gene_rows, "rows": rows, "avoid": avoid_rows, "scorecard": score_rows, "sources": source_rows, "refs": refs,
        "facts": build_facts(rows, avoid_rows, gene_rows, source_rows),
        "findings": findings,
        "literature": literature,
    }


# Long sentences that many rows share (the record of a rule, the safety sentences, a caveat) are written once in `strings` and a row holds the number of its sentence, so that a page
# with thousands of rows stays far under the 5 MB that a tracked file may have. The page puts the sentences back before it reads a row.
COMPACT_COLUMNS = ("intervention", "approval_status", "variants_concerned", "rule_track_record", "donor_loading_note", "safety_sentences", "label_ids", "negative_note", "caveats")
COMPACT_MIN_LENGTH = 12


def compact_strings(rows: list[dict]) -> list[str]:
    counts = Counter(r[c] for r in rows for c in COMPACT_COLUMNS if len(r[c]) >= COMPACT_MIN_LENGTH)
    table = [text for text, n in counts.items() if n > 1]            # in the order of first use, so that the bytes are the same every time
    index = {text: i for i, text in enumerate(table)}
    for r in rows:
        for c in COMPACT_COLUMNS:
            if r[c] in index:
                r[c] = index[r[c]]
    return table


def embed_json(payload: dict) -> str:
    """Compact JSON for a script tag: ASCII only, and no character that could end the tag or start a comment."""
    text = json.dumps(payload, separators=(",", ":"), ensure_ascii=True)
    return text.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")


def build_date() -> str | None:
    epoch = os.environ.get("SOURCE_DATE_EPOCH", "")
    if epoch.isdigit():
        return dt.datetime.fromtimestamp(int(epoch), tz=dt.timezone.utc).strftime("%Y-%m-%d")
    return None


SITE_LINKS_HTML = '<a href="index.html">&larr; Home</a><a href="CDG_progression.html">Project progression and history &rarr;</a>'
ARCHIVE_BANNER_HTML = (
    '<div class="archive-banner" id="archive-banner" role="note"><div class="wrap">'
    '<span><b>Deprecated and archived version.</b> Version 5 (1 December 2026) is deprecated in favor of version 6 and kept only as a frozen historical archive so earlier links and blind-test records can be checked; it is no longer updated. <b>Version 6 is the latest.</b></span>'
    '<a class="go" href="CDG_v6_drug_repurposing_explorer.html">Open the version 6 explorer</a>'
    '</div></div>'
)
FIXTURE_BANNER_HTML = (
    '<div class="fixture-banner" role="note"><b>Fixture data.</b> Every gene row, treatment, number, source and result on this page is synthetic and was made up to test the page. '
    'Nothing here is a finding. The real tables replace it without any change to the page.</div>'
)


def fill(template: str, **parts: str) -> str:
    """Replace each placeholder once; a placeholder that is missing or repeated is a mistake."""
    marks = {"fonts": "/*FONTS*/", "data": "__DATA__", "title": "__TITLE__", "banner": "__FIXTURE_BANNER__", "site_links": "__SITE_LINKS__"}
    page = template
    for key, value in parts.items():
        if template.count(marks[key]) != 1:
            raise SystemExit(f"the template must hold {marks[key]} exactly once (it holds {template.count(marks[key])})")
        page = page.replace(marks[key], value, 1)
    return page


def render_page(tables: Tables, site_links: bool = False, built: str | None = None, findings: dict | None = None, literature: dict | None = None) -> str:
    template = TEMPLATE.read_text(encoding="utf-8")
    fonts = FONTS_CSS.read_text(encoding="utf-8") if FONTS_CSS.exists() else ""
    payload = build_payload(tables, built, findings, literature)
    archived = site_links and not tables.fixture
    title = ("CDG Treatment Hypothesis Explorer (v5, deprecated and archived)" if archived else "CDG Treatment Hypothesis Explorer (v5)") + (" - fixture data" if tables.fixture else "")
    banner = FIXTURE_BANNER_HTML if tables.fixture else (ARCHIVE_BANNER_HTML if archived else "")
    html = fill(
        template, fonts=fonts, data=embed_json(payload), title=title,
        banner=banner, site_links=SITE_LINKS_HTML if site_links else "",
    )
    if EM_DASH in html or "\\u2014" in html:
        raise SystemExit("an em dash leaked into the page")
    return html


def write_outputs(tables: Tables, out: Path, site_links: bool, copy_tables: bool, findings: dict | None = None, literature: dict | None = None) -> Path:
    out.mkdir(parents=True, exist_ok=True)
    page = out / OUTPUT_NAME
    data = render_page(tables, site_links=site_links, built=build_date(), findings=findings, literature=literature).encode("utf-8")
    page.write_bytes(data)
    if copy_tables:
        for key, name in FILES.items():
            source = tables[key].path
            target = out / name
            if source.resolve() != target.resolve():
                shutil.copyfile(source, target)
    if len(data) > MAX_PAGE_BYTES_WARNING:
        print(f"warning: the page is {len(data):,} bytes; the hygiene check refuses a tracked file over 5 MB", file=sys.stderr)
    return page


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tables", type=Path, default=FIXTURES, help="folder with the five tables (default: the synthetic fixture)")
    ap.add_argument("--scorecard", type=Path, default=None, help="the scorecard, if it is not <tables>/cdg_v5_method_scorecard.csv")
    ap.add_argument("--out", type=Path, default=None, help="output folder (default: explorer_v5 in the work folder)")
    ap.add_argument("--site-links", action="store_true", help="link the landing page and the progression page of the site")
    ap.add_argument("--no-copy-tables", action="store_true", help="do not copy the five tables next to the page")
    ap.add_argument("--findings", type=Path, default=None, help="the numbers of the side analyses of block D (default for real tables: benchmark/results/side_analyses/findings_v5.json when it exists)")
    args = ap.parse_args(argv)
    out = args.out or paths_v5.work_dir() / "explorer_v5"
    try:
        tables = load_tables(args.tables, args.scorecard)
    except ContractError as err:
        print(err, file=sys.stderr)
        return 1
    findings = None
    try:
        if args.findings is not None:
            findings = load_findings(args.findings)
        elif not tables.fixture and FINDINGS_FILE.exists():
            findings = load_findings(FINDINGS_FILE)
    except ContractError as err:
        print(err, file=sys.stderr)
        return 1
    literature = None
    if not tables.fixture and (LITERATURE_DIR / "family_test_v5.csv").exists() and LITERATURE_REPORT.exists():
        literature = load_literature()
        problems = check_literature(literature)
        if problems:
            print(ContractError(problems), file=sys.stderr)
            return 1
    page = write_outputs(tables, out, args.site_links, not args.no_copy_tables, findings, literature)
    print(f"wrote {page} ({page.stat().st_size:,} bytes; {'fixture data' if tables.fixture else 'real tables'})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
