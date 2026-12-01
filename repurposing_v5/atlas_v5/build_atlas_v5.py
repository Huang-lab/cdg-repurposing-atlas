#!/usr/bin/env python3
"""The public tables of version 5, built from committed inputs only (the contract is `TABLES_SPEC_V5.md`, the rules are `benchmark/PROTOCOL_V5.md` sections 8 to 10).

Inputs (nothing else is read, no model is run, no label block and no harvest record is opened):
  evidence    `evidence/evidence_v3_consolidated_v5.csv.gz` (what version 3 knows), `evidence/curated_additions_v5.csv` (the curated additions of version 5, same columns), and
              `evidence/evidence_graded_v5.csv.gz` when it exists (the graded harvest, same columns)
  predicted   `benchmark/stack_v5/cdg_predictions_v5.csv` (the frozen ranker K1) and `methods/donor_augmentation_v5/donor_pairs_v5.csv` (donor loading)
  rules       `benchmark/stack_v5/rules_v5.json`, `benchmark/results/rule_track_record_v5.csv` when it exists, `methods/curation_v5/rules_v5.py`
  safety      `shared/safety_v5/grade_v5.py` and its committed tables
  catalog     the version 3 gene catalog and rescue map (209 disease forms of 198 genes), the version 4 libraries, equivalence groups and exclusion policy
  audit       `evidence/audit_notes_v5.csv` (the sentences of the second reading, each with its records and a verbatim quote) and `evidence/audit_exclusions_v5.csv` (evidence rows that their records do not bear out)
  checks      the two lists of manually checked sources, `repurposing_v4/methods/curation_v4/checked_sources_v4.csv` and `evidence/checked_sources_v5.csv`, and the result of the script
              check of every cited record, `evidence/cited_records_v5.csv.gz` and `evidence/cited_rows_check_v5.csv.gz` (`evidence/verify_cited_records_v5.py` writes them)
  scorecard   `benchmark/results/model_scorecard_blocks_C_D_v5.csv` when the one-shot run has written it

Outputs (next to this file, or in `--out`): the five tables of the spec, `atlas_facts_v5.json` and `BUILD_NOTES_V5.md`; deterministic bytes, `SOURCE_DATE_EPOCH` sets the only time stamp.

How a row is made (every sentence comes from a fixed table or template in this file or from a committed table; no sentence is written per row):
- The unit is a gene and a disease form. Evidence attaches to the form that its row names (`form_label`, else the inheritance class); a row that names no form of a gene with several
  forms, or a class that fits none of them, attaches to every form of the gene with a caveat; evidence never crosses forms otherwise.
- Groups 1, 2 and 4 and the tried-or-avoid entries come from `groups_v5.assign`; the order is `ordering_v5.order_list`. Group 3 is the shown predicted leads of the frozen ranker
  (above the bar, no negative rule, not a generic metabolite) and the transporter donor-loading candidates, after the exclusion policy.
- Every row of every group gets a safety grade from `grade_v5.grade`; an item that the layer cannot find is S3 with a fixed sentence and the state "not graded".
  The grade never removes or reorders an evidence row; a predicted row of an excluded class (S4) or with a boxed warning and a matching organ leaves the main list.
This work is for non-commercial research use only. Every row is a hypothesis for laboratory testing and never a recommendation or medical advice.

usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/atlas_v5/build_atlas_v5.py [--out DIR] [--graded FILE]
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import sys
import unicodedata
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

sys.dont_write_bytecode = True      # versions 3 and 4 are frozen: importing their modules must leave no bytecode there

HERE = Path(__file__).resolve().parent
V5 = HERE.parent
REPO = V5.parent
for _folder in (HERE, V5 / "shared", V5 / "shared" / "safety_v5", V5 / "benchmark", V5 / "benchmark" / "stack_v5", V5 / "methods" / "curation_v5", V5 / "evidence",
                V5 / "evidence" / "harvest", REPO / "repurposing_v4" / "atlas_v4"):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))
import build_atlas_v4 as v4  # noqa: E402  (its exclusion policy and drug grouping; importing it writes nothing)
import build_release_v5 as release  # noqa: E402  (the plain-English sentence about the track record of a rule)
import consolidate_v3_records_v5 as consolidation  # noqa: E402  (the columns of the evidence table and the reading of the inheritance of a form)
import grade_v5  # noqa: E402
import groups_v5  # noqa: E402
import io_v5  # noqa: E402
import ordering_v5  # noqa: E402
import paths_v5  # noqa: E402
import rules_v5 as curated  # noqa: E402
import stack_v5 as stack  # noqa: E402
import terms_v5 as harvest_terms  # noqa: E402

# ---------------------------------------------------------------------------------------------------------------------------------- inputs and outputs
CONSOLIDATED = V5 / "evidence" / "evidence_v3_consolidated_v5.csv.gz"
GRADED = V5 / "evidence" / "evidence_graded_v5.csv.gz"
PREDICTIONS = V5 / "benchmark" / "stack_v5" / "cdg_predictions_v5.csv"
DONOR_PAIRS = V5 / "methods" / "donor_augmentation_v5" / "donor_pairs_v5.csv"
RULE_RECORD_FILE = V5 / "benchmark" / "results" / "rule_track_record_v5.csv"
SCORECARD_FILE = V5 / "benchmark" / "results" / "model_scorecard_blocks_C_D_v5.csv"
BLOCK_D_MARKER = V5 / "benchmark" / "results" / "BLOCK_D_SCORED_V5.json"
CURATED_ADDITIONS = V5 / "evidence" / "curated_additions_v5.csv"
AUDIT_NOTES = V5 / "evidence" / "audit_notes_v5.csv"
AUDIT_EXCLUSIONS = V5 / "evidence" / "audit_exclusions_v5.csv"
CHECKED_SOURCES = paths_v5.V4 / "methods" / "curation_v4" / "checked_sources_v4.csv"
CHECKED_SOURCES_V5 = V5 / "evidence" / "checked_sources_v5.csv"
CHECKED_LISTS = (CHECKED_SOURCES, CHECKED_SOURCES_V5)       # both lists are the checked list
CITED_RECORDS = V5 / "evidence" / "cited_records_v5.csv.gz"
CITED_ROWS = V5 / "evidence" / "cited_rows_check_v5.csv.gz"
UNIVERSE = paths_v5.V3 / "shared" / "cdg_gene_universe_v2.csv"
LIBRARY_DIR = paths_v5.LIBRARY_V4

LISTS_FILE = "cdg_198_treatment_hypotheses_v5.csv"
AVOID_FILE = "cdg_198_tried_or_avoid_v5.csv"
GENES_FILE = "cdg_198_per_gene_summary_v5.csv"
SCORECARD_OUT = "cdg_v5_method_scorecard.csv"
SOURCES_FILE = "cdg_v5_evidence_sources.csv"        # the name of the spec and of the explorer (the brief of this builder wrote `cdg_v5_evidence_sources_v5.csv`)
FACTS_FILE = "atlas_facts_v5.json"
NOTES_FILE = "BUILD_NOTES_V5.md"
TABLE_FILES = (LISTS_FILE, AVOID_FILE, GENES_FILE, SCORECARD_OUT, SOURCES_FILE)

N_GENES, N_FORMS = 198, 209
NON_COMMERCIAL = "This work is for non-commercial research use only."
HYPOTHESIS = "A hypothesis for laboratory testing, not a recommendation."
MAX_QUOTE_WORDS = 25
MAX_NOTE_WORDS = 45       # one plain sentence of the second reading
AUDIT_TABLES = ("lists", "avoid")      # a note is added to the caveats of a row of the lists or to the note of a row of the tried-or-avoid table
AUDIT_NOTE_COLUMNS = ["table", "gene", "disease_form", "intervention", "text", "records", "quote", "found_by"]
AUDIT_EXCLUSION_COLUMNS = ["gene", "record_id", "intervention", "reason_type", "reason", "quote"]
AUDIT_REASON_TYPES = ("another disease", "no gene test", "not a model of this condition", "effect not shown", "item names no drug")      # why a record does not bear out an evidence row; one word of the list for each exclusion
AUDIT_FOUND_BY = "second reader, 1 Dec 2026"
EXCLUDED_AFTER_AUDIT = "evidence rows set aside after the second reading (the record does not bear out the row)"      # the key of the count in `evidence_rows_set_aside`
MACHINE_PATH = re.compile(r"(?:^|[\s(])(?:/" + "Users/|/" + "home/|[A-Za-z]:\\\\)")      # a path of a machine; written in parts, so that the hygiene script does not find a path in this file
GREEK_LETTERS = {"\u03b1": "alpha", "\u03b2": "beta", "\u03b3": "gamma", "\u03b4": "delta", "\u03ba": "kappa", "\u03bc": "mu"}      # spelled out, so that the audit files stay ASCII

# ---------------------------------------------------------------------------------------------------------------------------------- the columns and the words of the spec
LISTS_COLUMNS = ["gene", "disease_form", "inheritance", "cdg_status_of_gene", "group", "group_label", "rank_in_group", "intervention", "intervention_kind", "library_id", "approval_status",
                 "evidence_level", "study_design", "direction", "outcome_kind", "number_treated", "variants_concerned", "scope", "evidence_records", "evidence_quote", "evidence_basis", "rule",
                 "rule_family", "rule_track_record", "rule_tested", "k1_score", "donor_loading_note", "safety_grade", "safety_reasons", "safety_sentences", "organ_flags", "label_ids",
                 "negative_note", "conflicting_evidence", "caveats", "hypothesis_statement"]
AVOID_COLUMNS = ["gene", "disease_form", "intervention", "library_id", "reason_type", "evidence_records", "evidence_quote", "note"]
GENES_COLUMNS = ["gene", "disease_forms", "cdg_status_of_gene", "n_group1", "n_group2", "n_group3", "n_symptom", "n_avoid", "first_group1", "first_group2", "first_group3", "status_statement"]
SCORECARD_COLUMNS = ["track", "model", "block", "block_role", "covered", "top10_hits", "mean_percentile_rank", "reciprocal_rank", "verdict", "gene_shuffle_p", "power_class", "registered_test_passed"]
SOURCES_COLUMNS = ["record_id", "record_type", "title", "year", "check_result", "rows_citing"]

INHERITANCE_WORDS = {"recessive": "recessive", "dominant": "dominant", "somatic": "somatic", "X-linked": "X-linked", "not_resolved": "not resolved"}
GROUP_LABELS = {
    1: "Used in patients with this condition, aimed at its cause, with benefit reported and no report of harm or failure",
    2: "Worked in a laboratory model of this condition",
    3: "Predicted, by a rule above the bar or by donor loading of transporters",
    4: "Aimed at a symptom, reported in genotyped patients (kept apart, never mixed into the groups)",
}
CAUSE, SYMPTOM, GENERAL_CARE = groups_v5.CAUSE, groups_v5.SYMPTOM, "general care"
SCOPE_WORDS = {"cause": CAUSE, "symptom": SYMPTOM, "general care": GENERAL_CARE}
APPROVAL_PHASE4, APPROVAL_UNCONFIRMED, APPROVAL_SUPPLEMENT, APPROVAL_INVESTIGATIONAL, APPROVAL_NOT_MEDICINE = (
    "approved for humans (ChEMBL phase 4)", "approved somewhere, not confirmed", "dietary supplement", "investigational", "not a medicine")
KIND_WORDS = ("approved drug", "investigational", "nutrient", "diet", "biologic", "gene or cell therapy", "combination")
KIND_CAUTION_ORDER = ("investigational", "approved drug", "nutrient", "diet", "biologic", "gene or cell therapy", "combination")      # when the records of a pair differ, the first is taken: the least approved reading
REASON_PRECEDENCE = ("harm", "documented mechanistic reason", "futility in a controlled trial", "conflicting evidence")           # when two sources make one pair an avoid pair, the first wins
CHECK_NOT_YET = "not yet checked"
CHECK_PROBLEMS = ("retracted", "not found", "title mismatch")
CHECK_WORDS = ("checked", *CHECK_PROBLEMS, CHECK_NOT_YET)
BASIS_CURATED, BASIS_GRADED, BASIS_BOTH = "curated record of version 3", "graded literature", "both"
BASIS_UNCONFIRMED = "curated record of version 3, records not confirmed"        # a curated row whose cited records all fail the script check
BLOCK_ROLES = {"dev_v4": "training", "dev": "training", "v3_B_regression": "used before", "B": "used before", "C": "used before", "D": "blind"}
COULD_NOT_BE_BUILT, NOT_SCORED_YET = "block D could not be built", "block D not scored yet"      # the second is the name of a state and never a verdict: before a run exists the scorecard has no row
DONOR_RULE_NAME, DONOR_FAMILY = "donor loading of a transporter", "donor loading"
UNKNOWN_KIND = "investigational"      # the kind of an item that no record names and no library holds: the reading that implies no approval

# ---------------------------------------------------------------------------------------------------------------------------------- fixed sentences
DONOR_NOTE = "Needs some working protein, and no test on other diseases supports it."
NOT_GRADED_CODE = "NOT_GRADED"
NOT_GRADED_SENTENCE = "This item is not in the libraries that the safety layer grades, so no grade could be built; treat it as unreviewed."
NOT_GRADED_STATE = "not graded"
NO_LABEL = "no US label found"
NEGATIVE_NOTES = {
    "non-response in some patients": "Not every patient responded to this treatment.",
    "no effect on one organ": "The treatment had no effect on one organ of the condition.",
    groups_v5.MIXED_NOTE: "At least one source reports mixed results for this treatment, and it is counted as a benefit here.",
    groups_v5.OUTWEIGHED_NOTE: "At least one record of a weaker kind than the evidence of benefit reports harm or no benefit from this treatment in this condition; its sources are listed with the others.",
}
CAVEATS = {
    "form_unresolved": "The source does not say which form of this gene the evidence applies to, so it is shown under every form of the gene.",
    "form_ambiguous": "The source names an inheritance class that fits more than one form of this gene, so it is shown under each of them.",
    "form_unmatched": "The source names an inheritance class that matches no form of this gene, so it is shown under every form of the gene.",
    "scope_model_read": "The source does not say whether the effect acts on the cause itself or further downstream; the row is shown because it worked in a laboratory model of the condition.",
    "animal_model": "The clinical outcome was measured in an animal model, not in people.",
    "unchecked_records": "At least one record of this row has not yet been checked by a script (identifier and title).",
    "no_records": "No PubMed or trial number is stored for this row; it rests on a curated entry of version 3.",
    "no_records_added": "No PubMed or trial number is stored for the curated entry of version 3 that this row rests on; the records listed here were added by the second reading.",
    "kind_unknown": "No record and no library says what kind of item this is, so it is shown as investigational, which implies no approval.",
    "lowest_design": "The source does not give the size of the series, so the lowest study design that its words allow was taken.",
    "regrade": "A grader has not yet read the records behind this row against their text (reason: {reasons}).",
    "prediction_many": "Predictions are made for the gene as a whole, so this lead is listed under each disease form of the gene.",
    "prediction_one": "Predictions are made for the gene as a whole, not for a single disease form.",
    "no_study": "No study of this item in patients or in a laboratory model of this condition is in the evidence tables of this version.",
    "approval_unconfirmed": "Approval is not confirmed by ChEMBL, so a current human product may not exist.",
    "approval_not_looked_up": "This project did not look up the approval of this item, or of a part of it, because it is not in its drug library; check that a human product exists.",
    "donor_override": "The donor-loading rule would not offer this item for this form: {note}",
    "flagged_record": "A record that an earlier round cited for this item does not name this gene or its disorder in its title or abstract (a script check); it may use another name.",
    "record_not_found": "A record that an earlier round cited for this item was not found in PubMed or in the trial registry (a script check).",
    "record_retracted": "A record that an earlier round cited for this item is a retraction or has been retracted (a script check).",
    "records_failed": "Every record that an earlier round cited for this item fails the script check, so this row rests on the curated entry of version 3 alone.",
}
RECORD_SENTENCES = (("title mismatch", "flagged_record", "Records flagged: {ids}."), ("not found", "record_not_found", "Records not found: {ids}."),
                    ("retracted", "record_retracted", "Records retracted: {ids}."))      # the sentence of each failed check, in the order shown, and the one that names the records
REGRADE_WORDS = {
    "direction_conflict": "two sources state a different direction of effect",
    "e_level_conflict": "two sources differ by two or more evidence levels",
    "retired_record": "a record identifier is retired",
    "no_design": "the source gives no study design",
    "source_level_mismatch": "the level that the source wrote differs from the level of its design by two or more steps",
    "v3_audit_note": "a hand-written audit note of version 3 says the entry is incomplete",
}
AVOID_NOTES = {
    "harm": "A record reports harm from {item} in patients with {form}.",
    "futility in a controlled trial": "A clinical trial of {item} in {form} found no benefit.",
    "documented mechanistic reason": "A record documents a reason why {item} is not expected to work, or is expected to harm, in {form}.",
    "conflicting evidence": "Sources disagree about {item} in {form}: some report a benefit and others report harm or no benefit, so the pair is kept here and not in the lists.",
}
AVOID_NOTES_BY_DESIGN = {      # when the strongest negative record is a laboratory model or an argument and not a report of patients, the note says so
    "harm": {"model": "A record reports harm from {item} in a laboratory model of {form}.", "weak": "A record argues that {item} may do harm in {form}."},
    "documented mechanistic reason": {"model": "A record documents, in a laboratory model of {form}, a reason why {item} is not expected to work, or is expected to do harm.",
                                      "weak": "A record argues that {item} is not expected to work, or is expected to do harm, in {form}."},
}
AGAINST_NOTE = "The strongest record against it is {design}, which {finding}."      # the second sentence of a conflict: what the strongest negative row of the pair is
AGAINST_NO_RECORD = "an entry of the curated record of version 3 that cites no record"      # the words for a strongest negative row that cites no PubMed or trial number (an entry of version 3)
RULE_OF_THIS_PROJECT = "This is a rule of this project and not a published report."          # said after the note of a tried-or-avoid row that rests on a rule of this project and cites no record
AGAINST_DESIGN_WORDS = {"trial with results": "a clinical trial", "cohort of 5 or more": "a cohort of patients", "guideline or consensus": "a guideline or consensus statement",
                        "case report or small series": "a report of patients", "patient cells or disease model": "a laboratory model", "mechanism only": "a mechanistic argument",
                        "review or hypothesis": "a review", "trial without results": "a registered trial"}
AGAINST_FINDING_WORDS = {"harm": "reports harm", "futility in a controlled trial": "found no benefit", "documented mechanistic reason": "documents a reason why it should not work or may do harm",
                         groups_v5.CONFLICTING: "reports a result that conflicts with the benefit reported before"}
DONOR_AVOID_NOTES = {      # {Item} opens a sentence, {item} does not
    "own_activation_route": "{Item} is not expected to help in {form}: the gene lies on the route that makes the sugar donor from {item}, so the extra {item} does not bypass the defect.",
    "own_activation_route_galactose": "{Item} is restricted in this deficiency: the gene lies on the route that handles {item}.",
    "regulator_of_donor_pathway": "{Item} is not expected to help in {form}: {gene} is {regulator}, so giving {item} does not restore the donor.",
    "dominant_or_gain_of_function": "{Item} is not offered for {form}: the donor-loading idea (giving the sugar precursor to restore a missing donor) is not applied to dominant or gain-of-function forms.",
}
DONOR_REASON_ORDER = ("own_activation_route", "regulator_of_donor_pathway", "dominant_or_gain_of_function")
# A display rule of the second reading of 1 Dec 2026 for the predicted leads of a form that is a gain of function. The leads of the family `supply` give the product or a cofactor of the gene's
# reaction, which restores a missing activity; in a form whose enzyme is already overactive the idea points the wrong way, as the donor module already holds for donor loading (METHODS section 2:
# raising the activity of GNE is the wrong idea for its dominant form). The rule is limited to the forms below, because the rescue map of version 3 calls only this dominant form a gain of function
# (`disease_mechanism_assessment` says superactivity); every other dominant form of the catalog is a reduced function, an unresolved or an altered function, and has no such rule. A hidden lead is not
# shown in group 3 and is a tried-or-avoid row with the reason `documented mechanistic reason` and the sentence that it is a rule of this project. It changes no model, score, label or evidence row.
GAIN_OF_FUNCTION_FAMILIES = ("supply",)
GAIN_OF_FUNCTION_FORMS = {
    ("GNE", "GNE-CDG(ad)"): {
        "why": "the enzyme makes too much sialic acid because it lacks feedback inhibition (sialuria)", "decided": "1 Dec 2026, second reader",
        "records_checked": ("UniProt Q9Y223 (GNE), disease Sialuria: lack of feedback inhibition of UDP-GlcNAc 2-epimerase by CMP-Neu5Ac, constitutive overproduction of free Neu5Ac, autosomal dominant",
                            "the rescue map of version 3, form GNE-CDG(ad): superactivity / loss of feedback regulation; reduce excess sialic-acid synthesis, do NOT activate GNE")},
}
GAIN_OF_FUNCTION_NOTE = ("{Item} is not offered for {form}: it was predicted as a supply of the product of {gene}, and a supply of the product is not applied to a gain-of-function form, where {why}.")
# Donor avoids withdrawn after the second reading of 1 Dec 2026 (a list of pairs of the donor module, which is frozen and not edited). The module puts a gene on the route that makes a donor from
# a sugar when one of its reactions has a phosphate of the sugar among its participants on either side; a gene that only MAKES that phosphate lies above the entry of the sugar, which the sugar
# bypasses. A withdrawn pair is in no table, is not promoted to a lead in group 3, and is counted in the accounting. `records_checked` are the entries of UniProt that the reader opened.
DONOR_AVOIDS_WITHDRAWN = (
    {"gene": "GNPNAT1", "family": "n_acetylglucosamine", "item": "N-acetylglucosamine", "reason": "own_activation_route", "withdrawn": "1 Dec 2026, second reader",
     "finding": "N-acetylglucosamine from food is phosphorylated by N-acetylglucosamine kinase (NAGK) to N-acetylglucosamine 6-phosphate, which is the product of GNPNAT1, so the sugar enters the route below "
                "the step of GNPNAT1 and can bypass it; it cannot bypass PGM3, the next step.",
     "records_checked": ("UniProt Q96EK6 (GNPNAT1): glucosamine 6-phosphate + acetyl-CoA = N-acetylglucosamine 6-phosphate, step 1 of 2 of the route to N-acetylglucosamine 1-phosphate",
                         "UniProt Q9UJ70 (NAGK): converts N-acetylglucosamine from nutritional sources into N-acetylglucosamine 6-phosphate",
                         "UniProt O95394 (PGM3): converts N-acetylglucosamine 6-phosphate into the 1-phosphate, step 2 of 2")},
)
# The other pairs that the donor module disqualifies because the gene lies on the route of a sugar or regulates it, each checked on 1 Dec 2026 against the entry of UniProt of the gene and kept:
# the enzyme takes up the named sugar or its phosphate (or, for GMPPA, regulates the enzyme that does), so the sugar does not bypass the defect.
DONOR_ROUTE_PAIRS_CHECKED = {
    ("CRPPA", "ribitol"): "UniProt A4D126: makes CDP-ribitol from D-ribitol 5-phosphate",
    ("FCSK", "fucose"): "UniProt Q8N0W3: beta-L-fucose + ATP = beta-L-fucose 1-phosphate",
    ("GALE", "galactose"): "UniProt Q14376: UDP-glucose = UDP-galactose, critical in the Leloir pathway of galactose catabolism",
    ("GALK1", "galactose"): "UniProt P51570: alpha-D-galactose + ATP = alpha-D-galactose 1-phosphate",
    ("GALM", "galactose"): "UniProt Q96C23: alpha-D-galactose = beta-D-galactose, the supply of the alpha form for GALK1",
    ("GALT", "galactose"): "UniProt P07902: alpha-D-galactose 1-phosphate + UDP-glucose = alpha-D-glucose 1-phosphate + UDP-galactose",
    ("GMPPA", "mannose"): "UniProt Q96IJ6: regulatory subunit that reduces the activity of GMPPB (no reaction of its own)",
    ("GMPPB", "mannose"): "UniProt Q9Y5P6: alpha-D-mannose 1-phosphate + GTP = GDP-mannose",
    ("PGM3", "n_acetylglucosamine"): "UniProt O95394: N-acetylglucosamine 6-phosphate to the 1-phosphate, step 2 of 2",
    ("PMM2", "mannose"): "UniProt O15305: alpha-D-mannose 1-phosphate = D-mannose 6-phosphate, step 2 of 2 of GDP-mannose from fructose 6-phosphate",
}
# Predicted leads that the owner withdrew on 1 Dec 2026 (the answer "withdraw" to the question on the five clearest). The third reading judged each of them biochemically wrong or misleading, and the
# builder re-checked them against the entries of UniProt and ChEMBL named below and against the record of calcium for TMEM165. A withdrawn lead is in no table: it is not shown in group 3 and it is not
# a tried-or-avoid row either, because the finding is a reading of this project and not a published report. The rule that listed the lead is not edited, and the other predicted rows that the reader
# doubted stay in group 3. Each lead is named by its gene and the identifier of its library item, so that it goes in every form of the gene (each of the five genes has one form).
PREDICTIONS_WITHDRAWN = (
    {"gene": "B4GALT1", "library_id": "T4:07891", "item": "N-acetylglucosamine", "decided": "1 Dec 2026, owner",
     "finding": "N-acetylglucosamine is the acceptor that the enzyme puts galactose on, so more of it does not restore the transfer of galactose.",
     "records_checked": ("UniProt P15291 (B4GALT1): transfers galactose from UDP-galactose to the terminal N-acetylglucosamine of glycans and glycolipids; N-acetyl-D-glucosamine + UDP-alpha-D-galactose is one of its reactions",)},
    {"gene": "GALE", "library_id": "T4:01535", "item": "haloprogin", "decided": "1 Dec 2026, owner",
     "finding": "The only record of haloprogin on UDP-galactose 4-epimerase is as an inhibitor, and GALE is the enzyme that is deficient.",
     "records_checked": ("ChEMBL: haloprogin on UDP-galactose 4-epimerase is recorded as an inhibitor with an IC50 of 500 nM",)},
    {"gene": "SLC26A2", "library_id": "T4:12392", "item": "iodide", "decided": "1 Dec 2026, owner",
     "finding": "Iodide is one of several anions that the transporter exchanges, so more iodide competes with sulfate and brings none.",
     "records_checked": ("UniProt P50443 (SLC26A2): exchange of sulfate and oxalate for chloride, and of bromide, nitrate and iodide for chloride",)},
    {"gene": "SRD5A3", "library_id": "T4:00686", "item": "azelaic acid", "decided": "1 Dec 2026, owner",
     "finding": "Azelaic acid is not a substrate, a product or a cofactor of the enzyme.",
     "records_checked": ("UniProt Q9H8P0 (SRD5A3): reactions of the reduction of polyprenal to dolichal and of 3-oxo-5-alpha-steroids, none with azelaic acid",)},
    {"gene": "TMEM165", "library_id": "T4:07952", "item": "calcium", "decided": "1 Dec 2026, owner",
     "finding": "The records show a rescue of the glycosylation defect by manganese, and none shows a rescue by calcium.",
     "records_checked": ("PMID 28270545: manganese supplementation was sufficient to rescue normal glycosylation, and the abstract does not mention calcium",)},
    {"gene": "TMEM165", "library_id": "T4:06900", "item": "calcium gluconate", "decided": "1 Dec 2026, owner",
     "finding": "The records show a rescue of the glycosylation defect by manganese, and none shows a rescue by calcium.",
     "records_checked": ("PMID 28270545: manganese supplementation was sufficient to rescue normal glycosylation, and the abstract does not mention calcium",)},
)
STATUS_STATEMENTS = {
    "group1": "a treatment used in patients is on record",
    "group2": "laboratory rescue only",
    "group3": "predicted leads only",
    "symptom": "symptom treatments only",
    "none": "no lead meets the bar yet",
}
AVOID_SUFFIX = "; some treatments are on the tried-or-avoid list"
# The approval of an item that no library holds (the drug library has small molecules only: no antibody, no heparin, no class of drugs), looked up by hand in ChEMBL by its identifier on 1 Dec 2026,
# keyed by the pooling key of the item. Only an item whose ChEMBL record was read is here; every other item that no library holds says that its approval was not looked up.
APPROVALS_LOOKED_UP = {
    "name:denosumab": {"chembl_id": "CHEMBL1237023", "max_phase": 4, "looked_up": "1 Dec 2026, second reader"},
}
READER_NAMES = {"T4:10042": "sialic acid (N-acetylneuraminate)", "T4:01901": "uridine monophosphate (UMP)"}      # the few library names that a reader does not know or that read badly in lower case; the equivalence groups already carry reader names (L-fucose, D-galactose, manganese)

# the limit that every headline count of the facts file carries
FACT_LIMITS = {
    "genes": "The 198 genes of the version 3 CDG gene catalog; a gene is called established when the gene panels of the catalog rate it high evidence and candidate otherwise.",
    "forms": "One entry per disease form of the version 3 rescue map; evidence does not transfer between forms.",
    "rows_by_group": "Counts treatments on record in the evidence tables of this version (curated records of version 3, and the graded harvest once it exists); a gene with no row may simply be unstudied here.",
    "genes_by_group": "A gene is counted once per group; it measures what the evidence tables hold, not how well a gene is understood.",
    "genes_without_row": "No row in any of the four groups; this says that nothing meeting the rules is on record in these tables, not that nothing exists.",
    "forms_by_group": "A form is counted once per group; evidence is attached to the form that its source names.",
    "avoid_pairs": "Pairs that were tried and did not help, may harm, or must be restricted, from the evidence tables and from the donor-loading rules; absence of a pair does not make a treatment safe.",
    "safety_grades": "A grade summarises label-level information from US labels and public tables; it is not a clinical assessment, implies no dose and never shows that anything is safe.",
    "predicted_leads": "Leads of the frozen ranker that block D tests, after the display policy; the rule record is a past record on other diseases and not the chance that a lead works in CDG.",
    "sources": "A record is checked only when a script found it and its title or abstract names the gene or its disorder, or when it is on a list of records checked by hand; the others are listed as not yet checked, flagged or not found.",
    "record_checks": "The script looks at the identifier and at whether the title or abstract names the gene or a name of its disorder; it does not show that a record says what a row claims, and a flagged record may use another name.",
    "block_d": "Block D holds metabolic diseases only and is unseen for disease and gene, not for drug.",
    "curated": "The 33 curated treatments of version 3 are shown like other evidence and are flagged so that no test of a model can use them.",
    "tables": "The number of rows of each table of this build; the sources table has one row for each record that the other tables cite.",
    "evidence_read": "Rows of the evidence tables that were read: the curated records of version 3 and, once it exists, the graded harvest; one row can attach to several disease forms.",
    "set_aside": "Evidence rows that name no single gene of the 198, and record identifiers that are not PubMed or trial numbers or are retired; they are counted so that nothing is dropped without a trace.",
    "excluded": "Shown leads of the frozen ranker that the exclusion policy removed before any row was made, with the reason; a hormone is never offered as a supplement, whatever the ranker says.",
    "distinct": "Two different items that a reader would call by one name in one gene and form; the later one gets its library identifier added to its name.",
    "gain_of_function": "Predicted supply leads that a display rule hides for a form that the rescue map calls a gain of function; each is a tried-or-avoid row of this project's own rule, and no model, score or label changes.",
    "approval_lookups": "Items that no library holds and whose approval was looked up by hand in ChEMBL by identifier; every other such item says that its approval was not looked up.",
    "donor_withdrawn": "Disqualified pairs of the donor module that the second reader found wrong against the entries of UniProt; they are in no table, are not promoted to a lead, and the module itself is not edited.",
    "predictions_withdrawn": "Predicted leads that the owner withdrew on 1 Dec 2026 after a reader judged them biochemically wrong or misleading; they are in no table and no row, and the rule that listed them is not edited.",
    "audit_notes": "Sentences that a second reader wrote after reading the records, each stating one fact of its records; they are added to a row and change no group, level or order.",
    "audit_exclusions": "Evidence rows that the second reader set aside because the record does not bear out the row (another disease, no gene test, not a model of the condition, the effect that the row claims is not shown, or an item that names no drug); they are counted in the rows set aside and reach no group.",
    "audit_exclusion_reasons": "Records that the second reader found not to bear out an evidence row, counted once for each record and item and by the reason; a row that cites several records has one line for each of them, so a count here can be higher than the number of rows set aside.",
    "not_placed": "Evidence that reaches no group and no avoid entry: a patient row whose scope the source leaves open, a symptom row with no study design, no-benefit rows without a typed reason, and a registered trial with no results.",
}

# ---------------------------------------------------------------------------------------------------------------------------------- small helpers
EM_DASH = chr(0x2014)
PMID_RE = re.compile(r"[1-9][0-9]{0,8}")
NCT_RE = re.compile(r"NCT[0-9]{8}")
GRADES = grade_v5.GRADES
ORGAN_OF_REASON = {f"LABEL_ORGAN_{key}": organ for key, organ in grade_v5.ORGAN_FLAG_OF.items()} | {"DILI_LIVER": "liver", "MANGANESE_LIVER": "liver"}
BOXED = set(grade_v5.BOXED_REASONS)
METAL_REASONS = ("NUTRIENT_HAZARD", "METAL_NO_NOTE", "MANGANESE_LIVER")      # a metal never loses its hazard sentence, whichever track a row is graded in


def plain(text: str) -> str:
    """Text for a cell: tags removed, one space between words, no em dash."""
    return re.sub(r"\s+", " ", v4.clean_text(text or "")).replace(EM_DASH, "-").strip()


def norm_name(text: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", text or "")).strip().casefold()


def reader_name(name: str) -> str:
    """A library name for a reader: markup removed, a name written in capitals set in lower case, and `<element> atom` read as the element."""
    text = plain(name)
    if text.isupper():
        text = text.lower()
    return re.sub(r" atom$", "", text)


def source_name(name: str) -> str:
    """The name of an item that no library holds, as its source wrote it: a name in capitals whose words are all short is an acronym or a code (ACTH, G-CSF, IVIG, NMN, AAV-FKRP, AAV2/8-GNPTAB) and
    keeps its case, and one with a word of seven letters or more is set in lower case like a library name."""
    text = plain(name)
    if text.isupper() and max((len(run) for run in re.findall(r"[^\W\d_]+", text)), default=0) >= 7:
        text = text.lower()
    return re.sub(r" atom$", "", text)


def capital(text: str) -> str:
    return text[:1].upper() + text[1:]


def fold_name(text: str) -> str:
    """A name for matching: markup removed, Greek letters spelled out, accents removed, lower case (the audit files are ASCII, a table may show a beta)."""
    spelled = "".join(GREEK_LETTERS.get(c, c) for c in plain(text))
    return re.sub(r"\s+", " ", unicodedata.normalize("NFKD", spelled).encode("ascii", "ignore").decode("ascii")).strip().casefold()


def words(text: str) -> int:
    return len(text.split())


def split_cell(cell: str) -> list[str]:
    return [part.strip() for part in (cell or "").split(";") if part.strip()]


def level_number(text: str) -> int:
    value = (text or "").upper().lstrip("E")
    return int(value) if value.isdigit() else 0


def to_float(text) -> float:
    try:
        return float(text)
    except (TypeError, ValueError):
        return 0.0


def built_utc() -> str | None:
    epoch = os.environ.get("SOURCE_DATE_EPOCH", "")
    return dt.datetime.fromtimestamp(int(epoch), tz=dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ") if epoch.isdigit() else None


def relative(path: Path) -> str:
    try:
        return Path(path).resolve().relative_to(REPO.resolve()).as_posix()
    except ValueError:
        return Path(path).name


# ---------------------------------------------------------------------------------------------------------------------------------- the units: gene and disease form
@dataclass(frozen=True)
class Unit:
    gene: str
    form: str
    cls: str        # recessive, dominant, somatic, X-linked or not_resolved
    status: str     # established or candidate

    @property
    def inheritance(self) -> str:
        return INHERITANCE_WORDS[self.cls]


def load_units() -> list[Unit]:
    """The 209 disease forms of the 198 genes, in the order of the form loader of the harvest (gene, then form label)."""
    forms = harvest_terms.load_forms()
    universe = pd.read_csv(UNIVERSE, dtype=str, keep_default_na=False, usecols=["gene", "panel_evidence_tier"])
    tier = dict(zip(universe["gene"], universe["panel_evidence_tier"]))
    units = [Unit(g, f, consolidation.inheritance_class(raw), "established" if tier[g] == "panel-high-evidence" else "candidate")
             for g, f, raw in zip(forms["gene"], forms["form"], forms["form_inheritance"])]
    if len(units) != N_FORMS or len({u.gene for u in units}) != N_GENES:
        raise ValueError(f"expected {N_FORMS} forms of {N_GENES} genes, found {len(units)} forms of {len({u.gene for u in units})} genes")
    return units


# ---------------------------------------------------------------------------------------------------------------------------------- the items: libraries, equivalence groups, policy
class ItemCatalog:
    """What the version 4 libraries say about an item: its pooling key, its name for a reader, its approval and the exclusion policy of the version 4 CDG tables."""

    def __init__(self, library_dir: Path = LIBRARY_DIR):
        drug = pd.read_csv(library_dir / "L_drug_approved_v4.csv", dtype=str).fillna("")
        nutrient = pd.read_csv(library_dir / "L_nutr_clean_v4.csv", dtype=str).fillna("")
        equivalence = pd.read_csv(library_dir / "equivalence_v4.csv", dtype=str).fillna("")
        self.drug_meta, _ = v4.build_atlas_drug_groups(drug)           # the version 4 drug grouping and exclusion flags, stereo safe
        self.drug_chebi = dict(zip(drug["therapeutic_id"], drug["chebi_id"]))
        self.drug_name = {tid: plain(name) for tid, name in zip(drug["therapeutic_id"], drug["name"])}
        self.nutrient_name = {tid: plain(name) for tid, name in zip(nutrient["therapeutic_id"], nutrient["name"])}
        self.nutrient_chebi = dict(zip(nutrient["therapeutic_id"], nutrient["chebi_id"]))
        self.group_of = dict(zip(equivalence["therapeutic_id"], equivalence["group_id"]))
        self.group_name = dict(zip(equivalence["group_id"], equivalence["group_name"]))
        members: dict[str, list[str]] = defaultdict(list)
        for tid, gid in zip(equivalence["therapeutic_id"], equivalence["group_id"]):
            members[gid].append(tid)
        self.group_members = {gid: sorted(ids) for gid, ids in members.items()}
        self.absorbed = {k.casefold() for k in curated.NOT_ABSORBED}
        self.waste = {k.casefold() for k in curated.TOXIC_OR_WASTE}
        self.atc = {tid: set(curated.atc_codes(cell)) for frame in (drug, nutrient) for tid, cell in zip(frame["therapeutic_id"], frame["atc_codes"])}
        drug_groups: dict[str, list[str]] = defaultdict(list)
        for tid, meta in self.drug_meta.items():
            drug_groups[meta["group_key"]].append(tid)
        self.drug_group_members = {key: sorted(ids) for key, ids in drug_groups.items()}

    def in_drug(self, tid: str) -> bool:
        return tid in self.drug_meta

    def in_nutrient(self, tid: str) -> bool:
        return tid in self.nutrient_name

    def scored(self, tid: str) -> bool:
        return self.in_drug(tid) or self.in_nutrient(tid)

    def key_of(self, tid: str) -> str:
        """The key that pools aliases: the equivalence group, else the drug group (salts of one drug, epimers apart), else the library identifier."""
        if tid in self.group_of:
            return self.group_of[tid]
        if tid in self.drug_meta:
            return self.drug_meta[tid]["group_key"]
        return tid

    def library_name(self, tid: str) -> str:
        return self.drug_name.get(tid) or self.nutrient_name.get(tid) or ""

    def name_of(self, tid: str, fallback: str = "") -> str:
        """The name of an item for a reader: the reader table, else the name of its equivalence group, else its library name, else the name that the source wrote."""
        if tid in READER_NAMES:
            return READER_NAMES[tid]
        if tid in self.group_of:
            return reader_name(self.group_name[self.group_of[tid]])
        return reader_name(self.library_name(tid) or fallback)

    def name_of_key(self, key: str, fallback: str = "") -> str:
        if key in self.group_name:
            return reader_name(self.group_name[key])
        if key.startswith("T4:"):
            return self.name_of(key, fallback)
        if key.startswith("name:"):
            return source_name(fallback or key[5:])
        return reader_name(fallback or key)

    def approval_of(self, tid: str) -> str:
        """The approval of a drug: ChEMBL phase 4 when a ChEMBL record of the drug group says so, else approved somewhere and not confirmed."""
        meta = self.drug_meta.get(tid)
        return APPROVAL_PHASE4 if meta and meta["approval_basis"] == "chembl_35_max_phase_4" else APPROVAL_UNCONFIRMED

    def representative_id(self, key: str, seen: list[str]) -> str:
        """The identifier shown for a pooled item, one in a scored library when there is one: the one that its records carry most often, else the member of its group with the shortest name."""
        carried = [i for i in seen if i]
        members = self.group_members.get(key, [])
        pool = ([i for i in dict.fromkeys(carried) if self.scored(i)] or [i for i in members if self.scored(i)] or list(dict.fromkeys(carried)) or members)
        if not pool:
            return key
        counts = Counter(carried)
        return sorted(pool, key=lambda i: (-counts.get(i, 0), len(self.library_name(i) or "~" * 99), i))[0]

    def same_item(self, tid: str) -> list[str]:
        """The library identifiers of the item behind an identifier: the members of its equivalence group, else the members of its drug group (the salts of one drug), else itself."""
        if tid in self.group_of:
            return self.group_members[self.group_of[tid]]
        if tid in self.drug_meta:
            return self.drug_group_members[self.drug_meta[tid]["group_key"]]
        return [tid]

    def is_hormone(self, tid: str) -> bool:
        """A hormone by the ATC class of any library row of the item, or by any of their names or the name of the equivalence group (`rules_v5`)."""
        members = self.same_item(tid)
        names = [self.library_name(m) for m in members] + ([self.group_name[self.group_of[tid]]] if tid in self.group_of else [])
        return curated.is_hormone(names, {code for m in members for code in self.atc.get(m, ())})

    def exclusion_reason(self, tid: str, track: str, gene: str, family: str) -> str | None:
        """Why a predicted lead is not offered, by the version 4 policy and the dictionaries of `rules_v5`; None when it stays.
        A hormone is never offered, in either track."""
        if self.is_hormone(tid):
            return curated.HORMONE_REASON
        if track == "drug":
            meta = self.drug_meta.get(tid)
            if meta is None:
                return "not in the drug library"
            for flag, reason in (("cytotoxic", "cytotoxic or immunosuppressant"), ("withdrawn", "withdrawn"), ("skeleton_only", "approved only through a skeleton match"),
                                 ("not_human", "not a human medicine"), ("topical_non_sys", "topical antiseptic or insecticide")):
                if meta[flag]:
                    return reason
            name, chebi = meta["name"], self.drug_chebi.get(tid, "")
        else:
            name, chebi = self.nutrient_name.get(tid, ""), self.nutrient_chebi.get(tid, "")
            if v4.TRACK_B_NON_NUTRIENT_RX.match(name):
                return "not a supplementable nutrient (version 4 list)"
            if curated.PHOSPHATE_ESTER.search(name):
                return "phosphate ester, not taken up as such"
            if curated.NOT_A_SUPPLEMENT.search(name):
                return "metabolite or model species, not a supplement"
        low = name.casefold()
        if low in self.absorbed:
            return "not absorbed"
        if low in self.waste:
            return "toxic end product or waste"
        if any(re.match(rf"{element}\b", low) for element in curated.NOT_A_NUTRIENT):
            return "element without a nutrient role"
        if curated.is_by_product(chebi):
            return "leaving group or by-product"
        if gene in curated.DEGRADATIVE_GENES and family == "supply":
            return "product of a gene whose enzyme degrades its substrate"
        return None


# ---------------------------------------------------------------------------------------------------------------------------------- the safety layer
@dataclass(frozen=True)
class GradeResult:
    grade: str
    reasons: tuple
    sentences: tuple
    states: tuple
    organ_flags: tuple
    label_ids: tuple
    main_list: bool
    boxed: bool
    organ_match: bool
    graded: bool


class Safety:
    """`grade_v5.grade` for every row, with the merge of the grades of the members of an equivalence group or of a combination (the worst grade and the union of the reasons)."""

    def __init__(self, catalog: ItemCatalog):
        self.catalog = catalog
        self.tables = grade_v5.load_tables()
        self.class_organ = {reason: needed for rule in self.tables.classes for needed, reason in zip(rule.requires, rule.reason_ids)}
        self.organ_reasons = {r for r in ORGAN_OF_REASON if r != "MANGANESE_LIVER"} | set(self.class_organ)

    def rank(self, flag: str) -> tuple:
        """The place of a reason in an answer: the fixed order of the safety layer."""
        base = flag.split(":")[0]
        for position, key in enumerate(grade_v5.REASON_ORDER):
            if base == key or (key.endswith("_") and base.startswith(key)):
                return (position, flag)
        return (len(grade_v5.REASON_ORDER), flag)

    def member_ids(self, key: str, seen: list[str], components: list[str] | None = None) -> tuple[list[str], bool]:
        """The library identifiers to grade for a pooled item, and whether every part of the item could be reached (a combination needs all its components)."""
        if key.startswith("combo:"):
            ids: list[str] = []
            complete = bool(components)
            for component in components or []:
                part, ok = self.member_ids(component, [])
                ids += part
                complete = complete and ok
            return sorted(set(ids)), complete
        if key in self.catalog.group_members:
            ids = [t for t in self.catalog.group_members[key] if self.catalog.scored(t)]
        else:
            ids = sorted({t for t in [*seen, key] if t.startswith("T4:") and self.catalog.scored(t)})
        return ids, bool(ids)

    def _track(self, tid: str, preferred: str | None) -> str | None:
        in_drug, in_nutrient = self.catalog.in_drug(tid), self.catalog.in_nutrient(tid)
        if preferred == "drug" and in_drug:
            return "drug"
        if preferred == "nutrient" and in_nutrient:
            return "nutrient"
        return None if (in_drug and in_nutrient) else ("drug" if in_drug else "nutrient")

    def grade(self, members: list[str], complete: bool, gene: str, form: str, group, basis: str, preferred_track: str | None) -> GradeResult:
        results, metal = [], []
        for tid in members:
            track = self._track(tid, preferred_track)
            try:
                results.append(grade_v5.grade(tid, gene, form, group, basis, track=track, tables=self.tables))
                if track == "drug" and tid in self.tables.nutrients and self.tables.nutrients[tid].is_metal:
                    nutrient_side = grade_v5.grade(tid, gene, form, group, basis, track="nutrient", tables=self.tables)
                    metal += [r for r in nutrient_side.reasons if r.split(":")[0] in METAL_REASONS]
            except KeyError:
                complete = False
        if not results:
            return GradeResult("S3", (NOT_GRADED_CODE,), (NOT_GRADED_SENTENCE,), (NOT_GRADED_STATE,), (), (NOT_GRADED_STATE,), True, False, False, False)
        grade = max(results, key=lambda g: GRADES.index(g.grade)).grade
        if metal and GRADES.index(grade) < GRADES.index("S3"):
            grade = "S3"
        reasons = sorted({r for g in results for r in g.reasons} | set(metal), key=self.rank)
        states = list(dict.fromkeys(s for g in results for s in g.states))
        if not complete:
            grade = "S3" if GRADES.index(grade) < GRADES.index("S3") else grade
            reasons.append(NOT_GRADED_CODE)
            states.append(NOT_GRADED_STATE)
        sentences = tuple(NOT_GRADED_SENTENCE if r == NOT_GRADED_CODE else grade_v5.sentence(self.tables, r) for r in reasons) or (self.tables.sentences[f"GRADE_{grade}"],)
        organs = sorted({ORGAN_OF_REASON.get(r) or self.class_organ.get(r, "") for r in reasons} - {""})
        labels = sorted({self.tables.drugs[tid].label_set_id for g in results for tid in g.item_ids if "drug" in g.tracks and tid in self.tables.drugs
                         and self.tables.drugs[tid].label_found and self.tables.drugs[tid].label_set_id})
        return GradeResult(grade, tuple(reasons), sentences, tuple(states), tuple(organs), tuple(labels) or (NO_LABEL,), all(g.main_list for g in results),
                           any(r in BOXED for r in reasons), any(r in self.organ_reasons for r in reasons), True)


def merge_grades(parts: list[GradeResult], safety: Safety) -> GradeResult:
    """Two grades of one predicted row (the same item offered in two tracks): the worse grade and the union of the reasons."""
    if len(parts) == 1:
        return parts[0]
    worst = max(parts, key=lambda g: GRADES.index(g.grade))
    reasons = tuple(sorted({r for g in parts for r in g.reasons}, key=safety.rank))
    labels = tuple(sorted({label for g in parts for label in g.label_ids if label != NO_LABEL})) or (NO_LABEL,)
    return GradeResult(worst.grade, reasons, tuple(NOT_GRADED_SENTENCE if r == NOT_GRADED_CODE else grade_v5.sentence(safety.tables, r) for r in reasons) or worst.sentences,
                       tuple(dict.fromkeys(s for g in parts for s in g.states)), tuple(sorted({o for g in parts for o in g.organ_flags})), labels, all(g.main_list for g in parts),
                       any(g.boxed for g in parts), any(g.organ_match for g in parts), all(g.graded for g in parts))


# ---------------------------------------------------------------------------------------------------------------------------------- the evidence
def read_evidence(path: Path, basis: str, ids_from_position: bool = False) -> pd.DataFrame:
    """An evidence table with the columns of the consolidated table (the graded harvest and the curated additions have the same columns), each row marked with its basis.

    A row without an identifier gets `curated:<n>`, n being its position among the data rows, when `ids_from_position` is set (the curated additions); the verification script of the
    cited records gives such a row the same identifier."""
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    missing = [c for c in consolidation.COLUMNS if c not in frame.columns]
    if missing:
        raise ValueError(f"{Path(path).name} lacks the columns of the evidence table: {missing}")
    frame = frame[list(consolidation.COLUMNS)].copy()
    if ids_from_position:
        frame["consolidated_row_id"] = [rid or f"curated:{n}" for n, rid in enumerate(frame["consolidated_row_id"], start=1)]
    frame["evidence_basis_of_row"] = basis
    return frame


def load_evidence(consolidated: Path = CONSOLIDATED, graded: Path | None = GRADED, additions: Path | None = CURATED_ADDITIONS) -> tuple[pd.DataFrame, list[dict]]:
    """The evidence rows that the tables are built from, and the list of the sources that were used.

    The curated records of version 3, the curated additions of version 5 (a file that has the columns of the evidence table; it carries the basis of the curated records, because the
    spec has no word for a curated record of version 5) and the graded harvest, the last two only when their files exist."""
    sources = [(Path(consolidated), BASIS_CURATED, False, "curated records of version 3")]
    if additions is not None and Path(additions).exists():
        sources.append((Path(additions), BASIS_CURATED, True, "curated additions of version 5, checked against their records on 30 Nov and 1 Dec 2026"))
    if graded is not None and Path(graded).exists():
        sources.append((Path(graded), BASIS_GRADED, False, "graded literature"))
    frames, used = [], []
    for path, basis, from_position, what in sources:
        frame = read_evidence(path, basis, from_position)
        frames.append(frame)
        used.append({"name": path.name, "path": relative(path), "basis": basis, "what": what, "rows": int(len(frame)), "sha256": io_v5.sha256_file(path)})
    table = pd.concat(frames, ignore_index=True)
    repeated = sorted(table["consolidated_row_id"][table["consolidated_row_id"].duplicated()].unique())
    if repeated:
        raise ValueError(f"row identifiers used twice in the evidence tables: {repeated[:5]}")
    return table, used


def target_forms(row: dict, forms: list[Unit]) -> tuple[list[Unit], str]:
    """The forms of a gene that an evidence row attaches to, with the key of the caveat that says why (empty when the row names its form)."""
    by_label = {u.form: u for u in forms}
    for label in (row["form_label"], row["form"]):
        if label in by_label:
            return [by_label[label]], ""
    cls = row["form"] if row["form"] in INHERITANCE_WORDS else "not_resolved"
    if cls == "not_resolved":
        return forms, ("form_unresolved" if len(forms) > 1 else "")
    same = [u for u in forms if u.cls == cls]
    if len(same) == 1:
        return same, ""
    return (same, "form_ambiguous") if same else (forms, "form_unmatched")


def typed_record_ids(cell: str) -> tuple[list[str], list[str]]:
    """(`PMID:` and `NCT:` identifiers to cite, identifiers that are not cited): a retired identifier and any other kind of identifier are never cited."""
    kept, dropped = [], []
    for raw in split_cell(cell):
        bare = raw.split(":", 1)[1].strip() if raw.upper().startswith(("PMID:", "NCT:")) else raw
        if bare in consolidation.RETIRED_PMIDS:
            dropped.append(raw)
        elif PMID_RE.fullmatch(bare):
            kept.append(f"PMID:{bare}")
        elif NCT_RE.fullmatch(bare):
            kept.append(f"NCT:{bare}")
        else:
            dropped.append(raw)
    return list(dict.fromkeys(kept)), dropped


def record_marks(cell: str) -> dict[str, str]:
    """The marks that a script wrote for the records of a row (`id=checked`), keyed by the typed identifier."""
    out = {}
    for token in split_cell(cell):
        ident, _, mark = token.partition("=")
        typed, _ = typed_record_ids(ident)
        if typed and mark.strip():
            out[typed[0]] = mark.strip().replace("_", " ")
    return out


def merge_marks(into: dict[str, str], new: dict[str, str]) -> None:
    """Keep the worst mark of a record: a problem found by a script beats a check, a check beats none."""
    for token, mark in new.items():
        old = into.get(token)
        if old is None or (mark in CHECK_PROBLEMS and (old not in CHECK_PROBLEMS or CHECK_PROBLEMS.index(mark) < CHECK_PROBLEMS.index(old))):
            into[token] = mark


def record_state(token: str, mark: str, checked: dict, results=()) -> str:
    """The check result of a cited record, from the results of the verification script for the rows that cite it (`results`), the mark of the evidence table and the lists checked by hand.

    A record that is retracted or not found is never `checked`; a record is `checked` when the script passed it for at least one of the rows, or the mark says so, or it is on a checked list;
    otherwise a title that does not name the gene or its disorder is `title mismatch`, and a record that nothing has checked is `not yet checked`."""
    kind, ident = token.split(":", 1)
    found = {r for r in results if r}
    for problem in ("retracted", "not found"):
        if problem in found or mark == problem:
            return problem
    if "checked" in found or mark == "checked" or (kind, ident) in checked:
        return "checked"
    return "title mismatch" if "title mismatch" in found or mark == "title mismatch" else CHECK_NOT_YET


def row_state(token: str, results, mark: str, checked: dict) -> str:
    """What a row of a table shows for a record: the verdict of the verification script for the rows that the table row rests on when it has one (the script knows the gene, so its verdict
    wins over a mark or a list that goes by the identifier alone), else the mark or the lists checked by hand."""
    return record_state(token, "", {}, results) if any(results) else record_state(token, mark, checked)


@dataclass
class Verification:
    """What `evidence/verify_cited_records_v5.py` found: for each record its title, year and result, and for each citing row and record the result for that row."""
    records: dict = field(default_factory=dict)       # typed identifier -> {"title", "year", "check_result"}
    rows: dict = field(default_factory=dict)          # (row identifier, typed identifier) -> result for that row


def year_text(text: str) -> str:
    match = re.fullmatch(r"\s*(\d{4})(?:\.0)?\s*", text or "")
    return match.group(1) if match else ""


def load_verification(records_path: Path | None = CITED_RECORDS, rows_path: Path | None = CITED_ROWS) -> Verification:
    """The result of the verification script, or nothing when its files do not exist (every record is then `not yet checked` unless a mark or a checked list says otherwise)."""
    out = Verification()
    if records_path is not None and Path(records_path).exists():
        frame = pd.read_csv(records_path, dtype=str, keep_default_na=False)
        for token, title, year, result in zip(frame["record_id"], frame["title"], frame["year"], frame["check_result"]):
            out.records[token] = {"title": plain(title), "year": year_text(year), "check_result": result}
    if rows_path is not None and Path(rows_path).exists():
        frame = pd.read_csv(rows_path, dtype=str, keep_default_na=False)
        for row_id, token, result in zip(frame["row_id"], frame["record_id"], frame["check_result"]):
            out.rows[(row_id, token)] = result
    unknown = sorted({*out.rows.values(), *(r["check_result"] for r in out.records.values())} - set(CHECK_WORDS))
    if unknown:
        raise ValueError(f"results of the verification script that are not words of the spec: {unknown}")
    return out


@dataclass
class Citations:
    """The evidence rows that each cited record is cited through, for the table rows that are made, and how many of those rows carry a flagged record."""
    rows: dict = field(default_factory=lambda: defaultdict(set))       # typed identifier -> identifiers of evidence rows
    marks: dict = field(default_factory=dict)                          # typed identifier -> the worst mark of those rows
    flagged_rows: int = 0                                              # table rows with at least one record whose title does not name the gene or its disorder


def row_states(ctx: "Context", used: list[dict], ids: list[str], cites: Citations | None = None) -> dict[str, str]:
    """The state of each record of a table row, from the evidence rows that the table row rests on; the rows and marks are added to `cites`."""
    states = {}
    for token in ids:
        citing = [r for r in used if token in split_cell(r["record_ids"])]
        marks: dict[str, str] = {}
        for r in citing:
            merge_marks(marks, r["marks"])
        states[token] = row_state(token, [ctx.verification.rows.get((r["row_id"], token)) for r in citing], marks.get(token, ""), ctx.checked)
        if cites is not None:
            cites.rows[token] |= {r["row_id"] for r in citing}
            merge_marks(cites.marks, marks)
    if cites is not None and "title mismatch" in states.values():
        cites.flagged_rows += 1
    return states


def intervention_key(row: dict, catalog: ItemCatalog) -> str:
    """The key that pools the aliases of an item: the equivalence group, else the library identifier (through its drug group), else the unmapped identifier, else the normalised name."""
    if row["item_key"].startswith("combo:") or row["combination_components"]:
        return row["item_key"] or "combo:" + "+".join(sorted(split_cell(row["combination_components"])))
    if row["equivalence_group"]:
        return row["equivalence_group"]
    if row["library_id"]:
        return catalog.key_of(row["library_id"])
    if row["unmapped_id"]:
        return row["unmapped_id"]
    return "name:" + norm_name(row["intervention_as_written"])


def excluded_by_audit(raw: dict, ids: list[str], exclusions: list[dict]) -> list[int]:
    """The positions of the audit exclusions that name this evidence row (its gene, a record that it cites and the name of its item as written, as a library holds it or as its key names it).

    An evidence row that cites several records has one exclusion for each of them, so that every record of a row that is set aside has been read and found not to bear it out."""
    names = {fold_name(raw["intervention_as_written"]), fold_name(raw["library_name"]), fold_name(raw["item_key"][5:] if raw["item_key"].startswith("name:") else "")} - {""}
    return [position for position, e in enumerate(exclusions) if e["gene"] == raw["gene"] and e["record_id"] in ids and fold_name(e["intervention"]) in names]


def prepare_rows(frame: pd.DataFrame, units: list[Unit], catalog: ItemCatalog, exclusions: list[dict] | None = None) -> tuple[list[dict], dict]:
    """One input row of `groups_v5.assign` for every evidence row and form that it attaches to, and a count of what was set aside.

    An evidence row that audit exclusions name (its records do not bear it out) is set aside and counted once, whatever the number of its exclusions.
    An exclusion that names no row stops the build, and so does a set-aside row that cites a record that no exclusion names: the row would take the support of that record with it."""
    by_gene: dict[str, list[Unit]] = defaultdict(list)
    for unit in units:
        by_gene[unit.gene].append(unit)
    rows: list[dict] = []
    aside: Counter = Counter()
    used_exclusions: Counter = Counter()
    left_records: list[str] = []
    for position, raw in enumerate(frame.to_dict("records")):
        gene = raw["gene"]
        if gene not in by_gene:
            aside["rows without a single gene of the 198"] += 1
            continue
        forms, caveat = target_forms(raw, by_gene[gene])
        ids, dropped = typed_record_ids(raw["record_ids"])
        if exclusions:
            hits = excluded_by_audit(raw, ids, exclusions)
            if hits:
                aside[EXCLUDED_AFTER_AUDIT] += 1
                used_exclusions.update(hits)
                named = {exclusions[h]["record_id"] for h in hits}
                left_records += [f"{gene} {raw['intervention_as_written']} {i}" for i in ids if i not in named]
                continue
        aside["identifiers that are neither PMID nor NCT, or are retired (not cited)"] += len(dropped)
        key = intervention_key(raw, catalog)
        level = raw["e_level_derived"] or raw["e_level_source"]
        quote = raw["quote"] if raw["quote"] and words(raw["quote"]) <= MAX_QUOTE_WORDS else ""
        for unit in forms:
            rows.append({
                "gene": gene, "form": unit.form, "intervention_key": key, "intervention": raw["intervention_as_written"], "design": raw["design"], "direction": raw["direction"],
                "outcome_kind": raw["outcome_kind"], "scope": SCOPE_WORDS.get(raw["scope"], ""), "negative_evidence_type": raw["negative_evidence_type"], "e_level": level,
                "record_ids": ";".join(ids), "scope_basis": "stated" if raw["scope"] in SCOPE_WORDS else "", "form_caveat": caveat, "order": position,
                "kind": raw["kind"], "n_treated": raw["n_treated"], "variants": raw["variants_concerned"], "quote": quote, "basis": raw["evidence_basis_of_row"],
                "library_id": raw["library_id"], "library_name": raw["library_name"], "components": split_cell(raw["combination_components"]), "row_id": raw["consolidated_row_id"],
                "curated": raw["from_curated_truth_set"] == "True", "matches_curated": raw["matches_curated_truth_pair"] == "True", "regrade": split_cell(raw["regrade_reasons"]),
                "design_basis": raw["design_basis"], "marks": record_marks(raw["record_marks"]), "written": raw["intervention_as_written"],
            })
    unused = [f"{e['gene']} {e['record_id']} {e['intervention']}" for position, e in enumerate(exclusions or []) if not used_exclusions[position]]
    if unused:
        raise ValueError(f"an audit exclusion that names no evidence row stops the build: {unused}")
    if left_records:
        raise ValueError(f"an evidence row that audit exclusions set aside cites a record that no exclusion names, so the row would take its support away: {left_records}")
    inherit_scope(rows)
    return rows, dict(aside)


def inherit_scope(rows: list[dict]) -> None:
    """Fill the scope that a source leaves open, because `groups_v5` needs one.

    An open scope takes the one scope that the other rows of the same pair state.
    A laboratory-model row of a pair whose rows state none is read as aimed at the cause, because group 2 of the spec (worked in a laboratory model of this condition) has no scope condition.
    Any other row with an open scope keeps it open and so reaches no group."""
    pairs: dict[tuple, set] = defaultdict(set)
    for r in rows:
        if r["scope"]:
            pairs[(r["gene"], r["form"], r["intervention_key"])].add(r["scope"])
    for r in rows:
        if r["scope"]:
            continue
        stated = pairs.get((r["gene"], r["form"], r["intervention_key"]), set())
        if len(stated) == 1:
            r["scope"], r["scope_basis"] = next(iter(stated)), "inherited"
        elif not stated and r["design"] in groups_v5.MODEL_DESIGNS:
            r["scope"], r["scope_basis"] = CAUSE, "model"


def strongest_first(rows: list[dict]) -> list[dict]:
    return sorted(rows, key=lambda r: (-level_number(r["e_level"]), ordering_v5.design_rank(r["design"]), r["row_id"]))


def pick_kind(rows: list[dict], catalog: ItemCatalog, ids: list[str]) -> tuple[str, bool]:
    """The kind of an item and whether it is known: the least approved kind that its records name, else the one that its library flags give, else `investigational` (not known)."""
    kinds = {r["kind"] for r in rows if r["kind"] in KIND_WORDS}
    for kind in KIND_CAUTION_ORDER:
        if kind in kinds:
            return kind, True
    if any(catalog.in_nutrient(i) for i in ids):
        return "nutrient", True
    if any(catalog.in_drug(i) for i in ids):
        return "approved drug", True
    return UNKNOWN_KIND, False


def approval_and_note(kind: str, catalog: ItemCatalog, ids: list[str], component_status: list[str] | None = None, parts_unknown: bool = False) -> tuple[str, str]:
    """(the approval status of an item, the key of the caveat about it or an empty string).

    An approved drug has ChEMBL phase 4 when a library drug of the item has it. An item that is in no drug library cannot have a ChEMBL phase, so its status is not confirmed and the caveat
    says that this project did not look the approval up (a combination with a part that no library holds says the same). A library drug whose ChEMBL record does not show phase 4 says that
    ChEMBL does not confirm it. A combination of library medicines that all have phase 4 has phase 4 (each medicine is approved), and a part that is a supplement is a supplement."""
    if kind == "nutrient":
        return APPROVAL_SUPPLEMENT, ""
    if kind in ("investigational", "biologic", "gene or cell therapy"):
        return APPROVAL_INVESTIGATIONAL, ""
    if kind == "diet":
        return APPROVAL_NOT_MEDICINE, ""
    if kind == "combination":
        status = set(component_status or [])
        if APPROVAL_INVESTIGATIONAL in status:
            return APPROVAL_INVESTIGATIONAL, ""
        if parts_unknown or not status:
            return APPROVAL_UNCONFIRMED, "approval_not_looked_up"
        if status <= {APPROVAL_SUPPLEMENT}:
            return APPROVAL_SUPPLEMENT, ""
        if status <= {APPROVAL_PHASE4, APPROVAL_SUPPLEMENT}:
            return APPROVAL_PHASE4, ""
        return APPROVAL_UNCONFIRMED, "approval_unconfirmed"
    drugs = [i for i in ids if catalog.in_drug(i)]
    if not drugs:
        return APPROVAL_UNCONFIRMED, "approval_not_looked_up"
    return (APPROVAL_PHASE4, "") if any(catalog.approval_of(i) == APPROVAL_PHASE4 for i in drugs) else (APPROVAL_UNCONFIRMED, "approval_unconfirmed")


def approval_for(kind: str, catalog: ItemCatalog, ids: list[str], component_status: list[str] | None = None) -> str:
    return approval_and_note(kind, catalog, ids, component_status)[0]


@dataclass
class ItemFacts:
    name: str
    library_id: str
    kind: str
    approval: str
    track_hint: str | None
    members: list[str] = field(default_factory=list)
    complete: bool = True
    kind_known: bool = True
    approval_note: str = ""        # the key of the caveat about the approval, or empty


def item_facts(catalog: ItemCatalog, safety: Safety, key: str, rows: list[dict]) -> ItemFacts:
    """The name, identifier, kind and approval of a pooled item, from its records and the libraries."""
    ids = [r["library_id"] for r in rows if r["library_id"]]
    if key.startswith("combo:"):
        components = sorted({c for r in rows for c in r["components"]})
        component_ids = [catalog.representative_id(c, []) for c in components]
        names = [catalog.name_of_key(c, c) for c in components]
        members, complete = safety.member_ids(key, ids, components)
        statuses, unknown = [], False
        for c, cid in zip(components, component_ids):
            if c in catalog.group_members or catalog.in_nutrient(cid):
                statuses.append(APPROVAL_SUPPLEMENT)
            elif catalog.in_drug(cid):
                statuses.append(catalog.approval_of(cid))
            else:
                unknown = True          # a part that no library holds: its approval was not looked up
        name = " plus ".join(names) if names else source_name(next((r["written"] for r in rows), key))
        approval, note = approval_and_note("combination", catalog, members, statuses, unknown)
        return ItemFacts(name, "+".join(component_ids) if component_ids else key, "combination", approval, "nutrient", members, complete, approval_note=note)
    kind, kind_known = pick_kind(rows, catalog, ids)
    library_id = catalog.representative_id(key, ids)
    fallback = next((r["library_name"] or r["written"] for r in strongest_first(rows)), key)
    name = catalog.name_of_key(key, fallback) if key in catalog.group_name else catalog.name_of(library_id, fallback) if library_id.startswith("T4:") else source_name(fallback)
    members, complete = safety.member_ids(key, ids)
    approval, note = approval_and_note(kind, catalog, members or ids)
    if key in APPROVALS_LOOKED_UP and kind == "approved drug" and note == "approval_not_looked_up":      # an item that no library holds and whose ChEMBL record was read by hand
        approval, note = APPROVAL_PHASE4 if APPROVALS_LOOKED_UP[key]["max_phase"] == 4 else APPROVAL_UNCONFIRMED, ""
    return ItemFacts(name, library_id, kind, approval, {"approved drug": "drug", "nutrient": "nutrient"}.get(kind), members, complete, kind_known, note)


# ---------------------------------------------------------------------------------------------------------------------------------- the context: everything that is read once
@dataclass
class Context:
    units: list[Unit]
    catalog: ItemCatalog
    safety: Safety
    predictions: pd.DataFrame
    donor_pairs: pd.DataFrame
    rule_table: stack.RuleTable
    rule_sentences: dict
    checked: dict
    verification: Verification = field(default_factory=Verification)


def load_rule_sentences(record_file: Path | None = RULE_RECORD_FILE) -> dict[tuple[str, str], str]:
    """The sentence about the past record of every positive rule: the file of the release when it exists, else the sentence of the training labels only (no blind part)."""
    sentences: dict[tuple[str, str], str] = {}
    for track in ("drug", "nutrient"):
        for r in stack.Ranker(track).track_record().to_dict("records"):
            row = {"pairs_training": r["pairs"], "hits_training": r["true_treatments"], "low_training": r["interval_low"], "high_training": r["interval_high"],
                   "pairs_blind": 0, "hits_blind": 0, "low_blind": 0.0, "high_blind": 1.0}
            sentences[(track, r["rule"])] = release.sentence(row)
    if record_file is not None and Path(record_file).exists():
        shown = pd.read_csv(record_file, dtype=str, keep_default_na=False)
        for track, rule, sentence in zip(shown["track"], shown["rule"], shown["sentence"]):
            if sentence:
                sentences[(track, rule)] = sentence
    return sentences


def load_checked_sources(paths: Path | tuple | list = CHECKED_LISTS) -> dict[tuple[str, str], tuple[str, str]]:
    """The records that were checked by hand (identifier, year and title): the two checked lists together. A record that the lists give two different titles or years is an error."""
    checked: dict[tuple[str, str], tuple[str, str]] = {}
    for path in ([paths] if isinstance(paths, (str, Path)) else paths):
        frame = pd.read_csv(path, dtype=str, keep_default_na=False)
        for t, i, y, title in zip(frame["id_type"], frame["id"], frame["year"], frame["title"]):
            entry = (y, plain(title))
            if checked.setdefault((t, i), entry) != entry:
                raise ValueError(f"the checked lists give two different titles or years for {t}:{i}")
    return checked


def load_context() -> Context:
    catalog = ItemCatalog()
    return Context(units=load_units(), catalog=catalog, safety=Safety(catalog), predictions=pd.read_csv(PREDICTIONS, dtype=str).fillna(""),
                   donor_pairs=pd.read_csv(DONOR_PAIRS, dtype=str).fillna(""), rule_table=stack.RuleTable(), rule_sentences=load_rule_sentences(), checked=load_checked_sources(), verification=load_verification())


# ---------------------------------------------------------------------------------------------------------------------------------- predicted leads
def shown_predictions(predictions: pd.DataFrame) -> pd.DataFrame:
    """The predicted leads that the display policy shows: above the bar, no negative rule, not a generic metabolite."""
    keep = (predictions["above_the_bar"] == "True") & (predictions["negative_rule"] == "") & (predictions["generic_metabolite"] == "False")
    return predictions[keep].reset_index(drop=True)


def gene_item_notes(gene: str, names: list[str]) -> list[str]:
    """The notes of `GENE_ITEM_NOTES` that apply to a gene and an item (the item is matched by exact name or by the name followed by a word or a bracket)."""
    low = [n.casefold() for n in names if n]
    out = []
    for (g, item), (note, _cap) in sorted(curated.GENE_ITEM_NOTES.items()):
        item_low = item.casefold()
        if g == gene and any(n == item_low or n.startswith((item_low + " ", item_low + "(")) for n in low):
            out.append(note)
    return out


def predicted_candidates(ctx: Context, accounting: Counter, excluded: list[dict] | None = None) -> list[dict]:
    """Every shown predicted lead for every form of its gene, after the exclusion policy; the leads that the policy removes are counted by reason and listed in `excluded`."""
    forms: dict[str, list[Unit]] = defaultdict(list)
    for unit in ctx.units:
        forms[unit.gene].append(unit)
    shown = shown_predictions(ctx.predictions)
    accounting["shown predicted rows (gene, track, item)"] = int(len(shown))
    out = []
    for r in shown.to_dict("records"):
        donor = r["donor_loading"] == "True"
        above = sorted(x for x in r["rules_above_the_bar"].split(";") if x)
        rule = DONOR_RULE_NAME if donor else (r["best_rule"] if r["best_rule"] in above else above[0])
        family = DONOR_FAMILY if donor else ctx.rule_table.family(rule)
        reason = ctx.catalog.exclusion_reason(r["therapeutic_id"], r["track"], r["gene"], family)
        if reason:
            accounting[f"excluded: {reason}"] += 1
            if excluded is not None:
                excluded.append({"gene": r["gene"], "track": r["track"], "item": ctx.catalog.name_of(r["therapeutic_id"], r["name"]), "library_id": r["therapeutic_id"], "reason": reason})
            continue
        tid = r["therapeutic_id"]
        for unit in forms[r["gene"]]:
            out.append({"gene": r["gene"], "form": unit.form, "unit": unit, "track": r["track"], "tid": tid, "intervention_key": ctx.catalog.key_of(tid), "k1": r["k1_score"], "rule": rule,
                        "family": family, "donor": donor, "rule_tested": "untested" if donor else "tested", "kind": "approved drug" if r["track"] == "drug" else "nutrient", "lib_name": r["name"]})
    accounting["candidates (gene, form, track, item)"] = len(out)
    return out


# ---------------------------------------------------------------------------------------------------------------------------------- the avoid pairs of the donor module
def donor_avoid_entries(ctx: Context) -> list[dict]:
    """The disqualified pairs of the donor module as avoid entries, one per gene, form and item (the libraries that hold the sugar are collapsed)."""
    pairs = ctx.donor_pairs[ctx.donor_pairs["status"] == "disqualified"]
    entries: dict[tuple, dict] = {}
    for r in pairs.to_dict("records"):
        key = ctx.catalog.key_of(r["therapeutic_id"])
        entry = entries.setdefault((r["gene"], r["form"], key), {"ids": set(), "reasons": set(), "family": r["donor_family"]})
        entry["ids"].add(r["therapeutic_id"])
        entry["reasons"].update(x for x in r["reasons"].split(";") if x)
    out = []
    for (gene, form, key), e in sorted(entries.items()):
        reasons = sorted(e["reasons"], key=DONOR_REASON_ORDER.index)
        out.append({"gene": gene, "form": form, "intervention_key": key, "ids": sorted(e["ids"]), "donor_reasons": reasons, "main_reason": reasons[0], "family": e["family"]})
    return out


def donor_note(entry: dict, item: str, form: str) -> str:
    """The note of a donor-disqualified pair: the fixed sentence of its first reason."""
    reason = entry["main_reason"]
    fields = {"item": item, "Item": capital(item), "form": form, "gene": entry["gene"], "regulator": curated.DONOR_REGULATOR_GENES.get(entry["gene"], ("", ""))[1]}
    if reason == "own_activation_route" and entry["family"] == "galactose":
        reason = "own_activation_route_galactose"
    return DONOR_AVOID_NOTES[reason].format(**fields)


# ---------------------------------------------------------------------------------------------------------------------------------- the second reading: notes and exclusions
def bracket_records(text: str) -> set[str]:
    """The typed identifiers in the closing bracket of a note: `(PMID 123)`, `(PMIDs 1, 2)`, `(NCT01234567)` and `(PMID 1; NCT01234567)`."""
    found = re.search(r"\(([^()]*)\)\.$", text)
    if not found:
        return set()
    out = set()
    for part in found.group(1).split(";"):
        if re.match(r"\s*PMIDs?\s", part):
            out |= {f"PMID:{n}" for n in re.findall(r"\d+", part)}
        out |= {f"NCT:{n}" for n in re.findall(r"NCT[0-9]{8}", part)}
    return out


def audit_text_problems(row: dict, where: str, columns: list[str]) -> list[str]:
    """The house rules for a cell of an audit file: no em dash, ASCII, no machine path, no stray blank."""
    problems = []
    for column in columns:
        cell = row[column]
        if EM_DASH in cell or not cell.isascii():
            problems.append(f"{where}: `{column}` holds an em dash or a character that is not ASCII")
        if cell != cell.strip() or "\n" in cell or MACHINE_PATH.search(cell):
            problems.append(f"{where}: `{column}` has a stray blank, a line break or a machine path")
    return problems


def read_audit_notes(path: Path = AUDIT_NOTES, checked: dict | None = None) -> list[dict]:
    """The notes of the second reading, after the checks that make a note safe to print: the columns, the table, one plain sentence of at most 45 words that ends with the identifiers of its
    records in brackets, records that are on a checked list, and a quote of at most 25 words. A problem stops the build with every problem named."""
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    if list(frame.columns) != AUDIT_NOTE_COLUMNS:
        raise ValueError(f"{Path(path).name} must have the columns {AUDIT_NOTE_COLUMNS}, it has {list(frame.columns)}")
    notes, problems = [], []
    for number, r in enumerate(frame.to_dict("records"), start=1):
        where = f"note {number} ({r['gene']} {r['intervention']})"
        problems += audit_text_problems(r, where, AUDIT_NOTE_COLUMNS)
        for column in AUDIT_NOTE_COLUMNS:
            if not r[column]:
                problems.append(f"{where}: `{column}` is empty")
        if r["table"] not in AUDIT_TABLES:
            problems.append(f"{where}: `table` must be one of {AUDIT_TABLES}")
        if r["found_by"] != AUDIT_FOUND_BY:
            problems.append(f"{where}: `found_by` must be '{AUDIT_FOUND_BY}'")
        sentence = r["text"]
        if words(sentence) > MAX_NOTE_WORDS:
            problems.append(f"{where}: {words(sentence)} words, at most {MAX_NOTE_WORDS}")
        if not re.fullmatch(r"[A-Z].*\([^()]*\)\.", sentence) or re.search(r"[a-z)%0-9][.!?] [A-Z]", sentence[:-1]):
            problems.append(f"{where}: `text` must be one sentence that ends with the identifiers of its records in brackets and a full stop")
        ids = [t for t in split_cell(r["records"])]
        typed, dropped = typed_record_ids(r["records"])
        if dropped or typed != ids or len(set(ids)) != len(ids) or not ids:
            problems.append(f"{where}: `records` must be PMID:digits or NCT:NCTdigits joined by ';', once each, and none retired")
        elif bracket_records(sentence) != set(ids):
            problems.append(f"{where}: the identifiers in the brackets of `text` are not the records {ids}")
        if checked is not None and typed == ids:
            for token in ids:
                kind, ident = token.split(":", 1)
                if (kind, ident) not in checked:
                    problems.append(f"{where}: {token} is not on a list of checked sources")
        if words(r["quote"]) > MAX_QUOTE_WORDS:
            problems.append(f"{where}: the quote has {words(r['quote'])} words, at most {MAX_QUOTE_WORDS}")
        notes.append({**r, "record_list": ids})
    repeated = [k for k, n in Counter((n["table"], n["gene"], n["disease_form"], fold_name(n["intervention"]), n["text"]) for n in notes).items() if n > 1]
    problems += [f"a note is written twice for one row: {k[:4]}" for k in repeated]
    if problems:
        raise ValueError("the audit notes break a rule: " + "; ".join(problems[:12]))
    return notes


def read_audit_exclusions(path: Path = AUDIT_EXCLUSIONS) -> list[dict]:
    """The evidence rows to set aside because their record does not bear them out: gene, record, item, one of the reasons of `AUDIT_REASON_TYPES`, the reason in one plain sentence of at most
    45 words and a quote of at most 25 words of the record that shows it. A problem stops the build with every problem named."""
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    if list(frame.columns) != AUDIT_EXCLUSION_COLUMNS:
        raise ValueError(f"{Path(path).name} must have the columns {AUDIT_EXCLUSION_COLUMNS}, it has {list(frame.columns)}")
    out, problems = [], []
    for number, r in enumerate(frame.to_dict("records"), start=1):
        where = f"exclusion {number} ({r['gene']} {r['record_id']})"
        problems += audit_text_problems(r, where, AUDIT_EXCLUSION_COLUMNS)
        problems += [f"{where}: `{c}` is empty" for c in AUDIT_EXCLUSION_COLUMNS if not r[c]]
        if typed_record_ids(r["record_id"])[0] != [r["record_id"]]:
            problems.append(f"{where}: `record_id` must be PMID:digits or NCT:NCTdigits")
        if r["reason_type"] and r["reason_type"] not in AUDIT_REASON_TYPES:
            problems.append(f"{where}: `reason_type` must be one of {AUDIT_REASON_TYPES}")
        if r["reason"] and (words(r["reason"]) > MAX_NOTE_WORDS or not re.fullmatch(r"[A-Z].*\.", r["reason"]) or re.search(r"[a-z)%0-9][.!?] [A-Z]", r["reason"][:-1])):
            problems.append(f"{where}: `reason` must be one sentence of at most {MAX_NOTE_WORDS} words that starts with a capital and ends with a full stop")
        if words(r["quote"]) > MAX_QUOTE_WORDS:
            problems.append(f"{where}: the quote has {words(r['quote'])} words, at most {MAX_QUOTE_WORDS}")
        out.append(dict(r))
    repeated = [k for k, n in Counter((e["gene"], e["record_id"], fold_name(e["intervention"])) for e in out).items() if n > 1]
    problems += [f"an exclusion is written twice: {k}" for k in repeated]
    if problems:
        raise ValueError("the audit exclusions break a rule: " + "; ".join(problems[:12]))
    return out


@dataclass
class Audit:
    """The two files of the second reading: the notes that are added to rows and the evidence rows that are set aside."""
    notes: list = field(default_factory=list)
    exclusions: list = field(default_factory=list)
    used: list = field(default_factory=list)


def load_audit(checked: dict | None = None, notes_path: Path | None = AUDIT_NOTES, exclusions_path: Path | None = AUDIT_EXCLUSIONS) -> Audit:
    """The audit files that exist (a file that does not exist is no note and no exclusion), with the name, rows and hash of each for the facts."""
    audit = Audit()
    if notes_path is not None and Path(notes_path).exists():
        audit.notes = read_audit_notes(notes_path, checked)
        audit.used.append({"name": Path(notes_path).name, "path": relative(notes_path), "rows": len(audit.notes), "sha256": io_v5.sha256_file(notes_path)})
    if exclusions_path is not None and Path(exclusions_path).exists():
        audit.exclusions = read_audit_exclusions(exclusions_path)
        audit.used.append({"name": Path(exclusions_path).name, "path": relative(exclusions_path), "rows": len(audit.exclusions), "sha256": io_v5.sha256_file(exclusions_path)})
    return audit


def apply_audit_notes(notes: list[dict], rows_by_table: dict[str, list[dict]]) -> dict[str, int]:
    """Add each note to the one row that it names (`caveats` of a row of the lists, `note` of a row of the tried-or-avoid table) and its records to the records of that row.

    The row is found by gene, disease form and the name as shown in the table (Greek letters spelled out). A note that matches no row or several rows, or whose sentence the row already
    carries, stops the build with every such note named."""
    column = {"lists": "caveats", "avoid": "note"}
    index: dict[str, dict[tuple, list[dict]]] = {t: defaultdict(list) for t in AUDIT_TABLES}
    for table, rows in rows_by_table.items():
        for row in rows:
            index[table][(row["gene"], row["disease_form"], fold_name(row["intervention"]))].append(row)
    problems, targets = [], []
    for note in notes:
        hits = index[note["table"]].get((note["gene"], note["disease_form"], fold_name(note["intervention"])), [])
        if len(hits) != 1:
            problems.append(f"{note['table']}: {note['gene']} | {note['disease_form']} | {note['intervention']} matches {len(hits)} rows")
        elif note["text"] in hits[0][column[note["table"]]]:
            problems.append(f"{note['table']}: {note['gene']} | {note['intervention']} already carries the sentence of the note")
        else:
            targets.append((note, hits[0]))
    if problems:
        raise ValueError("an audit note that matches no row, or repeats a sentence of its row, stops the build: " + "; ".join(problems))
    applied: Counter = Counter()
    for note, row in targets:
        cell = column[note["table"]]
        had_no_record = not split_cell(row["evidence_records"])
        row[cell] = " ".join(part for part in (row[cell], note["text"]) if part)
        row["evidence_records"] = ";".join(sorted(set(split_cell(row["evidence_records"])) | set(note["record_list"])))
        if had_no_record:      # the curated entry cites none, and the row now lists records: the sentence that says so must not claim that the row has no record
            row[cell] = row[cell].replace(CAVEATS["no_records"], CAVEATS["no_records_added"])
        applied[note["table"]] += 1
    return dict(applied)


def withdraw_donor_avoids(entries: list[dict]) -> tuple[list[dict], list[dict]]:
    """(the avoid entries of the donor module that stay, the ones withdrawn after the second reading), by gene and sugar family."""
    wanted = {(w["gene"], w["family"], w["reason"]) for w in DONOR_AVOIDS_WITHDRAWN}
    kept = [e for e in entries if (e["gene"], e["family"], e["main_reason"]) not in wanted]
    return kept, [e for e in entries if (e["gene"], e["family"], e["main_reason"]) in wanted]


# ---------------------------------------------------------------------------------------------------------------------------------- the rows
@dataclass
class Result:
    lists: pd.DataFrame
    avoid: pd.DataFrame
    genes: pd.DataFrame
    scorecard: pd.DataFrame
    sources: pd.DataFrame
    facts: dict
    notes: str
    pairs: list = field(default_factory=list)
    left_out: list = field(default_factory=list)
    excluded: list = field(default_factory=list)
    citations: Citations = field(default_factory=Citations)
    hidden_for_gain_of_function: list = field(default_factory=list)
    audit_applied: dict = field(default_factory=dict)
    audit_used: list = field(default_factory=list)
    audit_exclusions: list = field(default_factory=list)


def blank_row(unit: Unit, group: int) -> dict:
    row = {c: "" for c in LISTS_COLUMNS}
    row.update(gene=unit.gene, disease_form=unit.form, inheritance=unit.inheritance, cdg_status_of_gene=unit.status, group=str(group), group_label=GROUP_LABELS[group], conflicting_evidence="False",
              hypothesis_statement=HYPOTHESIS)
    return row


def apply_grade(row: dict, grade: GradeResult) -> None:
    row.update(safety_grade=grade.grade, safety_reasons=";".join(grade.reasons), safety_sentences=" ".join(grade.sentences), organ_flags=";".join(grade.organ_flags), label_ids=";".join(grade.label_ids))


def record_sentences(states: dict[str, str]) -> list[str]:
    """For each failed check, the fixed sentence about it and the sentence that names the records of the row that failed it (a record that passes for another row of the same gene or
    for another gene is still flagged for this row, and the sources table, which has one result for a record, cannot say which row)."""
    out: list[str] = []
    for state, key, listing in RECORD_SENTENCES:
        tokens = [t for t, s in states.items() if s == state]
        if tokens:
            out += [CAVEATS[key], listing.format(ids=", ".join(tokens))]
    return out


def basis_word(basis: set, ids: list[str], states: dict[str, str]) -> str:
    """The basis of a row: `both` for two bases; a curated row whose cited records all fail the script check says so, because it keeps its place on the strength of the curated entry alone."""
    word = BASIS_BOTH if len(basis) > 1 else next(iter(basis))
    return BASIS_UNCONFIRMED if word == BASIS_CURATED and ids and all(states.get(i) in CHECK_PROBLEMS for i in ids) else word


def evidence_caveats(support: list[dict], group: int, ids: list[str], states: dict[str, str], approval_note: str, notes: list[str], outcome_kind: str = "") -> str:
    """The limits of an evidence row, each from the fixed table of sentences.

    A row of group 2 whose outcome kind is `clinical` says that the outcome was measured in an animal model. The design word of a laboratory model is one word for patient cells and for an animal, so
    the builder cannot tell them apart from it, but the grader defines a clinical outcome as a change in the signs, symptoms, function, growth, survival or events of patients (`GRADER_BRIEF_V5.md`),
    which a culture of cells does not have: a clinical outcome of a model row is an outcome of a whole animal, and a reader must not take it for one in people."""
    out = [CAVEATS[key] for key in ("form_unresolved", "form_ambiguous", "form_unmatched") if any(r["form_caveat"] == key for r in support)]
    if group == 2 and support and not any(r["scope_basis"] == "stated" for r in support):
        out.append(CAVEATS["scope_model_read"])
    if group == 2 and outcome_kind == "clinical":
        out.append(CAVEATS["animal_model"])
    if support and support[0]["design_basis"] == "lowest_consistent":
        out.append(CAVEATS["lowest_design"])
    reasons = sorted({x for r in support for x in r["regrade"]}, key=list(REGRADE_WORDS).index)
    if reasons:
        out.append(CAVEATS["regrade"].format(reasons="; ".join(REGRADE_WORDS[x] for x in reasons)))
    if not ids:
        out.append(CAVEATS["no_records"])
    else:
        if any(states.get(i, CHECK_NOT_YET) == CHECK_NOT_YET for i in ids):
            out.append(CAVEATS["unchecked_records"])
        out += record_sentences({i: states.get(i, CHECK_NOT_YET) for i in ids})
        if all(states.get(i) in CHECK_PROBLEMS for i in ids):
            out.append(CAVEATS["records_failed"])
    if approval_note:
        out.append(CAVEATS[approval_note])
    return " ".join(dict.fromkeys(out + notes))


def evidence_group_rows(ctx: Context, rows: list[dict], assigned: dict, k1: dict, donor_keys: dict, cites: Citations | None = None) -> tuple[list[dict], list[dict], list[dict]]:
    """The rows of groups 1, 2 and 4 from the entries of `groups_v5.assign`, the evidence-derived avoid entries, and a record of the pairs with the curated flags.

    Every record of a pair stays in its row; the state of each record is the verdict of the verification script for the evidence rows that the table row rests on."""
    pooled = groups_v5.pool(rows)
    unit_of = {(u.gene, u.form): u for u in ctx.units}
    items: list[dict] = []
    pairs: list[dict] = []
    for group, name in ((1, "group1"), (2, "group2"), (4, "block4")):
        for entry in assigned[name]:
            key = entry["intervention_key"]
            pair_rows = pooled[(entry["gene"], entry["form"], key)]
            state = groups_v5.classify(pair_rows)
            support = strongest_first(state["supporting"])
            unit = unit_of[(entry["gene"], entry["form"])]
            facts = item_facts(ctx.catalog, ctx.safety, key, pair_rows)
            ids = split_cell(entry["record_ids"])
            states = row_states(ctx, [*support, *state.get("outweighed", [])], ids, cites)
            notes = gene_item_notes(unit.gene, [facts.name, *[r["library_name"] for r in support]])
            if not facts.kind_known:
                notes.insert(0, CAVEATS["kind_unknown"])
            if (unit.gene, unit.form, key) in donor_keys:
                notes.append(CAVEATS["donor_override"].format(note=donor_keys[(unit.gene, unit.form, key)]))
            grade = ctx.safety.grade(facts.members, facts.complete, unit.gene, unit.form, "symptom" if group == 4 else group, "evidence", facts.track_hint)
            basis = {r["basis"] for r in support}
            k1_text = k1.get((unit.gene, key), "")
            row = blank_row(unit, group)
            outcome_kind = next((r["outcome_kind"] for r in support if r["outcome_kind"]), "none")
            row.update(
                intervention=facts.name, intervention_kind=facts.kind, library_id=facts.library_id, approval_status=facts.approval, evidence_level=f"E{entry['e_level']}",
                study_design=entry["design"], direction="mixed" if all(r["direction"] == groups_v5.MIXED for r in support) else "benefit",
                outcome_kind=outcome_kind,
                number_treated=next((r["n_treated"] for r in support if r["n_treated"] and level_number(r["e_level"]) == entry["e_level"]), ""), variants_concerned="; ".join(sorted({v.strip() for r in support for v in r["variants"].split(";") if v.strip()})),
                scope=SYMPTOM if group == 4 else CAUSE, evidence_records=";".join(ids), evidence_quote=next((r["quote"] for r in support if r["quote"]), ""),
                evidence_basis=basis_word(basis, ids, states), k1_score=k1_text, negative_note=" ".join(NEGATIVE_NOTES[n] for n in split_cell(entry["notes"])),
                conflicting_evidence=str(any("direction_conflict" in r["regrade"] for r in pair_rows)),
                caveats=evidence_caveats(support, group, ids, states, facts.approval_note, notes, outcome_kind=outcome_kind))
            apply_grade(row, grade)
            items.append({"row": row, "group": group, "gene": unit.gene, "form": unit.form, "key": key, "grade": grade, "level": entry["e_level"], "design": entry["design"], "k1": k1_text, "name": facts.name})
            pairs.append({"gene": unit.gene, "form": unit.form, "key": key, "library_id": facts.library_id, "group": group, "rows": sorted(r["row_id"] for r in pair_rows),
                          "only_flagged": all(r["matches_curated"] for r in support), "any_flagged": any(r["curated"] or r["matches_curated"] for r in support)})
    avoids = []
    for entry in assigned["avoid"]:
        key = entry["intervention_key"]
        pair_rows = pooled[(entry["gene"], entry["form"], key)]
        support = strongest_first(groups_v5.classify(pair_rows)["supporting"])
        negative = [r for r in pair_rows if r["direction"] in NEGATIVE_DIRECTIONS and r["design"] in groups_v5.PATIENT_DESIGNS + groups_v5.MODEL_DESIGNS and r not in support]
        records = sorted(set(split_cell(entry["record_ids"])) | {i for r in negative for i in split_cell(r["record_ids"])})
        avoids.append({"gene": entry["gene"], "form": entry["form"], "key": key, "facts": item_facts(ctx.catalog, ctx.safety, key, pair_rows), "reason": entry["reason_type"],
                       "evidence_reason": entry["reason_type"], "against": strongest_against(pair_rows), "negative_design": (strongest_negative(pair_rows) or {}).get("design", ""), "records": records,
                       "quote": negative_quote(pair_rows) or next((r["quote"] for r in support if r["quote"]), ""), "source": "evidence",
                       "record_states": row_states(ctx, [*support, *negative], records, cites)})
    return items, avoids, pairs


NEGATIVE_DIRECTIONS = ("no benefit", "harm")      # the directions of a row that found no benefit or harm: its records are cited by the avoid entry of its pair
NOT_PLACED_KINDS = ("patient evidence with an open scope", "symptom evidence with no study design", "no-benefit evidence without a typed negative reason", "registered trial without results")


def not_placed(ctx: Context, rows: list[dict], placed: set) -> dict[str, list[str]]:
    """Evidence that reaches no group and no avoid entry, by the reason: a patient row whose scope is open, a symptom row with no study design, a pair whose rows show no benefit
    without a typed reason, and a registered trial with no results (the graded harvest should settle the first two; the last two are not states of the spec).
    A row with the direction `mixed` counts as benefit, so it is in the first two kinds or in a group, and in none of the others."""
    typed = set(groups_v5.AVOID_KINDS)
    found: dict[str, set] = {kind: set() for kind in NOT_PLACED_KINDS}
    by_pair: dict[tuple, list[dict]] = defaultdict(list)
    for r in rows:
        by_pair[(r["gene"], r["form"], r["intervention_key"])].append(r)
    for pair, pair_rows in sorted(by_pair.items()):
        if pair in placed:
            continue
        reasons = []
        if any(r["design"] in groups_v5.PATIENT_DESIGNS and r["direction"] in groups_v5.BENEFIT and not r["scope"] for r in pair_rows):
            reasons.append(NOT_PLACED_KINDS[0])
        if any(not r["design"] and r["direction"] in groups_v5.BENEFIT and r["scope"] == SYMPTOM for r in pair_rows):
            reasons.append(NOT_PLACED_KINDS[1])
        if any(r["design"] in groups_v5.PATIENT_DESIGNS + groups_v5.MODEL_DESIGNS and r["direction"] == "no benefit" and r["negative_evidence_type"] not in typed for r in pair_rows):
            reasons.append(NOT_PLACED_KINDS[2])
        if any(r["design"] == "trial without results" for r in pair_rows):
            reasons.append(NOT_PLACED_KINDS[3])
        if reasons:
            facts = item_facts(ctx.catalog, ctx.safety, pair[2], pair_rows)
            for reason in reasons:
                found[reason].add(f"{pair[0]}|{pair[1]}|{facts.name}|{facts.library_id}")
    return {k: sorted(v) for k, v in found.items()}


def merge_avoid(ctx: Context, evidence_avoids: list[dict], donor_entries: list[dict], group_pairs: set, accounting: Counter) -> list[dict]:
    """One avoid entry per gene, form and item: the entries of the evidence and of the donor module are merged, and the reason that comes first in `REASON_PRECEDENCE` wins."""
    merged: dict[tuple, dict] = {(a["gene"], a["form"], a["key"]): a for a in evidence_avoids}
    for d in donor_entries:
        pair = (d["gene"], d["form"], d["intervention_key"])
        if pair in group_pairs:
            accounting["donor-disqualified pairs that stay in an evidence group (noted on the row)"] += 1
            continue
        note = donor_note(d, ctx.catalog.name_of(d["ids"][0]), d["form"])
        known = merged.get(pair)
        if known is None:
            merged[pair] = {"gene": d["gene"], "form": d["form"], "key": d["intervention_key"], "facts": None, "reason": "documented mechanistic reason", "records": [], "quote": "",
                            "source": "donor", "donor_note": note, "ids": d["ids"]}
        else:
            known.update(donor_note=note, source="evidence and donor", reason=min((known["reason"], "documented mechanistic reason"), key=REASON_PRECEDENCE.index))
    return [merged[k] for k in sorted(merged)]


NEGATIVE_KINDS = (*groups_v5.AVOID_KINDS, groups_v5.CONFLICTING)


def negative_kind(row: dict) -> str:
    return row["negative_evidence_type"] if row.get("negative_evidence_type") in NEGATIVE_KINDS else "harm"


def negative_strength(row: dict) -> tuple[int, int]:
    """How strong a typed negative row is: the strength of its design, then how serious its kind is (harm before a mechanistic reason before futility before a conflict)."""
    return groups_v5.DESIGN_STRENGTH.get(row["design"], 0), -NEGATIVE_KINDS.index(negative_kind(row))


def strongest_negative_rows(pair_rows: list[dict]) -> list[dict]:
    """The typed negative rows of a pair that are the strongest (the strongest design, the more serious kind on a tie), in the order of the rows; empty when the pair has no typed negative row."""
    typed = [r for r in pair_rows if r.get("negative_evidence_type") in NEGATIVE_KINDS or r.get("direction") == "harm"]
    top = max((negative_strength(r) for r in typed), default=None)
    return [r for r in typed if negative_strength(r) == top]


def strongest_negative(pair_rows: list[dict]) -> dict | None:
    """The typed negative row of a pair with the strongest design (the more serious kind on a tie), or None when the pair has no typed negative row."""
    strongest = strongest_negative_rows(pair_rows)
    return strongest[0] if strongest else None


def negative_quote(pair_rows: list[dict]) -> str:
    """The quote of the strongest typed negative row of a pair (of the strongest rows, the one of the highest level that has a quote), or nothing when that row has none: the caller then keeps the
    quote of the first row that the pair rests on, which is often the half of the pair that reports a benefit."""
    for row in strongest_first(strongest_negative_rows(pair_rows)):
        if row.get("quote"):
            return row["quote"]
    return ""


def cites_no_record(row: dict) -> bool:
    """True for a row that has the field of record identifiers and no identifier in it (a curated entry of version 3 that cites no PubMed or trial number)."""
    return "record_ids" in row and not row["record_ids"]


def strongest_against(pair_rows: list[dict]) -> str:
    """The sentence that says what the strongest negative row of a pair is, or nothing when the pair has no typed negative row; a row that cites no record says so."""
    best = strongest_negative(pair_rows)
    if best is None:
        return ""
    design = AGAINST_NO_RECORD if cites_no_record(best) else AGAINST_DESIGN_WORDS.get(best["design"], "a record")
    return AGAINST_NOTE.format(design=design, finding=AGAINST_FINDING_WORDS[negative_kind(best)])


def negative_level(design: str) -> str:
    """How strong the design of the strongest negative record is: `patients` (a report of patients or a stronger design), `model` (a laboratory model) or `weak` (an argument or a review)."""
    strength = groups_v5.DESIGN_STRENGTH.get(design, 0)
    return "patients" if strength >= groups_v5.DESIGN_STRENGTH["case report or small series"] else "model" if strength >= groups_v5.DESIGN_STRENGTH["patient cells or disease model"] else "weak"


def avoid_rows(ctx: Context, merged: list[dict]) -> list[dict]:
    unit_of = {(u.gene, u.form): u for u in ctx.units}
    rows = []
    for a in merged:
        unit = unit_of[(a["gene"], a["form"])]
        if a["facts"] is None:
            library_id = ctx.catalog.representative_id(a["key"], a["ids"])
            name = ctx.catalog.name_of(library_id)
        else:
            library_id, name = a["facts"].library_id, a["facts"].name
        parts = [a["donor_note"]] if a.get("donor_note") else []
        if a["source"] == "donor":
            parts.append(RULE_OF_THIS_PROJECT)      # the reason type reads as a published reason, and no record is cited for it
        else:
            level = negative_level(a["negative_design"]) if a.get("negative_design") else "patients"
            parts.append(AVOID_NOTES_BY_DESIGN.get(a["evidence_reason"], {}).get(level, AVOID_NOTES[a["evidence_reason"]]).format(item=name, form=unit.form))
            if a["evidence_reason"] == "conflicting evidence" and a.get("against"):
                parts.append(a["against"])
            if not a["records"]:
                parts.append(CAVEATS["no_records"])      # a pair that rests on curated entries of version 3 that cite no record says so, as a row of a group does
            parts += record_sentences(a.get("record_states", {}))
        rows.append({"gene": unit.gene, "disease_form": unit.form, "intervention": name, "library_id": library_id, "reason_type": a["reason"], "evidence_records": ";".join(a["records"]),
                     "evidence_quote": a["quote"], "note": " ".join(dict.fromkeys(parts))})
    return rows


def gain_of_function_avoid_rows(ctx: Context, hidden: list[dict]) -> list[dict]:
    """One tried-or-avoid row for each pair (gene, form, item) of the supply leads that the display rule hides: the reason `documented mechanistic reason`, no record, the note and the sentence that
    this is a rule of this project and not a published report."""
    rows, seen = [], set()
    for c in sorted(hidden, key=lambda c: (c["gene"], c["form"], c["intervention_key"], c["track"])):
        key = (c["gene"], c["form"], c["intervention_key"])
        if key in seen:
            continue
        seen.add(key)
        name = ctx.catalog.name_of(c["tid"], c["lib_name"])
        note = GAIN_OF_FUNCTION_NOTE.format(Item=capital(name), form=c["form"], gene=c["gene"], why=GAIN_OF_FUNCTION_FORMS[(c["gene"], c["form"])]["why"])
        rows.append({"gene": c["gene"], "disease_form": c["form"], "intervention": name, "library_id": c["tid"], "reason_type": "documented mechanistic reason", "evidence_records": "", "evidence_quote": "",
                     "note": f"{note} {RULE_OF_THIS_PROJECT}"})
    return rows


def predicted_group_rows(ctx: Context, candidates: list[dict], avoid_pairs: list[dict], evidence_pairs: set, accounting: Counter, left_out: list[dict], withdrawn: list[dict] | None = None,
                         hidden_out: list[dict] | None = None) -> list[dict]:
    """Group 3: the candidates that are not avoided and not already evidence, one row per gene, form and item, graded, without the rows that leave the main list.

    A donor avoid pair that the second reading withdrew (`withdrawn`) is in no table and is not promoted to a lead either: its candidates are dropped and counted.
    A supply lead for a form that is a gain of function (`GAIN_OF_FUNCTION_FORMS`) is not shown in group 3: it is dropped, counted and added to `hidden_out`, for which the caller makes a tried-or-avoid row.
    A lead that the owner withdrew (`PREDICTIONS_WITHDRAWN`) is dropped and counted, and it is in no table."""
    kept = groups_v5.drop_predicted_that_are_avoided(candidates, avoid_pairs)
    accounting["dropped: the pair is a tried-or-avoid pair of the same gene and form"] += len(candidates) - len(kept)
    owner = {(w["gene"], w["library_id"]) for w in PREDICTIONS_WITHDRAWN}
    after = [c for c in kept if (c["gene"], c["tid"]) not in owner]
    accounting["dropped: the lead was withdrawn by the owner after the third reading (a display rule of 1 Dec 2026), and the pair is in no table"] += len(kept) - len(after)
    kept = after
    if withdrawn:
        still = groups_v5.drop_predicted_that_are_avoided(kept, [{"gene": w["gene"], "form": w["form"], "intervention_key": w["intervention_key"]} for w in withdrawn])
        accounting["dropped: the pair is a donor avoid pair that was withdrawn after the second reading, and a withdrawn pair is not promoted to a lead"] += len(kept) - len(still)
        kept = still
    fresh = [c for c in kept if (c["gene"], c["form"], c["intervention_key"]) not in evidence_pairs]
    accounting["dropped: the item has evidence in a group of the same gene and form"] += len(kept) - len(fresh)
    hidden = [c for c in fresh if c["family"] in GAIN_OF_FUNCTION_FAMILIES and (c["gene"], c["form"]) in GAIN_OF_FUNCTION_FORMS]
    accounting["dropped: a supply lead for a gain-of-function form is not shown in group 3 (a display rule of the second reading) and the pair is a tried-or-avoid row"] += len(hidden)
    if hidden_out is not None:
        hidden_out.extend(hidden)
    fresh = [c for c in fresh if not any(c is h for h in hidden)]
    # the same item predicted in both tracks is one row: the higher score wins, the nutrient track on a tie
    best: dict[tuple, dict] = {}
    for c in sorted(fresh, key=lambda c: (c["gene"], c["form"], c["intervention_key"], -to_float(c["k1"]), c["track"] != "nutrient")):
        pair = (c["gene"], c["form"], c["intervention_key"])
        if pair in best:
            best[pair]["others"].append(c)
            accounting["collapsed: the same item predicted in both tracks"] += 1
        else:
            best[pair] = {**c, "others": []}
    forms_of: Counter = Counter(u.gene for u in ctx.units)
    items = []
    for pair in sorted(best):
        c = best[pair]
        unit = c["unit"]
        grade = merge_grades([ctx.safety.grade([x["tid"]], True, unit.gene, unit.form, 3, "predicted", x["track"]) for x in [c, *c["others"]]], ctx.safety)
        name = ctx.catalog.name_of(c["tid"], c["lib_name"])
        if grade.grade == "S4" or not grade.main_list:
            reason = "excluded class (S4)" if grade.grade == "S4" else "boxed warning with a matching organ"
            accounting[f"left the main list: {reason}"] += 1
            left_out.append({"gene": unit.gene, "form": unit.form, "item": name, "reason": reason, "codes": list(grade.reasons)})
            continue
        approval = APPROVAL_SUPPLEMENT if c["kind"] == "nutrient" else ctx.catalog.approval_of(c["tid"])
        caveats = [CAVEATS["prediction_many" if forms_of[unit.gene] > 1 else "prediction_one"], CAVEATS["no_study"]]
        if c["donor"]:
            donor = ctx.donor_pairs[(ctx.donor_pairs["gene"] == unit.gene) & (ctx.donor_pairs["therapeutic_id"] == c["tid"]) & (ctx.donor_pairs["shown_in_main_list"] == "True")]
            caveats += [n for n in sorted(set(donor["note"])) if n]
        caveats += gene_item_notes(unit.gene, [name, c["lib_name"]])
        if unit.gene in curated.UPTAKE_NOTES:
            caveats.append(curated.UPTAKE_NOTES[unit.gene])
        if approval == APPROVAL_UNCONFIRMED:
            caveats.append(CAVEATS["approval_unconfirmed"])
        row = blank_row(unit, 3)
        row.update(intervention=name, intervention_kind=c["kind"], library_id=c["tid"], approval_status=approval, study_design="none", direction="not stated", outcome_kind="none",
                   rule=c["rule"], rule_family=c["family"], rule_tested=c["rule_tested"], k1_score=c["k1"], caveats=" ".join(dict.fromkeys(caveats)))
        if c["donor"]:
            row["donor_loading_note"] = DONOR_NOTE
        else:
            row["rule_track_record"] = ctx.rule_sentences[(c["track"], c["rule"])]
        apply_grade(row, grade)
        items.append({"row": row, "group": 3, "gene": unit.gene, "form": unit.form, "key": c["intervention_key"], "grade": grade, "level": 0, "design": "none", "k1": c["k1"], "name": name})
    return items


def name_the_pairs_apart(rows: list[dict], name_key: str, id_key: str, unit_keys: tuple[str, str]) -> int:
    """One row per gene, form and intervention name: two different items that a reader would call by the same name get their library identifier added to the name (the later one in the order of
    the pooling key); returns how many names were changed."""
    seen: dict[tuple, int] = {}
    changed = 0
    for row in rows:
        spot = (row[unit_keys[0]], row[unit_keys[1]], row[name_key].casefold())
        seen[spot] = seen.get(spot, 0) + 1
        if seen[spot] > 1:
            row[name_key] = f"{row[name_key]} ({row[id_key]})"
            changed += 1
    return changed


def order_and_rank(items: list[dict]) -> list[dict]:
    """Order every gene and form with `ordering_v5.order_list` and write the rank inside each group."""
    by_unit: dict[tuple, list[dict]] = defaultdict(list)
    for it in items:
        by_unit[(it["gene"], it["form"])].append(it)
    ordered: list[dict] = []
    for unit_key in sorted(by_unit):
        keyed = [{"group": it["group"], "evidence_level": int(it["level"] or 0), "design": it["design"], "k1_score": to_float(it["k1"]), "name": it["name"], "safety_grade": it["grade"].grade,
                  "boxed_warning": it["grade"].boxed, "organ_match": it["grade"].organ_match, "item": it} for it in sorted(by_unit[unit_key], key=lambda i: (i["group"], i["key"]))]
        counters: Counter = Counter()
        for k in ordering_v5.order_list(keyed):
            counters[k["group"]] += 1
            k["item"]["row"]["rank_in_group"] = str(counters[k["group"]])
            ordered.append(k["item"])
    return ordered


# ---------------------------------------------------------------------------------------------------------------------------------- the other tables
def gene_summary(units: list[Unit], lists: pd.DataFrame, avoid: pd.DataFrame) -> pd.DataFrame:
    forms: dict[str, list[Unit]] = defaultdict(list)
    for u in units:
        forms[u.gene].append(u)
    rows = []
    for gene in sorted(forms):
        mine = lists[lists["gene"] == gene]
        order = {u.form: i for i, u in enumerate(forms[gene])}
        counts = {g: int((mine["group"] == g).sum()) for g in "1234"}
        first = {}
        for g in "123":
            part = mine[mine["group"] == g]
            first[g] = part.assign(_f=part["disease_form"].map(order), _r=part["rank_in_group"].astype(int)).sort_values(["_f", "_r"]).iloc[0]["intervention"] if len(part) else ""
        n_avoid = int((avoid["gene"] == gene).sum())
        key = "group1" if counts["1"] else "group2" if counts["2"] else "group3" if counts["3"] else "symptom" if counts["4"] else "none"
        rows.append({"gene": gene, "disease_forms": ";".join(u.form for u in forms[gene]), "cdg_status_of_gene": forms[gene][0].status, "n_group1": str(counts["1"]), "n_group2": str(counts["2"]),
                     "n_group3": str(counts["3"]), "n_symptom": str(counts["4"]), "n_avoid": str(n_avoid), "first_group1": first["1"], "first_group2": first["2"], "first_group3": first["3"],
                     "status_statement": STATUS_STATEMENTS[key] + (AVOID_SUFFIX if n_avoid else "")})
    return pd.DataFrame(rows, columns=GENES_COLUMNS)


def sources_table(lists: pd.DataFrame, avoid: pd.DataFrame, ctx: Context, cites: Citations) -> pd.DataFrame:
    """Every PubMed and trial identifier that the tables cite, with the title and year of the verification script first and those of the checked lists second.

    The result of a record is `checked` only when the script passed it for at least one table row that cites it, or a mark or a checked list says so; a record that nothing checked is
    `not yet checked`, and a retracted or missing record is never `checked`."""
    cited: Counter = Counter()
    for frame in (lists, avoid):
        for cell in frame["evidence_records"]:
            cited.update(set(split_cell(cell)))
    rows = []
    for token in sorted(cited, key=lambda t: (t.split(":", 1)[0], t.split(":", 1)[1])):
        kind, ident = token.split(":", 1)
        found = ctx.verification.records.get(token, {})
        listed_year, listed_title = ctx.checked.get((kind, ident), ("", ""))
        results = [ctx.verification.rows.get((row_id, token)) for row_id in sorted(cites.rows.get(token, ()))]
        rows.append({"record_id": ident, "record_type": kind, "title": found.get("title") or listed_title, "year": found.get("year") or listed_year,
                     "check_result": record_state(token, cites.marks.get(token, ""), ctx.checked, results), "rows_citing": str(cited[token])})
    return pd.DataFrame(rows, columns=SOURCES_COLUMNS)


def load_scorecard(path: Path = SCORECARD_FILE, marker: Path = BLOCK_D_MARKER) -> pd.DataFrame:
    """The scorecard of the spec, from the scorer output only: the file of the one-shot run mapped to the columns of the spec.
    Before a run exists the scorecard has its header and no row, and the explorer then says that block D has not been scored; the marker of a build that stopped gives the two rows `block D could not be built`."""
    if Path(path).exists():
        frame = pd.read_csv(path, dtype=str, keep_default_na=False)
        unknown = sorted(set(frame["block"]) - set(BLOCK_ROLES))
        if unknown:
            raise ValueError(f"blocks of the scorer file with no role: {unknown}")
        out = pd.DataFrame({
            "track": frame["track"], "model": frame["model"], "block": frame["block"], "block_role": frame["block"].map(BLOCK_ROLES), "covered": frame["covered"], "top10_hits": frame["top10_hits"],
            "mean_percentile_rank": frame["mean_percentile_rank"] if "mean_percentile_rank" in frame else frame["mpr"], "reciprocal_rank": frame["reciprocal_rank"] if "reciprocal_rank" in frame else frame["mrr"],
            "verdict": frame["verdict"], "gene_shuffle_p": frame["gene_shuffle_p"], "power_class": frame["power_class"],
            "registered_test_passed": frame["registered_test_passed"].where(frame["block"] == "D", "")})   # the registered test is defined on the blind block only (protocol section 7)
        return out[SCORECARD_COLUMNS].reset_index(drop=True)
    if Path(marker).exists() and json.loads(Path(marker).read_text(encoding="utf-8")).get("result") == COULD_NOT_BE_BUILT:
        return pd.DataFrame([{**{c: "" for c in SCORECARD_COLUMNS}, "track": t, "model": "P1", "block": "D", "block_role": "blind", "verdict": COULD_NOT_BE_BUILT} for t in ("drug", "nutrient")],
                            columns=SCORECARD_COLUMNS)
    return pd.DataFrame(columns=SCORECARD_COLUMNS)


# ---------------------------------------------------------------------------------------------------------------------------------- build
def build_tables(ctx: Context, evidence: pd.DataFrame, evidence_sources: list[dict], scorecard: pd.DataFrame | None = None, audit: Audit | None = None) -> Result:
    accounting: Counter = Counter()
    units, catalog = ctx.units, ctx.catalog
    audit = audit or Audit()
    rows, aside = prepare_rows(evidence, units, catalog, audit.exclusions)
    assigned = groups_v5.assign(rows)
    k1: dict[tuple, str] = {}       # the K1 score of an item for a gene, where the frozen ranker lists it (donor loading has no score of the model)
    for r in ctx.predictions[ctx.predictions["donor_loading"] != "True"].to_dict("records"):
        key = catalog.key_of(r["therapeutic_id"])
        if (r["gene"], key) not in k1 or to_float(r["k1_score"]) > to_float(k1[(r["gene"], key)]):
            k1[(r["gene"], key)] = r["k1_score"]
    donor_entries, withdrawn = withdraw_donor_avoids(donor_avoid_entries(ctx))
    accounting["donor-disqualified pairs withdrawn after the second reading (in no table)"] += len(withdrawn)
    donor_keys = {(d["gene"], d["form"], d["intervention_key"]): donor_note(d, catalog.name_of(d["ids"][0]), d["form"]) for d in donor_entries}
    cites = Citations()
    evidence_items, evidence_avoids, pairs = evidence_group_rows(ctx, rows, assigned, k1, donor_keys, cites)
    group_pairs = {(i["gene"], i["form"], i["key"]) for i in evidence_items}
    unplaced = not_placed(ctx, rows, group_pairs | {(a["gene"], a["form"], a["key"]) for a in evidence_avoids})
    merged = merge_avoid(ctx, evidence_avoids, donor_entries, group_pairs, accounting)
    avoid_list = avoid_rows(ctx, merged)
    distinct = name_the_pairs_apart(avoid_list, "intervention", "library_id", ("gene", "disease_form"))
    left_out: list[dict] = []
    excluded: list[dict] = []
    hidden: list[dict] = []
    predicted_items = predicted_group_rows(ctx, predicted_candidates(ctx, accounting, excluded), [{"gene": a["gene"], "form": a["form"], "intervention_key": a["key"]} for a in merged], group_pairs, accounting,
                                           left_out, withdrawn, hidden)
    avoid_list += gain_of_function_avoid_rows(ctx, hidden)
    distinct += name_the_pairs_apart(avoid_list, "intervention", "library_id", ("gene", "disease_form"))
    every = sorted(evidence_items + predicted_items, key=lambda i: (i["gene"], i["form"], i["group"], i["key"]))
    distinct += name_the_pairs_apart([i["row"] for i in every], "intervention", "library_id", ("gene", "disease_form"))
    for i in every:
        i["name"] = i["row"]["intervention"]
    audit_applied = apply_audit_notes(audit.notes, {"lists": [i["row"] for i in every], "avoid": avoid_list})
    items = order_and_rank(every)
    unit_order = {(u.gene, u.form): n for n, u in enumerate(units)}
    lists = pd.DataFrame([i["row"] for i in items], columns=LISTS_COLUMNS)
    lists = (lists.assign(_u=[unit_order[(g, f)] for g, f in zip(lists["gene"], lists["disease_form"])], _g=lists["group"].astype(int), _r=lists["rank_in_group"].astype(int))
             .sort_values(["_u", "_g", "_r"]).drop(columns=["_u", "_g", "_r"]).reset_index(drop=True))
    avoid = pd.DataFrame(avoid_list, columns=AVOID_COLUMNS)
    avoid = avoid.assign(_u=[unit_order[(g, f)] for g, f in zip(avoid["gene"], avoid["disease_form"])]).sort_values(["_u", "intervention"]).drop(columns="_u").reset_index(drop=True)
    result = Result(lists, avoid, gene_summary(units, lists, avoid), load_scorecard() if scorecard is None else scorecard, sources_table(lists, avoid, ctx, cites), {}, "",
                    pairs=pairs, left_out=left_out, citations=cites, excluded=sorted(excluded, key=lambda e: (e["reason"], e["gene"], e["track"], e["item"], e["library_id"])),
                    hidden_for_gain_of_function=sorted({(c["gene"], c["form"], ctx.catalog.name_of(c["tid"], c["lib_name"])) for c in hidden}), audit_applied=audit_applied, audit_used=audit.used, audit_exclusions=[{k: e[k] for k in ("gene", "record_id", "intervention", "reason_type")} for e in audit.exclusions])
    flagged = {"from_curated_truth_set": int((evidence["from_curated_truth_set"] == "True").sum()), "matches_curated_truth_pair": int((evidence["matches_curated_truth_pair"] == "True").sum())}
    result.facts = build_facts(ctx, result, evidence_sources, accounting, aside, unplaced, flagged, distinct)
    result.notes = render_notes(result)
    return result


# ---------------------------------------------------------------------------------------------------------------------------------- facts and notes
def fact(value, key: str) -> dict:
    return {"value": value, "limit": FACT_LIMITS[key]}


def block_d_state(scorecard: pd.DataFrame) -> str:
    verdicts = set(scorecard[scorecard["block_role"] == "blind"]["verdict"])
    if not verdicts:
        return NOT_SCORED_YET
    return COULD_NOT_BE_BUILT if verdicts == {COULD_NOT_BE_BUILT} else "scored"


def build_facts(ctx: Context, result: Result, evidence_sources: list[dict], accounting: Counter, aside: dict, unplaced: dict, flagged: dict | None = None, distinct: int = 0) -> dict:
    lists, avoid, genes, sources = result.lists, result.avoid, result.genes, result.sources
    genes_in = {g: set(lists[lists["gene"] == g]["group"]) for g in genes["gene"]}
    forms_in: dict[tuple, set] = defaultdict(set)
    for g, f, grp in zip(lists["gene"], lists["disease_form"], lists["group"]):
        forms_in[(g, f)].add(grp)
    group3 = lists[lists["group"] == "3"]
    used_graded = any(s["basis"] == BASIS_GRADED for s in evidence_sources)
    state = block_d_state(result.scorecard)
    return {
        "version": "5",
        "built_utc": built_utc(),
        "non_commercial_notice": NON_COMMERCIAL,
        "hypothesis_statement": HYPOTHESIS,
        "evidence_sources_used": evidence_sources,
        "audit_files_used": result.audit_used,
        "graded_harvest": {"used": used_graded, "file": relative(GRADED), "statement": "The graded harvest is used." if used_graded else "The graded harvest does not exist yet, so only the curated records of version 3 are used."},
        "block_d": {"state": state, "scored": state == "scored", "statement": "Block D is scored." if state == "scored" else state, "limit": FACT_LIMITS["block_d"]},
        "counts": {
            "genes": fact(len(genes), "genes"),
            "forms": fact(len(ctx.units), "forms"),
            "genes_by_status": fact(dict(sorted(Counter(genes["cdg_status_of_gene"]).items())), "genes"),
            "forms_by_inheritance": fact(dict(sorted(Counter(u.inheritance for u in ctx.units).items())), "forms"),
            "rows_by_group": fact({grp: int((lists["group"] == grp).sum()) for grp in "1234"}, "rows_by_group"),
            "genes_by_group": fact({grp: sum(1 for g in genes_in if grp in genes_in[g]) for grp in "1234"}, "genes_by_group"),
            "genes_group2_without_group1": fact(sum(1 for g in genes_in if "2" in genes_in[g] and "1" not in genes_in[g]), "genes_by_group"),
            "genes_without_group3": fact(sum(1 for g in genes_in if "3" not in genes_in[g]), "genes_by_group"),
            "genes_without_any_row": fact(sum(1 for g in genes_in if not genes_in[g]), "genes_without_row"),
            "forms_by_group": fact({grp: sum(1 for s in forms_in.values() if grp in s) for grp in "1234"}, "forms_by_group"),
            "forms_without_any_row": fact(len(ctx.units) - len(forms_in), "forms_by_group"),
            "avoid_rows": fact(int(len(avoid)), "avoid_pairs"),
            "avoid_rows_by_reason": fact(dict(sorted(Counter(avoid["reason_type"]).items())), "avoid_pairs"),
            "genes_with_avoid_rows": fact(int(avoid["gene"].nunique()), "avoid_pairs"),
            "safety_grades_by_group": fact({grp: dict(sorted(Counter(lists[lists["group"] == grp]["safety_grade"]).items())) for grp in "1234"}, "safety_grades"),
            "group3_by_rule_family": fact(dict(sorted(Counter(group3["rule_family"]).items())), "predicted_leads"),
            "group3_donor_loading_rows": fact(int((group3["rule_family"] == DONOR_FAMILY).sum()), "predicted_leads"),
            "group3_untested_rule_rows": fact(int(((group3["rule_tested"] == "untested") & (group3["rule_family"] != DONOR_FAMILY)).sum()), "predicted_leads"),
            "predicted_stages": fact(dict(sorted(accounting.items())), "predicted_leads"),
            "predicted_left_out_of_main_list": fact(result.left_out, "predicted_leads"),
            "predicted_leads_excluded": fact(result.excluded, "excluded"),
            "evidence_rows_read": fact(int(sum(s["rows"] for s in evidence_sources)), "evidence_read"),
            "evidence_rows_set_aside": fact(dict(sorted(aside.items())), "set_aside"),
            "gain_of_function_forms": fact([{"gene": g, "form": f, "families": list(GAIN_OF_FUNCTION_FAMILIES), **{k: v for k, v in e.items()}} for (g, f), e in sorted(GAIN_OF_FUNCTION_FORMS.items())], "gain_of_function"),
            "predicted_leads_hidden_for_gain_of_function_forms": fact([{"gene": g, "form": f, "item": i} for g, f, i in result.hidden_for_gain_of_function], "gain_of_function"),
            "approval_looked_up_by_hand": fact([{"item": k, **v} for k, v in sorted(APPROVALS_LOOKED_UP.items())], "approval_lookups"),
            "predicted_leads_withdrawn": fact([{k: w[k] for k in ("gene", "item", "library_id", "finding", "records_checked", "decided")} for w in PREDICTIONS_WITHDRAWN], "predictions_withdrawn"),
            "donor_avoids_withdrawn": fact([{k: w[k] for k in ("gene", "item", "reason", "finding", "records_checked", "withdrawn")} for w in DONOR_AVOIDS_WITHDRAWN], "donor_withdrawn"),
            "audit_notes_applied": fact(dict(sorted(result.audit_applied.items())), "audit_notes"),
            "audit_exclusions": fact(result.audit_exclusions, "audit_exclusions"),
            "audit_exclusions_by_reason": fact(dict(sorted(Counter(e["reason_type"] for e in result.audit_exclusions).items())), "audit_exclusion_reasons"),
            "evidence_pairs_not_placed": fact(unplaced, "not_placed"),
            "evidence_rows_flagged_curated": fact(flagged or {}, "curated"),
            "names_made_distinct": fact(distinct, "distinct"),
            "sources_cited": fact(int(len(sources)), "sources"),
            "sources_by_check_result": fact(dict(sorted(Counter(sources["check_result"]).items())), "sources"),
            "record_checks": fact({
                "records_checked": int((sources["check_result"] == "checked").sum()), "records_flagged": int((sources["check_result"] == "title mismatch").sum()),
                "records_not_found": int((sources["check_result"] == "not found").sum()), "records_retracted": int((sources["check_result"] == "retracted").sum()),
                "records_not_yet_checked": int((sources["check_result"] == CHECK_NOT_YET).sum()), "rows_with_a_flagged_record": int(result.citations.flagged_rows)}, "record_checks"),
            "rows_whose_records_all_fail_the_check": fact(sorted(f"{g}|{f}|{i}" for g, f, i, b in zip(lists["gene"], lists["disease_form"], lists["intervention"], lists["evidence_basis"])
                                                                if b == BASIS_UNCONFIRMED), "record_checks"),
            "rows_by_table": fact({LISTS_FILE: int(len(lists)), AVOID_FILE: int(len(avoid)), GENES_FILE: int(len(genes)), SCORECARD_OUT: int(len(result.scorecard)), SOURCES_FILE: int(len(sources))}, "tables"),
            "pairs_resting_only_on_flagged_curated_rows": fact(sorted({f"{p['gene']}|{p['form']}|{p['library_id']}" for p in result.pairs if p["only_flagged"]}), "curated"),
        },
    }


NOTES_TEMPLATE = """# Build notes of the public tables of version 5

This work is for non-commercial research use only.
Every row is a hypothesis for laboratory testing and never a recommendation or medical advice.
This file is written by `build_atlas_v5.py` and lists the choices of the build and the counts of the tables that it wrote.

## What was built

The lists table has {n_rows} rows for {n_forms_with_rows} of the {n_forms} disease forms and {n_genes_with_rows} of the {n_genes} genes.
Group 1 has {g1} rows, group 2 has {g2}, group 3 has {g3} and the symptom block has {g4}.
The tried-or-avoid table has {n_avoid} rows ({avoid_reasons}).
{n_genes_none} genes have no row in any group and {n_genes_no3} genes have no predicted lead that meets the bar.
The sources table lists {n_sources} records: {n_checked} checked, {n_flagged} flagged because the title or abstract names neither the gene nor its disorder, {n_missing} not found or retracted and {n_unchecked} not yet checked.
{block_d}
{graded}

## Choices where the spec or an input is silent

Each choice is the more conservative reading.

1. The sources table is named `cdg_v5_evidence_sources.csv`, as the spec and the explorer say.
2. Evidence attaches to the form that its row names.
   A row that names no form of a gene with several forms goes to every form of the gene, with a caveat.
   A row whose class fits no form goes to every form, with a caveat.
   A gene with one form takes its row without a caveat.
3. The groups come from `groups_v5.assign`, which needs a scope.
   A row whose scope the source leaves open takes the one scope that the other rows of its pair state.
   A laboratory-model row of a pair that states none is read as aimed at the cause, because group 2 of the spec has no scope condition, and the row carries a caveat.
   A patient row with no scope, in a pair that states none, is not placed in a group.
4. The symptom block is empty from the curated records.
   The rows of the congenital myasthenic syndrome have no study design, because the rubric does not score phenotype-level evidence.
   The row of the seizure benchmark names a group of genes and no gene.
5. A pair is one row.
   A pair with typed negative evidence and benefit is a conflict and goes to the tried-or-avoid table.
   The negative type `conflicting` is a conflict by itself: the pair goes to the tried-or-avoid table with the reason "conflicting evidence" and to no group.
   The direction `mixed` counts as benefit for the group that it earns, and the row carries the note "mixed results"; the direction of the row is `mixed` only when every record that it rests on says so.
   An avoid row also cites the records of the other rows of its pair that found no benefit or harm.
   The disqualified pairs of the donor module are avoid rows with the reason "documented mechanistic reason".
   When the evidence also makes the pair an avoid pair, one row is kept, and the reason that comes first in the order harm, documented mechanistic reason, futility, conflict wins.
6. The reason "does not transfer between forms" is in the spec, but no rule defines when it applies, so no row has it.
7. A predicted lead is not shown when its pair is an avoid pair, or has evidence in any group of the same gene and form.
   An item predicted in both tracks is one row.
8. The exclusion policy of version 4, the dictionaries of `rules_v5.py` (phosphate esters for nutrient leads only), by-products and the supply leads of genes whose enzyme degrades its substrate remove predicted leads.
   The grade S4, and the rule "boxed warning with a matching organ", take a predicted lead out of the main list.
   Leads that left are counted in the facts file and are not rows of the table.
9. Each row is graded for the track of its item: a nutrient as a nutrient, a drug as a drug, and a combination of nutrients as nutrients.
   The members of an equivalence group and the components of a combination are graded, and the worst grade with the union of the reasons is kept.
   A metal graded as a drug still carries the hazard sentence that the layer gives it as a nutrient.
   An item outside the libraries is S3 with a fixed sentence, the reason `NOT_GRADED` and the state "not graded" in the column of the label identifiers.
   The notes of the safety layer (pregnancy, children, liver ranking) are not carried, because the spec has no column for them.
   No row states an amount of a nutrient, so no row is marked as far above the intake limit.
10. Names are those of the version 4 libraries.
    An equivalence group has its group name (L-fucose, D-galactose, manganese), a name written in capitals is set in lower case, and `<element> atom` is the element.
    Two different items with one name in one gene and form get their library identifier added to the name, so that the explorer finds one row per name.
    The kind of an item is the least approved kind that its records name; an item that no record and no library describes is shown as investigational, with a caveat.
    The number of patients treated is read from the strongest records only.
11. A gene is established when the gene panels of the version 3 catalog rate it high evidence, and a candidate otherwise.
12. A record identifier that is neither a PubMed nor a trial number, or is retired, is never cited.
    The result of the check of every cited record is described in choice 16.
    A record that no script, no mark of the evidence table and no checked list has checked is listed as `not yet checked`, the fifth word of the spec for the result of a check, and is never shown as `checked`.
13. Block D is not scored, so the scorecard holds its header and no row, and the explorer says that block D has not been scored.
    The file gets rows when a scoring run of block D exists, and not before.
14. The rows of the curated truth set are shown like other evidence.
    They are flagged in the facts file (`pairs_resting_only_on_flagged_curated_rows`), so that no test of a model can use them.
15. Hormones are not supplements (decision of 30 Nov 2026).
    A predicted lead is excluded from group 3, in both tracks, when an ATC code of its library row starts with G03, H01, H02 or H03, or when its name matches a steroid hormone pattern.
    The reason is "hormone: not a supplement, and its effects reach far beyond the gene"; {n_hormones} predicted leads left under it, and the facts file lists them.
    An evidence row of a hormone is never touched.
16. Every cited record was looked up by `verify_cited_records_v5.py`, which sends the identifier only, and every record stays in each row that cites it, with the result of its check.
    A record is `checked` when the script found it and its title or abstract names the gene or a name of its disorder for at least one table row that cites it, or when a checked list has it.
    A record that nothing has checked is `not yet checked`, a record whose title and abstract name neither is `title mismatch`, and the title and year come from the script first and from the lists second.
    A row with a record that fails the check carries a fixed sentence that says so, followed by the identifiers of the records that failed for that row, in its caveats or, for a tried-or-avoid row, in its note.
    A row of group 1 or 2 whose records all fail keeps its place, because it is a curated row of version 3, and says so in its caveats and in its basis.
    The check does not show that a record says what a row claims.
17. The second reading of 1 Dec 2026 added three things after reading the cited records, and corrected no graded row.
    Four curated additions cite the phase 3 trial of aceneuramic acid, the registered palovarotene trial and the registered acetazolamide trial.
    The audit notes (`evidence/audit_notes_v5.csv`) are sentences of at most 45 words, each with its records in brackets and a quote that the citation check found in one of them.
    A note is added to the caveats of one row of the lists or to the note of one row of the tried-or-avoid table, and its records are added to the records of the row.
    A predicted row has no record of its own, so a predicted row that carries a note lists only the records of the note.
    A note that matches no row, or whose sentence the row already carries, stops the build, and so does a record that is on no checked list.
    The audit exclusions (`evidence/audit_exclusions_v5.csv`) name an evidence row that its record does not bear out.
    Each has one of five reasons: the record is about another disease, no gene test is reported, it is not a model of this condition, it does not show the effect that the row claims, or the item names no drug.
    Each also has a sentence in plain words and a quote that the citation check found in the record.
    The builder sets such a row aside and counts it, and it stops when an exclusion names no row.
    A row that cites several records is set aside only when an exclusion names each of them.
    A set-aside row reaches no group, and a predicted lead for its item, which an evidence row in a group would have hidden, can then be shown in group 3.
    A note or an exclusion changes no group, level, order or score of the rows that stay.
18. The second reading withdrew one disqualified pair of the donor module, N-acetylglucosamine for `GNPNAT1`, after reading the entries of UniProt.
    The module puts a gene on the route of a sugar when a phosphate of the sugar is among the participants of one of its reactions, and `GNPNAT1` only makes that phosphate.
    The sugar is phosphorylated by N-acetylglucosamine kinase to the product of `GNPNAT1`, so it enters below the step of the gene.
    The pair is in no table and is not promoted to a lead, the builder counts it, and the donor module is not edited.
    Every other pair that the module disqualifies for lying on a route or for regulating one was checked against UniProt and kept.
19. The approval status `approved somewhere, not confirmed` has two causes, and each has its own sentence.
    An item that no drug library holds (the library has small molecules only: no antibody, no heparin, no class of drugs, no combination with such a part) cannot have a ChEMBL phase.
    Its caveat says that this project did not look the approval up because the item is not in its library, and that the reader should check that a human product exists.
    A library drug whose ChEMBL record does not show phase 4 keeps the older sentence that ChEMBL does not confirm the approval.
    A combination of library medicines that all have phase 4 has the status `approved for humans (ChEMBL phase 4)`, because each medicine is approved.
    Denosumab was looked up by hand in ChEMBL (CHEMBL1237023, phase 4) and has that status, and the list `APPROVALS_LOOKED_UP` names it.
20. A predicted lead of the family `supply` is not shown in group 3 for a form that the rescue map calls a gain of function.
    Giving the product of a gene restores a missing activity, which is the wrong idea for an enzyme that is already overactive, and the donor module holds the same for donor loading.
    Only `GNE-CDG(ad)` (sialuria, which lacks feedback inhibition and makes too much sialic acid) is such a form in the catalog, so the rule names that form and no other dominant form.
    The hidden lead is a tried-or-avoid row with the reason "documented mechanistic reason", no record, and the sentence that this is a rule of this project and not a published report.
    The rule is a display rule of 1 Dec 2026: it changes no model, score, label, engine output or evidence row.
21. A row of group 2 whose outcome kind is clinical says that the clinical outcome was measured in an animal model, not in people.
    The design of a laboratory model is one word for patient cells and for an animal, so the builder cannot tell them apart from the design.
    The grader defines a clinical outcome as a change in the signs, symptoms, function, growth, survival or events of patients, which cells do not have, so such a row is an outcome of a whole animal.
    The sentence is added to the caveats of the row and changes no group, level, order or score.
22. Six predicted leads that the owner withdrew on 1 Dec 2026 are in no table: haloprogin for `GALE`, iodide for `SLC26A2`, N-acetylglucosamine for `B4GALT1`, azelaic acid for `SRD5A3`, and calcium and calcium gluconate for `TMEM165`.
    A reader judged them biochemically wrong or misleading, and the builder re-checked them against the entries of UniProt and ChEMBL that `PREDICTIONS_WITHDRAWN` names.
    They are not tried-or-avoid rows, because the finding is a reading of this project and not a published report, and the other predicted rows that the reader doubted stay in group 3.
    The rule is a display rule: it changes no model, score, label, engine output or evidence row.
"""


def render_notes(result: Result) -> str:
    lists, avoid, genes, sources = result.lists, result.avoid, result.genes, result.sources
    state = block_d_state(result.scorecard)
    block_d = {NOT_SCORED_YET: "Block D is not scored yet, so the scorecard holds its header and no row.", COULD_NOT_BE_BUILT: "Block D could not be built, and the scorecard says so."}.get(
        state, "Block D is scored and the scorecard holds the scorer output.")
    empty = (genes["n_group1"] == "0") & (genes["n_group2"] == "0") & (genes["n_group3"] == "0") & (genes["n_symptom"] == "0")
    return NOTES_TEMPLATE.format(
        n_rows=len(lists), n_forms_with_rows=lists[["gene", "disease_form"]].drop_duplicates().shape[0], n_forms=N_FORMS, n_genes_with_rows=lists["gene"].nunique(), n_genes=N_GENES,
        g1=int((lists["group"] == "1").sum()), g2=int((lists["group"] == "2").sum()), g3=int((lists["group"] == "3").sum()), g4=int((lists["group"] == "4").sum()), n_avoid=len(avoid),
        avoid_reasons="; ".join(f"{n} {reason}" for reason, n in sorted(Counter(avoid["reason_type"]).items())) or "none", n_genes_none=int(empty.sum()), n_genes_no3=int((genes["n_group3"] == "0").sum()),
        n_sources=len(sources), n_checked=int((sources["check_result"] == "checked").sum()), n_flagged=int((sources["check_result"] == "title mismatch").sum()),
        n_missing=int(sources["check_result"].isin(["not found", "retracted"]).sum()), n_unchecked=int((sources["check_result"] == CHECK_NOT_YET).sum()), block_d=block_d, graded=result.facts["graded_harvest"]["statement"],
        n_hormones=int(sum(1 for e in result.excluded if e["reason"] == curated.HORMONE_REASON)))


# ---------------------------------------------------------------------------------------------------------------------------------- run
def build(graded: Path | None = GRADED, consolidated: Path = CONSOLIDATED, additions: Path | None = CURATED_ADDITIONS, audit_notes: Path | None = AUDIT_NOTES,
          audit_exclusions: Path | None = AUDIT_EXCLUSIONS) -> Result:
    evidence, used = load_evidence(consolidated, graded, additions)
    ctx = load_context()
    return build_tables(ctx, evidence, used, audit=load_audit(ctx.checked, audit_notes, audit_exclusions))


def write_all(result: Result, out: Path) -> list[Path]:
    out = Path(out)
    written = [io_v5.write_csv(out / LISTS_FILE, result.lists), io_v5.write_csv(out / AVOID_FILE, result.avoid), io_v5.write_csv(out / GENES_FILE, result.genes),
               io_v5.write_csv(out / SCORECARD_OUT, result.scorecard), io_v5.write_csv(out / SOURCES_FILE, result.sources)]
    facts = dict(result.facts)
    facts["tables"] = {name: {"rows": len(frame), "sha256": io_v5.sha256_file(out / name)} for name, frame in
                       ((LISTS_FILE, result.lists), (AVOID_FILE, result.avoid), (GENES_FILE, result.genes), (SCORECARD_OUT, result.scorecard), (SOURCES_FILE, result.sources))}
    written.append(io_v5.write_json(out / FACTS_FILE, facts))
    written.append(io_v5.write_text(out / NOTES_FILE, result.notes))
    return written


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", default=str(HERE), help="the folder for the tables (default: next to this file)")
    parser.add_argument("--graded", default=str(GRADED), help="the graded harvest table, used when it exists")
    args = parser.parse_args(argv)
    out = paths_v5.check_writable(args.out)
    result = build(graded=Path(args.graded))
    for path in write_all(result, out):
        print(f"wrote {path.name}")
    counts = result.facts["counts"]
    print(f"rows by group {counts['rows_by_group']['value']}, avoid rows {counts['avoid_rows']['value']}, genes without any row {counts['genes_without_any_row']['value']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
