#!/usr/bin/env python3
"""One table of what version 3 already knows about treatments for each CDG gene and disease form (protocol section 8.1, the curated part of the evidence layer).

Sources (one table row per gene and source row; a source row that names several genes gives one row per gene):
  `repurposing_v3/shared/truth_set.csv`                          33 curated treatments, used for DESCRIPTION only (flag `from_curated_truth_set`)
  `repurposing_v3/shared/cdg_benchmarks.csv`                     11 nutrient and cofactor benchmarks
  `repurposing_v3/shared/cdg_candidates_ranked.csv`              16 curated candidate contexts (only the evidence columns are read)
  `repurposing_v3/validation_package/inputs/shortlist.csv`       45 pairs with prior-art grades (only the evidence columns are read)
  `repurposing_v3/benchmark/results/litcheck_v3_pairs.csv`       321 blinded pairs with a grade of the rubric
Side inputs, used for lookups and flags only, never as rows:
  `cdg_gene_rescue_map.csv` (forms), `cdg_gene_universe_v2.csv` (status of the gene), the version 4 libraries and `equivalence_v4.csv` (items),
  `checked_sources_v4.csv` and the retired identifiers of `biochemical_rules_v4.py` (marks on identifiers), `litcheck/grading/grades_*.csv` (the short quotes of the
  graders, matched to the final grade), `atlas/inputs/sources/pair_notes.csv` (hand-written audit notes on shortlist pairs, used as a flag).
No model output is read: no score, rank, lead, prediction table, harvest file or label block, and the columns of the sources that say how a pair was proposed are not carried.

Every mapped value of a row rests on a phrase of a source cell (column `mapping_basis`: `field<-row.column: phrase`), and the build stops if a phrase is not found in its cell.
Where a source is silent the value stays empty or `not stated`; where its words allow several readings the lowest is taken (rules in `CONSOLIDATION_NOTES_V5.md`).
This work is for non-commercial research use only.

usage: repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/consolidate_v3_records_v5.py [--out PATH]
"""
from __future__ import annotations

import argparse
import ast
import glob
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

V5 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(V5 / "shared"))
import io_v5  # noqa: E402
import paths_v5  # noqa: E402

V3, V4 = paths_v5.V3, paths_v5.V4
OUT = V5 / "evidence" / "evidence_v3_consolidated_v5.csv.gz"

# ---------------------------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------------------------
SOURCES = {
    "truth_set": dict(path=V3 / "shared" / "truth_set.csv", id="truth_id", gene="gene", item="intervention"),
    "cdg_benchmarks": dict(path=V3 / "shared" / "cdg_benchmarks.csv", id="benchmark_id", gene="genes", item="intervention"),
    "cdg_candidates_ranked": dict(path=V3 / "shared" / "cdg_candidates_ranked.csv", id="id", gene="genes", item="drug"),
    "shortlist": dict(path=V3 / "validation_package" / "inputs" / "shortlist.csv", id="pair_id", gene="gene", item="intervention"),
    "litcheck_v3_pairs": dict(path=V3 / "benchmark" / "results" / "litcheck_v3_pairs.csv", id="pair_id", gene="gene", item="intervention_name"),
}
SOURCE_ORDER = tuple(SOURCES)
# The columns of each source that are read.  The other columns of the candidate and shortlist files say how a pair was proposed or ranked (model side) and are never read.
READ_COLUMNS = {
    "truth_set": None,
    "cdg_benchmarks": None,
    "cdg_candidates_ranked": ("id", "drug", "genes", "group", "tier", "direction", "rescue", "scope", "functional", "clinical", "status", "refs"),
    "shortlist": ("pair_id", "gene", "intervention", "evidence_level", "one_line_summary", "contra_evidence", "pmids", "nct_ids", "caveats"),
    "litcheck_v3_pairs": ("pair_id", "gene", "kind", "intervention_id", "intervention_name", "level", "contra", "best_pmid", "best_nct", "justification"),
}
RESCUE_MAP = V3 / "shared" / "cdg_gene_rescue_map.csv"
UNIVERSE = V3 / "shared" / "cdg_gene_universe_v2.csv"
LIB_DIR = V4 / "shared" / "library_v4"
LIB_MASTER, LIB_DRUG, LIB_NUTR, LIB_EQUIV = (LIB_DIR / n for n in ("L_therapeutics_v4.csv", "L_drug_approved_v4.csv", "L_nutr_clean_v4.csv", "equivalence_v4.csv"))
CHECKED = V4 / "methods" / "curation_v4" / "checked_sources_v4.csv"
RULES_V4 = V4 / "methods" / "curation_v4" / "biochemical_rules_v4.py"
GRADES_GLOB = str(V3 / "litcheck" / "grading" / "grades_*.csv")
PAIR_NOTES = V3 / "atlas" / "inputs" / "sources" / "pair_notes.csv"
EM_DASH = chr(0x2014)                                                  # the house style has no em dash; a quote that holds one gets a plain hyphen
RETIRED_PMIDS = ("23887874", "32040548", "22460903", "28530672", "29066510")      # the list of the owner; checked against RULES_V4 at run time

# ---------------------------------------------------------------------------------------------
# vocabularies
# ---------------------------------------------------------------------------------------------
DESIGNS = ("guideline or consensus", "trial with results", "trial without results", "cohort of 5 or more", "case report or small series", "patient cells or disease model", "mechanism only", "review or hypothesis", "none")
DIRECTIONS = ("benefit", "no benefit", "harm", "mixed", "not stated")
OUTCOMES = ("clinical", "biochemical", "cellular", "none")
SCOPES = ("cause", "symptom", "general care")
KINDS = ("approved drug", "investigational", "nutrient", "diet", "biologic", "combination")
NEGATIVE_TYPES = ("harm", "futility in a controlled trial", "documented mechanistic reason", "non-response in some patients", "no effect on one organ", "none", "conflicting")
FORMS = ("recessive", "dominant", "somatic", "X-linked", "not_resolved")
DESIGN_BASES = ("source_level_map", "stated_in_row", "stated_in_linked_row", "lowest_consistent", "override_by_caveat", "not_stated")
REGRADE_REASONS = ("direction_conflict", "e_level_conflict", "retired_record", "no_design", "source_level_mismatch", "v3_audit_note")
E_LEVELS = ("E0", "E1", "E2", "E3", "E4", "E5")

# The rubric (repurposing_v3/litcheck/RUBRIC.md) read backwards: the design that each level names, for the sources that carry a level of the rubric.
LEVEL_TO_DESIGN = {"E0": "none", "E1": "review or hypothesis", "E2": "mechanism only", "E3": "patient cells or disease model"}      # E4 and E5 name several designs: curated per row
PATIENT_DESIGNS_E5 = ("guideline or consensus", "trial with results", "cohort of 5 or more")


def derive_e_level(design: str, direction: str, outcome_kind: str) -> str:
    """The level of RUBRIC.md that follows from design, direction and kind of outcome only (rules R0 to R7 of the notes); empty when there is no design."""
    if not design:
        return ""                                                       # R0
    if design == "none":
        return "E0"                                                     # R1
    if design == "review or hypothesis":
        return "E1"                                                     # R2
    if design == "mechanism only":
        return "E2"                                                     # R3
    if design == "patient cells or disease model":
        return "E3"                                                     # R4
    if design in ("trial without results", "case report or small series"):
        return "E4"                                                     # R5 and R6
    if design in PATIENT_DESIGNS_E5:
        return "E5" if direction == "benefit" and outcome_kind in ("clinical", "biochemical", "") else "E4"       # R7
    raise ValueError(f"unknown design {design!r}")


# ---------------------------------------------------------------------------------------------
# curated facts: every value names the phrase of a source cell that it rests on
# ---------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class V:
    """A value, the column and the phrase of a source row that support it; `row` is a linked row when the phrase is in the row that this row points to; `how` says how a design was chosen."""
    value: str
    col: str
    phrase: str
    row: str = ""
    how: str = ""


NONE_V = None       # an explicit "the source gives no value"

# truth_set.csv (33 rows): the class, the label and the notes of the row; a linked row (`source_table_id`) is used where the row itself is silent and the phrase is marked with `row`.
TRUTH_FACTS = {
    "T01": dict(design=V("guideline or consensus", "notes", "guideline-supported"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "mechanism_class", "bypass_supplementation")),
    "T02": dict(design=V("case report or small series", "notes", "case evidence", how="lowest_consistent"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "mechanism_class", "bypass_supplementation")),
    "T03": dict(design=V("case report or small series", "notes", "open-label series", how="lowest_consistent"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "mechanism_class", "substrate_augmentation")),
    "T04": dict(design=V("case report or small series", "notes", "human case evidence"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "mechanism_class", "substrate_augmentation"), neg=V("non-response in some patients", "notes", "variable response")),
    "T05": dict(design=V("case report or small series", "notes", "case-based"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "mechanism_class", "bypass_supplementation")),
    "T06": dict(design=V("case report or small series", "notes", "case-based"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "mechanism_class", "cofactor_replacement")),
    "T07": dict(design=V("case report or small series", "notes", "patient report"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "mechanism_class", "cofactor_replacement"), kind=V("combination", "notes", "combination"), components=("manganese", "D-galactose")),
    "T08": dict(design=V("case report or small series", "notes", "small human series"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "mechanism_class", "bypass_supplementation")),
    "T09": dict(design=V("case report or small series", "clinical", "G6PC3 case evidence", row="C01"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "functional", "causal toxin-clearance defects", row="C01")),
    "T10": dict(design=V("cohort of 5 or more", "clinical", "112-patient questionnaire", row="C01"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "functional", "causal toxin-clearance defects", row="C01"),
                form=V("SLC37A4-CDG(ar)", "notes", "recessive SLC37A4 only")),
    "T11": dict(design=V("case report or small series", "notes", "single patient"), direction=V("benefit", "label", "positive_strict"), scope=V("cause", "mechanism_class", "transcriptional_rescue"), n=V("1", "notes", "single patient"),
                variants=V("promoter variant", "mechanism_class", "promoter variant")),
    "T12": dict(design=V("patient cells or disease model", "notes", "patient-cell rescue"), direction=V("benefit", "notes", "partial patient-cell rescue"), outcome=V("cellular", "notes", "patient-cell rescue"),
                form=V("DHDDS-CDG(ad)", "scope", "dominant neurological DHDDS", row="C03")),
    "T13": dict(design=V("patient cells or disease model", "notes", "mouse efficacy"), direction=V("benefit", "notes", "mouse efficacy"), outcome=V("cellular", "notes", "mouse efficacy"), scope=V("cause", "mechanism_class", "bypass_supplementation")),
    "T14": dict(design=V("patient cells or disease model", "notes", "patient-cell and animal"), direction=V("benefit", "label", "positive_weak"), outcome=V("cellular", "notes", "patient-cell and animal")),
    "T15": dict(design=V("patient cells or disease model", "notes", "fly genetic and pharmacological support"), direction=V("benefit", "label", "positive_weak"), outcome=V("cellular", "notes", "fly")),
    "T16": dict(design=V("patient cells or disease model", "notes", "fly and genetic modifier"), direction=V("benefit", "label", "positive_weak"), outcome=V("cellular", "notes", "fly")),
    "T17": dict(design=V("patient cells or disease model", "notes", "fly only"), direction=V("benefit", "label", "positive_weak"), outcome=V("cellular", "notes", "fly only")),
    "T18": dict(design=V("patient cells or disease model", "notes", "conference abstract, fly"), direction=V("benefit", "label", "positive_weak"), outcome=V("cellular", "notes", "fly")),
    "T19": dict(design=V("patient cells or disease model", "notes", "fly eye only"), direction=V("benefit", "label", "positive_weak"), outcome=V("cellular", "notes", "fly eye only")),
    "T20": dict(design=V("patient cells or disease model", "notes", "zebrafish plus patient-cell pathology"), direction=V("benefit", "label", "positive_weak"), outcome=V("cellular", "notes", "zebrafish"),
                form=V("NUS1-CDG(ad)", "scope", "NUS1 haploinsufficiency", row="C10")),
    "T21": dict(design=V("case report or small series", "notes", "single patient"), direction=V("benefit", "label", "positive_weak"), n=V("1", "notes", "single patient"), scope=V("cause", "rescue", "residual enzyme support", row="C11")),
    "T22": dict(design=NONE_V, direction=V("benefit", "label", "symptomatic"), scope=V("symptom", "label", "symptomatic")),
    "T23": dict(design=NONE_V, direction=V("benefit", "label", "symptomatic"), scope=V("symptom", "label", "symptomatic")),
    "T24": dict(design=NONE_V, direction=V("benefit", "label", "symptomatic"), scope=V("symptom", "label", "symptomatic")),
    "T25": dict(design=NONE_V, direction=V("benefit", "label", "symptomatic"), scope=V("symptom", "label", "symptomatic")),
    "T26": dict(design=NONE_V, direction=V("benefit", "label", "symptomatic"), scope=V("symptom", "label", "symptomatic")),
    "T27": dict(design=NONE_V, direction=V("benefit", "label", "symptomatic"), scope=V("symptom", "label", "symptomatic")),
    "T28": dict(design=NONE_V, direction=V("benefit", "label", "symptomatic"), scope=V("symptom", "label", "symptomatic")),
    "T29": dict(design=V("trial without results", "clinical", "no posted results", row="C12"), direction=V("no benefit", "notes", "terminated for futility"), scope=V("cause", "rescue", "metabolic rescue", row="C12"),
                neg=V("futility in a controlled trial", "notes", "phase 3 terminated for futility")),
    "T30": dict(design=V("trial with results", "notes", "randomized primary comparison"), direction=V("no benefit", "notes", "comparison null"), scope=V("symptom", "direction", "symptomatic pH/excitability modulation", row="C13"),
                neg=V("futility in a controlled trial", "notes", "randomized primary comparison null")),
    "T31": dict(design=V("trial with results", "notes", "negative randomized trial"), direction=V("no benefit", "notes", "negative randomized trial"),
                neg=V("futility in a controlled trial", "notes", "negative randomized trial")),
    "T32": dict(design=V("trial with results", "notes", "negative randomized trial"), direction=V("no benefit", "notes", "negative randomized trial"),
                neg=V("futility in a controlled trial", "notes", "negative randomized trial"), form=V("EXT2-CDG(ad)", "scope", "Dominant multiple hereditary exostoses", row="C14")),
    "T33": dict(design=NONE_V, direction=V("no benefit", "notes", "does not bypass PMM2"), scope=V("cause", "mechanism_class", "no_bypass"), neg=V("documented mechanistic reason", "mechanism_class", "PMM2 is the Man-6-P to Man-1-P step")),
}
# The class of the item, as the truth set writes it, gives the kind.
TRUTH_CLASS_TO_KIND = {"nutrient": "nutrient", "cofactor": "nutrient", "repurposed_drug": "approved drug", "investigational_nutrient": "investigational", "investigational_drug": "investigational"}

BENCHMARK_FACTS = {
    "B01": dict(design=V("guideline or consensus", "evidence", "guideline-supported"), direction=V("benefit", "mechanism", "oral treatment improves several systemic features"), outcome=V("clinical", "mechanism", "improves several systemic features"),
                scope=V("cause", "category", "substrate bypass"), neg=V("no effect on one organ", "limitations", "Not reliable reversal of established liver fibrosis")),
    "B02": dict(design=V("case report or small series", "evidence", "case evidence", how="lowest_consistent"), direction=V("benefit", "limitations", "Not all systemic consequences corrected"), scope=V("cause", "category", "nucleotide-sugar support")),
    "B03": dict(design=V("case report or small series", "evidence", "Human intervention evidence", how="lowest_consistent"), direction=V("benefit", "interpretation", "Benchmark / contextual route"), scope=V("cause", "category", "substrate augmentation")),
    "B04": dict(design=V("case report or small series", "evidence", "Human case evidence"), direction=V("benefit", "interpretation", "Benchmark / contextual route"), scope=V("cause", "category", "substrate augmentation"), neg=V("non-response in some patients", "limitations", "Variable response")),
    "B05": dict(design=V("case report or small series", "evidence", "Human case-based evidence"), direction=V("benefit", "interpretation", "Benchmark / contextual route"), scope=V("cause", "category", "salvage bypass")),
    "B06": dict(design=V("case report or small series", "evidence", "Human case-based evidence"), direction=V("benefit", "interpretation", "Benchmark / contextual route"), scope=V("cause", "category", "cofactor replacement"),
                kind=V("combination", "intervention", "plus selected galactose/uridine approaches"), components=("manganese", "galactose", "uridine")),
    "B07": dict(design=V("case report or small series", "evidence", "Patient report"), direction=V("benefit", "interpretation", "Benchmark / contextual route"), scope=V("cause", "category", "cofactor / substrate support"),
                kind=V("combination", "intervention", "manganese plus D-galactose"), components=("manganese", "D-galactose")),
    "B08": dict(design=V("case report or small series", "evidence", "Human small-series evidence"), direction=V("benefit", "interpretation", "Benchmark / contextual route"), scope=V("cause", "category", "pyrimidine salvage bypass")),
    "B09": dict(design=V("patient cells or disease model", "evidence", "Mouse efficacy"), direction=V("benefit", "evidence", "Mouse efficacy"), outcome=V("cellular", "evidence", "Mouse efficacy"), scope=V("cause", "category", "substrate augmentation"),
                kind=V("investigational", "category", "investigational development")),
    "B10": dict(design=V("case report or small series", "evidence", "Selected patient reports"), direction=V("benefit", "category", "seizure management benchmark"), scope=V("symptom", "category", "seizure management benchmark"),
                neg=V("non-response in some patients", "limitations", "Heterogeneous response")),
    "B11": dict(design=V("trial without results", "evidence", "Recruiting registry"), direction=V("not stated", "evidence", "efficacy not established"), outcome=V("none", "evidence", "efficacy not established"),
                form=V("DHDDS-CDG(ad)", "limitations", "Eligibility requires heterozygous DHDDS"), record_ids=V("NCT07572825", "mechanism", "NCT07572825")),
}

# cdg_candidates_ranked.csv: a gene-specific entry (row id, gene) is merged over the entry of the row.
CANDIDATE_FACTS = {
    "C01": dict(direction=V("benefit", "functional", "neutrophil metabolic/function rescue"), scope=V("cause", "functional", "causal toxin-clearance defects")),
    "C02": dict(design=V("case report or small series", "tier", "single_patient_plus_molecular_rescue"), n=V("1", "clinical", "Single-patient"), direction=V("benefit", "clinical", "seizure cessation"), outcome=V("clinical", "clinical", "seizure cessation"),
                scope=V("cause", "rescue", "expression and surface-GPI restoration"), variants=V("promoter -270 Sp1-site", "scope", "PIGM promoter -270 Sp1-site")),
    "C03": dict(design=V("patient cells or disease model", "tier", "partial_patient_cell_rescue"), direction=V("benefit", "functional", "lysosomal calcium improved"), outcome=V("cellular", "functional", "donor lines"),
                form=V("DHDDS-CDG(ad)", "scope", "dominant neurological DHDDS")),
    "C04": dict(design=V("patient cells or disease model", "tier", "weak_partial_patient_cell_and_animal_signal"), direction=V("benefit", "functional", "worm benefits"), outcome=V("cellular", "functional", "patient lines")),
    "C05": dict(design=V("patient cells or disease model", "tier", "fly_genetic_and_pharmacological_support"), direction=V("benefit", "functional", "drug rescue"), outcome=V("cellular", "scope", "fly model")),
    "C06": dict(design=V("patient cells or disease model", "tier", "fly_and_genetic_modifier_support"), direction=V("benefit", "functional", "Fly survival rescue"), outcome=V("cellular", "functional", "Fly survival rescue")),
    "C07": dict(design=V("patient cells or disease model", "tier", "fly_rescue_only"), direction=V("benefit", "functional", "improved knockdown survival"), outcome=V("cellular", "scope", "knockdown flies")),
    "C08": dict(design=V("patient cells or disease model", "tier", "conference_abstract_fly_signal"), direction=V("benefit", "functional", "COX rescue"), outcome=V("cellular", "scope", "fly model")),
    "C09": dict(design=V("patient cells or disease model", "tier", "limited_fly_eye_rescue_with_conflicting_endpoints"), direction=V("mixed", "tier", "conflicting_endpoints"), outcome=V("cellular", "scope", "fly model"),
                neg=V("conflicting", "tier", "conflicting_endpoints")),
    "C10": dict(design=V("patient cells or disease model", "tier", "zebrafish_rescue_plus_patient_cell_pathology"), direction=V("benefit", "functional", "zebrafish rescue"), outcome=V("cellular", "functional", "zebrafish rescue"),
                form=V("NUS1-CDG(ad)", "scope", "NUS1 haploinsufficiency")),
    "C11": dict(design=V("case report or small series", "tier", "single_patient_uncontrolled"), n=V("1", "scope", "one treated child"), direction=V("benefit", "functional", "PMM2 activity increase reported"),
                outcome=V("biochemical", "functional", "PMM2 activity increase"), scope=V("cause", "rescue", "residual enzyme support")),
    "C12": dict(design=V("trial without results", "clinical", "no posted results"), direction=V("no benefit", "clinical", "terminated due to futility"), scope=V("cause", "rescue", "metabolic rescue"),
                neg=V("futility in a controlled trial", "tier", "clinical_futility"), record_ids=V("NCT04925960", "clinical", "NCT04925960")),
    "C13": dict(design=V("trial with results", "clinical", "RCT primary"), direction=V("mixed", "tier", "conflicting_clinical_evidence"), scope=V("symptom", "direction", "symptomatic pH/excitability modulation"),
                neg=V("conflicting", "tier", "conflicting_clinical_evidence")),
    "C14": dict(design=V("trial with results", "clinical", "no significant efficacy"), direction=V("no benefit", "clinical", "no significant efficacy"),
                neg=V("futility in a controlled trial", "tier", "negative_randomized_clinical")),
    "C15": dict(design=NONE_V, direction=V("benefit", "clinical", "support selected CMS use"), scope=V("symptom", "group", "symptomatic_benchmark")),
    "C16": dict(design=NONE_V, direction=V("benefit", "clinical", "phenotype-specific adjunct"), scope=V("symptom", "group", "symptomatic_benchmark")),
}
CANDIDATE_GENE_FACTS = {
    ("C01", "G6PC3"): dict(design=V("case report or small series", "clinical", "G6PC3 case evidence")),
    ("C01", "SLC37A4"): dict(design=V("cohort of 5 or more", "clinical", "112-patient questionnaire"), form=V("SLC37A4-CDG(ar)", "scope", "recessive SLC37A4")),
    ("C14", "EXT2"): dict(form=V("EXT2-CDG(ad)", "scope", "Dominant multiple hereditary exostoses")),
}
# The kind of a candidate follows the first words of its `status` where it states one; otherwise the flags of the library.
STATUS_TO_KIND = (("US approved", "approved drug"), ("EU approved", "approved drug"), ("US labeled", "approved drug"), ("US oral albuterol labeling", "approved drug"), ("Investigational", "investigational"))

# shortlist.csv: E4 and E5 name several designs and E3 can be generous, so those rows are curated; E0 to E2 are read from the level.
SHORTLIST_FACTS = {
    "P03": dict(design=V("cohort of 5 or more", "one_line_summary", "10-patient cohort"), n=V("10", "one_line_summary", "10-patient cohort"), direction=V("benefit", "one_line_summary", "gives seizure control"), outcome=V("clinical", "one_line_summary", "seizure control")),
    "P12": dict(design=V("cohort of 5 or more", "one_line_summary", "5-child series"), n=V("5", "one_line_summary", "5-child series"), direction=V("benefit", "one_line_summary", "resolves hypoglycemia, diarrhea and enteropathy"),
                outcome=V("clinical", "one_line_summary", "resolves hypoglycemia, diarrhea and enteropathy")),
    "P13": dict(design=V("guideline or consensus", "one_line_summary", "consensus guideline PMID 32681750"), direction=V("benefit", "one_line_summary", "is the recommended treatment"), neg=V("no effect on one organ", "contra_evidence", "does not correct the cardiomyopathy")),
    "P15": dict(design=V("review or hypothesis", "caveats", "ADP-mannose or acylated M1P prodrugs (E1 only", how="override_by_caveat"), direction=V("not stated", "caveats", "ADP-mannose or acylated M1P prodrugs (E1 only")),
    "P34": dict(design=V("guideline or consensus", "one_line_summary", "is the recommended therapy of SLC39A8-CDG (GeneReviews"), direction=V("benefit", "one_line_summary", "with benefit in case reports and series")),
    "P36": dict(design=V("cohort of 5 or more", "one_line_summary", "10 SLC35A2-CDG patients"), n=V("10", "one_line_summary", "10 SLC35A2-CDG patients"), direction=V("benefit", "one_line_summary", "D-galactose improved 10 SLC35A2-CDG patients"),
                outcome=V("biochemical", "one_line_summary", "biochemical markers")),
    "P09": dict(design=V("case report or small series", "one_line_summary", "One patient with biallelic GFUS variants"), n=V("1", "one_line_summary", "One patient with biallelic GFUS variants"), direction=V("benefit", "one_line_summary", "normalised fucosylation"),
                outcome=V("biochemical", "one_line_summary", "normalised fucosylation")),
    "P35": dict(design=V("case report or small series", "one_line_summary", "one patient improved on combined manganese and D-galactose"), n=V("1", "one_line_summary", "one patient improved on combined manganese and D-galactose"),
                direction=V("benefit", "one_line_summary", "one patient improved on combined manganese and D-galactose")),
    "P37": dict(design=V("case report or small series", "one_line_summary", "three independent reports"), direction=V("benefit", "one_line_summary", "benefited LAD II or SLC35C1-CDG patients"),
                neg=V("non-response in some patients", "contra_evidence", "worked in some but not all known LAD II cases")),
    "P14": dict(design=V("case report or small series", "one_line_summary", "A woman with PGM1-CDG kept galactose intake"), direction=V("benefit", "one_line_summary", "lactose-restricted diets worsened four patients"),
                neg=V("non-response in some patients", "contra_evidence", "no improvement on a lactose-rich diet")),
    "P02": dict(design=V("mechanism only", "caveats", "not a disease model, so read it as E2 to E3", how="override_by_caveat"), direction=V("not stated", "caveats", "not a disease model, so read it as E2 to E3")),
    "P06": dict(design=V("patient cells or disease model", "one_line_summary", "T-cell-specific Gfat1-deficient mice"), direction=V("benefit", "one_line_summary", "Dietary glucosamine overcame the loss"), outcome=V("cellular", "one_line_summary", "mice")),
    "P45": dict(design=V("patient cells or disease model", "one_line_summary", "Gfpt1-deficient C2C12 myoblasts and muscle-specific Gfpt1 knockout mice"), direction=V("benefit", "one_line_summary", "Galactose rescued"), outcome=V("cellular", "one_line_summary", "myoblasts")),
    "P04": dict(design=V("patient cells or disease model", "one_line_summary", "hypomorphic gale worm model"), direction=V("benefit", "one_line_summary", "the only preclinical benefit"), outcome=V("cellular", "one_line_summary", "worm model"),
                neg=V("harm", "contra_evidence", "become ill on a lactose-containing diet")),
    "P05": dict(neg=V("harm", "one_line_summary", "makes generalized GALE deficiency symptomatic")),
}

# litcheck_v3_pairs.csv: the 8 textbook-positive calibration pairs graded E4 or E5; the other levels are read from the level.
LITCHECK_FACTS = {
    "Q0043": dict(design=V("cohort of 5 or more", "justification", "Nine treated with outcomes"), n=V("9", "justification", "Nine treated with outcomes"), direction=V("benefit", "justification", "benefit reported meets E5"),
                  outcome=V("clinical", "justification", "improved clinically and biochemically"), neg=V("non-response in some patients", "justification", "seven non-responders")),
    "Q0112": dict(design=V("case report or small series", "justification", "Fewer than 5 treated patients"), n=V("1", "justification", "one patient given oral fucose"), direction=V("benefit", "justification", "improved clinically and biochemically"),
                  outcome=V("clinical", "justification", "improved clinically and biochemically")),
    "Q0193": dict(design=V("cohort of 5 or more", "justification", "Case series of 5 children"), n=V("5", "justification", "Case series of 5 children"), direction=V("benefit", "justification", "diarrhea and hypoglycemia resolved in all"),
                  outcome=V("clinical", "justification", "diarrhea and hypoglycemia resolved in all")),
    "Q0216": dict(design=V("case report or small series", "justification", "One patient, so case report level"), n=V("1", "justification", "Single GFUS-CDG patient"), direction=V("benefit", "justification", "protein fucosylation normalized"),
                  outcome=V("clinical", "justification", "growth and cognition improved")),
    "Q0253": dict(design=V("case report or small series", "justification", "Only one treated patient is reported"), n=V("1", "justification", "One TMEM165-CDG patient"), direction=V("benefit", "justification", "full correction of hypoglycosylation and clinical improvement"),
                  outcome=V("clinical", "justification", "clinical improvement")),
    "Q0273": dict(design=V("cohort of 5 or more", "justification", "16-patient monitoring-index cohort"), direction=V("benefit", "justification", "report coagulation, glycosylation and clinical improvement"),
                  outcome=V("clinical", "justification", "clinical improvement"), neg=V("no effect on one organ", "justification", "Cardiac function did not improve")),
    "Q0300": dict(design=V("case report or small series", "justification", "Single treated patient"), n=V("1", "justification", "One infant with SLC39A8-CDG"), direction=V("benefit", "justification", "improved clinically"),
                  outcome=V("clinical", "justification", "improved clinically")),
    "Q0306": dict(design=V("case report or small series", "justification", "Fewer than 5 treated patients"), n=V("2", "justification", "Two TMEM165-CDG patients"), direction=V("benefit", "justification", "improved biochemically and clinically"),
                  outcome=V("clinical", "justification", "improved biochemically and clinically")),
}

HGVS_PROTEIN = re.compile(r"\bp\.[A-Z][a-z]{2}\d+(?:[A-Z][a-z]{2}|\*|Ter|fs)\b")
NCT_ID = re.compile(r"^NCT\d{8}$")
CONTRA_TEXT_RE = (("strong", re.compile(r"\bstrong:")), ("weak", re.compile(r"\bweak:")))
ALL_FACTS = {**TRUTH_FACTS, **BENCHMARK_FACTS, **CANDIDATE_FACTS, **SHORTLIST_FACTS, **LITCHECK_FACTS}


# ---------------------------------------------------------------------------------------------
# readers
# ---------------------------------------------------------------------------------------------
def read_table(path: Path | str, usecols=None) -> pd.DataFrame:
    return pd.read_csv(path, dtype=str, keep_default_na=False, usecols=list(usecols) if usecols else None)


def relative(path: Path) -> str:
    return path.resolve().relative_to(paths_v5.REPO.resolve()).as_posix()


def norm_name(text: str) -> str:
    """A name for exact matching: HTML tags removed, blanks collapsed, case folded; nothing else (no stripping of salts or stereo prefixes)."""
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", text)).strip().casefold()


def load_sources() -> dict[str, pd.DataFrame]:
    frames = {}
    for key, spec in SOURCES.items():
        frame = read_table(spec["path"], READ_COLUMNS[key])
        if not frame[spec["id"]].is_unique:
            raise ValueError(f"{key}: a row identifier is used twice")
        frames[key] = frame
    return frames


def load_forms() -> dict[str, list[tuple[str, str]]]:
    """gene -> [(form label, class of the form)] from the rescue map, in the order of the file."""
    frame = read_table(RESCUE_MAP, ("gene", "mechanism_label", "inheritance"))
    out: dict[str, list[tuple[str, str]]] = {}
    for row in frame.itertuples(index=False):
        out.setdefault(row.gene, []).append((row.mechanism_label, inheritance_class(row.inheritance)))
    return out


def inheritance_class(raw: str) -> str:
    """The class of a form from the inheritance text of the rescue map: one class, or `not_resolved` when the text names none or more than one."""
    found = set()
    for part in (p.strip() for p in raw.split("|")):
        upper = part.upper()
        if part.lower() == "ar" or upper.startswith("BIALLELIC"):
            found.add("recessive")
        elif part.lower() == "ad" or upper.startswith("MONOALLELIC"):
            found.add("dominant")
        elif upper.startswith("X-LINKED"):
            found.add("X-linked")
        elif "SOMATIC" in upper:
            found.add("somatic")
    return found.pop() if len(found) == 1 else "not_resolved"


def load_universe() -> pd.DataFrame:
    return read_table(UNIVERSE, ("gene", "evidence_tier", "scope_boundary")).set_index("gene")


class Library:
    """The master table of version 4 (`L_therapeutics_v4.csv`), the two scored libraries and the equivalence groups."""

    def __init__(self) -> None:
        cols = ("therapeutic_id", "v3_ids", "name", "is_approved_drug", "is_clinical_investigational", "is_supplement_nutrient")
        self.master = read_table(LIB_MASTER, cols)
        if not self.master["therapeutic_id"].is_unique:
            raise ValueError("a therapeutic_id is used twice in the master library")
        self.by_t4 = self.master.set_index("therapeutic_id")
        self.by_v3 = {v: t for t, v in zip(self.master["therapeutic_id"], self.master["v3_ids"]) if v}
        self.by_name: dict[str, list[str]] = {}
        for t4, name in zip(self.master["therapeutic_id"], self.master["name"]):
            self.by_name.setdefault(norm_name(name), []).append(t4)
        self.drug_ids = set(read_table(LIB_DRUG, ("therapeutic_id",))["therapeutic_id"])
        self.nutr_ids = set(read_table(LIB_NUTR, ("therapeutic_id",))["therapeutic_id"])
        equiv = read_table(LIB_EQUIV, ("therapeutic_id", "group_id", "group_name"))
        self.group_of_t4 = dict(zip(equiv["therapeutic_id"], equiv["group_id"]))
        self.group_by_name: dict[str, str] = {}
        self.group_members: dict[str, list[str]] = {}
        for t4, gid, gname in zip(equiv["therapeutic_id"], equiv["group_id"], equiv["group_name"]):
            self.group_by_name.setdefault(norm_name(gname), gid)
            self.group_members.setdefault(gid, []).append(t4)

    def track(self, t4: str) -> str:
        in_drug, in_nutr = t4 in self.drug_ids, t4 in self.nutr_ids
        return "both" if in_drug and in_nutr else "drug" if in_drug else "nutrient" if in_nutr else "none"

    def kind_from_flags(self, t4: str) -> str:
        row = self.by_t4.loc[t4]
        if row["is_supplement_nutrient"] == "True":
            return "nutrient"
        if row["is_approved_drug"] == "True":
            return "approved drug"
        if row["is_clinical_investigational"] == "True":
            return "investigational"
        return ""

    def kind_of_group(self, group_id: str) -> str:
        """The kind that all members of an equivalence group share, else empty."""
        kinds = {self.kind_from_flags(t4) for t4 in self.group_members.get(group_id, [])}
        return kinds.pop() if len(kinds) == 1 else ""


@dataclass
class Item:
    library_id: str = ""
    library_name: str = ""
    library_basis: str = ""
    equivalence_group: str = ""
    unmapped_id: str = ""
    item_key: str = ""


def map_item(name: str, v3_id: str, aliases: list[str], lib: Library) -> Item:
    """The version 4 identifier of an item: by the version 3 identifier when the source has one, else by exact name, else by an exact alias of the curated truth set; never fuzzy."""
    item = Item()
    t4, basis = "", ""
    if v3_id:
        t4, basis = lib.by_v3.get(v3_id, ""), "v3_id_link"
        if not t4:
            raise ValueError(f"version 3 identifier {v3_id} is not in the master library")
    else:
        for candidate, how in [(name, "exact_name")] + [(a, "exact_alias") for a in aliases]:
            hits = lib.by_name.get(norm_name(candidate), [])
            if len(hits) == 1:
                t4, basis = hits[0], how
                break
            if len(hits) > 1:
                basis = "ambiguous_name"
    if t4:
        item.library_id, item.library_name, item.library_basis = t4, re.sub(r"<[^>]+>", "", lib.by_t4.loc[t4, "name"]), basis
        item.equivalence_group = lib.group_of_t4.get(t4, "")
    else:
        item.library_basis = basis or "no_exact_name"
        item.equivalence_group = lib.group_by_name.get(norm_name(name), "")
        item.unmapped_id = f"name:{norm_name(name)}"
    item.item_key = item.equivalence_group or item.library_id or item.unmapped_id
    return item


def truth_aliases(truth: pd.DataFrame) -> dict[str, list[str]]:
    """Alias lists of the curated truth set, keyed by the exact intervention string of a truth row; they serve every source row that writes the same string."""
    out: dict[str, list[str]] = {}
    for name, aliases in zip(truth["intervention"], truth["aliases"]):
        for alias in (a.strip() for a in aliases.split(";") if a.strip()):
            if alias not in out.setdefault(norm_name(name), []):
                out[norm_name(name)].append(alias)
    return out


def load_checked() -> dict[tuple[str, str], str]:
    frame = read_table(CHECKED)
    return {(t, i): u for t, i, u in zip(frame["id_type"], frame["id"], frame["checked_utc"])}


def load_retired() -> tuple[str, ...]:
    """The retired identifiers of the version 4 rules file, read without importing it; they must be the five of the owner."""
    tree = ast.parse(RULES_V4.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "RETIRED_PMIDS" for t in node.targets):
            found = tuple(ast.literal_eval(node.value))
            if found != RETIRED_PMIDS:
                raise ValueError(f"the retired identifiers of {RULES_V4.name} are {found}, not the five that this step expects")
            return found
    raise ValueError("RETIRED_PMIDS not found in the version 4 rules file")


def load_grader_quotes(pairs: pd.DataFrame) -> dict[str, str]:
    """The verbatim quote of the grader whose level and justification are the final ones of the pairs file (24 pairs have two graders)."""
    frames = [read_table(p) for p in sorted(glob.glob(GRADES_GLOB))]
    grades = pd.concat(frames, ignore_index=True)
    quotes = {}
    for row in pairs.itertuples(index=False):
        rows = grades[(grades["pair_id"] == row.pair_id) & (grades["level"] == row.level) & (grades["justification"] == row.justification)]
        if len(rows):
            quote = rows.iloc[0]["quote"].replace(EM_DASH, " - ")
            if len(quote.split()) > 25:
                raise ValueError(f"quote of {row.pair_id} has more than 25 words")
            quotes[row.pair_id] = quote
    return quotes


def load_audit_notes() -> set[str]:
    return set(read_table(PAIR_NOTES, ("pair", "note"))["pair"])


# ---------------------------------------------------------------------------------------------
# identifiers
# ---------------------------------------------------------------------------------------------
def canonical_id(raw: str) -> str:
    """A record identifier as the source gives it, except that the `.0` that a spreadsheet export added to a number is removed."""
    raw = raw.strip()
    return raw[:-2] if re.fullmatch(r"\d+\.0", raw) else raw


def id_type(identifier: str) -> str:
    return "NCT" if NCT_ID.match(identifier) else "PMID" if identifier.isdigit() else "OTHER"


def split_ids(*cells: str) -> list[str]:
    out = []
    for cell in cells:
        for part in cell.split(";"):
            part = canonical_id(part)
            if part and part not in out:
                out.append(part)
    return out


def mark_records(ids: list[str], checked: dict[tuple[str, str], str], retired: tuple[str, ...]) -> str:
    """`id=checked` for an identifier of `checked_sources_v4.csv` and `id=retired_do_not_cite` for a retired PubMed identifier; retired wins."""
    marks = []
    for identifier in ids:
        if identifier in retired:
            marks.append(f"{identifier}=retired_do_not_cite")
        elif (id_type(identifier), identifier) in checked:
            marks.append(f"{identifier}=checked")
    return ";".join(marks)


def retired_in_cells(cells: list[str], retired: tuple[str, ...]) -> list[str]:
    return [r for r in retired if any(re.search(rf"(?<!\d){r}(?!\d)", cell) for cell in cells)]


# ---------------------------------------------------------------------------------------------
# one row
# ---------------------------------------------------------------------------------------------
class BasisError(ValueError):
    pass


def basis_entry(field: str, row_id: str, col: str, phrase: str) -> str:
    return f"{field}<-{row_id}.{col}: {phrase}"


def check_phrase(rows_by_id: dict[str, dict[str, str]], row_id: str, col: str, phrase: str) -> None:
    cell = rows_by_id.get(row_id, {}).get(col)
    if cell is None or phrase not in cell:
        raise BasisError(f"phrase {phrase!r} is not in column {col!r} of row {row_id}")


class Builder:
    def __init__(self) -> None:
        self.frames = load_sources()
        self.forms = load_forms()
        self.universe = load_universe()
        self.lib = Library()
        self.aliases = truth_aliases(self.frames["truth_set"])
        self.checked = load_checked()
        self.retired = load_retired()
        self.quotes = load_grader_quotes(self.frames["litcheck_v3_pairs"])
        self.audit = load_audit_notes()
        self.rows_by_id: dict[str, dict[str, str]] = {}
        for key, spec in SOURCES.items():
            for rec in self.frames[key].to_dict("records"):
                if rec[spec["id"]] in self.rows_by_id:
                    raise ValueError(f"row identifier {rec[spec['id']]} is used in two sources")
                self.rows_by_id[rec[spec["id"]]] = rec
        self.truth_parent = {(r["source_table_id"], r["gene"]) for r in self.frames["truth_set"].to_dict("records")}

    # -- the facts of a row ------------------------------------------------------------------
    def facts_of(self, row_id: str, gene: str) -> dict:
        facts = dict(ALL_FACTS.get(row_id, {}))
        facts.update(CANDIDATE_GENE_FACTS.get((row_id, gene), {}))
        return facts

    def use(self, facts: dict, key: str, row_id: str, field: str, basis: list[str]) -> str:
        """The value of a curated fact, after its phrase has been found in the cell that it names; its basis entry is added."""
        fact = facts.get(key)
        if fact is None:
            return ""
        linked = fact.row or row_id
        check_phrase(self.rows_by_id, linked, fact.col, fact.phrase)
        basis.append(basis_entry(field, linked, fact.col, fact.phrase))
        return fact.value

    def assign_form(self, gene: str, facts: dict, row_id: str, basis: list[str]) -> tuple[str, str, str, str]:
        if not gene:
            return "not_resolved", "", "", "no_single_gene"
        options = self.forms[gene]
        listed = ";".join(f"{label}:{cls}" for label, cls in options)
        named = facts.get("form")
        if named is not None:
            label = self.use(facts, "form", row_id, "form", basis)
            cls = dict(options).get(label)
            if cls is None:
                raise ValueError(f"{row_id}: form {label} is not a form of {gene} in the rescue map")
            return cls, label, listed, "named_in_source_row" if not named.row else "named_in_linked_source_row"
        if len(options) == 1:
            label, cls = options[0]
            return cls, label, listed, "only_form_in_rescue_map" if cls != "not_resolved" else "not_resolved_in_rescue_map"
        return "not_resolved", "", listed, "several_forms_none_named"

    def item_for(self, key: str, rec: dict, facts: dict, row_id: str, basis: list[str]) -> tuple[Item, str, str]:
        name = rec[SOURCES[key]["item"]]
        v3_id = rec.get("intervention_id", "")
        components = facts.get("components")
        if components:
            for comp in components:
                check_phrase(self.rows_by_id, row_id, SOURCES[key]["item"], comp)
                basis.append(basis_entry("combination_components", row_id, SOURCES[key]["item"], comp))
            keys = []
            for comp in components:
                part = map_item(comp, "", self.aliases.get(norm_name(comp), []), self.lib)
                keys.append(part.item_key)
            item = Item(library_basis="combination", unmapped_id=f"combo:{norm_name(name)}", item_key="combo:" + "+".join(sorted(keys)))
            return item, ";".join(keys), name
        aliases = self.aliases.get(norm_name(name), []) if key != "litcheck_v3_pairs" else []
        return map_item(name, v3_id, aliases, self.lib), "", name

    def kind_of(self, key: str, rec: dict, facts: dict, item: Item, row_id: str, basis: list[str]) -> str:
        if "kind" in facts:
            return self.use(facts, "kind", row_id, "kind", basis)
        if key == "truth_set":
            check_phrase(self.rows_by_id, row_id, "intervention_class", rec["intervention_class"])
            basis.append(basis_entry("kind", row_id, "intervention_class", rec["intervention_class"]))
            return TRUTH_CLASS_TO_KIND[rec["intervention_class"]]
        if key == "cdg_candidates_ranked":
            for lead, kind in STATUS_TO_KIND:
                if rec["status"].startswith(lead):
                    basis.append(basis_entry("kind", row_id, "status", lead))
                    return kind
        if item.library_id:
            return self.lib.kind_from_flags(item.library_id)
        return self.lib.kind_of_group(item.equivalence_group) if item.equivalence_group else ""

    # -- the rows ----------------------------------------------------------------------------
    def rows(self) -> list[dict]:
        out = []
        for key in SOURCE_ORDER:
            spec = SOURCES[key]
            for rec in self.frames[key].to_dict("records"):
                tokens = [t.strip() for t in rec[spec["gene"]].split(";") if t.strip()]
                for token in tokens:
                    out.append(self.one_row(key, rec, token if token in self.forms else ""))
        return out

    def one_row(self, key: str, rec: dict, gene: str) -> dict:
        spec = SOURCES[key]
        row_id = rec[spec["id"]]
        facts = self.facts_of(row_id, gene)
        basis: list[str] = []
        needs_curation = key in ("truth_set", "cdg_benchmarks", "cdg_candidates_ranked")
        row: dict[str, str] = {
            "consolidated_row_id": f"{key}:{row_id}:{gene or 'group'}",
            "source_file": relative(spec["path"]),
            "source_row_id": row_id,
            "source_subset": "",
            "from_curated_truth_set": str(key == "truth_set"),
            "gene": gene,
            "gene_as_written": rec[spec["gene"]],
        }
        row["cdg_status_of_gene"] = self.universe.loc[gene, "evidence_tier"] if gene else ""
        row["cdg_scope_of_gene"] = self.universe.loc[gene, "scope_boundary"] if gene else ""
        row["form"], row["form_label"], row["forms_of_gene"], row["form_basis"] = self.assign_form(gene, facts, row_id, basis)
        item, components, written = self.item_for(key, rec, facts, row_id, basis)
        row["intervention_as_written"] = written
        row.update(library_id=item.library_id, library_name=item.library_name, library_basis=item.library_basis, library_track=self.lib.track(item.library_id) if item.library_id else "",
                   equivalence_group=item.equivalence_group, combination_components=components, unmapped_id=item.unmapped_id, item_key=item.item_key)
        row["kind"] = self.kind_of(key, rec, facts, item, row_id, basis)

        # the source's own level and grade, where it has one
        level = rec.get("level", rec.get("evidence_level", ""))
        row["e_level_source"] = level
        if key == "litcheck_v3_pairs":
            row["contra_as_written"] = rec["contra"]
            row["source_subset"] = rec["kind"] if rec["kind"].startswith("calibration") else "pair"
        elif key == "shortlist":
            row["contra_as_written"] = next((grade for grade, rx in CONTRA_TEXT_RE if rx.search(rec["contra_evidence"])), "none")
        else:
            row["contra_as_written"] = ""

        # design, direction, outcome, scope, number treated, variants, negative evidence
        design, how = self.design_of(key, rec, facts, row_id, level, needs_curation, basis)
        row["design"], row["design_basis"] = design, how
        row["direction"] = self.direction_of(key, facts, row_id, level, design, basis)
        row["outcome_kind"] = self.outcome_of(key, facts, row_id, level, basis)
        row["scope"] = self.use(facts, "scope", row_id, "scope", basis)
        row["n_treated"] = self.use(facts, "n", row_id, "n_treated", basis)
        variants = self.use(facts, "variants", row_id, "variants_concerned", basis)
        if not variants:
            found = []
            for col, cell in rec.items():
                for m in HGVS_PROTEIN.finditer(cell):
                    if m.group(0) not in found:
                        found.append(m.group(0))
                        basis.append(basis_entry("variants_concerned", row_id, col, m.group(0)))
            variants = ";".join(found)
        row["variants_concerned"] = variants
        neg = self.use(facts, "neg", row_id, "negative_evidence_type", basis) or "none"
        row["negative_evidence_type"] = neg
        if key == "litcheck_v3_pairs" and "neg" not in facts:
            basis.append(basis_entry("negative_evidence_type", row_id, "contra", rec["contra"]))

        # records
        if key == "shortlist":
            ids = split_ids(rec["pmids"], rec["nct_ids"])
        elif key == "litcheck_v3_pairs":
            ids = split_ids(rec["best_pmid"], rec["best_nct"])
        else:
            ids = split_ids(self.use(facts, "record_ids", row_id, "record_ids", basis))
        row["record_ids"] = ";".join(ids)
        marks = mark_records(ids, self.checked, self.retired)
        extra = [r for r in retired_in_cells(list(rec.values()), self.retired) if r not in ids]
        if extra:
            marks = ";".join(filter(None, [marks] + [f"{r}=retired_do_not_cite" for r in extra]))
        row["record_marks"] = marks
        row["ledger_indices"] = rec.get("source_indices", rec.get("refs", "")) if key in ("cdg_benchmarks", "cdg_candidates_ranked") else ""
        row["quote"] = self.quotes.get(row_id, "") if key == "litcheck_v3_pairs" else ""

        row["e_level_derived"] = derive_e_level(design, row["direction"], row["outcome_kind"])
        row["mapping_basis"] = " || ".join(basis)
        return row

    def design_of(self, key: str, rec: dict, facts: dict, row_id: str, level: str, needs_curation: bool, basis: list[str]) -> tuple[str, str]:
        if "design" in facts:
            fact = facts["design"]
            if fact is None:
                return "", "not_stated"
            value = self.use(facts, "design", row_id, "design", basis)
            return value, fact.how or ("stated_in_linked_row" if fact.row else "stated_in_row")
        if needs_curation:
            raise ValueError(f"{row_id}: a row of this source needs a curated design (or an explicit None)")
        if level in LEVEL_TO_DESIGN:
            basis.append(basis_entry("design", row_id, "level" if key == "litcheck_v3_pairs" else "evidence_level", level))
            return LEVEL_TO_DESIGN[level], "source_level_map"
        raise ValueError(f"{row_id}: level {level} names several designs and the row has no curated fact")

    def direction_of(self, key: str, facts: dict, row_id: str, level: str, design: str, basis: list[str]) -> str:
        if "direction" in facts:
            return self.use(facts, "direction", row_id, "direction", basis)
        if key in ("truth_set", "cdg_benchmarks", "cdg_candidates_ranked"):
            raise ValueError(f"{row_id}: a row of this source needs a curated direction")
        # levels E0 to E2 test nothing in the disorder, so no direction is stated; E3 and above are curated rows
        if level in ("E0", "E1", "E2"):
            basis.append(basis_entry("direction", row_id, "level" if key == "litcheck_v3_pairs" else "evidence_level", level))
            return "not stated"
        raise ValueError(f"{row_id}: level {level} needs a curated direction")

    def outcome_of(self, key: str, facts: dict, row_id: str, level: str, basis: list[str]) -> str:
        if "outcome" in facts:
            return self.use(facts, "outcome", row_id, "outcome_kind", basis)
        if level == "E0" or level == "E1":
            basis.append(basis_entry("outcome_kind", row_id, "level" if key == "litcheck_v3_pairs" else "evidence_level", level))
            return "none"
        return ""


# ---------------------------------------------------------------------------------------------
# flags that need the whole table
# ---------------------------------------------------------------------------------------------
def e_number(level: str) -> int | None:
    return int(level[1]) if level else None


def add_curated_flag(frame: pd.DataFrame, truth_pairs: set[tuple[str, str]]) -> pd.DataFrame:
    """`matches_curated_truth_pair`: the row is a curated row, the parent row of one (the `source_table_id` of a truth row, for that gene), or describes the same gene and item as one."""
    truth_rows = frame[frame["from_curated_truth_set"] == "True"]
    truth_keys = set(zip(truth_rows["gene"], truth_rows["item_key"]))
    for gene, components in zip(truth_rows["gene"], truth_rows["combination_components"]):
        truth_keys |= {(gene, part) for part in components.split(";") if part}
    flags = []
    for r in frame.itertuples(index=False):
        flags.append(str(r.from_curated_truth_set == "True" or (r.source_row_id, r.gene) in truth_pairs or (bool(r.gene) and (r.gene, r.item_key) in truth_keys)))
    frame.insert(frame.columns.get_loc("from_curated_truth_set") + 1, "matches_curated_truth_pair", flags)
    return frame


def add_regrade(frame: pd.DataFrame, audit_rows: set[str]) -> pd.DataFrame:
    """`needs_regrade` and its reasons: a conflict between two sources of the same gene, form and item, a retired record, no design, a source level far from the derived one, an audit note."""
    reasons = [[] for _ in range(len(frame))]
    partners = [[] for _ in range(len(frame))]
    index = {}
    for i, r in enumerate(frame.itertuples(index=False)):
        if r.gene:
            index.setdefault((r.gene, r.item_key), []).append(i)
    for members in index.values():
        for a_pos, a in enumerate(members):
            for b in members[a_pos + 1:]:
                ra, rb = frame.iloc[a], frame.iloc[b]
                if ra["source_file"] == rb["source_file"]:
                    continue
                if ra["form_label"] and rb["form_label"] and ra["form_label"] != rb["form_label"]:
                    continue
                direction_conflict = "not stated" not in (ra["direction"], rb["direction"]) and ra["direction"] != rb["direction"]
                ea, eb = e_number(ra["e_level_derived"]), e_number(rb["e_level_derived"])
                level_conflict = ea is not None and eb is not None and abs(ea - eb) >= 2
                if direction_conflict or level_conflict:
                    for x, y in ((a, b), (b, a)):
                        partners[x].append(frame.iloc[y]["consolidated_row_id"])
                        for flag, reason in ((direction_conflict, "direction_conflict"), (level_conflict, "e_level_conflict")):
                            if flag and reason not in reasons[x]:
                                reasons[x].append(reason)
    for i, r in enumerate(frame.itertuples(index=False)):
        if "retired_do_not_cite" in r.record_marks:
            reasons[i].append("retired_record")
        if not r.design:
            reasons[i].append("no_design")
        es, ed = e_number(r.e_level_source), e_number(r.e_level_derived)
        if es is not None and ed is not None and abs(es - ed) >= 2:
            reasons[i].append("source_level_mismatch")
        if r.source_file.endswith("shortlist.csv") and r.source_row_id in audit_rows:
            reasons[i].append("v3_audit_note")
    order = {name: n for n, name in enumerate(REGRADE_REASONS)}
    frame["needs_regrade"] = [str(bool(x)) for x in reasons]
    frame["regrade_reasons"] = [";".join(sorted(set(x), key=order.get)) for x in reasons]
    frame["conflict_partners"] = [";".join(sorted(set(p))) for p in partners]
    return frame


COLUMNS = (
    "consolidated_row_id", "source_file", "source_row_id", "source_subset", "from_curated_truth_set", "matches_curated_truth_pair",
    "gene", "gene_as_written", "cdg_status_of_gene", "cdg_scope_of_gene", "form", "form_label", "forms_of_gene", "form_basis",
    "intervention_as_written", "library_id", "library_name", "library_basis", "library_track", "equivalence_group", "combination_components", "unmapped_id", "item_key",
    "kind", "scope", "design", "design_basis", "direction", "outcome_kind", "n_treated", "variants_concerned", "negative_evidence_type", "contra_as_written",
    "record_ids", "record_marks", "ledger_indices", "quote", "e_level_source", "e_level_derived", "needs_regrade", "regrade_reasons", "conflict_partners", "mapping_basis",
)


def build_table() -> pd.DataFrame:
    """The whole table, in the order of the sources and of their rows; the same inputs give the same table."""
    builder = Builder()
    frame = pd.DataFrame(builder.rows())
    frame = add_curated_flag(frame, builder.truth_parent)
    frame = add_regrade(frame, builder.audit)
    return frame[list(COLUMNS)].reset_index(drop=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=str(OUT), help="the table to write (default: evidence_v3_consolidated_v5.csv.gz next to this script)")
    args = parser.parse_args(argv)
    out = paths_v5.check_writable(args.out)
    frame = build_table()
    io_v5.write_csv(out, frame)
    print(f"{len(frame)} rows written to {out.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
