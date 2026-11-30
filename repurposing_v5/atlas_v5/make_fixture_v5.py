#!/usr/bin/env python3
"""Write a synthetic dataset in the exact schemas of `TABLES_SPEC_V5.md` into `fixtures/`, so that the explorer page is built and tested before the real tables exist.

What is real and what is made up:
- Real: the 198 gene symbols (`repurposing_v3/shared/cdg_gene_universe_v2.csv`), the 209 form names (`repurposing_v3/shared/cdg_gene_rescue_map.csv`) and whether the
  catalog rates a gene as established or as a candidate. They only give the page a realistic shape.
- Made up, and obviously so: every treatment ("Fixture item 17"), every record identifier (the reserved fake pattern `FX000017`, which the renderer links in fixture mode
  only and to a host that cannot resolve), every quote, title, note, number, score and result. The numbers of the scorecard and of the rule records are patterns
  such as 11 of 111. Nothing here is a claim about a real gene and a real treatment.
- Chosen so that every state of the page occurs: the four groups, an empty group, forms with no lead and forms with no row at all, avoid rows of every reason type,
  the grades S1 to S4 (S4 rows leave the main list), an untested rule, donor loading, conflicting evidence, a rule that the page has no words for, sources whose
  automatic check was not clean, very long names and quotes, and a scorecard in which block D passed, failed, is inconclusive for power, could not be built or is not scored.
- One form is set to `somatic` (the catalog text does not give it) so that every word of the spec for the inheritance appears.
- A registered trial with no reported results (`trial without results`, evidence level E4, direction not stated, no outcome) is a row of the symptom block, because a row of group 1
  must report benefit; the spec does not say in which group such a row belongs, and the generator only shows that the page and the order of a group handle it.
- Words that no group of the protocol takes in are not in the fixture (evidence levels E0 to E2, a direction of harm, the designs `mechanism only` and `review or hypothesis`, the scope
  `general care`); the page has words for them all, and a test names this list.

The output is deterministic: every choice comes from a SHA-256 of fixed strings and never from the hash seed or the clock.
usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/atlas_v5/make_fixture_v5.py [--out DIR]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import ordering_v5 as ordering  # noqa: E402
import render_explorer_v5 as R  # noqa: E402

UNIVERSE = REPO / "repurposing_v3" / "shared" / "cdg_gene_universe_v2.csv"
RESCUE_MAP = REPO / "repurposing_v3" / "shared" / "cdg_gene_rescue_map.csv"
SEED = 20261130
MAX_BYTES = 4_800_000

# ------------------------------------------------------------------------------------------------------------------------------------------------ choices from a hash

def u(*parts) -> float:
    """A number in [0, 1) that depends only on the parts."""
    digest = hashlib.sha256("|".join(str(p) for p in (SEED, *parts)).encode("utf-8")).digest()
    return int.from_bytes(digest[:8], "big") / 2**64


def pick(options, *parts):
    return options[int(u(*parts) * len(options)) % len(options)]


def between(low: int, high: int, *parts) -> int:
    return low + int(u(*parts) * (high - low + 1))


# ------------------------------------------------------------------------------------------------------------------------------------------------ the unit table

def inheritance_word(text: str) -> str:
    low = text.strip().lower()
    if low == "ar" or low.startswith("biallelic") and "x-linked" not in low and "unknown" not in low:
        return "recessive"
    if low == "ad" or low.startswith("monoallelic"):
        return "dominant"
    if low.startswith("x-linked"):
        return "X-linked"
    return "not resolved"


def unit_table() -> list[dict]:
    """One dict per gene and disease form (209), sorted; the status of the gene is the panel tier of the catalog turned into one of two words."""
    with open(UNIVERSE, encoding="utf-8", newline="") as handle:
        tier = {r["gene"]: r["panel_evidence_tier"] for r in csv.DictReader(handle)}
    with open(RESCUE_MAP, encoding="utf-8", newline="") as handle:
        rows = [(r["gene"], r["mechanism_label"], inheritance_word(r["inheritance"])) for r in csv.DictReader(handle)]
    units = [{"gene": g, "form": f, "inheritance": i, "status": "established" if tier[g] == "panel-high-evidence" else "candidate"} for g, f, i in sorted(rows)]
    assert len(units) == 209 and len({u_["gene"] for u_ in units}) == 198
    units[100]["inheritance"] = "somatic"
    return units


# ------------------------------------------------------------------------------------------------------------------------------------------------ made-up items and records

ITEM_KINDS = ("approved drug", "nutrient", "approved drug", "investigational", "nutrient", "diet", "biologic", "gene or cell therapy", "combination", "approved drug")
APPROVAL_BY_KIND = {
    "approved drug": ("approved for humans (ChEMBL phase 4)", "approved somewhere, not confirmed"), "investigational": ("investigational",), "nutrient": ("dietary supplement",),
    "diet": ("not a medicine",), "biologic": ("investigational", "approved for humans (ChEMBL phase 4)"), "gene or cell therapy": ("investigational",),
    "combination": ("approved somewhere, not confirmed", "investigational"),
}
LONG_NAMES = {
    7: "Fixture item 07 (a deliberately long name with several words, a salt form and a route, to test how a narrow card wraps it)",
    19: "Fixture item 19 combined with fixture item 20 and fixture item 21 in a deliberately long compound name for layout tests",
    33: "Fixture-item-33-has-one-very-long-unbroken-token-to-test-that-nothing-overflows-its-card-on-a-phone",
}
N_ITEMS = 120


def item(k: int) -> dict:
    kind = ITEM_KINDS[k % len(ITEM_KINDS)]
    approval = APPROVAL_BY_KIND[kind][k % len(APPROVAL_BY_KIND[kind])]
    return {"name": LONG_NAMES.get(k, f"Fixture item {k:02d}"), "kind": kind, "approval": approval, "library_id": f"FX:{k:04d}", "k": k}


def fake_pmid(n: int) -> str:
    return f"PMID:FX{n:06d}"


def fake_nct(n: int) -> str:
    return f"NCT:FX{n:06d}"


def records_for(*parts, count: int) -> str:
    tokens = []
    for j in range(count):
        n = between(1, 150, *parts, "rec", j)
        tokens.append(fake_nct(n) if u(*parts, "kind", j) < 0.25 else fake_pmid(n))
    return ";".join(dict.fromkeys(tokens))


QUOTES = (
    "Fixture quote {n}: an invented sentence for layout tests.",
    "Fixture quote {n}: this sentence is invented for page layout tests and is not taken from any record.",
    "Fixture quote {n}: this sentence is invented for page layout tests, is not taken from any record or any person, and ends here.",
)


def fake_quote(*parts) -> str:
    return pick(QUOTES, *parts, "quote-shape").format(n=between(1, 999, *parts, "quote"))


LONG_QUOTE = "Fixture quote 25: this invented sentence has exactly twenty five words so the longest allowed quote can be checked on a very narrow phone screen"


# ------------------------------------------------------------------------------------------------------------------------------------------------ safety words (invented, generic)

SAFETY_SENTENCES = {
    "S1": "At dietary intake, no hazard was found in the sources that were read.",
    "S2": "A single-substance US label exists and no caution was found in the sources that were read.",
    "BOXED_WARNING_LABEL": "The chosen single-substance US label has a boxed warning.",
    "NARROW_MARGIN_LABEL": "The label states a narrow margin between a useful and a harmful amount.",
    "LABEL_ORGAN_LIVER": "The label warns about the liver and this condition involves the liver.",
    "LABEL_ORGAN_KIDNEY": "The label warns about the kidney and this condition involves the kidney.",
    "DILI_LIVER": "A public ranking of liver injury by medicines lists a concern and this condition involves the liver.",
    "NO_US_LABEL": "No single-substance US label was found for this item.",
    "NO_ORGAN_ANNOTATION": "No organ annotation was found for this gene, so every organ warning is read as matching.",
    "NUTRIENT_INTAKE_LIMIT": "A European intake table gives an upper intake level for this item, lower for children than for adults.",
    "METAL_NO_NOTE": "This item is a metal and no curated hazard note exists.",
    "NO_INTAKE_REFERENCE": "No intake reference was found for this item.",
    "EXCLUDED_CLASS": "The item belongs to a class that is never offered as a predicted lead.",
    "EXCLUDED_CLASS_EVIDENCE": "The item belongs to a class that is never offered as a predicted lead, and this evidence row is kept.",
}
ORGAN_REASONS = {"LABEL_ORGAN_LIVER": "liver", "LABEL_ORGAN_KIDNEY": "kidney", "DILI_LIVER": "liver"}


def safety(it: dict, group: int, key: tuple, force: str | None = None) -> dict:
    """An invented grade, its reasons, their fixed sentences, the organ flags and the label identifiers."""
    nutrient = it["kind"] in ("nutrient", "diet")
    roll = u(*key, "safety")
    if force == "S4":
        reasons, grade = ["EXCLUDED_CLASS"], "S4"
    elif force == "S3_EXCLUDED_EVIDENCE":
        reasons, grade = ["EXCLUDED_CLASS_EVIDENCE"], "S3"
    elif force in ("S1", "S2"):
        reasons, grade = [], force
    elif force == "S3":
        reasons, grade = (["NUTRIENT_INTAKE_LIMIT"] if nutrient else ["NARROW_MARGIN_LABEL", "LABEL_ORGAN_KIDNEY"]), "S3"
    elif nutrient:
        if roll < 0.55:
            reasons, grade = [], "S1"
        elif roll < 0.8:
            reasons, grade = ["NUTRIENT_INTAKE_LIMIT"], "S3"
        elif roll < 0.9:
            reasons, grade = ["METAL_NO_NOTE", "NUTRIENT_INTAKE_LIMIT"], "S3"
        else:
            reasons, grade = ["NO_INTAKE_REFERENCE"], "S3"
    else:
        if roll < 0.4:
            reasons, grade = [], "S2"
        elif roll < 0.55:
            reasons, grade = ["BOXED_WARNING_LABEL", "LABEL_ORGAN_LIVER"], "S3"
        elif roll < 0.7:
            reasons, grade = ["NARROW_MARGIN_LABEL"], "S3"
        elif roll < 0.82:
            reasons, grade = ["NO_US_LABEL", "NO_ORGAN_ANNOTATION"], "S3"
        elif roll < 0.92:
            reasons, grade = ["DILI_LIVER"], "S3"
        else:
            reasons, grade = ["LABEL_ORGAN_KIDNEY", "NARROW_MARGIN_LABEL"], "S3"
    sentences = [SAFETY_SENTENCES[grade]] if grade in ("S1", "S2") else []
    sentences += [SAFETY_SENTENCES[r] for r in reasons]
    organs = sorted({ORGAN_REASONS[r] for r in reasons if r in ORGAN_REASONS})
    label = "no US label found" if (nutrient or "NO_US_LABEL" in reasons) else f"FIXTURE-SET-{it['k']:04d}"
    return {"safety_grade": grade, "safety_reasons": ";".join(reasons), "safety_sentences": " ".join(sentences), "organ_flags": ";".join(organs), "label_ids": label}


# ------------------------------------------------------------------------------------------------------------------------------------------------ rules of group 3

# (rule, family, tested, track): real rule ids so that the page shows its plain words; the record numbers are patterns
RULES = [
    ("M3_approved", "supply", "tested", "drug"), ("M3_reactome", "supply", "tested", "drug"), ("M1_humangem", "reduce", "tested", "drug"),
    ("M1_reactome", "reduce", "tested", "drug"), ("T1a", "direct", "tested", "drug"), ("T2", "indirect", "tested", "drug"), ("S1", "indirect", "tested", "drug"),
    ("FB_full", "supply", "tested", "nutrient"), ("CFK_cofactor_comment_organic", "supply", "tested", "nutrient"), ("CFC_pathway_metal", "indirect", "tested", "nutrient"),
    ("T1_unresolved", "direct", "untested", "drug"), ("FIXTURE_RULE_WITHOUT_WORDS", "indirect", "tested", "drug"),
]
RECORDS = {0: (11, 111), 1: (22, 333), 2: (33, 444), 3: (44, 777), 4: (55, 888), 5: (66, 999), 6: (7, 777), 7: (88, 999), 8: (5, 555), 9: (9, 999), 10: (3, 333), 11: (4, 444)}
DONOR = ("donor loading of a transporter", "donor loading", "untested", "nutrient")
DONOR_NOTE = "Needs some working protein, and no test on other diseases supports it."


def wilson(n: int, total: int) -> tuple[float, float]:
    z, p = 1.96, n / total
    centre = (p + z * z / (2 * total)) / (1 + z * z / total)
    half = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total)) / (1 + z * z / total)
    return 100 * (centre - half), 100 * (centre + half)


def track_record(index: int) -> str:
    n, total = RECORDS[index]
    low, high = wilson(n, total)
    return (f"For other genetic diseases with a known treatment, {n} of {total} leads found by this rule were a known treatment ({100 * n / total:.1f} percent, "
            f"95 percent interval {low:.1f} to {high:.1f}); this is the rule's past record, not the chance that this lead works in CDG.")


# ------------------------------------------------------------------------------------------------------------------------------------------------ plan of a form

def plan_for(index: int, gene: str, form: str) -> dict:
    """How many rows of each kind a form gets: a random plan, and a named plan for the forms that carry a state of the page."""
    key = (gene, form)
    plan = {"g1": 0, "g2": 0, "g3": 0, "g4": 0, "avoid": 0, "special": ""}
    if u(*key, "g1") < 0.10:
        plan["g1"] = between(1, 2, *key, "n1")
    if u(*key, "g2") < 0.22:
        plan["g2"] = between(1, 3, *key, "n2")
    if u(*key, "g3") < 0.50:
        plan["g3"] = between(1, 5, *key, "n3")
    if u(*key, "g4") < 0.08:
        plan["g4"] = between(1, 2, *key, "n4")
    if u(*key, "av") < 0.16:
        plan["avoid"] = between(1, 2, *key, "navoid")
    named = {
        5: {"g1": 3, "g2": 3, "g3": 7, "g4": 2, "avoid": 5, "special": "all"},          # every group, every grade, donor loading, untested, conflicting, every reason type
        12: {"g1": 0, "g2": 0, "g3": 0, "g4": 0, "avoid": 0, "special": ""},            # no row at all
        24: {"g1": 1, "g2": 2, "g3": 0, "g4": 0, "avoid": 1, "special": ""},            # evidence but no lead that meets the bar
        31: {"g1": 0, "g2": 1, "g3": 14, "g4": 0, "avoid": 0, "special": "many"},       # a long group 3
        45: {"g1": 2, "g2": 2, "g3": 3, "g4": 1, "avoid": 2, "special": "long"},        # very long names, quotes and caveats
        60: {"g1": 0, "g2": 0, "g3": 0, "g4": 0, "avoid": 2, "special": ""},            # only avoid rows
        77: {"g1": 0, "g2": 0, "g3": 0, "g4": 2, "avoid": 0, "special": ""},            # only the symptom block
        90: {"g1": 0, "g2": 0, "g3": 3, "g4": 0, "avoid": 0, "special": "donor"},       # donor loading only
        110: {"g1": 1, "g2": 1, "g3": 2, "g4": 0, "avoid": 1, "special": "left_out"},   # a predicted row that left the main list
    }
    plan.update(named.get(index, {}))
    return plan


# ------------------------------------------------------------------------------------------------------------------------------------------------ rows

LISTS_COLUMNS = R.COLUMNS["lists"]


def blank_row(unit: dict) -> dict:
    row = {c: "" for c in LISTS_COLUMNS}
    row.update(gene=unit["gene"], disease_form=unit["form"], inheritance=unit["inheritance"], cdg_status_of_gene=unit["status"], conflicting_evidence="False",
              hypothesis_statement=R.HYPOTHESIS)
    return row


TRIAL_NO_RESULTS = "trial without results"      # a registered interventional trial with no reported results: evidence level E4, no direction and no outcome yet


def evidence_row(unit: dict, group: int, j: int, special: str, force_design: str | None = None) -> dict:
    key = (unit["gene"], unit["form"], group, j)
    it = item(between(1, N_ITEMS, *key, "item"))
    row = blank_row(unit)
    if group == 4:
        strong = u(*key, "strong") < 0.5
    elif group == 1:
        strong = u(*key, "strong") < 0.45
    else:
        strong = False
    registered = force_design == TRIAL_NO_RESULTS or (group == 4 and u(*key, "trial") < 0.2)
    if registered:
        level, design, direction, outcome, treated = "E4", TRIAL_NO_RESULTS, "not stated", "none", ""
    elif force_design == "guideline or consensus":
        level, design, direction, outcome, treated = "E5", force_design, "benefit", "clinical", str(between(5, 120, *key, "n"))
    elif group == 2:
        level, design, direction, outcome, treated = "E3", "patient cells or disease model", pick(("benefit", "benefit", "mixed"), *key, "dir"), pick(("cellular", "biochemical"), *key, "out"), ""
    elif strong:
        level, design = "E5", pick(("guideline or consensus", "trial with results", "cohort of 5 or more", "cohort of 5 or more"), *key, "design")
        direction, outcome, treated = "benefit", pick(("clinical", "biochemical", "clinical"), *key, "out"), str(between(5, 120, *key, "n"))
    else:
        level, design, direction, outcome, treated = "E4", "case report or small series", "benefit", pick(("clinical", "biochemical"), *key, "out"), str(between(1, 4, *key, "n"))
    if group == 4 and not registered:
        direction = pick(("benefit", "benefit", "mixed", "no benefit"), *key, "dir4")
        outcome = "clinical"
    row.update(
        group=str(group), group_label=R.DEFAULT_GROUP_LABELS[group], intervention=it["name"], intervention_kind=it["kind"], library_id=it["library_id"], approval_status=it["approval"],
        evidence_level=level, study_design=design, direction=direction, outcome_kind=outcome, number_treated=treated,
        variants_concerned=pick(("", "c.100A>G", "c.200_201del; c.305C>T", "fixture variant set A", "c.1234_1240delinsACGTACGTACGTACGTACGTACGTACGTACGTACGT"), *key, "var"),
        scope=R.SYMPTOM_SCOPE if group == 4 else "aimed at the cause", evidence_records=records_for(*key, count=between(1, 3, *key, "nrec")), evidence_quote=fake_quote(*key),
        evidence_basis=pick(("graded literature", "graded literature", "curated record of version 3", "both", "curated record of version 3, records not confirmed"), *key, "basis"),
        k1_score=pick(("", "0.0213", "0.0087", "0.1042"), *key, "k1"),
        caveats=pick(("Fixture caveat: an invented limit of this row.", "Fixture caveat: one invented limit; a second invented limit, for layout tests.", ""), *key, "cav"),
    )
    row.update(safety(it, group, key))
    if u(*key, "conflict") < 0.10:
        row["conflicting_evidence"] = "True"
        row["caveats"] = (row["caveats"] + " Fixture caveat: invented sources disagree about this row.").strip()
    if u(*key, "neg") < 0.12:
        row["negative_note"] = "Fixture note: an invented non-response in some patients, which does not move the pair to the avoid table."
    if special == "long":
        row["intervention"] = LONG_NAMES[(7, 19, 33)[j % 3]]
        row["evidence_quote"] = LONG_QUOTE
        row["variants_concerned"] = "c.1234_1240delinsACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT; fixture-variant-with-one-very-long-unbroken-token-ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789"
        row["caveats"] = ("Fixture caveat: " + " ".join(f"an invented and deliberately long limit number {n} that goes on and on" for n in range(1, 6)) + ".")
        row["evidence_records"] = ";".join(fake_pmid(n) for n in range(40, 47))
    return row


def predicted_row(unit: dict, j: int, special: str, force_grade: str | None = None, force_rule: int | str | None = None, force_item: int | None = None) -> dict:
    key = (unit["gene"], unit["form"], 3, j)
    k = force_item or between(1, N_ITEMS, *key, "item")
    it = item(k)
    nutrient = it["kind"] in ("nutrient", "diet")
    track = "nutrient" if nutrient else "drug"
    if force_rule == "donor":
        index, (rule, family, tested, _) = None, DONOR
    elif force_rule is not None:
        index = force_rule
        rule, family, tested, _ = RULES[index]
    else:
        options = [(i, r) for i, r in enumerate(RULES) if r[3] == track and i < 10]
        index, (rule, family, tested, _) = pick(options, *key, "rule")
        if track == "drug" and u(*key, "odd") < 0.04:
            index = 10 + int(u(*key, "odd2") * 2)                       # now and then an untested rule, or a rule that the page has no words for
            rule, family, tested, _ = RULES[index]
    row = blank_row(unit)
    row.update(
        group="3", group_label=R.DEFAULT_GROUP_LABELS[3], intervention=it["name"], intervention_kind=it["kind"], library_id=it["library_id"], approval_status=it["approval"],
        study_design="none", direction="not stated", outcome_kind="none", scope="aimed at the cause", rule=rule, rule_family=family, rule_tested=tested,
        k1_score=f"{0.001 + 0.4 * u(*key, 'k1'):.6f}",
        caveats=pick(("Fixture caveat: an invented limit of this predicted lead.", "Fixture caveat: no study in patients or in a model of this condition was found for this item.", ""), *key, "cav"),
    )
    if family == "donor loading":
        row.update(donor_loading_note=DONOR_NOTE, rule_track_record="")
    else:
        row["rule_track_record"] = track_record(index)
    row.update(safety(it, 3, key, force=force_grade))
    if u(*key, "conflict") < 0.06:
        row["conflicting_evidence"] = "True"
    if special == "long" and j == 0:
        row["intervention"] = LONG_NAMES[7]
    return row


def avoid_row(unit: dict, reason: str, j: int, shared_item: int | None = None) -> dict:
    key = (unit["gene"], unit["form"], "avoid", j)
    it = item(shared_item or between(1, N_ITEMS, *key, "item"))
    notes = {
        "harm": "Fixture note: an invented record reports harm in patients with this condition.",
        "futility in a controlled trial": "Fixture note: an invented controlled trial found no benefit.",
        "documented mechanistic reason": "Fixture note: an invented record documents why this item cannot work in this condition.",
        "does not transfer between forms": "Fixture note: the invented evidence for another form of this gene does not transfer to this form.",
        "conflicting evidence": "Fixture note: invented sources disagree, so the pair is kept here and not in the lists.",
    }
    return {"gene": unit["gene"], "disease_form": unit["form"], "intervention": it["name"], "library_id": it["library_id"], "reason_type": reason,
            "evidence_records": records_for(*key, count=between(1, 2, *key, "nrec")), "evidence_quote": fake_quote(*key), "note": notes[reason]}


def rows_for_form(unit: dict, index: int) -> tuple[list[dict], list[dict]]:
    plan = plan_for(index, unit["gene"], unit["form"])
    special = plan["special"]
    lists: list[dict] = []
    for group, count in ((1, plan["g1"]), (2, plan["g2"]), (4, plan["g4"])):
        for j in range(count):
            forced = TRIAL_NO_RESULTS if special == "all" and group == 4 and j == 1 else ("guideline or consensus" if special == "all" and group == 1 and j == 2 else None)
            lists.append(evidence_row(unit, group, j, special, forced))
    predicted = [predicted_row(unit, j, special) for j in range(plan["g3"])]
    if special == "all":
        predicted[0] = predicted_row(unit, 0, special, force_rule="donor", force_item=11)                      # donor loading of a nutrient
        predicted[1] = predicted_row(unit, 1, special, force_rule=10, force_item=3)                            # an untested rule
        predicted[2] = predicted_row(unit, 2, special, force_rule=11, force_item=6)                            # a rule that the page has no words for
        predicted[3] = predicted_row(unit, 3, special, force_grade="S4", force_item=9)                         # an excluded class: leaves the main list
        predicted[4] = predicted_row(unit, 4, special, force_grade="S1", force_item=4)                         # a nutrient with no hazard
        predicted[5] = predicted_row(unit, 5, special, force_grade="S2", force_item=10)                        # a medicine with no trigger
        predicted[6] = predicted_row(unit, 6, special, force_grade="S3", force_item=2)                         # a caution
    if special == "donor":
        predicted = [predicted_row(unit, j, special, force_rule="donor", force_item=(1, 11, 21)[j]) for j in range(3)]
    if special == "left_out":
        predicted[1] = predicted_row(unit, 1, special, force_grade="S4", force_item=14)
    lists += predicted
    if special == "all":
        # an evidence row of an excluded class is kept, with grade S3 and its own reason; one evidence row has conflicting sources
        evidence = [r for r in lists if r["group"] == "1"]
        evidence[0].update(safety(item(int(evidence[0]["library_id"].split(":")[1])), 1, (unit["gene"], "x"), force="S3_EXCLUDED_EVIDENCE"))
        evidence[1]["conflicting_evidence"] = "True"
    # the order inside each group is the order of `ordering_v5`; a row that leaves the main list is last (S4 sorts after S3)
    ranked: list[dict] = []
    for group in (1, 2, 3, 4):
        part = [r for r in lists if r["group"] == str(group)]
        keyed = [(ordering.sort_key({"group": group, "evidence_level": (r["evidence_level"] or "E0")[1:], "design": r["study_design"], "k1_score": r["k1_score"] or 0,
                                     "name": r["intervention"], "safety_grade": r["safety_grade"]}), r) for r in part]
        for rank, (_, r) in enumerate(sorted(keyed, key=lambda kr: kr[0]), start=1):
            r["rank_in_group"] = str(rank)
            ranked.append(r)
    reasons = list(R.ENUMS["avoid"]["reason_type"])
    if special == "all":
        avoids = [avoid_row(unit, reason, j) for j, reason in enumerate(reasons)]
    else:
        random_reasons = [r for r in reasons if r != "does not transfer between forms"]       # that reason is made for the genes with two forms, below
        avoids = [avoid_row(unit, pick(random_reasons, unit["gene"], unit["form"], "reason", j), j) for j in range(plan["avoid"])]
    in_lists = {r["intervention"] for r in ranked}
    seen: set[str] = set()
    kept = []
    for a in avoids:
        if a["intervention"] not in in_lists and a["intervention"] not in seen:
            seen.add(a["intervention"])
            kept.append(a)
    return ranked, kept


def dedupe(rows: list[dict]) -> list[dict]:
    """One row per gene, form and intervention: a later duplicate of the random choice is dropped and the ranks are made again."""
    seen, kept = set(), []
    for r in rows:
        key = (r["gene"], r["disease_form"], r["intervention"])
        if key not in seen:
            seen.add(key)
            kept.append(r)
    return kept


def renumber(rows: list[dict]) -> list[dict]:
    by: dict[tuple, list[dict]] = {}
    for r in rows:
        by.setdefault((r["gene"], r["disease_form"], r["group"]), []).append(r)
    for part in by.values():
        part.sort(key=lambda r: int(r["rank_in_group"]))
        for rank, r in enumerate(part, start=1):
            r["rank_in_group"] = str(rank)
    return rows


def build_lists_and_avoid() -> tuple[list[dict], list[dict]]:
    units = unit_table()
    lists: list[dict] = []
    avoids: list[dict] = []
    for index, unit in enumerate(units):
        rows, avoid = rows_for_form(unit, index)
        lists += renumber(dedupe(rows))
        avoids += avoid
    # a pair that does not transfer between forms: the item is a lead for one form of a gene and an avoid row for the other form
    by_gene: dict[str, list[dict]] = {}
    for unit in units:
        by_gene.setdefault(unit["gene"], []).append(unit)
    for gene, forms in sorted(by_gene.items()):
        if len(forms) == 2:
            first = [r for r in lists if r["gene"] == gene and r["disease_form"] == forms[0]["form"] and r["group"] in ("1", "2")]
            if first:
                other = forms[1]
                it = item(int(first[0]["library_id"].split(":")[1]))
                taken = {(a["gene"], a["disease_form"], a["intervention"]) for a in avoids} | {(r["gene"], r["disease_form"], r["intervention"]) for r in lists}
                if (gene, other["form"], it["name"]) not in taken:
                    avoids.append(avoid_row(other, "does not transfer between forms", 9, shared_item=it["k"]))
                break
    return lists, avoids


# ------------------------------------------------------------------------------------------------------------------------------------------------ the other tables

def summary_rows(units: list[dict], lists: list[dict], avoids: list[dict]) -> list[dict]:
    out = []
    forms: dict[str, list[str]] = {}
    for unit in units:
        forms.setdefault(unit["gene"], []).append(unit["form"])
    status = {u_["gene"]: u_["status"] for u_ in units}
    for gene in sorted(forms):
        mine = [r for r in lists if r["gene"] == gene]
        counts = {g: sum(1 for r in mine if r["group"] == g) for g in "1234"}
        first = {}
        for g in "123":
            sub = sorted((r for r in mine if r["group"] == g), key=lambda r: (forms[gene].index(r["disease_form"]), int(r["rank_in_group"])))
            first[g] = sub[0]["intervention"] if sub else ""
        main3 = sum(1 for r in mine if r["group"] == "3" and not R.leaves_main_list(r))
        if counts["1"]:
            statement = "a treatment used in patients is on record"
        elif counts["2"]:
            statement = "laboratory rescue only"
        elif main3:
            statement = "predicted leads only"
        elif counts["4"]:
            statement = "symptom treatments only"
        else:
            statement = "no lead meets the bar yet"
        out.append({"gene": gene, "disease_forms": ";".join(forms[gene]), "cdg_status_of_gene": status[gene], "n_group1": counts["1"], "n_group2": counts["2"], "n_group3": counts["3"],
                    "n_symptom": counts["4"], "n_avoid": sum(1 for a in avoids if a["gene"] == gene), "first_group1": first["1"], "first_group2": first["2"], "first_group3": first["3"],
                    "status_statement": statement})
    return out


def sources_rows(lists: list[dict], avoids: list[dict]) -> list[dict]:
    cited: dict[str, int] = {}
    for rows in (lists, avoids):
        for r in rows:
            for token in {t for t in r["evidence_records"].split(";") if t}:
                cited[token] = cited.get(token, 0) + 1
    out = []
    for token in sorted(cited):
        kind, _, ident = token.partition(":")
        n = int(ident[2:])
        check = "checked"
        if n % 29 == 0:
            check = "title mismatch"
        elif n % 53 == 0:
            check = "not found"
        elif n % 71 == 0:
            check = "retracted"
        elif n % 7 == 0:
            check = "not yet checked"
        out.append({"record_id": ident, "record_type": kind, "title": f"Fixture record {n}: an invented title that is used only to test the page",
                    "year": str(2005 + n % 21), "check_result": check, "rows_citing": cited[token]})
    return out


SCORE_COLUMNS = R.COLUMNS["scorecard"]
MODELS = ["P1", "P2", "V4_devonly", "V4_genespec", "ENGINE__metabolic_drug_v5", "ENGINE__target_chaperone_v5", "ENGINE__suppressor_drug_v5", "K1_without__metabolic_drug_v5"]
NUTRIENT_MODELS = ["P1", "P2", "V4_devonly", "V4_genespec", "ENGINE__cofactors_v5", "ENGINE__flux_v5/flux_bypass", "K1_without__cofactors_v5"]


def score_row(track: str, model: str, block: str, role: str, covered: int, hits: int, mpr: float, mrr: float, verdict: str, p: float | None, power: str, passed: str = "") -> dict:
    return {"track": track, "model": model, "block": block, "block_role": role, "covered": str(covered), "top10_hits": str(hits), "mean_percentile_rank": f"{mpr:.3f}",
            "reciprocal_rank": f"{mrr:.3f}", "verdict": verdict, "gene_shuffle_p": "" if p is None else f"{p:.4f}", "power_class": power, "registered_test_passed": passed}


def block_d_rows(state: str) -> list[dict]:
    """Block D under one state: `mixed` (the default scorecard: passed, failed and inconclusive together), `passed`, `failed`, `inconclusive`, `could_not_be_built` or `not_scored`."""
    secondary = R.VERDICTS[1]
    if state == "not_scored":
        return []
    if state == "could_not_be_built":
        return [{**{c: "" for c in SCORE_COLUMNS}, "track": t, "model": "P1", "block": "D", "block_role": "blind", "verdict": R.COULD_NOT_BE_BUILT} for t in ("drug", "nutrient")]
    rows = []
    if state in ("mixed", "passed"):
        rows += [score_row("drug", "P1", "D", "blind", 77, 11, 0.111, 0.222, secondary, 0.0011, "confirmatory", "True"),
                 score_row("drug", "P2", "D", "blind", 77, 9, 0.222, 0.111, "partly validated", 0.0222, "confirmatory"),
                 score_row("drug", "V4_devonly", "D", "blind", 66, 3, 0.333, 0.044, "not validated", 0.5555, "confirmatory"),
                 score_row("drug", "V4_genespec", "D", "blind", 66, 5, 0.444, 0.066, "not validated", 0.1111, "confirmatory"),
                 score_row("drug", "ENGINE__metabolic_drug_v5", "D", "blind", 55, 6, 0.333, 0.088, "partly validated", 0.0333, "confirmatory"),
                 score_row("drug", "ENGINE__target_chaperone_v5", "D", "blind", 33, 2, 0.444, 0.055, "not validated", 0.3333, "low power"),
                 score_row("drug", "ENGINE__suppressor_drug_v5", "D", "blind", 12, 1, 0.444, 0.033, "inconclusive (power)", 0.4444, "inconclusive (power)"),
                 score_row("drug", "K1_without__metabolic_drug_v5", "D", "blind", 77, 4, 0.333, 0.077, "not validated", 0.2222, "confirmatory")]
    if state == "passed":
        rows += [score_row("nutrient", "P1", "D", "blind", 55, 9, 0.111, 0.222, "validated", 0.0011, "confirmatory", "True"), score_row("nutrient", "P2", "D", "blind", 55, 7, 0.222, 0.111, "partly validated", 0.0222, "confirmatory")]
    if state == "mixed":
        rows += [score_row("nutrient", "P1", "D", "blind", 25, 2, 0.444, 0.044, "not validated", 0.4444, "low power", "False"),
                 score_row("nutrient", "P2", "D", "blind", 25, 3, 0.333, 0.055, "partly validated", 0.1111, "low power"),
                 score_row("nutrient", "V4_devonly", "D", "blind", 14, 1, 0.444, 0.022, "inconclusive (power)", 0.5555, "inconclusive (power)"),
                 score_row("nutrient", "ENGINE__cofactors_v5", "D", "blind", 14, 2, 0.333, 0.033, "inconclusive (power)", 0.2222, "inconclusive (power)")]
    if state == "failed":
        rows += [score_row("drug", "P1", "D", "blind", 77, 3, 0.444, 0.044, "not validated", 0.4444, "confirmatory", "False"), score_row("drug", "P2", "D", "blind", 77, 2, 0.444, 0.033, "not validated", 0.5555, "confirmatory"),
                 score_row("nutrient", "P1", "D", "blind", 55, 2, 0.444, 0.033, "partly validated", 0.1111, "confirmatory", "False"), score_row("nutrient", "P2", "D", "blind", 55, 1, 0.444, 0.022, "not validated", 0.4444, "confirmatory")]
    if state == "inconclusive":
        rows += [score_row("drug", "P1", "D", "blind", 12, 1, 0.444, 0.033, "inconclusive (power)", 0.4444, "inconclusive (power)", "False"), score_row("drug", "P2", "D", "blind", 12, 1, 0.444, 0.033, "inconclusive (power)", 0.4444, "inconclusive (power)"),
                 score_row("nutrient", "P1", "D", "blind", 9, 0, 0.444, 0.011, "inconclusive (power)", 0.5555, "inconclusive (power)", "False"), score_row("nutrient", "P2", "D", "blind", 9, 0, 0.444, 0.011, "inconclusive (power)", 0.5555, "inconclusive (power)")]
    return rows


def scorecard_rows(state: str) -> list[dict]:
    rows = block_d_rows(state)
    rows += [score_row("drug", "P1", "C", "used before", 44, 7, 0.222, 0.111, "partly validated", 0.0111, "confirmatory"),
             score_row("drug", "P2", "C", "used before", 44, 5, 0.333, 0.077, "not validated", 0.1111, "confirmatory"),
             score_row("drug", "V4_genespec", "C", "used before", 44, 8, 0.222, 0.099, R.VERDICTS[1], 0.0011, "confirmatory")]
    for block in ("dev_v4", "v3_B_regression"):
        for track, models in (("drug", MODELS[:5]), ("nutrient", NUTRIENT_MODELS[:4])):
            for k, model in enumerate(models):
                rows.append(score_row(track, model, block, "training", 300 + 11 * k, 90 + 11 * k, 0.111 + 0.011 * k, 0.222 - 0.011 * k, pick(R.VERDICTS, track, model, block), 0.0001 * (k + 1), "confirmatory"))
    return rows


# ------------------------------------------------------------------------------------------------------------------------------------------------ writing

def csv_bytes(columns: list[str], rows: list[dict]) -> bytes:
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(columns)
    for r in rows:
        writer.writerow([r[c] for c in columns])
    return buffer.getvalue().encode("utf-8")


def build() -> dict[str, bytes]:
    """Every file of the fixture folder: relative path -> bytes."""
    units = unit_table()
    lists, avoids = build_lists_and_avoid()
    files = {
        R.FILES["lists"]: csv_bytes(R.COLUMNS["lists"], lists),
        R.FILES["avoid"]: csv_bytes(R.COLUMNS["avoid"], avoids),
        R.FILES["genes"]: csv_bytes(R.COLUMNS["genes"], summary_rows(units, lists, avoids)),
        R.FILES["scorecard"]: csv_bytes(SCORE_COLUMNS, scorecard_rows("mixed")),
        R.FILES["sources"]: csv_bytes(R.COLUMNS["sources"], sources_rows(lists, avoids)),
        R.FIXTURE_MARKER: (json.dumps({"synthetic": True, "generator": "make_fixture_v5.py", "seed": SEED,
                                       "note": "Every treatment, identifier, quote, number and result in this folder is made up to test the explorer page."}, indent=2, sort_keys=True) + "\n").encode("utf-8"),
    }
    for state in ("passed", "failed", "inconclusive", "could_not_be_built", "not_scored"):
        files[f"scorecards/block_d_{state}.csv"] = csv_bytes(SCORE_COLUMNS, scorecard_rows(state))
    files["scorecards/no_rows.csv"] = csv_bytes(SCORE_COLUMNS, [])        # before any scoring run exists: the header and no row
    return files


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, default=HERE / "fixtures", help="output folder (default: fixtures next to this script)")
    args = ap.parse_args(argv)
    files = build()
    for name, data in files.items():
        if len(data) > MAX_BYTES:
            raise SystemExit(f"{name} would be {len(data):,} bytes; a file in the package must stay under {MAX_BYTES:,}")
        target = args.out / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
        print(f"wrote {target.relative_to(args.out)} ({len(data):,} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
