#!/usr/bin/env python3
"""Every number any page, slide or document may show, counted once, from the tables that were published.

Each figure is recounted here from the published tables rather than carried over from the stage that made them, so that a page can never show a number the tables do not support.
Every headline figure comes with the sentence that says what limits it, in the same object, so the two cannot be separated by accident.
"""
from __future__ import annotations

import csv
import json
from collections import Counter

from .. import io, paths

LIMITS = {
    "coverage": "A lead is a hypothesis for a laboratory, not a treatment, and a gene having one says nothing about whether it works.",
    "benchmark": "Measured on other genetic diseases, never on CDG, and on lists that had all been opened before this version was designed, so every figure is an upper limit.",
    "track_record": "Counted on leads for other genetic diseases with the disease being asked about held out, and stated as at least, because an answer key lists only what somebody wrote down.",
    "safeguards": "A pair recorded as tried without benefit, harmful or to be avoided is never proposed; not being on that list does not mean a thing is safe.",
    "removals": "A candidate is removed only for harm, for a known artefact of the reasoning, or because nobody can obtain the thing; everything else is shown one grade down.",
}


def _rows(name: str) -> list[dict]:
    with open(paths.PUBLIC / "tables" / f"{name}.csv", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def build() -> dict:
    release = json.loads(paths.RELEASE.read_text(encoding="utf-8"))
    report_card = json.loads((paths.BENCHMARK_OUTPUTS / "report_card.json").read_text(encoding="utf-8"))
    summary = _rows("gene_summary")
    drugs, nutrients = _rows("approved_drug_leads"), _rows("nutrient_leads")
    safeguards = _rows("tried_or_avoid")
    register = _rows("rule_register")
    removed = json.loads((paths.RANK_OUTPUTS / "summary.json").read_text(encoding="utf-8"))

    shown = [row for row in drugs + nutrients if row["shown_first"] == "yes"]
    leads = [row for row in drugs + nutrients if row["what_this_is"] == "lead"]
    published = [row for row in drugs + nutrients if row["what_this_is"] == "published record"]

    facts = {
        "release": release,
        "genes": {
            "all": len(summary),
            "with_anything": sum(1 for row in summary if row["has_anything"] == "yes"),
            "with_nothing": sum(1 for row in summary if row["has_anything"] == "no"),
            "with_a_published_record": sum(1 for row in summary if int(row["published_records"]) > 0),
            "with_a_drug_lead": sum(1 for row in summary if int(row["drug_leads"]) > 0),
            "with_a_nutrient_lead": sum(1 for row in summary if int(row["nutrient_leads"]) > 0),
            "limit": LIMITS["coverage"],
        },
        "leads": {
            "all": len(leads),
            "shown_first": len(shown),
            "published_records": len(published),
            "drug": sum(1 for row in drugs if row["what_this_is"] == "lead"),
            "nutrient": sum(1 for row in nutrients if row["what_this_is"] == "lead"),
            "removed_by_a_rule": removed["cdg_genes"]["leads_shown"] and sum(removed["cdg_genes"]["removed_by_rule"].values()),
            "limit": LIMITS["coverage"],
        },
        "methods": {
            "all": len(report_card["cards"]),
            "with_a_track_record": sum(1 for card in report_card["cards"] if card["label"] == "tested"),
            "with_a_weak_record": sum(1 for card in report_card["cards"] if card["label"] == "weak"),
            "that_cannot_be_tested": sum(1 for card in report_card["cards"] if not card["can_be_tested"]),
            "cards": report_card["cards"],
            "limit": LIMITS["track_record"],
        },
        "benchmark": {
            "answer_key": report_card["answer_key"],
            "blocks": report_card["how_each_list_of_answers_was_used"],
            "registered_test": report_card["registered_test"],
            "passed": {track: bool(found["difference"] > 0 and found["p"] < 0.025) for track, found in report_card["registered_test"].items()},
            "limits": report_card["limits"],
            "limit": LIMITS["benchmark"],
            "rate_correction": report_card["rate_correction"],
        },
        "safeguards": {
            "pairs": len(safeguards),
            "genes": len({row["gene"] for row in safeguards}),
            "a_method_could_have_proposed": sum(1 for row in safeguards if row["could_a_method_propose_it"] == "yes"),
            "limit": LIMITS["safeguards"],
        },
        "rules": {
            "all": len(register),
            "that_remove": sum(1 for row in register if row["does"] == "removes"),
            "that_lower": sum(1 for row in register if row["does"] == "lowers"),
            "that_mark": sum(1 for row in register if row["does"] == "marks"),
            "written_after_seeing_a_known_answer": sum(1 for row in register if row["written_after_seeing_a_known_treatment"] == "yes"),
            "removals_by_rule": removed["cdg_genes"]["removed_by_rule"],
            "limit": LIMITS["removals"],
        },
        "tables": sorted(path.name for path in (paths.PUBLIC / "tables").glob("*.csv")),
        "shown_first_by_method": dict(sorted(Counter(row["method"] for row in shown if row["method"]).items())),
    }
    return facts


def run() -> dict:
    facts = build()
    io.write_json(paths.FACTS_FILE, facts)
    return {
        "genes_with_anything": facts["genes"]["with_anything"],
        "leads": facts["leads"]["all"],
        "methods": facts["methods"]["all"],
        "tables": len(facts["tables"]),
    }
