#!/usr/bin/env python3
"""Every number any page, slide or document may show, counted once, from the tables that were published and from the report card.

Each figure is recounted here from the published tables rather than carried over from the stage that made them, so that a page can never show a number the tables do not support.
Every headline figure comes with the sentence that says what limits it, in the same object, so the two cannot be separated by accident.

The report card is carried whole under `report`, so that a page that needs the figures of one method on one list reads them from the same place as every other page.
This module recomputes no rate, no range and no test: the benchmark was scored once, and what is counted here is what was published about it and the rows of the tables.

Two choices are made here and nowhere else.

**What the dates are.** The date of `release.json` is the date of the package this one began from, and that file is named by the freeze, so it cannot be corrected without scoring again.
The pages say when the benchmark was frozen and when it was scored, from the two records that say so, and take nothing but the name and the terms of use from that file.

**What is credited.** What a licence asks to be shown beside the work of others is read from the manifest of the inputs, which records the release, the licence and the day each source was taken,
and is not typed again here. The Human Phenotype Ontology asks for an acknowledgement, a citation and the release wherever what is made of it is shown, so those three are put together here once.
"""
from __future__ import annotations

import json
import math
import re
from collections import Counter

import numpy as np

from .. import io, paths
from ..benchmark import estimators, report_card
from ..tables import build as tables

MONTHS = ("January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November", "December")

LIMITS = {
    "coverage": "A lead is a hypothesis for a laboratory, not a treatment, and a gene having one says nothing about whether it works.",
    "benchmark": ("Measured on other genetic diseases, never on CDG. Only the list built after the methods were frozen can be called blind, and only on a track where it is large enough; "
                  "every figure on the other lists is an upper limit."),
    "track_record": ("Counted on every lead shown for other genetic diseases, with the disease being asked about held out, and stated as at least, "
                     "because a list of answers holds only what somebody wrote down."),
    "safeguards": "A pair recorded as tried without benefit, harmful or to be avoided is never proposed; not being on that list does not mean a thing is safe.",
    "removals": "A candidate is removed only for harm, for a known artefact of the reasoning, or because nobody can obtain the thing; everything else is shown one grade down.",
    "sections": ("The main list is the kinds of lead that were clearly better than guessing on the list the methods were built on, fixed before any other list was opened. "
                 "What each kind has done since is beside every lead."),
    "published": "A published record is a report somebody wrote, and says it was a trial only where it says so. Where no source was kept, the row says that and cites nothing.",
}
HPO_ADDRESS = "http://www.human-phenotype-ontology.org"
HPO_LICENCE = "https://hpo.jax.org/app/license"
HPO_CITATION = "Gargano MA et al. The Human Phenotype Ontology in 2024: phenotypes around the world. Nucleic Acids Res. 2024;52(D1):D1333-D1346. doi:10.1093/nar/gkad1005."

# The sources whose licences ask for something, by the name the manifest of the inputs gives each, in the order the pages list them.
# A source is found by that name among the files that carry a licence, and not by the path of one file: every file of a source is one release under one licence, and the manifest is asked to say so.
CREDITED = (
    ("hpo", "Human Phenotype Ontology"),
    ("drugcentral", "DrugCentral"),
    ("medic", "MeDIC"),
    ("orphanet", "Orphadata"),
    ("mondo", "MONDO"),
    ("hgnc", "HGNC"),
)
# What an earlier version built from the resources it names is not a source of its own.
NOT_A_SOURCE = ("built by an earlier version", "curated by this work")
ALREADY_CREDITED = ("Human Phenotype Ontology", "HGNC", "MeDIC", "DrugCentral", "MONDO", "Orphadata")


def on(stamp: str) -> str:
    """A date of the records as a reader says it: 2026-12-09T01:46:03Z is 9 December 2026."""
    year, month, day = stamp[:10].split("-")
    return f"{int(day)} {MONTHS[int(month) - 1]} {year}"


def _read(path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def how_it_is_counted() -> dict:
    """The few numbers that say how a range and a gap are counted, read from the arithmetic that did the counting and never typed again, so a slide for an expert cannot say what the scorer did not do.

    The range is cut from the draws at the two ends that `estimators` uses, and the smallest gap a test could see is worked out for a power that its constant stands for.
    """
    low, high = estimators._percentiles(np.arange(1000.0))
    return {
        "enough_leads": estimators.ENOUGH_LEADS, "enough_groups": estimators.ENOUGH_GROUPS,
        "range_percent": round((high - low) / 10), "power_percent": round(100 * 0.5 * (1 + math.erf(estimators.Z_POWER / math.sqrt(2)))),
    }


def _credited_record(manifest: dict, name: str) -> dict:
    """The record of the inputs that says where a credited source came from: of the files that carry a licence and whose source begins with its name, the one with the fullest statement.

    Every such file must be one release, from one source, on one day, and the fullest licence statement must begin with what each of the others says, so that no file says anything that the page leaves out.
    """
    found = [record for record in manifest["files"] if (record.get("upstream") or {}).get("source", "").startswith(name) and record["origin"].get("licence")]
    if not found:
        raise ValueError(f"the manifest of the inputs holds no licensed file of {name}")
    said = {(record["origin"]["release"], record["origin"].get("retrieved", ""), record["upstream"]["source"]) for record in found}
    if len(said) != 1:
        raise ValueError(f"the files of {name} do not agree on their release, source and date, so a page cannot say which it shows")
    fullest = max(found, key=lambda record: len(record["origin"]["licence"]))
    for record in found:
        if not fullest["origin"]["licence"].startswith(record["origin"]["licence"]):
            raise ValueError(f"a file of {name} states a licence that the fullest statement does not begin with")
    return fullest


def _the_graph_behind_the_trails() -> dict:
    """Where the possible links of the matrix trails come from, as the record of the folder `trail/` says: one release, one licence, one day, for every file that holds them."""
    manifest = _read(paths.PACKAGE / "trail" / "TRAIL_MANIFEST.json")
    origins = {json.dumps(record["origin"], sort_keys=True) for record in manifest["files"]}
    if len(origins) != 1:
        raise ValueError("the files of trail/ do not come from one release under one licence, so a page cannot say which it shows")
    origin = manifest["files"][0]["origin"]
    return {"release": origin["release"], "licence": origin["licence"], "retrieved": origin["retrieved"], "source": "Every Cure knowledge graph"}


def credits() -> dict:
    """What this release uses of the work of others, and the words each licence asks to be shown beside it. Every release and every licence is the one the manifest of the inputs records."""
    manifest = _read(paths.INPUTS_MANIFEST)
    out: dict[str, dict] = {}
    for key, name in CREDITED:
        record = _credited_record(manifest, name)
        origin = record["origin"]
        out[key] = {"release": origin["release"], "licence": origin.get("licence", ""), "retrieved": origin.get("retrieved", ""), "source": record["upstream"]["source"]}
    found = re.search(r"release (v\d{4}-\d{2}-\d{2})", out["hpo"]["release"])
    if not found:
        raise ValueError("the manifest of the inputs does not name a release of the Human Phenotype Ontology that a page can show")
    release = found.group(1)
    out["hpo"].update({
        "release": release, "address": HPO_ADDRESS, "citation": HPO_CITATION, "licence_page": HPO_LICENCE,
        "statement": f"This product uses the Human Phenotype Ontology (release {release}). Find out more at {HPO_ADDRESS}",
    })
    out["every_cure_graph"] = _the_graph_behind_the_trails()
    # The resources the methods read that an earlier version fetched: named, and given a release only where the manifest records a version number. Nothing is said of their terms here, which each publishes itself.
    names: dict[str, str] = {}
    for record in manifest["files"]:
        upstream = record.get("upstream") or {}
        source = upstream.get("source", "")
        if not source or source.startswith(NOT_A_SOURCE + ALREADY_CREDITED):
            continue
        names.setdefault(source.split(",")[0].strip(), upstream.get("release", ""))
    # A name that another name begins ("Reactome pathway relations" after "Reactome") is the same resource.
    kept = {name: release for name, release in names.items() if not any(other != name and name.startswith(other + " ") for other in names)}
    out["also_read"] = [{"source": name, "release": release if re.fullmatch(r"\d+(\.\d+)*", release) else ""} for name, release in sorted(kept.items())]
    return out


def _headline(report: dict) -> dict:
    """For each list and track, the figures that a sentence of the verdict is made of: what the methods did together, what the common list did, the slot swap, and the answers particular to one disease."""
    out: dict[str, dict] = {}
    for family, found in report["lists"].items():
        out[family] = {}
        for track, held in found["tracks"].items():
            together, common = held["every_method_together"], held["the_common_list"]
            out[family][track] = {
                "can_be_called_blind": held["can_be_called_blind"], "blind": held["blind"], "floor": held["floor"],
                "genes": held["genes_tested"], "groups": held["disease_groups"], "known_treatments": held["known_treatments"], "distinct_treatments": held["distinct_treatments"],
                "catalogue_size": held["catalogue_size"], "chance_of_ten": held["chance_of_ten"], "what_guessing_means": held["what_guessing_means"],
                "together": {
                    **together["base_rate"], "genes_with_a_lead": together["genes_with_a_lead"], "in_the_first_ten": together["share_in_first_ten"],
                    "slot_swap": together["slot_swap"], "particular": together["particular"], "against_the_common_list": together["compared_with_the_common_list"],
                    "hits_by_tier": together["hits_by_tier"], "tiers": together["tiers"],
                },
                "common": {"in_the_first_ten": common["share_in_first_ten"], "particular": common["particular"], "tiers": common["tiers"]},
            }
    return out


def _standing(report: dict) -> dict:
    """The method with the highest lift among those that are better than guessing, on each list and track: a rule set here, and not chosen after looking at one method."""
    out: dict[str, dict] = {}
    for family in report_card.FAMILIES:
        out[family] = {}
        for track in report_card.TRACKS:
            found = [(card["by_list"][family][track]["base_rate"], card["method"]) for card in report["cards"]
                     if card["can_be_tested"] and card["by_list"][family][track]["base_rate"]["label"] == "better than guessing"]
            best = max(found, key=lambda pair: (pair[0]["lift"], pair[1]), default=None)
            out[family][track] = {"method": best[1], **best[0]} if best else None
    return out


def _labels(report: dict) -> dict:
    """How many of the methods that can be tested gave each answer to question one, on each list and track."""
    return {
        family: {track: dict(sorted(Counter(card["by_list"][family][track]["base_rate"]["label"] for card in report["cards"] if card["can_be_tested"]).items())) for track in report_card.TRACKS}
        for family in report_card.FAMILIES
    }


def build() -> dict:
    release = _read(paths.RELEASE)
    report = _read(paths.BENCHMARK_OUTPUTS / "report_card.json")
    summary = tables.read_rows("gene_summary")
    drugs, nutrients, others = tables.read_rows("approved_drug_leads"), tables.read_rows("nutrient_leads"), tables.read_rows("other_published_records")
    safeguards, register, removed = tables.read_rows("tried_or_avoid"), tables.read_rows("rule_register"), tables.read_rows("removed_candidates")

    rows = drugs + nutrients
    leads = [row for row in rows if row["what_this_is"] == "lead"]
    shown = [row for row in leads if row["shown_first"] == "yes"]
    when = report["when"]
    removals = Counter(rule for row in removed for rule in row["removed_by"].split(";") if rule)
    by_method = Counter(row["method"] for row in leads)
    # A record whose item is in both lists is a row of both tables and is one record.
    sources = {(row["gene"], row["name"], row["why"]): row["records"] for row in rows if row["what_this_is"] != "lead"}
    sources.update({(row["gene"], row["name"], row["why"]): row["records"] for row in others})

    return {
        "release": {"name": release["name"], "version": release["version"], "terms": release["terms"]},
        "when": {
            "frozen": when["frozen"], "frozen_on": on(when["frozen"]), "frozen_at_commit": when["frozen_at_commit"],
            "scored": when["scored"], "scored_on": on(when["scored"]), "rows_scored": when["rows_scored"],
        },
        "genes": {
            "all": len(summary),
            "with_anything": sum(1 for row in summary if row["has_anything"] == "yes"),
            "with_nothing": sum(1 for row in summary if row["has_anything"] == "no"),
            "with_a_published_record": sum(1 for row in summary if int(row["published_records"]) > 0),
            "with_a_symptom_report": sum(1 for row in summary if int(row["symptom_reports"]) > 0),
            "with_a_drug_lead": sum(1 for row in summary if int(row["drug_leads"]) > 0),
            "with_a_nutrient_lead": sum(1 for row in summary if int(row["nutrient_leads"]) > 0),
            "with_a_lead_in_the_main_list": sum(1 for row in summary if int(row["drug_leads_in_the_main_list"]) + int(row["nutrient_leads_in_the_main_list"]) > 0),
            "limit": LIMITS["coverage"],
        },
        "records": {
            "published": sum(int(row["published_records"]) for row in summary), "symptom_reports": sum(int(row["symptom_reports"]) for row in summary),
            "published_outside_the_lists": sum(int(row["published_records_outside_the_lists"]) for row in summary),
            "symptom_reports_outside_the_lists": sum(int(row["symptom_reports_outside_the_lists"]) for row in summary),
            "rows_outside_the_lists": len(others), "without_a_source": sum(1 for source in sources.values() if source == tables.NO_SOURCE), "limit": LIMITS["published"],
        },
        "leads": {
            "all": len(leads), "drug": sum(1 for row in drugs if row["what_this_is"] == "lead"), "nutrient": sum(1 for row in nutrients if row["what_this_is"] == "lead"),
            "main_list": sum(1 for row in leads if row["section"] == tables.MAIN), "exploratory": sum(1 for row in leads if row["section"] == tables.EXPLORATORY),
            "shown_first": len(shown), "removed_by_a_rule": len(removed),
            "shown_first_by_method": dict(sorted(Counter(row["method"] for row in shown).items())), "all_by_method": dict(sorted(by_method.items())),
            "most_in_the_main_list": tables.MOST_SHOWN_IN_THE_MAIN_LIST, "most_from_each_exploratory_method": tables.MOST_SHOWN_FROM_EACH_EXPLORATORY_METHOD,
            "limit": LIMITS["coverage"], "sections_limit": LIMITS["sections"],
        },
        "methods": {
            "all": len(report["cards"]),
            "that_cannot_be_tested": sum(1 for card in report["cards"] if not card["can_be_tested"]),
            "with_a_main_kind": sum(1 for card in report["cards"] if any(card["has_a_main_kind"].values())),
            "that_read_a_list_of_answers": sum(1 for card in report["cards"] if card["reads_the_list_itself"]),
            "that_speak_for_no_cdg_gene": [card["method"] for card in report["cards"] if card["speaks_for_cdg_genes"] == 0],
            "answers_to_question_one": _labels(report), "standing": _standing(report), "limit": LIMITS["track_record"],
        },
        "benchmark": {
            "headline": _headline(report), "constants": {**report["constants"], **how_it_is_counted()},
            "lists": {family: {"status": found["status"], "says": found["says"], "how_each_list_was_used": found["how_each_list_was_used"], "answer_key": found["answer_key"]}
                      for family, found in report["lists"].items()},
            "records_of_cdg": report["the_published_records_of_cdg"], "limits": report["limits"], "limit": LIMITS["benchmark"],
        },
        "report": report,
        "safeguards": {
            "pairs": len(safeguards), "genes": len({row["gene"] for row in safeguards}),
            "a_method_could_have_proposed": sum(1 for row in safeguards if row["could_a_method_propose_it"] == "yes"), "limit": LIMITS["safeguards"],
        },
        "rules": {
            "all": len(register),
            "that_remove": sum(1 for row in register if row["does"] == "removes"), "that_lower": sum(1 for row in register if row["does"] == "lowers"), "that_mark": sum(1 for row in register if row["does"] == "marks"),
            "written_after_seeing_a_known_answer": sum(1 for row in register if row["written_after_seeing_a_known_treatment"] == "yes"),
            "removals_by_rule": dict(sorted(removals.items())), "limit": LIMITS["removals"],
        },
        "tables": tables.published(),
        "credits": credits(),
    }


def run() -> dict:
    facts = build()
    io.write_json(paths.FACTS_FILE, facts)
    return {"genes_with_anything": facts["genes"]["with_anything"], "leads": facts["leads"]["all"], "methods": facts["methods"]["all"], "tables": len(facts["tables"])}
