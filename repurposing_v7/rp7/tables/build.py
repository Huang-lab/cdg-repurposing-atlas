#!/usr/bin/env python3
"""The published tables: what is proposed for each of the 198 genes, what was taken away, and what each method is worth.

Three decisions shape these tables, and all three are answers to something that went wrong in version 6.

**What is published first is what is published.** Verified records come first, then leads, then symptom reports, then an exploratory shelf.
Version 6 showed the published records first too, but its claim that the methods ranked the known treatments first was true only because the overlay put them there.
Here the leads are in the order that was scored, and the gene page says which method found each one with the overlay off.

**A cap governs what is seen first, never what exists.** At most twelve leads a gene are shown, of which at most three may come from a kind of lead with no measured record.
The full list, uncapped, is in the table beside it, and so is everything a rule removed.
Version 6 had one cap of fifteen and no second table, so for 54 genes every visible row came from its weakest method and nobody could see what had been displaced.

**Every lead carries what its kind is worth.** Not a score, a count: of leads of this kind shown for a test gene, how many were known treatments.
Version 6 showed a rule's hit rate computed on the data the rule was built from, with no count and no range, and one rule showed 1.0 from two pairs.
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict

import pandas as pd

from .. import io, library, nominate, paths, rules
from ..universe import cdg_genes

# What a reader sees at a glance, before opening the full table. These govern what is seen first and never what exists.
MOST_SHOWN_PER_GENE = 12
# A kind of lead is weak when fewer than one in twenty of its leads turned out to be a known treatment, or when there are too few to tell.
# Without this, the method that raises a gene in cell lines fills the page: it is right about one lead in sixty-two and it proposes more than nine of every ten leads.
# Version 6 had one cap of fifteen and no such rule, so for 54 genes every visible row came from that method.
WEAK_IS_WORSE_THAN_ONE_IN = 20
MOST_SHOWN_FROM_A_WEAK_KIND = 3

TABLES = ("approved_drug_leads", "nutrient_leads", "tried_or_avoid", "gene_summary", "evidence_sources", "rule_register", "method_report_card")


def _track_record() -> dict[str, dict]:
    return json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))["how_often_a_lead_of_each_kind_is_right"]


def _evidence() -> tuple[dict[str, list[dict]], dict[str, list[dict]]]:
    """What is published for each CDG gene: records of a benefit or a rescue, and records of symptom relief, kept apart."""
    helps: dict[str, list[dict]] = defaultdict(list)
    eases: dict[str, list[dict]] = defaultdict(list)
    keys = {library.DRUG: library.key_of_entry(library.DRUG), library.NUTRIENT: library.key_of_entry(library.NUTRIENT)}
    with open(paths.CDG_EVIDENCE / "treatments.csv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["group"] == "3":
                continue                      # an earlier version's own predictions, not a record of anything
            item = ""
            for track in (library.NUTRIENT, library.DRUG):
                found = keys[track].get(row["library_id"])
                if found is not None:
                    _track, item = library.one_track(track, found)
                    break
            entry = {
                "intervention": row["intervention"], "item": item, "kind": row["intervention_kind"],
                "what_was_seen": row["group_label"], "how_strong": row["evidence_level"], "study": row["study_design"],
                "records": row.get("evidence_records", ""), "quote": row.get("evidence_quote", ""),
            }
            (eases if row["group"] == "4" else helps)[row["gene"]].append(entry)
    return helps, eases


def _one_in(bin_name: str, record: dict) -> tuple[str, str, bool]:
    """What to show beside a lead: how often a lead of this kind turned out right, or that there are too few to tell; and whether that counts as weak."""
    found = record.get(bin_name)
    if not found or not found["enough_to_tell"]:
        counted = f"{found['known_treatments_among_them']} of {found['leads']}" if found else "none yet"
        return "", f"too few cases to tell ({counted} judged)", True
    one_in = found["about_one_in"]
    says = f"about 1 in {one_in} ({found['known_treatments_among_them']} of {found['leads']} judged, from {found['disease_groups']} diseases)"
    return str(one_in), says, one_in > WEAK_IS_WORSE_THAN_ONE_IN


def build_gene_tables() -> dict:
    record = _track_record()
    helps, eases = _evidence()
    genes = list(cdg_genes())
    catalogue = {row["gene"]: row for row in csv.DictReader(open(paths.CDG_CATALOG / "gene_catalog.csv", newline="", encoding="utf-8"))}

    drug_rows, nutrient_rows, summary_rows = [], [], []
    for gene in genes:
        found = nominate.nominate(gene)
        shown = sorted((n for n in found if n.shown), key=lambda n: (nominate.how_direct(n.candidate), -n.candidate.strength, n.candidate.item))
        per_track = {library.DRUG: [], library.NUTRIENT: []}
        for nomination in shown:
            per_track[nomination.candidate.track].append(nomination)

        counts = {}
        for track, rows in ((library.DRUG, drug_rows), (library.NUTRIENT, nutrient_rows)):
            published = [e for e in helps.get(gene, ()) if e["item"] and library.items(track).get(e["item"])]
            published_items = {e["item"] for e in published}
            visible = weak_shown = 0
            place = 0
            for entry in published:
                place += 1
                rows.append({
                    "gene": gene, "rank": place, "name": entry["intervention"], "item": entry["item"],
                    "what_this_is": "published record", "method": "", "kind_of_lead": "",
                    "about_one_lead_in": "", "track_record": "this is a published record, not a prediction",
                    # The kind of study is what a reader can use; the grade behind it is the same fact in a code, so it is not repeated here.
                    "why": f"{entry['what_was_seen']} ({entry['study']})",
                    "records": entry["records"], "quote": entry["quote"],
                    "lowered_because": "", "shown_with": "", "shown_first": "yes",
                })
                visible += 1
            for nomination in per_track[track]:
                if nomination.candidate.item in published_items:
                    continue
                one_in, says, weak = _one_in(nomination.candidate.bin, record)
                room = visible < MOST_SHOWN_PER_GENE and not (weak and weak_shown >= MOST_SHOWN_FROM_A_WEAK_KIND)
                place += 1
                rows.append({
                    "gene": gene, "rank": place, "name": library.items(track)[nomination.candidate.item].name,
                    "item": nomination.candidate.item, "what_this_is": "lead",
                    "method": nomination.candidate.method, "kind_of_lead": nomination.candidate.grade,
                    "about_one_lead_in": one_in, "track_record": says,
                    "why": nomination.candidate.because, "records": "", "quote": "",
                    "lowered_because": " | ".join(nomination.lowered_because),
                    "shown_with": " | ".join(nomination.marks),
                    "shown_first": "yes" if room else "no",
                })
                if room:
                    visible += 1
                    weak_shown += int(weak)
            counts[track] = {"published": len(published), "leads": len(per_track[track]), "shown_first": visible}

        info = catalogue.get(gene, {})
        summary_rows.append({
            "gene": gene, "disorder": info.get("disorder", ""), "disease_forms": info.get("disease_forms", ""),
            "what_the_protein_does": info.get("defect", ""), "pathway": info.get("pathway", ""),
            "published_records": len(helps.get(gene, ())), "symptom_reports": len(eases.get(gene, ())),
            "drug_leads": counts[library.DRUG]["leads"], "nutrient_leads": counts[library.NUTRIENT]["leads"],
            "drug_rows_shown_first": counts[library.DRUG]["shown_first"], "nutrient_rows_shown_first": counts[library.NUTRIENT]["shown_first"],
            "leads_removed_by_a_rule": sum(1 for n in found if not n.shown),
            "has_anything": "yes" if (helps.get(gene) or per_track[library.DRUG] or per_track[library.NUTRIENT]) else "no",
        })

    return {"drug": drug_rows, "nutrient": nutrient_rows, "summary": summary_rows}


def build_safeguards() -> list[dict]:
    """Everything recorded as tried without benefit, harmful or to be avoided, including what no catalogue entry answers to."""
    rows = []
    items = {**library.items(library.DRUG), **library.items(library.NUTRIENT)}
    for (gene, key), (reason, told) in sorted(rules._avoid_pairs().items()):
        rows.append({"gene": gene, "intervention": told, "as_catalogued": items[key].name if key in items else "",
                     "why": reason, "could_a_method_propose_it": "yes"})
    for row in rules.avoid_without_an_item():
        rows.append({"gene": row["gene"], "intervention": row["intervention"], "as_catalogued": "",
                     "why": row["reason_type"], "could_a_method_propose_it": "no"})
    return sorted(rows, key=lambda r: (r["gene"], r["intervention"]))


def run() -> dict:
    tables = build_gene_tables()
    io.write_csv(paths.PUBLIC / "tables" / "approved_drug_leads.csv", pd.DataFrame(tables["drug"]))
    io.write_csv(paths.PUBLIC / "tables" / "nutrient_leads.csv", pd.DataFrame(tables["nutrient"]))
    io.write_csv(paths.PUBLIC / "tables" / "gene_summary.csv", pd.DataFrame(tables["summary"]))
    io.write_csv(paths.PUBLIC / "tables" / "tried_or_avoid.csv", pd.DataFrame(build_safeguards()))
    io.write_csv(paths.PUBLIC / "tables" / "rule_register.csv", pd.DataFrame(rules.register_rows()))

    sources = pd.read_csv(paths.CDG_EVIDENCE / "sources.csv", dtype=str, keep_default_na=False)
    io.write_csv(paths.PUBLIC / "tables" / "evidence_sources.csv", sources)
    report_card = pd.read_csv(paths.BENCHMARK_OUTPUTS / "method_report_card.csv", dtype=str, keep_default_na=False)
    io.write_csv(paths.PUBLIC / "tables" / "method_report_card.csv", report_card)

    shown_first = sum(1 for row in tables["drug"] + tables["nutrient"] if row["shown_first"] == "yes")
    return {
        "genes": len(tables["summary"]),
        "genes_with_anything": sum(1 for row in tables["summary"] if row["has_anything"] == "yes"),
        "drug_rows": len(tables["drug"]), "nutrient_rows": len(tables["nutrient"]),
        "rows_shown_first": shown_first,
        "tables": len(TABLES),
    }
