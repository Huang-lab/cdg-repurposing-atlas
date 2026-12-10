#!/usr/bin/env python3
"""The published tables: what is proposed for each of the 198 genes, what was taken away, and what each method is worth.

Four decisions shape these tables. The first three answer something that went wrong in version 6, and the fourth something that version 7 got wrong.

**What is published first is what is published.** For each gene and track the rows are in this order: the records that somebody published for the gene, then the leads of the *main list*
(the kinds of lead whose range on the development list was wholly above chance, in the order fixed from that list alone before anything else was opened), then the reports of symptom relief,
then the *exploratory* leads. The order of the kinds is read from `outputs/benchmark/kinds_order.json` by `rp8/order.py`, so the order that was scored is the order that is shown.
A record that no single entry of the two lists answers to (a gene or cell therapy, a diet, a procedure, a medicine that is only in trials, a whole class of medicines) cannot sit in the table of a track,
and is a row of `other_published_records.csv` instead, so that everything published for a gene is in a table and the summary of the gene counts exactly what its rows show.

**A cap governs what is seen first, never what exists.** Twelve leads of the main list are shown first, and ten of each method among the exploratory leads. Every other row is in the table, uncapped,
and everything a rule removed is in `removed_candidates.csv` beside it, so that nobody has to take on trust that a list has no holes.

**Every lead carries what its kind is worth, counted without any cap.** The base rate of a kind is the known treatments among every lead it showed for the test genes, with the range the counts allow and what
picking the same number at random would have found. The figure beside a lead is the one on the most trusted list that has enough leads of that kind to tell (see `report_card.headline`), and says which list it is.
Version 7 published a figure that counted at most five leads from any one disease and kept the right ones first; that figure is gone, and nothing in these tables carries it.

**How common a treatment is is shown beside it.** A lead that is a treatment many disease groups use is easy to get right by knowing the common treatments, and says less than one that no other disease uses.
The note counts the disease groups that use the item as a known treatment over every list of answers, from the scored answers (`outputs/benchmark/test_answers.csv.gz`) and never from the lists themselves.
"""
from __future__ import annotations

import csv
import json
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

from .. import io, library, nominate, order, paths, rules
from ..benchmark import estimators, report_card
from ..universe import cdg_genes
from . import trail, trail_map

# What a reader sees at a glance, before opening the full table. These govern what is seen first and never what exists.
MOST_SHOWN_IN_THE_MAIN_LIST = 12
MOST_SHOWN_FROM_EACH_EXPLORATORY_METHOD = 10

PUBLISHED, SYMPTOM, MAIN, EXPLORATORY = "published record", "symptom report", "main list", "exploratory"
TOO_FEW = "too few to tell"
NO_LEAD = "no lead of this kind was shown for a test gene"
NO_SOURCE = "no source was kept for this record"
NOT_APPLICABLE = "not applicable"

TABLES = ("approved_drug_leads", "nutrient_leads", "other_published_records", "removed_candidates", "tried_or_avoid", "gene_summary", "evidence_sources", "rule_register", "method_report_card", "kinds_of_lead", "lead_trails", "metabolic_maps")
TRACKS = (library.DRUG, library.NUTRIENT)
LEAD_COLUMNS = (
    "gene", "rank", "section", "name", "item", "what_this_is", "method", "kind_of_lead", "why", "records", "quote", "lowered_because", "shown_with", "shown_first", "also_proposed_by",
    "figure_from", "figure_is_blind", "possible_overlap", "leads_judged", "of_those_known_treatments", "base_rate", "range_low", "range_high", "chance_rate", "lift", "lift_low", "lift_high",
    "question_one", "disease_groups_that_use_it", "how_common_it_is",
)
OTHER_COLUMNS = ("gene", "rank", "section", "name", "what_it_is", "why", "records", "quote")
WHAT_AN_ENTRY_IS = {
    "every method together": "All thirteen methods taken as one list, with the leads of one gene merged, so that a lead two methods propose counts once.",
    "the treatments other diseases use": "The treatments that the most other disease groups use, with the gene's own disease group left out. It knows nothing about the disease in front of it.",
}
PUBLISHED_LEVEL_NOTE = "a published record of something somebody saw, and not a prediction of this package"


def _report() -> dict:
    return json.loads((paths.BENCHMARK_OUTPUTS / "report_card.json").read_text(encoding="utf-8"))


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
                "what_was_seen": row["group_label"], "how_strong": row["evidence_level"], "study": row["study_design"], "form": row["disease_form"],
                "records": row.get("evidence_records", ""), "quote": row.get("evidence_quote", ""),
            }
            (eases if row["group"] == "4" else helps)[row["gene"]].append(entry)
    return helps, eases


def popularity() -> dict[tuple[str, str], int]:
    """For each item of a track, how many disease groups use it as a known treatment over every list of answers, as the scorer counted it.

    Read from the scored answers and not from the lists, so that no page-building code names an answer list; the number is the scorer's own (`groups_using_it`), and the published records of CDG,
    which the scorer counts over the development list only, are left out.
    """
    answers = io.read_table(paths.BENCHMARK_OUTPUTS / "test_answers.csv.gz", dtype=str, keep_default_na=False)
    counted = answers[(answers["family"] != "cdg_published") & (answers["says"] == "known_treatment")]
    found: dict[tuple[str, str], int] = {}
    for track, item, many in zip(counted["track"], counted["item"], counted["groups_using_it"].astype(int)):
        found[(track, item)] = max(many, found.get((track, item), 0))
    return found


def how_common(groups: int) -> str:
    """The note beside a lead on how many disease groups use the item as a known treatment: none, one, two or three, or four or more."""
    return "no disease group in the lists" if groups < 1 else estimators.tier_of(groups)


def _figure(headline: dict, statuses: dict[str, str], may_overlap: bool = False) -> dict:
    """The columns that carry what a kind of lead is worth, for one lead, from the headline of its kind on its track. A kind that cannot be told says so in words in every cell, as the scorecard does.

    `statuses` says in the scorer's own words what each family of lists is, so that the table names the list a figure was counted on in the words every other table uses.
    `may_overlap` is whether what the method of the lead reads meets the answers of that list (`report_card.overlap_on`): the cell says yes or no where a list holds a lead of the kind, and not applicable where none does.
    """
    found = headline["figures"]
    counted_on = headline["counted_on"]
    status = statuses[counted_on] if counted_on else NO_LEAD
    overlap = ("yes" if may_overlap else "no") if counted_on else NOT_APPLICABLE
    if headline["family"] is None:
        return {
            "figure_from": status, "figure_is_blind": "no", "possible_overlap": overlap, "leads_judged": found.get("leads", 0), "of_those_known_treatments": found.get("hits", 0),
            "base_rate": TOO_FEW, "range_low": TOO_FEW, "range_high": TOO_FEW, "chance_rate": TOO_FEW, "lift": TOO_FEW, "lift_low": TOO_FEW, "lift_high": TOO_FEW,
            "question_one": found.get("label", TOO_FEW),
        }
    return {
        "figure_from": status, "figure_is_blind": "yes" if headline["family"] == "first_look" else "no", "possible_overlap": overlap,
        "leads_judged": found["leads"], "of_those_known_treatments": found["hits"],
        "base_rate": found["rate"], "range_low": found["low"], "range_high": found["high"], "chance_rate": found["chance_rate"],
        "lift": found["lift"], "lift_low": found["lift_low"], "lift_high": found["lift_high"], "question_one": found["label"],
    }


def _blank_figure() -> dict:
    return {name: "" for name in ("figure_from", "figure_is_blind", "possible_overlap", "leads_judged", "of_those_known_treatments", "base_rate", "range_low", "range_high", "chance_rate", "lift", "lift_low", "lift_high", "question_one")}


def why_of_a_record(entry: dict) -> str:
    """What was seen, the kind of study, and the form of the disease it was seen in: two forms of one disease can each have a record of the same treatment, and a reader has to be able to tell them apart."""
    return f"{entry['what_was_seen']} ({'; '.join(part for part in (entry['study'], entry['form']) if part)})"


def place_records(entries: list[dict]) -> tuple[dict[str, list[dict]], list[dict]]:
    """The records of one gene, sorted to where they are shown: for each track, those whose item the list of that track holds, and apart from them those that no list holds.

    A record whose item is in both lists (mannose is a medicine and a nutrient) is a row of both tables, because each table is the whole of one track.
    A record with no item, or an item that neither list holds, is a row of the table of other published records: a gene or cell therapy, a diet, a procedure, a class of medicines.
    """
    per_track = {track: [entry for entry in entries if entry["item"] and library.items(track).get(entry["item"])] for track in TRACKS}
    placed = {id(entry) for found in per_track.values() for entry in found}
    return per_track, [entry for entry in entries if id(entry) not in placed]


def other_rows(gene: str, published: list[dict], symptoms: list[dict]) -> list[dict]:
    """The records of one gene that no list holds, numbered from one: the published records first, then the reports of symptom relief, as everywhere else."""
    ordered = [(PUBLISHED, entry) for entry in published] + [(SYMPTOM, entry) for entry in symptoms]
    return [
        {"gene": gene, "rank": place, "section": section, "name": entry["intervention"], "what_it_is": entry["kind"], "why": why_of_a_record(entry), "records": entry["records"] or NO_SOURCE, "quote": entry["quote"]}
        for place, (section, entry) in enumerate(ordered, 1)
    ]


def _record(gene: str, entry: dict, section: str, groups: int) -> dict:
    """One published record or one report of symptom relief, as a row: a record of something somebody saw, and not a lead, so it carries no figure."""
    return {
        "gene": gene, "section": section, "name": entry["intervention"], "item": entry["item"],
        "what_this_is": section, "method": "", "kind_of_lead": "",
        # The kind of study is what a reader can use; the grade behind it is the same fact in a code, so it is not repeated here.
        "why": why_of_a_record(entry),
        "records": entry["records"] or NO_SOURCE, "quote": entry["quote"], "lowered_because": "", "shown_with": "", "shown_first": "yes", "also_proposed_by": "",
        **_blank_figure(), "disease_groups_that_use_it": groups, "how_common_it_is": how_common(groups),
    }


def place_in_sections(shown: list, track: str) -> list[tuple[str, object]]:
    """The leads of one track of one gene, in the order a reader sees them, each with the section it sits in: the main list first, then the exploratory leads.

    A kind is on the main list when the order fixed from the development list says so, and a kind that order does not name is exploratory (`order.is_exploratory`).
    """
    ordered = order.display_order([n for n in shown if n.candidate.track == track])
    main = [(MAIN, n) for n in ordered if not order.is_exploratory(n.candidate.bin, track)]
    rest = [(EXPLORATORY, n) for n in ordered if order.is_exploratory(n.candidate.bin, track)]
    return main + rest


def rows_for(gene: str, track: str, published: list[dict], symptoms: list[dict], shown: list, kinds: dict, statuses: dict[str, str], used: dict[tuple[str, str], int]) -> tuple[list[dict], dict]:
    """Every row of one gene on one track, in the order a reader sees them, numbered, and the counts the summary of the gene carries.

    The order is the published records, the leads of the main list, the reports of symptom relief, and the exploratory leads. A lead whose item is already a published record of the gene is not a lead:
    the record is the better thing to show. `kinds` says, for every kind of lead, what it is worth on each track (the report card), and `used` how many disease groups use each item.
    """
    published_items = {entry["item"] for entry in published}
    leads = [(section, n) for section, n in place_in_sections(shown, track) if n.candidate.item not in published_items]
    ordered: list[dict] = [_record(gene, entry, PUBLISHED, used.get((track, entry["item"]), 0)) for entry in published]
    main = [(section, n) for section, n in leads if section == MAIN]
    exploratory = [(section, n) for section, n in leads if section == EXPLORATORY]
    seen_in_a_method: dict[str, int] = defaultdict(int)
    for position, (section, nomination) in enumerate(main + exploratory):
        candidate = nomination.candidate
        groups = used.get((track, candidate.item), 0)
        if section == MAIN:
            room = position < MOST_SHOWN_IN_THE_MAIN_LIST
        else:
            seen_in_a_method[candidate.method] += 1
            room = seen_in_a_method[candidate.method] <= MOST_SHOWN_FROM_EACH_EXPLORATORY_METHOD
        ordered.append({
            "gene": gene, "section": section, "name": library.items(track)[candidate.item].name, "item": candidate.item, "what_this_is": "lead",
            "method": candidate.method, "kind_of_lead": candidate.grade, "why": candidate.because, "records": "", "quote": "",
            "lowered_because": " | ".join(nomination.lowered_because), "shown_with": " | ".join(nomination.marks),
            "shown_first": "yes" if room else "no", "also_proposed_by": ";".join(candidate.also_by),
            **_figure(kinds[candidate.bin]["headline"][track], statuses, kinds[candidate.bin].get("overlaps", {}).get(track, False)),
            "disease_groups_that_use_it": groups, "how_common_it_is": how_common(groups),
        })
    # The reports of symptom relief go between the two kinds of lead.
    at = sum(1 for row in ordered if row["section"] in (PUBLISHED, MAIN))
    ordered[at:at] = [_record(gene, entry, SYMPTOM, used.get((track, entry["item"]), 0)) for entry in symptoms]
    rows = [{"rank": place, **row} for place, row in enumerate(ordered, 1)]
    counts = {"published": len(published), "leads": len(leads), "main": len(main), "exploratory": len(exploratory), "shown_first": sum(1 for row in rows if row["shown_first"] == "yes")}
    return rows, counts


def removed_row(gene: str, nomination) -> dict:
    """One candidate that a rule took away, with the rule and the reason, so that a list with a hole in it can be checked by anybody."""
    candidate = nomination.candidate
    return {
        "gene": gene, "track": candidate.track, "name": library.items(candidate.track)[candidate.item].name, "item": candidate.item,
        "method": candidate.method, "kind_of_lead": candidate.grade, "why_it_was_proposed": candidate.because, "also_proposed_by": ";".join(candidate.also_by),
        "removed_by": ";".join(r for r in nomination.rules_fired if rules.BY_ID[r].does == rules.REMOVES), "removed_because": " | ".join(nomination.removed_because),
    }


def trails_for(gene: str, track: str, made: list[dict], shown: list, reasons: dict) -> list[dict]:
    """The steps behind every lead that is a row of one gene's table on one track, in the order of the rows: what each reason of the lead rests on, record by record.

    A lead that was left out of the rows because its item is already a published record of the gene has no row and so no trail, and every lead that has a row has one: a lead that cannot be traced stops the build.
    """
    by_item = {nomination.candidate.item: nomination for nomination in shown if nomination.candidate.track == track}
    out: list[dict] = []
    for row in made:
        if row["what_this_is"] == "lead":
            out.extend(trail.rows_of(by_item[row["item"]], reasons[(gene, track, row["item"])]))
    return out


def build_gene_tables() -> dict:
    report = _report()
    kinds = {kind["kind"]: {**kind, "overlaps": {track: bool(report_card.overlap_on(card, kind["headline"][track]["counted_on"], track)) for track in TRACKS}}
             for card in report["cards"] for kind in card["kinds_of_lead"]}
    statuses = {family: found["status"] for family, found in report["lists"].items()}
    used = popularity()
    helps, eases = _evidence()
    catalogue = {row["gene"]: row for row in csv.DictReader(open(paths.CDG_CATALOG / "gene_catalog.csv", newline="", encoding="utf-8"))}

    rows: dict[str, list[dict]] = {library.DRUG: [], library.NUTRIENT: []}
    summary_rows, removed_rows, other, trail_rows = [], [], [], []
    pictures: dict[str, trail_map.Map] = {}
    for gene in cdg_genes():
        found = nominate.nominate(gene)
        shown = [n for n in found if n.shown]
        reasons = trail.reasons_of(gene, found)
        pictures.update({reason.picture.name: reason.picture for found_reasons in reasons.values() for reason in found_reasons if reason.picture})
        counts = {}
        published, outside_published = place_records(helps.get(gene, []))
        symptoms, outside_symptoms = place_records(eases.get(gene, []))
        for track in TRACKS:
            made, counts[track] = rows_for(gene, track, published[track], symptoms[track], shown, kinds, statuses, used)
            rows[track].extend(made)
            trail_rows.extend(trails_for(gene, track, made, shown, reasons))
        other.extend(other_rows(gene, outside_published, outside_symptoms))
        removed_rows.extend(removed_row(gene, n) for n in found if not n.shown)

        info = catalogue.get(gene, {})
        summary_rows.append({
            "gene": gene, "disorder": info.get("disorder", ""), "disease_forms": info.get("disease_forms", ""),
            "what_the_protein_does": info.get("defect", ""), "pathway": info.get("pathway", ""),
            "published_records": len(helps.get(gene, ())), "symptom_reports": len(eases.get(gene, ())),
            "published_records_outside_the_lists": len(outside_published), "symptom_reports_outside_the_lists": len(outside_symptoms),
            "drug_leads": counts[library.DRUG]["leads"], "nutrient_leads": counts[library.NUTRIENT]["leads"],
            "drug_leads_in_the_main_list": counts[library.DRUG]["main"], "nutrient_leads_in_the_main_list": counts[library.NUTRIENT]["main"],
            "drug_rows_shown_first": counts[library.DRUG]["shown_first"], "nutrient_rows_shown_first": counts[library.NUTRIENT]["shown_first"],
            "leads_removed_by_a_rule": sum(1 for n in found if not n.shown),
            # Something is a row of a table, so a gene has something when anything was published for it or any lead was proposed.
            "has_anything": "yes" if (helps.get(gene) or eases.get(gene) or counts[library.DRUG]["leads"] or counts[library.NUTRIENT]["leads"]) else "no",
        })

    drawn = sorted({row["map"] for row in trail_rows if row["map"]})
    maps = [row for name in drawn for row in pictures[name].rows()]
    return {"drug": rows[library.DRUG], "nutrient": rows[library.NUTRIENT], "other": other, "summary": summary_rows, "removed": removed_rows, "trails": trail_rows, "maps": maps}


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


def build_method_tables() -> tuple[pd.DataFrame, pd.DataFrame]:
    """What each method and each kind of lead is worth, one row for each list and track: the scorer's own rows, with the words that say what an entry is and which section a kind sits in."""
    card = pd.read_csv(paths.BENCHMARK_OUTPUTS / "scorecard.csv", dtype=str, keep_default_na=False)
    doing = {method.METHOD: report_card.WHAT_IT_DOES[method.METHOD] for method in nominate.METHODS}
    card["what_it_does"] = [doing.get(entry) or WHAT_AN_ENTRY_IS[entry] for entry in card["entry"]]
    kinds = pd.read_csv(paths.BENCHMARK_OUTPUTS / "kinds_of_lead.csv", dtype=str, keep_default_na=False)
    kinds["section"] = [EXPLORATORY if order.is_exploratory(kind, track) else MAIN for kind, track in zip(kinds["kind"], kinds["track"])]
    return card, kinds


# A table that is too large for one file is written in parts, each a whole csv with the same columns and whole genes only, so that a reader never finds a gene cut in two.
PART_NAME = re.compile(r"^(?P<table>.+)_part_(?P<number>\d+)_of_(?P<of>\d+)\.csv$")
HEADROOM = 200_000     # bytes kept back from the limit of a file, so that a part never lands on it


def table_files(name: str) -> list[Path]:
    """The files that hold one published table: the one file, or its parts in order."""
    folder = paths.PUBLIC / "tables"
    single = folder / f"{name}.csv"
    if single.is_file():
        return [single]
    parts = sorted((p for p in folder.glob(f"{name}_part_*_of_*.csv") if PART_NAME.match(p.name)), key=lambda p: int(PART_NAME.match(p.name).group("number")))
    return parts


def read_file(path: Path) -> list[dict]:
    """Every row of one file of a published table."""
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def read_rows(name: str) -> list[dict]:
    """Every row of a published table, whether it is one file or several, as the dictionaries a csv reader gives."""
    rows: list[dict] = []
    for path in table_files(name):
        rows.extend(read_file(path))
    return rows


def evidence() -> tuple[dict[str, list[dict]], dict[str, list[dict]]]:
    """What is published for each CDG gene, in the order the evidence gives it, the strongest first: records of a benefit or a rescue, and records of symptom relief, kept apart.

    A page that shows the records of a gene from more than one table puts them back in this order.
    """
    return _evidence()


def published() -> list[dict]:
    """Every published table, once, with the files it is in and how many rows it holds, in the order of the names."""
    names: dict[str, list[str]] = defaultdict(list)
    for path in sorted((paths.PUBLIC / "tables").glob("*.csv")):
        found = PART_NAME.match(path.name)
        names[found.group("table") if found else path.stem].append(path.name)
    return [{"name": name, "files": files, "rows": len(read_rows(name))} for name, files in sorted(names.items())]


def write_in_parts(name: str, frame: pd.DataFrame, by: str = "gene") -> list[str]:
    """One table, in one file when it fits and otherwise in parts of whole `by` groups, the largest that each fit, so that a gene is never cut between two files.

    Any file of the table that an earlier run left and that this run does not write is removed, so that a table is never half old and half new.
    """
    folder = paths.PUBLIC / "tables"
    limit = io.MAX_COMMITTED_BYTES - HEADROOM
    header = len(",".join(frame.columns).encode("utf-8")) + 1
    sizes = {key: len(group.to_csv(index=False, header=False, lineterminator="\n").encode("utf-8")) for key, group in frame.groupby(by, sort=False)}
    chunks: list[list] = [[]]
    used = header
    for key in sizes:
        if chunks[-1] and used + sizes[key] > limit:
            chunks.append([])
            used = header
        chunks[-1].append(key)
        used += sizes[key]
    stale = {path for path in folder.glob(f"{name}*.csv") if path.name == f"{name}.csv" or PART_NAME.match(path.name) and PART_NAME.match(path.name).group("table") == name}
    if len(chunks) == 1:
        written = [folder / f"{name}.csv"]
        io.write_csv(written[0], frame)
    else:
        written = []
        width = len(str(len(chunks)))      # so that a listing of the folder sorts the parts as they are numbered
        for number, keys in enumerate(chunks, 1):
            target = folder / f"{name}_part_{number:0{width}d}_of_{len(chunks)}.csv"
            io.write_csv(target, frame[frame[by].isin(set(keys))])
            written.append(target)
    for path in sorted(stale - set(written)):
        paths.check_writable(path).unlink()
    return [path.name for path in written]


def run() -> dict:
    tables = build_gene_tables()
    folder = paths.PUBLIC / "tables"
    parts = {
        "approved_drug_leads": write_in_parts("approved_drug_leads", pd.DataFrame(tables["drug"], columns=list(LEAD_COLUMNS))),
        "nutrient_leads": write_in_parts("nutrient_leads", pd.DataFrame(tables["nutrient"], columns=list(LEAD_COLUMNS))),
        "removed_candidates": write_in_parts("removed_candidates", pd.DataFrame(tables["removed"])),
        "lead_trails": write_in_parts("lead_trails", pd.DataFrame(tables["trails"], columns=list(trail.COLUMNS))),
        "metabolic_maps": write_in_parts("metabolic_maps", pd.DataFrame(tables["maps"], columns=list(trail_map.COLUMNS)), by="map"),
    }
    io.write_csv(folder / "other_published_records.csv", pd.DataFrame(tables["other"], columns=list(OTHER_COLUMNS)))
    io.write_csv(folder / "gene_summary.csv", pd.DataFrame(tables["summary"]))
    io.write_csv(folder / "tried_or_avoid.csv", pd.DataFrame(build_safeguards()))
    io.write_csv(folder / "rule_register.csv", pd.DataFrame(rules.register_rows()))
    io.write_csv(folder / "evidence_sources.csv", pd.read_csv(paths.CDG_EVIDENCE / "sources.csv", dtype=str, keep_default_na=False))
    card, kinds = build_method_tables()
    io.write_csv(folder / "method_report_card.csv", card)
    io.write_csv(folder / "kinds_of_lead.csv", kinds)

    rows = tables["drug"] + tables["nutrient"]
    leads = {(row["gene"], track, row["item"]) for track, found in (("drug", tables["drug"]), ("nutrient", tables["nutrient"])) for row in found if row["what_this_is"] == "lead"}
    traced = {(row["gene"], row["track"], row["item"]) for row in tables["trails"]}
    if leads != traced:
        raise trail.CannotTrace(f"{len(leads - traced)} leads of the tables have no trail and {len(traced - leads)} trails belong to no lead")
    return {
        "leads_with_a_trail": len(traced), "trail_steps": len(tables["trails"]), "maps": len({row["map"] for row in tables["maps"]}),
        "genes": len(tables["summary"]),
        "genes_with_anything": sum(1 for row in tables["summary"] if row["has_anything"] == "yes"),
        "drug_rows": len(tables["drug"]), "nutrient_rows": len(tables["nutrient"]), "other_published_records": len(tables["other"]), "removed_rows": len(tables["removed"]),
        "rows_shown_first": sum(1 for row in rows if row["shown_first"] == "yes"),
        "main_list_rows": sum(1 for row in rows if row["section"] == MAIN), "exploratory_rows": sum(1 for row in rows if row["section"] == EXPLORATORY),
        "tables": len(TABLES), "files_of_the_largest_table": len(parts["approved_drug_leads"]),
    }
