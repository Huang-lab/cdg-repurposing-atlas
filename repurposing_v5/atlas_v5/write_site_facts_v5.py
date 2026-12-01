#!/usr/bin/env python3
"""The facts of version 5 that the landing page and the progression page of the site folder are built from.

`site/build_site.py` merges one facts file per version with the templates of the two pages, so a new version adds its facts file and edits no older package
(for version 4 that file is `repurposing_v4/atlas_v4/site_facts_v4.json`).
This script writes `site_facts_v5.json` next to the tables it reads, and no number of either page is typed by hand: every figure below is counted or copied from
- the facts of the table builder (`atlas_facts_v5.json`) and the five public tables,
- the committed results of the registered test, of the side analyses and of the CDG literature test (`benchmark/results/model_scorecard_blocks_C_D_v5.csv`, `benchmark/results/side_analyses/`
  and `benchmark/results/cdg_literature/`),
- the public tables of version 4, for what the check of 30 Nov 2026 found there.
The only typed values are the dates of the two events that no file records (the check of version 4 and the release), the two counts of the identifiers that the known defects of version 4 state (item 40),
the level 0.05 of the exact test of the protocol (section 4.6) and the share 0.95 that the report of the CDG literature test uses to call a lead steady; each is marked, and a test of the public pages compares
the counts with that item and with the retired identifiers of the curation module of version 4, and the share and the genes that were harvested with the report.
A sentence of the pages that is true only if a figure has a certain kind of value (a test that was not passed, a hit count of zero) is guarded here: the build stops when the tables say otherwise.
Nothing here opens a label file of a test block: the numbers of block D come from the committed tables of the one-shot run and of the side analyses.

usage (repository root):
    repurposing_v5/.venv/bin/python -I repurposing_v5/atlas_v5/write_site_facts_v5.py            write atlas_v5/site_facts_v5.json
    repurposing_v5/.venv/bin/python -I repurposing_v5/atlas_v5/write_site_facts_v5.py --check    write nothing; exit 1 when the file differs from what the tables give

The bytes are deterministic (sorted keys, no time stamp apart from the build date of the tables), and every count is made from sorted data.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import math
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
V5 = HERE.parent
REPO = V5.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(V5 / "shared"))
import io_v5  # noqa: E402
import render_explorer_v5 as renderer  # noqa: E402  (the numbers of the protocol that the explorer quotes: the bar, the size of a test, the limits of the registered test)

OUT = HERE / "site_facts_v5.json"
ATLAS_FACTS = HERE / "atlas_facts_v5.json"
LISTS = HERE / "cdg_198_treatment_hypotheses_v5.csv"
AVOID = HERE / "cdg_198_tried_or_avoid_v5.csv"
GENES = HERE / "cdg_198_per_gene_summary_v5.csv"
SCORECARD = HERE / "cdg_v5_method_scorecard.csv"
RESULTS = V5 / "benchmark" / "results"
RUN_SCORECARD = RESULTS / "model_scorecard_blocks_C_D_v5.csv"
ONE_SHOT_MARKER = RESULTS / "BLOCK_D_SCORED_V5.json"
SIDE = RESULTS / "side_analyses"
LITERATURE = RESULTS / "cdg_literature"
V4_ATLAS = REPO / "repurposing_v4" / "atlas_v4"

# The two dates that no file records (typed on purpose, in the style of the audit log of the progression page).
CHECK_OF_VERSION_4 = "30 November 2026"     # the source check and the audit that led to version 5 (repurposing_v4/KNOWN_DEFECTS.md, items 40 to 45)
RELEASE = "1 December 2026"                 # the day on which version 5 became the latest version of the site

# What the pages say about the five PubMed identifiers of version 4: five of the seven shown for the hand-written leads pointed to papers about something else
# (repurposing_v4/KNOWN_DEFECTS.md, item 40). A test compares both numbers with that item and with the retired identifiers of the curation module of version 4.
WRONG_IDENTIFIERS_OF_VERSION_4 = 5
IDENTIFIERS_SHOWN_FOR_HAND_WRITTEN_LEADS = 7

EXACT_TEST_LEVEL = 0.05          # the level of the one-sided exact test of the family check (protocol section 4.6)
STEADY_SHARE = 0.95              # the report of the CDG literature test calls a shown lead steady when its best rule stays above the bar in at least this share of the resamples
MONTHS = ("January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November", "December")
# The plain words of the verdicts of the scorer (the explorer says the same in its own words); an unknown verdict stops the build, so no page shows a scorer word.
VERDICT_WORDS = {
    "validated": "Passed every check",
    "validated on the secondary endpoint (MRR against popularity)": "Passed on the secondary measure",
    "partly validated": "Partly passed",
    "not validated": "Did not pass",
    "inconclusive (power)": "Too few cases to judge",
}
TRACKS = ("drug", "nutrient")
GROUPS = ("1", "2", "3", "4")
BASIS_NAMES = {"graded literature": "graded_literature_only", "both": "graded_and_curated", "curated record of version 3": "curated_record_only"}

# The twelve treatments that the project curated as well supported (the strict positives of repurposing_v3/shared/truth_set.csv), in the names of the version 5 lists
# and of the version 4 tables. `tests/test_v5_tables.py` holds the first mapping and `tests/test_v5_documents.py` the second; a test of the public pages compares the figures with both.
CURATED_IN_V5 = {
    "T01": ("MPI", "MPI-CDG", "mannose"), "T02": ("PGM1", "PGM1-CDG", "D-galactose"), "T03": ("SLC35A2", "SLC35A2-CDG", "D-galactose"), "T04": ("SLC35C1", "SLC35C1-CDG", "L-fucose"),
    "T05": ("GFUS", "GFUS-CDG", "L-fucose"), "T06": ("SLC39A8", "SLC39A8-CDG", "manganese"), "T07": ("TMEM165", "TMEM165-CDG", "manganese plus D-galactose"),
    "T08": ("CAD", "CAD-CDG", "uridine"), "T09": ("G6PC3", "G6PC3-CDG", "empagliflozin"), "T10": ("SLC37A4", "SLC37A4-CDG(ar)", "empagliflozin"),
    "T11": ("PIGM", "PIGM-CDG", "sodium phenylbutyrate"), "T12": ("DHDDS", "DHDDS-CDG(ad)", "miglustat"),
}
CURATED_IN_V4 = {
    "T01": ("MPI", "mannose", "nutrient"), "T02": ("PGM1", "galactose", "nutrient"), "T03": ("SLC35A2", "galactose", "nutrient"), "T04": ("SLC35C1", "6-deoxy-L-galactose", "nutrient"),
    "T05": ("GFUS", "6-deoxy-L-galactose", "nutrient"), "T06": ("SLC39A8", "manganese", "nutrient"), "T07": ("TMEM165", "manganese", "nutrient"), "T08": ("CAD", "uridine", "nutrient"),
    "T09": ("G6PC3", "gliflozin", "drug"), "T10": ("SLC37A4", "gliflozin", "drug"), "T11": ("PIGM", "butyrate", "drug"), "T12": ("DHDDS", "miglustat", "drug"),
}
V4_NAME_MUST_MATCH_WHOLE = ("mannose", "6-deoxy-L-galactose", "uridine")
V4_STANDARD_SENTENCE = "Research hypothesis for bench testing only; never clinical advice."


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path: Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def long_date(utc: str) -> str:
    """"2026-11-30T22:13:55Z" as "30 November 2026" (month names are fixed here, so the text does not depend on the locale)."""
    day = dt.datetime.strptime(utc, "%Y-%m-%dT%H:%M:%SZ")
    return f"{day.day} {MONTHS[day.month - 1]} {day.year}"


def fraction(text: str) -> float | None:
    """A number of a table with four significant digits, so that a p value just below 0.0001 stays below it."""
    return float(f"{float(text):.4g}") if text not in ("", None) else None


def counted(facts: dict, key: str):
    """The value of a count of the facts of the table builder (each count there is a dictionary of its value and its limit)."""
    item = facts["counts"][key]
    return item["value"] if isinstance(item, dict) and "value" in item else item


def sorted_counts(values) -> dict:
    return {str(k): v for k, v in sorted(Counter(values).items())}


# ---------------------------------------------------------------------------------------------------------------------------------- the lists
def lists_facts(atlas: dict, lists: list[dict], genes: list[dict], avoid: list[dict]) -> dict:
    rows_by_group = counted(atlas, "rows_by_group")
    genes_by_group = counted(atlas, "genes_by_group")
    if {g: sum(1 for r in lists if r["group"] == g) for g in GROUPS} != rows_by_group:
        raise SystemExit("the facts of the table builder do not match the table of the lists: rebuild the tables first (build_atlas_v5.py)")
    if len(avoid) != counted(atlas, "avoid_rows") or len(genes) != counted(atlas, "genes"):
        raise SystemExit("the facts of the table builder do not match the tables of the avoid entries and of the genes: rebuild the tables first")
    group1 = [r for r in lists if r["group"] == "1"]
    basis = Counter(BASIS_NAMES[r["evidence_basis"]] for r in group1)
    cites = counted(atlas, "record_checks")
    reasons = counted(atlas, "avoid_rows_by_reason")
    return {
        "genes": counted(atlas, "genes"),
        "forms": counted(atlas, "forms"),
        "genes_with_two_forms": sum(1 for r in genes if ";" in r["disease_forms"]),
        "rows_by_group": rows_by_group,
        "rows_total": len(lists),
        "genes_by_group": genes_by_group,
        "genes_group2_only": counted(atlas, "genes_group2_without_group1"),
        "genes_without_group3": counted(atlas, "genes_without_group3"),
        "genes_without_any_row": counted(atlas, "genes_without_any_row"),
        "group1_by_level": sorted_counts(r["evidence_level"] for r in group1),
        "group1_by_design": sorted_counts(r["study_design"] for r in group1),
        "group1_by_basis": {key: basis.get(key, 0) for key in sorted(BASIS_NAMES.values())},
        "group1_safety_grades": counted(atlas, "safety_grades_by_group")["1"],
        "group3_donor_loading_rows": counted(atlas, "group3_donor_loading_rows"),
        "avoid_rows": counted(atlas, "avoid_rows"),
        "genes_with_avoid_rows": counted(atlas, "genes_with_avoid_rows"),
        "avoid_conflicts": reasons["conflicting evidence"],
        "avoid_by_reason": reasons,
        "sources_cited": counted(atlas, "sources_cited"),
        "sources_checked": cites["records_checked"],
        "sources_flagged": cites["records_flagged"],
        "table_rows": {key: counted(atlas, "rows_by_table")[name] for key, name in sorted(renderer.FILES.items())},
        "genes_by_status": counted(atlas, "genes_by_status"),
        "genes_with_stem_cell_transplantation": len({r["gene"] for r in group1 if r["intervention"].casefold() == "hematopoietic stem cell transplantation"}),
    }


def curated_twelve_in_v5(lists: list[dict]) -> dict:
    """Where the twelve curated treatments stand in the version 5 lists: the group and the place of each (a check that carries no weight as a test)."""
    found = {}
    for truth_id, (gene, form, name) in CURATED_IN_V5.items():
        part = [r for r in lists if r["gene"] == gene and r["disease_form"] == form and r["group"] in ("1", "2") and r["intervention"].casefold() == name.casefold()]
        found[truth_id] = (part[0]["group"], int(part[0]["rank_in_group"])) if part else None
    placed = [v for v in found.values() if v is not None]
    if len(placed) != len(CURATED_IN_V5):
        raise SystemExit("the progression page says that all twelve curated treatments are in group 1 or group 2 of version 5; the lists say otherwise, so the text of the page must be rewritten")
    return {
        "total": len(CURATED_IN_V5),
        "in_group_1_or_2": len(placed),
        "first_of_their_group": sum(1 for _, rank in placed if rank == 1),
        "first_in_group_1": sum(1 for group, rank in placed if rank == 1 and group == "1"),
        "first_in_group_2": sum(1 for group, rank in placed if rank == 1 and group == "2"),
        "worst_place": max((rank for _, rank in placed), default=0),
    }


# ---------------------------------------------------------------------------------------------------------------------------------- what the check of version 4 found
def curated_twelve_in_v4(drug: list[dict], nutrient: list[dict]) -> dict:
    tables = {"drug": (drug, "drug_name"), "nutrient": (nutrient, "nutrient_name")}
    ranks = []
    for gene, word, track in CURATED_IN_V4.values():
        rows, column = tables[track]
        part = [r for r in rows if r["gene"] == gene]
        if word in V4_NAME_MUST_MATCH_WHOLE:
            part = [r for r in part if r[column].casefold() == word.casefold()]
        else:
            part = [r for r in part if word.casefold() in r[column].casefold()]
        ranks.append(min(int(r["rank_within_gene"]) for r in part) if part else None)
    return {
        "total": len(ranks),
        "first_for_their_gene": sum(1 for r in ranks if r == 1),
        "in_the_first_three": sum(1 for r in ranks if r is not None and r <= 3),
        "not_in_the_tables": sum(1 for r in ranks if r is None),
    }


def place_of(rows: list[dict], gene: str, column: str, name: str) -> int | None:
    """The place (rank within the gene) of an item in a table of version 4, or None when the gene has no such item."""
    ranks = [int(r["rank_within_gene"]) for r in rows if r["gene"] == gene and r[column].casefold() == name.casefold()]
    return min(ranks) if ranks else None


def version_4_examples(nutrient: list[dict]) -> dict:
    """Three places that the progression page names; its sentences say that zinc stood above mannose for MPI and selenium above galactose for PGM1, so a change of the tables stops the build."""
    first = {gene: next(r["nutrient_name"] for r in nutrient if r["gene"] == gene and r["rank_within_gene"] == "1") for gene in ("MPI", "PGM1")}
    if first != {"MPI": "zinc atom", "PGM1": "selenium atom"}:
        raise SystemExit(f"the progression page says that zinc was the first nutrient lead of MPI and selenium that of PGM1 in version 4; the table says {first}")
    return {
        "mannose_place_for_mpi": place_of(nutrient, "MPI", "nutrient_name", "mannose"),
        "galactose_place_for_pgm1": place_of(nutrient, "PGM1", "nutrient_name", "galactose"),
        "uridine_place_for_cad": place_of(nutrient, "CAD", "nutrient_name", "uridine"),
    }


def version_4_facts(drug: list[dict], nutrient: list[dict], v4_site: dict) -> dict:
    from_paralog = sum(1 for r in drug if r["primary_engine"] == "paralog_tx_v4")
    first_manganese = {r["gene"] for r in nutrient if r["rank_within_gene"] == "1" and "manganese" in r["nutrient_name"].casefold()}
    acetate = {r["gene"] for r in drug if r["drug_name"].casefold() == "acetate"} | {r["gene"] for r in nutrient if r["nutrient_name"].casefold() == "acetate"}
    lithium = {r["gene"] for r in drug if "lithium" in r["drug_name"].casefold()}
    return {
        "drug_rows": len(drug),
        "drug_rows_from_the_paralog_method": from_paralog,
        "drug_rows_from_the_other_methods": len(drug) - from_paralog,
        "nutrient_rows": len(nutrient),
        "nutrient_rows_with_only_the_standard_sentence": sum(1 for r in nutrient if r["caveats"] == V4_STANDARD_SENTENCE),
        "genes_with_manganese_first": len(first_manganese),
        "genes_with_acetate_as_a_lead": len(acetate),
        "genes_with_lithium_as_a_lead": len(lithium),
        "genes_with_any_row": len({r["gene"] for r in drug} | {r["gene"] for r in nutrient}),
        "genes_with_a_stronger_drug_lead": v4_site["progression_payload"]["v4"]["genes_mech"],
        "wrong_identifiers": WRONG_IDENTIFIERS_OF_VERSION_4,
        "identifiers_shown_for_hand_written_leads": IDENTIFIERS_SHOWN_FOR_HAND_WRITTEN_LEADS,
        "curated_treatments": curated_twelve_in_v4(drug, nutrient),
        "examples": version_4_examples(nutrient),
    }


# ---------------------------------------------------------------------------------------------------------------------------------- the blind test and the other blocks
def scorecard_row(rows: list[dict], track: str, model: str, block: str) -> dict:
    found = [r for r in rows if r["track"] == track and r["model"] == model and r["block"] == block]
    if len(found) != 1:
        raise SystemExit(f"the scorecard must hold exactly one row for {track} {model} block {block} (it holds {len(found)})")
    return found[0]


def verdict_words(verdict: str) -> str:
    if verdict not in VERDICT_WORDS:
        raise SystemExit(f"the verdict of the blind test is '{verdict}', which the pages have no plain words for")
    return VERDICT_WORDS[verdict]


def power_words(power: str) -> str:
    """The size of a test in words, with the limits of the protocol (a low-power test has 20 to 39 covered treatments)."""
    p = renderer.PROTOCOL_FACTS
    words = {
        "confirmatory": f"Firm: at least {p['confirmatory_covered']} covered treatments in at least {p['confirmatory_clusters']} groups",
        "low power": f"Low power: {p['low_power_covered']} to {p['confirmatory_covered'] - 1} covered treatments",
        "inconclusive (power)": f"Too small: fewer than {p['low_power_covered']} covered treatments",
    }
    if power not in words:
        raise SystemExit(f"the size of the blind test is '{power}', which the pages have no words for")
    return words[power]


def blind_test_facts(public: list[dict], run: list[dict], findings: dict, cluster_rows: list[dict], paired: list[dict]) -> dict:
    out: dict = {}
    for track in TRACKS:
        blind = scorecard_row(public, track, "P1", "D")
        with_popularity = scorecard_row(public, track, "P2", "D")
        run_row = scorecard_row(run, track, "P1", "D")
        f = findings["tracks"][track]
        null = next(r for r in cluster_rows if r["track"] == track and r["model"] == "P1")
        if blind["registered_test_passed"] != "False" or "popularity table" not in run_row["registered_test_reasons"]:
            raise SystemExit("the pages say that the primary model did not pass the registered test and did not beat the table of well-known items: the tables say otherwise, so the text of the pages must be rewritten")
        if int(blind["covered"]) != f["covered"] or int(run_row["clusters"]) != f["clusters"] or int(null["clusters"]) != f["clusters"]:
            raise SystemExit("the committed scorecard and the side analyses disagree about the size of the blind test")
        pair = next(r for r in paired if r["track"] == track and r["version_5_model"] == "P1" and r["version_4_model"] == "V4_genespec")
        out[track] = {
            "covered": f["covered"],
            "groups_of_diseases": f["clusters"],
            "top_10_hits": int(blind["top10_hits"]),
            "mean_position": f["mean_position"],
            "mean_position_low": f["mean_position_low"],
            "mean_position_high": f["mean_position_high"],
            "mean_position_with_popularity_tie_break": round(float(with_popularity["mean_percentile_rank"]), 4),
            "verdict": blind["verdict"],
            "verdict_words": verdict_words(blind["verdict"]),
            "power": blind["power_class"],
            "power_words": power_words(blind["power_class"]),
            "registered_test_passed": False,
            "popularity_table_beaten": False,
            "shuffle_p": fraction(blind["gene_shuffle_p"]),
            "groups_counted_once_p": f["p_cluster"],
            "known_treatments_on_the_genes": f["known"],
            "known_treatments_listed_by_a_rule": f["listed"],
            "leads_listed": f["leads"],
            "leads_that_were_known_treatments": f["lead_hits"],
            "times_better_than_a_random_pick": round(f["lead_hits"] / f["leads"] / f["chance"]),
            "leads_above_the_bar": f["above_leads"],
            "leads_above_the_bar_that_were_known_treatments": f["above_hits"],
            "leads_shown_in_the_lists": f["shown_leads"],
            "leads_shown_that_were_known_treatments": f["shown_hits"],
            "version_4_difference": float(pair["mean_difference"]),
            "version_4_difference_low": float(pair["interval_low"]),
            "version_4_difference_high": float(pair["interval_high"]),
            "pairs_both_cover": int(pair["pairs_both_cover"]),
            "pairs_version_5_ranks_better": int(pair["pairs_version_5_ranks_better"]),
            "pairs_tied": int(pair["pairs_tied"]),
            "pairs_version_4_ranks_better": int(pair["pairs_version_4_ranks_better"]),
        }
    claims = {
        "the pages say that the shuffle test of the scorer gave p below 0.0001 on both tracks": all(out[t]["shuffle_p"] < 0.0001 for t in TRACKS),
        "the pages say that the leads that the lists show had no hit on either track": all(out[t]["leads_shown_that_were_known_treatments"] == 0 for t in TRACKS),
        "the pages say that the upper end of the interval of the average place on the drug track is above chance": out["drug"]["mean_position_high"] > 0.5,
        "the pages say that the primary model placed true treatments better with a popularity tie-break on the drug track": out["drug"]["mean_position_with_popularity_tie_break"] < out["drug"]["mean_position"],
        "the pages say that no family of rules left the main list": findings["families"]["leaving"] == 0,
        "the pages say that the drug track is a low-power test and the nutrient track is too small to judge": (out["drug"]["power"], out["nutrient"]["power"]) == ("low power", "inconclusive (power)"),
    }
    broken = sorted(sentence for sentence, holds in claims.items() if not holds)
    if broken:
        raise SystemExit("a fixed sentence of the pages is no longer true of the tables, so the text of the templates must be rewritten: " + "; ".join(broken))
    out["rules_that_leave_the_main_list"] = findings["families"]["leaving"]
    out["rule_families_judged"] = findings["families"]["judged"]
    out["pairs_needed_to_judge_a_family"] = findings["families"]["min_pairs"]
    out["pairs_without_a_hit_that_reject_the_bar"] = math.ceil(math.log(EXACT_TEST_LEVEL) / math.log(1 - renderer.PROTOCOL_FACTS["bar"]))     # an exact test at the level 0.05: (1 - bar) to the power n is below 0.05
    out["largest_family_pairs"] = findings["families"]["largest_pairs"]
    out["safety_order_share"] = {t: round(findings["safety"][t]["auc"], 4) for t in TRACKS}
    out["safety_order_low"] = {t: round(findings["safety"][t]["low"], 4) for t in TRACKS}
    out["safety_order_high"] = {t: round(findings["safety"][t]["high"], 4) for t in TRACKS}
    out["scored_on"] = long_date(read_json(ONE_SHOT_MARKER)["scored_utc"])
    p = renderer.PROTOCOL_FACTS
    out["registered_test"] = {"minimum_covered": p["registered_min_covered"], "shuffle_p_below": p["registered_shuffle_p"], "popularity_p_below": p["registered_popularity_p"],
                              "confirmatory_covered": p["confirmatory_covered"], "confirmatory_groups": p["confirmatory_clusters"], "low_power_covered": p["low_power_covered"]}
    return out


FAMILIES = ("supply", "reduce", "direct", "indirect")


def cdg_literature_facts() -> dict:
    """The CDG literature test and the retrodiction of the curated treatments (protocol section 8.3), counted from the tables of its report: a description and never a blind test."""
    findings = read_json(LITERATURE / "findings_cdg_v5.json")
    definitions = findings["definitions"]
    tested = {r["family"]: r for r in read_csv(LITERATURE / "family_test_v5.csv") if r["registered_family"] == "True"}
    if sorted(tested) != sorted(FAMILIES):
        raise SystemExit(f"the pages describe the families {sorted(FAMILIES)} of the CDG literature test; the table has {sorted(tested)}")
    families = {
        name: {"leads": int(r["leads"]), "leads_with_support": int(r["leads_with_evidence"]), "controls": int(r["controls"]), "controls_with_support": int(r["controls_with_evidence"]),
               "difference_of_shares": float(r["risk_difference"]), "p_one_sided": fraction(r["fisher_p_one_sided"]), "verdict": r["verdict"]}
        for name, r in sorted(tested.items())
    }
    retro = [r for r in read_csv(LITERATURE / "retrodiction_v5.csv") if r["positive_treatment"] == "True"]
    items: dict[tuple[str, str], list[dict]] = {}
    for r in retro:
        items.setdefault((r["truth_id"], r["item"]), []).append(r)
    in_a_library = [k for k, v in items.items() if any(r["covered_by_library"] == "True" for r in v)]
    leads = [k for k, v in items.items() if any(r["lead"] == "True" for r in v)]
    above = [k for k, v in items.items() if any(r["above_the_bar"] == "True" for r in v)]
    shown = [k for k, v in items.items() if any(r["shown"] == "True" for r in v)]
    donor_only = [k for k in shown if all(r["shown_through"] == "donor_loading" for r in items[k] if r["shown"] == "True")]
    mannose = [r for r in items[("T01", "D-mannose")] if r["lead"] == "True"]
    left_out = read_csv(LITERATURE / "retrodiction_leave_family_out_v5.csv")
    changed = [(r["truth_id"], r["item"]) for r in left_out if r["level"] == "pair" and r["changed"] == "True"]
    stability = [r for r in read_csv(LITERATURE / "lead_stability_v5.csv") if r["donor_loading"] == "False"]
    least = min(stability, key=lambda r: (float(r["share_best_rule_above_bar"]), r["gene"], r["item"]))
    claims = {
        "the pages say that no family of rules was confirmed": all(f["verdict"] == "not confirmed" for f in families.values()),
        "the pages say that the largest difference of the shares is far below the difference that confirms a family": max(f["difference_of_shares"] for f in families.values()) < definitions["minimum_risk_difference"] / 5,
        "the pages say that the lead for mannose on MPI is listed as glucose and that the display rule hides it as a generic metabolite": bool(mannose) and all(r["lead_name"] == "glucose" and r["generic_metabolite"] == "True" and r["shown"] == "False" for r in mannose),
        "the pages say that two items change their status when a family of treatments is left out of the training labels, mannose for MPI and galactose for PGM1": sorted(changed) == [("T01", "D-mannose"), ("T02", "D-galactose")],
        "the pages say that some of the shown leads of the curated treatments come from donor loading and one from a rule": (len(donor_only), len(shown) - len(donor_only)) == (2, 1),
    }
    broken = sorted(sentence for sentence, holds in claims.items() if not holds)
    if broken:
        raise SystemExit("a fixed sentence of the pages is no longer true of the tables of the CDG literature test, so the text of the templates must be rewritten: " + "; ".join(broken))
    return {
        "families": families,
        "significance_level": definitions["alpha"],
        "difference_that_confirms_a_family": definitions["minimum_risk_difference"],
        "largest_difference_of_the_shares": max(f["difference_of_shares"] for f in families.values()),
        "genes_harvested": definitions["harvested_genes"],
        "genes_without_any_record": definitions["cdg_genes"] - definitions["harvested_genes"],
        "retrodiction": {"items": len(items), "in_a_library": len(in_a_library), "leads": len(leads), "above_the_bar": len(above), "shown": len(shown), "shown_only_through_donor_loading": len(donor_only),
                         "shown_through_a_rule": len(shown) - len(donor_only), "items_that_change_when_a_family_is_left_out": len(changed)},
        "stability": {"shown_leads_with_a_rule_record": len(stability), "share_that_counts_as_steady": STEADY_SHARE, "steady": sum(1 for r in stability if float(r["share_best_rule_above_bar"]) >= STEADY_SHARE),
                      "least_steady_share": float(least["share_best_rule_above_bar"]), "least_steady_gene": least["gene"], "least_steady_item": least["item"].lower(), "resamples": int(least["draws"])},
    }


def block_c_facts(public: list[dict], run: list[dict]) -> dict:
    row = scorecard_row(public, "drug", "P1", "C")
    run_row = scorecard_row(run, "drug", "P1", "C")
    return {
        "covered": int(row["covered"]),
        "groups_of_diseases": int(run_row["clusters"]),
        "top_10_hits": int(row["top10_hits"]),
        "mean_position": round(float(row["mean_percentile_rank"]), 4),
        "verdict": row["verdict"],
        "role": row["block_role"],
    }


# ---------------------------------------------------------------------------------------------------------------------------------- the whole file
def build() -> dict:
    atlas = read_json(ATLAS_FACTS)
    lists, genes, avoid = read_csv(LISTS), read_csv(GENES), read_csv(AVOID)
    public, run = read_csv(SCORECARD), read_csv(RUN_SCORECARD)
    findings = read_json(SIDE / "findings_v5.json")
    cluster_rows, paired = read_csv(SIDE / "cluster_null_v5.csv"), read_csv(SIDE / "paired_vs_v4_v5.csv")
    drug_v4 = read_csv(V4_ATLAS / "cdg_198_approved_drug_hypotheses_v4.csv")
    nutrient_v4 = read_csv(V4_ATLAS / "cdg_198_clean_nutrient_hypotheses_v4.csv")
    v4_site = read_json(V4_ATLAS / "site_facts_v4.json")
    p = renderer.PROTOCOL_FACTS
    blind = blind_test_facts(public, run, findings, cluster_rows, paired)
    return {
        "version": "5",
        "built_utc": atlas["built_utc"],
        "dates": {"check_of_version_4": CHECK_OF_VERSION_4, "release": RELEASE, "blind_test_scored": blind["scored_on"]},
        "notices": {"non_commercial": atlas["non_commercial_notice"], "hypothesis": atlas["hypothesis_statement"]},
        "lists": lists_facts(atlas, lists, genes, avoid),
        "rule": {"bar": p["bar"], "tested_min_pairs": p["tested_min_pairs"], "tested_min_groups": p["tested_min_clusters"], "generic_breadth": p["generic_breadth"]},
        "blind_test": blind,
        "block_c": block_c_facts(public, run),
        "cdg_literature": cdg_literature_facts(),
        "curated_treatments_in_version_5": curated_twelve_in_v5(lists),
        "version_4": version_4_facts(drug_v4, nutrient_v4, v4_site),
        "gene_finder": [{"gene": r["gene"], "forms": r["disease_forms"].split(";")} for r in sorted(genes, key=lambda r: r["gene"])],
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true", help="write nothing; exit 1 when the file differs from what the tables give")
    args = ap.parse_args(argv)
    facts = build()
    text = json.dumps(facts, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    if args.check:
        same = OUT.exists() and OUT.read_text(encoding="utf-8") == text
        print("site_facts_v5.json is up to date" if same else "site_facts_v5.json differs from the tables: run write_site_facts_v5.py")
        return 0 if same else 1
    io_v5.write_json(OUT, facts)
    print(f"wrote {OUT.relative_to(REPO)} ({OUT.stat().st_size:,} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
