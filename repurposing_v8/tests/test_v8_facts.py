"""The facts: every number a page may show, counted once from the published tables and the report card.

Three things are checked. The counts agree with a second count made here from the tables with other code. Every headline figure carries the sentence that says what limits it.
And what is said about when and about whose work this uses comes from the records that say so (the freeze, the score and the manifest of the inputs), never from the release file, which is stale.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys

import pandas as pd
import pytest

from rp8 import paths
from rp8.pages import facts
from rp8.tables import build

needs_the_tables = pytest.mark.skipif(
    not (paths.PUBLIC / "tables" / "gene_summary.csv").is_file() or not paths.SCORED_MARKER.is_file() or not (paths.BENCHMARK_OUTPUTS / "report_card.json").is_file(),
    reason="the benchmark has not been scored and shown in this tree",
)


@pytest.fixture(scope="module")
def made():
    return facts.build()


def table(name: str) -> pd.DataFrame:
    return pd.concat([pd.read_csv(path, dtype=str, keep_default_na=False) for path in build.table_files(name)], ignore_index=True)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Dates
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_stamp_of_the_records_is_said_as_a_reader_says_a_date():
    assert facts.on("2026-12-09T01:46:03Z") == "9 December 2026"
    assert facts.on("2027-01-31T23:59:59Z") == "31 January 2027"
    assert facts.on("2026-03-05T00:00:00Z") == "5 March 2026"


@needs_the_tables
def test_the_dates_are_those_of_the_freeze_and_of_the_score_and_nothing_of_the_release_file_is_carried_but_its_name_its_version_and_its_terms(made):
    frozen = json.loads(paths.FREEZE_RECORD.read_text(encoding="utf-8"))
    scored = json.loads(paths.SCORED_MARKER.read_text(encoding="utf-8"))
    assert made["when"]["frozen"] == frozen["when"] and made["when"]["scored"] == scored["when"]
    assert made["when"]["frozen_on"] == facts.on(frozen["when"]) and made["when"]["scored_on"] == facts.on(scored["when"])
    assert made["when"]["frozen_at_commit"] == frozen["commit"][:7] and made["when"]["rows_scored"] == scored["rows_scored"]
    assert set(made["release"]) == {"name", "version", "terms"}, "the date and the status of the release file say 'in preparation', and are not for a page"
    stale = json.loads(paths.RELEASE.read_text(encoding="utf-8"))
    assert str(stale.get("date", "")) not in json.dumps(made), "the date of the release file is not on any page"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Counts
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_tables
def test_the_counts_of_genes_leads_and_records_agree_with_a_second_count_of_the_published_tables(made):
    summary, drugs, nutrients, others = table("gene_summary"), table("approved_drug_leads"), table("nutrient_leads"), table("other_published_records")
    assert made["genes"]["all"] == len(summary) == 198
    assert made["genes"]["with_anything"] == (summary["has_anything"] == "yes").sum() and made["genes"]["with_nothing"] == (summary["has_anything"] == "no").sum()
    assert made["genes"]["with_a_published_record"] == (summary["published_records"].astype(int) > 0).sum()
    assert made["genes"]["with_a_symptom_report"] == (summary["symptom_reports"].astype(int) > 0).sum()
    assert made["genes"]["with_a_drug_lead"] == (summary["drug_leads"].astype(int) > 0).sum() and made["genes"]["with_a_nutrient_lead"] == (summary["nutrient_leads"].astype(int) > 0).sum()
    leads = pd.concat([drugs[drugs["what_this_is"] == "lead"], nutrients[nutrients["what_this_is"] == "lead"]])
    assert made["leads"]["all"] == len(leads) == made["leads"]["drug"] + made["leads"]["nutrient"]
    assert made["leads"]["main_list"] + made["leads"]["exploratory"] == made["leads"]["all"]
    assert made["leads"]["main_list"] == (leads["section"] == "main list").sum() and made["leads"]["shown_first"] == (leads["shown_first"] == "yes").sum()
    assert made["leads"]["shown_first_by_method"] == leads[leads["shown_first"] == "yes"]["method"].value_counts().sort_index().to_dict()
    assert made["leads"]["all_by_method"] == leads["method"].value_counts().sort_index().to_dict()
    assert made["records"]["published"] == summary["published_records"].astype(int).sum() and made["records"]["symptom_reports"] == summary["symptom_reports"].astype(int).sum()
    assert made["records"]["rows_outside_the_lists"] == len(others)
    assert made["records"]["published_outside_the_lists"] + made["records"]["symptom_reports_outside_the_lists"] == len(others)
    assert made["leads"]["removed_by_a_rule"] == len(table("removed_candidates")) == summary["leads_removed_by_a_rule"].astype(int).sum()


@needs_the_tables
def test_a_published_record_without_a_source_is_counted_once_though_two_tables_may_show_it(made):
    rows = pd.concat([table("approved_drug_leads"), table("nutrient_leads")])
    rows = rows[rows["what_this_is"] != "lead"]
    own = table("other_published_records")
    keys = set(zip(rows["gene"], rows["name"], rows["why"], rows["records"])) | set(zip(own["gene"], own["name"], own["why"], own["records"]))
    assert made["records"]["without_a_source"] == sum(1 for *_rest, source in keys if source == build.NO_SOURCE) > 0


@needs_the_tables
def test_the_counts_of_the_safeguards_and_the_rules_agree_with_the_tables(made):
    avoid, register = table("tried_or_avoid"), table("rule_register")
    assert made["safeguards"]["pairs"] == len(avoid) and made["safeguards"]["genes"] == avoid["gene"].nunique()
    assert made["safeguards"]["a_method_could_have_proposed"] == (avoid["could_a_method_propose_it"] == "yes").sum()
    assert made["rules"]["all"] == len(register) == made["rules"]["that_remove"] + made["rules"]["that_lower"] + made["rules"]["that_mark"]
    assert made["rules"]["written_after_seeing_a_known_answer"] == (register["written_after_seeing_a_known_treatment"] == "yes").sum()
    removed = table("removed_candidates")
    taken = {rule: int(sum(1 for cell in removed["removed_by"] if rule in cell.split(";"))) for rule in made["rules"]["removals_by_rule"]}
    assert taken == made["rules"]["removals_by_rule"]


@needs_the_tables
def test_every_table_that_is_published_is_listed_once_with_its_rows(made):
    names = [entry["name"] for entry in made["tables"]]
    assert names == sorted(set(names)) and "other_published_records" in names
    for entry in made["tables"]:
        assert entry["rows"] == len(table(entry["name"])) and entry["files"]


@needs_the_tables
def test_the_methods_are_counted_from_the_report_card(made):
    cards = made["report"]["cards"]
    assert made["methods"]["all"] == len(cards) == 13
    assert made["methods"]["that_cannot_be_tested"] == sum(1 for card in cards if not card["can_be_tested"])
    assert made["methods"]["that_speak_for_no_cdg_gene"] == [card["method"] for card in cards if card["speaks_for_cdg_genes"] == 0]
    for family, by_track in made["methods"]["answers_to_question_one"].items():
        for track, counted in by_track.items():
            assert sum(counted.values()) == made["methods"]["all"] - made["methods"]["that_cannot_be_tested"], (family, track)


def test_the_standout_of_a_list_is_the_method_with_the_highest_lift_among_those_better_than_guessing_and_ties_go_to_the_name():
    def card(method: str, label: str, lift, testable: bool = True) -> dict:
        found = {"label": label, "lift": lift, "hits": 1, "leads": 2}
        return {"method": method, "can_be_tested": testable, "by_list": {family: {track: {"base_rate": found} for track in ("drug", "nutrient")} for family in ("first_look", "seen_before", "development")}}

    report = {"cards": [card("a", "better than guessing", 5.0), card("b", "better than guessing", 9.0), card("c", "not distinguishable from guessing", 99.0), card("d", "better than guessing", 80.0, testable=False)]}
    standing = facts._standing(report)
    assert standing["first_look"]["drug"]["method"] == "b", "a method that is not better than guessing, or cannot be tested, is never the standout, whatever its lift"
    tied = {"cards": [card("a", "better than guessing", 7.0), card("z", "better than guessing", 7.0)]}
    assert facts._standing(tied)["first_look"]["drug"]["method"] == "z"
    assert facts._standing({"cards": [card("c", "too few to tell", None)]})["first_look"]["drug"] is None


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What is said beside each figure
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_tables
def test_every_headline_figure_carries_the_sentence_that_says_what_limits_it(made):
    for part in ("genes", "records", "leads", "methods", "safeguards", "rules", "benchmark"):
        assert len(made[part]["limit"]) > 40, part
    for sentence in facts.LIMITS.values():
        assert sentence.endswith(".") and "\u2014" not in sentence and not re.search(r"\d", sentence), "a limit is a sentence of words: the figure it limits is beside it, never typed in it"


@needs_the_tables
def test_the_headline_of_each_list_says_whether_it_is_large_enough_and_only_the_first_look_can_be_called_blind(made):
    for family, by_track in made["benchmark"]["headline"].items():
        for track, found in by_track.items():
            floor = found["floor"]
            assert floor["large_enough"] == (found["genes"] >= floor["needs_genes"] and found["groups"] >= floor["needs_groups"]), (family, track)
            assert found["can_be_called_blind"] == (family == "first_look" and floor["large_enough"]), (family, track)
            assert found["blind"] and found["what_guessing_means"]
            assert found["together"]["leads"] >= found["together"]["hits"] >= 0
    assert made["benchmark"]["headline"]["first_look"]["drug"]["can_be_called_blind"] and not made["benchmark"]["headline"]["first_look"]["nutrient"]["can_be_called_blind"]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Whose work this uses
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_tables
def test_the_acknowledgement_the_human_phenotype_ontology_asks_for_is_put_together_from_the_release_the_manifest_records(made):
    hpo = made["credits"]["hpo"]
    manifest = json.loads(paths.INPUTS_MANIFEST.read_text(encoding="utf-8"))
    releases = {re.search(r"release (v\d{4}-\d{2}-\d{2})", record["origin"]["release"]).group(1) for record in manifest["files"] if "Human Phenotype Ontology" in record["origin"].get("release", "")}
    assert releases == {hpo["release"]} == {"v2026-09-01"}
    assert hpo["statement"] == "This product uses the Human Phenotype Ontology (release v2026-09-01). Find out more at http://www.human-phenotype-ontology.org"
    readme = (paths.PACKAGE / "README.md").read_text(encoding="utf-8")
    assert hpo["citation"] in readme and "https://hpo.jax.org/app/license" in readme, "the README and the pages ask the same of a reader"
    assert hpo["address"] in hpo["statement"] and hpo["licence_page"] == "https://hpo.jax.org/app/license"


@needs_the_tables
def test_the_licences_that_ask_for_attribution_are_the_ones_the_manifest_records(made):
    assert "CC BY-SA 4.0" in made["credits"]["drugcentral"]["licence"] and "same licence" in made["credits"]["drugcentral"]["licence"]
    for key in ("medic", "orphanet", "mondo"):
        assert "CC BY 4.0" in made["credits"][key]["licence"], key
    assert "EMA" in made["credits"]["medic"]["licence"] and "Every Cure" in made["credits"]["medic"]["licence"]
    for key in ("hpo", "drugcentral", "medic", "orphanet", "mondo", "hgnc"):
        assert made["credits"][key]["release"] and made["credits"][key]["retrieved"] == "2026-12-08", key
    names = [entry["source"] for entry in made["credits"]["also_read"]]
    assert names == sorted(names) and len(names) == len(set(names)) and "ChEMBL" in names and "STRING" in names
    assert not any(name.startswith(facts.ALREADY_CREDITED) for name in names), "a source that is credited by licence is not listed twice"


def a_record(path: str, source: str, licence: str = "CC BY 4.0", release: str = "A 1.0", retrieved: str = "2026-12-08") -> dict:
    return {"path": path, "upstream": {"source": source}, "origin": {"release": release, "licence": licence, "retrieved": retrieved}}


def test_a_credited_source_is_found_by_its_name_and_its_fullest_licence_statement_is_the_one_shown():
    manifest = {"files": [
        a_record("x/notice.md", "Alpha, as mirrored", licence="CC BY 4.0 (https://example.org/by)"),
        a_record("x/data.csv", "Alpha, as mirrored", licence="CC BY 4.0 (https://example.org/by) for the release, with attribution for Beta"),
        a_record("y/other.csv", "Gamma"),
        {"path": "z/unlicensed.csv", "upstream": {"source": "Alpha, as mirrored"}, "origin": {"release": "", "retrieved": None}},
    ]}
    chosen = facts._credited_record(manifest, "Alpha")
    assert chosen["path"] == "x/data.csv", "the fullest statement is shown, and a file with no licence is never the one"
    assert facts._credited_record(manifest, "Gamma")["path"] == "y/other.csv"


def test_a_credited_source_whose_files_disagree_cannot_be_credited_because_a_page_could_not_say_which_it_shows():
    with pytest.raises(ValueError, match="do not agree"):
        facts._credited_record({"files": [a_record("a", "Alpha"), a_record("b", "Alpha", release="A 2.0")]}, "Alpha")
    with pytest.raises(ValueError, match="do not agree"):
        facts._credited_record({"files": [a_record("a", "Alpha"), a_record("b", "Alpha", retrieved="2026-12-09")]}, "Alpha")
    with pytest.raises(ValueError, match="does not begin with"):
        facts._credited_record({"files": [a_record("a", "Alpha", licence="CC BY 4.0"), a_record("b", "Alpha", licence="CC BY-SA 4.0 and more words")]}, "Alpha")
    with pytest.raises(ValueError, match="no licensed file"):
        facts._credited_record({"files": [a_record("a", "Alpha")]}, "Beta")


def test_every_credited_source_is_found_in_the_real_manifest_and_names_no_folder_of_the_inputs():
    manifest = json.loads(paths.INPUTS_MANIFEST.read_text(encoding="utf-8"))
    for key, name in facts.CREDITED:
        record = facts._credited_record(manifest, name)
        assert record["upstream"]["source"].startswith(name), key
    assert all("/" not in name for _key, name in facts.CREDITED), "a source is named, and no file of the inputs is"


@needs_the_tables
def test_the_few_constants_a_slide_for_experts_gives_are_the_ones_the_arithmetic_has_and_the_protocol_states(made):
    constants = made["benchmark"]["constants"]
    protocol = " ".join((paths.PACKAGE / "PROTOCOL.md").read_text(encoding="utf-8").split())
    assert f"fewer than {constants['enough_leads']} leads, or from fewer than {constants['enough_groups']} disease groups" in protocol
    assert f"{constants['draws']:,} draws, seed {constants['seed']}" in protocol
    assert f"{constants['power_percent']}% power" in protocol
    assert constants["range_percent"] == 95 and "2.5th and 97.5th" in protocol, "the range is the middle 95% of the draws, cut at the 2.5th and the 97.5th"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The file
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_tables
def test_the_file_of_facts_is_what_the_builder_gives_now(made):
    assert json.loads(paths.FACTS_FILE.read_text(encoding="utf-8")) == json.loads(json.dumps(made)), "the facts were not rebuilt after the tables or the card changed"


@needs_the_tables
def test_the_facts_are_the_same_whatever_the_hash_seed():
    program = (
        "import hashlib, json, sys; sys.path.insert(0, 'repurposing_v8'); from rp8.pages import facts;"
        "print(list({'alpha', 'beta', 'gamma', 'delta', 'epsilon', 'zeta', 'eta', 'theta', 'iota', 'kappa'}));"
        "print(hashlib.sha256(json.dumps(facts.build(), sort_keys=True).encode()).hexdigest())"
    )
    seen = {}
    for seed in ("0", "1"):
        done = subprocess.run([sys.executable, "-c", program], capture_output=True, text=True, env={**os.environ, "PYTHONHASHSEED": seed}, cwd=paths.PACKAGE.parent)
        assert done.returncode == 0, done.stderr[-2000:]
        seen[seed] = done.stdout.splitlines()
    assert seen["0"][0] != seen["1"][0], "the two processes ran with the same hash seed, so agreeing proves nothing"
    assert seen["0"][1] == seen["1"][1], "the facts depend on the hash seed"
