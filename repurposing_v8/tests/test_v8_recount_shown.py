"""The independent recount of what is shown: every figure of the report card and of the published tables is a figure of the score, and the figure beside a lead is the one its definition chooses.

`scripts/recount_rates.py shown` reads the score and the published files and shares no code with the package. A check that has only ever been seen to agree has not been seen to check, so this file does
both: it requires every figure of the real report card and tables to agree, and then changes one figure at a time, in each of the places a figure is shown, and requires the recount to say so.
It also holds the two implementations of the choice of the list a figure is read from to each other on every pattern of figures that decides it, which is the one rule that a page and its recount could
otherwise each get wrong in the same way.
"""
from __future__ import annotations

import itertools
import json
import shutil

import pytest

from rp8 import paths
from rp8.benchmark import report_card

needs_everything = pytest.mark.skipif(
    not paths.SCORED_MARKER.is_file() or not (paths.PUBLIC / "tables" / "kinds_of_lead.csv").is_file() or not (paths.BENCHMARK_OUTPUTS / "report_card.json").is_file(),
    reason="the benchmark has not been scored and shown in this tree",
)


def recounted(recount, outputs=None, tables=None, ranking=None, results=None) -> tuple[list[str], int]:
    results = results or json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))
    bad = recount.Disagreements()
    recount.recount_shown(bad, results, outputs or paths.BENCHMARK_OUTPUTS, tables or paths.PUBLIC / "tables", ranking or paths.RANK_OUTPUTS)
    return bad.found, bad.compared


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The choice, in both implementations
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_package_and_the_recount_choose_the_same_list_on_every_pattern_of_figures_that_decides_it(recount):
    """Whether each list has enough leads to be told, how many leads each holds, and whether the first look is large enough to be called blind: 432 patterns, and both must choose alike in each."""
    patterns = list(itertools.product((False, True), (0, 3, 25)))
    seen = 0
    for first, seen_before, development in itertools.product(patterns, repeat=3):
        for blind in (False, True):
            by_family = {
                family: {"enough_to_tell": enough, "leads": leads, "hits": 0, "label": "better than guessing" if enough else "too few to tell"}
                for family, (enough, leads) in zip(("first_look", "seen_before", "development"), (first, seen_before, development))
            }
            flags = {"first_look": blind, "seen_before": False, "development": False}
            mine = report_card.headline(by_family, flags)
            theirs = recount.chosen(by_family, flags)
            assert (mine["family"], mine["counted_on"], mine["figures"]) == theirs, (by_family, flags)
            seen += 1
    assert seen == 432


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The real report card and tables
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_everything
def test_every_figure_shown_agrees_with_the_score(recount):
    found, compared = recounted(recount)
    assert found == [] and compared > 100_000


def tamper(monkeypatch, recount, table: str, change) -> None:
    """Have the recount read one published table with one change made to it, and no other. `change` is given a copy of the table and returns the table to be read."""
    original = recount.read_published

    def changed(folder, name):
        frame = original(folder, name)
        return change(frame.copy()) if name == table else frame

    monkeypatch.setattr(recount, "read_published", changed)


def first_lead(frame):
    return frame.index[frame["what_this_is"] == "lead"][0]


@needs_everything
def test_a_figure_beside_a_lead_that_was_changed_is_found(recount, monkeypatch):
    def lift(frame):
        place = frame.index[(frame["what_this_is"] == "lead") & (frame["lift"] != "too few to tell")][0]
        frame.loc[place, "lift"] = "999.5"
        return frame

    tamper(monkeypatch, recount, "nutrient_leads", lift)
    found, _ = recounted(recount)
    assert len(found) == 1 and "lift" in found[0] and "999.5" in found[0]


@needs_everything
@pytest.mark.parametrize("column, value", [("figure_from", "first look"), ("figure_is_blind", "yes"), ("leads_judged", "1"), ("of_those_known_treatments", "999"), ("question_one", "worse than guessing"), ("base_rate", "0.5")])
def test_every_column_that_says_what_a_lead_is_worth_is_held_to_the_score(recount, monkeypatch, column, value):
    def change(frame):
        place = first_lead(frame)
        assert frame.loc[place, column] != value, "the change has to be a change"
        frame.loc[place, column] = value
        return frame

    tamper(monkeypatch, recount, "approved_drug_leads", change)
    found, _ = recounted(recount)
    assert found and column in found[0], found[:3]


@needs_everything
@pytest.mark.parametrize("table", ["approved_drug_leads", "nutrient_leads"])
@pytest.mark.parametrize("was, becomes", [("yes", "no"), ("no", "yes")])
def test_the_overlap_flag_beside_a_lead_is_held_to_the_score_and_not_to_the_package_alone(recount, monkeypatch, table, was, becomes):
    """A lead whose method reads a source of the answers says yes and one whose method does not says no, and a change either way is found: the column is derived from the score's own flags for the method, with the counts of each flag made again."""
    def change(frame):
        rows = frame.index[(frame["what_this_is"] == "lead") & (frame["possible_overlap"] == was)]
        assert len(rows), f"no lead of {table} says {was}, so this case would check nothing"
        frame.loc[rows[0], "possible_overlap"] = becomes
        return frame

    tamper(monkeypatch, recount, table, change)
    found, _ = recounted(recount)
    assert len(found) == 1 and "possible_overlap" in found[0], found[:3]


@needs_everything
def test_a_lead_that_has_no_list_to_be_counted_on_says_not_applicable_in_the_recount_as_in_the_table(recount, monkeypatch):
    """Where the figure of a kind was counted on no list, there is nothing for its method to overlap, and the recount says so in the table's own words."""
    def change(frame):
        rows = frame.index[(frame["what_this_is"] == "lead") & (frame["figure_from"] != "no lead of this kind was shown for a test gene")]
        assert len(rows), "no lead was counted on a list, so this case would check nothing"
        frame.loc[rows[0], "possible_overlap"] = "not applicable"
        return frame

    tamper(monkeypatch, recount, "approved_drug_leads", change)
    found, _ = recounted(recount)
    assert len(found) == 1 and "possible_overlap" in found[0], "a lead that was counted on a list is never not applicable"


@needs_everything
def test_a_list_and_track_for_which_the_score_holds_no_flags_is_said_once_and_not_for_every_lead_counted_on_it(recount):
    """Thousands of leads are counted on one list, so the cause of a missing block is one line, and not a line for each of them that hides it."""
    results = json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))
    del results["lists"]["first_look"]["tracks"]["drug"]["ancestry"]
    found, _ = recounted(recount, results=results)
    assert len(found) == 1 and "first_look drug" in found[0] and "flags" in found[0], found[:3]


@needs_everything
def test_a_method_the_score_holds_no_flags_for_is_found_on_the_lead_of_that_method_only(recount):
    results = json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))
    del results["lists"]["first_look"]["tracks"]["drug"]["ancestry"]["matrix"]
    found, _ = recounted(recount, results=results)
    assert found and all("matrix" in line and "first_look" in line for line in found), found[:3]


@needs_everything
def test_a_lead_given_the_figure_of_another_kind_is_found(recount, monkeypatch):
    """A lead whose kind was changed in the table keeps its old figure, and the figure of the kind it now says it is differs."""
    def change(frame):
        leads = frame[(frame["what_this_is"] == "lead") & (frame["method"] == "transcription")]
        frame.loc[leads.index[0], "method"] = "supply"
        frame.loc[leads.index[0], "kind_of_lead"] = "S1"
        return frame

    tamper(monkeypatch, recount, "approved_drug_leads", change)
    found, _ = recounted(recount)
    assert found, "the figure beside a lead is the figure of its kind"


@needs_everything
def test_a_row_of_the_table_of_kinds_that_was_changed_is_found(recount, monkeypatch):
    def change(frame):
        frame.loc[frame.index[frame["leads"] != "0"][0], "known_treatments"] = "9999"
        return frame

    tamper(monkeypatch, recount, "kinds_of_lead", change)
    found, _ = recounted(recount)
    assert len(found) == 1 and "known_treatments" in found[0]


@needs_everything
def test_a_row_of_the_table_of_methods_that_was_changed_or_left_out_is_found(recount, monkeypatch):
    tamper(monkeypatch, recount, "method_report_card", lambda frame: frame.assign(slot_swap_net="1"))
    assert recounted(recount)[0]
    monkeypatch.undo()
    tamper(monkeypatch, recount, "method_report_card", lambda frame: frame.drop(frame.index[-1]))
    found, _ = recounted(recount)
    assert any("rows" in line for line in found)


@pytest.fixture
def card_folder(tmp_path):
    """The files of the score that the recount reads for the card, copied, so that a test can change the card and nothing else."""
    for name in ("results.json", "report_card.json", "scorecard.csv", "kinds_order.json"):
        shutil.copy(paths.BENCHMARK_OUTPUTS / name, tmp_path / name)
    return tmp_path


@needs_everything
def test_a_figure_of_the_report_card_that_was_changed_is_found(recount, card_folder):
    card = json.loads((card_folder / "report_card.json").read_text(encoding="utf-8"))
    method = next(entry for entry in card["cards"] if entry["method"] == "target")
    method["by_list"]["first_look"]["drug"]["base_rate"]["hits"] += 1
    kind = method["kinds_of_lead"][0]
    kind["by_list"]["seen_before"]["nutrient"]["leads"] += 1
    (card_folder / "report_card.json").write_text(json.dumps(card), encoding="utf-8")
    found, _ = recounted(recount, outputs=card_folder)
    assert len(found) == 2 and any("target first_look drug base_rate" in line for line in found) and any("seen_before nutrient" in line for line in found)


@needs_everything
def test_the_same_files_unchanged_are_not_found_different(recount, card_folder):
    assert recounted(recount, outputs=card_folder)[0] == []


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the card must hold, and not only what it holds
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def changed_card(card_folder, change) -> None:
    """Write the card with one change made to it. `change` is given the card as it was read and changes it in place."""
    card = json.loads((card_folder / "report_card.json").read_text(encoding="utf-8"))
    change(card)
    (card_folder / "report_card.json").write_text(json.dumps(card), encoding="utf-8")


def card_of(card: dict, method: str) -> dict:
    return next(entry for entry in card["cards"] if entry["method"] == method)


@needs_everything
def test_a_method_that_is_missing_from_the_card_is_found_though_nothing_in_it_disagrees(recount, card_folder):
    changed_card(card_folder, lambda card: card["cards"].remove(card_of(card, "target")))
    found, _ = recounted(recount, outputs=card_folder)
    assert found and any("methods" in line and "target" in line for line in found), found[:3]


@needs_everything
def test_a_kind_of_lead_that_is_missing_from_the_card_of_its_method_is_found(recount, card_folder):
    changed_card(card_folder, lambda card: card_of(card, "target")["kinds_of_lead"].pop())
    found, _ = recounted(recount, outputs=card_folder)
    assert found and any("kinds of lead" in line for line in found), found[:3]


@needs_everything
def test_a_headline_of_the_card_that_names_another_list_or_other_figures_is_found(recount, card_folder):
    def change(card):
        method = card_of(card, "target")
        method["headline"]["drug"]["counted_on"] = "development"
        method["kinds_of_lead"][0]["headline"]["nutrient"]["figures"]["hits"] += 1
    changed_card(card_folder, change)
    found, _ = recounted(recount, outputs=card_folder)
    assert len(found) == 2 and any("target headline drug" in line for line in found) and any("headline nutrient" in line for line in found), found


@needs_everything
def test_the_check_on_the_published_records_of_cdg_is_held_to_the_score(recount, card_folder):
    def change(card):
        method = card_of(card, "matrix")
        method["cdg_check"]["drug"]["genes_with_one_in_the_first_ten"] += 3
        method["cdg_check"]["nutrient"]["label"] = "Blind."
    changed_card(card_folder, change)
    found, _ = recounted(recount, outputs=card_folder)
    assert len(found) == 2 and any("cdg_check drug genes_with_one_in_the_first_ten" in line for line in found) and any("cdg_check nutrient label" in line for line in found), found


@needs_everything
def test_the_section_and_the_place_of_a_kind_and_the_flag_of_its_method_are_held_to_the_fixed_order(recount, card_folder):
    def change(card):
        method = card_of(card, "transcription")
        kind = method["kinds_of_lead"][0]
        kind["section"]["drug"] = "main list" if kind["section"]["drug"] == "exploratory" else "exploratory"
        kind["place"]["nutrient"] += 1
        method["has_a_main_kind"]["drug"] = not method["has_a_main_kind"]["drug"]
    changed_card(card_folder, change)
    found, _ = recounted(recount, outputs=card_folder)
    assert any("section" in line for line in found) and any("place" in line for line in found) and any("has_a_main_kind" in line for line in found), found


@needs_everything
def test_the_genes_a_method_speaks_for_are_held_to_the_ranking_the_card_says_it_is_counted_from(recount, card_folder):
    shutil.copy(paths.RANK_OUTPUTS / "summary.json", card_folder / "summary.json")
    changed_card(card_folder, lambda card: card_of(card, "matrix").update(speaks_for_cdg_genes=card_of(card, "matrix")["speaks_for_cdg_genes"] + 1))
    found, _ = recounted(recount, outputs=card_folder, ranking=card_folder)
    assert len(found) == 1 and "speaks_for_cdg_genes" in found[0], found


@needs_everything
def test_a_row_of_the_table_of_kinds_for_a_kind_the_score_does_not_have_is_reported_and_does_not_stop_the_recount(recount, monkeypatch):
    tamper(monkeypatch, recount, "kinds_of_lead", lambda frame: frame.assign(kind=["not/aKind"] + list(frame["kind"][1:])))
    found, _ = recounted(recount)
    assert any("not/aKind" in line for line in found), "the row is reported by name"
    assert any("kinds_of_lead" in line and "missing" in line for line in found), "and so is the kind that now has no row"


@needs_everything
def test_a_table_of_kinds_that_repeats_one_row_and_leaves_out_another_is_not_passed_for_having_the_right_number_of_rows(recount, monkeypatch):
    tamper(monkeypatch, recount, "kinds_of_lead", lambda frame: frame.assign(**{column: list(frame[column][:1]) + list(frame[column][:1]) + list(frame[column][2:]) for column in frame.columns}))
    found, _ = recounted(recount)
    assert found and any("twice" in line or "missing" in line for line in found), found[:3]


@needs_everything
def test_a_lead_of_a_kind_the_score_does_not_have_is_reported_and_does_not_stop_the_recount(recount, monkeypatch):
    def change(frame):
        place = first_lead(frame)
        frame.loc[place, "kind_of_lead"] = "ZZ"
        return frame

    tamper(monkeypatch, recount, "approved_drug_leads", change)
    found, _ = recounted(recount)
    assert any("supply/ZZ" in line or "/ZZ" in line for line in found), found[:3]
