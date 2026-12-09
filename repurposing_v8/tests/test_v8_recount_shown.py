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


def recounted(recount, outputs=None, tables=None) -> tuple[list[str], int]:
    results = json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))
    bad = recount.Disagreements()
    recount.recount_shown(bad, results, outputs or paths.BENCHMARK_OUTPUTS, tables or paths.PUBLIC / "tables")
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
    """The three files of the score that the recount reads for the card, copied, so that a test can change the card and nothing else."""
    for name in ("results.json", "report_card.json", "scorecard.csv"):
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
