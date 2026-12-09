"""The published tables: their order, what is shown first and what is not, the figure beside each lead, and the way a table too large for one file is cut.

The rules of the order are checked on a world small enough to work out on paper: made-up nominations of real catalogue items, a made-up fixed order of the kinds of lead, and made-up figures for each kind.
The real tables are checked against the report card and against the builder itself, because a table that is not what the builder writes now is a table that somebody edited or that was left behind.
"""
from __future__ import annotations

import csv
import os
import re
import subprocess
import sys
from collections import Counter

import pandas as pd
import pytest

from rp8 import io, library, order, paths
from rp8.benchmark import report_card
from rp8.candidates import Candidate, Nomination
from rp8.tables import build

DRUG, NUTRIENT = library.DRUG, library.NUTRIENT
ITEMS = sorted(library.items(DRUG))[:30]
SECTIONS = (build.PUBLISHED, build.MAIN, build.SYMPTOM, build.EXPLORATORY)


def figure(leads: int, hits: int, label: str) -> dict:
    told = label in ("better than guessing", "not distinguishable from guessing", "worse than guessing")
    return {"leads": leads, "hits": hits, "groups": 9, "enough_to_tell": told, "label": label, "rate": hits / leads if told else None, "low": 0.1, "high": 0.9, "chance_rate": 0.001, "lift": 50.0, "lift_low": 5.0, "lift_high": 90.0}


def a_kind(first=None, seen=None, development=None, blind: bool = True) -> dict:
    """What the report card holds for a kind, with the figures on each list made up and the choice of the figure to read made by the report card's own function."""
    by_list = {"first_look": first or figure(3, 0, "too few to tell"), "seen_before": seen or figure(2, 0, "too few to tell"), "development": development or figure(1, 0, "too few to tell")}
    chosen = report_card.headline(by_list, {"first_look": blind, "seen_before": False, "development": False})
    return {"headline": {"drug": chosen, "nutrient": chosen}}


STATUSES = {"first_look": "first look", "seen_before": "seen before", "development": "used to build the methods"}
KINDS = {
    "supply/S1": a_kind(first=figure(40, 4, "better than guessing")),
    "borrowed/R2": a_kind(seen=figure(60, 6, "not distinguishable from guessing")),
    "transcription/T2": a_kind(development=figure(900, 9, "worse than guessing")),
    "bypass/B1": a_kind(),
}


def nominated(item: str, kind: str, strength: float = 1.0, *, track: str = DRUG, because: str = "a reason that can be checked", lowered: tuple = ()) -> Nomination:
    method, _, grade = kind.partition("/")
    return Nomination(Candidate(gene="TOYGENE", track=track, item=item, method=method, grade=grade, because=because, strength=strength), grade, lowered_because=list(lowered))


@pytest.fixture
def fixed_order(monkeypatch, tmp_path):
    """A fixed order of the kinds of lead on which supply/S1 and borrowed/R2 are on the main list and every other kind is exploratory, in the order the file gives."""
    path = tmp_path / "kinds_order.json"
    path.write_text('{"order": {"drug": ["supply/S1", "borrowed/R2", "bypass/B1", "transcription/T2"], "nutrient": ["supply/S1", "borrowed/R2", "bypass/B1", "transcription/T2"]},'
                    ' "exploratory": {"drug": ["bypass/B1", "transcription/T2"], "nutrient": ["bypass/B1", "transcription/T2"]}}', encoding="utf-8")
    monkeypatch.setattr(paths, "KINDS_ORDER", path)
    order.reload()
    yield
    order.reload()


def an_entry(item: str, what: str = "something somebody saw") -> dict:
    return {"intervention": f"as written {item}", "item": item, "kind": "approved drug", "what_was_seen": what, "how_strong": "E3", "study": "a case series", "form": "TOY-CDG", "records": "PMID:1", "quote": "it helped"}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What is said beside a lead
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_how_common_a_treatment_is_is_said_in_the_tiers_the_scorer_uses():
    assert build.how_common(0) == "no disease group in the lists"
    assert [build.how_common(n) for n in (1, 2, 3, 4, 12)] == ["one", "two or three", "two or three", "four or more", "four or more"]


def test_popularity_is_the_scorers_own_count_over_the_known_treatments_of_the_three_families_and_nothing_else(monkeypatch, tmp_path):
    rows = [
        ("development", "drug", "A", "known_treatment", 3), ("seen_before", "drug", "A", "known_treatment", 5), ("first_look", "drug", "A", "known_treatment", 4),
        ("cdg_published", "drug", "A", "known_treatment", 9),            # the published records of CDG are counted over the development list only, so they say nothing about how common the item is
        ("seen_before", "drug", "B", "harmful_or_failed", 0), ("seen_before", "drug", "C", "symptom_relief", 2),
        ("development", "nutrient", "A", "known_treatment", 2),
    ]
    frame = pd.DataFrame([{"block": "x", "gene": "G", "group": "g", "track": t, "item": i, "says": s, "strength": "", "shared": 0, "groups_using_it": n, "tier": "", "resource": "", "family": f} for f, t, i, s, n in rows])
    monkeypatch.setattr(paths, "OUTPUTS", tmp_path)
    monkeypatch.setattr(paths, "BENCHMARK_OUTPUTS", tmp_path)
    io.write_csv(tmp_path / "test_answers.csv.gz", frame)
    assert build.popularity() == {("drug", "A"): 5, ("nutrient", "A"): 2}


def test_the_figure_beside_a_lead_is_the_headline_of_its_kind_and_says_which_list_it_is_counted_on():
    columns = build._figure(KINDS["supply/S1"]["headline"]["drug"], STATUSES)
    assert (columns["figure_from"], columns["figure_is_blind"], columns["leads_judged"], columns["of_those_known_treatments"]) == ("first look", "yes", 40, 4)
    assert (columns["base_rate"], columns["range_low"], columns["range_high"], columns["lift"], columns["question_one"]) == (0.1, 0.1, 0.9, 50.0, "better than guessing")
    older = build._figure(KINDS["borrowed/R2"]["headline"]["drug"], STATUSES)
    assert (older["figure_from"], older["figure_is_blind"], older["leads_judged"], older["question_one"]) == ("seen before", "no", 60, "not distinguishable from guessing"), "an old list is an upper limit, so it is never blind"


def test_a_kind_that_cannot_be_told_says_so_in_every_cell_and_still_shows_its_counts():
    columns = build._figure(KINDS["bypass/B1"]["headline"]["drug"], STATUSES)
    assert columns["figure_from"] == "first look" and columns["leads_judged"] == 3 and columns["figure_is_blind"] == "no"
    for name in ("base_rate", "range_low", "range_high", "chance_rate", "lift", "lift_low", "lift_high", "question_one"):
        assert columns[name] == build.TOO_FEW, f"{name}: an empty cell would be read as a missing value and not as a figure that cannot be given"
    nothing = build._figure(a_kind(first=figure(0, 0, "too few to tell"), seen=figure(0, 0, "too few to tell"), development=figure(0, 0, "too few to tell"))["headline"]["drug"], STATUSES)
    assert nothing["figure_from"] == build.NO_LEAD and nothing["leads_judged"] == 0


def test_a_lead_says_whether_the_list_its_figure_was_counted_on_may_have_been_given_to_its_method_and_says_nothing_where_there_is_no_such_list():
    drug = KINDS["supply/S1"]["headline"]["drug"]
    assert build._figure(drug, STATUSES, True)["possible_overlap"] == "yes"
    assert build._figure(drug, STATUSES, False)["possible_overlap"] == "no"
    assert build._figure(drug, STATUSES)["possible_overlap"] == "no", "an overlap is only ever said where it was found"
    nothing = build._figure(a_kind(first=figure(0, 0, "too few to tell"), seen=figure(0, 0, "too few to tell"), development=figure(0, 0, "too few to tell"))["headline"]["drug"], STATUSES, True)
    assert nothing["possible_overlap"] == build.NOT_APPLICABLE and nothing["figure_from"] == build.NO_LEAD, "no list holds a lead of the kind, so there is no list to meet"
    cannot_tell = build._figure(KINDS["bypass/B1"]["headline"]["drug"], STATUSES, True)
    assert cannot_tell["possible_overlap"] == "yes" and cannot_tell["base_rate"] == build.TOO_FEW, "the counts of a kind that cannot be told are still counted on a list"


def test_a_record_is_a_row_without_a_figure_because_it_is_not_a_prediction():
    row = build._record("TOYGENE", an_entry(ITEMS[0]), build.PUBLISHED, 3)
    assert row["section"] == row["what_this_is"] == "published record" and row["shown_first"] == "yes" and row["method"] == "" and row["kind_of_lead"] == ""
    assert all(row[name] == "" for name in ("figure_from", "leads_judged", "base_rate", "lift", "question_one", "possible_overlap")), "nothing was proposed, so nothing is judged"
    assert (row["disease_groups_that_use_it"], row["how_common_it_is"]) == (3, "two or three") and row["why"].endswith("(a case series; TOY-CDG)")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The order of the rows of a gene, and what is shown first
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_rows_of_a_gene_are_the_published_records_then_the_main_list_then_symptom_reports_then_the_exploratory_leads(fixed_order):
    shown = [
        nominated(ITEMS[1], "transcription/T2"), nominated(ITEMS[2], "bypass/B1"), nominated(ITEMS[3], "borrowed/R2", 0.5), nominated(ITEMS[4], "supply/S1"), nominated(ITEMS[5], "borrowed/R2", 0.9),
    ]
    rows, counts = build.rows_for("TOYGENE", DRUG, [an_entry(ITEMS[10])], [an_entry(ITEMS[11])], shown, KINDS, STATUSES, {})
    assert [row["section"] for row in rows] == ["published record", "main list", "main list", "main list", "symptom report", "exploratory", "exploratory"]
    assert [row["rank"] for row in rows] == list(range(1, 8)), "rows are numbered in the order they are shown, counting the records first"
    leads = [(row["method"], row["kind_of_lead"], row["item"]) for row in rows if row["what_this_is"] == "lead"]
    assert leads == [("supply", "S1", ITEMS[4]), ("borrowed", "R2", ITEMS[5]), ("borrowed", "R2", ITEMS[3]), ("bypass", "B1", ITEMS[2]), ("transcription", "T2", ITEMS[1])], \
        "the kinds in the fixed order, and within a kind the stronger lead first"
    assert counts == {"published": 1, "leads": 5, "main": 3, "exploratory": 2, "shown_first": 7}


def test_a_kind_that_the_fixed_order_does_not_name_is_exploratory_and_goes_after_the_main_list(fixed_order):
    unnamed = {**KINDS, "supply/S2": a_kind(first=figure(30, 3, "better than guessing"))}
    shown = [nominated(ITEMS[1], "supply/S2"), nominated(ITEMS[2], "supply/S1")]
    rows, _ = build.rows_for("TOYGENE", DRUG, [], [], shown, unnamed, STATUSES, {})
    assert [(row["section"], row["kind_of_lead"]) for row in rows] == [("main list", "S1"), ("exploratory", "S2")]


def test_twelve_of_the_main_list_and_ten_of_each_exploratory_method_are_shown_first_and_every_other_row_is_still_in_the_table(fixed_order):
    main = [nominated(ITEMS[i], "supply/S1", 1.0 - i / 100) for i in range(14)]
    bypass = [nominated(ITEMS[i], "bypass/B1", 1.0 - i / 100) for i in range(12)]
    transcription = [nominated(ITEMS[i], "transcription/T2", 1.0 - i / 100) for i in range(11)]
    rows, counts = build.rows_for("TOYGENE", DRUG, [], [], main + bypass + transcription, KINDS, STATUSES, {})
    assert len(rows) == 14 + 12 + 11, "nothing is dropped from the table"
    first = Counter((row["section"], row["method"]) for row in rows if row["shown_first"] == "yes")
    assert first == {("main list", "supply"): 12, ("exploratory", "bypass"): 10, ("exploratory", "transcription"): 10}
    assert [row["shown_first"] for row in rows if row["method"] == "supply"] == ["yes"] * 12 + ["no"] * 2, "the cap takes the last rows of a section and never the first"
    assert counts["shown_first"] == 32 and counts["leads"] == 37


def test_a_lead_whose_item_is_already_a_published_record_of_the_gene_is_not_listed_a_second_time(fixed_order):
    shown = [nominated(ITEMS[1], "supply/S1"), nominated(ITEMS[2], "supply/S1")]
    rows, counts = build.rows_for("TOYGENE", DRUG, [an_entry(ITEMS[1])], [], shown, KINDS, STATUSES, {})
    assert [(row["section"], row["item"]) for row in rows] == [("published record", ITEMS[1]), ("main list", ITEMS[2])] and counts["leads"] == 1


def test_a_lead_carries_the_reason_the_register_lowering_and_the_methods_that_also_proposed_it(fixed_order):
    lowered = Nomination(Candidate(gene="TOYGENE", track=DRUG, item=ITEMS[1], method="supply", grade="S1", because="the reason", strength=1.0, also_by=("borrowed/R2", "bypass/B1")), "S2",
                         lowered_because=["a rule lowered it"], marks=["a caution"])
    rows, _ = build.rows_for("TOYGENE", DRUG, [], [], [lowered], KINDS, STATUSES, {(DRUG, ITEMS[1]): 6})
    row = rows[0]
    assert (row["why"], row["lowered_because"], row["shown_with"], row["also_proposed_by"]) == ("the reason", "a rule lowered it", "a caution", "borrowed/R2;bypass/B1")
    assert row["kind_of_lead"] == "S1", "a lead is counted under the kind its method claimed, whatever the register lowered it to"
    assert (row["disease_groups_that_use_it"], row["how_common_it_is"]) == (6, "four or more")


def test_the_columns_of_a_lead_table_are_the_ones_named_in_the_module_and_each_row_has_every_one(fixed_order):
    rows, _ = build.rows_for("TOYGENE", DRUG, [an_entry(ITEMS[9])], [an_entry(ITEMS[8])], [nominated(ITEMS[1], "supply/S1")], KINDS, STATUSES, {})
    for row in rows:
        assert set(row) == set(build.LEAD_COLUMNS), set(row) ^ set(build.LEAD_COLUMNS)
    assert len(set(build.LEAD_COLUMNS)) == len(build.LEAD_COLUMNS)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What is published and no entry of the two lists answers to
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

IN_BOTH = sorted(set(library.items(DRUG)) & set(library.items(NUTRIENT)))[0]
ONLY_A_NUTRIENT = sorted(set(library.items(NUTRIENT)) - set(library.items(DRUG)))[0]


def test_a_record_goes_to_the_table_of_each_track_whose_list_holds_its_item_and_one_that_no_list_holds_goes_to_the_table_of_other_records():
    in_a_drug, in_both, in_a_nutrient = an_entry(ITEMS[0]), an_entry(IN_BOTH), an_entry(ONLY_A_NUTRIENT)
    a_therapy = {**an_entry(""), "intervention": "gene therapy", "kind": "gene or cell therapy"}
    unknown = {**an_entry("an item that no list holds"), "intervention": "a medicine that is only in trials"}
    per_track, outside = build.place_records([in_a_drug, in_both, in_a_nutrient, a_therapy, unknown])
    assert per_track[DRUG] == [in_a_drug, in_both] and per_track[NUTRIENT] == [in_both, in_a_nutrient], "a record whose item is in both lists is in both tables, because each table is the whole of one track"
    assert outside == [a_therapy, unknown], "the first thing a reader of a gene sees is what has been published for it, so none of it is left out"


def test_the_rows_of_other_records_are_numbered_from_one_with_the_published_records_before_the_reports_of_symptom_relief():
    therapy = {**an_entry(""), "intervention": "gene therapy", "kind": "gene or cell therapy", "what_was_seen": "worked in a laboratory model"}
    diet = {**an_entry(""), "intervention": "a diet", "kind": "diet"}
    rows = build.other_rows("TOYGENE", [therapy, diet], [{**diet, "intervention": "a medicine for the symptom"}])
    assert [(row["rank"], row["section"], row["name"], row["what_it_is"]) for row in rows] == [
        (1, "published record", "gene therapy", "gene or cell therapy"), (2, "published record", "a diet", "diet"), (3, "symptom report", "a medicine for the symptom", "diet")]
    assert all(set(row) == set(build.OTHER_COLUMNS) for row in rows) and all(row["gene"] == "TOYGENE" and row["records"] == "PMID:1" and row["quote"] == "it helped" for row in rows)
    assert rows[0]["why"] == "worked in a laboratory model (a case series; TOY-CDG)"


def test_a_record_that_kept_no_source_says_so_instead_of_leaving_the_cell_empty_where_a_reader_would_ask_where_it_was_published():
    bare = {**an_entry(ITEMS[0]), "records": "", "quote": ""}
    assert build._record("TOYGENE", bare, build.PUBLISHED, 0)["records"] == build.NO_SOURCE
    assert build.other_rows("TOYGENE", [bare], [])[0]["records"] == build.NO_SOURCE
    assert build._record("TOYGENE", an_entry(ITEMS[0]), build.PUBLISHED, 0)["records"] == "PMID:1", "a source that is kept is shown as it is"


def test_two_records_of_one_gene_that_differ_only_in_the_form_of_the_disease_are_two_rows_that_say_so():
    ad, ar = {**an_entry(ITEMS[0]), "form": "TOY-CDG(ad)"}, {**an_entry(ITEMS[0]), "form": "TOY-CDG(ar)"}
    rows, _ = build.rows_for("TOYGENE", DRUG, [ad, ar], [], [], KINDS, STATUSES, {})
    assert len({row["why"] for row in rows}) == 2 and "TOY-CDG(ad)" in rows[0]["why"] and "TOY-CDG(ar)" in rows[1]["why"]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A table too large for one file
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def a_big_frame(genes: int = 40, per_gene: int = 6) -> pd.DataFrame:
    return pd.DataFrame([{"gene": f"GENE{g:02d}", "rank": r, "why": "a long reason " * 12} for g in range(genes) for r in range(1, per_gene + 1)])


@pytest.fixture
def small_files(monkeypatch, tmp_path):
    """A folder of its own for the public tables, and a limit of 4 kB for a file, so that a table of a few dozen rows is too large for one."""
    monkeypatch.setattr(paths, "PUBLIC", tmp_path)
    monkeypatch.setattr(io, "MAX_COMMITTED_BYTES", 4000)
    monkeypatch.setattr(build, "HEADROOM", 400)
    (tmp_path / "tables").mkdir()
    return tmp_path / "tables"


def test_a_table_too_large_for_a_file_is_written_in_parts_of_whole_genes_that_read_back_as_the_one_table(small_files):
    frame = a_big_frame()
    written = build.write_in_parts("toy", frame)
    width = len(str(len(written)))
    assert len(written) > 1 and written == [f"toy_part_{n:0{width}d}_of_{len(written)}.csv" for n in range(1, len(written) + 1)], "numbered, and padded so that a listing sorts them as they are numbered"
    seen: dict[str, str] = {}
    for name in written:
        assert (small_files / name).stat().st_size <= 4000
        with open(small_files / name, newline="", encoding="utf-8") as handle:
            part = list(csv.DictReader(handle))
        assert list(part[0]) == list(frame.columns), "every part is a whole csv with the same columns"
        for row in part:
            assert seen.setdefault(row["gene"], name) == name, f"{row['gene']} is cut between two parts"
    back = pd.DataFrame(build.read_rows("toy")).astype({"rank": int})
    assert back.equals(frame), "the parts are the table, in its order"


def test_a_table_that_fits_is_one_file_and_a_run_that_changes_the_size_leaves_no_file_of_an_older_run(small_files):
    build.write_in_parts("toy", a_big_frame())
    assert len(build.table_files("toy")) > 1
    assert build.write_in_parts("toy", a_big_frame(genes=2)) == ["toy.csv"] and [p.name for p in small_files.glob("toy*")] == ["toy.csv"], "the parts of the bigger table are gone"
    parts = build.write_in_parts("toy", a_big_frame())
    assert not (small_files / "toy.csv").exists() and [p.name for p in sorted(small_files.glob("toy*"))] == parts, "and the single file of the smaller table is gone"


def test_a_part_of_one_table_is_never_taken_for_a_part_of_another_whose_name_starts_the_same_way(small_files):
    build.write_in_parts("toy", a_big_frame())
    build.write_in_parts("toy_more", a_big_frame(genes=2))
    build.write_in_parts("toy", a_big_frame(genes=2))
    assert (small_files / "toy_more.csv").is_file() and [p.name for p in small_files.glob("toy.csv")] == ["toy.csv"]
    assert [entry["name"] for entry in build.published()] == ["toy", "toy_more"]


def test_every_published_table_is_listed_once_with_the_files_it_is_in_and_its_rows(small_files):
    build.write_in_parts("big", a_big_frame())
    build.write_in_parts("small", a_big_frame(genes=2))
    listed = {entry["name"]: entry for entry in build.published()}
    assert listed["small"] == {"name": "small", "files": ["small.csv"], "rows": 12}
    assert listed["big"]["rows"] == 240 and len(listed["big"]["files"]) > 1 and all(name.startswith("big_part_") for name in listed["big"]["files"])


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The real tables
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

needs_the_tables = pytest.mark.skipif(not (paths.PUBLIC / "tables" / "gene_summary.csv").is_file() or not paths.SCORED_MARKER.is_file(), reason="the tables have not been built in this tree")


@pytest.fixture(scope="module")
def real():
    rows = build.read_rows("approved_drug_leads"), build.read_rows("nutrient_leads")
    return {"drug": rows[0], "nutrient": rows[1], "other": build.read_rows("other_published_records"), "summary": build.read_rows("gene_summary")}


@needs_the_tables
def test_the_real_rows_of_every_gene_are_in_the_order_of_the_sections_and_numbered_from_one(real):
    for track in ("drug", "nutrient"):
        by_gene: dict[str, list[dict]] = {}
        for row in real[track]:
            by_gene.setdefault(row["gene"], []).append(row)
        for gene, rows in by_gene.items():
            assert [int(row["rank"]) for row in rows] == list(range(1, len(rows) + 1)), gene
            places = [SECTIONS.index(row["section"]) for row in rows]
            assert places == sorted(places), f"{gene} on {track}: {[row['section'] for row in rows]}"


@needs_the_tables
def test_the_real_tables_show_first_at_most_twelve_of_the_main_list_and_ten_of_each_exploratory_method(real):
    for track in ("drug", "nutrient"):
        shown = Counter((row["gene"], row["section"], row["method"]) for row in real[track] if row["shown_first"] == "yes")
        for (gene, section, method), many in shown.items():
            if section == build.MAIN:
                assert many <= build.MOST_SHOWN_IN_THE_MAIN_LIST, (gene, track, method)
            elif section == build.EXPLORATORY:
                assert many <= build.MOST_SHOWN_FROM_EACH_EXPLORATORY_METHOD, (gene, track, method)
            else:
                assert many == sum(1 for row in real[track] if row["gene"] == gene and row["section"] == section), "every record is shown"


@needs_the_tables
def test_every_lead_of_the_real_tables_carries_the_figure_the_report_card_chose_for_its_kind(real):
    report = report_card.build()
    kinds = {kind["kind"]: kind for card in report["cards"] for kind in card["kinds_of_lead"]}
    for track in ("drug", "nutrient"):
        for row in real[track]:
            if row["what_this_is"] != "lead":
                continue
            chosen = kinds[f"{row['method']}/{row['kind_of_lead']}"]["headline"][track]
            assert row["figure_from"] == (report["lists"][chosen["counted_on"]]["status"] if chosen["counted_on"] else build.NO_LEAD)
            assert row["leads_judged"] == str(chosen["figures"].get("leads", 0)) and row["of_those_known_treatments"] == str(chosen["figures"].get("hits", 0))
            assert row["question_one"] == (chosen["figures"]["label"] if chosen["family"] else chosen["figures"].get("label", build.TOO_FEW))
            assert row["figure_is_blind"] == ("yes" if chosen["family"] == "first_look" else "no")
            assert row["section"] in (build.MAIN, build.EXPLORATORY) and row["shown_first"] in ("yes", "no")


@needs_the_tables
def test_every_lead_of_the_real_tables_says_from_the_report_card_whether_its_figure_may_be_partly_what_its_method_was_given(real):
    """Worked out here from the card of the method and the list its kind was counted on, and not through the builder, so that the builder cannot agree with itself."""
    report = report_card.build()
    by_method = {card["method"]: card for card in report["cards"]}
    kinds = {kind["kind"]: kind for card in report["cards"] for kind in card["kinds_of_lead"]}
    said = Counter()
    for track in ("drug", "nutrient"):
        for row in real[track]:
            if row["what_this_is"] != "lead":
                assert row["possible_overlap"] == "", "a record is not a prediction, so it has no figure to be partly given"
                continue
            family = kinds[f"{row['method']}/{row['kind_of_lead']}"]["headline"][track]["counted_on"]
            expected = build.NOT_APPLICABLE if family is None else "yes" if by_method[row["method"]]["by_list"][family][track]["leakage"] else "no"
            assert row["possible_overlap"] == expected, (row["gene"], row["method"], row["kind_of_lead"], track)
            said[(track, expected)] += 1
    assert said[("drug", "yes")] and said[("drug", "no")] and said[("nutrient", "yes")] and said[("nutrient", "no")], f"both answers are given on both tracks: {dict(said)}"


@needs_the_tables
def test_no_row_of_the_real_tables_has_an_empty_cell_where_a_figure_cannot_be_given_and_a_record_never_has_one(real):
    for track in ("drug", "nutrient"):
        for row in real[track]:
            if row["what_this_is"] == "lead":
                assert all(row[name] != "" for name in ("figure_from", "figure_is_blind", "possible_overlap", "leads_judged", "of_those_known_treatments", "base_rate", "range_low", "range_high", "chance_rate", "lift", "question_one"))
                assert row["why"] and row["method"] and row["kind_of_lead"]
            else:
                assert row["figure_from"] == row["base_rate"] == row["question_one"] == "" and row["method"] == ""


@needs_the_tables
def test_no_reason_in_the_real_tables_names_a_code_of_the_human_phenotype_ontology_or_a_reaction_of_the_model(real):
    """A visible reason names a clinical feature in words. A code means nothing to the reader, and the licence of the ontology asks that what is displayed is not altered, which words from its own labels are not."""
    for track in ("drug", "nutrient"):
        for row in real[track]:
            assert not re.search(r"\bHP:\d{3,}", row["why"]), row["why"][:200]
            assert "\u2014" not in row["why"], "the plain dash and never the long one"


@needs_the_tables
def test_the_summary_of_a_gene_agrees_with_its_rows(real):
    by_gene = {row["gene"]: row for row in real["summary"]}
    assert len(by_gene) == 198
    for track, leads_column, main_column, shown_column in (("drug", "drug_leads", "drug_leads_in_the_main_list", "drug_rows_shown_first"), ("nutrient", "nutrient_leads", "nutrient_leads_in_the_main_list", "nutrient_rows_shown_first")):
        rows: dict[str, list[dict]] = {}
        for row in real[track]:
            rows.setdefault(row["gene"], []).append(row)
        for gene, summary in by_gene.items():
            mine = rows.get(gene, [])
            assert int(summary[leads_column]) == sum(1 for r in mine if r["what_this_is"] == "lead"), (gene, track)
            assert int(summary[main_column]) == sum(1 for r in mine if r["section"] == build.MAIN), (gene, track)
            assert int(summary[shown_column]) == sum(1 for r in mine if r["shown_first"] == "yes"), (gene, track)


def the_records_of_the_evidence() -> tuple[dict[str, set], dict[str, set]]:
    """What the evidence holds for each gene, as the pairs of a name and a reason that the tables show: the published records, and the reports of symptom relief."""
    helps, eases = build._evidence()
    return ({gene: {(e["intervention"], build.why_of_a_record(e)) for e in found} for gene, found in helps.items()},
            {gene: {(e["intervention"], build.why_of_a_record(e)) for e in found} for gene, found in eases.items()})


def shown_records(real, section: str) -> dict[str, set]:
    """What the three tables show of one section, for each gene."""
    found: dict[str, set] = {}
    for rows in (real["drug"], real["nutrient"], real["other"]):
        for row in rows:
            if row["section"] == section:
                found.setdefault(row["gene"], set()).add((row["name"], row["why"]))
    return found


@needs_the_tables
def test_every_published_record_and_every_report_of_symptom_relief_is_a_row_of_one_of_the_tables(real):
    """A table that shows 55 of 141 published records, and a summary that says 141, disagree with each other, and the reader of a gene with a gene therapy published for it is told there is nothing."""
    helps, eases = the_records_of_the_evidence()
    assert shown_records(real, build.PUBLISHED) == helps
    assert shown_records(real, build.SYMPTOM) == eases
    assert sum(len(found) for found in helps.values()) > 100 and sum(len(found) for found in eases.values()) > 60, "the real evidence is what is being compared"


@needs_the_tables
def test_the_summary_of_a_gene_counts_what_its_rows_show_of_published_records_and_of_symptom_reports(real):
    by_gene = {row["gene"]: row for row in real["summary"]}
    for gene, summary in by_gene.items():
        outside = [row for row in real["other"] if row["gene"] == gene]
        assert int(summary["published_records_outside_the_lists"]) == sum(1 for row in outside if row["section"] == build.PUBLISHED), gene
        assert int(summary["symptom_reports_outside_the_lists"]) == sum(1 for row in outside if row["section"] == build.SYMPTOM), gene
        for column, section in (("published_records", build.PUBLISHED), ("symptom_reports", build.SYMPTOM)):
            shown = {(row["name"], row["why"]) for rows in (real["drug"], real["nutrient"], real["other"]) for row in rows if row["gene"] == gene and row["section"] == section}
            assert int(summary[column]) == len(shown), (gene, column)


@needs_the_tables
def test_a_gene_is_said_to_have_something_exactly_when_one_of_the_tables_has_a_row_for_it(real):
    has_a_row = {row["gene"] for rows in (real["drug"], real["nutrient"], real["other"]) for row in rows}
    for summary in real["summary"]:
        assert (summary["has_anything"] == "yes") == (summary["gene"] in has_a_row), summary["gene"]


@needs_the_tables
def test_the_rows_of_other_records_are_numbered_from_one_for_each_gene_and_every_cell_is_filled(real):
    by_gene: dict[str, list[dict]] = {}
    for row in real["other"]:
        by_gene.setdefault(row["gene"], []).append(row)
        assert set(row) == set(build.OTHER_COLUMNS)
        assert all(row[name] for name in ("gene", "rank", "section", "name", "what_it_is", "why")), row
        assert row["records"], "a record says where it was published, or says that no source was kept"
    for gene, rows in by_gene.items():
        assert [int(row["rank"]) for row in rows] == list(range(1, len(rows) + 1)), gene
        assert [row["section"] for row in rows] == sorted((row["section"] for row in rows), key=[build.PUBLISHED, build.SYMPTOM].index), gene
    assert len(real["other"]) > 100, "most of what has been published for these genes is not an item of either list"


@needs_the_tables
def test_the_removed_candidates_are_the_ones_a_rule_took_away_and_each_names_the_rule_and_the_reason():
    removed = build.read_rows("removed_candidates")
    assert removed and all(row["removed_by"] and row["removed_because"] and row["why_it_was_proposed"] for row in removed)
    summary = {row["gene"]: int(row["leads_removed_by_a_rule"]) for row in build.read_rows("gene_summary")}
    assert Counter(row["gene"] for row in removed) == Counter({gene: n for gene, n in summary.items() if n})


@needs_the_tables
def test_every_lead_table_is_under_the_size_a_tracked_file_may_have():
    for name in build.TABLES:
        for path in build.table_files(name):
            assert path.stat().st_size <= io.MAX_COMMITTED_BYTES, path.name


@needs_the_tables
def test_the_real_tables_are_what_the_builder_writes_now(tmp_path, monkeypatch):
    """A table that the builder would not write again is one somebody edited, or one that was left behind when an input changed."""
    committed = {path.name: path.read_bytes() for path in (paths.PUBLIC / "tables").glob("*.csv")}
    monkeypatch.setattr(paths, "PUBLIC", tmp_path)
    build.run()
    rebuilt = {path.name: path.read_bytes() for path in (tmp_path / "tables").glob("*.csv")}
    assert rebuilt.keys() == committed.keys()
    for name in committed:
        assert rebuilt[name] == committed[name], f"{name} is not what the builder writes now"


@needs_the_tables
def test_the_tables_and_the_report_card_are_built_the_same_way_whatever_the_hash_seed():
    """A set that iterates in a different order would reorder the rows of a table or the entries of the card, which is how a build stops being reproducible.

    `-I` makes the runner ignore the seed, which is the cure and also what hides the fault, so each seed gets a process of its own, started without it. The first line printed is a canary: ten words in a set,
    which come out in an order that depends on nothing but the seed, so that a test run where both processes were given the same seed cannot pass by agreeing.
    """
    program = (
        "import hashlib, json, sys; sys.path.insert(0, 'repurposing_v8');"
        "from rp8.benchmark import report_card; from rp8.tables import build;"
        "digest = lambda value: hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest();"
        "print(list({'alpha', 'beta', 'gamma', 'delta', 'epsilon', 'zeta', 'eta', 'theta', 'iota', 'kappa'}));"
        "tables = build.build_gene_tables(); card, kinds = build.build_method_tables();"
        "print(digest(tables)); print(digest(card.to_csv())); print(digest(kinds.to_csv())); print(digest(build.build_safeguards())); print(digest(report_card.build()))"
    )
    seen = {}
    for seed in ("0", "1"):
        done = subprocess.run([sys.executable, "-c", program], capture_output=True, text=True, env={**os.environ, "PYTHONHASHSEED": seed}, cwd=paths.PACKAGE.parent)
        assert done.returncode == 0, done.stderr[-2000:]
        seen[seed] = done.stdout.splitlines()
    assert seen["0"][0] != seen["1"][0], "the two processes ran with the same hash seed, so agreeing proves nothing"
    assert seen["0"][1:] == seen["1"][1:] and len(seen["0"]) == 6, "a table or the card depends on the hash seed"
