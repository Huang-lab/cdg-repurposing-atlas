"""The correction to the base rates, checked without taking a score and without touching anything that was frozen.

Version 7's published "about 1 in N" for each kind of lead counted no more than five leads from any one disease and kept the right ones first.
`rate_audit` recounts with nothing dropped. These tests pin the two ways of counting on a made-up bin where they disagree, check that the recount refuses to go on unless it
reproduces every published count, and check that what a reader is shown says so.
"""
from __future__ import annotations

import html
import json

import pytest

from rp7 import paths
from rp7.benchmark import rate_audit
from rp7.pages import parts, render


def test_the_published_way_keeps_the_right_leads_first_and_counting_every_lead_does_not():
    """One disease shows eight leads of a kind and one of them is right; another shows ten and none is. The cap keeps the lucky one and drops most of the unlucky ones."""
    bin_ = {"A": [0, 0, 0, 0, 0, 0, 0, 1], "B": [0] * 10}
    assert rate_audit.counted_as_published(bin_, cap=5) == (1, 10)
    assert rate_audit.counted_every_lead(bin_) == (1, 18)
    assert rate_audit.one_in(1, 10) == 10
    assert rate_audit.one_in(1, 18) == 18


def test_where_the_right_lead_sits_changes_nothing_in_either_count():
    early = {"A": [1, 0, 0, 0, 0, 0, 0, 0]}
    late = {"A": [0, 0, 0, 0, 0, 0, 0, 1]}
    assert rate_audit.counted_as_published(early) == rate_audit.counted_as_published(late) == (1, 5)
    assert rate_audit.counted_every_lead(early) == rate_audit.counted_every_lead(late) == (1, 8)


def test_a_disease_with_few_leads_is_counted_whole_either_way():
    bin_ = {"A": [1, 0], "B": [0]}
    assert rate_audit.counted_as_published(bin_) == rate_audit.counted_every_lead(bin_) == (1, 3)


def test_there_is_no_rate_where_there_was_no_hit():
    assert rate_audit.one_in(0, 500) is None


def _published(hits: int, leads: int, groups: int, one_in: int) -> dict:
    return {"known_treatments_among_them": hits, "leads": leads, "disease_groups": groups, "about_one_in": one_in}


def test_the_recount_reports_both_figures_and_what_chance_would_have_found():
    kinds = {"m/1": {"outcomes": {"g1": [1, 0, 0, 0, 0, 0, 0, 0], "g2": [0, 0]}, "expected": 0.25}}
    found = rate_audit.audit(kinds, {"m/1": _published(1, 7, 2, 7)})["m/1"]
    assert (found["leads"], found["known_treatments"], found["disease_groups"], found["about_one_in"]) == (10, 1, 2, 10)
    assert found["as_published"] == {"leads": 7, "known_treatments": 1, "about_one_in": 7}
    assert found["expected_by_chance"] == 0.25
    assert found["by_chance_about_one_in"] == 40
    assert found["times_chance"] == 4.0


def test_the_recount_refuses_to_go_on_if_it_does_not_reproduce_the_published_counts():
    """A recount of different leads would be a different measurement, so it is not shown beside the published one."""
    kinds = {"m/1": {"outcomes": {"g1": [1, 0, 0, 0, 0, 0, 0, 0], "g2": [0, 0]}, "expected": 0.25}}
    with pytest.raises(RuntimeError, match="not of the same leads"):
        rate_audit.audit(kinds, {"m/1": _published(1, 8, 2, 8)})
    with pytest.raises(RuntimeError, match="different kinds of lead"):
        rate_audit.audit(kinds, {"m/1": _published(1, 7, 2, 7), "m/2": _published(0, 3, 1, 3)})


def test_the_recount_reproduces_every_published_count_exactly():
    """The check that makes the recount a recount of the same leads: counted the published way, every kind comes out as it was published."""
    published = json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))["how_often_a_lead_of_each_kind_is_right"]
    found = rate_audit.audit(rate_audit.recount(), published)
    assert set(found) == set(published)
    for name, kind in found.items():
        assert kind["leads"] >= published[name]["leads"], name
        assert kind["known_treatments"] >= published[name]["known_treatments_among_them"], name
        assert kind["disease_groups"] == published[name]["disease_groups"], name


def _report_card() -> dict:
    return json.loads((paths.BENCHMARK_OUTPUTS / "report_card.json").read_text(encoding="utf-8"))


def test_counting_every_lead_changes_no_method_s_label():
    for card in _report_card()["cards"]:
        assert card["label"] == card["label_counting_every_lead"], card["method"]


def test_every_kind_carries_both_figures_and_a_chance_figure_where_it_is_shown():
    for card in _report_card()["cards"]:
        for kind in card["kinds_of_lead"]:
            assert kind["every_lead"]["leads"] >= kind["leads"]
            if kind["enough_to_tell"]:
                assert kind["every_lead"]["by_chance_about_one_in"], (card["method"], kind["grade"])
                assert parts.kind_rate(kind) != "too few to tell"
            else:
                assert parts.kind_rate(kind) == "too few to tell"
                assert parts.kind_rate_by_chance(kind) == "-"


def test_the_share_of_answers_that_other_diseases_use_is_counted_and_not_typed():
    key = _report_card()["answer_key"]
    for track in ("drug", "nutrient"):
        known, particular = key["known_treatments"][track], key["particular_to_their_disease"][track]
        assert render._used_by_another(key, track) == f"{round(100 * (known - particular) / known)}%"
    assert render._used_by_another(key, "drug") != "75%"


def test_the_pages_say_what_was_corrected_and_no_longer_say_three_quarters():
    correction = json.loads(paths.FACTS_FILE.read_text(encoding="utf-8"))["benchmark"]["rate_correction"]
    for name, said in (("benchmark.html", ("what_happened", "what_to_read", "what_does_not_change")),
                       ("index.html", ("now_counts_every_lead",)),
                       ("explorer.html", ("what_happened", "what_to_read")),
                       ("deck.html", ("now_counts_every_lead",))):
        text = (paths.PUBLIC / name).read_text(encoding="utf-8")
        for key in said:
            assert html.escape(correction[key], quote=True) in text or json.dumps(correction[key])[1:-1] in text, f"{name} does not carry {key}"
        assert "Three quarters" not in text and "three quarters" not in text, name


def test_a_link_to_a_trial_goes_to_the_trial():
    """The tables write a trial as NCT:NCT01234567, and a link built from the whole token goes nowhere."""
    link = parts.record_links("NCT:NCT03404869; PMID:10484808")
    assert 'study/NCT03404869"' in link and "NCT:NCT" not in link
    assert "pubmed.ncbi.nlm.nih.gov/10484808/" in link
    assert "replace(/^NCT:/, '')" in (paths.CODE / "pages" / "explorer.py").read_text(encoding="utf-8")


def test_no_table_other_than_the_report_card_changed_its_columns():
    """The lead tables are near the size limit and are the figures as first published; the correction lives in the report card, beside them."""
    import csv

    with open(paths.PUBLIC / "tables" / "method_report_card.csv", newline="", encoding="utf-8") as handle:
        columns = next(csv.reader(handle))
    assert columns[:11] == ["method", "what_it_does", "kind_of_lead", "what_that_means", "leads_of_this_kind_judged", "of_those_that_were_known_treatments",
                            "diseases_they_came_from", "about_one_lead_in", "enough_cases_to_tell", "cdg_genes_this_method_speaks_for", "track_record"]
    assert columns[11:] == ["leads_judged_counting_every_lead", "known_treatments_counting_every_lead", "about_one_lead_in_counting_every_lead",
                            "a_random_pick_would_be_right_about_one_in"]
    for name in ("approved_drug_leads", "nutrient_leads"):
        with open(paths.PUBLIC / "tables" / f"{name}.csv", newline="", encoding="utf-8") as handle:
            assert "about_one_lead_in_counting_every_lead" not in next(csv.reader(handle))
