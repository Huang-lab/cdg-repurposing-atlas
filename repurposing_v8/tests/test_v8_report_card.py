"""The report card only rearranges what the scorer wrote, and chooses one figure to read by how far a list can be trusted and never by how large the figure is.

Two things are held here. The first is the choice (`headline`): checked on figures small enough to work out on paper, including the case that would flatter a method if the choice were made by the size of
the figure. The second is that a card holds the scorer's figures and no others: a made-up score goes in, and every figure of the card is the very object the score held, in the section of the page that the
fixed order of the kinds of lead says, with the date of the freeze and of the score taken from the two records that say so and never from the release file.

The real score is checked as well where it exists, because the point of a card is that nobody can find on it a number the scorer did not write.
"""
from __future__ import annotations

import json
import re
import types

import pytest

from rp8 import nominate, order, paths
from rp8.benchmark import report_card
from rp8.benchmark import estimators as est

TELL = ("better than guessing", "not distinguishable from guessing", "worse than guessing")


def figure(leads: int = 0, hits: int = 0, groups: int = 0, label: str = "too few to tell") -> dict:
    """What the scorer writes for a kind or a method on one list and track, with the numbers made up and the label said."""
    enough = label in TELL
    return {
        "leads": leads, "hits": hits, "groups": groups, "enough_to_tell": enough, "label": label,
        "rate": hits / leads if enough and leads else None, "low": 0.01 if enough else None, "high": 0.5 if enough else None,
        "chance_rate": 0.001 if enough else None, "lift": 100.0 if enough else None, "lift_low": 10.0 if enough else None, "lift_high": 200.0 if enough else None,
        "group_balanced": 0.1 if enough else None, "expected_hits": 0.1,
    }


BLIND = {"first_look": True, "seen_before": False, "development": False}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The choice of the figure to read
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_first_look_is_read_first_when_it_can_be_told_and_the_track_is_large_enough_to_call_it_blind():
    found = report_card.headline({"first_look": figure(30, 1, 10, TELL[1]), "seen_before": figure(300, 90, 40, TELL[0]), "development": figure(900, 400, 50, TELL[0])}, BLIND)
    assert found["family"] == "first_look" == found["counted_on"] and found["figures"]["label"] == TELL[1]


def test_the_choice_is_made_by_how_far_a_list_can_be_trusted_and_never_by_how_good_the_figure_looks():
    """A first look that says 'not distinguishable from guessing' is read in preference to a list opened before that says 'better than guessing', because the one that is blind is the one to believe."""
    flattering = {"first_look": figure(25, 0, 9, TELL[1]), "seen_before": figure(400, 200, 40, TELL[0]), "development": figure(900, 700, 50, TELL[0])}
    assert report_card.headline(flattering, BLIND)["family"] == "first_look"
    assert report_card.headline({**flattering, "first_look": figure(25, 0, 9, TELL[2])}, BLIND)["family"] == "first_look"


def test_a_first_look_on_a_track_that_is_too_small_to_be_called_blind_is_never_the_one_to_read():
    small = {"first_look": figure(30, 3, 9, TELL[0]), "seen_before": figure(300, 30, 40, TELL[1]), "development": figure(900, 90, 50, TELL[0])}
    found = report_card.headline(small, {**BLIND, "first_look": False})
    assert found["family"] == "seen_before", "the nutrient track of the real score is like this: its first look is below the floor, so nothing there is called blind"


def test_a_list_opened_in_an_earlier_version_is_read_before_the_list_the_methods_were_built_on():
    found = report_card.headline({"first_look": figure(2, 0, 2), "seen_before": figure(60, 6, 20, TELL[1]), "development": figure(600, 300, 60, TELL[0])}, BLIND)
    assert found["family"] == "seen_before"
    only = report_card.headline({"first_look": figure(2, 0, 2), "seen_before": figure(5, 1, 3), "development": figure(600, 300, 60, TELL[0])}, BLIND)
    assert only["family"] == "development"


def test_when_no_list_can_tell_nothing_is_chosen_and_the_counts_shown_are_those_of_the_list_with_the_most_leads():
    none_can = {"first_look": figure(4, 1, 3), "seen_before": figure(15, 2, 7), "development": figure(9, 0, 4)}
    found = report_card.headline(none_can, BLIND)
    assert found["family"] is None and found["counted_on"] == "seen_before" and found["figures"]["leads"] == 15
    tied = report_card.headline({"first_look": figure(6, 1, 3), "seen_before": figure(6, 2, 3), "development": figure(2, 0, 2)}, BLIND)
    assert tied["counted_on"] == "first_look", "two lists with as many leads: the more trusted one"


def test_a_kind_that_no_list_holds_a_lead_of_says_so_and_a_method_that_cannot_be_tested_is_never_chosen():
    nothing = {"first_look": figure(label="cannot be tested"), "seen_before": figure(label="cannot be tested"), "development": figure(label="cannot be tested")}
    found = report_card.headline(nothing, BLIND)
    assert found["family"] is None and found["counted_on"] is None and found["figures"]["label"] == "cannot be tested"


def test_the_order_of_trust_is_the_order_of_the_families_the_scorer_writes():
    assert report_card.FAMILIES == ("first_look", "seen_before", "development")
    assert report_card.TRACKS == ("drug", "nutrient")
    assert set(report_card.LABEL_TAG) == set(est.LABELS), "every answer to question one has a tag, and no tag is for an answer the scorer cannot give"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A made-up score, and a card made from it
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def a_method(method: str, grades: tuple[str, ...], can_be_tested: bool = True, inputs: tuple = ("Human-GEM",)) -> types.SimpleNamespace:
    return types.SimpleNamespace(
        METHOD=method, CAN_BE_TESTED=can_be_tested, INPUT_RESOURCES=inputs, LEARNED_ON=f"{method}: nothing was fitted", GRADES=grades,
        MEANING={grade: f"what {method} {grade} says" for grade in grades}, CANNOT=f"what {method} cannot do",
    )


METHODS = (a_method("supply", ("S1", "S2")), a_method("donor", ("D1",), can_be_tested=False, inputs=("a table written by hand",)))


def a_score(methods=METHODS) -> dict:
    """The shape of `results.json`, for the methods given: three families of lists, two tracks, a card for each method, a figure for each kind, and the check on the published records of CDG."""
    def track(family: str, name: str) -> dict:
        shift = {"first_look": 1, "seen_before": 2, "development": 3}[family] + (0 if name == "drug" else 1)
        held = {"methods": {}, "kinds": {}, "ancestry": {}, "harmful_shown_in_the_first_ten": {}}
        for module in methods:
            testable = module.CAN_BE_TESTED
            held["methods"][module.METHOD] = {
                "base_rate": figure(40 * shift, 4 * shift, 12, TELL[0]) if testable else figure(label="cannot be tested"),
                "compared_with_the_common_list": {"difference": 0.1 * shift, "p": 0.2, "smallest_gap_detectable": 0.3},
                "genes_with_a_lead": 5 * shift, "grades": list(module.GRADES), "hits_by_tier": {"one": shift}, "leads": 40 * shift,
                "particular": {"found": shift, "genes": 9}, "share_in_first_ten": {"genes": 30, "genes_with_one": shift, "share": shift / 30, "groups": 20},
                "slot_swap": {"gained": shift, "lost": 0, "net": shift}, "testable": testable, "tiers": {"one": {"found": shift}},
            }
            held["harmful_shown_in_the_first_ten"][module.METHOD] = shift - 1
            held["ancestry"][module.METHOD] = [{"resource": "ChEMBL", "answers": 10, "answers_from_it": shift, "says": "Possible leakage"}] if module.METHOD == "supply" and shift == 2 else []
            for grade in module.GRADES:
                held["kinds"][f"{module.METHOD}/{grade}"] = figure(30 * shift, shift, 9, TELL[1]) if testable and grade == "S1" else figure(shift, 0, 1)
        held.update({
            "genes_tested": 30 + shift, "disease_groups": 20 + shift, "known_treatments": 40 + shift, "distinct_treatments": 25 + shift, "harmful_pairs": 2, "catalogue_size": 3000,
            "chance_of_ten": 0.01, "catalogue": {"what_guessing_means": "Guessing means picking at random from the catalogue."},
            "floor": {"genes": 30 + shift, "groups": 20 + shift, "large_enough": family == "first_look" and name == "drug", "needs_genes": 30, "needs_groups": 20},
            "can_be_called_blind": family == "first_look" and name == "drug", "blind": f"words for {family} on {name}",
            "every method together": {"base_rate": figure(500, 20, 20, TELL[0])}, "the treatments other diseases use": {"share_in_first_ten": {"genes_with_one": 3}},
        })
        return held

    lists = {}
    for family, status in (("development", "used to build the methods"), ("seen_before", "seen before"), ("first_look", "first look")):
        lists[family] = {
            "status": status, "says": f"what {family} says", "lists": [family], "how_each_list_was_used": {family: f"how {family} was used"},
            "answer_key": {"answers": 7, "by_block": {family: 7}}, "popularity_over": ["development"],
            "learned_on": {module.METHOD: f"{module.METHOD}: nothing was fitted" for module in methods},
            "tracks": {name: track(family, name) for name in ("drug", "nutrient")},
        }
    cdg = {name: {
        "methods": {module.METHOD: {"share_in_first_ten": {"genes": 12, "groups": 11, "genes_with_one": 2, "share": 2 / 12, "low": 0.0, "high": 0.4}} for module in methods},
        "the treatments other diseases use": {"share_in_first_ten": {"genes_with_one": 5}},
        "every method together": {"share_in_first_ten": {"genes_with_one": 1}},
    } for name in ("drug", "nutrient")}
    return {
        "top": 10, "draws": 10000, "seed": 1, "slot_swap_k": 3, "first_look_floor": {"genes": 30, "groups": 20},
        "order_of_the_kinds": {"basis": "the development list only", "what_this_is": "the order", "order": {}, "exploratory": {}},
        "lists": lists,
        "the_published_cdg_records": {"label": "Not blind: said once, by the scorer.", "lists": ["cdg_published"], "records": {"answers": 41}, "tracks": cdg},
    }


@pytest.fixture
def the_order(monkeypatch, tmp_path):
    """The fixed order of the kinds of lead, made up: on the drug track supply/S1 is on the main list, and on the nutrient track nothing is."""
    path = tmp_path / "kinds_order.json"
    path.write_text(json.dumps({"basis": "the development list only", "order": {"drug": ["supply/S1", "supply/S2", "donor/D1"], "nutrient": ["supply/S1", "supply/S2", "donor/D1"]},
                                "exploratory": {"drug": ["donor/D1", "supply/S2"], "nutrient": ["donor/D1", "supply/S1", "supply/S2"]}}), encoding="utf-8")
    monkeypatch.setattr(paths, "KINDS_ORDER", path)
    order.reload()
    yield path
    order.reload()


def test_every_figure_of_a_card_is_a_figure_the_scorer_wrote(the_order):
    score = a_score()
    card = {c["method"]: c for c in report_card.build(score, {"supply": 12}, 198, METHODS)["cards"]}
    for method in ("supply", "donor"):
        for family in report_card.FAMILIES:
            for track in report_card.TRACKS:
                held = score["lists"][family]["tracks"][track]
                found = card[method]["by_list"][family][track]
                added = {"harmful_pairs", "harmful_shown_in_the_first_ten", "leakage"}
                assert {key: value for key, value in found.items() if key not in added} == held["methods"][method], "the scorer's card for the method is copied whole, and nothing is recomputed"
                assert found["harmful_shown_in_the_first_ten"] == held["harmful_shown_in_the_first_ten"][method] and found["leakage"] == held["ancestry"][method]
    for kind in card["supply"]["kinds_of_lead"]:
        for family in report_card.FAMILIES:
            for track in report_card.TRACKS:
                assert kind["by_list"][family][track] == score["lists"][family]["tracks"][track]["kinds"][kind["kind"]]


def test_a_card_says_what_the_method_does_what_it_was_learned_on_and_how_many_cdg_genes_it_speaks_for(the_order):
    report = report_card.build(a_score(), {"supply": 12}, 198, METHODS)
    supply, donor = report["cards"]
    assert (supply["speaks_for_cdg_genes"], supply["of_cdg_genes"], donor["speaks_for_cdg_genes"]) == (12, 198, 0), "a method that proposes nothing for CDG genes speaks for none of them"
    assert supply["title"] == report_card.TITLES["supply"] and supply["what_it_does"] == report_card.WHAT_IT_DOES["supply"]
    assert supply["learned_on"] == "supply: nothing was fitted" and supply["cannot"] == "what supply cannot do" and supply["inputs"] == ["Human-GEM"]
    assert supply["can_be_tested"] and not donor["can_be_tested"] and donor["why_not"] and not supply["why_not"]
    assert not supply["reads_the_list_itself"] and not donor["reads_the_list_itself"]


def test_a_method_that_names_a_list_of_answers_among_its_inputs_says_that_it_reads_the_list_itself(the_order):
    reader = a_method("borrowed", ("R1",), inputs=tuple(nominate.THE_LISTS_A_METHOD_MAY_READ))
    report = report_card.build(a_score((reader,)), {}, 198, (reader,))
    assert report["cards"][0]["reads_the_list_itself"] is True


def test_a_kind_is_in_the_section_the_fixed_order_says_and_a_kind_the_order_does_not_name_is_exploratory(the_order):
    report = report_card.build(a_score(), {}, 198, METHODS)
    kinds = {kind["kind"]: kind for card in report["cards"] for kind in card["kinds_of_lead"]}
    assert kinds["supply/S1"]["section"] == {"drug": "main list", "nutrient": "exploratory"}
    assert kinds["supply/S2"]["section"] == {"drug": "exploratory", "nutrient": "exploratory"}
    assert kinds["supply/S1"]["place"] == {"drug": 0, "nutrient": 0} and kinds["supply/S2"]["place"]["drug"] == 1
    the_order.write_text(json.dumps({"order": {"drug": ["supply/S2"], "nutrient": []}, "exploratory": {"drug": [], "nutrient": []}}), encoding="utf-8")
    order.reload()
    later = {kind["kind"]: kind for card in report_card.build(a_score(), {}, 198, METHODS)["cards"] for kind in card["kinds_of_lead"]}
    assert later["supply/S1"]["section"]["drug"] == "exploratory", "a kind that the file does not name has no record, and no record is not a good one"
    assert later["supply/S2"]["section"]["drug"] == "main list"


def test_the_headline_of_a_kind_on_a_track_is_chosen_from_its_own_figures_and_the_blindness_of_that_track(the_order):
    report = report_card.build(a_score(), {}, 198, METHODS)
    supply = report["cards"][0]
    s1 = next(kind for kind in supply["kinds_of_lead"] if kind["grade"] == "S1")
    assert s1["headline"]["drug"]["family"] == "first_look", "the drug track of the first look is large enough to be called blind in this made-up score"
    assert s1["headline"]["nutrient"]["family"] == "seen_before", "and the nutrient track is not, so a first look there is never the one to read"
    assert supply["headline"]["drug"]["family"] == "first_look" and supply["headline"]["nutrient"]["family"] == "seen_before"
    donor = report["cards"][1]
    assert donor["headline"]["drug"] == {"family": None, "counted_on": None, "figures": donor["by_list"]["first_look"]["drug"]["base_rate"]}, "a method that cannot be tested has no figure to read"


def test_the_check_on_the_published_records_of_cdg_is_copied_with_the_words_the_scorer_gave_it_that_say_it_is_not_blind(the_order):
    report = report_card.build(a_score(), {}, 198, METHODS)
    check = report["cards"][0]["cdg_check"]["drug"]
    assert (check["genes"], check["genes_with_one_in_the_first_ten"], check["common_list_genes_with_one"], check["every_method_together_genes_with_one"]) == (12, 2, 5, 1)
    assert check["label"].startswith("Not blind") and report["the_published_records_of_cdg"]["label"] == check["label"]


def test_the_lists_are_described_in_the_words_of_the_scorer_with_what_each_track_holds(the_order):
    report = report_card.build(a_score(), {}, 198, METHODS)
    first = report["lists"]["first_look"]
    assert first["status"] == "first look" and first["says"] == "what first_look says"
    drug, nutrient = first["tracks"]["drug"], first["tracks"]["nutrient"]
    assert drug["can_be_called_blind"] is True and nutrient["can_be_called_blind"] is False
    assert drug["blind"] == "words for first_look on drug" and nutrient["floor"]["needs_genes"] == 30
    assert drug["every_method_together"]["base_rate"]["leads"] == 500 and drug["the_common_list"]["share_in_first_ten"]["genes_with_one"] == 3


def test_the_report_holds_the_constants_the_scorer_used_and_the_limits_in_words_with_no_figure_typed_into_them(the_order):
    report = report_card.build(a_score(), {}, 198, METHODS)
    assert report["constants"] == {"top": 10, "draws": 10000, "seed": 1, "slot_swap_k": 3, "first_look_floor": {"genes": 30, "groups": 20}}
    assert len(report["limits"]) >= 4 and not any(re.search(r"\d", line.replace("version 7", "")) for line in report["limits"]), "a limit that carries a number would be a number written twice"
    assert not any("\u2014" in line for line in report["limits"]), "the plain dash and never the long one"


def test_the_card_is_written_with_the_dates_of_the_freeze_and_of_the_score_taken_from_their_records_and_not_from_the_release_file(the_order, tmp_path, monkeypatch):
    folder = tmp_path / "benchmark"
    folder.mkdir()
    (folder / "results.json").write_text(json.dumps(a_score()), encoding="utf-8")
    (folder / "PROTOCOL_FROZEN.json").write_text(json.dumps({"when": "2026-12-09T01:11:12Z", "commit": "c413d32169317070ad85107d8cc8527869b8f2ed"}), encoding="utf-8")
    (folder / "SCORED_MARKER.json").write_text(json.dumps({"when": "2026-12-09T01:46:03Z", "rows_scored": 90}), encoding="utf-8")
    rank = tmp_path / "rank"
    rank.mkdir()
    (rank / "summary.json").write_text(json.dumps({"cdg_genes": {"genes": 198, "genes_per_method": {"supply": 12}}}), encoding="utf-8")
    monkeypatch.setattr(paths, "OUTPUTS", tmp_path)
    monkeypatch.setattr(paths, "BENCHMARK_OUTPUTS", folder)
    monkeypatch.setattr(paths, "RANK_OUTPUTS", rank)
    monkeypatch.setattr(paths, "FREEZE_RECORD", folder / "PROTOCOL_FROZEN.json")
    monkeypatch.setattr(paths, "SCORED_MARKER", folder / "SCORED_MARKER.json")
    monkeypatch.setattr(paths, "RELEASE", tmp_path / "no_release_file_here.json")      # a run that read the release file would fail, and its date is not the date of this release
    monkeypatch.setattr(nominate, "METHODS", METHODS)
    summary = report_card.run()
    assert summary == {"methods": 2, "kinds_of_lead": 3, "with_a_main_kind": 1, "cannot_be_tested": 1}
    written = json.loads((folder / "report_card.json").read_text(encoding="utf-8"))
    assert written["when"] == {"frozen": "2026-12-09T01:11:12Z", "frozen_at_commit": "c413d32", "scored": "2026-12-09T01:46:03Z", "rows_scored": 90}
    first = (folder / "report_card.json").read_bytes()
    report_card.run()
    assert (folder / "report_card.json").read_bytes() == first, "the same score gives the same bytes"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The real score, where it has been taken
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

needs_the_score = pytest.mark.skipif(not paths.SCORED_MARKER.is_file(), reason="the benchmark has not been scored in this tree")


@needs_the_score
def test_the_report_card_of_the_real_score_holds_every_method_and_kind_and_only_the_scorers_figures():
    results = json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))
    report = report_card.build()
    assert [card["method"] for card in report["cards"]] == [module.METHOD for module in nominate.METHODS]
    assert sum(len(card["kinds_of_lead"]) for card in report["cards"]) == sum(len(module.GRADES) for module in nominate.METHODS)
    for card in report["cards"]:
        for family in report_card.FAMILIES:
            for track in report_card.TRACKS:
                held = results["lists"][family]["tracks"][track]["methods"][card["method"]]
                assert card["by_list"][family][track]["base_rate"] == held["base_rate"]
                assert card["by_list"][family][track]["slot_swap"] == held["slot_swap"]
        for kind in card["kinds_of_lead"]:
            assert kind["headline"]["drug"]["figures"] in [kind["by_list"][family]["drug"] for family in report_card.FAMILIES] + [kind["by_list"]["first_look"]["drug"]]
    cannot = [card["method"] for card in report["cards"] if not card["can_be_tested"]]
    assert cannot == ["donor"], "the table the sugar donor method reads was built for the CDG genes and no others"


@needs_the_score
def test_the_nutrient_first_look_of_the_real_score_is_below_the_floor_so_no_nutrient_figure_is_ever_the_one_chosen_from_it():
    report = report_card.build()
    nutrient = report["lists"]["first_look"]["tracks"]["nutrient"]
    assert nutrient["can_be_called_blind"] is False and nutrient["floor"]["large_enough"] is False
    for card in report["cards"]:
        for kind in card["kinds_of_lead"]:
            assert kind["headline"]["nutrient"]["family"] != "first_look"
        assert card["headline"]["nutrient"]["family"] != "first_look"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Where what a method reads meets the answers of the list its figure was counted on
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def a_card_with_overlaps(first_look: list, seen_before: list, development: list) -> dict:
    """A method card of which only the overlaps are made up: the same list for both tracks, so that a track cannot be mistaken for a list."""
    return {"by_list": {family: {track: {"leakage": found} for track in report_card.TRACKS} for family, found in (("first_look", first_look), ("seen_before", seen_before), ("development", development))}}


def test_the_overlap_of_a_figure_is_the_overlap_of_the_list_it_was_counted_on_and_of_no_other_list():
    one, two = {"resource": "ChEMBL", "answers": 10, "answers_from_it": 3}, {"resource": "block B", "answers": 8, "answers_from_it": 4}
    card = a_card_with_overlaps(first_look=[], seen_before=[two], development=[one, two])
    assert report_card.overlap_on(card, "first_look", "drug") == [], "a method can overlap an old list and still have nothing to flag on the list nobody had seen"
    assert report_card.overlap_on(card, "seen_before", "nutrient") == [two]
    assert report_card.overlap_on(card, "development", "drug") == [one, two], "every overlap of that list, in the order the scorer wrote them"


def test_a_figure_counted_on_no_list_has_no_overlap_because_there_is_no_list_to_meet():
    card = a_card_with_overlaps(first_look=[{"resource": "ChEMBL", "answers": 1, "answers_from_it": 1}], seen_before=[], development=[])
    assert report_card.overlap_on(card, None, "drug") == []


def test_the_overlaps_of_a_card_are_a_copy_so_that_a_reader_of_them_cannot_change_the_card():
    entry = {"resource": "ChEMBL", "answers": 10, "answers_from_it": 3}
    card = a_card_with_overlaps(first_look=[entry], seen_before=[], development=[])
    report_card.overlap_on(card, "first_look", "drug").clear()
    assert card["by_list"]["first_look"]["drug"]["leakage"] == [entry]


@needs_the_score
def test_every_overlap_of_the_real_score_is_found_through_the_one_definition_and_a_method_that_reads_nothing_shared_has_none_anywhere():
    report = report_card.build()
    seen = 0
    for card in report["cards"]:
        for family in report_card.FAMILIES:
            for track in report_card.TRACKS:
                held = card["by_list"][family][track]["leakage"]
                assert report_card.overlap_on(card, family, track) == held
                seen += len(held)
    assert seen > 0, "the real score has overlaps, or this test checks nothing"
    by_method = {card["method"]: card for card in report["cards"]}
    for method in ("supply", "bypass", "transcription", "lookalike"):
        assert all(not report_card.overlap_on(by_method[method], family, track) for family in report_card.FAMILIES for track in report_card.TRACKS), method


def a_card_with_leads(key: str, **by_list) -> dict:
    """A card with only what the overlap of a list needs. `by_list` maps a family to how many leads the method made on it and what overlaps there, the same on both tracks."""
    nothing = (0, [])
    return {"method": key, "by_list": {family: {track: {"leads": by_list.get(family, nothing)[0], "leakage": by_list.get(family, nothing)[1]} for track in report_card.TRACKS}
                                       for family in report_card.FAMILIES}}


def test_the_methods_that_overlap_on_a_list_are_those_that_made_a_lead_on_it_and_read_a_source_its_answers_draw_on():
    one = {"resource": "ChEMBL", "answers": 10, "answers_from_it": 3}
    cards = [a_card_with_leads("reads_and_leads", first_look=(5, [one])), a_card_with_leads("reads_but_made_no_lead", first_look=(0, [one])),
             a_card_with_leads("leads_but_reads_nothing_shared", first_look=(7, [])), a_card_with_leads("overlaps_an_older_list_only", seen_before=(4, [one]))]
    assert report_card.methods_that_overlap(cards, "first_look", "drug") == ["reads_and_leads"], "a method that made no lead on a list has no part in a figure counted on it"
    assert report_card.methods_that_overlap(cards, "seen_before", "nutrient") == ["overlaps_an_older_list_only"]
    assert report_card.methods_that_overlap(cards, "development", "drug") == []
    assert report_card.methods_that_overlap([], "first_look", "drug") == []


@needs_the_score
def test_on_the_real_score_the_methods_that_overlap_the_first_look_are_found_and_each_made_a_lead_there():
    report = report_card.build()
    by_method = {card["method"]: card for card in report["cards"]}
    for track in report_card.TRACKS:
        found = report_card.methods_that_overlap(report["cards"], "first_look", track)
        assert "matrix" in found and "supply" not in found, (track, found)
        for method in found:
            assert by_method[method]["by_list"]["first_look"][track]["leads"] > 0 and by_method[method]["by_list"]["first_look"][track]["leakage"]
