"""The independent recount: it agrees with the scorer where the scorer is right, and it finds the difference where the scorer is not.

`scripts/recount_rates.py` recomputes every base rate, comparison and tier figure of a card from the two flat tables the scorer publishes, with no code of the package. A check that
has only ever been seen to agree has not been seen to check, so this file does both. It builds a world made up for the test, large enough that every path of the arithmetic runs (a resampled
range, a kind with no hit, a kind with no lead, a method that cannot be tested, ties between leads, a lead several methods proposed), has the scorer measure it, and has the recount agree with every
figure. It then changes one thing at a time, in the report and in the tables, and requires the recount to say so, because a version 7 that had been recounted this way would have shown that the rates
it published counted at most five leads of a disease group and kept the right ones first.
"""
from __future__ import annotations

import ast
import copy
import csv
import hashlib
import json
import random
import types
from pathlib import Path

import pandas as pd
import pytest

from rp8 import library, resources
from rp8.benchmark import cdg_check, measure, truth
from rp8.candidates import Candidate, Nomination

DRUG, NUTRIENT = library.DRUG, library.NUTRIENT
SIZES = {DRUG: 34, NUTRIENT: 19}
FIELDS = ["truth_id", "gene", "cluster_id", "label", "intervention_id", "therapeutic_id", "source"]
SOURCES = ["GeneReviews NBK1", "ChEMBL drug_indication", "PMID:33845862; doi:x", "DDIEM ab"]

ALPHA = types.SimpleNamespace(METHOD="alpha", GRADES=("A1", "A2", "A3"), MEANING={"A1": "the first", "A2": "the second", "A3": "the third, which nothing is ever given"},
                              CAN_BE_TESTED=True, INPUT_RESOURCES=(resources.REACTOME,), LEARNED_ON="nothing, made up for a test")
BETA = types.SimpleNamespace(METHOD="beta", GRADES=("B1", "B2"), MEANING={"B1": "the first", "B2": "the second"},
                             CAN_BE_TESTED=False, INPUT_RESOURCES=(resources.GENEREVIEWS,), LEARNED_ON="nothing, made up for a test")
GAMMA = types.SimpleNamespace(METHOD="gamma", GRADES=("G1",), MEANING={"G1": "only ever wrong"},
                              CAN_BE_TESTED=True, INPUT_RESOURCES=(resources.HUMAN_GEM,), LEARNED_ON="nothing, made up for a test")
DELTA = types.SimpleNamespace(METHOD="delta", GRADES=("D1",), MEANING={"D1": "picks at random"},
                              CAN_BE_TESTED=True, INPUT_RESOURCES=(resources.UNIPROT,), LEARNED_ON="nothing, made up for a test")
METHODS = (ALPHA, BETA, GAMMA, DELTA)


def resolvable(track: str, how_many: int) -> list[tuple[str, str]]:
    """Real items of the catalogue, as (the id a list names it by, the key the methods name it by), so that a made-up list is read through the item key a real one is."""
    keys = {t: library.key_of_entry(t) for t in (DRUG, NUTRIENT)}
    found = []
    for entry, key in sorted(keys[track].items()):
        if truth._resolve({"intervention_id": entry}, keys) == (track, key):
            found.append((entry, key))
        if len(found) == how_many:
            return found
    raise AssertionError("the catalogue is too small for this test")


def weighted_distinct(rng: random.Random, pool: list, weights: list[int], how_many: int) -> list:
    chosen: list = []
    while len(chosen) < how_many:
        pick = rng.choices(pool, weights=weights)[0]
        if pick not in chosen:
            chosen.append(pick)
    return chosen


def write_list(path: Path, rows: list[tuple]) -> Path:
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for number, (gene, cluster, label, item, source) in enumerate(rows, 1):
            writer.writerow({"truth_id": f"T{number}", "gene": gene, "cluster_id": cluster, "label": label, "intervention_id": item[0], "therapeutic_id": "", "source": source})
    return path


def build_world(tmp_path: Path) -> dict:
    """Two lists made up from one seed: forty genes in twenty disease groups, and twenty more in ten groups whose treatments are counted for popularity over both lists.
    Twelve genes of their own stand for the published CDG records. Every gene has leads from four methods.

    The decoys are items that no list names, so a method that only ever shows them has no hit however many leads it has.
    """
    rng = random.Random(20261207)
    lowering = random.Random(20261209)       # the register lowers a few leads; its own stream, so the rest of the world is the same world
    every_drug, every_nutrient = resolvable(DRUG, SIZES[DRUG]), resolvable(NUTRIENT, SIZES[NUTRIENT])
    drugs, decoy_drugs = every_drug[:30], every_drug[30:]
    nutrients, decoy_nutrients = every_nutrient[:16], every_nutrient[16:]
    pool = {DRUG: (drugs, decoy_drugs), NUTRIENT: (nutrients, decoy_nutrients)}
    drug_weights = [6, 6, 5, 5, 4, 4, 4, 3, 3, 3, 3, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
    nutrient_weights = [5, 4, 4, 3, 3, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1]
    genes = [f"SYN{number:02d}" for number in range(1, 61)]
    cdg_genes = [f"SYNCDG{number:02d}" for number in range(1, 13)]

    rows_of = {"toy": [], "toy2": []}
    known_by_gene, harmful_item = {}, {}
    for number, gene in enumerate(genes):
        name = "toy" if number < 40 else "toy2"
        cluster = f"C{number // 2 + 1:02d}"
        known = {DRUG: weighted_distinct(rng, drugs, drug_weights, rng.randint(1, 3)) if rng.random() < 0.85 else [],
                 NUTRIENT: weighted_distinct(rng, nutrients, nutrient_weights, rng.randint(1, 2)) if rng.random() < 0.55 else []}
        known_by_gene[gene] = known
        for track in (DRUG, NUTRIENT):
            for item in known[track]:
                rows_of[name].append((gene, cluster, rng.choice(["positive_strict", "positive_weak"]), item, rng.choice(SOURCES)))
        if rng.random() < 0.3:
            harmful_item[gene] = rng.choice([item for item in drugs if item not in known[DRUG]])
            rows_of[name].append((gene, cluster, rng.choice(["contraindicated", "no_benefit"]), harmful_item[gene], rng.choice(SOURCES)))
    older, newer = write_list(tmp_path / "toy.csv", rows_of["toy"]), write_list(tmp_path / "toy2.csv", rows_of["toy2"])
    key_of_older = truth.build({"toy": older})
    key_of_newer = truth.build({"toy2": newer}, popularity_from={"toy": older, "toy2": newer})
    popularity_of_newer = truth.build({"toy": older, "toy2": newer})

    # What each method shows. A lead may be one that more than one method said, with strengths that tie on purpose.
    kinds = ["alpha/A1", "alpha/A2", "beta/B1", "beta/B2", "gamma/G1", "delta/D1"]
    kind_weights = [30, 20, 25, 10, 25, 30]
    leads: dict[tuple[str, str], list[Nomination]] = {}
    for gene in genes + cdg_genes:
        for track in (DRUG, NUTRIENT):
            real, decoys = pool[track]
            wanted = known_by_gene.get(gene, {}).get(track, [])
            shown, used = [], set()
            for _ in range(rng.randint(3, 8)):
                kind = rng.choices(kinds, weights=kind_weights)[0]
                if kind in ("beta/B2", "gamma/G1"):
                    candidates = [item for item in decoys if item not in used]
                elif track == DRUG and gene in harmful_item and harmful_item[gene] not in used and rng.random() < 0.3:
                    candidates = [harmful_item[gene]]
                elif wanted and rng.random() < 0.3:
                    candidates = [item for item in wanted if item not in used]
                else:
                    candidates = [item for item in real if item not in used]
                if not candidates:
                    continue
                item = rng.choice(candidates)
                used.add(item)
                method, _, grade = kind.partition("/")
                also_by = tuple(sorted({other for other in ("alpha/A2", "beta/B1", "alpha/A1") if not other.startswith(method) and rng.random() < 0.15}))
                grades = {module.METHOD: module.GRADES for module in METHODS}[method]
                shown_at = grades[min(grades.index(grade) + 1, len(grades) - 1)] if lowering.random() < 0.15 else grade
                shown.append(Nomination(candidate=Candidate(gene=gene, track=track, item=item[1], method=method, grade=grade, because="made up for a test",
                                                            strength=round(rng.uniform(0, 3), 1), also_by=also_by), grade=shown_at))
            leads[(gene, track)] = shown

    def leads_for(gene: str, track: str) -> list:
        return list(leads.get((gene, track), []))

    def keep_the_order(found: list) -> list:
        return found

    first = measure.measure(key_of_older, key_of_older, leads_for, METHODS, SIZES, order_leads=keep_the_order)
    second = measure.measure(key_of_newer, popularity_of_newer, leads_for, METHODS, SIZES, order_leads=keep_the_order)
    record = {gene: frozenset({(DRUG, drugs[number % len(drugs)][1]), (NUTRIENT, nutrients[number % len(nutrients)][1])}) for number, gene in enumerate(cdg_genes)}
    check = cdg_check.check(key_of_older, leads_for, METHODS, record=record, order_leads=keep_the_order, popularity_lists=("toy",))

    def tagged(rows: list[dict], family: str) -> list[dict]:
        return [{**row, "family": family} for row in rows]

    development = {**first["report"], "family": "development", "popularity_over": ["toy"]}
    seen = {**second["report"], "family": "seen_before", "popularity_over": ["toy", "toy2"]}
    cdg = {name: check[name] for name in ("label", "lists", "popularity_over", "records", "tracks")}

    def made(document: dict, *parts: tuple[dict, str]) -> dict:
        return {"document": json.loads(json.dumps(document)),
                "leads": pd.DataFrame([row for part, family in parts for row in tagged(part["leads"], family)]),
                "answers": pd.DataFrame([row for part, family in parts for row in tagged(part["answers"], family)])}

    alone = made({"list": development, "the_published_cdg_records": cdg}, (first, "development"), (check, cdg_check.BLOCK))
    alone["score"] = made({"lists": {"development": development, "seen_before": seen}, "the_published_cdg_records": cdg}, (first, "development"), (second, "seen_before"), (check, cdg_check.BLOCK))
    return alone


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    return build_world(tmp_path_factory.mktemp("toy_world"))


NAMES = {"development": ("development.json", "development_leads.csv.gz", "development_answers.csv.gz"), "score": ("results.json", "test_leads.csv.gz", "test_answers.csv.gz")}


def put(folder: Path, document: dict, leads: pd.DataFrame, answers: pd.DataFrame, which: str = "development") -> Path:
    """The three files the recount reads, written as the scorer writes them, with the rows in an order of their own so that nothing can depend on it."""
    folder.mkdir(parents=True, exist_ok=True)
    report, leads_name, answers_name = NAMES[which]
    (folder / report).write_text(json.dumps(document, indent=2, sort_keys=True), encoding="utf-8")
    leads.sample(frac=1, random_state=3).to_csv(folder / leads_name, index=False)
    answers.sample(frac=1, random_state=4).to_csv(folder / answers_name, index=False)
    return folder


def recounted(recount, folder: Path, capsys, which: str = "development") -> tuple[int, str]:
    status = recount.main([which, "--folder", str(folder)])
    return status, capsys.readouterr().out


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The script is independent, and it agrees where the scorer is right
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_script_uses_nothing_of_the_package_it_checks():
    """Two readers of one specification are only two readers if neither read the other's code."""
    from conftest import RECOUNT_SCRIPT

    if not RECOUNT_SCRIPT.is_file():
        pytest.skip("the recount script is not beside this package")
    tree = ast.parse(RECOUNT_SCRIPT.read_text(encoding="utf-8"))
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imported |= {alias.name.partition(".")[0] for alias in node.names}
        elif isinstance(node, ast.ImportFrom):
            imported.add((node.module or "").partition(".")[0])
    assert imported <= {"__future__", "argparse", "hashlib", "json", "sys", "collections", "pathlib", "numpy", "pandas"}, imported


def every_card(world: dict):
    """Every card of every method, on every track of every list of the score, and of the check on the published records: (list, track, name, card)."""
    document = world["score"]["document"]
    for name, report in {**document["lists"], "the_published_cdg_records": document["the_published_cdg_records"]}.items():
        for track, found in report["tracks"].items():
            for method, card in {**found["methods"], measure.TOGETHER: found[measure.TOGETHER]}.items():
                yield name, track, method, card, found


def test_the_world_made_for_the_test_runs_every_path_of_the_arithmetic(world):
    """If this world did not reach a path, agreement on it would prove nothing about that path."""
    document = world["score"]["document"]
    kinds = [found for report in document["lists"].values() for track in report["tracks"].values() for found in track["kinds"].values()]
    assert any(found["enough_to_tell"] and found["hits"] > 0 for found in kinds), "a range from resampling"
    assert any(found["enough_to_tell"] and found["hits"] == 0 for found in kinds), "a kind with no hit and enough leads to say so"
    gamma = world["document"]["list"]["tracks"][DRUG]["kinds"]["gamma/G1"]
    assert gamma["enough_to_tell"] and gamma["high"] == round(3 / gamma["leads"], 6), "the upper end of a kind with no hit is the rule of three"
    assert any(found["leads"] and not found["enough_to_tell"] and found["hits"] == 0 for found in kinds), "a kind with leads, none right and too few to say"
    assert any(found["leads"] and found["hits"] > 0 and not found["enough_to_tell"] and found["rate"] is None and found["lift"] is None for found in kinds), "a kind with a known treatment and too few leads: counts, no rate"
    assert all((found["rate"] is not None) == found["enough_to_tell"] for found in kinds), "a rate is printed exactly when there are enough leads to tell"
    assert any(found["leads"] == 0 for found in kinds), "a kind that nothing was given"
    assert {found["label"] for found in kinds} == {"better than guessing", "not distinguishable from guessing", "too few to tell", "cannot be tested"}
    cards = list(every_card(world))
    assert any(card["slot_swap"]["gained"] > 0 for *_, card, _found in cards) and any(card["slot_swap"]["lost"] > 0 for *_, card, _found in cards), "genes gained and genes lost"
    assert all(sum(card["hits_by_tier"].values()) == card["base_rate"]["hits"] for *_, card, _found in cards), "every hit is in one tier"
    assert {tier for *_, card, _found in cards for tier, count in card["hits_by_tier"].items() if count} == {"one", "two or three", "four or more"}, "a hit in every tier"
    assert any(count for *_, found in cards for count in found["harmful_shown_in_the_first_ten"].values()), "a harmful treatment shown"
    assert any(card["particular"]["found"] > 0 for *_, card, _found in cards), "an answer particular to one disease found"
    assert any(card["compared_with_the_common_list"]["difference"] != 0 for *_, card, _found in cards), "a method that differs from the common list, so the sign-flip draws have something to flip"
    ties = world["leads"][world["leads"]["track"] == DRUG].groupby(["family", "gene", "strength"]).size()
    assert (ties > 1).any(), "leads whose strengths tie, so that the order within a method is settled by the item"
    assert world["leads"]["also_by"].fillna("").astype(str).str.len().gt(0).any(), "a lead that more than one method said"
    assert set(world["leads"]["family"]) == {"development", "cdg_published"}
    assert any(found["lowered_by_the_register"] > 0 for found in kinds) and any(found["lowered_by_the_register"] == 0 for found in kinds), "kinds with a lead the register lowered, and kinds with none"
    assert (world["leads"]["grade_shown"] != world["leads"]["kind"].str.partition("/")[2]).any(), "a lead shown at a grade lower than the one its method gave"


def test_the_recount_gives_a_range_that_lies_below_chance_the_word_it_is_worse_than_guessing(recount):
    """Ten disease groups, each with five leads of which none was right and chance would have found one: the range of the lift is entirely below one."""
    worse = recount.base_rate({f"G{number}": (5, 0, 1.0) for number in range(10)}, True)
    assert worse["label"] == "worse than guessing" and worse["lift"] == 0 and worse["high"] == pytest.approx(3 / 50)
    level = recount.base_rate({f"G{number}": (5, 2 if number % 2 else 0, 1.0) for number in range(10)}, True)
    assert level["lift"] == pytest.approx(1.0), "as many known treatments as chance would have found, in groups that differ"
    assert level["label"] == "not distinguishable from guessing"
    better = recount.base_rate({f"G{number}": (5, 3, 0.5) for number in range(10)}, True)
    assert better["label"] == "better than guessing" and better["lift"] == pytest.approx(6.0)
    assert recount.base_rate({"G1": (5, 3, 0.5)}, True)["label"] == "too few to tell"
    assert recount.base_rate({f"G{number}": (5, 3, 0.5) for number in range(10)}, False)["label"] == "cannot be tested"
    nothing = recount.base_rate({}, True)
    assert nothing["leads"] == 0 and nothing["rate"] is None and nothing["label"] == "too few to tell"


def test_every_recounted_figure_agrees_on_a_world_made_up_for_the_test(recount, world, tmp_path, capsys):
    folder = put(tmp_path, world["document"], world["leads"], world["answers"])
    status, out = recounted(recount, folder, capsys)
    assert status == 0, out
    assert "every one agrees" in out
    figures = int(out.split("recounted ")[1].split(" figures")[0].replace(",", ""))
    assert figures > 1500, f"only {figures} figures were compared, so most of a card went unchecked"


def test_a_score_of_several_lists_is_recounted_with_popularity_counted_over_the_older_lists_the_report_names(recount, world, tmp_path, capsys):
    """The second list's answers are tiered, and its common list is made, from how many disease groups used each treatment in this list and in the older one, so the recount needs the older list's rows."""
    score = world["score"]
    status, out = recounted(recount, put(tmp_path, score["document"], score["leads"], score["answers"], "score"), capsys, "score")
    assert status == 0, out
    assert "every one agrees" in out
    assert {"development", "seen_before"} == set(score["document"]["lists"])
    assert set(score["leads"]["family"]) == {"development", "seen_before", "cdg_published"}


def test_a_change_in_an_older_list_changes_what_the_newer_list_is_recounted_to_be(recount, world, tmp_path):
    """If the recount took each list's popularity from that list alone it would agree with a scorer that did the same, so the older list's answers are taken away and the newer list must disagree."""
    score = world["score"]
    answers = score["answers"]
    older = answers[(answers["family"] == "development") & (answers["says"] == "known_treatment") & (answers["track"] == DRUG)]
    folder = put(tmp_path / "untouched", score["document"], score["leads"], answers, "score")
    leads, intact = recount.read_table(folder / "test_leads.csv.gz"), recount.read_table(folder / "test_answers.csv.gz")
    fewer = recount.read_table(put(tmp_path / "fewer", score["document"], score["leads"], answers.drop(older.index[:8]), "score") / "test_answers.csv.gz")
    newer = score["document"]["lists"]["seen_before"]
    bad = recount.Disagreements()
    recount.recount_family(bad, "seen_before", newer, leads, intact)
    assert bad.found == [], "the control: with every older answer present the newer list agrees"
    recount.recount_family(bad, "seen_before", newer, leads, fewer)
    assert bad.found, "without them it does not"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# It finds a difference in the report
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def at(document: dict, steps: tuple[str, ...]) -> tuple[dict, str]:
    """The container of a figure and the name of the figure in it. A kind is named "alpha/A1", so a path is a tuple of names and is never split on a slash."""
    node = document
    for step in steps[:-1]:
        node = node[step]
    return node, steps[-1]


LIST = ("list", "tracks", DRUG)
CHANGES = {
    "a count of leads of a method": ((*LIST, "methods", "alpha", "base_rate", "leads"), 1),
    "a count of hits of a method": ((*LIST, "methods", "alpha", "base_rate", "hits"), 1),
    "the rate of a kind": ((*LIST, "kinds", "alpha/A1", "rate"), 0.01),
    "the low end of the range of a kind": ((*LIST, "kinds", "alpha/A1", "low"), 0.01),
    "the upper end of the range of the method that is only ever wrong": ((*LIST, "methods", "gamma", "base_rate", "high"), 0.05),
    "the lift of a method": ((*LIST, "methods", "alpha", "base_rate", "lift"), 0.1),
    "the label of a kind": ((*LIST, "kinds", "alpha/A1", "label"), "a label nobody gave"),
    "the share in the first ten": ((*LIST, "methods", "alpha", "share_in_first_ten", "share"), 0.01),
    "the genes with one in the first ten": ((*LIST, "methods", "alpha", "share_in_first_ten", "genes_with_one"), 1),
    "the difference from the common list": ((*LIST, "methods", "alpha", "compared_with_the_common_list", "difference"), 0.01),
    "the p value of the difference": ((*LIST, "methods", "alpha", "compared_with_the_common_list", "p"), 0.1),
    "the genes gained by the slot swap": ((*LIST, "methods", "alpha", "slot_swap", "gained"), 1),
    "the net share of the slot swap": ((*LIST, "methods", "alpha", "slot_swap", "net_share"), 0.02),
    "the answers particular to one disease": ((*LIST, "methods", "alpha", "particular", "found"), 1),
    "the answers of one tier": ((*LIST, "methods", "alpha", "tiers", "four or more", "found"), 1),
    "the hits of one tier": ((*LIST, "methods", "alpha", "hits_by_tier", "one"), 1),
    "the common list": ((*LIST, measure.COMMON, "share_in_first_ten", "share"), 0.01),
    "a tier of the common list": ((*LIST, measure.COMMON, "tiers", "one", "genes"), 1),
    "what was shown that is harmful": ((*LIST, "harmful_shown_in_the_first_ten", measure.TOGETHER), 1),
    "the chance of ten": ((*LIST, "chance_of_ten"), 0.01),
    "the count of the leads of a kind that the register lowered": ((*LIST, "kinds", "alpha/A1", "lowered_by_the_register"), 1),
    "the count of genes tested": (("list", "tracks", NUTRIENT, "genes_tested"), 1),
    "a figure of the check on the published CDG records": (("the_published_cdg_records", "tracks", DRUG, measure.TOGETHER, "base_rate", "hits"), 1),
}


@pytest.mark.parametrize("what", sorted(CHANGES))
def test_a_figure_that_was_changed_in_the_report_is_found(recount, world, tmp_path, capsys, what):
    steps, change = CHANGES[what]
    document = copy.deepcopy(world["document"])
    node, last = at(document, steps)
    assert node[last] is not None, f"{what} has no figure in this world, so a change in it would be a change from nothing"
    node[last] = change if isinstance(change, str) else node[last] + change
    status, out = recounted(recount, put(tmp_path, document, world["leads"], world["answers"]), capsys)
    assert status == 1, f"a change in {what} was not found"
    assert "recounted" in out and "reported" in out


def test_the_same_report_unchanged_is_not_found_different_by_the_check_above(recount, world, tmp_path, capsys):
    """The control for the changes above: the same copy and the same writing, with nothing changed, agrees."""
    document = copy.deepcopy(world["document"])
    status, out = recounted(recount, put(tmp_path, document, world["leads"], world["answers"]), capsys)
    assert status == 0, out


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# It finds a difference in the tables, and in a table that is not what it was written as
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_lead_marked_right_that_is_not_a_known_treatment_is_found(recount, world, tmp_path, capsys):
    leads = world["leads"].copy()
    index = leads[(leads["family"] == "development") & (leads["track"] == DRUG) & (leads["hit"] == 0)].index[0]
    leads.loc[index, "hit"] = 1
    status, out = recounted(recount, put(tmp_path, world["document"], leads, world["answers"]), capsys)
    assert status == 1 and "marked 1 but the answers say 0" in out


def test_a_known_treatment_marked_wrong_is_found(recount, world, tmp_path, capsys):
    leads = world["leads"].copy()
    index = leads[(leads["family"] == "development") & (leads["track"] == DRUG) & (leads["hit"] == 1)].index[0]
    leads.loc[index, "hit"] = 0
    status, out = recounted(recount, put(tmp_path, world["document"], leads, world["answers"]), capsys)
    assert status == 1 and "marked 0 but the answers say 1" in out


def test_a_lead_given_the_wrong_tier_or_the_wrong_chance_is_found(recount, world, tmp_path, capsys):
    leads = world["leads"].copy()
    index = leads[(leads["family"] == "development") & (leads["track"] == DRUG) & (leads["hit"] == 1)].index[0]
    leads.loc[index, "tier"] = "one" if leads.loc[index, "tier"] != "one" else "four or more"
    status, out = recounted(recount, put(tmp_path, world["document"], leads, world["answers"]), capsys)
    assert status == 1 and "tier" in out
    leads = world["leads"].copy()
    leads.loc[leads[(leads["family"] == "development") & (leads["track"] == DRUG)].index[0], "chance"] = 0.5
    status, out = recounted(recount, put(tmp_path / "chance", world["document"], leads, world["answers"]), capsys)
    assert status == 1 and "chance" in out


def test_a_lead_shown_at_a_grade_its_method_never_gave_or_a_better_one_is_found(recount, world, tmp_path, capsys):
    leads = world["leads"].copy()
    own = leads[(leads["family"] == "development") & (leads["track"] == DRUG) & (leads["kind"] == "alpha/A2") & (leads["grade_shown"] == "A2")].index[0]
    leads.loc[own, "grade_shown"] = "A1"
    status, out = recounted(recount, put(tmp_path, world["document"], leads, world["answers"]), capsys)
    assert status == 1 and "neither the grade its method gave" in out, "the register only lowers a lead"
    leads = world["leads"].copy()
    leads.loc[own, "grade_shown"] = "B2"
    status, out = recounted(recount, put(tmp_path / "other", world["document"], leads, world["answers"]), capsys)
    assert status == 1 and "neither the grade its method gave" in out, "and a grade of another method is no grade of this one"


def test_a_lead_lowered_in_the_table_and_not_in_the_report_is_found(recount, world, tmp_path, capsys):
    leads = world["leads"].copy()
    own = leads[(leads["family"] == "development") & (leads["track"] == DRUG) & (leads["kind"] == "alpha/A1") & (leads["grade_shown"] == "A1")].index[0]
    leads.loc[own, "grade_shown"] = "A3"
    status, out = recounted(recount, put(tmp_path, world["document"], leads, world["answers"]), capsys)
    assert status == 1 and "lowered_by_the_register" in out


KNOWN = pd.DataFrame({"block": ["development"] * 6 + ["block_b"] * 4, "resource": ["ChEMBL", "ChEMBL", "GeneReviews", "GeneReviews", "GeneReviews", "DDIEM", "ChEMBL", "GeneReviews", "DDIEM", "DDIEM"]})
OVERLAPS = {
    "catalogue": {"sources": {"ChEMBL": 80, "ChEBI": 20}, "flags": [{"resource": "ChEMBL", "answers_from_it": 3, "answers": 10}]},
    "ancestry": {
        "borrowed": [{"resource": "block B", "answers_from_it": 4, "answers": 10, "reads_the_list_itself": True}],
        "target": [{"resource": "ChEMBL", "answers_from_it": 3, "answers": 10, "reads_the_list_itself": False}],
        "supply": [],
    },
}


def overlaps_found(recount, report: dict) -> list[str]:
    bad = recount.Disagreements()
    recount.recount_overlaps(bad, "a list", report, KNOWN)
    return bad.found


def test_what_a_method_and_the_catalogue_share_with_the_answers_is_recounted_from_where_each_answer_came_from(recount):
    assert overlaps_found(recount, OVERLAPS) == []


def test_a_method_said_to_have_read_every_answer_when_it_read_one_list_is_found(recount):
    """The count that was wrong in the first draft: a method that reads block B was said to have read the answers of every list of its family."""
    report = copy.deepcopy(OVERLAPS)
    report["ancestry"]["borrowed"][0]["answers_from_it"] = 10
    found = overlaps_found(recount, report)
    assert len(found) == 1 and "borrowed flag block B answers from it" in found[0] and "recounted 4, reported 10" in found[0]


def test_a_wrong_count_of_a_shared_resource_a_flag_that_is_missing_and_a_list_nobody_knows_are_found(recount):
    report = copy.deepcopy(OVERLAPS)
    report["ancestry"]["target"][0]["answers_from_it"] = 2
    assert any("target flag ChEMBL answers from it" in line for line in overlaps_found(recount, report))
    report = copy.deepcopy(OVERLAPS)
    report["catalogue"]["flags"] = []
    assert any("catalogue sources that the answers share and the report does not flag" in line and "ChEMBL" in line for line in overlaps_found(recount, report))
    report = copy.deepcopy(OVERLAPS)
    report["catalogue"]["flags"][0]["answers"] = 11
    assert any("catalogue ChEMBL answers" in line for line in overlaps_found(recount, report))
    report = copy.deepcopy(OVERLAPS)
    report["ancestry"]["borrowed"][0]["resource"] = "block Z"
    assert any("a list this recount does not know: block Z" in line for line in overlaps_found(recount, report))


# The list that was built after the freeze names its sources and not the resources they draw on, and an answer that both sources support names both.
THE_NEW_LIST = pd.DataFrame({"block": ["block_e"] * 5, "resource": ["DrugCentral", "DrugCentral", "MeDIC", "DrugCentral + MeDIC", "DrugCentral + MeDIC"]})
THE_NEW_LIST_REACHES = {"DrugCentral": 4, "MeDIC": 3, "FDA labels and approvals": 5, "EMA assessment reports": 5, "Every Cure MATRIX": 3}
OVERLAPS_OF_THE_NEW_LIST = {
    "catalogue": {"sources": {"Every Cure MATRIX": 10, "ChEMBL": 80}, "flags": [{"resource": "Every Cure MATRIX", "answers_from_it": 3, "answers": 5}]},
    "ancestry": {
        "matrix": [{"resource": resources.FDA, "answers_from_it": 5, "answers": 5, "reads_the_list_itself": False}, {"resource": resources.EMA, "answers_from_it": 5, "answers": 5, "reads_the_list_itself": False},
                   {"resource": resources.MATRIX, "answers_from_it": 3, "answers": 5, "reads_the_list_itself": False}],
        "target": [],
    },
}


def overlaps_of_the_new_list(recount, report: dict) -> list[str]:
    bad = recount.Disagreements()
    recount.recount_overlaps(bad, "the new list", report, THE_NEW_LIST)
    return bad.found


def test_an_answer_counts_for_every_resource_its_source_draws_on_and_once_however_many_of_its_sources_reach_it(recount):
    assert recount.answers_reaching(THE_NEW_LIST) == THE_NEW_LIST_REACHES, "the two answers that both sources support count once for the FDA, which both draw on"
    older = recount.answers_reaching(KNOWN)
    assert older == KNOWN["resource"].value_counts().to_dict(), "for a list whose answers name the resource itself the count is the plain count of each name"


def test_a_method_that_reads_what_a_source_of_the_new_list_draws_on_is_recounted_to_share_that_source_with_the_answers_it_was_taken_from(recount):
    assert overlaps_of_the_new_list(recount, OVERLAPS_OF_THE_NEW_LIST) == []
    literal = copy.deepcopy(OVERLAPS_OF_THE_NEW_LIST)
    literal["ancestry"]["matrix"][0]["answers_from_it"] = 0
    found = overlaps_of_the_new_list(recount, literal)
    assert len(found) == 1 and "matrix flag FDA labels and approvals answers from it" in found[0] and "recounted 5, reported 0" in found[0], "a count that does not follow the source to what it draws on is found"
    twice = copy.deepcopy(OVERLAPS_OF_THE_NEW_LIST)
    twice["ancestry"]["matrix"][2]["answers_from_it"] = 5
    assert any("matrix flag Every Cure MATRIX answers from it" in line and "recounted 3, reported 5" in line for line in overlaps_of_the_new_list(recount, twice)), "only the answers of the source that draws on it"
    unflagged = copy.deepcopy(OVERLAPS_OF_THE_NEW_LIST)
    unflagged["catalogue"]["flags"] = []
    assert any("catalogue sources that the answers share and the report does not flag" in line and "Every Cure MATRIX" in line for line in overlaps_of_the_new_list(recount, unflagged)), "a source of the catalogue that the answers reach only through another is still one the report must flag"


def test_the_table_of_what_each_source_draws_on_is_the_package_s_table_so_that_a_change_in_one_is_found_in_the_other(recount):
    """The recount copies the facts and none of the code. If the package's table changes and this one does not, the recount disagrees with the score and a person decides which is right; this finds it earlier."""
    assert recount.SOURCES_DRAW_ON == {source: tuple(draws) for source, draws in resources.DRAWS_ON.items()}
    assert recount.ANSWER_SOURCES_JOINED_BY == resources.JOINED


def test_leads_dropped_from_a_table_are_found_which_is_what_a_cap_does(recount, world, tmp_path, capsys):
    """Version 7 kept at most five leads of a disease group, the right ones first. The figures it published were worked out from what was kept, and not one of the files it wrote could show it."""
    leads = world["leads"]
    drop = leads[(leads["family"] == "development") & (leads["track"] == DRUG) & (leads["kind"] == "alpha/A1") & (leads["hit"] == 0)].index[:3]
    status, out = recounted(recount, put(tmp_path, world["document"], leads.drop(drop), world["answers"]), capsys)
    assert status == 1 and "alpha" in out


def test_the_places_of_the_leads_of_a_gene_must_be_one_to_how_many_there_are(recount, world, tmp_path, capsys):
    leads = world["leads"].copy()
    index = leads[(leads["family"] == "development") & (leads["track"] == DRUG) & (leads["place"] == 2)].index[0]
    leads.loc[index, "place"] = 9
    status, out = recounted(recount, put(tmp_path, world["document"], leads, world["answers"]), capsys)
    assert status == 1 and "the places of its leads are not 1 to" in out


def test_an_answer_that_was_changed_is_found(recount, world, tmp_path, capsys):
    answers = world["answers"].copy()
    index = answers[(answers["family"] == "development") & (answers["track"] == DRUG) & (answers["says"] == "known_treatment")].index[0]
    answers.loc[index, "says"] = "harmful_or_failed"
    status, out = recounted(recount, put(tmp_path, world["document"], world["leads"], answers), capsys)
    assert status == 1


def test_the_tables_are_put_back_from_shards_and_a_shard_that_does_not_hash_to_its_index_is_refused(recount, world, tmp_path, capsys):
    folder = put(tmp_path, world["document"], world["leads"], world["answers"])
    leads_path = folder / "development_leads.csv.gz"
    table = pd.read_csv(leads_path, dtype=str, keep_default_na=False)
    half = len(table) // 2
    shards = []
    for number, piece in enumerate((table.iloc[:half], table.iloc[half:]), 1):
        name = f"development_leads.part{number:03d}.csv.gz"
        piece.to_csv(folder / name, index=False)
        shards.append({"name": name, "rows": len(piece), "sha256": hashlib.sha256((folder / name).read_bytes()).hexdigest()})
    leads_path.unlink()
    index = folder / "development_leads.csv.gz.shards.json"
    index.write_text(json.dumps({"table": leads_path.name, "rows": len(table), "shards": shards}), encoding="utf-8")
    status, out = recounted(recount, folder, capsys)
    assert status == 0 and "every one agrees" in out, out
    (folder / shards[0]["name"]).write_bytes((folder / shards[0]["name"]).read_bytes() + b"\n")
    with pytest.raises(SystemExit, match="does not hash to what"):
        recount.main(["development", "--folder", str(folder)])


def test_the_same_numbers_to_the_rounding_of_the_report_are_not_a_difference_and_anything_more_is(recount):
    bad = recount.Disagreements()
    bad.check("a rate", 0.1234564, 0.123456)
    bad.check("a count", 12, 12)
    bad.check("nothing", None, None)
    assert bad.found == [] and bad.compared == 3
    bad.check("a rate that is off", 0.123, 0.124)
    bad.check("a count that is off", 12, 13)
    bad.check("a figure that is missing from one", None, 0.0)
    bad.check("a label", "too few to tell", "better than guessing")
    assert len(bad.found) == 4
