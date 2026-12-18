"""What a review after the score found, held to the published tables, so that the sentences that say it cannot go stale.

The benchmark is scored once, so nothing found afterwards is put right in what was scored. It is written in `KNOWN_DEFECTS.md` and in the limits of the report, and a sentence there is only as good as the count under it.
Each test below recounts one of those counts from the published tables and from the frozen code, with the package's own estimators, and holds the sentence to it.
The counts that need a list built again from its sources (the parent links of the first look) or a computation that the package does not make (the coverage of the ranges by simulation, the hits that rest on a split complex, the correction for the number of figures) were made in a scratch copy, are in the journey, and are held by no test.
A test that pins a defect of a frozen module says so, because the module cannot change until a new release, and the release that mends it is to replace the test and not to keep it.
When a table changes in a new release these fail, and the sentence they stand under is to be looked at again before the test is changed.
"""
from __future__ import annotations

import json
import re

import pandas as pd
import pytest

from rp8 import known, library, nominate, paths, relations, rules, universe
from rp8.benchmark import estimators as est
from rp8.benchmark import score
from rp8.docs import build_docs
from rp8.engines import transcription
from rp8.tables import build

needs_the_scored_tables = pytest.mark.skipif(
    not paths.SCORED_MARKER.is_file() or not (paths.BENCHMARK_OUTPUTS / "test_leads.csv.gz").is_file() or not (paths.RANK_OUTPUTS / "leads.csv.gz").is_file(),
    reason="the benchmark has not been scored in this tree",
)

# The three methods that the limit of the report names: the one that reads a public matching model, the one that acts on the gene's own protein and the one that acts on a protein linked to it.
THREE = {"matrix", "target", "suppressor"}


def read(folder, name: str, **how) -> pd.DataFrame:
    return pd.read_csv(folder / name, dtype=str, keep_default_na=False, **how)


def first_look_leads() -> pd.DataFrame:
    """Every lead that was scored on the first look on medicines, with the methods that proposed it, whether it is credited to one of them or only shared."""
    leads = read(paths.BENCHMARK_OUTPUTS, "test_leads.csv.gz")
    leads = leads[(leads["family"] == "first_look") & (leads["track"] == "drug")].copy()
    leads["method"] = leads["kind"].str.split("/").str[0]
    leads["hit"] = leads["hit"].astype(int)
    leads["chance"] = leads["chance"].astype(float)
    leads["proposers"] = [{method, *(part.strip().split("/")[0] for part in re.split(r"[;,]", shared) if part.strip())} for method, shared in zip(leads["method"], leads["also_by"], strict=True)]
    return leads


def estimate(leads: pd.DataFrame) -> est.Estimate:
    return est.estimate({group: est.tally(part["hit"].tolist(), part["chance"].tolist()) for group, part in leads.groupby("group")})


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# "On the first look, most of the hits come from leads that only three methods proposed"
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_scored_tables
def test_most_hits_of_the_first_look_on_medicines_are_on_leads_that_only_three_methods_proposed_and_the_leads_of_all_the_others_cannot_be_told_from_guessing():
    methods = {module.METHOD for module in nominate.METHODS}
    others = methods - THREE
    assert THREE < methods and len(others) == 10
    leads = first_look_leads()
    whole = estimate(leads)
    assert whole.hits == leads["hit"].sum() and whole.enough_to_tell and whole.lift_low > 1.0, "the pooled figure is better than guessing, which is what the pages say first"
    only_three = leads[leads["proposers"].map(lambda found: not found & others)]
    assert only_three["hit"].sum() > leads["hit"].sum() / 2, "and most of its hits are on leads that only those three proposed"
    the_rest = estimate(leads[leads["proposers"].map(lambda found: bool(found & others))])
    assert the_rest.enough_to_tell and the_rest.lift_low <= 1.0 <= the_rest.lift_high, "while the leads that any of the other ten proposed, taken together, cannot be told apart from guessing"


@needs_the_scored_tables
def test_two_of_the_three_methods_make_no_lead_for_any_cdg_gene_and_the_third_does_and_is_flagged_for_what_some_answers_come_from():
    leads = read(paths.RANK_OUTPUTS, "leads.csv.gz", usecols=["gene", "method", "also_proposed_by"])
    cdg = set(universe.cdg_genes())

    def genes_of(method: str) -> set[str]:
        shared = leads["also_proposed_by"].map(lambda text: method in {part.strip().split("/")[0] for part in re.split(r"[;,]", text)})
        return set(leads[(leads["method"] == method) | shared]["gene"])

    assert not genes_of("target") & cdg and not genes_of("suppressor") & cdg
    assert genes_of("matrix") & cdg
    flagged = json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))["lists"]["first_look"]["tracks"]["drug"]["ancestry"]
    assert flagged["matrix"] and flagged["matrix"][0]["says"].startswith("Possible leakage") and not flagged["target"], "the third is flagged on the first look, and the page says so beside its figures"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# "Some of the known medicines on the first look are ones that the rules never offer for any gene"
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def removed_for_every_gene(items: dict) -> set[str]:
    """The items that the register removes whatever the gene: asked about a gene that no rule is written for, only the rules that do not look at the gene can remove anything."""
    return {key for key, item in items.items() if rules.removed_by(rules.judge("NO_SUCH_GENE", item))}


@needs_the_scored_tables
def test_a_third_of_the_known_medicines_of_the_first_look_are_ones_the_register_removes_for_every_gene_and_the_older_lists_hold_almost_none_and_chance_counts_them_all():
    items = library.items(library.DRUG)
    gone = removed_for_every_gene(items)
    answers = read(paths.BENCHMARK_OUTPUTS, "test_answers.csv.gz")
    answers = answers[(answers["track"] == "drug") & (answers["says"] == "known_treatment")]

    def share_removed(family: str) -> float:
        wanted = [item for item in answers[answers["family"] == family]["item"] if item in items]
        return sum(1 for item in wanted if item in gone) / len(wanted)

    assert 0.25 < share_removed("first_look") < 0.5
    assert share_removed("development") < 0.05 and share_removed("seen_before") < 0.05
    first = answers[answers["family"] == "first_look"]
    cancer_only = {key for key in set(first["item"]) & gone if {d.rule.id for d in rules.removed_by(rules.judge("NO_SUCH_GENE", items[key]))} == {"harm.chemotherapy"}}
    assert len(cancer_only) >= len(set(first["item"]) & gone) - 1, "nearly all of them are chemotherapy"
    per_gene = first.groupby("gene")["item"].apply(lambda found: all(item in gone for item in found))
    assert sorted(per_gene[per_gene].index) == ["CTR9", "EWSR1", "INHBA", "TRIM28", "TRIP13"], "five genes of the first look have no known medicine that any method could offer"
    published = json.loads((paths.BENCHMARK_OUTPUTS / "results.json").read_text(encoding="utf-8"))["lists"]["first_look"]["tracks"]["drug"]
    assert published["catalogue_size"] == len(items), "the figure for chance is worked out over the whole catalogue, the items that no rule lets through included"


@needs_the_scored_tables
def test_counted_over_what_can_be_offered_the_figure_of_the_first_look_on_medicines_is_higher_and_counted_over_the_drug_track_alone_it_is_lower():
    """The three catalogues that chance can be counted over: the whole of it, as printed; the drug track, which is what is left when the items that the register moves to the nutrient track are taken out;
    and what the register can offer, which is that track less the items that it removes whatever the gene. A figure that counts answers must count over the same catalogue that it counts them in."""
    items = library.items(library.DRUG)
    live = {key for key in items if library.one_track(library.DRUG, key)[0] == library.DRUG}
    gone = removed_for_every_gene({key: items[key] for key in live})
    assert (len(items), len(live), len(gone)) == (3232, 3092, 204)
    answers = read(paths.BENCHMARK_OUTPUTS, "test_answers.csv.gz")
    answers = answers[(answers["family"] == "first_look") & (answers["track"] == "drug") & (answers["says"] == "known_treatment")]
    assert answers["item"].nunique() == 80 and len(set(answers["item"]) & gone) == 25 and set(answers["item"]) <= live
    wanted = answers.groupby("gene")["item"].apply(set).to_dict()
    leads = first_look_leads()

    def lift(size: int, offered: set[str] | None) -> float:
        tallies = {}
        for group, part in leads.groupby("group"):
            chances = [len(wanted[gene] if offered is None else wanted[gene] & offered) / size for gene in part["gene"]]
            tallies[group] = est.tally(part["hit"].tolist(), chances)
        return est.estimate(tallies).lift

    printed = estimate(leads).lift
    assert abs(lift(len(items), None) - printed) < 1e-3, "the first of the three is the figure that is printed, but for the rounding of the chance column of the table to eight places"
    over_the_track = lift(len(live), None)
    over_what_can_be_offered = lift(len(live) - len(gone), live - gone)
    assert over_the_track < printed < over_what_can_be_offered


@needs_the_scored_tables
def test_no_known_treatment_on_the_nutrient_track_is_on_an_item_that_the_register_removes_whatever_the_gene():
    """So the finding about medicines that nothing can find does not touch the nutrients of the first look or of any other list."""
    items = library.items(library.NUTRIENT)
    gone = removed_for_every_gene(items)
    assert 0 < len(gone) < len(items), "the register does remove some nutrients whatever the gene, so the absence below means something"
    answers = read(paths.BENCHMARK_OUTPUTS, "test_answers.csv.gz")
    answers = answers[(answers["track"] == "nutrient") & (answers["says"] == "known_treatment")]
    for family in ("first_look", "seen_before", "development"):
        wanted = [item for item in answers[answers["family"] == family]["item"] if item in items]
        assert wanted and not [item for item in wanted if item in gone], f"{family}: a known treatment is on an item that is removed for every gene"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# "genes whose proteins work together were sometimes put in different disease groups" (a defect of the frozen `known.py`)
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_genes_whose_proteins_form_one_small_complex_are_often_in_different_disease_groups_which_is_a_defect_of_the_frozen_grouping():
    """`known.group_of_gene` merges two groups only when none of the members of either has been merged elsewhere, so a complex that touches two groups is left in both.
    PROTOCOL.md section 2 says that the genes of one complex are one group, so the gene being asked about and its partner are not held out together as they should be.
    The module is frozen. A release that mends it replaces this test with one that says there is no pair left."""
    partners = relations._complex_partners()
    pairs = {tuple(sorted((gene, other))) for gene, others in partners.items() for other in others}
    split = [pair for pair in pairs if known.group(pair[0]) != known.group(pair[1])]
    assert (len(pairs), len(split)) == (8733, 3661)


@needs_the_scored_tables
def test_two_genes_are_named_by_two_symbols_in_two_lists_so_the_group_held_out_for_one_is_not_the_group_of_the_other():
    """HGNC:4177 is GBA1, which one list calls GBA, and HGNC:9689 is PTS, which one list calls PTPS. Each list gives the gene a group of its own.
    This asks which lists name a symbol and names no list: only the scorer and the tests of the guard may do that (`test_v8_scaffold.py`)."""
    named = score.genes_already_named()

    def lists_naming(symbol: str) -> set[str]:
        return {name for name, genes in named.items() if symbol in genes}

    for one, other in (("GBA", "GBA1"), ("PTPS", "PTS")):
        assert lists_naming(one) and lists_naming(other), f"{one} and {other} are both in a list"
        assert not lists_naming(one) & lists_naming(other), f"{one} and {other} are one gene, and no list names it by both symbols, so each list holds it out under one symbol only"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Other mistakes of the frozen code, each of which the review found and none of which can be put right before a new release
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_scored_tables
def test_two_real_drugs_lose_their_leads_to_the_rule_about_a_borrowed_record_because_one_row_of_an_item_that_borrows_is_enough():
    items = library.items(library.DRUG)
    real = [item for item in items.values() if item.name.upper() in ("KETOROLAC", "PINDOLOL")]
    assert len(real) == 2 and all(item.borrows_an_identifier and not item.identity_from_structure_only and not item.withdrawn for item in real)
    removed = read(paths.RANK_OUTPUTS, "removed.csv.gz")
    lost = removed[removed["removed_by"].str.contains("artefact.borrowed_record") & removed["name"].str.upper().isin(["KETOROLAC", "PINDOLOL"])]
    assert len(lost) == 31


def test_the_transcription_method_finds_a_drug_only_by_its_bare_chembl_identifier_so_a_fifth_of_the_rows_of_its_signatures_can_never_match():
    items = library.items(library.DRUG)
    by_identifier = transcription._item_of_drug_group()
    assert all(re.fullmatch(r"CHEMBL\d+", key) for key in by_identifier)
    frame = read(paths.ENGINE_CACHES, "perturbation_signatures.csv.gz")
    frame = frame[frame["n_studies"].astype(int) >= transcription.MIN_STUDIES]
    lost = frame[~frame["group_key"].isin(by_identifier)]
    assert (lost["group_key"].nunique(), frame["group_key"].nunique(), len(lost), len(frame)) == (314, 1563, 158772, 799409)
    assert sum(1 for key in lost["group_key"].unique() if key in items) == 90, "and ninety of those groups are the keys of items of the catalogue, which a lookup by item key would have found"
    shared = {}
    for key, item in items.items():
        if item.chembl_id:
            shared.setdefault(item.chembl_id, []).append(key)
    assert sum(1 for keys in shared.values() if len(keys) > 1) == 39, "and thirty-nine identifiers are held by more than one item, of which the lookup keeps the last"


@needs_the_scored_tables
def test_four_molecules_stand_on_both_tracks_under_two_names_and_for_four_genes_the_published_list_shows_one_of_them_twice():
    """The register moves a medicine to the nutrient track when it is spelled like a nutrient. Four molecules that the catalogues hold under two names are not, and a join on the whole InChIKey finds them.

    No list of answers is on one of them, so none of the leads on them that was scored is a hit, and for one gene the same molecule was scored once on each track.
    """
    moved = library.same_item_across_tracks()
    drugs, nutrients = library.items(library.DRUG), library.items(library.NUTRIENT)
    nutrient_items_of: dict[str, set[str]] = {}
    for item, keys in library.inchikeys_of_items(library.NUTRIENT).items():
        for key in keys:
            nutrient_items_of.setdefault(key, set()).add(item)
    twins = {}
    for item, keys in library.inchikeys_of_items(library.DRUG).items():
        found = {other for key in keys for other in nutrient_items_of.get(key, ())}
        if found and item not in moved:
            twins[item] = found
    assert sorted(drugs[item].name for item in twins) == ["MESNA", "aldehydo-L-arabinose", "estropipate", "sodium oxybate"]
    assert sorted(nutrients[other].name for others in twins.values() for other in others) == ["4-Hydroxy-Butyrate", "L-arabinose", "coenzyme M", "estrone 3-sulfate"]
    drug_side = set(twins)
    nutrient_side = {other for others in twins.values() for other in others}
    oxybate = next(item for item in twins if drugs[item].name == "sodium oxybate")
    (hydroxybutyrate,) = twins[oxybate]

    def genes(frame: pd.DataFrame, track: str, item: str) -> set[str]:
        return set(frame[(frame["track"] == track) & (frame["item"] == item)]["gene"])

    published = read(paths.RANK_OUTPUTS, "leads.csv.gz", usecols=["gene", "track", "item"])
    assert genes(published, "drug", oxybate) & genes(published, "nutrient", hydroxybutyrate) == {"ACAT1", "ALDH5A1", "PHYH", "TMLHE"}, "four genes are offered sodium oxybate and 4-hydroxybutyrate side by side"
    answers = read(paths.BENCHMARK_OUTPUTS, "test_answers.csv.gz")
    on_the_four = {("drug", item) for item in drug_side} | {("nutrient", item) for item in nutrient_side}
    assert not on_the_four & set(zip(answers["track"], answers["item"], strict=True)), "no list of answers is on any of the four molecules"
    for name, rows in (("test_leads.csv.gz", 20), ("development_leads.csv.gz", 8)):
        scored = read(paths.BENCHMARK_OUTPUTS, name)
        on = scored[[(track, item) in on_the_four for track, item in zip(scored["track"], scored["item"], strict=True)]]
        assert len(on) == rows and on["hit"].astype(int).sum() == 0, f"{name}: the rows on the four molecules, and none of them a hit"
    scored = read(paths.BENCHMARK_OUTPUTS, "test_leads.csv.gz")
    assert genes(scored, "drug", oxybate) & genes(scored, "nutrient", hydroxybutyrate) == {"FXN"}, "one gene was scored on the same molecule twice, once on each track"


@needs_the_scored_tables
def test_the_leads_that_offer_what_aldh5a1_piles_up_are_for_a_gene_that_no_page_or_table_shows_and_no_scored_list_holds_so_no_reader_meets_them():
    """Sodium oxybate and 4-hydroxybutyrate are leads of the ranked table, which is frozen, for four genes that are not among the genes of the pages, and the two for ALDH5A1 were not scored either.
    A caution written beside a lead on a page cannot reach them, and `KNOWN_DEFECTS.md` says so in its place.
    A release that publishes one of the four genes has to write that caution first, and this is what fails to let it forget."""
    four = {"ACAT1", "ALDH5A1", "PHYH", "TMLHE"}
    ranked = read(paths.RANK_OUTPUTS, "leads.csv.gz", usecols=["gene", "track", "name"])
    own = ranked[ranked["gene"] == "ALDH5A1"]
    assert {("drug", "sodium oxybate"), ("nutrient", "4-Hydroxy-Butyrate")} <= set(zip(own["track"], own["name"], strict=True)), "the ranked table holds both leads"
    assert not four & set(universe.cdg_genes())
    for name in ("test_leads.csv.gz", "development_leads.csv.gz"):
        assert "ALDH5A1" not in set(read(paths.BENCHMARK_OUTPUTS, name, usecols=["gene"])["gene"]), f"{name} holds a lead of the gene, so a figure of the result would rest on it"
    for table in ("approved_drug_leads", "nutrient_leads", "other_published_records", "removed_candidates", "tried_or_avoid", "gene_summary", "lead_trails"):
        assert not four & {row["gene"] for row in build.read_rows(table)}, f"{table} holds a gene whose leads offer what its disease piles up"
    page = (paths.PUBLIC / "explorer.html").read_text(encoding="utf-8")
    shown = json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>', page, re.S).group(1))["genes"]
    assert not four & set(shown), "and the gene browser has no page for any of the four"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Two rules of the register that nothing sets off (`test_v8_rules.py` holds each to the code, and `RULES.md` says so beside each)
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_scored_tables
def test_no_published_lead_was_lowered_by_the_rule_about_a_gene_that_builds_or_carries_the_note_about_a_drug_that_is_also_a_nutrient():
    leads = read(paths.RANK_OUTPUTS, "leads.csv.gz", usecols=["lowered_because", "shown_with"])
    assert leads["shown_with"].ne("").sum() > 0 and leads["lowered_because"].ne("").sum() > 0, "the two columns hold what a rule says, so the absence below means something"
    assert not leads["lowered_because"].str.contains("builds rather than breaks down").any()
    assert not leads["shown_with"].str.contains("can be eaten").any()
    assert set(build_docs.DORMANT_RULES) == {"caution.builds_rather_than_breaks_down", "note.also_a_nutrient"}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The record says each of these
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_known_defects_say_each_thing_the_review_found_and_name_the_table_that_still_holds_the_first_reading_of_the_parents():
    text = (paths.PACKAGE / "KNOWN_DEFECTS.md").read_text(encoding="utf-8")
    for needle in ("parentmol", "drugcentral_drugs.csv.gz", "complex", "GBA1", "ketorolac", "transcription", "never offers", "multiplicity", "oxybate", "Found after the score"):
        assert needle in text, f"the known defects do not say {needle!r}"
