"""The public pages of version 5: the landing page, the progression page, the explorer and the archived explorer of version 4, as they are served from `standalone_reports/`.

The pages are read by people who are not data scientists, so these tests guard what the tests of `repurposing_v4/tests/test_v4_public_pages.py` guarded for version 4, now for the latest version:
- every figure of a page is counted from the tables: the facts of the pages are what the writer makes from the tables, the landing page and the new sections of the progression page say exactly the
  figures of the facts, and no figure of their templates is typed by hand;
- the visible text uses plain words and not the names of files, columns, models and score codes, and every internal link and every part of a page that a link names exists;
- nothing is loaded from outside, and links leave a page only for PubMed, a DOI, a trial registry and the repository;
- what is served is what the builders make: the five tables are byte for byte those of `atlas_v5/`, the explorer is what `render_explorer_v5.py` makes from them, the routes of `vercel.json` open files
  that exist, and the archived explorer of version 4 carries its banner.
No browser is needed here; the layout, the contrast, the size of a tap target and the behaviour of the pages are checked in Chrome by `site/qa/check_site_pages.mjs` and by `atlas_v5/qa/check_pages_v5.mjs`.
Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_public_pages.py
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
ATLAS = V5 / "atlas_v5"
SITE = REPO / "standalone_reports"
TEMPLATES = REPO / "site" / "templates"
FACTS_FILE = ATLAS / "site_facts_v5.json"
EXPLORER = "CDG_v5_treatment_hypothesis_explorer.html"
EXPLORER_V4 = "CDG_v4_drug_repurposing_explorer.html"
TABLES = ("cdg_198_treatment_hypotheses_v5.csv", "cdg_198_tried_or_avoid_v5.csv", "cdg_198_per_gene_summary_v5.csv", "cdg_v5_method_scorecard.csv", "cdg_v5_evidence_sources.csv")
EM_DASH = chr(0x2014)
MACHINE_PATHS = ("/" + "Users/", "/" + "home/")                       # written in two parts: scripts/check_hygiene.sh refuses a machine path in a code file

sys.path.insert(0, str(ATLAS))
sys.path.insert(0, str(REPO / "site"))
import build_site as B  # noqa: E402
import render_explorer_v5 as R  # noqa: E402
import write_site_facts_v5 as W  # noqa: E402

# The words that no page may show to a reader. The first three lists are those of repurposing_v4/tests/test_v4_public_pages.py (the landing page and the explorer) and of
# repurposing_v5/tests/test_v5_explorer.py; the last two are new for the pages of version 5: the names of the columns of its tables (the ones with an underscore are not words) and of its models and files.
JARGON_LANDING = ("MRR", "Mann-Whitney", "sealed_C", "dev_v4", "v3_B_regression", "blockB", "G2 ", "G5 ", "pChEMBL", "ordinal stack")
JARGON_EXPLORER = ("Separates harmful pairs", "Unsafe", "validated on held-out Block B", "recall@", "Recall@")
JARGON_V5 = ("sealed_D", "K1_without", "ENGINE__", "stack_v5", "PROTOCOL_FROZEN", "cdg_198_", "library_v4")
COLUMN_NAMES = tuple(sorted({c for columns in R.COLUMNS.values() for c in columns if "_" in c} | {"e_level"}))
CODES_OF_MODELS = ("V4_devonly", "V4_genespec", "NOT_GRADED", "cdg_v5_", ".csv", ".json", ".py")
CODE_WORDS = tuple(re.compile(rf"\b{word}\b") for word in ("K1", "P1", "P2"))
SHOWN_AS_GIVEN = ("validated on the secondary endpoint (MRR against popularity)",)       # the scorer's own words, shown with a plain reading next to them (the explorer says so)
ALLOWED_HOSTS = ("pubmed.ncbi.nlm.nih.gov", "doi.org", "clinicaltrials.gov")
REPOSITORY = "https://github.com/Huang-lab/cdg-repurposing-atlas"


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def flat(text: str) -> str:
    return " ".join(text.split())


def visible_text(html: str) -> str:
    """The words a reader sees without the script: scripts, styles and tags removed (a placeholder of a template is not a word either)."""
    html = re.sub(r"<(script|style)\b.*?</\1>", " ", html, flags=re.S | re.I)
    html = re.sub(r"<[^>]+>", " ", html)
    return flat(html)


def rows(path: Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def facts() -> dict:
    return json.loads(read(FACTS_FILE))


def js_strings(html: str) -> str:
    """The text of the quoted strings that a script writes into a page, with tags removed: the words that the script shows (strings with no space are code, and are left out)."""
    out = []
    for script in re.findall(r"<script>(.*?)</script>", html, flags=re.S):
        for quoted in re.findall(r"'((?:[^'\\\n]|\\.)*)'", script):
            text = re.sub(r"<[^>]+>", " ", quoted)
            if " " in text.strip():
                out.append(flat(text))
    return " ".join(out)


def static_progression(html: str) -> str:
    """The sections of the progression page that are written into the page (the two new sections of version 5), between the container of the timeline and the container of the history."""
    start, end = html.index('<section class="card" id="v4-vs-v5">'), html.index('<div class="stack" id="prog-history">')
    return html[start:end]


@pytest.fixture(scope="module")
def landing() -> str:
    return read(SITE / "index.html")


@pytest.fixture(scope="module")
def progression() -> str:
    return read(SITE / "CDG_progression.html")


@pytest.fixture(scope="module")
def explorer() -> str:
    return read(SITE / EXPLORER)


# ---------------------------------------------------------------------------------------------------------------------------------- the facts
def test_the_site_facts_of_version_5_are_what_the_writer_makes_from_the_tables():
    built = W.build()
    assert json.loads(read(FACTS_FILE)) == built, "run: bash scripts/copy_v5_pages.sh (it rewrites the facts first)"
    assert read(FACTS_FILE) == json.dumps(built, indent=2, sort_keys=True, ensure_ascii=True) + "\n", "the file is written by io_v5.write_json: the same facts give the same bytes"


@pytest.mark.parametrize("seed", ["0", "1"])
def test_the_site_facts_do_not_depend_on_the_hash_seed(seed):
    """`python -I` ignores the hash seed, so the order of every set is fixed by sorting; this runs the writer without -I under two seeds."""
    env = {**os.environ, "PYTHONHASHSEED": seed}
    done = subprocess.run([sys.executable, str(ATLAS / "write_site_facts_v5.py"), "--check"], capture_output=True, text=True, env=env, cwd=REPO)
    assert done.returncode == 0, done.stdout + done.stderr


def test_the_facts_agree_with_a_recount_from_the_public_tables():
    f = facts()
    lists, avoid, genes, scorecard, sources = (rows(ATLAS / name) for name in TABLES)
    L = f["lists"]
    assert L["rows_by_group"] == {g: sum(1 for r in lists if r["group"] == g) for g in "1234"}
    assert L["genes_by_group"] == {g: len({r["gene"] for r in lists if r["group"] == g}) for g in "1234"}
    assert L["rows_total"] == len(lists) and L["genes"] == len(genes) == 198 and L["forms"] == sum(len(r["disease_forms"].split(";")) for r in genes)
    assert L["genes_without_any_row"] == sum(1 for r in genes if int(r["n_group1"]) + int(r["n_group2"]) + int(r["n_group3"]) + int(r["n_symptom"]) == 0)
    assert L["genes_group2_only"] == sum(1 for r in genes if int(r["n_group2"]) > 0 and int(r["n_group1"]) == 0)
    assert L["genes_without_group3"] == sum(1 for r in genes if int(r["n_group3"]) == 0)
    assert L["genes_with_two_forms"] == sum(1 for r in genes if ";" in r["disease_forms"])
    assert L["avoid_rows"] == len(avoid) and L["genes_with_avoid_rows"] == len({r["gene"] for r in avoid}) and L["avoid_conflicts"] == sum(1 for r in avoid if r["reason_type"] == "conflicting evidence")
    assert L["sources_cited"] == len(sources) and L["sources_checked"] == sum(1 for r in sources if r["check_result"] == "checked")
    assert L["table_rows"] == {"lists": len(lists), "avoid": len(avoid), "genes": len(genes), "scorecard": len(scorecard), "sources": len(sources)}
    group1 = [r for r in lists if r["group"] == "1"]
    assert L["group1_by_level"] == {level: sum(1 for r in group1 if r["evidence_level"] == level) for level in sorted({r["evidence_level"] for r in group1})}
    assert sum(L["group1_by_basis"].values()) == len(group1) and L["group1_safety_grades"] == {g: sum(1 for r in group1 if r["safety_grade"] == g) for g in sorted({r["safety_grade"] for r in group1})}
    blind = {(r["track"], r["model"]): r for r in scorecard if r["block"] == "D"}
    for track in ("drug", "nutrient"):
        row, b = blind[(track, "P1")], f["blind_test"][track]
        assert (b["covered"], b["top_10_hits"], b["verdict"], b["power"]) == (int(row["covered"]), int(row["top10_hits"]), row["verdict"], row["power_class"])
        assert b["registered_test_passed"] is False and row["registered_test_passed"] == "False", "the pages say that the registered test was not passed"
        assert b["mean_position"] == round(float(row["mean_percentile_rank"]), 4)
    c = next(r for r in scorecard if r["block"] == "C" and r["model"] == "P1")
    assert f["block_c"]["covered"] == int(c["covered"]) and f["block_c"]["top_10_hits"] == int(c["top10_hits"]) and c["block_role"] == "used before"


def test_the_facts_writer_stops_when_a_fixed_sentence_of_the_pages_stops_being_true(monkeypatch):
    """The pages say that the registered test was not passed and that no family was confirmed; a table that says otherwise must stop the build and not publish a false sentence."""
    real = W.read_csv

    def altered(change):
        def read(path):
            found = real(path)
            change(path.name, found)
            return found
        return read

    def confirm_supply(name, found):
        if name == "family_test_v5.csv":
            next(r for r in found if r["family"] == "supply")["verdict"] = "confirmed"

    def pass_the_registered_test(name, found):
        if name == "cdg_v5_method_scorecard.csv":
            next(r for r in found if (r["track"], r["model"], r["block"]) == ("drug", "P1", "D"))["registered_test_passed"] = "True"

    for change in (confirm_supply, pass_the_registered_test):
        monkeypatch.setattr(W, "read_csv", altered(change))
        with pytest.raises(SystemExit):
            W.build()
    monkeypatch.setattr(W, "read_csv", real)
    assert W.build() == json.loads(read(FACTS_FILE))


def test_the_figures_of_the_cdg_literature_test_are_recounted_from_the_tables_of_its_report():
    f = facts()["cdg_literature"]
    folder = V5 / "benchmark" / "results" / "cdg_literature"
    family = {r["family"]: r for r in rows(folder / "family_test_v5.csv")}
    for name, row in f["families"].items():
        assert (row["leads"], row["leads_with_support"], row["controls"], row["controls_with_support"]) == tuple(int(family[name][k]) for k in ("leads", "leads_with_evidence", "controls", "controls_with_evidence"))
        assert row["verdict"] == family[name]["verdict"] == "not confirmed" and family[name]["registered_family"] == "True"
    assert f["largest_difference_of_the_shares"] == max(float(family[n]["risk_difference"]) for n in f["families"]) and f["largest_difference_of_the_shares"] < f["difference_that_confirms_a_family"]
    retro = [r for r in rows(folder / "retrodiction_v5.csv") if r["positive_treatment"] == "True"]
    by_item: dict[tuple[str, str], list[dict]] = {}
    for r in retro:
        by_item.setdefault((r["truth_id"], r["item"]), []).append(r)
    counts = {key: sum(1 for v in by_item.values() if any(r[column] == "True" for r in v)) for key, column in (("in_a_library", "covered_by_library"), ("leads", "lead"), ("above_the_bar", "above_the_bar"), ("shown", "shown"))}
    assert (f["retrodiction"]["items"], *(f["retrodiction"][k] for k in counts)) == (len(by_item), *counts.values())
    assert f["retrodiction"]["shown_only_through_donor_loading"] + f["retrodiction"]["shown_through_a_rule"] == f["retrodiction"]["shown"]
    stable = [r for r in rows(folder / "lead_stability_v5.csv") if r["donor_loading"] == "False"]
    assert (f["stability"]["shown_leads_with_a_rule_record"], f["stability"]["steady"]) == (len(stable), sum(1 for r in stable if float(r["share_best_rule_above_bar"]) >= f["stability"]["share_that_counts_as_steady"]))
    report = flat(read(V5 / "benchmark" / "results" / "CDG_LITERATURE_TEST_V5.md"))
    assert "above the bar in at least 95 percent of the resamples" in report and f"{f['genes_harvested']} genes that were harvested" in report, "the report of the test says what the pages quote"
    assert f["genes_without_any_record"] == 198 - f["genes_harvested"] == 8


def test_the_figures_about_version_4_are_recounted_from_its_tables_and_its_documents():
    f = facts()["version_4"]
    drug = rows(REPO / "repurposing_v4" / "atlas_v4" / "cdg_198_approved_drug_hypotheses_v4.csv")
    nutrient = rows(REPO / "repurposing_v4" / "atlas_v4" / "cdg_198_clean_nutrient_hypotheses_v4.csv")
    assert (f["drug_rows"], f["nutrient_rows"]) == (len(drug), len(nutrient))
    assert f["drug_rows_from_the_paralog_method"] == sum(1 for r in drug if r["primary_engine"] == "paralog_tx_v4") and f["drug_rows_from_the_other_methods"] == len(drug) - f["drug_rows_from_the_paralog_method"]
    assert f["nutrient_rows_with_only_the_standard_sentence"] == sum(1 for r in nutrient if r["caveats"] == W.V4_STANDARD_SENTENCE)
    assert f["genes_with_any_row"] == len({r["gene"] for r in drug} | {r["gene"] for r in nutrient})
    known = read(REPO / "repurposing_v4" / "KNOWN_DEFECTS.md")
    assert re.search(r"Five of the seven PubMed identifiers", known) and (f["wrong_identifiers"], f["identifiers_shown_for_hand_written_leads"]) == (5, 7)
    retired = re.search(r"RETIRED_PMIDS = \((.*?)\)", read(REPO / "repurposing_v4" / "methods" / "curation_v4" / "biochemical_rules_v4.py"))
    assert retired and len(re.findall(r"\d{7,8}", retired.group(1))) == f["wrong_identifiers"], "the retired identifiers of the curation module of version 4"
    twelve = f["curated_treatments"]
    assert twelve["total"] == 12 and (twelve["first_for_their_gene"], twelve["in_the_first_three"], twelve["not_in_the_tables"]) == (2, 6, 4), "the figures of CHANGES_FROM_V4.md"
    assert facts()["curated_treatments_in_version_5"]["in_group_1_or_2"] == 12 and facts()["curated_treatments_in_version_5"]["first_of_their_group"] == 11
    changes = read(V5 / "CHANGES_FROM_V4.md")
    for sentence in (f"Of the {len(drug):,} drug rows, {f['drug_rows_from_the_paralog_method']:,} came from the transcript and paralog engine", f"and manganese was first for {f['genes_with_manganese_first']} genes",
                     f"Version 4 showed rows for {f['genes_with_any_row']} of the 198 genes"):
        assert sentence in flat(changes), f"CHANGES_FROM_V4.md does not say: {sentence}"


# ---------------------------------------------------------------------------------------------------------------------------------- the landing page
def test_the_landing_page_says_the_figures_of_the_facts(landing):
    f, text = facts(), visible_text(landing)
    L, b, c = f["lists"], f["blind_test"], f["block_c"]
    for sentence in (
        f"One treatment list for each of the {L['genes']} genes behind congenital disorders of glycosylation (CDG)",
        f"each of the {L['forms']} disease forms of the {L['genes']} genes has its own list. {L['genes_with_two_forms']} genes have two forms.",
        f"{L['genes_by_group']['1']} of {L['genes']} genes have a treatment used in patients on record (group 1)",
        f"{L['group1_by_level']['E4']} of the {L['rows_by_group']['1']} group 1 rows rest on patient reports",
        f"{L['genes_group2_only']} more genes have a laboratory rescue only (group 2, none aimed at the cause in patients)",
        f"{L['genes_by_group']['3']} of {L['genes']} genes have a predicted lead (group 3)",
        f"{L['avoid_rows']} pairs are on the tried-or-avoid table ({L['genes_with_avoid_rows']} genes)",
        f"{L['genes_without_any_row']} of {L['genes']} genes have no row in any group",
        f"{L['sources_checked']} of {L['sources_cited']} cited papers and trials passed the automatic check",
        f"A separate table lists {L['avoid_rows']} pairs of a treatment and a gene, on {L['genes_with_avoid_rows']} genes",
        f"On the drug track the true treatments sat on average {b['drug']['mean_position']:.2f} of the way down the list",
        f"Only {b['drug']['covered']} known drug treatments in {b['drug']['groups_of_diseases']} groups of related diseases could be tested",
        f"On the nutrient track only {b['nutrient']['covered']} treatments in {b['nutrient']['groups_of_diseases']} groups could be tested, too few to judge",
        f"The {L['rows_by_group']['3']} predicted rows ({L['genes_by_group']['3']} genes)",
        f"The primary model put {c['top_10_hits']} of {c['covered']} known drug treatments in the top ten",
        f"{L['group1_safety_grades']['S3']} of the {L['rows_by_group']['1']} rows of group 1 carry the grade for caution",
        f"{L['avoid_conflicts']} pairs of the tried-or-avoid table are conflicts",
        f"Lists by gene and disease form ({L['table_rows']['lists']} rows)",
        f"Tried or avoid ({L['table_rows']['avoid']} rows)",
        f"Summary of all {L['genes']} genes",
        f"Scores of every model on every test block ({L['table_rows']['scorecard']} rows)",
        f"Cited papers and trials with their check ({L['table_rows']['sources']} rows)",
        f"Latest release: version 5 ({f['dates']['release']})",
        f"Of the {f['cdg_literature']['retrodiction']['items']} items of the treatments that the project curated as positive, the ranker would have listed {f['cdg_literature']['retrodiction']['leads']} as leads and the display rule would show {f['cdg_literature']['retrodiction']['shown']} of them",
        f"The search of the literature found no record for {B.FORMATS['word'](f['cdg_literature']['genes_without_any_record'])} of the {L['genes']} genes",
        "No family showed it, and the test has almost nothing to compare",
    ):
        assert sentence in text, f"the landing page does not say: {sentence}"
    assert f"{B.FORMATS['word'](b['drug']['top_10_hits'])} of {b['drug']['covered']} known treatments was in the top ten" in text, "the top ten of the blind test, in words"
    assert "It was not passed." in text and "not shown to find treatments on diseases that it has not seen" in text and "evidence layer" in text
    assert "not blind" in text and "written before the methods were finished" in text, "block C is not blind, and the page says why"


def test_the_landing_page_carries_the_limits_the_notice_and_the_hypothesis_statement(landing):
    text = visible_text(landing)
    assert "non-commercial research use only" in text.lower() and "For non-commercial research use only." in text
    for sentence in ("Every lead is a hypothesis for laboratory testing, never a clinical recommendation or medical advice",
                     "Nothing here was tested at the bench by this project", "no glycosylation biochemist has reviewed the lists",
                     "The evidence levels come from abstracts read by model graders", "Every lead is a hypothesis for the bench"):
        assert sentence in text, sentence
    assert 'name="robots" content="noindex, nofollow"' in landing and EM_DASH not in landing and not any(path in landing for path in MACHINE_PATHS)
    assert "Limit:" in text and text.count("Limit:") >= 6, "every number of the first block says what limits it"
    assert "CDG_v4_drug_repurposing_explorer.html" not in landing and "CDG_treatment_hypothesis_atlas.html" not in landing, "the links to versions 4 and 3 moved to the progression page"


# What may carry a digit in a template: the number of a version, of a group, of a section, the name of an evidence level or of a gene (a code, not a figure), and the ends of a scale.
GENE_OR_LEVEL = r"\b[A-Z][A-Z0-9-]*\d[A-Z0-9]*\b"
TYPED_OK_LANDING = (r"(?i)\bversions 4 and 3\b", r"(?i)\bversions? [345]\b", r"(?i)\bgroup [123]\b", GENE_OR_LEVEL, r"\(0 is the top, 1 is the bottom and random guessing gives 0\.5\)")
TYPED_OK_PROGRESSION = (r"(?i)\bversions 3 and 4\b", r"(?i)\bversions? [345]\b", r"(?i)\bgroup [123]\b", r"\bsection [2-7]\b", r"\b1 in\b", r"\b50 percent is chance\b", r"\b1 divided by the rank\b",
                        r"\(0 is the top, 1 is the bottom and 0\.5 is chance\)", r"\b[234]\. (?=[A-Z])", GENE_OR_LEVEL)


def without_allowed(text: str, allowed: tuple[str, ...]) -> str:
    for pattern in allowed:
        text = re.sub(pattern, " ", text)
    return text


def test_no_figure_of_the_landing_page_or_of_the_new_sections_of_the_progression_page_is_typed_by_hand():
    """The templates hold placeholders for every figure; a digit that is not part of a version, a group, an evidence level or a scale is a figure that somebody typed."""
    landing = re.sub(r"\{\{.*?\}\}", " ", read(TEMPLATES / "index_template.html"))
    typed = re.findall(r".{0,40}\d.{0,20}", without_allowed(visible_text(landing), TYPED_OK_LANDING))
    assert not typed, f"figures typed into the landing page: {typed[:5]}"
    section = re.sub(r"\{\{.*?\}\}", " ", static_progression(read(TEMPLATES / "progression_template.html")))
    typed = re.findall(r".{0,40}\d.{0,20}", without_allowed(visible_text(section), TYPED_OK_PROGRESSION))
    assert not typed, f"figures typed into the new sections of the progression page: {typed[:5]}"
    # the figures of the script that draws the timeline and the archive come from the data block (D.v5), not from the text
    script = read(TEMPLATES / "progression_template.html")
    for needle in ("v5.version_4.wrong_identifiers", "v5.lists.rows_by_group['1']", "v5.lists.avoid_rows", "v5.blind_test.scored_on"):
        assert needle in script, needle


def test_the_builder_stops_when_a_figure_has_no_value_or_no_format():
    with pytest.raises(SystemExit):
        B.render("{{lists.no_such_figure}}", facts())
    with pytest.raises(SystemExit):
        B.render("{{blind_test.drug.mean_position}}", facts())          # a number with a fraction needs a format of its own
    with pytest.raises(SystemExit):
        B.render("{{lists.genes|no_such_format}}", facts())
    assert B.render("{{lists.genes}} {{lists.genes|word}}", {"lists": {"genes": 7}}) == "7 seven"
    assert B.render("{{p|p}} {{q|p}} {{r|p}}", {"p": 0.00002, "q": 0.0011, "r": 0.0359}) == "p below 0.0001 p = 0.0011 p = 0.036"


# ---------------------------------------------------------------------------------------------------------------------------------- the progression page
def literature_sentences(f: dict) -> tuple[str, ...]:
    """What the section on the CDG literature test says, built from the facts."""
    c, word = f["cdg_literature"], B.FORMATS["word"]
    r, fam, st = c["retrodiction"], c["families"], c["stability"]
    rows_of_the_table = [f"{fam[name]['leads']} {fam[name]['leads_with_support']} {fam[name]['controls']:,} {fam[name]['controls_with_support']} {fam[name]['difference_of_shares']:+.4f} Not confirmed" for name in ("supply", "reduce", "direct", "indirect")]
    return (
        f"is at least {c['difference_that_confirms_a_family']:.2f} higher than the share of its control pairs and a one-sided exact test gives p below {c['significance_level']:.2f}. The largest difference of the shares is {c['largest_difference_of_the_shares']:.4f}",
        f"Only the {c['genes_harvested']} genes whose literature was searched are counted",
        f"The ranker would have listed {r['leads']} of the {r['items']} items of the treatments that the project curated as positive. {r['in_a_library']} of the {r['items']} are in a library that the ranker scores, {r['leads']} are leads of some rule, {r['above_the_bar']} are above the bar and {r['shown']} would be shown by the display rule",
        f"{word(r['shown_only_through_donor_loading']).capitalize()} of the {word(r['shown'])} treatments that it would show come from donor loading, a layer that was written from the curated successes, so the ranker itself found {word(r['shown_through_a_rule'])}",
        f"changes the status of {word(r['items_that_change_when_a_family_is_left_out'])} items only (mannose for MPI and galactose for PGM1, which would then be shown)",
        f"resampled {st['resamples']:,} times. {st['steady']} of the {st['shown_leads_with_a_rule_record']} shown leads that have a rule record keep their best rule above the bar in at least {round(100 * st['share_that_counts_as_steady'])} percent of the resamples",
        f"down to {100 * st['least_steady_share']:.1f} percent for {st['least_steady_item']} for {st['least_steady_gene']}",
        f"The search of the literature found no record for {word(c['genes_without_any_record'])} of the {f['lists']['genes']} genes",
        *rows_of_the_table,
    )


def test_the_progression_page_carries_the_step_to_version_5_the_blind_test_the_corrections_and_the_archive(progression):
    f = facts()
    text = visible_text(static_progression(progression))
    v4, L, b, c = f["version_4"], f["lists"], f["blind_test"], f["block_c"]
    for sentence in (
        f"Version 4 was checked on {f['dates']['check_of_version_4']}",
        f"{v4['drug_rows_from_the_paralog_method']:,} of the {v4['drug_rows']:,} drug rows came from the transcript and paralog method",
        f"{v4['nutrient_rows_with_only_the_standard_sentence']} of the {v4['nutrient_rows']} nutrient rows carried only the standard sentence",
        f"manganese was the first lead for {v4['genes_with_manganese_first']} genes",
        f"acetate, the leaving group of every deacetylation, was a lead for {v4['genes_with_acetate_as_a_lead']} genes",
        f"Version 4 showed rows for {v4['genes_with_any_row']} of the {L['genes']} genes. Version 5 shows a predicted row for {L['genes_by_group']['3']} genes",
        f"{L['genes_without_any_row']} genes have no row in any group",
        f"The tried-or-avoid table holds {L['avoid_rows']} pairs on {L['genes_with_avoid_rows']} genes",
        f"Of the {L['rows_by_group']['1']} rows of group 1, {L['group1_by_basis']['graded_literature_only']} rest on the graded literature alone",
        f"On the {b['drug']['pairs_both_cover']} known drug treatments that both cover, the average place of a true treatment differs by {b['drug']['version_4_difference']:+.3f}",
        f"(interval {b['drug']['version_4_difference_low']:+.3f} to {b['drug']['version_4_difference_high']:+.3f}; a negative number would favour version 5), and by {b['nutrient']['version_4_difference']:+.3f} on the nutrient track",
        f"scored it once on {b['scored_on']}",
        f"It never holds a gene of another block or one of the {L['genes']} CDG genes",
        f"{b['drug']['mean_position']:.2f} ({b['drug']['mean_position_low']:.2f} to {b['drug']['mean_position_high']:.2f})",
        f"{b['nutrient']['mean_position']:.2f} ({b['nutrient']['mean_position_low']:.2f} to {b['nutrient']['mean_position_high']:.2f})",
        f"the rules listed {b['drug']['known_treatments_listed_by_a_rule']} of the {b['drug']['known_treatments_on_the_genes']} known drug treatments and {b['nutrient']['known_treatments_listed_by_a_rule']} of the {b['nutrient']['known_treatments_on_the_genes']} known nutrient treatments",
        f"at least {b['pairs_without_a_hit_that_reject_the_bar']} scored pairs with no true treatment. The largest family had {b['largest_family_pairs']} scored pairs",
        f"{round(100 * b['safety_order_share']['drug'])} percent of comparisons on the drug track and {round(100 * b['safety_order_share']['nutrient'])} percent on the nutrient track",
        f"The primary model placed {c['top_10_hits']} of {c['covered']} known drug treatments in the top ten",
        "Did not pass", "Too few cases to judge", "Not passed",
    ) + literature_sentences(f):
        assert sentence in text, f"the progression page does not say: {sentence}"
    assert b["drug"]["verdict_words"] in text and b["nutrient"]["verdict_words"] in text and b["drug"]["power_words"] in text and b["nutrient"]["power_words"] in text
    # the data block carries the facts of version 5 to the script that draws the timeline and the archive
    block = json.loads(re.search(r'<script id="progdata" type="application/json">(.*?)</script>', progression, re.S).group(1))
    assert block["v5"] == {key: value for key, value in f.items() if key != "gene_finder"}
    source = read(TEMPLATES / "progression_template.html")
    for heading in ("What changed from Version 4 to Version 5", "The one blind test and what it showed", "The CDG literature test and the retrodiction", "What changed from Version 3 to Version 4", "Independent review and corrections log", "Earlier version archive",
                    "30 November 2026 (source check)", "1 December 2026 (version 5 release)", "28 November 2026", "29 November 2026", "Project Progression"):
        assert heading in source, heading
    for corrected in ("Replaced wrong sources", "Magnesium for MAGT1", "Galactose and lactose for GALE and GALM", "N-acetylcysteine for PAPSS2", "Version 4 was archived", "Found, and left as it is in version 4"):
        assert corrected in source, corrected
    for archived in (EXPLORER_V4, "cdg_198_approved_drug_hypotheses_v4.csv", "cdg_198_clean_nutrient_hypotheses_v4.csv", "cdg_198_per_gene_summary_v4.csv", "cdg_v4_method_scorecard.csv",
                     "CDG_treatment_hypothesis_atlas.html", "CDG_results_review.html"):
        assert archived in source, archived
    assert "Non-Commercial Research Use Only" in progression and "non-commercial research use only" in progression.lower() and 'name="robots" content="noindex, nofollow"' in progression
    assert EXPLORER in progression and "Current" in source and source.count('<span class="tag tag-ok">Current</span>') == 1, "one step of the timeline is current: version 5"


def test_the_retired_identifiers_of_version_4_are_not_named_on_the_new_pages(landing, progression):
    module = read(REPO / "repurposing_v4" / "methods" / "curation_v4" / "biochemical_rules_v4.py")
    retired = re.findall(r"\d{7,8}", re.search(r"RETIRED_PMIDS = \((.*?)\)", module).group(1))
    assert len(retired) == 5
    for page in (landing, progression):
        assert not any(i in page for i in retired)
        assert not re.findall(r"PMID[:\s]*\d{6,9}|NCT\d{8}", page), "the pages cite no paper: the explorer does, with its check"


# ---------------------------------------------------------------------------------------------------------------------------------- plain words
def jargon_in(text: str) -> list[str]:
    for phrase in SHOWN_AS_GIVEN:
        text = text.replace(phrase, " ")
    found = [w for w in (*JARGON_LANDING, *JARGON_EXPLORER, *JARGON_V5, *COLUMN_NAMES, *CODES_OF_MODELS) if w in text]
    return found + [rx.pattern for rx in CODE_WORDS if rx.search(text)]


def test_the_visible_text_of_the_landing_page_uses_plain_words(landing):
    assert not jargon_in(visible_text(landing)), jargon_in(visible_text(landing))
    # the template too: the words of the script that the finder runs
    assert not jargon_in(js_strings(landing)), jargon_in(js_strings(landing))


def test_the_visible_text_of_the_progression_page_uses_plain_words(progression):
    static = visible_text(static_progression(progression))
    assert not jargon_in(static), jargon_in(static)
    drawn = js_strings(progression)
    assert not [w for w in jargon_in(drawn) if w not in ("MRR",)], jargon_in(drawn)
    # the old words of version 4 that the explorer test keeps out of the progression page
    for word in ("Mann-Whitney", "Separates harmful pairs", "Unsafe", "validated on held-out Block B", "recall@", "Recall@"):
        assert word not in progression, word
    assert EM_DASH not in progression and not any(path in progression for path in MACHINE_PATHS)


def test_the_visible_text_of_the_explorer_uses_plain_words(explorer):
    shell = visible_text(explorer)
    assert not jargon_in(shell), jargon_in(shell)
    drawn = js_strings(re.sub(r'<script id="v5data".*?</script>', " ", explorer, flags=re.S))
    assert not jargon_in(drawn), jargon_in(drawn)       # the name of the ranking model ("K1") is not a word that a reader needs: the views say "the primary model"
    assert EM_DASH not in explorer and not any(path in explorer for path in MACHINE_PATHS)
    # the browser check of every view uses the same list of columns
    qa = read(REPO / "site" / "qa" / "check_site_pages.mjs")
    listed = re.search(r"const COLUMN_NAMES = \[(.*?)\];", qa, re.S)
    assert listed and set(re.findall(r"'([^']+)'", listed.group(1))) == {c for c in COLUMN_NAMES if c != "e_level"}, "site/qa/check_site_pages.mjs must list the columns of the tables that have an underscore"


# ---------------------------------------------------------------------------------------------------------------------------------- links
def explorer_routes() -> set[str]:
    template = read(ATLAS / "explorer_v5_template.html")
    listed = re.search(r"var ROUTES = \{(.*?)\};", template, re.S)
    assert listed, "the routes of the explorer moved"
    return set(re.findall(r"(\w+): view\w+", listed.group(1)))


def ids_of(page: str) -> set[str]:
    return set(re.findall(r'\bid=\\?"([A-Za-z0-9_-]+)\\?"', page))


def links_of(html: str) -> list[str]:
    markup = re.sub(r"<script>.*?</script>", "", html, flags=re.S)
    return re.findall(r'\bhref="([^"]+)"', markup)


@pytest.mark.parametrize("name", ["index.html", "CDG_progression.html"])
def test_every_internal_link_and_part_of_a_page_that_a_link_names_exists(name):
    page = read(SITE / name)
    genes = {r["gene"] for r in rows(ATLAS / TABLES[2])}
    routes = explorer_routes()
    assert {"start", "genes", "avoid", "tests", "safety", "methods"} <= routes
    for href in links_of(page):
        if href.startswith("http"):
            continue
        target, _, fragment = href.partition("#")
        if not target:
            assert fragment in ids_of(page), f"{name}: #{fragment} names no part of the page"
            continue
        assert (SITE / target).is_file(), f"{name}: {href} names a file that is not served"
        if target == EXPLORER and fragment:
            parts = fragment.strip("/").split("/")
            assert parts[0] in routes or (parts[0] == "gene" and len(parts) >= 2 and parts[1] in genes), f"{name}: {href} is no address that the explorer opens"
        elif target == EXPLORER_V4 and fragment:
            assert fragment.strip("/").split("/")[0] in {"overview", "results", "genes", "bench", "methods"}, href
        elif fragment and target.endswith(".html"):
            assert fragment in ids_of(read(SITE / target)), f"{name}: {href} names a part that the other page does not have"
    # the jump bar of the progression page leads to every one of its sections
    if name == "CDG_progression.html":
        jump = re.findall(r'<a href="#([a-z0-9-]+)">', page.split('<nav class="jump"')[1].split("</nav>")[0])
        assert len(jump) >= 9 and "cdg-literature" in jump and all(j in ids_of(page) for j in jump), jump


def test_every_internal_link_of_the_explorer_opens_a_view_or_a_file_that_is_served(explorer):
    """The links that the explorer writes into its views (the browser check follows each one); here: every address names a view that it has, and every file that it links is served."""
    routes = explorer_routes()
    names = set(re.findall(r'href=\\?"#/([a-z]+)', explorer))
    assert names and names <= routes | {"gene"}, f"the explorer links a view that it does not have: {sorted(names - routes - {'gene'})}"
    assert re.search(r'href="#view"', explorer) and 'id="view"' in explorer, "the link that skips to the content has a target"
    files = set(re.findall(r'href="([^"#]+\.(?:csv|html))"', explorer))
    assert set(TABLES) <= files and {"index.html", "CDG_progression.html"} <= files, files
    for name in files:
        assert (SITE / name).is_file(), f"the explorer links {name}, which is not served"


def test_the_gene_finder_of_the_landing_page_opens_the_gene_pages_of_the_explorer_of_version_5(landing):
    genes = sorted(r["gene"] for r in rows(ATLAS / TABLES[2]))
    assert sorted(re.findall(r'<option value="([^"]+)">', landing)) == genes and len(genes) == 198
    chips = re.findall(r'class="chip" href="' + re.escape(EXPLORER) + r'#/gene/([^"]+)"', landing)
    assert len(chips) >= 6 and set(chips) <= set(genes)
    assert f"var EXPLORER = '{EXPLORER}';" in landing and "EXPLORER + '#/gene/' + encodeURIComponent(sym)" in landing and "EXPLORER + '#/genes" in landing
    assert (SITE / EXPLORER).is_file()
    # the options carry the disorder and the disease forms, so that a name such as "PMM2-CDG" or "NGLY1-CDDG" finds its gene
    forms = {r["gene"]: r["disease_forms"].split(";") for r in rows(ATLAS / TABLES[2])}
    for gene in ("PMM2", "NGLY1", "GNE"):
        option = re.search(rf'<option value="{gene}">([^<]*)</option>', landing).group(1)
        assert all(form in option for form in forms[gene]), (gene, option)


# ---------------------------------------------------------------------------------------------------------------------------------- nothing from outside
@pytest.mark.parametrize("name", ["index.html", "CDG_progression.html", EXPLORER, EXPLORER_V4])
def test_nothing_is_loaded_from_outside_and_links_leave_only_for_the_allowed_hosts(name):
    page = read(SITE / name)
    assert not re.search(r"<(?:script|img|iframe|source|video|audio|embed|object|link)\b[^>]*\b(?:src|href)\s*=\s*[\"']?(?:https?:)?//", page, re.I), "a script, style, image or font is loaded from outside"
    assert not re.search(r"<script\b[^>]*\bsrc\s*=", page, re.I) and not re.search(r"<link\b", page, re.I)
    assert not re.search(r"@import|\bfetch\(|XMLHttpRequest|sendBeacon|importScripts|new WebSocket|EventSource\(|\bimport\(", page)
    styles = " ".join(re.findall(r"<style>(.*?)</style>", page, flags=re.S))
    assert not [u for u in re.findall(r"url\(\s*['\"]?([^)'\"]+)", styles) if not u.startswith("data:")], "a style loads something that is not embedded"
    allowed_here = ALLOWED_HOSTS + (("github.com",) if name == "index.html" else ())
    for url in set(re.findall(r"https?://[^\"'\s<>)\\]+", page)):
        host = url.split("/")[2]
        assert host in allowed_here, f"{name} links to {url}"
        if host == "github.com":
            assert url.startswith(REPOSITORY), url
    if name in ("CDG_progression.html", EXPLORER_V4):
        assert "http://" not in page and "https://" not in page, "the pages of version 4 and the progression page hold no address at all (repurposing_v4/tests/test_v4_phase4.py)"
    for tag in re.findall(r"<a\b[^>]*target=\"_blank\"[^>]*>", page):
        assert "noopener" in tag, tag


# ---------------------------------------------------------------------------------------------------------------------------------- what is served
def test_the_routes_of_vercel_json_point_at_files_that_exist():
    config = json.loads(read(REPO / "vercel.json"))
    routes = {r["source"]: r["destination"] for r in config["rewrites"]}
    assert routes == {
        "/explorer": "/" + EXPLORER, "/drugs": "/" + EXPLORER, "/v5": "/" + EXPLORER, "/v4": "/" + EXPLORER_V4,
        "/progression": "/CDG_progression.html", "/atlas": "/CDG_treatment_hypothesis_atlas.html", "/deck": "/CDG_results_review.html",
    }
    for destination in routes.values():
        assert (SITE / destination.lstrip("/")).is_file(), destination
    assert config["outputDirectory"] == "standalone_reports" and (SITE / "index.html").is_file()
    headers = {h["key"]: h["value"] for block in config["headers"] for h in block["headers"]}
    assert headers["X-Robots-Tag"] == "noindex, nofollow" and headers["X-Content-Type-Options"] == "nosniff" and "Referrer-Policy" in headers and "X-Frame-Options" in headers


@pytest.mark.parametrize("name", TABLES)
def test_the_tables_in_standalone_reports_are_byte_for_byte_those_of_the_atlas_folder(name):
    assert (SITE / name).read_bytes() == (ATLAS / name).read_bytes(), f"{name}: run bash scripts/copy_v5_pages.sh"


def facts_epoch() -> str:
    built = json.loads(read(ATLAS / "atlas_facts_v5.json"))["built_utc"]
    return str(int(dt.datetime.strptime(built, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=dt.timezone.utc).timestamp())) if built else ""


def test_the_explorer_in_standalone_reports_is_what_the_renderer_makes_from_the_tables(tmp_path):
    """The one command of the copy script, run into a scratch folder: the page and the five tables that it writes are those that are served."""
    env = {**os.environ, "SOURCE_DATE_EPOCH": facts_epoch()}
    done = subprocess.run([sys.executable, "-I", str(ATLAS / "render_explorer_v5.py"), "--tables", str(ATLAS), "--out", str(tmp_path), "--site-links"], capture_output=True, text=True, env=env, cwd=REPO)
    assert done.returncode == 0, done.stdout + done.stderr
    assert (tmp_path / EXPLORER).read_bytes() == (SITE / EXPLORER).read_bytes(), "run: bash scripts/copy_v5_pages.sh"
    for name in TABLES:
        assert (tmp_path / name).read_bytes() == (SITE / name).read_bytes() == (ATLAS / name).read_bytes(), name
    page = read(SITE / EXPLORER)
    assert 'href="index.html"' in page and 'href="CDG_progression.html"' in page, "the explorer served from the site links the landing page and the progression page"
    built = json.loads(re.search(r'<script id="v5data" type="application/json">(.*?)</script>', page, re.S).group(1))["meta"]["built"]
    assert built == (json.loads(read(ATLAS / "atlas_facts_v5.json"))["built_utc"] or "")[:10], "the page shows the build date of the tables"
    assert "fixture" not in visible_text(page).lower(), "the served page holds real tables"


def test_the_archived_explorer_of_version_4_carries_its_banner_in_the_copy_that_is_served():
    page = read(SITE / EXPLORER_V4)
    assert page == read(REPO / "repurposing_v4" / "atlas_v4" / EXPLORER_V4)
    banner = re.search(r'<div class="archive-banner" id="archive-banner" role="note">(.*?)</div>\s*</div>', page, re.S)
    assert banner and page.index("archive-banner\" id") < page.index('<header class="top">'), "the banner is the first thing on the page"
    text = visible_text(banner.group(1))
    assert "Archived version." in text and "version 4" in text and "Version 5 is the latest." in text
    assert f'href="{EXPLORER}"' in banner.group(1) and (SITE / EXPLORER).is_file()
    assert "<title>CDG Treatment Hypothesis Explorer (v4, archived)</title>" in page
    assert not re.search(r"(?i)\blatest (version|release) \((v4|version 4)\)", visible_text(page)), "no visible text still calls version 4 the latest"
    manifest = json.loads(read(REPO / "repurposing_v4" / "atlas_v4" / "ATLAS_V4_MANIFEST.json"))["sha256"]
    for name in ("cdg_198_approved_drug_hypotheses_v4.csv", "cdg_198_clean_nutrient_hypotheses_v4.csv", "cdg_198_per_gene_summary_v4.csv", "cdg_v4_method_scorecard.csv"):
        assert manifest[name] == W.io_v5.sha256_file(SITE / name), f"{name}: the tables of version 4 are unchanged by the archive"


def test_the_copy_script_is_one_command_that_writes_the_facts_then_the_explorer_then_the_two_pages():
    path = REPO / "scripts" / "copy_v5_pages.sh"
    script = read(path)
    assert os.access(path, os.X_OK) and "set -euo pipefail" in script
    commands = [line for line in script.splitlines() if line.strip() and not line.lstrip().startswith("#")]
    order = [next(i for i, line in enumerate(commands) if word in line) for word in ("write_site_facts_v5.py", "render_explorer_v5.py", "build_site.py")]
    assert order == sorted(order) and len(set(order)) == 3, "the facts first, then the explorer, then the two pages that are built from the facts"
    assert "--out standalone_reports" in script and "--site-links" in script and "--tables repurposing_v5/atlas_v5" in script and "SOURCE_DATE_EPOCH" in script
    assert EM_DASH not in script and not any(path in script for path in MACHINE_PATHS)


# ---------------------------------------------------------------------------------------------------------------------------------- the documents of the repository
def test_the_root_readme_and_the_agent_instructions_name_version_5_as_the_latest_and_carry_its_rules():
    readme, agents = read(REPO / "README.md"), read(REPO / "AGENTS.md")
    for text in (readme, agents):
        assert EM_DASH not in text and not any(path in text for path in MACHINE_PATHS)
    f = facts()
    L, b, r = f["lists"], f["blind_test"], f["cdg_literature"]["retrodiction"]
    assert "**Latest version:** version 5" in readme and "repurposing_v5/" in readme and "archive" in readme.lower()
    for route in ("/explorer", "/drugs", "/v5", "/v4", "/progression", "scripts/copy_v5_pages.sh"):
        assert route in readme, route
    assert "non-commercial research use only" in readme.lower() and "not blind" in readme and "never a recommendation" in readme
    for rule in ("BLOCK_D_SCORED_V5.json", "never scored again", "used, not blind", "checked record", "`python -I` ignores `PYTHONHASHSEED`", "CDG_V5_WORK", "PROTOCOL_FROZEN_V5.json", "POST_FREEZE_LOG_V5.md"):
        assert rule in readme, f"the root README does not carry the rule: {rule}"
    text = flat(readme)
    for sentence in (f"{L['rows_by_group']['1']} rows for {L['genes_by_group']['1']} genes", f"{L['rows_by_group']['2']} rows for {L['genes_by_group']['2']} genes", f"{L['avoid_rows']} pairs for {L['genes_with_avoid_rows']} genes",
                     f"{L['genes_without_any_row']} of the {L['genes']} genes", f"{b['drug']['covered']} known drug treatments", f"{b['nutrient']['covered']} known nutrient treatments",
                     f"Of the {r['items']} items of the treatments that the project curated as positive, the ranker would have listed {r['leads']} as leads and the display rule would show {r['shown']} of them, and {r['shown_only_through_donor_loading']} of those {r['shown']} come from donor loading",
                     f"The search of the literature found no record for {f['cdg_literature']['genes_without_any_record']} of the {L['genes']} genes"):
        assert sentence in text, f"the root README does not say: {sentence}"
    flat_agents = flat(agents)
    for rule in ("`repurposing_v5/` is the latest version", "`repurposing_v4/` and `repurposing_v3/` are archives", "BLOCK_D_SCORED_V5.json", "never rebuild or re-score", "used, not blind",
                 "No citation is written from memory", "`python -I` ignores `PYTHONHASHSEED`", "CDG_V5_WORK", "PROTOCOL_FROZEN_V5.json", "POST_FREEZE_LOG_V5.md", "scripts/copy_v5_pages.sh"):
        assert rule in flat_agents, f"AGENTS.md does not carry the rule: {rule}"
    for path in (REPO / "README.md", REPO / "AGENTS.md"):
        for target in re.findall(r"\]\(([^)#:]+)\)", read(path)):
            assert (REPO / target).exists(), f"{path.name} links to {target}"


def test_the_files_of_the_pages_hold_no_em_dash_and_no_path_of_a_machine():
    for path in (ATLAS / "write_site_facts_v5.py", ATLAS / "site_facts_v5.json", REPO / "site" / "build_site.py", REPO / "site" / "qa" / "check_site_pages.mjs", TEMPLATES / "index_template.html",
                 TEMPLATES / "progression_template.html", REPO / "scripts" / "copy_v5_pages.sh", Path(__file__)):
        text = read(path)
        assert EM_DASH not in text, path.name
        assert not any(machine in text for machine in MACHINE_PATHS), path.name
