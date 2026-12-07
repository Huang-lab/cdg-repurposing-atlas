"""Tests of the public site folder as a whole: what is served, how it is configured, and the two pages that belong to no single version.

Run from the repository root: python -I -m pytest -q site/tests

These tests used to live in `repurposing_v3/atlas/tests/test_repository.py` and were edited, together with that package, whenever a version was added.
They are here so that a new version changes only this folder: the lists of served files below are the one place that names them.
"""
import json
import re
import sys
from pathlib import Path

import pytest

SITE_DIR = Path(__file__).resolve().parents[1]
REPO = SITE_DIR.parent
SITE = REPO / "standalone_reports"
V3_ATLAS = REPO / "repurposing_v3" / "atlas"
V4_ATLAS = REPO / "repurposing_v4" / "atlas_v4"
V5_ATLAS = REPO / "repurposing_v5" / "atlas_v5"
V6_ATLAS = REPO / "repurposing_v6" / "atlas_v6"
EM_DASH = chr(0x2014)

# The files of the site folder, by the package or the builder that makes them.
SERVED = ["CDG_treatment_hypothesis_atlas.html", "CDG_results_review.html", "cdg_nutrient_leads.csv", "cdg_other_methods_top_results.csv", "cdg_sources.csv", "cdg_method_confidence.csv", "cdg_compound_weights.csv"]
SERVED_V4 = [
    "CDG_v4_drug_repurposing_explorer.html",
    "cdg_198_approved_drug_hypotheses_v4.csv",
    "cdg_198_clean_nutrient_hypotheses_v4.csv",
    "cdg_198_per_gene_summary_v4.csv",
    "cdg_v4_method_scorecard.csv",
]
SERVED_V5 = [
    "CDG_v5_treatment_hypothesis_explorer.html",
    "cdg_198_treatment_hypotheses_v5.csv",
    "cdg_198_tried_or_avoid_v5.csv",
    "cdg_198_per_gene_summary_v5.csv",
    "cdg_v5_method_scorecard.csv",
    "cdg_v5_evidence_sources.csv",
]
SERVED_V6 = [
    "CDG_v6_drug_repurposing_explorer.html",
    "CDG_v6_results_deck.html",
    "cdg_198_approved_drug_hypotheses_v6.csv",
    "cdg_198_clean_nutrient_hypotheses_v6.csv",
    "cdg_198_tried_or_avoid_v6.csv",
    "cdg_198_per_gene_summary_v6.csv",
    "cdg_v6_method_scorecard.csv",
    "cdg_v6_evidence_sources.csv",
]
SITE_BUILT = ["index.html", "CDG_progression.html"]
LATEST_FILES = SERVED_V6 + ["CDG_progression.html"]          # what the landing page links: the latest (v6) explorer, its tables and the progression page
ARCHIVED_FILES = SERVED + SERVED_V4 + SERVED_V5              # what only the progression page links: versions 3, 4 and 5

sys.path.insert(0, str(SITE_DIR))
import build_site  # noqa: E402


def test_the_two_site_pages_are_what_the_builder_produces():
    """The landing page and the progression page are build outputs: edit the templates or the facts, then run site/build_site.py."""
    for name, text in build_site.build_pages().items():
        assert (SITE / name).read_bytes() == text.encode("utf-8"), f"{name}: run python -I site/build_site.py"


@pytest.mark.parametrize("name", SERVED_V4)
def test_standalone_v4_reports_equal_atlas_v4(name):
    assert (SITE / name).read_bytes() == (V4_ATLAS / name).read_bytes(), f"{name}: copy the file of repurposing_v4/atlas_v4 to standalone_reports after a rebuild"


@pytest.mark.parametrize("name", SERVED_V5[1:])
def test_standalone_v5_tables_equal_atlas_v5(name):
    assert (SITE / name).read_bytes() == (V5_ATLAS / name).read_bytes(), f"{name}: run bash scripts/copy_v5_pages.sh after a rebuild of the tables of version 5"


@pytest.mark.parametrize("name", SERVED_V6)
def test_standalone_v6_reports_equal_atlas_v6(name):
    assert (SITE / name).read_bytes() == (V6_ATLAS / name).read_bytes(), f"{name}: run bash scripts/copy_v6_pages.sh after a rebuild of version 6"


def test_vercel_config_serves_the_site_folder_and_its_rewrites_exist():
    v = json.loads((REPO / "vercel.json").read_text(encoding="utf-8"))
    out = REPO / v["outputDirectory"]
    assert out == SITE and (out / "index.html").exists()
    assert v.get("framework") is None and v.get("buildCommand") is None
    for r in v["rewrites"]:
        assert (out / r["destination"].lstrip("/")).exists(), r
    keys = {h["key"] for block in v["headers"] for h in block["headers"]}
    assert "X-Robots-Tag" in keys and "X-Content-Type-Options" in keys
    assert "Disallow: /" in (SITE / "robots.txt").read_text(encoding="utf-8")


def test_the_latest_version_opens_at_the_short_addresses_and_the_archives_keep_their_own():
    """Since 2 Dec 2026 version 6 is the latest: /explorer, /drugs and /v6 open its explorer, /deck and /deck-v6 open its slide deck, /v5 and /v4 open the archived explorers, and /deck-v3 keeps the archived v3 deck."""
    routes = {r["source"]: r["destination"] for r in json.loads((REPO / "vercel.json").read_text(encoding="utf-8"))["rewrites"]}
    latest, latest_deck, archive_v5, archive_v4 = "/" + SERVED_V6[0], "/" + SERVED_V6[1], "/" + SERVED_V5[0], "/" + SERVED_V4[0]
    assert {routes[k] for k in ("/explorer", "/drugs", "/v6")} == {latest}, "the short addresses of the explorer open the explorer of the latest version"
    assert {routes[k] for k in ("/deck", "/deck-v6")} == {latest_deck}, "/deck and /deck-v6 open the slide deck of the latest version"
    assert routes["/v5"] == archive_v5, "/v5 opens the deprecated and archived explorer of version 5"
    assert routes["/v4"] == archive_v4, "/v4 opens the archived explorer of version 4"
    assert (routes["/progression"], routes["/atlas"], routes["/deck-v3"]) == ("/CDG_progression.html", "/CDG_treatment_hypothesis_atlas.html", "/CDG_results_review.html")


def test_landing_page_links_exist_and_its_numbers_are_the_decks_and_the_atlas():
    html = (SITE / "index.html").read_text(encoding="utf-8")
    assert 'name="robots" content="noindex, nofollow"' in html and EM_DASH not in html
    assert not re.search(r"<script[^>]+src=|<link[^>]+href=|src=\"http", html), "the landing page needs nothing outside itself (its one script is inline)"
    local = {m for m in re.findall(r'href="((?![a-z]+:)[^"#]+)', re.sub(r"<script>.*?</script>", "", html, flags=re.S))}
    assert set(LATEST_FILES) <= local, "the landing page links the latest (v6) explorer, progression page and tables"
    assert not (set(ARCHIVED_FILES) & local), "archived v3, v4 and v5 files belong on the separate Progression page, not the latest-only landing page"
    for name in local:
        assert (SITE / name).exists(), name
    atlas = json.loads((V3_ATLAS / "data" / "atlas.json").read_text(encoding="utf-8"))
    assert f"{atlas['meta']['genes']} CDG genes" in html

    # Archived v3, v4 and v5 links live on the separate Progression page
    prog = (SITE / "CDG_progression.html").read_text(encoding="utf-8")
    assert 'name="robots" content="noindex, nofollow"' in prog and EM_DASH not in prog
    assert not re.search(r"<script[^>]+src=|<link[^>]+href=|src=\"http", prog), "the progression page needs nothing outside itself"
    prog_links = {m for m in re.findall(r'href="((?![a-z]+:)[^"#]+)', prog)}
    assert set(ARCHIVED_FILES) <= prog_links, "the progression page archives and links all v3, v4 and v5 pages and tables"
    assert "CDG_v6_drug_repurposing_explorer.html" in prog_links and "index.html" in prog_links
    for name in prog_links:
        assert (SITE / name).exists(), name
    m = re.search(r'<script id="progdata" type="application/json">(.*?)</script>', prog, re.S)
    assert m, "the progression page carries its embedded data block"
    v3_meta = json.loads(m.group(1))["v3"]
    deck = json.loads((V3_ATLAS / "deck" / "deck.json").read_text(encoding="utf-8"))
    conf = json.loads((V3_ATLAS / "data" / "confidence.json").read_text(encoding="utf-8"))
    n1 = next(x for x in conf["methods"] if x["key"] == "n1")["sealed"]["topk"]["10"]
    assert v3_meta["slides"] == len(deck["order"]) and v3_meta["genes"] == atlas["meta"]["genes"]
    assert v3_meta["n1_top10_pct"] == round(100 * n1["r"]) and v3_meta["n1_pop_pct"] == round(100 * n1["pop"])


def test_the_root_readme_names_files_that_exist():
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    assert EM_DASH not in readme
    for target in re.findall(r"\]\(([^)#:]+)\)", readme):
        assert (REPO / target).exists(), target


def test_only_the_intended_files_are_served():
    """Everything in the site folder is public once it is deployed: the landing page, the v3, v4, v5 and v6 pages and tables and robots.txt, nothing else."""
    assert sorted(p.name for p in SITE.iterdir()) == sorted(SERVED + SERVED_V4 + SERVED_V5 + SERVED_V6 + SITE_BUILT + ["robots.txt"])


def test_the_gene_finder_of_the_landing_page_lists_the_genes_of_the_atlas():
    html = (SITE / "index.html").read_text(encoding="utf-8")
    atlas = json.loads((V3_ATLAS / "data" / "atlas.json").read_text(encoding="utf-8"))
    listed = re.findall(r'<option value="([^"]+)">', html)
    assert sorted(listed) == sorted(g["g"] for g in atlas["genes"]), "the datalist of index.html is generated from repurposing_v3/atlas/data/atlas.json by site/build_site.py"
    for sym in re.findall(r'class="chip" href="[^"#]+#/gene/([^"]+)"', html):
        assert sym in listed, sym
    assert "CDG_v6_drug_repurposing_explorer.html#/gene/" in html, "the finder opens a gene page of the latest (v6) explorer"
    assert "CDG_v5_treatment_hypothesis_explorer.html" not in html and "CDG_v4_drug_repurposing_explorer.html" not in html, "the finder of the latest-only landing page never opens an archived explorer"


def test_the_terms_of_use_are_stated_where_a_visitor_and_a_reader_look():
    for path in (SITE / "index.html", REPO / "README.md", SITE / "CDG_v6_drug_repurposing_explorer.html", SITE / "CDG_v6_results_deck.html",
                 SITE / "CDG_v5_treatment_hypothesis_explorer.html", SITE / "CDG_v4_drug_repurposing_explorer.html", SITE / "CDG_progression.html",
                 REPO / "repurposing_v6" / "README.md", REPO / "repurposing_v5" / "README.md", REPO / "repurposing_v4" / "README.md"):
        assert "non-commercial research use only" in path.read_text(encoding="utf-8").lower(), path


def test_the_templates_carry_each_placeholder_once_and_no_hand_written_gene_list():
    """A template that lost a placeholder would still build a page, so the builder and this test both insist on exactly one of each."""
    index = (SITE_DIR / "templates" / "index_template.html").read_text(encoding="utf-8")
    prog = (SITE_DIR / "templates" / "progression_template.html").read_text(encoding="utf-8")
    for template, marks in ((index, ("/*FONTS*/", "__GENE_OPTIONS__")), (prog, ("/*FONTS*/", "__DATA__"))):
        for mark in marks:
            assert template.count(mark) == 1, mark
    assert "<option" not in index, "the gene list of the landing page is generated, not written into the template"
    assert EM_DASH not in index and EM_DASH not in prog
