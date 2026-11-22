"""Tests of the repository around the package: the review page, its Vercel configuration and the copies of the built files.

Run from the package folder: python -I -m pytest -q atlas/tests
The tests are skipped when the package is used without the repository around it.
"""
import json
import re
from pathlib import Path

import pytest

ATLAS = Path(__file__).resolve().parent.parent
REPO = ATLAS.parent.parent
SITE = REPO / "standalone_reports"
EM_DASH = chr(0x2014)
here = pytest.mark.skipif(not (REPO / "vercel.json").exists(), reason="the package is used without its repository")
SERVED = ["CDG_treatment_hypothesis_atlas.html", "CDG_results_review.html", "cdg_nutrient_leads.csv", "cdg_other_methods_top_results.csv", "cdg_sources.csv", "cdg_method_confidence.csv", "cdg_compound_weights.csv"]


@here
@pytest.mark.skipif(not (ATLAS / "dist" / "cdg_sources.csv").exists(), reason="atlas not built")
@pytest.mark.parametrize("name", SERVED)
def test_standalone_reports_equal_the_atlas_dist(name):
    assert (SITE / name).read_bytes() == (ATLAS / "dist" / name).read_bytes(), f"{name}: copy the file of atlas/dist to standalone_reports after a rebuild"


@here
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


@here
def test_landing_page_links_exist_and_its_numbers_are_the_decks_and_the_atlas():
    html = (SITE / "index.html").read_text(encoding="utf-8")
    assert 'name="robots" content="noindex, nofollow"' in html and EM_DASH not in html
    assert not re.search(r"<script[^>]+src=|<link[^>]+href=|src=\"http", html), "the landing page needs nothing outside itself (its one script is inline)"
    local = {m for m in re.findall(r'href="((?![a-z]+:)[^"#]+)', re.sub(r"<script>.*?</script>", "", html, flags=re.S))}   # the links of the markup, not the strings of the script
    assert set(SERVED) <= local, "the landing page links the two pages and the five tables"
    for name in local:
        assert (SITE / name).exists(), name
    deck = json.loads((ATLAS / "deck" / "deck.json").read_text(encoding="utf-8"))
    atlas = json.loads((ATLAS / "data" / "atlas.json").read_text(encoding="utf-8"))
    assert f"{len(deck['order'])} slides" in html and f"{atlas['meta']['genes']} CDG genes" in html
    conf = json.loads((ATLAS / "data" / "confidence.json").read_text(encoding="utf-8"))
    n1 = next(m for m in conf["methods"] if m["key"] == "n1")["sealed"]["topk"]["10"]
    assert f"{round(100 * n1['r'])}% of covered pairs" in html and f"{round(100 * n1['pop'])}% for a table" in html


@here
def test_the_root_readme_names_files_that_exist():
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    assert EM_DASH not in readme
    for target in re.findall(r"\]\(([^)#:]+)\)", readme):
        assert (REPO / target).exists(), target


@here
def test_only_the_intended_files_are_served():
    """Everything in the site folder is public once it is deployed: the landing page, the two pages, the five tables and robots.txt, nothing else."""
    assert sorted(p.name for p in SITE.iterdir()) == sorted(SERVED + ["index.html", "robots.txt"])


@here
def test_the_gene_finder_of_the_landing_page_lists_the_genes_of_the_atlas():
    html = (SITE / "index.html").read_text(encoding="utf-8")
    atlas = json.loads((ATLAS / "data" / "atlas.json").read_text(encoding="utf-8"))
    listed = re.findall(r'<option value="([^"]+)">', html)
    assert sorted(listed) == sorted(g["g"] for g in atlas["genes"]), "regenerate the datalist of index.html from atlas/data/atlas.json"
    for sym in re.findall(r'class="chip" href="[^"#]+#/gene/([^"]+)"', html):
        assert sym in listed, sym
    assert "CDG_treatment_hypothesis_atlas.html#/gene/" in html, "the finder opens a gene page of the atlas"


@here
@pytest.mark.skipif(not (ATLAS / "dist" / "CDG_treatment_hypothesis_atlas.html").exists(), reason="atlas not built")
def test_the_atlas_opens_on_a_start_page_for_first_time_visitors():
    page = (ATLAS / "dist" / "CDG_treatment_hypothesis_atlas.html").read_text(encoding="utf-8")
    assert "<title>CDG Treatment Hypothesis Atlas</title>" in page and 'id="p-start"' in page
    assert "['start', 'Start here']" in page and "(location.hash || '#/start')" in page
    for needle in ("Look up your gene", "What this is", "How to read a lead", "How it was tested", "Glossary", "non-commercial research use only"):
        assert needle in page, needle


@here
def test_the_terms_of_use_are_stated_where_a_visitor_and_a_reader_look():
    for path in (SITE / "index.html", REPO / "README.md"):
        assert "non-commercial research use only" in path.read_text(encoding="utf-8").lower(), path
