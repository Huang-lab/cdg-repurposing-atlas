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
SERVED = ["CDG_nutrient_atlas.html", "CDG_results_review.html", "cdg_nutrient_atlas_leads.csv", "cdg_other_methods_top_results.csv", "cdg_sources.csv", "cdg_method_confidence.csv", "cdg_compound_weights.csv"]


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
    assert not re.search(r"<script|<link[^>]+href=|src=\"http", html), "the landing page needs nothing outside itself"
    local = {m for m in re.findall(r'href="((?![a-z]+:)[^"#]+)', html)}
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
