"""Tests of the repository around the package that concern version 3: the copies of its built files and its start page.

Run from the package folder: python -I -m pytest -q atlas/tests
The tests are skipped when the package is used without the repository around it.

The tests of the site folder as a whole (what is served, the Vercel configuration, the landing page, the progression page, the root README)
moved to `site/tests/test_site.py` on 30 Nov 2026, so that adding a version no longer edits this package.
"""
from pathlib import Path

import pytest

ATLAS = Path(__file__).resolve().parent.parent
REPO = ATLAS.parent.parent
SITE = REPO / "site_v6" / "served"   # the pages of version 6 and the archived pages beside them, kept exactly as they were served
here = pytest.mark.skipif(not (REPO / "vercel.json").exists(), reason="the package is used without its repository")
SERVED = ["CDG_treatment_hypothesis_atlas.html", "CDG_results_review.html", "cdg_nutrient_leads.csv", "cdg_other_methods_top_results.csv", "cdg_sources.csv", "cdg_method_confidence.csv", "cdg_compound_weights.csv"]


@here
@pytest.mark.skipif(not (ATLAS / "dist" / "cdg_sources.csv").exists(), reason="atlas not built")
@pytest.mark.parametrize("name", SERVED)
def test_standalone_reports_equal_the_atlas_dist(name):
    assert (SITE / name).read_bytes() == (ATLAS / "dist" / name).read_bytes(), f"{name}: copy the file of atlas/dist to site_v6/served after a rebuild"


@here
@pytest.mark.skipif(not (ATLAS / "dist" / "CDG_treatment_hypothesis_atlas.html").exists(), reason="atlas not built")
def test_the_atlas_opens_on_a_start_page_for_first_time_visitors():
    page = (ATLAS / "dist" / "CDG_treatment_hypothesis_atlas.html").read_text(encoding="utf-8")
    assert "<title>CDG Treatment Hypothesis Atlas</title>" in page and 'id="p-start"' in page
    assert "['start', 'Start here']" in page and "(location.hash || '#/start')" in page
    for needle in ("Look up your gene", "What this is", "How to read a lead", "How it was tested", "Glossary", "non-commercial research use only"):
        assert needle in page, needle
