"""Public pages: what the pages say in plain English is computed from the tables, and the pages carry the corrections of 28 Nov 2026.

The pages are read by people who are not data scientists, so these tests guard three things:
- every number that the explorer quotes about the lists comes from the tables, and the library numbers in its text match the library file;
- the pages carry the sections that tell a reader what changed, what was corrected and what is still wrong, and the version 3 pages point to the explorer;
- the visible text of the landing page and of the explorer uses plain words and not the names of files, tests and columns.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
V4 = REPO / "repurposing_v4"
ATLAS = V4 / "atlas_v4"
SITE = REPO / "site_v6" / "served"   # the pages of version 6 and the archived pages beside them, kept exactly as they were served
EXPLORER = SITE / "CDG_v4_drug_repurposing_explorer.html"
TEMPLATE = ATLAS / "explorer_v4_template.html"
PROGRESSION = SITE / "CDG_progression.html"
PROG_TEMPLATE = REPO / "site_v6" / "templates" / "progression_template.html"   # the page belongs to no single version: site_v6/build_site.py builds it

sys.path.insert(0, str(V4 / "benchmark" / "harness"))
import layer_hit_rates as lhr  # noqa: E402


def read(p: Path) -> str:
    return p.read_text(encoding="utf-8")


def payload() -> dict:
    m = re.search(r'<script id="v4data" type="application/json">(.*?)</script>', read(EXPLORER), re.S)
    assert m, "the explorer carries no data block"
    return json.loads(m.group(1))


def prog_payload() -> dict:
    m = re.search(r'<script id="progdata" type="application/json">(.*?)</script>', read(PROGRESSION), re.S)
    assert m, "the progression page carries no data block"
    return json.loads(m.group(1))


def visible_text(html: str) -> str:
    """The words a reader sees: scripts, styles and tags removed."""
    html = re.sub(r"<(script|style)\b.*?</\1>", " ", html, flags=re.S | re.I)
    html = re.sub(r"<[^>]+>", " ", html)
    return re.sub(r"\s+", " ", html)


def test_the_facts_quoted_by_the_explorer_are_recomputed_from_the_published_tables():
    data = payload()
    f = data["facts"]
    a = pd.read_csv(ATLAS / "cdg_198_approved_drug_hypotheses_v4.csv", dtype=str).fillna("")
    nutr_df = pd.read_csv(ATLAS / "cdg_198_clean_nutrient_hypotheses_v4.csv", dtype=str).fillna("")
    s = pd.read_csv(ATLAS / "cdg_198_per_gene_summary_v4.csv", dtype=str).fillna("")
    manifest = json.loads(read(ATLAS / "ATLAS_V4_MANIFEST.json"))["counts"]
    tier = a["evidence_tier"].str[:6]
    strong = a[tier.isin(["Tier_A", "Tier_B"])]
    upstream = strong["primary_layer"].map(lambda x: lhr.layer_group(x) in {"M1_humangem", "M1_reactome", "M2_humangem"})
    drugs = s["v4_total_approved_drugs"].astype(int)
    nutr = s["v4_clean_nutrients"].astype(int)
    assert f["rows"] == len(a) == manifest["track_a_rows"]
    assert f["track_b_rows"] == len(nutr_df) == manifest["track_b_rows"]
    assert (f["tier_a"], f["tier_b"], f["tier_c"]) == tuple(int((tier == t).sum()) for t in ("Tier_A", "Tier_B", "Tier_C"))
    assert f["tier_a"] + f["tier_b"] == manifest["track_a_tier_ab_rows"]
    assert f["ab_from_metabolic"] == int((strong["primary_engine"] == "metabolic_drug_v4").sum()) == manifest["track_a_tier_ab_rows_from_metabolic_engine"]
    assert f["ab_from_m1m2"] == int(upstream.sum()) == manifest["track_a_tier_ab_rows_from_m1_m2_layers"]
    assert f["unconfirmed"] == int((a["approval_basis"] != "chembl_35_max_phase_4").sum()) == manifest["track_a_rows_without_chembl_approval_record"]
    assert f["genes_any_drug"] == int((drugs > 0).sum()) and f["genes_nutr"] == int((nutr > 0).sum())
    assert f["genes_mech"] == int((s["v4_mechanistic_approved_drugs"].astype(int) > 0).sum())
    assert f["genes_only_c"] == manifest["cdg_genes_with_v4_exploratory_only_approved_drug"]
    assert f["genes_any_lead"] == manifest["cdg_genes_with_any_v4_hypothesis"]
    assert f["genes_no_drug"] == int((drugs == 0).sum()) and f["genes_no_lead"] == int(((drugs == 0) & (nutr == 0)).sum())
    assert f["quarantined"] == manifest["quarantined_biochemical_defects"]
    assert f["excluded"] == manifest["library_rows_excluded_from_cdg_tables"] and f["excluded_total"] == sum(f["excluded"].values())
    hits = pd.read_csv(V4 / "methods" / "target_chaperone_v4" / "cdg198_hits.csv", dtype=str)
    assert f["target_method_genes"] == hits["gene"].nunique()
    assert len(s) == 198
    # Key results block matches verified Block C hits and 198-gene coverage
    kr = data["keyResults"]
    assert len(kr["blockC_hits"]) == 10 and kr["blockC_covered"] == 43 and kr["blockC_ties_over_1000"] == 27
    assert sum(x["total"] for x in kr["arch_breakdown"]) == 198
    assert len(kr["uncovered_drug_genes"]) == f["genes_no_drug"] == 32
    assert len(kr["uncovered_any_genes"]) == f["genes_no_lead"] == 18
    assert len(kr["highlights_drug"]) >= 8 and len(kr["highlights_nutr"]) >= 8 and len(kr["watchlist"]) >= 4
    assert any(x["gene"] == "CAD" and x["nutrient"].lower() == "uridine" for x in kr["highlights_nutr"])
    # Latest-version-only explorer carries only v4 benchmark rows; v3 comparison lives on the Progression page
    assert all(m["ver"] == "v4" for m in data["bench"]["blockB"] + data["bench"]["sealedC"])
    prog = prog_payload()
    assert any(m["ver"] == "v3" for m in prog["blockB"]) and any(m["ver"] == "v4" for m in prog["blockB"])
    assert prog["v4"]["rows"] == len(a) and prog["v4"]["track_b_rows"] == len(nutr_df)


def test_the_layer_table_of_the_explorer_is_the_stored_hit_rate_table():
    stored = pd.read_csv(V4 / "benchmark" / "results" / "layer_hit_rates_dev_and_B.csv")
    shown = pd.DataFrame(payload()["layers"])
    assert list(shown.columns) == list(stored.columns)
    pd.testing.assert_frame_equal(shown.reset_index(drop=True), stored.reset_index(drop=True), check_dtype=False)


def test_the_library_numbers_in_the_page_text_match_the_library_file():
    lib = pd.read_csv(V4 / "shared" / "library_v4" / "L_drug_approved_v4.csv", dtype=str).fillna("")
    nut = pd.read_csv(V4 / "shared" / "library_v4" / "L_nutr_clean_v4.csv", dtype=str).fillna("")
    tags = lib["sources"].str.split(";")
    confirmed = int(tags.map(lambda t: "chembl_approved_v4" in t).sum())
    skeleton = int(tags.map(lambda t: "chembl_approved_conn14" in t).sum())
    older = len(lib) - confirmed - skeleton
    assert (len(lib), confirmed, older, skeleton) == (4375, 3321, 958, 96)
    assert len(nut) == 1078
    template = read(TEMPLATE)
    for text in ("4,375 library entries", "3,321 are confirmed by ChEMBL 35", "about 4,400", "1,045", "4,355"):
        assert text in template, text
    # random ranking: 10 of about 4,400 drugs is 0.2 percent, as the page says
    assert round(100 * 10 / len(lib), 1) == 0.2 and "about 0.2%" in template


def test_the_pages_carry_what_changed_what_was_corrected_and_what_is_still_wrong():
    template = read(TEMPLATE)
    for heading in ("How far to trust this page", "Key results in plain English",
                    "Known problems and limits", "How often each rule found a true treatment",
                    "What the CDG lists leave out, and why", "Words used on this page",
                    "CDG_progression.html"):
        assert heading in template, heading
    for label in ("Passed all checks", "Partial pass", "Some checks passed", "Did not pass", "Too few cases", "Approval not confirmed"):
        assert label in template, label
    prog = read(PROG_TEMPLATE)
    for heading in ("Project Progression", "What changed from Version 3 to Version 4",
                    "28 November 2026", "29 November 2026", "Earlier version archive"):
        assert heading in prog, heading
    index = read(SITE / "index.html")
    assert "CDG_progression.html" in index
    # Version 4 is archived since 1 Dec 2026 (KNOWN_DEFECTS.md, "Changes made on 1 Dec 2026"): the landing page shows the latest version (5) and no longer links the explorer of version 4,
    # whose address moved to the archive section of the progression page; the explorer still opens on its key results and its methods, and now says that it is archived.
    assert "CDG_v4_drug_repurposing_explorer.html" not in index, "the landing page shows only the latest version"
    assert "CDG_v4_drug_repurposing_explorer.html" in read(PROGRESSION), "the progression page links the archived explorer of version 4"
    assert 'href="#/results"' in template and 'href="#/methods"' in template, "the archived explorer still opens on its key results and its methods"
    assert 'id="archive-banner"' in template and "Version 6 is the latest" in template and 'href="CDG_v6_drug_repurposing_explorer.html"' in template, "the archived explorer says so and links the explorer of version 6"
    assert "Archived version (v4)" in template and "Latest version (v4)" not in template and "Latest release (version 4)" not in template
    # landing page focuses strictly on the latest version (archived v3 links live on CDG_progression.html)
    assert "CDG_treatment_hypothesis_atlas.html" not in index
    assert "CDG_results_review.html" not in index
    # the archived version 3 pages say that a later explorer exists and which of their safety statements holds for which ranker
    atlas = read(SITE / "CDG_treatment_hypothesis_atlas.html")
    deck = read(SITE / "CDG_results_review.html")
    assert "CDG_v4_drug_repurposing_explorer.html" in atlas and "Open the drug explorer" in atlas
    assert "the nutrient ranker does not push harmful pairs down" in deck
    assert "Version 4 of the drug lists (28 Nov 2026) is a separate explorer" in deck
    assert EXPLORER.exists() and PROGRESSION.exists()


def test_the_visible_text_of_the_landing_page_uses_plain_words():
    text = visible_text(read(SITE / "index.html"))
    for jargon in ("MRR", "Mann-Whitney", "sealed_C", "dev_v4", "v3_B_regression", "blockB", "G2 ", "G5 ", "pChEMBL", "ordinal stack"):
        assert jargon not in text, jargon
    assert "not blind" in text and "non-commercial research use only" in text.lower()
    assert chr(0x2014) not in text


def test_the_explorer_template_uses_plain_words_where_a_reader_sees_them():
    template = read(TEMPLATE)
    prog = read(PROG_TEMPLATE)
    for page in (template, prog):
        for jargon in ("Mann-Whitney", "Separates harmful pairs", "Unsafe", "validated on held-out Block B", "recall@", "Recall@"):
            assert jargon not in page, jargon
        assert chr(0x2014) not in page
    # the scorer verdicts keep their original words only inside tooltips and the table of the raw scorecard
    assert "Scorer verdict: not validated." in template
    # every tab opens with a plain lede or card, so none of them starts with a bare table of numbers
    for tab in ("p-overview", "p-results", "p-genes", "p-bench", "p-methods"):
        assert f'id="{tab}"' in template, tab


def test_the_warning_sentences_of_the_lead_tables_use_plain_words():
    """The caveats show on every lead card and in the downloaded tables, so they must not use the names of scores and files."""
    jargon = ("contraindication prior", "overall_priority_score", "CNS MPO", "LINCS/GEO", "substrate of the missing step",
              "perturbation hypothesis", "peripheral feasibility")
    for name in ("cdg_198_approved_drug_hypotheses_v4.csv", "cdg_198_clean_nutrient_hypotheses_v4.csv"):
        caveats = pd.read_csv(ATLAS / name, dtype=str).fillna("")["caveats"]
        for word in jargon:
            assert not caveats.str.contains(word, regex=False).any(), (name, word)
    drugs = pd.read_csv(ATLAS / "cdg_198_approved_drug_hypotheses_v4.csv", dtype=str).fillna("")
    upstream = drugs[drugs["caveats"].str.contains("'upstream inhibitor' rule", regex=False)]
    assert len(upstream) > 0 and upstream["caveats"].str.contains("blocks an enzyme just before the broken step", regex=False).all()
    assert drugs["caveats"].str.contains("Exploratory lead from cell-line experiments", regex=False).sum() == payload()["facts"]["tier_c"]


def test_a_gain_that_reaches_the_threshold_but_still_fails_is_explained_on_the_overview():
    """v4 nutrients on block B have a gain of +0.020 and still fail, because the gain falls below +0.010 without two disease groups."""
    rows = payload()["bench"]["blockB"] + payload()["bench"]["sealedC"]
    slipping = [m for m in rows if m["gain"] >= 0.02 and not m["gates"]["G2"]]
    assert slipping and all(m["jack"] < 0.01 or m["top2"] < 0.01 for m in slipping)
    template = read(TEMPLATE)
    assert "&dagger; The gain reaches +0.020 but falls below +0.010 when one or two disease groups are left out" in template


def _luminance(hex_colour: str) -> float:
    r, g, b = (int(hex_colour.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4))
    lin = [c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4 for c in (r, g, b)]
    return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]


def _contrast(a: str, b: str) -> float:
    hi, lo = sorted((_luminance(a), _luminance(b)), reverse=True)
    return (hi + 0.05) / (lo + 0.05)


def test_colour_tokens_keep_the_text_contrast_of_wcag_aa():
    """An accessibility scan of 28 Nov 2026 found badge and warning text below 4.5:1; these tokens are what fixed it."""
    template = read(TEMPLATE)
    palettes = re.findall(r"--tierB: (#[0-9A-Fa-f]{6}); --tierC: (#[0-9A-Fa-f]{6}); --tierD: (#[0-9A-Fa-f]{6});", template)
    assert len(palettes) == 3, "one light palette, and the dark palette once for the system setting and once for the switch"
    light, *dark = palettes
    # badge text: dark ink on the light palette (#10212b on B and C, #2b1c0a on D), light ink on the dark palette (#EDEAE0)
    assert _contrast("#10212b", light[0]) >= 4.5 and _contrast("#10212b", light[1]) >= 4.5 and _contrast("#2b1c0a", light[2]) >= 4.5
    for tokens in dark:
        for background in tokens:
            assert _contrast("#EDEAE0", background) >= 4.5, background
    for path in (TEMPLATE, PROG_TEMPLATE):
        txt = read(path)
        warn = re.search(r"--warn: (#[0-9A-Fa-f]{6});", txt)
        panel = re.search(r"--panel: (#[0-9A-Fa-f]{6});", txt)
        assert warn and panel and _contrast(warn.group(1), panel.group(1)) >= 4.5, path.name
        ok_pairs = re.findall(r"--ok-bg: (#[0-9A-Fa-f]{6}); --ok-fg: (#[0-9A-Fa-f]{6});", txt)
        assert len(ok_pairs) == 3 and all(_contrast(fg, bg) >= 4.5 for bg, fg in ok_pairs), path.name
    atlas = read(REPO / "repurposing_v3" / "atlas" / "assets" / "atlas_template.html")
    light = re.search(r"--bg: (#[0-9A-Fa-f]{6}); --panel: (#[0-9A-Fa-f]{6}); --panel-2: (#[0-9A-Fa-f]{6});.*?--warn: (#[0-9A-Fa-f]{6});", atlas)
    assert light, "the light palette of the atlas moved"
    for background in light.groups()[:3]:
        assert _contrast(light.group(4), background) >= 4.5, background
