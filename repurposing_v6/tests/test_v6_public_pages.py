"""Tests of the version 6 tables, biological lead rankings, checked citations, explorer, landing page, and progression page."""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

V6 = Path(__file__).resolve().parents[1]
REPO = V6.parent
ATLAS = V6 / "atlas_v6"
SITE = REPO / "site_v6" / "served"   # the pages of version 6, kept exactly as they were served
TEMPLATES = REPO / "site_v6" / "templates"
EM_DASH = chr(0x2014)
MACHINE_PATHS = ("/" + "Users/", "/" + "home/")

TABLES_V6 = (
    "cdg_198_approved_drug_hypotheses_v6.csv",
    "cdg_198_clean_nutrient_hypotheses_v6.csv",
    "cdg_198_tried_or_avoid_v6.csv",
    "cdg_198_per_gene_summary_v6.csv",
    "cdg_v6_method_scorecard.csv",
    "cdg_v6_evidence_sources.csv",
)
EXPLORER_V6 = "CDG_v6_drug_repurposing_explorer.html"
DECK_V6 = "CDG_v6_results_deck.html"

JARGON_WORDS = (
    "MRR", "Mann-Whitney", "sealed_C", "sealed_D", "dev_v4", "v3_B_regression",
    "blockB", "pChEMBL", "ordinal stack", "K1_without", "ENGINE__", "stack_v5",
    "stack_v6", "PROTOCOL_FROZEN", "library_v4", "V4_devonly", "V4_genespec",
    "D_v6_approved", "N_v6_nutr", "NOT_GRADED", "cdg_198_", "cdg_v5_", "cdg_v6_",
    ".csv", ".json", ".py",
)


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def visible_text(html: str) -> str:
    html = re.sub(r"<(script|style)\b.*?</\1>", " ", html, flags=re.S | re.I)
    html = re.sub(r"<[^>]+>", " ", html)
    return " ".join(html.split())


def test_classic_cdg_therapies_rank_first_and_bad_leads_are_withheld():
    drugs = pd.read_csv(ATLAS / "cdg_198_approved_drug_hypotheses_v6.csv", dtype=str, keep_default_na=False)
    nutr = pd.read_csv(ATLAS / "cdg_198_clean_nutrient_hypotheses_v6.csv", dtype=str, keep_default_na=False)
    avoid = pd.read_csv(ATLAS / "cdg_198_tried_or_avoid_v6.csv", dtype=str, keep_default_na=False)
    summary = pd.read_csv(ATLAS / "cdg_198_per_gene_summary_v6.csv", dtype=str, keep_default_na=False)

    assert len(summary) == 198
    assert len(drugs) == 1376 and len(nutr) == 235 and len(avoid) == 68

    # Classic CDG monosaccharide and nucleoside therapies rank #1 naturally
    assert "mannose" in nutr[(nutr["gene"] == "MPI") & (nutr["rank_within_gene"] == "1")].iloc[0]["nutrient_name"].lower()
    assert "galactose" in nutr[(nutr["gene"] == "PGM1") & (nutr["rank_within_gene"] == "1")].iloc[0]["nutrient_name"].lower()
    assert "galactose" in nutr[(nutr["gene"] == "SLC35A2") & (nutr["rank_within_gene"] == "1")].iloc[0]["nutrient_name"].lower()
    assert "fucose" in nutr[(nutr["gene"] == "SLC35C1") & (nutr["rank_within_gene"] == "1")].iloc[0]["nutrient_name"].lower()
    assert "uridine" in nutr[(nutr["gene"] == "CAD") & (nutr["rank_within_gene"] == "1")].iloc[0]["nutrient_name"].lower()
    assert "uridine triacetate" in drugs[(drugs["gene"] == "CAD") & (drugs["rank_within_gene"] == "1")].iloc[0]["drug_name"].lower()

    # Carglumic acid (CPS1 activator, not CAD) and DHODH inhibitors are absent from CAD drugs
    cad_drugs = drugs[drugs["gene"] == "CAD"]["drug_name"].str.lower().tolist()
    assert "carglumic acid" not in cad_drugs
    assert "leflunomide" not in cad_drugs and "teriflunomide" not in cad_drugs

    # DHDDS and NUS1 rank lonafarnib without bisphosphonates; bisphosphonates are on tried_or_avoid
    for gene in ("DHDDS", "NUS1"):
        g_drugs = drugs[drugs["gene"] == gene]
        mech = g_drugs[g_drugs["evidence_tier"].str.startswith(("Tier_A", "Tier_B"))]
        assert len(mech) == 1 and mech.iloc[0]["drug_name"].lower() == "lonafarnib"
        assert not g_drugs["drug_name"].str.lower().str.contains("dronate|dronic").any()

    # Negative trials and restricted sugars sit on tried_or_avoid and not as computational leads
    avoid_pairs = {(r["gene"], r["intervention"].lower()) for r in avoid.to_dict("records")}
    assert ("MAGT1", "magnesium") in avoid_pairs
    assert ("PMM2", "epalrestat") in avoid_pairs
    assert ("EXT1", "palovarotene") in avoid_pairs
    assert not ((drugs["gene"] == "PMM2") & (drugs["drug_name"].str.lower() == "epalrestat")).any()
    assert not ((nutr["gene"] == "GALE") & nutr["nutrient_name"].str.lower().isin(["galactose", "d-galactose", "lactose"])).any()


def test_every_cited_source_in_v6_is_in_evidence_sources_table():
    drugs = pd.read_csv(ATLAS / "cdg_198_approved_drug_hypotheses_v6.csv", dtype=str, keep_default_na=False)
    nutr = pd.read_csv(ATLAS / "cdg_198_clean_nutrient_hypotheses_v6.csv", dtype=str, keep_default_na=False)
    avoid = pd.read_csv(ATLAS / "cdg_198_tried_or_avoid_v6.csv", dtype=str, keep_default_na=False)
    sources = pd.read_csv(ATLAS / "cdg_v6_evidence_sources.csv", dtype=str, keep_default_na=False)

    html = read(ATLAS / EXPLORER_V6)
    payload = json.loads(re.search(r'<script id="v6data" type="application/json">(.*?)</script>', html, re.S).group(1))
    ctx_cells = [c["records"] for clist in payload["context"].values() for c in clist]

    counts: Counter[str] = Counter()
    for cell in list(drugs["cdg_evidence_records"]) + list(nutr["cdg_evidence_records"]) + list(avoid["evidence_records"]) + ctx_cells:
        for tok in str(cell or "").split(";"):
            t = tok.strip()
            if t:
                counts[t] += 1

    listed = {f"{r['record_type']}:{r['record_id']}": int(r["rows_citing"]) for r in sources.to_dict("records")}
    assert dict(counts) == listed
    assert (sources["check_result"] == "checked").sum() >= 344


def test_standalone_v6_files_are_byte_identical_and_site_pages_match_facts():
    for fn in (*TABLES_V6, EXPLORER_V6, DECK_V6):
        assert (SITE / fn).read_bytes() == (ATLAS / fn).read_bytes(), fn

    sf = json.loads(read(ATLAS / "site_facts_v6.json"))
    L = sf["lists"]
    B = sf["benchmarks"]
    landing = visible_text(read(SITE / "index.html"))
    for expected in (
        f"Latest release: version 6 ({sf['dates']['release']})",
        f"{sf['deck']['slides']} slides",
        f"{L['genes_any_lead']} of {L['genes']}",
        f"{L['genes_cdg_evidence']} of {L['genes']}",
        f"{L['track_a_rows']:,} approved human drug rows across {L['genes_any_drug']} genes",
        f"{L['track_b_rows']:,} clean supplementable nutrient, bypass and sugar-donor rows across {L['genes_nutr']} genes",
        f"{L['avoid_rows']} pairs",
        f"{B['block_b_drug_top10']} of {B['block_b_drug_covered']} known drug treatments",
        f"{B['block_b_nutr_top10']} of {B['block_b_nutr_covered']} known nutrient treatments",
        f"{B['block_c_drug_top10']} of {B['block_c_drug_covered']} true drugs in the top ten",
        f"{B['block_d_drug_top10']} of {B['block_d_drug_covered']}",
        "For non-commercial research use only.",
        "not blind",
    ):
        assert expected in landing, expected

    prog = read(SITE / "CDG_progression.html")
    v5_to_v6 = visible_text(prog[prog.index('<section class="card" id="v5-vs-v6">'):prog.index('<section class="card" id="v4-vs-v5">')])
    assert f"across {L['genes_any_lead']} of the {L['genes']} CDG genes" in v5_to_v6
    assert "Version 5 is now deprecated and archived" in v5_to_v6
    assert DECK_V6 in read(SITE / "index.html") and DECK_V6 in prog and DECK_V6 in read(SITE / EXPLORER_V6)
    assert not [w for w in JARGON_WORDS if w in landing], [w for w in JARGON_WORDS if w in landing]
    assert not [w for w in JARGON_WORDS if w in v5_to_v6], [w for w in JARGON_WORDS if w in v5_to_v6]


def test_v6_results_deck_is_offline_verified_plain_english_and_deterministic():
    deck_path = SITE / DECK_V6
    html_text = read(deck_path)
    sf = json.loads(read(ATLAS / "site_facts_v6.json"))
    assert deck_path.stat().st_size < 4_800_000
    assert EM_DASH not in html_text and not any(mp in html_text for mp in MACHINE_PATHS)
    assert 'name="robots" content="noindex, nofollow"' in html_text
    assert "Content-Security-Policy" in html_text
    assert not re.search(r"<(?:script|img|iframe|link)\b[^>]*\b(?:src|href)\s*=\s*[\"']?(?:https?:)?//", html_text, re.I)

    frames = re.findall(r'<div class="frame" data-id="([^"]+)"', html_text)
    assert len(frames) == sf["deck"]["slides"] == 26 and len(set(frames)) == len(frames)

    vtxt = visible_text(html_text)
    assert "For non-commercial research use only." in vtxt
    assert "never a clinical recommendation" in vtxt
    assert "not blind" in vtxt
    assert "deprecated" in vtxt.lower()
    bad_jargon = [w for w in JARGON_WORDS if w in vtxt]
    assert not bad_jargon, bad_jargon

    # Every external URL in the deck goes to checked PubMed or ClinicalTrials.gov records only
    sources = pd.read_csv(ATLAS / "cdg_v6_evidence_sources.csv", dtype=str, keep_default_na=False)
    checked_pmids = set(sources[(sources["record_type"] == "PMID") & (sources["check_result"] == "checked")]["record_id"])
    checked_ncts = set(sources[(sources["record_type"] == "NCT") & (sources["check_result"] == "checked")]["record_id"])
    urls = set(re.findall(r'href="(https?://[^"]+)"', html_text))
    assert urls, "expected verified PubMed/NCT citation links in the deck"
    for url in urls:
        m_pm = re.fullmatch(r"https://pubmed\.ncbi\.nlm\.nih\.gov/(\d+)/", url)
        m_nct = re.fullmatch(r"https://clinicaltrials\.gov/study/(NCT\d{8})", url)
        assert m_pm or m_nct, f"unexpected external link in deck: {url}"
        if m_pm:
            assert m_pm.group(1) in checked_pmids, f"unverified PMID in deck: {url}"
        if m_nct:
            assert m_nct.group(1) in checked_ncts, f"unverified NCT in deck: {url}"
    for tag in re.findall(r'<a\b[^>]*href="https?://[^"]+"[^>]*>', html_text):
        assert 'target="_blank"' in tag and 'rel="noopener noreferrer"' in tag, tag

    # Every relative href in the deck points to an existing served file
    for rel in re.findall(r'href="((?!https?:|#)[^"#]+)"', html_text):
        assert (SITE / rel).is_file(), f"deck links missing served file: {rel}"

    # Deterministic across PYTHONHASHSEED values
    baseline = deck_path.read_bytes()
    for seed in ("0", "1"):
        env = {**os.environ, "PYTHONHASHSEED": seed}
        done = subprocess.run([sys.executable, str(ATLAS / "build_deck_v6.py")], capture_output=True, text=True, env=env, cwd=REPO)
        assert done.returncode == 0, done.stdout + done.stderr
        assert (ATLAS / DECK_V6).read_bytes() == baseline, f"deck differed under PYTHONHASHSEED={seed}"


def test_markdown_docs_follow_one_sentence_per_line_and_no_em_dash_or_machine_path():
    # `README.md` and `AGENTS.md` at the root of the repository describe the site that is served and the repository as a whole, not this package;
    # `site/tests/test_site.py` asks the same of them, and of `ARCHIVES.md` as well (KNOWN_DEFECTS.md, "Changes made on 7 Dec 2026").
    docs = [
        V6 / "README.md",
        V6 / "METHODS.md",
        V6 / "TABLES.md",
        V6 / "CHANGES_FROM_V4_AND_V5.md",
        V6 / "KNOWN_DEFECTS.md",
        V6 / "methods" / "ENGINE_CHANGES_V6.md",
        V6 / "benchmark" / "PROTOCOL_V6.md",
    ]
    for path in docs:
        text = read(path)
        assert EM_DASH not in text, path
        assert not any(mp in text for mp in MACHINE_PATHS), path
        in_code = False
        for ln in text.splitlines():
            if ln.lstrip().startswith("```"):
                in_code = not in_code
                continue
            if in_code or not ln.strip() or ln.lstrip().startswith(("|", "#")):
                continue
            body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", ln)
            body = re.sub(r"`[^`]*`", "x", body)
            assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"{path.name}: two sentences on one line: {ln[:110]}"
