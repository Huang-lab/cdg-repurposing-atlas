"""Review tests: the documents say what the data say, the scorecard explains its own verdicts, and the builder reads columns that exist.

Each test here guards a defect that the review of 28 Nov 2026 found:
- a builder key that never matched (n_known_missense was 0 for every gene, 155 of 198 bench assays were the generic fallback);
- documents that quoted figures the scorecard does not hold;
- a scorecard whose verdict could not be traced to its columns.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
V4 = REPO / "repurposing_v4"
ATLAS = V4 / "atlas_v4"
SITE = REPO / "site_v6" / "served"   # the pages of version 6 and the archived pages beside them, kept exactly as they were served
SCORECARD = V4 / "benchmark" / "results" / "v4_confirmatory_scorecard.csv"
CHECKED_SOURCES = V4 / "methods" / "curation_v4" / "checked_sources_v4.csv"

sys.path.insert(0, str(ATLAS))
sys.path.insert(0, str(V4 / "benchmark" / "harness"))
sys.path.insert(0, str(V4 / "methods" / "curation_v4"))
import biochemical_rules_v4 as cur  # noqa: E402
import build_atlas_v4 as ba  # noqa: E402
import layer_hit_rates as lhr  # noqa: E402


def read(p: Path) -> str:
    return p.read_text(encoding="utf-8")


def scorecard() -> pd.DataFrame:
    return pd.read_csv(SCORECARD, dtype=str).fillna("")


def row(df: pd.DataFrame, model: str, split: str) -> pd.Series:
    sub = df[(df["model"] == model) & (df["split"] == split)]
    assert len(sub) == 1, (model, split)
    return sub.iloc[0]


def flag(v: str):
    return {"True": True, "False": False}.get(v)


def test_scorecard_has_the_columns_that_explain_its_verdicts_and_marks_each_split():
    df = scorecard()
    for col in ("split_role", "G3b_mrr_vs_popularity", "mrr_diff_vs_pop", "p_mrr_vs_pop"):
        assert col in df.columns, col
    assert dict(zip(df["split"], df["split_role"])) == {
        "dev_v4": "development_in_sample",
        "v3_B_regression": "spent_in_v3",
        "sealed_C": "sealed_one_shot",
    }
    assert len(df) == 24 and df.groupby("split").size().eq(8).all()


def test_every_verdict_follows_from_the_gate_columns_next_to_it():
    """Re-derive the verdict with the rule of the frozen scorer (repurposing_v3/benchmark/harness/score.py) so that a hand edit of a verdict is caught."""
    for r in scorecard().itertuples(index=False):
        g1, g2, g3, g3a, g3b, g4, g5 = (flag(getattr(r, c)) for c in ("G1_power", "G2_skill", "G3_beats_baselines", "G3_adjacency", "G3b_mrr_vs_popularity", "G4_enrichment", "G5_safety"))
        if not g1:
            expected = "inconclusive (power)"
        elif g2 and g3 and g4 and g5 is not False:
            expected = "validated"
        elif g2 and g3a is not False and g3b and g4 and g5 is not False:
            expected = "validated on the secondary endpoint (MRR against popularity)"
        elif g2:
            expected = "partly validated"
        else:
            expected = "not validated"
        assert r.verdict == expected, (r.model, r.split, r.verdict, expected)


def test_documents_quote_the_headline_numbers_of_the_scorecard():
    df = scorecard()
    c = row(df, "D_v4_approved_genespec", "sealed_C")
    b = row(df, "D_v4_approved_devonly", "v3_B_regression")
    n = row(df, "N_v4_nutr_devonly", "v3_B_regression")
    readme, methods, changes = read(V4 / "README.md"), read(V4 / "METHODS.md"), read(V4 / "CHANGES_FROM_V3.md")
    root = read(REPO / "README.md")

    assert f"{float(c['top10_recall']) * 100:.1f}%" in readme and f"{float(c['top10_recall']) * 100:.1f}%" in methods
    assert f"{float(b['top10_recall']) * 100:.1f}%" in readme and f"{float(b['top10_recall']) * 100:.1f}%" in methods
    assert f"{float(n['top10_recall']) * 100:.1f}%" in readme
    assert f"+{float(c['gain_vs_shuffle']):.3f}" in methods
    assert "0.000705" in readme and "0.000457" in readme and "9.2e-11" in readme
    assert f"{float(n['contra_mw_p']):.6f}" == "0.000457"
    assert f"{float(c['contra_mw_p']):.6f}" == "0.000705"
    assert f"{float(b['contra_mw_p']):.1e}" == "9.2e-11"
    # The results table of METHODS.md is generated from the scorecard.
    labels = {
        "metabolic_drug_v4": "Metabolic engine",
        "target_chaperone_v4": "Target and chaperone engine",
        "suppressor_drug_v4": "Pathway suppressor engine",
        "paralog_tx_v4": "Paralog and transcript engine",
        "D_v4_approved_devonly": "Combined stack with priors (`D_v4_approved_devonly`)",
        "D_v4_approved_genespec": "Combined stack, zero prior (`D_v4_approved_genespec`)",
    }

    def cell(r: pd.Series) -> str:
        return f"{float(r['gain_vs_shuffle']):+.3f} / {float(r['top10_recall']) * 100:.1f}% of {int(r['pos_covered'])} / {r['verdict']}"

    for model, label in labels.items():
        line = f"| {label} | {cell(row(df, model, 'v3_B_regression'))} | {cell(row(df, model, 'sealed_C'))} |"
        assert line in methods, f"METHODS.md results table differs from the scorecard: {line}"
    # No document may keep the claim that one ranker passed both blocks, or that block B is an unseen test.
    for text in (readme, methods, changes, root):
        assert "on both held-out external tests" not in text
        assert "validated on held-out Block B and one-shot sealed Block C" not in text


def test_cdg_table_composition_matches_what_the_documents_say():
    a = pd.read_csv(ATLAS / "cdg_198_approved_drug_hypotheses_v4.csv", dtype=str).fillna("")
    nutr = pd.read_csv(ATLAS / "cdg_198_clean_nutrient_hypotheses_v4.csv", dtype=str).fillna("")
    s = pd.read_csv(ATLAS / "cdg_198_per_gene_summary_v4.csv", dtype=str).fillna("")
    manifest = json.loads(read(ATLAS / "ATLAS_V4_MANIFEST.json"))["counts"]

    mech = a["evidence_tier"].str.startswith(("Tier_A", "Tier_B"))
    assert len(a) == manifest["track_a_rows"] == 1626
    assert int(mech.sum()) == manifest["track_a_tier_ab_rows"] == 142 and int((~mech).sum()) == 1484
    assert a["gene"].nunique() == manifest["cdg_genes_with_v4_approved_drug"] == 166
    assert a[mech]["gene"].nunique() == manifest["cdg_genes_with_v4_mechanistic_approved_drug"] == 66
    assert nutr["gene"].nunique() == manifest["cdg_genes_with_v4_clean_nutrient"] == 110
    assert len(nutr) == manifest["track_b_rows"] == 218
    assert int((s["v3_mech_drug_leads"].astype(int) > 0).sum()) == manifest["cdg_genes_with_v3_mech_drug_lead"] == 10
    assert int(a[mech]["primary_engine"].eq("metabolic_drug_v4").sum()) == manifest["track_a_tier_ab_rows_from_metabolic_engine"] == 135
    assert a[~mech]["primary_engine"].eq("paralog_tx_v4").all()
    assert int((a["approval_basis"] != "chembl_35_max_phase_4").sum()) == manifest["track_a_rows_without_chembl_approval_record"] == 375
    assert a.groupby("gene").size().max() <= 15 and nutr.groupby("gene").size().max() <= 12
    upstream = a["primary_layer"].map(lambda x: lhr.layer_group(x) in ba.UPSTREAM_INHIBITOR_GROUPS)
    assert int((mech & upstream).sum()) == manifest["track_a_tier_ab_rows_from_m1_m2_layers"] == 85
    readme = read(V4 / "README.md")
    assert all(n in readme for n in ("1,626", "1,484", "166", "66", "110", "218", "142", "85", "375", "135 of them"))
    tables = read(V4 / "TABLES.md")
    assert "1,626" in tables and "1,484" in tables and "218" in tables


def test_exclusion_policy_holds_in_the_cdg_drug_table():
    """The documents say which drugs the CDG table leaves out; the table must not contain them."""
    lib = pd.read_csv(V4 / "shared" / "library_v4" / "L_drug_approved_v4.csv", dtype=str).fillna("").set_index("therapeutic_id")
    a = pd.read_csv(ATLAS / "cdg_198_approved_drug_hypotheses_v4.csv", dtype=str).fillna("")
    nutr = pd.read_csv(ATLAS / "cdg_198_clean_nutrient_hypotheses_v4.csv", dtype=str).fillna("")
    rows = lib.loc[a["therapeutic_id"]]
    atc = rows["atc_codes"].map(lambda x: any(c.strip().upper().startswith(ba.EXTRA_CYTOTOXIC_OR_WITHDRAWN_ATC) for c in x.split(";")))
    assert not atc.any(), f"oncology or immunosuppressant ATC class in the table: {sorted(set(a['drug_name'][atc.to_numpy()]))[:10]}"
    skeleton_only = rows["sources"].map(lambda x: "chembl_approved_conn14" in x.split(";") and "chembl_approved_v4" not in x.split(";"))
    assert not skeleton_only.any(), "an item that is approved only through the skeleton match is in the table"
    names = a["drug_name"]
    assert not names.map(lambda n: bool(ba.NOT_A_HUMAN_MEDICINE_RX.search(n))).any(), "a veterinary, pesticide or reagent entry is in the table"
    assert not names.map(lambda n: bool(ba.EXTRA_CYTOTOXIC_OR_WITHDRAWN_RX.search(n))).any(), "a named cytotoxic, immunosuppressant or withdrawn drug is in the table"
    assert not names.map(lambda n: bool(ba.TOPICAL_ANTISEPTIC_OR_INSECTICIDE_RX.search(n))).any(), "a topical antiseptic or insecticide is in the table"
    # the approval column says what the library says
    confirmed = rows["sources"].map(lambda x: "chembl_approved_v4" in x.split(";"))
    chembl_rows = a["approval_basis"] == "chembl_35_max_phase_4"
    unconfirmed_rows = a["approval_basis"] == "v3_library_or_repurposing_hub"
    assert (chembl_rows | unconfirmed_rows).all()
    assert not (unconfirmed_rows.to_numpy() & confirmed.to_numpy()).any(), "a row with a ChEMBL approval record is marked as unconfirmed"
    assert a.loc[unconfirmed_rows, "caveats"].str.contains("not confirmed by a ChEMBL 35 record").all()
    # same-drug RepurposingHub/ChEMBL variants under one ChEMBL ID keep their ChEMBL 35 confirmation
    a_base = a["drug_name"].map(ba.atlas_base_name)
    for drug in ("acarbose", "saxagliptin"):
        sub = a[a_base == drug]
        assert len(sub) > 0 and (sub["approval_basis"] == "chembl_35_max_phase_4").all(), f"{drug} should be ChEMBL 35 confirmed"
    # no salt or mineral duplicate within the same gene in Track A or Track B
    assert not a.assign(_base=a_base).duplicated(subset=["gene", "_base"]).any(), "duplicate drug salt or mineral form within one gene in Track A"
    b_base = nutr["nutrient_name"].map(ba.atlas_base_name)
    assert not nutr.assign(_base=b_base).duplicated(subset=["gene", "_base"]).any(), "duplicate nutrient or mineral form within one gene in Track B"
    assert not nutr["nutrient_name"].map(lambda n: bool(ba.TRACK_B_NON_NUTRIENT_RX.search(n))).any(), "non-supplementable intermediate or ammonia in Track B"
    # no caveat uses "vs." which could confuse sentence splitters
    assert not a["caveats"].str.contains(" vs. ", regex=False).any()
    # the pairs that the engines' own documentation calls self-sabotage, and the SRD5A3 rationale
    pairs = set(zip(a["gene"], a["drug_name"].str.lower()))
    assert ("CAD", "leflunomide") not in pairs and ("CAD", "teriflunomide") not in pairs
    for g in ("DHDDS", "NUS1"):
        assert not [d for gg, d in pairs if gg == g and d.endswith("dronic acid") and d not in ("clodronic acid", "etidronic acid")]
    assert not a["mechanism_rationale"].str.contains(r"\bon SRD5A3\b|target SRD5A3\b", regex=True).any()
    # the curated CDG leads are still there
    for pair in (("PMM2", "clodronic acid"), ("NGLY1", "rabeprazole"), ("SLC26A2", "n-acetyl-l-cysteine")):
        assert pair in pairs


def test_layer_hit_rates_are_reproducible_never_read_block_c_and_reach_the_table():
    csv_rows = pd.read_csv(V4 / "benchmark" / "results" / "layer_hit_rates_dev_and_B.csv")
    again = pd.DataFrame(lhr.compute_rows())
    pd.testing.assert_frame_equal(csv_rows.reset_index(drop=True), again.reset_index(drop=True), check_dtype=False)
    assert all("sealed" not in str(p).lower() for p in lhr.TRUTH.values())
    rate = {(r.engine, r.layer_group): r.hit_rate for r in csv_rows.itertuples(index=False)}
    up = [(rate[("metabolic_drug_v4", g)], int(csv_rows[(csv_rows.engine == "metabolic_drug_v4") & (csv_rows.layer_group == g)].scored_pairs.iloc[0]),
           int(csv_rows[(csv_rows.engine == "metabolic_drug_v4") & (csv_rows.layer_group == g)].true_treatment_pairs.iloc[0])) for g in ("M1_humangem", "M1_reactome", "M2_humangem")]
    hits, scored = sum(x[2] for x in up), sum(x[1] for x in up)
    assert (hits, scored) == (15, 997) and round(100 * hits / scored, 1) == 1.5
    m3 = csv_rows[(csv_rows.engine == "metabolic_drug_v4") & csv_rows.layer_group.isin(["M3_approved", "M3_reactome"])]
    assert (int(m3.true_treatment_pairs.sum()), int(m3.scored_pairs.sum())) == (54, 307)
    a = pd.read_csv(ATLAS / "cdg_198_approved_drug_hypotheses_v4.csv", dtype=str).fillna("")
    for r in a.itertuples(index=False):
        grp = lhr.layer_group(r.primary_layer)
        expected = "" if grp is None else str(rate[(r.primary_engine, grp)])
        assert r.primary_layer_hit_rate == expected or (expected and abs(float(r.primary_layer_hit_rate) - float(expected)) < 1e-9)
    upstream = a[a["primary_layer"].map(lambda x: lhr.layer_group(x) in ba.UPSTREAM_INHIBITOR_GROUPS)]
    assert upstream["caveats"].str.contains("upstream inhibitor|branch shunt").all()


def test_documents_and_pages_say_that_block_c_was_not_blind_and_where_the_library_is_weak():
    for name in ("README.md", "METHODS.md", "KNOWN_DEFECTS.md", "CHANGES_FROM_V3.md"):
        assert "not blind" in read(V4 / name), name
    # The same sentence was required of the README at the root of the repository, which describes the site that is served and no longer belongs to this package;
    # `site/tests/test_site.py` asks for it there (KNOWN_DEFECTS.md, "Changes made on 7 Dec 2026").
    html = read(SITE / "CDG_v4_drug_repurposing_explorer.html")
    prog = read(SITE / "CDG_progression.html")
    # Since 1 Dec 2026 the landing page shows version 5 and says this in its own words (site/tests/test_site.py and repurposing_v5/tests/test_v5_public_pages.py);
    # version 4 says it in its archived explorer, which is where the sentence of the old landing page now lives.
    assert "is not blind" in html and "written before the methods were finished" in html
    for page in (html, prog):
        assert "not blind" in page and "Harmful drugs rank lower" in page and "Not ranked lower" in page
        assert "Separates harmful pairs" not in page
        assert "Unsafe" not in page and "validated on held-out Block B" not in page
    methods = read(V4 / "METHODS.md")
    assert "3,321" in methods and "958" in methods and "96 are" in methods and "3,164" in methods
    assert "0.999" in methods and "R-HSA" in methods


def test_builder_reads_columns_that_exist_so_no_field_is_silently_empty():
    bp = pd.read_csv(V4 / "methods" / "allele_strata_v4" / "cdg_198_modality_blueprint.csv", dtype=str).fillna("")
    s = pd.read_csv(ATLAS / "cdg_198_per_gene_summary_v4.csv", dtype=str).fillna("")
    merged = s.merge(bp[["gene", "n_disease_missense_known", "architecture_class", "category"]], on="gene", suffixes=("", "_bp"))
    assert len(merged) == 198
    assert (merged["n_known_missense"] == merged["n_disease_missense_known"]).all()
    assert (merged["n_known_missense"].astype(int) > 0).sum() >= 150, "n_known_missense is empty for most genes again"

    classes = set(bp["architecture_class"])
    assert set(ba.BENCH_ASSAY_BY_ARCH) <= classes, "an assay key names an architecture class that does not exist"
    assert classes - set(ba.BENCH_ASSAY_BY_ARCH) <= {"other_structural_or_uncharacterized"}
    assert s["recommended_bench_assay"].nunique() >= 8, "the bench assays fell back to the generic text again"
    gpi = merged["category"].str.contains("5.1 Disorders of glycosylphosphatidylinositol", regex=False)
    assert gpi.sum() > 0 and s.loc[gpi, "recommended_bench_assay"].str.contains("GPI-anchored").all()


def test_the_build_date_of_the_manifest_is_not_older_than_the_work():
    manifest = json.loads(read(ATLAS / "ATLAS_V4_MANIFEST.json"))
    assert manifest["built_utc"] >= "2026-11-28", manifest["built_utc"]
    assert "SOURCE_DATE_EPOCH=1795824000" in read(V4 / "README.md")


def test_the_v4_documents_follow_the_house_style():
    """No em dash, one sentence per physical line, and the terms of use stated where a reader starts."""
    em = chr(0x2014)
    for name in ("README.md", "METHODS.md", "CHANGES_FROM_V3.md", "KNOWN_DEFECTS.md", "TABLES.md"):
        in_code = False
        text = read(V4 / name)
        assert em not in text, name
        for ln in text.splitlines():
            if ln.lstrip().startswith("```"):
                in_code = not in_code
                continue
            if in_code or not ln.strip() or ln.lstrip().startswith(("|", "#")):
                continue
            body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", ln)
            body = re.sub(r"`[^`]*`", "x", body)
            assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"{name}: two sentences on one line: {ln[:100]}"
    assert "non-commercial research use only" in read(V4 / "README.md").lower()


# ---- Sources (found on 30 Nov 2026): five of the seven PubMed identifiers that version 4 showed pointed to unrelated papers ----

def _cited_ids(text: str) -> set[str]:
    return set(re.findall(r"PMID[:\s]*(\d{6,9})", text)) | set(re.findall(r"NCT\d{8}", text))


def test_every_paper_and_trial_named_on_the_public_pages_was_checked_and_the_retired_ones_are_gone():
    """The identifiers were written from memory and five of them were wrong; each one that is shown now is on a list of sources checked against their abstracts."""
    checked = pd.read_csv(CHECKED_SOURCES, dtype=str).fillna("")
    assert checked.columns.tolist() == ["id_type", "id", "year", "title", "checked_utc", "what_it_supports"]
    assert checked["id"].is_unique and (checked["checked_utc"] >= "2026-11-30").all() and (checked["title"].str.len() > 10).all()
    known = set(checked["id"])
    shown = [
        ATLAS / "cdg_198_approved_drug_hypotheses_v4.csv", ATLAS / "cdg_198_clean_nutrient_hypotheses_v4.csv",
        ATLAS / "CDG_v4_drug_repurposing_explorer.html", REPO / "site_v6" / "templates" / "progression_template.html",
        SITE / "cdg_198_approved_drug_hypotheses_v4.csv", SITE / "cdg_198_clean_nutrient_hypotheses_v4.csv",
        SITE / "CDG_v4_drug_repurposing_explorer.html", SITE / "CDG_progression.html", SITE / "index.html", ATLAS / "build_atlas_v4.py",
    ]
    for path in shown:
        text = read(path)
        assert _cited_ids(text) <= known, (path.name, sorted(_cited_ids(text) - known))
        for retired in cur.RETIRED_PMIDS:
            assert retired not in text, (path.name, retired)
    # the sentences of the curation module are what reaches the tables; its comments name the retired identifiers on purpose, so its text is checked as strings
    module_texts = [c["evidence_summary"] + " " + c.get("caveat", "") for c in cur.CURATED_MECHANISTIC_ADDITIONS]
    module_texts += [cur.ENGASE_RABEPRAZOLE_TEXT, cur.ENGASE_OTHER_PPI_TEXT, cur.NAC_SLC26A2_TEXT, cur.PAPSS2_SULFATE_CAVEAT, *cur.GALACTOSE_RESTRICTION_CAVEATS.values()]
    for text in module_texts:
        assert _cited_ids(text) <= known, (text[:60], sorted(_cited_ids(text) - known))
        assert not any(retired in text for retired in cur.RETIRED_PMIDS), text[:60]


def test_the_frozen_engine_text_with_retired_identifiers_is_replaced_for_every_row_that_carries_it():
    hits = pd.read_csv(V4 / "methods" / "metabolic_drug_v4" / "cdg198_hits.csv", dtype=str).fillna("")
    carrying = hits[hits["detail"].map(lambda d: any(p in d for p in cur.RETIRED_PMIDS))]
    assert len(carrying) == 5, "the frozen hits file changed: the correction map must be re-checked"
    for r in carrying.itertuples(index=False):
        fixed = cur.corrected_rationale(r.gene, r.drug_name, r.detail)
        assert not any(p in fixed for p in cur.RETIRED_PMIDS) and _cited_ids(fixed), (r.gene, r.drug_name)
    with pytest.raises(ValueError):
        cur.corrected_rationale("ALG1", "x", "something (PMID 22460903)")


def test_a_lead_that_a_trial_or_established_dietary_advice_argues_against_says_so_where_it_is_shown():
    drugs = pd.read_csv(ATLAS / "cdg_198_approved_drug_hypotheses_v4.csv", dtype=str).fillna("")
    nutr = pd.read_csv(ATLAS / "cdg_198_clean_nutrient_hypotheses_v4.csv", dtype=str).fillna("")
    mag = drugs[(drugs["gene"] == "MAGT1") & drugs["drug_name"].str.lower().str.startswith("magnesium")]
    assert len(mag) == 1 and mag.iloc[0]["mechanism_rationale"].startswith("Not supported") and "argues against" in mag.iloc[0]["caveats"]
    mag_n = nutr[(nutr["gene"] == "MAGT1") & (nutr["nutrient_name"] == "magnesium(2+)")]
    assert len(mag_n) == 1 and "34655400" in mag_n.iloc[0]["caveats"] and "argues against" in mag_n.iloc[0]["caveats"]
    for gene, item in (("GALE", "galactose"), ("GALE", "lactose"), ("GALM", "galactose")):
        sub = nutr[(nutr["gene"] == gene) & (nutr["nutrient_name"].str.lower() == item)]
        assert len(sub) == 1 and "argues against" in sub.iloc[0]["caveats"], (gene, item)
    # the same items for genes where they are the treatment carry no such caveat
    others = nutr[nutr["gene"].isin(["PGM1", "SLC35A2"]) & nutr["nutrient_name"].str.lower().isin(["galactose", "lactose"])]
    assert len(others) >= 2 and not others["caveats"].str.contains("argues against", regex=False).any()
    papss2 = drugs[(drugs["gene"] == "PAPSS2") & (drugs["drug_name"].str.lower().str.contains("cysteine"))]
    assert len(papss2) == 1 and "only help if some working enzyme remains" in papss2.iloc[0]["caveats"]
    # the explorer lists both on its watchlist and no longer among its notable leads
    html = read(ATLAS / "CDG_v4_drug_repurposing_explorer.html")
    kr = json.loads(re.search(r'<script id="v4data" type="application/json">(.*?)</script>', html, re.S).group(1))["keyResults"]
    assert {"Magnesium (sulfate or other salts)", "Galactose and lactose (nutrient rows)"} <= {w["drug"] for w in kr["watchlist"]}
    assert "MAGT1" not in {x["gene"] for x in kr["highlights_drug"] + kr["highlights_nutr"]}
