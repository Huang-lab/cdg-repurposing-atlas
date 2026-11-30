"""Phase 4 unit, protocol-freeze, sealed-C integrity, and final CDG-198 atlas invariant tests."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
V3_SHARED = REPO / "repurposing_v3" / "shared"
V4 = REPO / "repurposing_v4"
V4_SHARED = V4 / "shared"
V4_LIB = V4_SHARED / "library_v4"
V4_ATLAS = V4 / "atlas_v4"
V4_STACK = V4 / "benchmark" / "stack_v4"

sys.path.insert(0, str(V4_ATLAS))
import build_atlas_v4 as ba  # noqa: E402


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def test_protocol_frozen_v4_and_sealed_C_integrity():
    freeze_p = V4 / "benchmark" / "PROTOCOL_FROZEN_V4.json"
    assert freeze_p.exists()
    rec = json.loads(freeze_p.read_text(encoding="utf-8"))
    assert rec["sealed_C_scored_before_freeze"] is False

    sealed_csv = V4 / "benchmark" / "truth_v4" / "sealed_C" / "truth_v4_sealed_C.csv"
    lines = [ln.strip() for ln in (V4_SHARED / "SEALED_C_HASHES.txt").read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
    expected_c = lines[0].split()[0]
    assert sha256(sealed_csv) == expected_c == rec["sealed_C_sha256_verified"]

    # Verify ALL 31 pre-sealed-C frozen artifacts remain byte-identical (zero post-hoc tampering!)
    for rel, exp_hash in rec["artifacts_sha256"].items():
        p = REPO / rel
        assert p.exists(), f"Missing frozen artifact: {rel}"
        assert sha256(p) == exp_hash, f"Frozen artifact modified after sealed_C scoring: {rel}"


def test_confirmatory_scorecard_and_release_stack_bounds():
    sc_bench = pd.read_csv(V4 / "benchmark" / "results" / "v4_confirmatory_scorecard.csv", dtype=str).fillna("")
    sc_atlas = pd.read_csv(V4_ATLAS / "cdg_v4_method_scorecard.csv", dtype=str).fillna("")
    assert sc_bench.equals(sc_atlas)

    c_gs = sc_bench[(sc_bench["split"] == "sealed_C") & (sc_bench["model"] == "D_v4_approved_genespec")].iloc[0]
    assert c_gs["G2_skill"] == "True"
    assert c_gs["G5_safety"] == "True"
    assert float(c_gs["gain_vs_shuffle"]) > 0.10

    for rel_name in ("D_v4_approved_release", "N_v4_nutr_release"):
        coefs = pd.read_csv(V4_STACK / rel_name / "coefficients.csv").set_index("feature")["weight"]
        assert coefs["prior:contraindicated"] <= 1e-12
        assert coefs["sadj:pathway_substrate"] <= 1e-12
        for feat, val in coefs.items():
            if feat.endswith(":excess_pos"):
                assert val >= -1e-12, f"Negative positive-method weight on {rel_name}:{feat}"


def test_atlas_v4_manifest_and_198_gene_completeness():
    manifest = json.loads((V4_ATLAS / "ATLAS_V4_MANIFEST.json").read_text(encoding="utf-8"))
    for fn, exp in manifest["sha256"].items():
        assert sha256(V4_ATLAS / fn) == exp, f"Atlas hash mismatch for {fn}"

    cdg198 = set(pd.read_csv(V3_SHARED / "cdg_gene_universe_v2.csv", dtype=str)["gene"])
    df_sum = pd.read_csv(V4_ATLAS / "cdg_198_per_gene_summary_v4.csv", dtype=str).fillna("")
    assert len(df_sum) == 198
    assert set(df_sum["gene"]) == cdg198
    assert (df_sum["v4_total_approved_drugs"].astype(int) > 0).sum() >= 155
    # This was ">= 75" until the exclusion policy of 28 Nov 2026 (KNOWN_DEFECTS.md, corrections 2 and 3) removed drugs that are not approved human medicines,
    # in the oncology and immunosuppressant classes, or self-sabotaging for their gene. The exact documented number replaces the floor so that the test stays strict.
    assert (df_sum["v4_mechanistic_approved_drugs"].astype(int) > 0).sum() == 66


def test_atlas_v4_safety_curation_dedup_and_offline_html_hygiene():
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    drug_meta, _ = ba.build_atlas_drug_groups(df_drug)
    banned_tids = {tid for tid, dm in drug_meta.items() if not dm["eligible"]}

    df_a = pd.read_csv(V4_ATLAS / "cdg_198_approved_drug_hypotheses_v4.csv", dtype=str).fillna("")
    assert not (set(df_a["therapeutic_id"]) & banned_tids), "Cytotoxic or withdrawn drug leaked into Track A atlas"
    assert not df_a["drug_name"].str.contains("<small>", regex=False).any(), "Raw HTML tag in drug_name"

    # Regression checks for Phase 4 Code Review Critical #1 & #2 and 29 Nov 2026 hygiene pass (withdrawn/cytotoxic/oncology/topical/salt duplicates)
    names_a = set(df_a["drug_name"].str.lower())
    for bad in ("perhexiline", "pergolide", "remoxipride", "levamisole", "dexfenfluramine", "trovafloxacin",
                "cerivastatin", "carmofur", "amsacrine", "mitotane", "azaribine", "astemizole", "valdecoxib",
                "terfenadine", "rimonabant", "pemoline", "tolrestat", "benziodarone", "prenylamine",
                "nitrefazole", "rofecoxib", "alpidem", "bepridil", "buflomedil", "indoprofen", "floctafenine",
                "forodesine", "gimeracil", "tipiracil", "cedazuridine", "hexachlorophene", "permethrin",
                "phenothrin", "benzyl benzoate", "triclosan", "parachlorophenol", "phenol"):
        assert bad not in names_a, f"Withdrawn/cytotoxic/non-systemic drug {bad} leaked into Track A atlas"

    # Zero duplicate chembl_id per gene in Track A (fixes MIGALASTAT + migalastat hydrochloride)
    assert not df_a.duplicated(["gene", "chembl_id"]).any(), "Salt duplicate chembl_id found on same gene in Track A"
    doxy = df_a[df_a["drug_name"].str.lower() == "doxycycline"]
    if len(doxy):
        assert (doxy["black_box_warning"] == "True").all(), "Doxycycline missed salt-inherited black_box_warning"

    # Regression check for Critical #3 (SRD5A3 steroidogenesis/androgen quarantine in BOTH tracks)
    df_b = pd.read_csv(V4_ATLAS / "cdg_198_clean_nutrient_hypotheses_v4.csv", dtype=str).fillna("")
    srd_a = df_a[df_a["gene"] == "SRD5A3"]
    assert not srd_a["mechanism_rationale"].str.contains("testosterone|androstene|androgen|pregnenolone|steroid", case=False).any()
    for df_x, col in ((df_a, "drug_name"), (df_b, "nutrient_name")):
        srd = df_x[df_x["gene"] == "SRD5A3"][col].str.lower()
        assert not srd.str.contains("dihydrotestosterone|testosterone|androstene|pregnan|dehydroepiandrosterone|progesterone").any()
        slc = df_x[df_x["gene"] == "SLC26A2"][col].str.lower()
        assert not slc.str.contains("iodide|oxalate").any()

    # Regression checks for High #4 & #5 & Medium #8 (Track B eq_group dedup, CAD+uridine, MAGT1+magnesium, no H2O/Ni/Co)
    df_eq = pd.read_csv(V4_LIB / "equivalence_v4.csv", dtype=str).fillna("")
    eq_map = dict(zip(df_eq["therapeutic_id"], df_eq["group_id"]))
    df_b_eq = df_b[df_b["therapeutic_id"].isin(eq_map)].copy()
    df_b_eq["eq_group"] = df_b_eq["therapeutic_id"].map(eq_map)
    assert not df_b_eq.duplicated(["gene", "eq_group"]).any(), "Duplicate equivalence_v4 group found in Track B"

    pairs_a = {(r.gene, r.drug_name.lower()) for r in df_a.itertuples(index=False)}
    pairs_b = {(r.gene, r.nutrient_name.lower()) for r in df_b.itertuples(index=False)}
    for g, d in (("PMM2", "clodronic acid"), ("NGLY1", "rabeprazole"), ("SLC26A2", "n-acetyl-l-cysteine")):
        assert (g, d) in pairs_a, f"Missing curated CDG drug hypothesis ({g}, {d}) in Track A"
    assert any(g == "MAGT1" and "magnesium sulfate" in d for g, d in pairs_a), "Missing curated MAGT1 magnesium sulfate in Track A"
    assert ("MAGT1", "magnesium(2+)") in pairs_b, "Missing curated (MAGT1, magnesium(2+)) in Track B"
    assert ("CAD", "uridine") in pairs_b, "CAD + uridine crowded out of Track B"

    nutr_names_low = set(df_b["nutrient_name"].str.lower())
    for bad_n in ("h2o", "pi", "nh3", "nickel atom", "cobalt atom", "nad+", "nadh", "nadp+", "nadph", "amp", "coa", "dhap", "prpp", "glucose-1-phosphate", "glucose-1,6-bisphosphate", "fructose-1,6-bisphosphate", "lactose-6-phosphate"):
        assert bad_n not in nutr_names_low, f"Non-supplementable item {bad_n} leaked into Track B"

    # Regression check for High #6 (no Tier A double-counting on gapfill single-engine leads)
    for g, d in (("PMM2", "clodronic acid"), ("NGLY1", "rabeprazole"), ("SLC26A2", "n-acetyl-l-cysteine")):
        row = df_a[(df_a["gene"] == g) & (df_a["drug_name"].str.lower() == d)].iloc[0]
        assert row["evidence_tier"] == "Tier_B_Mechanistic_SingleSource", f"Gapfill lead {g}+{d} inflated to Tier A"

    # Structural zinc must be capped at Tier C on FKRP/NGLY1/CAD/PIGN/PIGO/PIGG
    for g in ("FKRP", "NGLY1", "CAD", "PIGN", "PIGO", "PIGG"):
        zn_b = df_b[(df_b["gene"] == g) & (df_b["nutrient_name"].str.contains("zinc", case=False))]
        if len(zn_b):
            assert zn_b["evidence_tier"].str.startswith("Tier_C").all()

    # Offline HTML explorer & progression page hygiene + standalone_reports sync checks
    for html_name in ("CDG_v4_drug_repurposing_explorer.html", "CDG_progression.html"):
        html_p = (V4_ATLAS if html_name.startswith("CDG_v4_") else REPO / "standalone_reports") / html_name   # the progression page is built by site/build_site.py
        assert html_p.stat().st_size < 5 * 1024 * 1024
        html = html_p.read_text(encoding="utf-8")
        assert "Non-Commercial Research Use Only" in html
        assert 'name="robots" content="noindex, nofollow"' in html
        assert "http://" not in html and "https://" not in html
        assert "\u2014" not in html
        assert ("/" + "Users/") not in html and ("/" + "home/") not in html
    assert "applyHash" in (V4_ATLAS / "CDG_v4_drug_repurposing_explorer.html").read_text(encoding="utf-8")
    assert not (V4 / "repurposing_v4").exists(), "Accidental nested repurposing_v4/repurposing_v4 directory exists"

    site_dir = REPO / "standalone_reports"
    manifest = json.loads((V4_ATLAS / "ATLAS_V4_MANIFEST.json").read_text(encoding="utf-8"))
    for fn in manifest["sha256"]:
        assert (site_dir / fn).exists(), f"Missing v4 companion deliverable in standalone_reports/: {fn}"
        assert (site_dir / fn).read_bytes() == (V4_ATLAS / fn).read_bytes(), f"standalone_reports/{fn} out of sync with atlas_v4/{fn}"
