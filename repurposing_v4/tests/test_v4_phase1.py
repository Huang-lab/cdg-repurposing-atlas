"""Phase 1 unit and invariant tests for repurposing_v4."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
V3_SHARED = REPO / "repurposing_v3" / "shared"
V4 = REPO / "repurposing_v4"
V4_LIB = V4 / "shared" / "library_v4"
V4_TRUTH = V4 / "benchmark" / "truth_v4"

sys.path.insert(0, str(V4 / "methods" / "curation_v4"))
import biochemical_rules_v4 as cur  # noqa: E402


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def test_library_v4_frozen_hashes_and_key_rescues():
    meta = json.loads((V4_LIB / "LIBRARY_V4_FROZEN.json").read_text(encoding="utf-8"))
    for fn, expected in meta["sha256"].items():
        assert sha256(V4_LIB / fn) == expected, f"Hash mismatch for {fn}"

    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    df_nutr = pd.read_csv(V4_LIB / "L_nutr_clean_v4.csv", dtype=str).fillna("")
    assert (df_drug["is_approved_drug"] == "True").all()
    assert (df_nutr["is_endogenous_participant_only"] == "False").all()

    drug_names = {n.lower() for n in df_drug["name"]}
    nutr_names = {n.lower() for n in df_nutr["name"]}

    # Rescued & dual-tagged approved drugs must be in L_drug_approved_v4
    for expected_drug in (
        "sodium phenylbutyrate",
        "n-acetyl-l-cysteine",
        "glucosamine",
        "migalastat",
        "arimoclomol",
        "clodronic acid",
        "rabeprazole",
        "sapropterin",
        "cysteamine",
        "betaine",
        "empagliflozin",
    ):
        assert expected_drug in drug_names, f"Missing approved drug: {expected_drug}"

    # Glucosamine, NAC, and sialic acid must be reachable in L_nutr_clean_v4
    for expected_nutr in ("glucosamine", "n-acetyl-l-cysteine", "n-acetylneuraminate"):
        assert expected_nutr in nutr_names, f"Missing clean nutrient: {expected_nutr}"

    # Endogenous docosahexaenoate/maresin/leukotriene bloat must be pruned from L_nutr_clean_v4
    assert not any("docosahexaen" in n for n in nutr_names)
    assert not any("leukotriene" in n for n in nutr_names)


def test_truth_v4_zero_cdg_leakage_and_sealed_C_integrity():
    cdg198 = set(pd.read_csv(V3_SHARED / "cdg_gene_universe_v2.csv", dtype=str)["gene"])
    df_dev = pd.read_csv(V4_TRUTH / "truth_v4_dev.csv", dtype=str).fillna("")
    df_b = pd.read_csv(V4_TRUTH / "truth_v4_v3B_regression.csv", dtype=str).fillna("")
    sealed_c_path = V4_TRUTH / "sealed_C" / "truth_v4_sealed_C.csv"
    df_c = pd.read_csv(sealed_c_path, dtype=str).fillna("")

    for name, df in (("dev_v4", df_dev), ("v3_B", df_b), ("sealed_C", df_c)):
        assert not (set(df["gene"]) & cdg198), f"CDG gene leaked into {name}"

    # Disjoint genes and clusters across splits
    assert not (set(df_dev["gene"]) & set(df_b["gene"]))
    assert not (set(df_dev["gene"]) & set(df_c["gene"]))
    assert not (set(df_b["gene"]) & set(df_c["gene"]))
    assert not (set(df_dev["cluster_id"]) & set(df_c["cluster_id"]))

    # Sealed C hash matches SEALED_C_HASHES.txt and meets drug power requirement (>= 40 approved positives)
    hash_lines = [ln for ln in (V4 / "shared" / "SEALED_C_HASHES.txt").read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
    recorded_sha = hash_lines[0].split()[0]
    assert sha256(sealed_c_path) == recorded_sha

    c_pos_drug = df_c[df_c["label"].isin(["positive_strict", "positive_weak"]) & (df_c["is_approved_drug"] == "True")]
    assert len(c_pos_drug) >= 40, f"sealed_C has only {len(c_pos_drug)} approved-drug positives"


def test_biochemical_curation_rules_fix_audited_defects():
    assert cur.evaluate_gene_compound("SRD5A3", "5-alpha-dihydrotestosterone").action == "quarantine"
    assert cur.evaluate_gene_compound("SRD5A3", "4-androstene-3,17-dione").action == "quarantine"
    assert cur.evaluate_gene_compound("SLC26A2", "iodide").action == "quarantine"
    assert cur.evaluate_gene_compound("SLC26A2", "oxalate").action == "quarantine"
    assert cur.evaluate_gene_compound("FKRP", "zinc").max_tier == "C"
    assert cur.evaluate_gene_compound("NGLY1", "zinc").max_tier == "C"
    assert cur.evaluate_gene_compound("CAD", "zinc").max_tier == "C"
    assert cur.evaluate_gene_compound("SLC39A8", "manganese").action == "keep"

    curated_pairs = {(r["gene"], r["compound_name"]) for r in cur.CURATED_MECHANISTIC_ADDITIONS}
    for pair in (("MAGT1", "magnesium"), ("SLC26A2", "N-acetyl-L-cysteine"), ("NGLY1", "rabeprazole"), ("PMM2", "clodronic acid")):
        assert pair in curated_pairs


def test_allele_modality_blueprint_covers_all_198_cdg_genes():
    cdg198 = set(pd.read_csv(V3_SHARED / "cdg_gene_universe_v2.csv", dtype=str)["gene"])
    bp = pd.read_csv(V4 / "methods" / "allele_strata_v4" / "cdg_198_modality_blueprint.csv", dtype=str).fillna("")
    assert set(bp["gene"]) == cdg198
    assert (bp["architecture_class"] != "").all()
    assert (bp["priority_v4_tracks"] != "").all()


def test_stack_v4_monotonic_bounds_and_bypass_preservation():
    c1 = pd.read_csv(V4 / "benchmark" / "stack_v4" / "N1_v4_devonly" / "coefficients.csv").set_index("feature")["weight"]
    c3 = pd.read_csv(V4 / "benchmark" / "stack_v4" / "N3_v4_devonly" / "coefficients.csv").set_index("feature")["weight"]

    for coef in (c1, c3):
        assert coef["prior:contraindicated"] <= 1e-12
        assert coef["sadj:substrate_only"] <= 1e-12
        assert coef["sadj:pathway_substrate"] <= 1e-12
        assert coef["cofactors_v2:excess_pos"] >= -1e-12

    # Sparse metabolic_v2 must never learn a negative penalty in N3_v4_devonly
    assert c3["metabolic_v2:excess_pos"] >= 0.0

    # Verify the 4 textbook CDG enzyme bypasses are NOT buried at the bottom (unlike v3 N3_devonly)
    p33 = pd.read_csv(V4 / "benchmark" / "results" / "N3_v4_devonly_cdg33_pairs.csv")
    by_tid = p33.set_index("truth_id")
    for tid in ("T01", "T02", "T05", "T08"):  # MPI mannose, PGM1 galactose, GFUS fucose, CAD uridine
        assert float(by_tid.loc[tid, "pct"]) < 0.15, f"{tid} percentile regressed: {by_tid.loc[tid, 'pct']}"


def test_v4_hygiene_no_em_dash_and_file_sizes():
    em_dash = chr(0x2014)
    local_mac = "/" + "Users/"
    local_lin = "/" + "home/"
    for p in V4.rglob("*"):
        if ".venv" in p.parts or "__pycache__" in p.parts or not p.is_file():
            continue
        assert p.stat().st_size < 5 * 1024 * 1024, f"File exceeds 5 MB hygiene limit: {p}"
        if p.suffix in (".py", ".md", ".json"):
            txt = p.read_text(encoding="utf-8")
            assert em_dash not in txt, f"Em dash found in {p}"
            if p.suffix in (".py", ".json"):
                assert local_mac not in txt and local_lin not in txt, f"Hardcoded local path in {p}"
