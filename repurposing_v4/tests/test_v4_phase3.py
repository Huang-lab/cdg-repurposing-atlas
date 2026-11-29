"""Phase 3 unit and invariant tests for repurposing_v4 (paralog_tx_v4, suppressor_drug_v4, drug_safety_v4, hgnc_paralogs)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
V4 = REPO / "repurposing_v4"
V4_SHARED = V4 / "shared"
V4_LIB = V4_SHARED / "library_v4"
M_PTX = V4 / "methods" / "paralog_tx_v4"
M_SUP = V4 / "methods" / "suppressor_drug_v4"

sys.path.insert(0, str(V4_SHARED))
import drug_safety_v4 as ds  # noqa: E402


def test_phase3_zero_truth_coupling_zero_textmining_and_uniform_string_graph():
    for path in (M_PTX / "run_paralog_tx_v4.py", M_SUP / "run_suppressor_drug_v4.py"):
        lines = path.read_text(encoding="utf-8").splitlines()
        code_only = "\n".join(ln for ln in lines if not ln.lstrip().startswith("#"))
        assert "truth_v4_" not in code_only and "V4_TRUTH" not in code_only, f"truth_v4 reference in {path.name}"

    # Verify STRING cache contains ONLY experimental and database columns (zero textmining)
    df_str = pd.read_csv(M_SUP / "string_v12_exp_db_edges_v4.csv.gz")
    assert list(df_str.columns) == ["gene_a", "gene_b", "experimental", "database"]
    assert ((df_str["experimental"] >= 500) | (df_str["database"] >= 700)).all()
    assert (M_SUP / "string_v12_degrees_v4.csv.gz").exists()

    # Verify fetch_string_v12_exp_db_edges has ZERO cdg198 coupling in AST identifiers (100% uniform graph!)
    import ast
    tree = ast.parse((M_SUP / "run_suppressor_drug_v4.py").read_text(encoding="utf-8"))
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "fetch_string_v12_exp_db_edges")
    arg_names = [a.arg for a in fn.args.args]
    body_ids = {n.id for n in ast.walk(fn) if isinstance(n, ast.Name)}
    assert "cdg198" not in arg_names and "cdg198" not in body_ids, "STRING edge fetch must never privilege cdg198"


def test_phase3_stereo_safe_groups_and_group_level_cytotoxic_withdrawn_exclusion():
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    drug_meta, _gkey_to_tids = ds.build_stereo_safe_drug_groups(df_drug)

    # Stereoisomer isolation checks (Code Review C3):
    # Cytarabine (L01BC01) and endogenous cytidine share CHEMBL803 but MUST have different group_keys & eligibility!
    by_name = {dm["name"].lower(): dm for dm in drug_meta.values()}
    assert by_name["cytarabine"]["group_key"] != by_name["cytidine"]["group_key"]
    assert not by_name["cytarabine"]["eligible"]
    assert by_name["cytidine"]["eligible"]

    # L-dopa and D-dopa share CHEMBL1009 but must have distinct group_keys
    if "levodopa" in by_name and "d-dopa" in by_name:
        assert by_name["levodopa"]["group_key"] != by_name["d-dopa"]["group_key"]

    # Group-level cytotoxic & withdrawn exclusion (Code Review C1): zero salt/free-base leaks!
    banned_tids = {tid for tid, dm in drug_meta.items() if not dm["eligible"]}
    sc_ptx = pd.read_csv(M_PTX / "scores_long.csv.gz", dtype=str).fillna("")
    sc_sup = pd.read_csv(M_SUP / "scores_long.csv.gz", dtype=str).fillna("")

    assert not (set(sc_ptx["intervention_id"]) & banned_tids), "Ineligible (cytotoxic/withdrawn) drug leaked into paralog_tx_v4"
    assert not (set(sc_sup["intervention_id"]) & banned_tids), "Ineligible (cytotoxic/withdrawn) drug leaked into suppressor_drug_v4"


def test_hgnc_paralog_map_rejects_false_stem_paralogs_and_complex_heteromers():
    par = pd.read_csv(V4_LIB / "hgnc_paralog_pairs_v4.csv.gz", dtype=str).fillna("")
    pairs = {(r.gene_a, r.gene_b) for r in par.itertuples(index=False)} | {(r.gene_b, r.gene_a) for r in par.itertuples(index=False)}

    # True compensating paralogs MUST be present
    for a, b in (("STT3A", "STT3B"), ("MAGT1", "TUSC3"), ("SEC23A", "SEC23B"), ("ALG10", "ALG10B")):
        assert (a, b) in pairs, f"Missing true compensating paralog pair ({a}, {b})"

    # False stem-split / heteromeric complex subunits / allosteric inhibitor MUST be absent (Code Review C4)
    for a, b in (("ALG11", "ALG12"), ("DPM1", "DPM2"), ("SSR1", "SSR2"), ("GMPPA", "GMPPB"), ("EXT1", "EXT2")):
        assert (a, b) not in pairs, f"False paralog pair ({a}, {b}) leaked into hgnc_paralog_pairs_v4"


def test_suppressor_drug_v4_prevents_lof_self_sabotage():
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    name_to_tids: dict[str, set[str]] = {}
    for r in df_drug.itertuples(index=False):
        name_to_tids.setdefault(ds.strip_html(r.name).lower(), set()).add(r.therapeutic_id)

    sc = pd.read_csv(M_SUP / "scores_long.csv.gz", dtype=str).fillna("")
    sc_map = {(r.gene, r.intervention_id): float(r.score) for r in sc.itertuples(index=False)}

    def best_score(gene: str, drug_name: str) -> float:
        vals = [sc_map[(gene, tid)] for tid in name_to_tids.get(drug_name.lower(), set()) if (gene, tid) in sc_map]
        return max(vals) if vals else 0.0

    # Must NEVER sabotage LoF biosynthetic/ER-folding/coagulation pathways (Code Review H2)
    for gene, bad_drug in (
        ("CAD", "leflunomide"),
        ("CAD", "teriflunomide"),
        ("DHDDS", "alendronic acid"),
        ("DHDDS", "pamidronic acid"),
        ("PRKCSH", "miglitol"),
        ("PRKCSH", "acarbose"),
        ("GANAB", "lomitapide"),
        ("POGLUT1", "apixaban"),
        ("COG3", "fentanyl"),
    ):
        assert best_score(gene, bad_drug) <= 0.0, f"Self-sabotaging hit {gene} + {bad_drug} leaked"

    # Valid direction-compatible complex/pathway activators must remain positive
    assert best_score("ABCC8", "diazoxide") > 0.0
    assert best_score("QDPR", "sapropterin") > 0.0


def test_phase3_orphan_cdg_coverage_and_no_sealed_C_scored():
    ptx_cdg = pd.read_csv(M_PTX / "cdg198_hits.csv", dtype=str).fillna("")
    sup_cdg = pd.read_csv(M_SUP / "cdg198_hits.csv", dtype=str).fillna("")
    md_cdg = pd.read_csv(V4 / "methods" / "metabolic_drug_v4" / "cdg198_hits.csv", dtype=str).fillna("")
    tc_cdg = pd.read_csv(V4 / "methods" / "target_chaperone_v4" / "cdg198_hits.csv", dtype=str).fillna("")

    assert ptx_cdg["gene"].nunique() >= 130
    assert (ptx_cdg["layer"] == "TX2_paralog_up_LoF").any()

    union_genes = set(ptx_cdg["gene"]) | set(sup_cdg["gene"]) | set(md_cdg["gene"]) | set(tc_cdg["gene"])
    assert len(union_genes) >= 160, f"Combined CDG-198 approved-drug coverage too low: {len(union_genes)}"

    res_dir = V4 / "benchmark" / "results"
    for mdir in (M_PTX, M_SUP):
        assert (res_dir / f"{mdir.name}_on_dev_v4_summary.json").exists()
        assert (res_dir / f"{mdir.name}_on_dev_v4_pairs.csv").exists()
        meta = json.loads((mdir / "run_summary.json").read_text(encoding="utf-8"))
        assert meta["n_scored_pairs"] > 0
        assert not list(mdir.glob("benchmark_dev_v4_*")), f"Duplicate dev benchmark outputs must not sit in {mdir}; keep only in benchmark/results/"
        assert not list(mdir.glob("*sealed_C*")), f"sealed_C artifacts must not exist in {mdir}"
