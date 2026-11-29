"""Phase 2 unit and invariant tests for repurposing_v4 (drug graph, target_chaperone_v4, metabolic_drug_v4)."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
V4 = REPO / "repurposing_v4"
V4_LIB = V4 / "shared" / "library_v4"
M_TC = V4 / "methods" / "target_chaperone_v4"
M_MD = V4 / "methods" / "metabolic_drug_v4"

sys.path.insert(0, str(V4 / "shared"))
sys.path.insert(0, str(M_MD))
sys.path.insert(0, str(V4 / "benchmark" / "harness"))
import build_approved_drug_graph_v4 as bg  # noqa: E402
import run_metabolic_drug_v4 as md  # noqa: E402
import score_v4 as sv4  # noqa: E402


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def test_drug_graph_and_pathway_frozen_hashes():
    for fname in ("DRUG_GRAPH_V4_FROZEN.json", "PATHWAY_COMPLEX_V4_FROZEN.json"):
        meta = json.loads((V4_LIB / fname).read_text(encoding="utf-8"))
        for fn, expected in meta["sha256"].items():
            assert sha256(V4_LIB / fn) == expected, f"Hash mismatch for {fn} in {fname}"


def test_zero_truth_coupling_and_clean_uniprot_directions():
    # Ensure build_approved_drug_graph_v4.py never loads any truth_v4 split file in executable code
    src_lines = (V4 / "shared" / "build_approved_drug_graph_v4.py").read_text(encoding="utf-8").splitlines()
    code_only = "\n".join(ln for ln in src_lines if not ln.lstrip().startswith("#"))
    assert "truth_v4_" not in code_only and "V4_TRUTH" not in code_only, "build_approved_drug_graph_v4.py must not load truth_v4"

    gu = pd.read_csv(V4_LIB / "gene_universe_v4.csv", dtype=str).fillna("").set_index("hgnc_symbol")
    # Synonym overwrite regression checks (PKD1 != PRKD1, REN != KCTD11, F10 != FAM110A)
    assert gu.loc["PKD1", "uniprot_acc"] != gu.loc["PRKD1", "uniprot_acc"]
    assert gu.loc["REN", "uniprot_acc"] != gu.loc["KCTD11", "uniprot_acc"]
    assert gu.loc["F10", "uniprot_acc"] != gu.loc["FAM110A", "uniprot_acc"]

    # Dominant-negative LoF genes must NEVER be misclassified as GoF
    assert bg.classify_uniprot_direction("Autosomal dominant. Dominant-negative loss of function.", "") == "LoF"
    for g in ("KCNH2", "KCNQ2", "KCNQ4", "KCNQ5", "ALPL"):
        if g in gu.index:
            assert gu.loc[g, "default_direction"] != "GoF", f"{g} misclassified as GoF"

    # High UniProt mapping coverage in Reactome after bulk reviewed human UniProt table
    pm = json.loads((V4_LIB / "PATHWAY_COMPLEX_V4_FROZEN.json").read_text(encoding="utf-8"))
    assert pm["reactome_uniprot_mapped_gene_pct"] >= 95.0

    # No conflicting dual-sign edges in OmniPath
    op = pd.read_csv(V4_LIB / "omnipath_directed_human.csv.gz", dtype=str).fillna("")
    assert not op.duplicated(["source_gene", "target_gene"]).any(), "Dual-sign OmniPath edges remain"


def test_chembl_multisalt_mapping_and_expand_helper():
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    df_mech = pd.read_csv(V4_LIB / "chembl_approved_mechanisms.csv.gz", dtype=str).fillna("")
    mech_tids = set(df_mech["therapeutic_id"])
    name_to_tids: dict[str, set[str]] = {}
    for r in df_drug.itertuples(index=False):
        name_to_tids.setdefault(r.name.upper(), set()).add(r.therapeutic_id)

    for drug_name in ("PROPRANOLOL", "ACETAZOLAMIDE", "INDOMETHACIN", "RUXOLITINIB", "MIGALASTAT", "ELIGLUSTAT"):
        tids = name_to_tids.get(drug_name, set())
        assert tids, f"{drug_name} missing from L_drug_approved_v4"
        assert tids & mech_tids, f"{drug_name} free-base therapeutic_id missing from chembl_approved_mechanisms"

    # Empty DataFrame safety & exact column order on expand_bioactivities_to_all_salts
    empty_out = bg.expand_bioactivities_to_all_salts(pd.DataFrame(), df_drug)
    assert list(empty_out.columns) == bg.BIOACT_COLS and len(empty_out) == 0


def test_target_chaperone_v4_safety_and_direction_invariants():
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    name_to_tids: dict[str, set[str]] = {}
    for r in df_drug.itertuples(index=False):
        name_to_tids.setdefault(r.name.lower(), set()).add(r.therapeutic_id)

    sc = pd.read_csv(M_TC / "scores_long.csv.gz", dtype=str).fillna("")
    sc_map = {(r.gene, r.intervention_id): float(r.score) for r in sc.itertuples(index=False)}

    def best_score(gene: str, drug_name: str) -> float:
        vals = [sc_map[(gene, tid)] for tid in name_to_tids.get(drug_name.lower(), set()) if (gene, tid) in sc_map]
        return max(vals) if vals else 0.0

    # Positive direct pharmacological chaperones / stabilizers / activators
    assert best_score("CFTR", "ivacaftor") > 0.0
    assert best_score("CFTR", "elexacaftor") > 0.0
    assert best_score("CPS1", "carglumic acid") > 0.0
    assert best_score("RYR1", "dantrolene") > 0.0

    # Contraindicated inhibitors on LoF enzymes MUST rank strictly negative (< 0.0)
    assert best_score("DDC", "carbidopa") < 0.0, "DDC + carbidopa must be negative (contraindicated)"
    assert best_score("CA5A", "topiramate") < 0.0, "CA5A + topiramate must be negative (contraindicated)"

    # GoF clinical agonists & channel openers MUST NOT be scored positive (Code Review Critical #2 & #3)
    gu = pd.read_csv(V4_LIB / "gene_universe_v4.csv", dtype=str).fillna("").set_index("hgnc_symbol")
    if "ADRA2B" in gu.index and gu.loc["ADRA2B", "default_direction"] == "GoF":
        assert best_score("ADRA2B", "clonidine") <= 0.0
    if "KCNJ8" in gu.index and gu.loc["KCNJ8", "default_direction"] == "GoF":
        assert best_score("KCNJ8", "diazoxide") <= 0.0


def test_metabolic_drug_v4_biochemical_and_safety_invariants():
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    name_to_tids: dict[str, set[str]] = {}
    for r in df_drug.itertuples(index=False):
        name_to_tids.setdefault(r.name.lower(), set()).add(r.therapeutic_id)

    sc = pd.read_csv(M_MD / "scores_long.csv.gz", dtype=str).fillna("")
    sc_map = {(r.gene, r.intervention_id): float(r.score) for r in sc.itertuples(index=False)}
    layer_map = {(r.gene, r.intervention_id): r.layer for r in sc.itertuples(index=False)}

    def best_score(gene: str, drug_name: str) -> float:
        vals = [sc_map[(gene, tid)] for tid in name_to_tids.get(drug_name.lower(), set()) if (gene, tid) in sc_map]
        return max(vals) if vals else 0.0

    # Vitamin-activating enzymes must score their vitamin positive (never contraindicated blocked substrate)
    assert best_score("HLCS", "biotin") > 0.0
    assert best_score("TPK1", "thiamine") > 0.0

    # Human-GEM upstream substrate reduction must recover nitisinone for HGD
    assert best_score("HGD", "nitisinone") > 0.0

    # Cardiac non-metabolic QT-prolonging blockers must NOT be scored positive for KCNQ1
    assert best_score("KCNQ1", "sotalol") <= 0.0
    assert best_score("KCNQ1", "dofetilide") <= 0.0

    # Stereoisomer conflict guard separates glucose/galactose epimers while allowing salts
    assert md.is_stereoisomer_conflict("WQZGKKKJIJFFOK-GASJEMHNSA-N", "WQZGKKKJIJFFOK-DVKNGEFBSA-N")
    assert not md.is_stereoisomer_conflict("AQHHHDLHHXJYJD-UHFFFAOYSA-N", "ZMRUPTIKESYGQW-UHFFFAOYSA-N")

    # CDG-only gap-fills must NEVER appear on any non-CDG gene (strict zero external benchmark leakage)
    gu = pd.read_csv(V4_LIB / "gene_universe_v4.csv", dtype=str).fillna("")
    cdg198 = set(gu[gu["in_cdg198"] == "yes"]["hgnc_symbol"])
    gapfill_genes = {g for (g, _), lay in layer_map.items() if "cdg_gapfill" in lay}
    assert gapfill_genes <= cdg198, f"CDG gap-fill leaked to non-CDG genes: {gapfill_genes - cdg198}"

    # Verify CDG-198 approved-drug coverage improved dramatically over v3 accumulation_v2 (2 genes)
    cdg_hits = pd.read_csv(M_MD / "cdg198_hits.csv", dtype=str).fillna("")
    assert cdg_hits["gene"].nunique() >= 60, f"Too few CDG genes covered: {cdg_hits['gene'].nunique()}"


def test_score_v4_helpers_and_no_sealed_C_scored():
    adj = sv4.load_v4_adjacency(V4_LIB)
    assert adj is not None and not (adj["intervention_id"] == "0").any()
    assert sv4.rel_str(V4_LIB / "L_drug_approved_v4.csv") == "repurposing_v4/shared/library_v4/L_drug_approved_v4.csv"

    res_dir = V4 / "benchmark" / "results"
    for mdir in (M_TC, M_MD):
        assert (res_dir / f"{mdir.name}_on_dev_v4_summary.json").exists()
        assert (res_dir / f"{mdir.name}_on_dev_v4_pairs.csv").exists()
        assert not list(mdir.glob("benchmark_dev_v4_*")), f"Duplicate dev benchmark outputs must not sit in {mdir}; keep only in benchmark/results/"
        assert not list(mdir.glob("*sealed_C*")), f"sealed_C artifacts must not exist in {mdir}"
