"""Scaffold, write-guard, block-read-guard, drug-grouping, and curation tests for repurposing_v6."""
from __future__ import annotations

import ast
import sys
from pathlib import Path

import pandas as pd
import pytest

V6 = Path(__file__).resolve().parents[1]
REPO = V6.parent
sys.path.insert(0, str(V6 / "shared"))

import curation_v6 as cur  # noqa: E402
import drug_groups_v6 as dg  # noqa: E402
import io_v6  # noqa: E402
import paths_v6  # noqa: E402


def test_write_guard_refuses_older_packages_and_standalone_reports():
    for forbidden in (
        REPO / "repurposing_v3" / "tmp.txt",
        REPO / "repurposing_v4" / "tmp.txt",
        REPO / "repurposing_v5" / "tmp.txt",
        REPO / "standalone_reports" / "tmp.txt",
    ):
        with pytest.raises(PermissionError):
            paths_v6.check_writable(forbidden)
        with pytest.raises(PermissionError):
            io_v6.write_text(forbidden, "x")


def test_used_block_read_guard_rejects_sealed_c_and_sealed_d():
    paths_v6.assert_not_used_block(paths_v6.DEV_V4)
    paths_v6.assert_not_used_block(paths_v6.REG_B_V4)
    for blocked in (paths_v6.SEALED_C, paths_v6.SEALED_D):
        with pytest.raises(PermissionError):
            paths_v6.assert_not_used_block(blocked)
    assert set(paths_v6.MAY_READ_USED_BLOCKS) == {"paths_v6.py", "score_v6.py"}


def test_methods_and_atlas_never_reference_sealed_c_or_sealed_d_truth_files():
    forbidden = ("truth_v4_sealed_C", "truth_v5_sealed_D", "SEALED_C", "SEALED_D")
    for folder in (V6 / "methods", V6 / "atlas_v6", V6 / "benchmark" / "stack_v6", V6 / "benchmark" / "harness"):
        for py in sorted(folder.rglob("*.py")):
            tree = ast.parse(py.read_text(encoding="utf-8"), filename=str(py))
            docstrings = {
                id(node.body[0].value)
                for node in ast.walk(tree)
                if isinstance(node, (ast.Module, ast.FunctionDef, ast.ClassDef)) and node.body and isinstance(node.body[0], ast.Expr)
            }
            strings = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in docstrings]
            attrs = [n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)]
            for s in strings + attrs:
                for tok in forbidden:
                    assert tok not in s, f"{py.name} references {tok!r} in {s!r}"


def test_work_dir_stays_outside_repository():
    w = paths_v6.work_dir().resolve()
    assert not w.is_relative_to(REPO.resolve())


def test_drug_groups_preserve_epimers_and_merge_same_drug_salts():
    df_drug = pd.read_csv(paths_v6.LIBRARY_V4 / "L_drug_approved_v4.csv", dtype=str, keep_default_na=False)
    drug_meta, all_tids, cdg_tids = dg.build_drug_groups_v6(df_drug)
    assert len(drug_meta) == 4375 and len(all_tids) > 3000 and len(cdg_tids) < len(all_tids)
    # Acarbose is confirmed ChEMBL phase 4 (not falsely split by stereocenter string)
    acarbose = [m for m in drug_meta.values() if m["name"].lower() == "acarbose"]
    assert acarbose and all(m["approval_basis"] == "chembl_35_max_phase_4" for m in acarbose)
    # Haloprogin is excluded from CDG predictions
    halo = [m for m in drug_meta.values() if m["name"].lower() == "haloprogin"]
    assert halo and all(not m["cdg_eligible"] for m in halo)
    assert dg.atlas_base_name("LITHIUM CARBONATE") == dg.atlas_base_name("LITHIUM CITRATE ANHYDROUS") == "lithium"
    assert dg.atlas_base_name("calcium atom") == dg.atlas_base_name("calcium gluconate") == "calcium"


def test_curation_quarantines_self_sabotage_and_byproducts():
    assert "CHEBI:30089" in cur.BY_PRODUCT_CHEBI
    assert {"G6PC3", "MAN2B2", "NGLY1"} <= set(cur.DEGRADATIVE_GENES)
    assert cur.evaluate_gene_compound("CAD", "leflunomide").action == "quarantine"
    assert cur.evaluate_gene_compound("CAD", "carglumic acid").action == "quarantine"
    assert cur.evaluate_gene_compound("DHDDS", "alendronic acid").action == "quarantine"
    assert cur.evaluate_gene_compound("NUS1", "zoledronic acid").action == "quarantine"
    assert cur.evaluate_gene_compound("SRD5A3", "azelaic acid").action == "quarantine"
    assert cur.evaluate_gene_compound("PIGA", "lithium carbonate").action == "quarantine"
    assert cur.evaluate_gene_compound("B4GALT1", "lactose").action == "quarantine"
    assert cur.evaluate_gene_compound("SLC26A2", "potassium iodide").action == "quarantine"
    assert cur.evaluate_gene_compound("FKRP", "zinc sulfate").max_tier == "C"
