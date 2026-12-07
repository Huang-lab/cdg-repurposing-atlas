"""Freeze integrity, one-shot benchmark marker, sign constraints, and scorecard verification for repurposing_v6."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

V6 = Path(__file__).resolve().parents[1]
REPO = V6.parent
BENCH = V6 / "benchmark"


def test_protocol_frozen_v6_has_zero_mismatches():
    frozen = json.loads((BENCH / "PROTOCOL_FROZEN_V6.json").read_text(encoding="utf-8"))
    assert len(frozen["files"]) >= 50
    res = subprocess.run([sys.executable, "-I", str(BENCH / "score_v6.py"), "--verify"], capture_output=True, text=True, cwd=REPO)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "0 mismatches" in res.stdout


def test_scored_marker_blocks_second_benchmark_run():
    marker = BENCH / "results" / "V6_SCORED_MARKER.json"
    assert marker.is_file()
    res = subprocess.run([sys.executable, "-I", str(BENCH / "score_v6.py"), "--run"], capture_output=True, text=True, cwd=REPO)
    assert res.returncode != 0
    assert "V6_SCORED_MARKER.json" in (res.stdout + res.stderr) or "refused" in (res.stdout + res.stderr).lower() or "already" in (res.stdout + res.stderr).lower()


def test_universe_includes_c18orf32_and_smn1():
    genes = set((V6 / "shared" / "mendelian_druggable_universe_v6.txt").read_text(encoding="utf-8").splitlines())
    assert len(genes) == 7247
    assert "C18orf32" in genes and "SMN1" in genes


def test_stack_hyperparameters_are_interior_and_weights_respect_sign_bounds():
    for m_id in ("D_v6_approved_devonly", "N_v6_nutr_devonly"):
        meta = json.loads((BENCH / "stack_v6" / m_id / "cv_report.json").read_text(encoding="utf-8"))
        c_val = float(meta["best_cv"]["C"])
        # C grid runs from 0.01 to 10.0; selected C=0.03 is strictly interior (fixing Defect 16)
        assert 0.01 < c_val < 10.0, (m_id, c_val)

    for m_id in ("D_v6_approved_devonly", "D_v6_approved_release", "N_v6_nutr_devonly", "N_v6_nutr_release"):
        dfw = pd.read_csv(BENCH / "stack_v6" / m_id / "coefficients.csv")
        wmap = dict(zip(dfw["feature"], dfw["weight"]))
        assert wmap["prior:contraindicated"] <= 1e-9
        assert wmap["prior:popularity"] <= 0.80 + 1e-9
        if "paralog_tx_v6:excess_pos" in wmap:
            assert 0.0 <= wmap["paralog_tx_v6:excess_pos"] <= 0.25 + 1e-9
        if "cofactors_metal_v6:excess_pos" in wmap:
            assert 0.0 <= wmap["cofactors_metal_v6:excess_pos"] <= 0.20 + 1e-9
        for feat, w in wmap.items():
            if feat.endswith(":excess_pos") or feat in ("sadj:product", "sadj:cofactor_transport", "sadj:unsigned_only"):
                assert w >= -1e-9, (m_id, feat, w)


def test_scorecard_verdicts_and_coverage():
    sc = pd.read_csv(BENCH / "results" / "v6_benchmark_scorecard.csv", dtype=str, keep_default_na=False)
    assert len(sc) == 44
    by_key = {(r["split"], r["model"]): r for r in sc.to_dict("records")}

    # Block B regression: BOTH drug and nutrient devonly stacks pass every gate ("validated")
    db = by_key[("v3_B_regression", "D_v6_approved_devonly")]
    nb = by_key[("v3_B_regression", "N_v6_nutr_devonly")]
    assert db["verdict"] == "validated" and int(db["pos_covered"]) == 99
    assert nb["verdict"] == "validated" and int(nb["pos_covered"]) == 90

    # Block C regression: full 44/44 coverage restored (including SMN1)
    dc = by_key[("sealed_C", "D_v6_approved_genespec")]
    tc = by_key[("sealed_C", "target_chaperone_v6")]
    assert int(dc["pos_covered"]) == 44 and "partly validated" in dc["verdict"]
    assert int(tc["pos_covered"]) == 44 and "validated" in tc["verdict"]

    # Block D regression: gene-specific drug stack doubles top-10 recall vs v4/v5 (2/21)
    dd = by_key[("sealed_D", "D_v6_approved_genespec")]
    nd = by_key[("sealed_D", "N_v6_nutr_devonly")]
    assert int(dd["pos_covered"]) == 21 and round(float(dd["top10_recall"]) * 21) == 2
    assert int(nd["pos_covered"]) == 16 and round(float(nd["top10_recall"]) * 16) == 2
