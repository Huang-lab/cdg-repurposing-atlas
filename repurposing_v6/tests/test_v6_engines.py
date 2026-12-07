"""Regression tests for all five bug-fixed engines and hash-seed determinism in repurposing_v6."""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

V6 = Path(__file__).resolve().parents[1]
REPO = V6.parent
METHODS = V6 / "methods"


def _read_hits_or_empty(path: Path) -> pd.DataFrame:
    if not path.exists() or path.stat().st_size <= 1:
        return pd.DataFrame(columns=["gene", "drug_name", "layer", "detail"])
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def test_metabolic_drug_v6_fixes_reaction_dumps_and_donor_starvation():
    hits = pd.read_csv(METHODS / "metabolic_drug_v6" / "cdg198_hits.csv", dtype=str, keep_default_na=False)
    for gene in ("STT3B", "B3GLCT", "POMGNT1", "B4GALT7", "PIGZ"):
        sub = hits[hits["gene"] == gene]
        assert not sub["drug_name"].str.lower().isin(["eliglustat", "miglustat"]).any(), gene
    a4 = hits[hits["gene"] == "A4GALT"]["drug_name"].str.lower().tolist()
    assert "eliglustat" in a4 or "miglustat" in a4
    for gene in ("DHDDS", "NUS1"):
        sub = hits[hits["gene"] == gene]
        names = sub["drug_name"].str.lower().tolist()
        assert names == ["lonafarnib"], (gene, names)
    assert not hits["drug_name"].str.lower().isin(["acetic acid", "acetate", "sodium acetate"]).any()
    assert not ((hits["gene"] == "G6PC3") & hits["drug_name"].str.lower().str.contains("glucose|dextrose")).any()
    assert not ((hits["gene"] == "MAN2B2") & hits["drug_name"].str.lower().str.contains("mannose")).any()


def test_target_chaperone_v6_excludes_withdrawn_haloprogin_and_keeps_precision():
    hits = _read_hits_or_empty(METHODS / "target_chaperone_v6" / "cdg198_hits.csv")
    assert not ((hits["gene"] == "GALE") & (hits["drug_name"].str.lower() == "haloprogin")).any()
    scores = pd.read_csv(METHODS / "target_chaperone_v6" / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    assert len(scores) > 20000
    lhr = pd.read_csv(V6 / "benchmark" / "results" / "layer_hit_rates_dev_and_B_v6.csv")
    t1a = lhr[(lhr["engine"] == "target_chaperone_v6") & (lhr["layer_group"] == "T1a")].iloc[0]
    assert float(t1a["hit_rate"]) >= 0.40


def test_suppressor_drug_v6_removes_string_db_pathway_coannotations():
    hits = _read_hits_or_empty(METHODS / "suppressor_drug_v6" / "cdg198_hits.csv")
    assert not hits["detail"].str.contains("STRING_db", regex=False).any()
    scores = pd.read_csv(METHODS / "suppressor_drug_v6" / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    assert len(scores) > 10000
    lhr = pd.read_csv(V6 / "benchmark" / "results" / "layer_hit_rates_dev_and_B_v6.csv")
    sup_layers = set(lhr[lhr["engine"] == "suppressor_drug_v6"]["layer_group"])
    assert sup_layers <= {"S0", "S1"}


def test_paralog_tx_v6_restricts_paralog_upregulation_to_compensating_isoenzymes():
    hits = pd.read_csv(METHODS / "paralog_tx_v6" / "cdg198_hits.csv", dtype=str, keep_default_na=False)
    tx2 = hits[hits["layer"].str.startswith("TX2")]
    tx2_genes = set(tx2["gene"])
    # True compensating isoenzymes (such as STT3B->STT3A, B4GALT1, CHST11) are present; non-compensating DPM subunits and EXT1/EXT2 heterodimers are excluded
    assert {"STT3B", "B4GALT1", "CHST11"} <= tx2_genes
    assert "DPM1" not in tx2_genes and "DPM2" not in tx2_genes and "DPM3" not in tx2_genes
    lhr = pd.read_csv(V6 / "benchmark" / "results" / "layer_hit_rates_dev_and_B_v6.csv")
    ptx = lhr[lhr["engine"] == "paralog_tx_v6"]
    assert int(ptx["true_treatment_pairs"].sum()) >= 8


def test_nutrients_v6_splits_organic_and_metal_and_removes_acceptors_and_byproducts():
    org = pd.read_csv(METHODS / "nutrients_v6" / "cofactors_organic_v6" / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    met = pd.read_csv(METHODS / "nutrients_v6" / "cofactors_metal_v6" / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    fb = pd.read_csv(METHODS / "nutrients_v6" / "flux_bypass_v6" / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    donor = pd.read_csv(METHODS / "nutrients_v6" / "donor_loading_cdg_v6.csv", dtype=str, keep_default_na=False)

    assert len(org) > 1000 and len(met) > 500 and len(fb) > 100
    assert {"transporter", "transferase"} == set(donor["donor_class"])
    assert len(donor) == 40
    assert not ((donor["gene"] == "B4GALT1") & donor["precursor"].str.lower().str.contains("acetylglucosamine")).any()


def test_hash_seed_invariance_without_isolated_flag():
    """Run drug grouping without -I under PYTHONHASHSEED=0 and PYTHONHASHSEED=1 and verify identical output."""
    outputs = []
    for seed in ("0", "1"):
        env = {**os.environ, "PYTHONHASHSEED": seed}
        code = (
            "import json, sys, pandas as pd; "
            "sys.path.insert(0, 'repurposing_v6/shared'); "
            "import drug_groups_v6 as dg, paths_v6; "
            "df = pd.read_csv(paths_v6.LIBRARY_V4 / 'L_drug_approved_v4.csv', dtype=str, keep_default_na=False); "
            "dm, a, c = dg.build_drug_groups_v6(df); "
            "print(json.dumps([len(dm), list(a.items())[:15], list(c.items())[:15]]))"
        )
        res = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env, cwd=REPO, check=True)
        outputs.append(res.stdout)
    assert outputs[0] == outputs[1]
