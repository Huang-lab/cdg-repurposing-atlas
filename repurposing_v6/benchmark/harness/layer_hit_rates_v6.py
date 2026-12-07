#!/usr/bin/env python3
"""Descriptive per-layer hit rates on development and spent block B labels only (layer_hit_rates_v6).

Never reads block C or block D (`paths_v6.assert_not_used_block` enforces this).
Computes true-treatment and contraindicated pair rates for every positive rule prefix across all four
version 6 approved-drug engines and all three version 6 clean-nutrient channels.
"""
from __future__ import annotations

import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v6" / "shared"))

import io_v6  # noqa: E402
import paths_v6  # noqa: E402

DRUG_LIB = paths_v6.LIBRARY_V4 / "L_drug_approved_v4.csv"
NUTR_LIB = paths_v6.LIBRARY_V4 / "L_nutr_clean_v4.csv"
EQ_FILE = paths_v6.LIBRARY_V4 / "equivalence_v4.csv"
TRUTH_PATHS = {
    "dev_v4": paths_v6.TRUTH_DEV_V4,
    "v3_B_regression": paths_v6.TRUTH_B_V4,
}
OUT = paths_v6.BENCHMARK / "results" / "layer_hit_rates_dev_and_B_v6.csv"

DRUG_ENGINES = ("metabolic_drug_v6", "target_chaperone_v6", "suppressor_drug_v6", "paralog_tx_v6")
DRUG_LAYER_GROUPS = (
    "M1_humangem", "M1_reactome", "M2_humangem", "M3_approved", "M3_reactome",
    "T1a", "T1c", "T1_mixed", "T1_unresolved", "T2", "T3",
    "S0", "S1", "S3",
    "TX1", "TX2",
)
NUTR_METHODS = (
    ("cofactors_organic_v6", paths_v6.METHODS / "nutrients_v6" / "cofactors_organic_v6" / "scores_long.csv.gz"),
    ("cofactors_metal_v6", paths_v6.METHODS / "nutrients_v6" / "cofactors_metal_v6" / "scores_long.csv.gz"),
    ("flux_bypass_v6", paths_v6.METHODS / "nutrients_v6" / "flux_bypass_v6" / "scores_long.csv.gz"),
)


def match_prefix(layer: str, prefixes: tuple[str, ...]) -> str | None:
    for p in prefixes:
        if layer.startswith(p):
            return p
    return None


def compute_rows() -> list[dict]:
    for p in TRUTH_PATHS.values():
        paths_v6.assert_not_used_block(p)
        assert "sealed" not in str(p).lower(), "used blocks C and D must never be read by layer_hit_rates_v6"

    with open(DRUG_LIB, encoding="utf-8", newline="") as f:
        dlib = {r["therapeutic_id"]: r for r in csv.DictReader(f)}
    with open(NUTR_LIB, encoding="utf-8", newline="") as f:
        nlib = {r["therapeutic_id"]: r for r in csv.DictReader(f)}
    eq_map: dict[str, str] = {}
    with open(EQ_FILE, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            tid = r.get("therapeutic_id") or r.get("intervention_id") or ""
            grp = r.get("group_id") or r.get("equiv_group") or tid
            if tid:
                eq_map[tid] = grp

    def d_parent(tid: str) -> str:
        r = dlib.get(tid)
        return (r["chembl_id"] or eq_map.get(tid, tid)) if r else tid

    def n_parent(tid: str) -> str:
        return eq_map.get(tid, tid)

    d_truth: dict[tuple[str, str], str] = {}
    n_truth: dict[tuple[str, str], str] = {}
    for p in TRUTH_PATHS.values():
        with open(p, encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                tid = r["therapeutic_id"]
                lbl = "positive" if r["label"].startswith("positive") else r["label"]
                if tid in dlib:
                    d_truth[(r["gene"], d_parent(tid))] = lbl
                if tid in nlib:
                    n_truth[(r["gene"], n_parent(tid))] = lbl

    d_genes = {g for g, _ in d_truth}
    n_genes = {g for g, _ in n_truth}
    rows: list[dict] = []

    for eng in DRUG_ENGINES:
        pairs: dict[str, set[tuple[str, str]]] = defaultdict(set)
        lpath = paths_v6.METHODS / eng / "layer_scores_long.csv.gz"
        spath = lpath if lpath.exists() else paths_v6.METHODS / eng / "scores_long.csv.gz"
        with gzip.open(spath, "rt", encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                if r["gene"] not in d_genes or r["intervention_id"] not in dlib:
                    continue
                grp = match_prefix(r["layer"], DRUG_LAYER_GROUPS)
                if grp is None or float(r["score"]) <= 0:
                    continue
                pairs[grp].add((r["gene"], d_parent(r["intervention_id"])))
        for grp in sorted(pairs):
            scored = pairs[grp]
            hits = sum(d_truth.get(x) == "positive" for x in scored)
            contra = sum(d_truth.get(x) == "contraindicated" for x in scored)
            rows.append({
                "track": "drug",
                "engine": eng,
                "layer_group": grp,
                "genes_scored": len({g for g, _ in scored}),
                "scored_pairs": len(scored),
                "true_treatment_pairs": hits,
                "hit_rate": round(hits / len(scored), 4),
                "contraindicated_pairs": contra,
            })

    for mname, spath in NUTR_METHODS:
        scored_n: set[tuple[str, str]] = set()
        with gzip.open(spath, "rt", encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                if r["gene"] not in n_genes or r["intervention_id"] not in nlib:
                    continue
                if float(r["score"]) <= 0:
                    continue
                scored_n.add((r["gene"], n_parent(r["intervention_id"])))
        if scored_n:
            hits = sum(n_truth.get(x) == "positive" for x in scored_n)
            contra = sum(n_truth.get(x) == "contraindicated" for x in scored_n)
            rows.append({
                "track": "nutrient",
                "engine": mname,
                "layer_group": mname,
                "genes_scored": len({g for g, _ in scored_n}),
                "scored_pairs": len(scored_n),
                "true_treatment_pairs": hits,
                "hit_rate": round(hits / len(scored_n), 4),
                "contraindicated_pairs": contra,
            })

    # Include flux_accumulation_v5 drug lever diagnostic
    fa_path = paths_v6.V5 / "methods" / "flux_v5" / "flux_accumulation" / "scores_long.csv.gz"
    if fa_path.exists():
        scored_fa: set[tuple[str, str]] = set()
        with gzip.open(fa_path, "rt", encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                if r["gene"] in d_genes and r["intervention_id"] in dlib and float(r["score"]) > 0:
                    scored_fa.add((r["gene"], d_parent(r["intervention_id"])))
        if scored_fa:
            hits = sum(d_truth.get(x) == "positive" for x in scored_fa)
            contra = sum(d_truth.get(x) == "contraindicated" for x in scored_fa)
            rows.append({
                "track": "drug",
                "engine": "flux_accumulation_v5",
                "layer_group": "FA_lever",
                "genes_scored": len({g for g, _ in scored_fa}),
                "scored_pairs": len(scored_fa),
                "true_treatment_pairs": hits,
                "hit_rate": round(hits / len(scored_fa), 4),
                "contraindicated_pairs": contra,
            })

    return rows


def main() -> None:
    import pandas as pd
    rows = compute_rows()
    df = pd.DataFrame(rows)
    io_v6.write_csv(OUT, df)
    for r in rows:
        print(f"{r['track']:8s} {r['engine']:22s} {r['layer_group']:22s} scored={r['scored_pairs']:6d} true={r['true_treatment_pairs']:3d} hit_rate={r['hit_rate']:.4f} contra={r['contraindicated_pairs']}")


if __name__ == "__main__":
    main()
