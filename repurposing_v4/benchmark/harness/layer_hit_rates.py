#!/usr/bin/env python3
"""How often does each rule (layer) of each v4 engine point at a true treatment? Development and block B labels only.

The engines write, for every gene and drug they list, the rule (layer) that produced the score.
This script counts, per layer, the (gene, drug) pairs with a positive score on the genes of the development and block B labels,
and how many of those pairs are a true treatment or a contraindicated drug in the labels.
The share of true treatments (the hit rate) says how much a lead found by that rule has been worth on other diseases.
The CDG tables carry it in the column `primary_layer_hit_rate`.

Block C is never read: the paths are fixed to the development and block B files and the script stops if either path names the sealed block.
The counts are a descriptive diagnostic and not a test: the development labels were looked at while the engines were built,
block B was scored in v3, the matching is by ChEMBL parent (by library id where the drug has none), and the hit rate of a layer is
limited by how many true pairs the labels hold for the genes it scored.

usage (repository root): python -I repurposing_v4/benchmark/harness/layer_hit_rates.py
writes repurposing_v4/benchmark/results/layer_hit_rates_dev_and_B.csv
"""
from __future__ import annotations

import csv
import gzip
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
V4 = REPO / "repurposing_v4"
LIBRARY = V4 / "shared" / "library_v4" / "L_drug_approved_v4.csv"
TRUTH = {
    "dev_v4": V4 / "benchmark" / "truth_v4" / "truth_v4_dev.csv",
    "v3_B_regression": V4 / "benchmark" / "truth_v4" / "truth_v4_v3B_regression.csv",
}
ENGINES = ("metabolic_drug_v4", "target_chaperone_v4", "suppressor_drug_v4", "paralog_tx_v4")
OUT = V4 / "benchmark" / "results" / "layer_hit_rates_dev_and_B.csv"

# Prefixes of the layer names that the engines write. A layer that matches none (the hand-written CDG gap-fills) has no benchmark.
LAYER_GROUPS = (
    "M1_humangem", "M1_reactome", "M2_humangem", "M3_approved", "M3_reactome",
    "T1a", "T1c", "T1_mixed", "T1_unresolved", "T2", "T3",
    "S0", "S1", "S3",
    "TX1", "TX2",
)


def layer_group(layer: str) -> str | None:
    for prefix in LAYER_GROUPS:
        if layer.startswith(prefix):
            return prefix
    return None


def compute_rows() -> list[dict]:
    for path in TRUTH.values():
        assert "sealed" not in str(path).lower(), "block C must not be read by this script"
    with open(LIBRARY, encoding="utf-8", newline="") as f:
        lib = {r["therapeutic_id"]: r for r in csv.DictReader(f)}

    def parent(tid: str) -> str:
        row = lib.get(tid)
        return (row["chembl_id"] or tid) if row else tid

    truth: dict[tuple[str, str], str] = {}
    for path in TRUTH.values():
        with open(path, encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                if r["is_approved_drug"] == "True" and r["therapeutic_id"] in lib:
                    truth[(r["gene"], parent(r["therapeutic_id"]))] = "positive" if r["label"].startswith("positive") else r["label"]
    genes = {g for g, _ in truth}

    rows = []
    for engine in ENGINES:
        pairs: dict[str, set[tuple[str, str]]] = defaultdict(set)
        with gzip.open(V4 / "methods" / engine / "scores_long.csv.gz", "rt", encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                if r["gene"] not in genes:
                    continue
                group = layer_group(r["layer"])
                if group is None or float(r["score"]) <= 0:
                    continue
                pairs[group].add((r["gene"], parent(r["intervention_id"])))
        for group in sorted(pairs):
            scored = pairs[group]
            hits = sum(truth.get(p) == "positive" for p in scored)
            contra = sum(truth.get(p) == "contraindicated" for p in scored)
            rows.append({
                "engine": engine,
                "layer_group": group,
                "genes_scored": len({g for g, _ in scored}),
                "scored_pairs": len(scored),
                "true_treatment_pairs": hits,
                "hit_rate": round(hits / len(scored), 4),
                "contraindicated_pairs": contra,
            })
    return rows


def main() -> None:
    rows = compute_rows()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['engine']:22s} {r['layer_group']:14s} scored {r['scored_pairs']:6d}  true {r['true_treatment_pairs']:4d}  hit rate {r['hit_rate']:.4f}  contraindicated {r['contraindicated_pairs']}")
    print("wrote", OUT.relative_to(REPO))


if __name__ == "__main__":
    main()
