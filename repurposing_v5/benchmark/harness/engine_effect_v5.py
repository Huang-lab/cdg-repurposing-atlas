#!/usr/bin/env python3
"""What does an engine output hold, rule by rule, on the development and block B labels? Used to measure the effect of each engine fix.

For an engine folder (a folder with `scores_long.csv.gz` and, optionally, `cdg198_hits.csv`) this counts, per rule (layer group), the
(gene, drug) pairs with a positive score on the genes of the development and block B labels, and how many of them are a true treatment.
The definition is that of `repurposing_v4/benchmark/harness/layer_hit_rates.py` (protocol section 4.4): a pair is a gene and a ChEMBL parent
(or the library identifier where there is none), a true treatment is a `positive_strict` or `positive_weak` label for that gene and parent,
and only genes that have at least one labelled approved drug in the labels count.
Block C is never read: the paths are those of the development and block B files, and the script stops if a path names the sealed block.

It also counts the rows that the engine writes for the 198 CDG genes, by rule, so that a fix can be seen where it matters for the lists.
The output is a descriptive diagnostic, not a test: the development labels were looked at while the engines were built.

usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/harness/engine_effect_v5.py <engine folder> [<engine folder to compare with>]
"""
from __future__ import annotations

import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
V4 = REPO / "repurposing_v4"
LIBRARY = V4 / "shared" / "library_v4" / "L_drug_approved_v4.csv"
TRUTH = (V4 / "benchmark" / "truth_v4" / "truth_v4_dev.csv", V4 / "benchmark" / "truth_v4" / "truth_v4_v3B_regression.csv")
# The layer-group prefixes of version 4, with the groups that the version 5 engines add; a layer that matches none has no benchmark.
LAYER_GROUPS = (
    "M1_humangem", "M1_reactome", "M2_humangem", "M3_approved", "M3_reactome",
    "T1a", "T1c", "T1_mixed", "T1_unresolved", "T2", "T3",
    "S0", "S1", "S3",
)


def layer_group(layer: str) -> str:
    for prefix in LAYER_GROUPS:
        if layer.startswith(prefix):
            return prefix
    return "other"


def _parent_map() -> dict[str, str]:
    with open(LIBRARY, encoding="utf-8", newline="") as handle:
        return {r["therapeutic_id"]: (r["chembl_id"] or r["therapeutic_id"]) for r in csv.DictReader(handle)}


def _truth(parent: dict[str, str]) -> dict[tuple[str, str], str]:
    for path in TRUTH:
        assert "sealed" not in str(path).lower(), "block C must not be read by this script"
    truth: dict[tuple[str, str], str] = {}
    for path in TRUTH:
        with open(path, encoding="utf-8", newline="") as handle:
            for r in csv.DictReader(handle):
                if r["is_approved_drug"] == "True" and r["therapeutic_id"] in parent:
                    truth[(r["gene"], parent[r["therapeutic_id"]])] = "positive" if r["label"].startswith("positive") else r["label"]
    return truth


def effect(engine_dir: Path) -> dict:
    """Per-rule counts on the development and block B labels, and the number of CDG rows per rule, for one engine folder."""
    parent = _parent_map()
    truth = _truth(parent)
    genes = {g for g, _ in truth}
    pairs: dict[str, set[tuple[str, str]]] = defaultdict(set)
    with gzip.open(engine_dir / "scores_long.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        for r in csv.DictReader(handle):
            if r["gene"] in genes and float(r["score"]) > 0:
                pairs[layer_group(r["layer"])].add((r["gene"], parent.get(r["intervention_id"], r["intervention_id"])))
    rules = {}
    for group, scored in sorted(pairs.items()):
        hits = sum(truth.get(p) == "positive" for p in scored)
        contra = sum(truth.get(p) == "contraindicated" for p in scored)
        rules[group] = {"scored_pairs": len(scored), "true_treatment_pairs": hits, "contraindicated_pairs": contra}
    cdg_rows: dict[str, int] = defaultdict(int)
    hits_path = engine_dir / "cdg198_hits.csv"
    if hits_path.exists():
        with open(hits_path, encoding="utf-8", newline="") as handle:
            for r in csv.DictReader(handle):
                cdg_rows[layer_group(r["layer"])] += 1
    total_hits = sum(v["true_treatment_pairs"] for v in rules.values())
    total_scored = sum(v["scored_pairs"] for v in rules.values())
    return {"rules": rules, "cdg_rows_by_rule": dict(sorted(cdg_rows.items())), "scored_pairs": total_scored, "true_treatment_pairs": total_hits}


def compare(before: dict, after: dict) -> list[dict]:
    """One row per rule: the counts before and after, for the table of a fix."""
    rows = []
    for group in sorted(set(before["rules"]) | set(after["rules"]) | {"total"}):
        if group == "total":
            b = {"scored_pairs": before["scored_pairs"], "true_treatment_pairs": before["true_treatment_pairs"]}
            a = {"scored_pairs": after["scored_pairs"], "true_treatment_pairs": after["true_treatment_pairs"]}
            cb, ca = sum(before["cdg_rows_by_rule"].values()), sum(after["cdg_rows_by_rule"].values())
        else:
            b = before["rules"].get(group, {"scored_pairs": 0, "true_treatment_pairs": 0})
            a = after["rules"].get(group, {"scored_pairs": 0, "true_treatment_pairs": 0})
            cb, ca = before["cdg_rows_by_rule"].get(group, 0), after["cdg_rows_by_rule"].get(group, 0)
        rows.append({
            "rule": group,
            "scored_before": b["scored_pairs"], "scored_after": a["scored_pairs"],
            "true_before": b["true_treatment_pairs"], "true_after": a["true_treatment_pairs"],
            "cdg_rows_before": cb, "cdg_rows_after": ca,
        })
    return rows


def main() -> None:
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    after = effect(Path(sys.argv[-1]))
    if len(sys.argv) == 3:
        rows = compare(effect(Path(sys.argv[1])), after)
        print("rule\tscored_before\tscored_after\ttrue_before\ttrue_after\tcdg_rows_before\tcdg_rows_after")
        for r in rows:
            print("\t".join(str(r[k]) for k in ("rule", "scored_before", "scored_after", "true_before", "true_after", "cdg_rows_before", "cdg_rows_after")))
    else:
        for group, v in after["rules"].items():
            print(f"{group:14s} scored {v['scored_pairs']:6d}  true {v['true_treatment_pairs']:4d}  contraindicated {v['contraindicated_pairs']:3d}  CDG rows {after['cdg_rows_by_rule'].get(group, 0)}")
        print(f"total scored {after['scored_pairs']}, true {after['true_treatment_pairs']}")


if __name__ == "__main__":
    main()
