#!/usr/bin/env python3
"""Freeze all repurposing_v4 methods and dev-only stack_v4 models cryptographically into
PROTOCOL_FROZEN_V4.json, verify SEALED_C_HASHES.txt byte-for-byte, and run ONE-SHOT
confirmatory scoring on truth_v4_sealed_C.csv and truth_v4_v3B_regression.csv.

Usage:
    # Step 1: Freeze protocol BEFORE touching sealed_C
    python -I freeze_and_score_sealed_C.py --freeze

    # Step 2: Verify freeze + SEALED_C_HASHES.txt and run ONE-SHOT confirmatory evaluation
    python -I freeze_and_score_sealed_C.py --verify-and-score

    # Rewrite the scorecard CSV from the summary files that already exist (nothing is scored, sealed_C is not touched)
    python -I freeze_and_score_sealed_C.py --scorecard-only
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
V4 = REPO / "repurposing_v4"
FREEZE_FILE = V4 / "benchmark" / "PROTOCOL_FROZEN_V4.json"
SEALED_HASH_FILE = V4 / "shared" / "SEALED_C_HASHES.txt"
SEALED_C_CSV = V4 / "benchmark" / "truth_v4" / "sealed_C" / "truth_v4_sealed_C.csv"
V3B_CSV = V4 / "benchmark" / "truth_v4" / "truth_v4_v3B_regression.csv"
DEV_CSV = V4 / "benchmark" / "truth_v4" / "truth_v4_dev.csv"
RES_DIR = V4 / "benchmark" / "results"

FROZEN_ARTIFACTS = [
    # Libraries & harness
    "repurposing_v4/shared/library_v4/L_drug_approved_v4.csv",
    "repurposing_v4/shared/library_v4/L_nutr_clean_v4.csv",
    "repurposing_v4/shared/library_v4/equivalence_v4.csv",
    "repurposing_v4/shared/library_v4/signed_adjacency_v4.csv.gz",
    "repurposing_v4/shared/library_v4/gene_universe_v4.csv",
    "repurposing_v4/shared/library_v4/mendelian_druggable_universe_v4.txt",
    "repurposing_v4/shared/drug_safety_v4.py",
    "repurposing_v4/benchmark/harness/score_v4.py",
    "repurposing_v4/benchmark/stack_v4/stack_v4.py",
    # Individual v4 approved-drug methods
    "repurposing_v4/methods/metabolic_drug_v4/run_metabolic_drug_v4.py",
    "repurposing_v4/methods/metabolic_drug_v4/scores_long.csv.gz",
    "repurposing_v4/methods/metabolic_drug_v4/scope.json",
    "repurposing_v4/methods/target_chaperone_v4/run_target_chaperone_v4.py",
    "repurposing_v4/methods/target_chaperone_v4/scores_long.csv.gz",
    "repurposing_v4/methods/target_chaperone_v4/scope.json",
    "repurposing_v4/methods/suppressor_drug_v4/run_suppressor_drug_v4.py",
    "repurposing_v4/methods/suppressor_drug_v4/scores_long.csv.gz",
    "repurposing_v4/methods/suppressor_drug_v4/scope.json",
    "repurposing_v4/methods/paralog_tx_v4/run_paralog_tx_v4.py",
    "repurposing_v4/methods/paralog_tx_v4/scores_long.csv.gz",
    "repurposing_v4/methods/paralog_tx_v4/scope.json",
    # Dev-only combined v4 stacks (Track A Approved Drugs & Track B Clean Nutrients)
    "repurposing_v4/benchmark/stack_v4/config_D_v4_approved_devonly.json",
    "repurposing_v4/benchmark/stack_v4/D_v4_approved_devonly/coefficients.csv",
    "repurposing_v4/benchmark/stack_v4/D_v4_approved_devonly/scores_long.csv.gz",
    "repurposing_v4/benchmark/stack_v4/D_v4_approved_devonly/scores_gene_specific.csv.gz",
    "repurposing_v4/benchmark/stack_v4/D_v4_approved_devonly/scope.json",
    "repurposing_v4/benchmark/stack_v4/config_N_v4_nutr_devonly.json",
    "repurposing_v4/benchmark/stack_v4/N_v4_nutr_devonly/coefficients.csv",
    "repurposing_v4/benchmark/stack_v4/N_v4_nutr_devonly/scores_long.csv.gz",
    "repurposing_v4/benchmark/stack_v4/N_v4_nutr_devonly/scores_gene_specific.csv.gz",
    "repurposing_v4/benchmark/stack_v4/N_v4_nutr_devonly/scope.json",
]

EVAL_MODELS = [
    ("D_v4_approved_devonly", "Track_A_Approved_Drug", "repurposing_v4/benchmark/stack_v4/D_v4_approved_devonly/scores_long.csv.gz", "repurposing_v4/benchmark/stack_v4/D_v4_approved_devonly/scope.json"),
    ("D_v4_approved_genespec", "Track_A_Approved_Drug_ZeroPrior", "repurposing_v4/benchmark/stack_v4/D_v4_approved_devonly/scores_gene_specific.csv.gz", "repurposing_v4/benchmark/stack_v4/D_v4_approved_devonly/scope.json"),
    ("metabolic_drug_v4", "Track_A_Engine", "repurposing_v4/methods/metabolic_drug_v4/scores_long.csv.gz", "repurposing_v4/methods/metabolic_drug_v4/scope.json"),
    ("target_chaperone_v4", "Track_A_Engine", "repurposing_v4/methods/target_chaperone_v4/scores_long.csv.gz", "repurposing_v4/methods/target_chaperone_v4/scope.json"),
    ("suppressor_drug_v4", "Track_A_Engine", "repurposing_v4/methods/suppressor_drug_v4/scores_long.csv.gz", "repurposing_v4/methods/suppressor_drug_v4/scope.json"),
    ("paralog_tx_v4", "Track_A_Engine", "repurposing_v4/methods/paralog_tx_v4/scores_long.csv.gz", "repurposing_v4/methods/paralog_tx_v4/scope.json"),
    ("N_v4_nutr_devonly", "Track_B_Clean_Nutrient", "repurposing_v4/benchmark/stack_v4/N_v4_nutr_devonly/scores_long.csv.gz", "repurposing_v4/benchmark/stack_v4/N_v4_nutr_devonly/scope.json"),
    ("N_v4_nutr_genespec", "Track_B_Clean_Nutrient_ZeroPrior", "repurposing_v4/benchmark/stack_v4/N_v4_nutr_devonly/scores_gene_specific.csv.gz", "repurposing_v4/benchmark/stack_v4/N_v4_nutr_devonly/scope.json"),
]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_sealed_c_hash() -> str:
    lines = [ln.strip() for ln in SEALED_HASH_FILE.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
    expected = lines[0].split()[0]
    actual = sha256(SEALED_C_CSV)
    if actual != expected:
        raise SystemExit(f"SEALED_C hash mismatch! expected={expected}, actual={actual}")
    return actual


def do_freeze() -> dict:
    sealed_sha = verify_sealed_c_hash()
    hashes = {}
    for rel in FROZEN_ARTIFACTS:
        p = REPO / rel
        if not p.exists():
            raise SystemExit(f"Missing artifact for protocol freeze: {rel}")
        hashes[rel] = sha256(p)

    record = {
        "protocol_version": "repurposing_v4_pre_sealed_C",
        "frozen_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "sealed_C_sha256_verified": sealed_sha,
        "sealed_C_scored_before_freeze": False,
        "artifact_count": len(hashes),
        "artifacts_sha256": hashes,
    }
    FREEZE_FILE.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    print(f"Protocol frozen cleanly ({len(hashes)} artifacts hashed, sealed_C verified {sealed_sha[:12]}...).")
    return record


def verify_freeze() -> dict:
    if not FREEZE_FILE.exists():
        raise SystemExit("PROTOCOL_FROZEN_V4.json missing! Run --freeze first.")
    rec = json.loads(FREEZE_FILE.read_text(encoding="utf-8"))
    sealed_sha = verify_sealed_c_hash()
    if sealed_sha != rec["sealed_C_sha256_verified"]:
        raise SystemExit("SEALED_C hash changed after freeze!")
    mismatches = []
    for rel, exp in rec["artifacts_sha256"].items():
        p = REPO / rel
        if not p.exists() or sha256(p) != exp:
            mismatches.append(rel)
    if mismatches:
        raise SystemExit(f"PROTOCOL_FROZEN_V4 mismatch ({len(mismatches)} files): {mismatches[:5]}")
    return rec


# What each split is, in plain words (the scorecard column split_role).
# development_in_sample: the combined stacks were trained on it and every engine was inspected on it, so its numbers are not a test.
# spent_in_v3: v3 scored this block once as its sealed block B and the v4 design was made after those results were known, so it is a regression check, not an unseen test.
# sealed_one_shot: scored once, after the 31 files of PROTOCOL_FROZEN_V4.json were hashed. Its labels were written before the last edits of the engines,
# so it is a one-shot test and not a blind one (KNOWN_DEFECTS.md item 2).
SPLIT_ROLE = {
    "dev_v4": "development_in_sample",
    "v3_B_regression": "spent_in_v3",
    "sealed_C": "sealed_one_shot",
}


def extract_row(model_name: str, track: str, split: str, summary_json: Path) -> dict:
    s = json.loads(summary_json.read_text(encoding="utf-8"))
    cov = s["coverage"]
    sk = s.get("skill") or {}
    topk = sk.get("topk") or {}
    b_pop = (s.get("baselines") or {}).get("popularity") or {}
    b_adj = (s.get("baselines") or {}).get("adjacency") or {}
    con = s.get("contraindicated") or {}
    gate = s.get("gate") or {}
    sec_pop_mrr = ((s.get("secondary") or {}).get("popularity") or {}).get("mrr") or {}
    return {
        "model": model_name,
        "track": track,
        "split": split,
        "split_role": SPLIT_ROLE[split],
        "n_library": s.get("n_library", ""),
        "pos_covered": cov.get("positives_covered", 0),
        "pos_total": cov.get("positives_total", 0),
        "strict_covered": cov.get("strict_only", {}).get("covered", 0),
        "mpr": round(sk["mpr"], 4) if "mpr" in sk else "",
        "mpr_cluster_balanced": round(sk["mpr_cluster_balanced"], 4) if "mpr_cluster_balanced" in sk else "",
        "gain_vs_shuffle": round(sk["gain_vs_gene_shuffle_null"], 4) if "gain_vs_gene_shuffle_null" in sk else "",
        "gain_jackknife_min": round(sk["gain_jackknife_min"], 4) if "gain_jackknife_min" in sk else "",
        "gain_drop_top2": round(sk["gain_drop_top2_clusters"], 4) if "gain_drop_top2_clusters" in sk else "",
        "shuffle_p": sk.get("gene_shuffle", {}).get("p", ""),
        "mrr": round(sk["mrr"], 4) if "mrr" in sk else "",
        "top1_recall": round(topk.get("1", {}).get("recall", 0.0), 4) if topk else "",
        "top5_recall": round(topk.get("5", {}).get("recall", 0.0), 4) if topk else "",
        "top10_recall": round(topk.get("10", {}).get("recall", 0.0), 4) if topk else "",
        "top25_recall": round(topk.get("25", {}).get("recall", 0.0), 4) if topk else "",
        "top10_fold": round(topk.get("10", {}).get("fold", 0.0), 1) if topk else "",
        "diff_vs_pop": round(b_pop["mean_diff"], 4) if "mean_diff" in b_pop else "",
        "p_beats_pop": b_pop.get("p_better", ""),
        "mrr_diff_vs_pop": round(sec_pop_mrr["mean_diff"], 4) if "mean_diff" in sec_pop_mrr else "",
        "p_mrr_vs_pop": sec_pop_mrr.get("p_better", ""),
        "diff_vs_adj": round(b_adj["mean_diff"], 4) if "mean_diff" in b_adj else "",
        "p_beats_adj": b_adj.get("p_better", ""),
        "contra_covered": con.get("n_covered", 0),
        "contra_mw_p": con.get("mannwhitney_p", ""),
        "G1_power": gate.get("G1_power", ""),
        "G2_skill": gate.get("G2_skill", ""),
        "G3_beats_baselines": gate.get("G3_beats_baselines", ""),
        "G3_adjacency": gate.get("G3_adjacency", ""),
        "G3_popularity": gate.get("G3_popularity", ""),
        "G3b_mrr_vs_popularity": gate.get("G3b_mrr_vs_popularity", ""),
        "G4_enrichment": gate.get("G4_enrichment", ""),
        "G5_safety": gate.get("G5_safety", ""),
        "verdict": gate.get("verdict", ""),
    }


def do_verify_and_score() -> None:
    verify_freeze()
    RES_DIR.mkdir(parents=True, exist_ok=True)
    py = sys.executable
    scorer = str(V4 / "benchmark" / "harness" / "score_v4.py")

    splits = [
        ("dev_v4", str(DEV_CSV)),
        ("v3_B_regression", str(V3B_CSV)),
        ("sealed_C", str(SEALED_C_CSV)),
    ]

    rows = []
    for split_name, truth_path in splits:
        for mname, track, scores_rel, scope_rel in EVAL_MODELS:
            out_prefix = RES_DIR / f"{mname}_on_{split_name}"
            sum_json = Path(f"{out_prefix}_summary.json")
            if split_name == "sealed_C" and sum_json.exists():
                print(f"[SKIP existing one-shot sealed_C] {mname}")
            else:
                cmd = [
                    py, "-I", scorer,
                    "--scores", scores_rel,
                    "--scope", scope_rel,
                    "--truth", truth_path,
                    "--pop-truth", str(DEV_CSV),
                    "--out", str(out_prefix),
                    "--label", f"{mname}_on_{split_name}",
                ]
                res = subprocess.run(cmd, cwd=str(REPO), capture_output=True, text=True, check=True)
                print(f"=== {mname} on {split_name} ===")
                for ln in res.stdout.splitlines():
                    if any(k in ln for k in ("Positives covered", "Gene-specific gain", "MPR ", "Baseline ", "Contraindicated ", "Verdict:")):
                        print(" ", ln)
            rows.append(extract_row(mname, track, split_name, sum_json))

    write_scorecard(rows)


def write_scorecard(rows: list[dict]) -> None:
    df_sc = pd.DataFrame(rows)
    df_sc.to_csv(RES_DIR / "v4_confirmatory_scorecard.csv", index=False)
    print("\nWrote scorecard:", RES_DIR / "v4_confirmatory_scorecard.csv")
    print(df_sc[["split", "model", "pos_covered", "mpr", "gain_vs_shuffle", "top10_recall", "contra_mw_p", "verdict"]].to_string(index=False))


def do_scorecard_only() -> None:
    """Rewrite the scorecard from the summary JSON files that exist. Scores nothing, so the one-shot sealed_C result cannot be recomputed here."""
    verify_freeze()
    rows = []
    for split_name in SPLIT_ROLE:
        for mname, track, _scores_rel, _scope_rel in EVAL_MODELS:
            sum_json = RES_DIR / f"{mname}_on_{split_name}_summary.json"
            if not sum_json.exists():
                raise SystemExit(f"Missing {sum_json.name}; run --verify-and-score first")
            rows.append(extract_row(mname, track, split_name, sum_json))
    write_scorecard(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--freeze", action="store_true")
    ap.add_argument("--verify-and-score", action="store_true")
    ap.add_argument("--scorecard-only", action="store_true", help="rewrite v4_confirmatory_scorecard.csv from the existing summary files without scoring anything")
    args = ap.parse_args()
    if args.freeze:
        do_freeze()
    if args.verify_and_score:
        do_verify_and_score()
    if args.scorecard_only:
        do_scorecard_only()


if __name__ == "__main__":
    main()
