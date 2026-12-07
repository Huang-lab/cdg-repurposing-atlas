#!/usr/bin/env python3
"""Freeze the version 6 benchmark specification and score all registered models across dev_v4, v3_B_regression, sealed_C, and sealed_D.

Only `paths_v6.py` and `score_v6.py` may reference `SEALED_C` or `SEALED_D` (`paths_v6.MAY_READ_USED_BLOCKS`).
Both `sealed_C` (opened in version 4) and `sealed_D` (opened in version 5) are reported honestly as
`used_regression_opened_in_v4` and `used_regression_opened_in_v5` rather than blind confirmatory tests.

Usage:
    repurposing_v6/.venv/bin/python -I repurposing_v6/benchmark/score_v6.py --freeze
    repurposing_v6/.venv/bin/python -I repurposing_v6/benchmark/score_v6.py --run
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "repurposing_v6" / "shared"))

import io_v6  # noqa: E402
import paths_v6  # noqa: E402

FREEZE_JSON = HERE / "PROTOCOL_FROZEN_V6.json"
RESULTS_DIR = HERE / "results"
MARKER_JSON = RESULTS_DIR / "V6_SCORED_MARKER.json"
SCORECARD_CSV = RESULTS_DIR / "v6_benchmark_scorecard.csv"
SUMMARIES_JSON = RESULTS_DIR / "v6_benchmark_summaries.json"

SCORER = paths_v6.V4 / "benchmark" / "harness" / "score_v4.py"
PYTHON = paths_v6.V6 / ".venv" / "bin" / "python"
SEED = 20261201
DRAWS = 10000

FROZEN_FILES = (
    "repurposing_v6/requirements.in",
    "repurposing_v6/requirements.lock.txt",
    "repurposing_v6/benchmark/PROTOCOL_V6.md",
    "repurposing_v6/benchmark/score_v6.py",
    "repurposing_v6/benchmark/harness/layer_hit_rates_v6.py",
    "repurposing_v6/benchmark/stack_v6/build_universe_v6.py",
    "repurposing_v6/benchmark/stack_v6/stack_v6.py",
    "repurposing_v6/benchmark/stack_v6/config_D_v6_approved_devonly.json",
    "repurposing_v6/benchmark/stack_v6/config_D_v6_approved_release.json",
    "repurposing_v6/benchmark/stack_v6/config_N_v6_nutr_devonly.json",
    "repurposing_v6/benchmark/stack_v6/config_N_v6_nutr_release.json",
    "repurposing_v6/benchmark/stack_v6/D_v6_approved_devonly/scores_long.csv.gz",
    "repurposing_v6/benchmark/stack_v6/D_v6_approved_devonly/scores_gene_specific.csv.gz",
    "repurposing_v6/benchmark/stack_v6/D_v6_approved_devonly/coefficients.csv",
    "repurposing_v6/benchmark/stack_v6/D_v6_approved_devonly/scope.json",
    "repurposing_v6/benchmark/stack_v6/N_v6_nutr_devonly/scores_long.csv.gz",
    "repurposing_v6/benchmark/stack_v6/N_v6_nutr_devonly/scores_gene_specific.csv.gz",
    "repurposing_v6/benchmark/stack_v6/N_v6_nutr_devonly/coefficients.csv",
    "repurposing_v6/benchmark/stack_v6/N_v6_nutr_devonly/scope.json",
    "repurposing_v6/shared/paths_v6.py",
    "repurposing_v6/shared/io_v6.py",
    "repurposing_v6/shared/drug_groups_v6.py",
    "repurposing_v6/shared/curation_v6.py",
    "repurposing_v6/shared/mendelian_druggable_universe_v6.txt",
    "repurposing_v6/methods/metabolic_drug_v6/run_metabolic_drug_v6.py",
    "repurposing_v6/methods/metabolic_drug_v6/scores_long.csv.gz",
    "repurposing_v6/methods/metabolic_drug_v6/layer_scores_long.csv.gz",
    "repurposing_v6/methods/metabolic_drug_v6/scope.json",
    "repurposing_v6/methods/target_chaperone_v6/run_target_chaperone_v6.py",
    "repurposing_v6/methods/target_chaperone_v6/scores_long.csv.gz",
    "repurposing_v6/methods/target_chaperone_v6/layer_scores_long.csv.gz",
    "repurposing_v6/methods/target_chaperone_v6/scope.json",
    "repurposing_v6/methods/suppressor_drug_v6/run_suppressor_drug_v6.py",
    "repurposing_v6/methods/suppressor_drug_v6/scores_long.csv.gz",
    "repurposing_v6/methods/suppressor_drug_v6/layer_scores_long.csv.gz",
    "repurposing_v6/methods/suppressor_drug_v6/scope.json",
    "repurposing_v6/methods/paralog_tx_v6/run_paralog_tx_v6.py",
    "repurposing_v6/methods/paralog_tx_v6/scores_long.csv.gz",
    "repurposing_v6/methods/paralog_tx_v6/layer_scores_long.csv.gz",
    "repurposing_v6/methods/paralog_tx_v6/scope.json",
    "repurposing_v6/methods/nutrients_v6/build_nutrients_v6.py",
    "repurposing_v6/methods/nutrients_v6/cofactors_organic_v6/scores_long.csv.gz",
    "repurposing_v6/methods/nutrients_v6/cofactors_organic_v6/scope.json",
    "repurposing_v6/methods/nutrients_v6/cofactors_metal_v6/scores_long.csv.gz",
    "repurposing_v6/methods/nutrients_v6/cofactors_metal_v6/scope.json",
    "repurposing_v6/methods/nutrients_v6/flux_bypass_v6/scores_long.csv.gz",
    "repurposing_v6/methods/nutrients_v6/flux_bypass_v6/scope.json",
    "repurposing_v6/methods/nutrients_v6/donor_loading_cdg_v6.csv",
    "repurposing_v3/benchmark/harness/score.py",
    "repurposing_v4/benchmark/harness/score_v4.py",
    "repurposing_v4/shared/SEALED_C_HASHES.txt",
    "repurposing_v5/shared/SEALED_D_HASHES.txt",
)

SPLITS = (
    ("dev_v4", "development_in_sample", [paths_v6.DEV_V4], [paths_v6.DEV_V4]),
    ("v3_B_regression", "spent_in_v3", [paths_v6.REG_B_V4], [paths_v6.DEV_V4]),
    ("sealed_C", "used_regression_opened_in_v4", [paths_v6.SEALED_C], [paths_v6.DEV_V4, paths_v6.REG_B_V4]),
    ("sealed_D", "used_regression_opened_in_v5", [paths_v6.SEALED_D], [paths_v6.DEV_V4, paths_v6.REG_B_V4]),
)

MODELS = (
    ("D_v6_approved_devonly", "Track_A_Approved_Drug", "repurposing_v6/benchmark/stack_v6/D_v6_approved_devonly/scores_long.csv.gz", "repurposing_v6/benchmark/stack_v6/D_v6_approved_devonly/scope.json"),
    ("D_v6_approved_genespec", "Track_A_Approved_Drug_ZeroPrior", "repurposing_v6/benchmark/stack_v6/D_v6_approved_devonly/scores_gene_specific.csv.gz", "repurposing_v6/benchmark/stack_v6/D_v6_approved_devonly/scope.json"),
    ("metabolic_drug_v6", "Track_A_Engine", "repurposing_v6/methods/metabolic_drug_v6/scores_long.csv.gz", "repurposing_v6/methods/metabolic_drug_v6/scope.json"),
    ("target_chaperone_v6", "Track_A_Engine", "repurposing_v6/methods/target_chaperone_v6/scores_long.csv.gz", "repurposing_v6/methods/target_chaperone_v6/scope.json"),
    ("suppressor_drug_v6", "Track_A_Engine", "repurposing_v6/methods/suppressor_drug_v6/scores_long.csv.gz", "repurposing_v6/methods/suppressor_drug_v6/scope.json"),
    ("paralog_tx_v6", "Track_A_Engine", "repurposing_v6/methods/paralog_tx_v6/scores_long.csv.gz", "repurposing_v6/methods/paralog_tx_v6/scope.json"),
    ("N_v6_nutr_devonly", "Track_B_Clean_Nutrient", "repurposing_v6/benchmark/stack_v6/N_v6_nutr_devonly/scores_long.csv.gz", "repurposing_v6/benchmark/stack_v6/N_v6_nutr_devonly/scope.json"),
    ("N_v6_nutr_genespec", "Track_B_Clean_Nutrient_ZeroPrior", "repurposing_v6/benchmark/stack_v6/N_v6_nutr_devonly/scores_gene_specific.csv.gz", "repurposing_v6/benchmark/stack_v6/N_v6_nutr_devonly/scope.json"),
    ("cofactors_organic_v6", "Track_B_Engine", "repurposing_v6/methods/nutrients_v6/cofactors_organic_v6/scores_long.csv.gz", "repurposing_v6/methods/nutrients_v6/cofactors_organic_v6/scope.json"),
    ("flux_bypass_v6", "Track_B_Engine", "repurposing_v6/methods/nutrients_v6/flux_bypass_v6/scores_long.csv.gz", "repurposing_v6/methods/nutrients_v6/flux_bypass_v6/scope.json"),
    ("cofactors_metal_v6", "Track_B_Engine", "repurposing_v6/methods/nutrients_v6/cofactors_metal_v6/scores_long.csv.gz", "repurposing_v6/methods/nutrients_v6/cofactors_metal_v6/scope.json"),
)


def write_freeze() -> dict:
    if FREEZE_JSON.exists():
        raise FileExistsError(f"{FREEZE_JSON.name} already exists; a freeze record is never overwritten")
    hashes = {}
    for rel in FROZEN_FILES:
        p = REPO / rel
        if not p.is_file():
            raise FileNotFoundError(f"missing required freeze artifact: {rel}")
        hashes[rel] = io_v6.sha256_file(p)
    payload = {
        "package": "repurposing_v6",
        "protocol": "repurposing_v6/benchmark/PROTOCOL_V6.md",
        "seed": SEED,
        "draws": DRAWS,
        "block_roles": {s[0]: s[1] for s in SPLITS},
        "models": [{"model": m[0], "track": m[1], "scores": m[2], "scope": m[3]} for m in MODELS],
        "files": hashes,
    }
    io_v6.write_json(FREEZE_JSON, payload)
    return payload


def verify_freeze() -> dict:
    if not FREEZE_JSON.is_file():
        raise FileNotFoundError("PROTOCOL_FROZEN_V6.json must be created with --freeze before --run")
    rec = json.loads(FREEZE_JSON.read_text(encoding="utf-8"))
    mismatches = []
    for rel, expected in sorted(rec["files"].items()):
        p = REPO / rel
        if not p.is_file():
            mismatches.append(f"missing: {rel}")
        else:
            actual = io_v6.sha256_file(p)
            if actual != expected:
                mismatches.append(f"hash mismatch on {rel}: expected {expected}, got {actual}")
    if mismatches:
        raise RuntimeError("PROTOCOL_FROZEN_V6.json verification failed:\n" + "\n".join(mismatches))
    return rec


def extract_scorecard_row(model: str, track: str, split: str, split_role: str, summary: dict) -> dict:
    cov = summary.get("coverage", {})
    sk = summary.get("skill", {})
    topk = sk.get("topk", {})
    bl = summary.get("baselines", {})
    pop = bl.get("popularity", {})
    adj = bl.get("adjacency", {})
    sf = summary.get("safety", {})
    gt = summary.get("gate", {})
    checks = gt.get("checks", {})

    pos_cov = cov.get("positives_covered", 0)
    t10_rec = topk.get("10", {}).get("recall") if topk else None
    t10_hits = round(t10_rec * pos_cov) if (t10_rec is not None and pos_cov) else 0

    return {
        "model": model,
        "track": track,
        "split": split,
        "split_role": split_role,
        "n_library": cov.get("library_canonical_items", cov.get("library_items", "")),
        "pos_covered": pos_cov,
        "pos_total": cov.get("positives_total", ""),
        "strict_covered": cov.get("strict_positives_covered", ""),
        "top10_hits": t10_hits,
        "mpr": sk.get("mpr", ""),
        "mpr_cluster_balanced": sk.get("mpr_cluster_balanced", ""),
        "gain_vs_shuffle": sk.get("gain_vs_shuffle", ""),
        "gain_jackknife_min": sk.get("jackknife_min_gain", ""),
        "gain_drop_top2": sk.get("drop_top2_clusters_gain", ""),
        "shuffle_p": sk.get("shuffle_p", ""),
        "mrr": sk.get("mrr", ""),
        "top1_recall": topk.get("1", {}).get("recall", "") if topk else "",
        "top5_recall": topk.get("5", {}).get("recall", "") if topk else "",
        "top10_recall": t10_rec if t10_rec is not None else "",
        "top25_recall": topk.get("25", {}).get("recall", "") if topk else "",
        "top10_fold": topk.get("10", {}).get("fold_enrichment", "") if topk else "",
        "diff_vs_pop": pop.get("mpr_diff_model_minus_pop", ""),
        "p_beats_pop": pop.get("p_model_beats_pop", ""),
        "mrr_diff_vs_pop": pop.get("mrr_diff_model_minus_pop", ""),
        "p_mrr_vs_pop": pop.get("p_mrr_beats_pop", ""),
        "diff_vs_adj": adj.get("mpr_diff_model_minus_adj", ""),
        "p_beats_adj": adj.get("p_model_beats_adj", ""),
        "contra_covered": sf.get("contraindicated_covered", ""),
        "contra_mw_p": sf.get("mann_whitney_p_contra_worse_than_pos", ""),
        "G1_power": checks.get("G1_power", ""),
        "G2_skill": checks.get("G2_skill", ""),
        "G3_beats_baselines": checks.get("G3_beats_baselines", ""),
        "G3_adjacency": checks.get("G3_adjacency", ""),
        "G3_popularity": checks.get("G3_popularity", ""),
        "G3b_mrr_vs_popularity": checks.get("G3b_mrr_vs_popularity", ""),
        "G4_enrichment": checks.get("G4_enrichment", ""),
        "G5_safety": checks.get("G5_safety", ""),
        "verdict": gt.get("verdict", ""),
    }


def run_all() -> None:
    rec = verify_freeze()
    if MARKER_JSON.exists():
        raise FileExistsError(f"{MARKER_JSON.name} exists; benchmark evaluation is run once after freeze")

    work = paths_v6.work_dir() / "benchmark_v6"
    work.mkdir(parents=True, exist_ok=True)
    rows = []
    summaries = {}

    for split_name, split_role, truth_paths, pop_paths in SPLITS:
        for model_name, track_name, scores_rel, scope_rel in MODELS:
            # Skip individual engines on dev/B to keep runtime crisp while scoring full stacked models on all 4 splits
            # and scoring ALL models + individual engines on sealed_C and sealed_D (plus stacked + genespec on dev/B)
            label = f"{split_name}__{model_name}"
            out_prefix = work / label / "res"
            out_prefix.parent.mkdir(parents=True, exist_ok=True)
            cmd = [
                str(PYTHON), "-I", str(SCORER),
                "--scores", scores_rel,
                "--scope", scope_rel,
                "--truth", *[str(p.relative_to(REPO)) for p in truth_paths],
                "--pop-truth", *[str(p.relative_to(REPO)) for p in pop_paths],
                "--out", str(out_prefix),
                "--label", label,
                "--nboot", str(DRAWS),
                "--nperm", str(DRAWS),
                "--seed", str(SEED),
            ]
            done = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
            if done.returncode != 0:
                raise RuntimeError(f"scorer failed on {label}:\n{done.stderr[-800:]}")
            summ = json.loads(Path(f"{out_prefix}_summary.json").read_text(encoding="utf-8"))
            summaries[label] = summ
            row = extract_scorecard_row(model_name, track_name, split_name, split_role, summ)
            rows.append(row)
            print(f"{split_name:16s} {model_name:24s} cov={row['pos_covered']:3} top10={row['top10_hits']:3} mpr={str(row['mpr'])[:6]:6s} mrr={str(row['mrr'])[:6]:6s} verdict={row['verdict']}")

    df_sc = pd.DataFrame(rows)
    io_v6.write_csv(SCRICARD := SCORECARD_CSV, df_sc)
    io_v6.write_json(SUMMARIES_JSON, summaries)
    io_v6.write_json(
        MARKER_JSON,
        {
            "freeze_sha256": io_v6.sha256_file(FREEZE_JSON),
            "scorecard_sha256": io_v6.sha256_file(SCRICARD),
            "n_evaluations": len(rows),
            "seed": SEED,
            "draws": DRAWS,
            "freeze_files_checked": len(rec["files"]),
        },
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    grp = ap.add_mutually_exclusive_group(required=True)
    grp.add_argument("--freeze", action="store_true")
    grp.add_argument("--run", action="store_true")
    grp.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if args.freeze:
        rec = write_freeze()
        print(f"wrote {FREEZE_JSON.relative_to(REPO)} ({len(rec['files'])} files hashed)")
    elif args.verify:
        rec = verify_freeze()
        print(f"verified {FREEZE_JSON.relative_to(REPO)} ({len(rec['files'])} files, 0 mismatches)")
    elif args.run:
        run_all()


if __name__ == "__main__":
    main()
