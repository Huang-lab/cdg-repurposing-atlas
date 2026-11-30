#!/usr/bin/env python3
"""Freeze the version 5 design, then build block D and score every registered model once (protocol sections 5, 6, 7 and 11).

    --freeze   writes `benchmark/PROTOCOL_FROZEN_V5.json`: the hash of every file that defines a model, an input or the test (the protocol, the engines and their scores,
               the mapped engines, the gene table, the donor-loading pairs, the rule table and the ranker with its registered models, the frozen scorer, the block D builder
               with its synthetic fixture and bridge table, the version 4 rankers and libraries, the training labels and the hash record of block C, the harvest tables, the
               curated rule module and the lock file), the registered models of each track, the seed and the number of draws, and the pin of the DDIEM file.
               It never overwrites a record. The record is committed before anything else happens, so that git shows the order.
    --run      one command and no pause: it checks the freeze record against the files and that the checkout is clean, refuses to run twice, builds block D (download, hash
               check, label-free structure check, labels), scores every registered model of both tracks on it with the frozen scorer, scores block C once for the primary and
               the second model as a used, not-blind regression check, and writes the results and the marker that refuses a second run.

Block C and block D are opened here and in the block D builder only (protocol section 2). Nothing in the registered models is fitted on them.
usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/freeze_and_score_sealed_D.py --freeze   |   --run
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

HERE = Path(__file__).resolve().parent
V5 = HERE.parent
REPO = V5.parent
sys.path.insert(0, str(V5 / "shared"))
sys.path.insert(0, str(HERE / "stack_v5"))
sys.path.insert(0, str(HERE / "harness"))
import paths_v5  # noqa: E402
import registered_models_v5 as registered  # noqa: E402
import run_scorer_v5 as scorer  # noqa: E402
from io_v5 import write_json  # noqa: E402

FREEZE_RECORD = HERE / "PROTOCOL_FROZEN_V5.json"
RESULTS = HERE / "results"
MARKER = RESULTS / "BLOCK_D_SCORED_V5.json"
TRACKS = ("drug", "nutrient")
DDIEM_PIN = {
    "repository": "bio-ontology-research-group/DDIEM", "commit": "ab6845d2e53c229a565d9c8b31e72367cb2b5e73", "file": "data/ddiem-data.2021-07-04.rdf",
    "bytes": 2219471, "git_blob_sha1": "bf71d119fc2cd7eaf66f8c5ef386a9076dccf883", "licence": "CC BY 4.0 (README); unspecified (GitHub licence field)",
}
BLOCK_D_BUILDER = HERE / "truth_v5" / "build_block_D_v5.py"
BLOCK_D_FILE = paths_v5.SEALED_D_DIR / "truth_v5_sealed_D.csv"

# Files that define a model, an input or the test. A pattern is relative to the repository; `required` ones must match something, the others are skipped when absent.
REQUIRED = (
    "repurposing_v5/benchmark/PROTOCOL_V5.md", "repurposing_v5/requirements.in", "repurposing_v5/requirements.lock.txt",
    "repurposing_v5/benchmark/freeze_and_score_sealed_D.py", "repurposing_v5/benchmark/harness/run_scorer_v5.py",
    "repurposing_v5/benchmark/stack_v5/rules_v5.json", "repurposing_v5/benchmark/stack_v5/stack_v5.py", "repurposing_v5/benchmark/stack_v5/registered_models_v5.py",
    "repurposing_v5/benchmark/stack_v5/cdg_predictions_v5.py", "repurposing_v5/benchmark/stack_v5/cdg_predictions_v5.csv", "repurposing_v5/benchmark/stack_v5/build_rule_table_v5.py",
    "repurposing_v5/atlas_v5/ordering_v5.py", "repurposing_v5/atlas_v5/groups_v5.py", "repurposing_v5/atlas_v5/TABLES_SPEC_V5.md", "repurposing_v5/atlas_v5/build_atlas_v5.py",
    "repurposing_v5/methods/engine_common_v5.py", "repurposing_v5/methods/curation_v5/rules_v5.py", "repurposing_v5/methods/MOTIVATED_BY_TRUTH.csv",
    "repurposing_v5/methods/metabolic_drug_v5/run_metabolic_drug_v5.py", "repurposing_v5/methods/metabolic_drug_v5/scores_long.csv.gz",
    "repurposing_v5/methods/metabolic_drug_v5/layer_scores_long.csv.gz", "repurposing_v5/methods/metabolic_drug_v5/universe_genes.txt", "repurposing_v5/methods/metabolic_drug_v5/scope.json",
    "repurposing_v5/methods/target_chaperone_v5/run_target_chaperone_v5.py", "repurposing_v5/methods/target_chaperone_v5/scores_long.csv.gz",
    "repurposing_v5/methods/target_chaperone_v5/layer_scores_long.csv.gz", "repurposing_v5/methods/target_chaperone_v5/scope.json",
    "repurposing_v5/methods/suppressor_drug_v5/run_suppressor_drug_v5.py", "repurposing_v5/methods/suppressor_drug_v5/scores_long.csv.gz",
    "repurposing_v5/methods/suppressor_drug_v5/layer_scores_long.csv.gz", "repurposing_v5/methods/suppressor_drug_v5/scope.json",
    "repurposing_v5/methods/flux_v5/flux_bypass/scores_long.csv.gz", "repurposing_v5/methods/flux_v5/flux_accumulation/scores_long.csv.gz",
    "repurposing_v5/methods/cofactors_v5/components_long.csv.gz", "repurposing_v5/methods/donor_augmentation_v5/build_donor_pairs_v5.py",
    "repurposing_v5/methods/donor_augmentation_v5/donor_pairs_v5.csv", "repurposing_v5/shared/gene_universe_v5/gene_universe_v5.csv",
    "repurposing_v5/shared/pathway_v5/reactome_relation_human_v5.csv.gz", "repurposing_v5/shared/pathway_v5/PATHWAY_V5_FROZEN.json",
    "repurposing_v5/benchmark/truth_v5/build_block_D_v5.py", "repurposing_v3/benchmark/harness/score.py", "repurposing_v4/benchmark/harness/score_v4.py",
    "repurposing_v4/benchmark/truth_v4/truth_v4_dev.csv", "repurposing_v4/benchmark/truth_v4/truth_v4_v3B_regression.csv", "repurposing_v4/shared/SEALED_C_HASHES.txt",
    "repurposing_v4/shared/library_v4/L_drug_approved_v4.csv", "repurposing_v4/shared/library_v4/L_nutr_clean_v4.csv", "repurposing_v4/shared/library_v4/equivalence_v4.csv",
    "repurposing_v4/shared/library_v4/LIBRARY_V4_FROZEN.json", "repurposing_v4/shared/library_v4/signed_adjacency_v4.csv.gz",
    "repurposing_v4/benchmark/stack_v4/D_v4_approved_devonly/scores_long.csv.gz", "repurposing_v4/benchmark/stack_v4/D_v4_approved_devonly/scores_gene_specific.csv.gz",
    "repurposing_v4/benchmark/stack_v4/N_v4_nutr_devonly/scores_long.csv.gz", "repurposing_v4/benchmark/stack_v4/N_v4_nutr_devonly/scores_gene_specific.csv.gz",
    "repurposing_v5/evidence/harvest/queries_v5.csv", "repurposing_v5/evidence/harvest/harvest_index_v5.csv.gz", "repurposing_v5/evidence/harvest/harvest_mentions_v5.csv.gz",
)
OPTIONAL_FOLDERS = (   # every file below, except caches, when the folder exists (block D itself does not exist at the freeze, and the test checks it)
    "repurposing_v5/benchmark/truth_v5", "repurposing_v5/benchmark/results/rivals", "repurposing_v5/shared/safety_v5", "repurposing_v5/methods/flux_v5",
    "repurposing_v5/evidence/litcheck/code", "repurposing_v5/evidence/grading",
)
OPTIONAL_FILES = (
    "repurposing_v5/benchmark/stack_v5/rivals_v5.py", "repurposing_v5/benchmark/stack_v5/compare_rivals_v5.py", "repurposing_v5/evidence/proposals_v5.csv",
    "repurposing_v5/evidence/consolidate_v3_records_v5.py", "repurposing_v5/evidence/evidence_v3_consolidated_v5.csv.gz", "repurposing_v5/evidence/curated_additions_v5.csv",
    "repurposing_v5/evidence/checked_sources_v5.csv", "repurposing_v5/evidence/verify_cited_records_v5.py", "repurposing_v5/evidence/disorder_synonyms_v5.csv",
    "repurposing_v5/evidence/cited_records_v5.csv.gz", "repurposing_v5/evidence/cited_rows_check_v5.csv.gz", "repurposing_v4/methods/curation_v4/checked_sources_v4.csv",
)
SKIP_PARTS = {"__pycache__", ".pytest_cache", ".ruff_cache", ".venv"}
SKIP_NAMES = {"run_summary.json"}   # engine summaries carry a time stamp; the scores and tables above are what is frozen


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def artifact_paths(repo: Path = REPO) -> list[str]:
    """The repository-relative paths that the freeze record hashes, sorted."""
    found = set()
    for rel in REQUIRED:
        if not (repo / rel).is_file():
            raise FileNotFoundError(f"the freeze needs {rel}")
        found.add(rel)
    for rel in OPTIONAL_FILES:
        if (repo / rel).is_file():
            found.add(rel)
    for folder in OPTIONAL_FOLDERS:
        base = repo / folder
        if base.is_dir():
            for path in sorted(base.rglob("*")):
                if path.is_file() and not (set(path.parts) & SKIP_PARTS) and path.name not in SKIP_NAMES:
                    found.add(str(path.relative_to(repo)))
    return sorted(found)


def git_head(repo: Path = REPO) -> str:
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=repo, capture_output=True, text=True, check=True).stdout.strip()


def working_tree_is_clean(repo: Path = REPO) -> bool:
    out = subprocess.run(["git", "status", "--porcelain"], cwd=repo, capture_output=True, text=True, check=True).stdout
    return out.strip() == ""


def write_freeze(record_path: Path = FREEZE_RECORD, repo: Path = REPO, now: dt.datetime | None = None, head: str | None = None) -> dict:
    """Write the freeze record. It never overwrites one: the order of events is the point of the record."""
    if record_path.exists():
        raise FileExistsError(f"{record_path.name} exists; a freeze is written once")
    paths = artifact_paths(repo)
    record = {
        "frozen_utc": (now or dt.datetime.now(dt.timezone.utc)).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "git_head_before_the_freeze_commit": head if head is not None else git_head(repo),
        "protocol_sha256": sha256_file(repo / "repurposing_v5/benchmark/PROTOCOL_V5.md"),
        "seed": scorer.SEED, "draws": scorer.DRAWS, "ddiem_pin": DDIEM_PIN,
        "models": {track: registered.model_ids(track) for track in TRACKS},
        "files": {rel: sha256_file(repo / rel) for rel in paths},
    }
    write_json(record_path, record)
    return record


def verify_freeze(record_path: Path = FREEZE_RECORD, repo: Path = REPO) -> list[str]:
    """The files that differ from the freeze record or are missing; an empty list means that nothing changed."""
    record = json.loads(record_path.read_text(encoding="utf-8"))
    problems = []
    for rel, digest in record["files"].items():
        path = repo / rel
        if not path.is_file():
            problems.append(f"missing: {rel}")
        elif sha256_file(path) != digest:
            problems.append(f"changed: {rel}")
    if record["models"] != {track: registered.model_ids(track) for track in TRACKS}:
        problems.append("the list of registered models changed")
    return problems


# ---------------------------------------------------------------- the registered test and the scoring of a block

def registered_test(summary: dict) -> dict:
    """Protocol section 7: the primary model passes only when the verdict is "validated" or "validated on the secondary endpoint", at least 20 pairs are covered,
    the gene-shuffle p is below 0.005, and the p of the comparison with the popularity table that the verdict rests on is below 0.025."""
    verdict = (summary.get("gate") or {}).get("verdict", "")
    covered = summary["coverage"]["positives_covered"]
    shuffle_p = (summary.get("skill") or {}).get("gene_shuffle", {}).get("p", 1.0)
    if verdict == "validated":
        popularity_p = summary["baselines"]["popularity"]["p_better"]
    elif verdict.startswith("validated on the secondary endpoint"):
        popularity_p = summary["secondary"]["popularity"]["mrr"]["p_better"]
    else:
        popularity_p = None
    reasons = []
    if not (verdict == "validated" or verdict.startswith("validated on the secondary endpoint")):
        reasons.append(f"verdict is '{verdict}'")
    if covered < 20:
        reasons.append(f"only {covered} pairs covered")
    if not shuffle_p < 0.005:
        reasons.append(f"gene-shuffle p is {shuffle_p:.4g}")
    if popularity_p is None or not popularity_p < 0.025:
        reasons.append("the comparison with the popularity table is not below 0.025")
    return {"passed": not reasons, "reasons": reasons, "verdict": verdict, "covered": covered, "gene_shuffle_p": shuffle_p, "popularity_p": popularity_p}


def power_class(covered: int, clusters: int) -> str:
    """Protocol section 6.3: confirmatory, low power, or inconclusive."""
    if covered >= 40 and clusters >= 25:
        return "confirmatory"
    return "low power" if covered >= 20 else "inconclusive (power)"


def score_block(track: str, label: str, models: dict, truth_paths: list[Path], out_dir: Path, only: tuple[str, ...] | None = None,
                draws: int = scorer.DRAWS, seed: int = scorer.SEED) -> list[dict]:
    """Score the registered models of a track on a block once and return one row per model; the scorer's files are written under `out_dir`."""
    truth = pd.concat([pd.read_csv(p, dtype=str).fillna("") for p in truth_paths], ignore_index=True)
    genes = set(truth["gene"])
    rows = []
    for model_id, build in models.items():
        if only is not None and model_id not in only:
            continue
        safe = model_id.replace("/", "_")
        summary = scorer.run_scorer(track, f"{track}__{safe}__{label}", build(genes), truth_paths, out_dir, nboot=draws, nperm=draws, seed=seed)
        head = scorer.headline(summary)
        test = registered_test(summary) if model_id == "P1" else {}
        rows.append({"track": track, "block": label, "model": model_id, **head, "clusters": summary["skill"].get("n_clusters", 0) if summary.get("skill") else 0,
                     "gene_shuffle_p": (summary.get("skill") or {}).get("gene_shuffle", {}).get("p"),
                     "power_class": power_class(head["covered"], summary["skill"].get("n_clusters", 0) if summary.get("skill") else 0),
                     "registered_test_passed": test.get("passed", ""), "registered_test_reasons": "; ".join(test.get("reasons", []))})
    return rows


def run(repo: Path = REPO, record_path: Path = FREEZE_RECORD, marker: Path = MARKER, results: Path = RESULTS, check_clean: bool = True,
        builder_command: list[str] | None = None, draws: int = scorer.DRAWS, block_d_file: Path = BLOCK_D_FILE, block_c_file: Path = paths_v5.SEALED_C,
        only: tuple[str, ...] | None = None) -> None:
    """The one run: verify, build block D, score everything once, write the marker. The paths and `only` exist for the tests; the real run uses the defaults."""
    if marker.exists():
        raise SystemExit(f"{marker.name} exists: block D was scored once and is never scored again")
    if not record_path.exists():
        raise SystemExit("no freeze record: run --freeze first and commit the record")
    problems = verify_freeze(record_path, repo)
    if problems:
        raise SystemExit("the files differ from the freeze record:\n" + "\n".join(problems[:20]))
    if check_clean and not working_tree_is_clean(repo):
        raise SystemExit("the working tree is not clean: commit or remove every change before the run")
    command = builder_command or [str(scorer.PYTHON), "-I", str(BLOCK_D_BUILDER), "--run"]
    built = subprocess.run(command, cwd=repo, capture_output=True, text=True)
    sys.stdout.write(built.stdout)
    if built.returncode != 0 or not block_d_file.exists():
        # the structure check stops the run before any label is written: block D could not be built, and that is the result
        write_json(marker, {"scored_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "result": "block D could not be built",
                            "builder_exit_code": built.returncode, "builder_output_tail": (built.stdout + built.stderr)[-2000:], "freeze_record_sha256": sha256_file(record_path)})
        raise SystemExit("block D could not be built; the result is recorded in the marker")
    rows = []
    work = results / "block_D"
    for track in TRACKS:
        rows += score_block(track, "D", registered.build_models(track), [block_d_file], work, only=only, draws=draws)
    c_models = {m: f for m, f in registered.build_models("drug").items() if m in ("P1", "P2")}
    rows += score_block("drug", "C", c_models, [block_c_file], results / "block_C", draws=draws)
    table = pd.DataFrame(rows)
    results.mkdir(parents=True, exist_ok=True)
    table.to_csv(results / "model_scorecard_blocks_C_D_v5.csv", index=False, lineterminator="\n")
    write_json(marker, {"scored_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "result": "scored", "git_head": git_head(repo) if (repo / ".git").exists() else "",
                        "freeze_record_sha256": sha256_file(record_path), "block_D_sha256": sha256_file(block_d_file), "rows": int(len(table)),
                        "scorecard_sha256": sha256_file(results / "model_scorecard_blocks_C_D_v5.csv")})
    print(table.to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--freeze", action="store_true")
    parser.add_argument("--run", action="store_true")
    args = parser.parse_args()
    if args.freeze == args.run:
        raise SystemExit(__doc__)
    if args.freeze:
        record = write_freeze()
        print(f"frozen {len(record['files'])} files at {record['frozen_utc']}; commit {FREEZE_RECORD.name} before anything else")
    else:
        run()


if __name__ == "__main__":
    main()
