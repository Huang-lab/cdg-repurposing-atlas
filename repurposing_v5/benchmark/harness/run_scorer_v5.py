#!/usr/bin/env python3
"""Run the frozen scorer of version 4 (`score_v4.py`, which wraps the frozen version 3 scorer) on a table of model scores.

A model is a table (gene, intervention_id, score) for one track. This module writes it with the scope file that the scorer reads, then runs the scorer unchanged as a
subprocess, with the draws and the seed of protocol section 7 unless told otherwise, and returns the summary.
The popularity baseline of the scorer is built from the training labels (development and block B), as for the earlier blocks.
Nothing in this module opens block C or block D: the caller names the label file to score.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v5" / "benchmark" / "stack_v5"))
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared"))
import stack_v5 as stack  # noqa: E402
from io_v5 import write_csv  # noqa: E402

SCORER = REPO / "repurposing_v4" / "benchmark" / "harness" / "score_v4.py"
PYTHON = REPO / "repurposing_v5" / ".venv" / "bin" / "python"
SEED = 20261130
DRAWS = 10000


def run_scorer(track: str, label: str, scores: pd.DataFrame, truth_paths: list[Path], work: Path, nboot: int = DRAWS, nperm: int = DRAWS, seed: int = SEED,
               pop_truth: tuple[Path, ...] = stack.TRAINING_TRUTH) -> dict:
    """Score a table of model scores against label files with the frozen scorer; the files are written under `work` and the summary is returned."""
    folder = work / label
    folder.mkdir(parents=True, exist_ok=True)
    write_csv(folder / "scores_long.csv.gz", scores)
    scope = stack.write_scope(folder, track)
    out = folder / "result"
    command = [str(PYTHON), "-I", str(SCORER), "--scores", str(folder / "scores_long.csv.gz"), "--scope", str(scope),
               "--truth", *[str(p) for p in truth_paths], "--pop-truth", *[str(p) for p in pop_truth], "--out", str(out), "--label", label,
               "--nboot", str(nboot), "--nperm", str(nperm), "--seed", str(seed)]
    done = subprocess.run(command, cwd=REPO, capture_output=True, text=True)
    if done.returncode != 0:
        raise RuntimeError(f"the scorer failed for {label}: {done.stderr[-600:]}")
    return json.loads(Path(f"{out}_summary.json").read_text(encoding="utf-8"))


def headline(summary: dict) -> dict:
    """The numbers that the model table shows."""
    skill = summary.get("skill", {})
    topk = skill.get("topk", {})
    covered = summary["coverage"]["positives_covered"]
    gate = summary.get("gate", {})
    return {"covered": covered, "top10_hits": round(topk.get("10", {}).get("recall", 0.0) * covered) if topk else 0, "mpr": skill.get("mpr"), "mrr": skill.get("mrr"),
            "verdict": gate.get("verdict")}
