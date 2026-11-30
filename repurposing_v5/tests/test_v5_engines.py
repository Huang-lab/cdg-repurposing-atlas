"""The version 5 engines: they reproduce version 4, they do not depend on the hash seed, and each documented fault has a regression test.

Each engine is run as a subprocess into a work folder (`--out`), under a pinned hash seed without `-I` (which ignores the seed).
Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
V4 = REPO / "repurposing_v4"
ENGINES = {
    "metabolic_drug": ("metabolic_drug_v4", "metabolic_drug_v5"),
    "target_chaperone": ("target_chaperone_v4", "target_chaperone_v5"),
    "suppressor": ("suppressor_drug_v4", "suppressor_drug_v5"),
}
OUTPUT_FILES = ("scores_long.csv.gz", "cdg198_hits.csv", "universe_genes.txt", "scope.json")


def script(engine: str) -> Path:
    folder = ENGINES[engine][1]
    return V5 / "methods" / folder / f"run_{folder}.py"


def run_engine(engine: str, out: Path, seed: str, work: Path) -> None:
    env = {**os.environ, "PYTHONHASHSEED": seed, "CDG_V5_WORK": str(work)}
    done = subprocess.run([sys.executable, "-s", str(script(engine)), "--out", str(out)], env=env, capture_output=True, text=True, cwd=REPO)
    assert done.returncode == 0, done.stderr[-800:]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_the_reproduction_record_is_tied_to_the_frozen_version_4_files():
    record = json.loads((V5 / "methods" / "REPRODUCTION_V5.json").read_text(encoding="utf-8"))
    for engine, (v4_folder, _) in ENGINES.items():
        frozen = record["engines"][engine]["v4_frozen"]
        assert frozen["scores_sha256"] == sha(V4 / "methods" / v4_folder / "scores_long.csv.gz"), engine
        assert frozen["hits_sha256"] == sha(V4 / "methods" / v4_folder / "cdg198_hits.csv"), engine
    metabolic = record["engines"]["metabolic_drug"]
    assert metabolic["v5_copy_with_sorted_iteration"]["scores_sha256"] == metabolic["v4_frozen"]["scores_sha256"]
    assert metabolic["v5_copy_before_sorting"]["scores_sha256"] != metabolic["v4_frozen"]["scores_sha256"]
    assert metabolic["v5_copy_before_sorting"]["pairs_whose_score_differs_from_frozen"] == 35
    for engine in ("target_chaperone", "suppressor"):
        assert record["engines"][engine]["v5_copy"] == record["engines"][engine]["v4_frozen"], engine


@pytest.mark.parametrize("engine", sorted(ENGINES))
def test_engine_output_does_not_depend_on_the_hash_seed(engine, tmp_path):
    """Known defect 22 of version 4: a search that iterates sets gives other scores and other wording under another seed."""
    work = tmp_path / "work"
    outs = []
    for seed in ("1", "29"):
        out = work / f"{engine}_{seed}"
        run_engine(engine, out, seed, work)
        outs.append(out)
    for name in OUTPUT_FILES:
        assert (outs[0] / name).read_bytes() == (outs[1] / name).read_bytes(), f"{engine}: {name} depends on the hash seed"


def test_an_engine_refuses_to_write_outside_the_package_or_its_work_folder(tmp_path):
    elsewhere = tmp_path / "not_the_work_folder"
    env = {**os.environ, "CDG_V5_WORK": str(tmp_path / "work")}
    done = subprocess.run([sys.executable, "-s", str(script("target_chaperone")), "--out", str(elsewhere)], env=env, capture_output=True, text=True, cwd=REPO)
    assert done.returncode != 0 and "PermissionError" in done.stderr and not elsewhere.exists()
