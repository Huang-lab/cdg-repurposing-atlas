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

import pandas as pd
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


@pytest.fixture(scope="session")
def engine_outputs(tmp_path_factory) -> dict[str, Path]:
    """Each engine run once, under hash seed 1, into a work folder shared by the regression tests of this file."""
    work = tmp_path_factory.mktemp("engines_work")
    outs = {}
    for engine in ENGINES:
        outs[engine] = work / f"{engine}_1"
        run_engine(engine, outs[engine], "1", work)
    outs["_work"] = work
    return outs


def pairs(folder: Path) -> dict[tuple[str, str], tuple[float, str]]:
    frame = pd.read_csv(folder / "scores_long.csv.gz", dtype={"gene": str, "intervention_id": str, "layer": str})
    return {(g, i): (s, ly) for g, i, s, ly in zip(frame["gene"], frame["intervention_id"], frame["score"], frame["layer"])}


def library_id(name: str) -> str:
    lib = pd.read_csv(V4 / "shared" / "library_v4" / "L_drug_approved_v4.csv", dtype=str).fillna("")
    sub = lib[lib["name"].str.upper() == name.upper()]
    assert len(sub) >= 1, name
    return sub.iloc[0]["therapeutic_id"]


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
def test_engine_output_does_not_depend_on_the_hash_seed(engine, engine_outputs):
    """Known defect 22 of version 4: a search that iterates sets gives other scores and other wording under another seed."""
    work = engine_outputs["_work"]
    other = work / f"{engine}_29"
    run_engine(engine, other, "29", work)
    for name in OUTPUT_FILES:
        assert (engine_outputs[engine] / name).read_bytes() == (other / name).read_bytes(), f"{engine}: {name} depends on the hash seed"


# ---- Fault 25: the activator test matched antagonists (engine_common_v5 and both engines that used it) ----

def test_an_antagonist_is_not_read_as_an_activator():
    sys.path.insert(0, str(V5 / "methods"))
    import engine_common_v5 as common
    for antagonist in ("ANTAGONIST", "ANTAGONIST;BINDING AGENT", "INVERSE AGONIST", "ANTAGONIST;INVERSE AGONIST", "", "BINDING AGENT"):
        assert not common.is_activator_assay(antagonist), antagonist
    for activator in ("AGONIST", "PARTIAL AGONIST", "AGONIST;BINDING AGENT", "ACTIVATOR", "OPENER", "POSITIVE ALLOSTERIC MODULATOR"):
        assert common.is_activator_assay(activator), activator
    assert common.is_inhibitor_assay("ANTAGONIST;BINDING AGENT") and common.is_inhibitor_assay("INHIBITOR") and not common.is_inhibitor_assay("AGONIST")
    assert common.action_tokens(" A ; B;;") == ["A", "B"]


def test_a_bioactivity_antagonist_is_no_longer_dropped_from_the_target_engine(engine_outputs):
    """Bazedoxifene is an antagonist in the bioactivity records of several kinases; version 4 read it as an activator and left it out of the signed cascade rule."""
    drug = library_id("BAZEDOXIFENE")
    frozen = pairs(V4 / "methods" / "target_chaperone_v4")
    now = pairs(engine_outputs["target_chaperone"])
    assert ("ABL1", drug) not in frozen and ("ABL1", drug) in now
    assert now[("ABL1", drug)][1] == "T3_signed_downstream_cascade"


def test_an_engine_refuses_to_write_outside_the_package_or_its_work_folder(tmp_path):
    elsewhere = tmp_path / "not_the_work_folder"
    env = {**os.environ, "CDG_V5_WORK": str(tmp_path / "work")}
    done = subprocess.run([sys.executable, "-s", str(script("target_chaperone")), "--out", str(elsewhere)], env=env, capture_output=True, text=True, cwd=REPO)
    assert done.returncode != 0 and "PermissionError" in done.stderr and not elsewhere.exists()
