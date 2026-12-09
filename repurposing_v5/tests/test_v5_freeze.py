"""The freeze and the one-shot scoring runner: the record is written once, a change is seen, the run refuses to repeat, and the registered test is the one of the protocol.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
sys.path.insert(0, str(V5 / "benchmark"))
import freeze_and_score_sealed_D as F  # noqa: E402


def summary(verdict: str, covered: int = 30, shuffle_p: float = 0.001, pop_p: float = 0.01, secondary_p: float = 0.01) -> dict:
    return {"gate": {"verdict": verdict}, "coverage": {"positives_covered": covered}, "skill": {"gene_shuffle": {"p": shuffle_p}},
            "baselines": {"popularity": {"p_better": pop_p}}, "secondary": {"popularity": {"mrr": {"p_better": secondary_p}}}}


def test_the_registered_test_is_the_one_of_the_protocol():
    assert F.registered_test(summary("validated"))["passed"]
    assert F.registered_test(summary("validated on the secondary endpoint (MRR against popularity)", pop_p=0.9))["passed"], "the secondary endpoint rests on its own p value"
    assert not F.registered_test(summary("validated on the secondary endpoint (MRR against popularity)", secondary_p=0.03))["passed"]
    assert not F.registered_test(summary("partly validated"))["passed"] and not F.registered_test(summary("not validated"))["passed"]
    assert not F.registered_test(summary("validated", covered=19))["passed"], "at least 20 pairs must be covered"
    assert not F.registered_test(summary("validated", shuffle_p=0.005))["passed"], "the gene-shuffle p must be below 0.005"
    assert not F.registered_test(summary("validated", pop_p=0.025))["passed"], "the popularity comparison must be below 0.025"
    assert "covered" in " ".join(F.registered_test(summary("validated", covered=3))["reasons"])
    assert (F.power_class(40, 25), F.power_class(40, 24), F.power_class(20, 3), F.power_class(19, 30)) == ("confirmatory", "low power", "low power", "inconclusive (power)")


def tiny_repo(tmp_path: Path, monkeypatch) -> Path:
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path))      # the writers of version 5 write only in the package or the work folder
    for name, text in (("a.txt", "one"), ("b.txt", "two"), ("PROTOCOL_V5.md", "protocol")):
        (tmp_path / name).write_text(text, encoding="utf-8")
    monkeypatch.setattr(F, "REQUIRED", ("a.txt", "b.txt", "repurposing_v5/benchmark/PROTOCOL_V5.md"))
    monkeypatch.setattr(F, "OPTIONAL_FOLDERS", ())
    monkeypatch.setattr(F, "OPTIONAL_FILES", ())
    (tmp_path / "repurposing_v5" / "benchmark").mkdir(parents=True)
    (tmp_path / "repurposing_v5" / "benchmark" / "PROTOCOL_V5.md").write_text("protocol", encoding="utf-8")
    return tmp_path


def test_the_freeze_is_written_once_and_a_change_is_seen(tmp_path, monkeypatch):
    repo = tiny_repo(tmp_path, monkeypatch)
    record_path = repo / "frozen.json"
    record = F.write_freeze(record_path, repo, head="abc123")
    assert set(record["files"]) == {"a.txt", "b.txt", "repurposing_v5/benchmark/PROTOCOL_V5.md"} and record["git_head_before_the_freeze_commit"] == "abc123"
    assert record["frozen_utc"].endswith("Z") and record["seed"] == 20261130 and record["draws"] == 10000 and record["ddiem_pin"]["git_blob_sha1"].startswith("bf71d119")
    assert set(record["models"]) == {"drug", "nutrient"} and len(record["models"]["drug"]) == 12 and len(record["models"]["nutrient"]) == 8
    with pytest.raises(FileExistsError):
        F.write_freeze(record_path, repo, head="abc123")
    assert F.verify_freeze(record_path, repo) == []
    (repo / "a.txt").write_text("changed", encoding="utf-8")
    (repo / "b.txt").unlink()
    assert F.verify_freeze(record_path, repo) == ["changed: a.txt", "missing: b.txt"]


def test_the_freeze_needs_every_required_file_and_names_the_real_inputs():
    paths = F.artifact_paths()
    assert len(paths) > 60 and len(paths) == len(set(paths))
    for needle in ("repurposing_v5/benchmark/PROTOCOL_V5.md", "repurposing_v5/benchmark/stack_v5/rules_v5.json", "repurposing_v5/benchmark/stack_v5/registered_models_v5.py",
                   "repurposing_v5/atlas_v5/ordering_v5.py", "repurposing_v4/shared/SEALED_C_HASHES.txt", "repurposing_v5/methods/metabolic_drug_v5/scores_long.csv.gz", "repurposing_v5/benchmark/freeze_and_score_sealed_D.py"):
        assert needle in paths, needle
    assert not any("__pycache__" in p or p.endswith("run_summary.json") for p in paths)
    needles = ("/sealed_d/", "truth_v5_sealed_d", "sealed_d_hashes", "block_d_report", "/block_d/")
    record = REPO / "repurposing_v5" / "benchmark" / "PROTOCOL_FROZEN_V5.json"
    if record.exists():   # the record of the freeze names no block D file, at any stage
        recorded = json.loads(record.read_text(encoding="utf-8"))["files"]
        assert recorded and not any(n in p.lower() for p in recorded for n in needles), "block D does not exist at the freeze (the record)"
    if not (REPO / "repurposing_v5" / "benchmark" / "results" / "BLOCK_D_SCORED_V5.json").exists():   # after the run the live folders hold block D, and a second freeze is refused by the marker
        assert not any(n in p.lower() for p in paths for n in needles), "block D does not exist at the freeze"
    with pytest.raises(FileNotFoundError):
        F.REQUIRED = F.REQUIRED + ("repurposing_v5/does_not_exist.txt",)
        try:
            F.artifact_paths()
        finally:
            F.REQUIRED = F.REQUIRED[:-1]


SOFT_AFTER_THE_FREEZE = (   # how the public tables are written, the evidence layer and the safety layer: no registered model reads them
    "repurposing_v5/atlas_v5/build_atlas_v5.py", "repurposing_v5/atlas_v5/TABLES_SPEC_V5.md", "repurposing_v5/evidence/", "repurposing_v5/shared/safety_v5/",
    "repurposing_v5/atlas_v5/groups_v5.py")   # groups_v5.py joined this list on 1 Dec 2026 with the approval of the owner (entry 7 of the log): the rule for a pair with benefit and harm


def test_a_frozen_file_changes_after_the_freeze_only_if_it_is_a_presentation_or_evidence_file_and_the_log_names_it():
    """Everything that defines a model, a score, a label, a rule, an engine output, a group, an order or the test is as the freeze recorded it; the other files may change with an entry in the log."""
    record = json.loads((REPO / "repurposing_v5" / "benchmark" / "PROTOCOL_FROZEN_V5.json").read_text(encoding="utf-8"))["files"]
    log = (REPO / "repurposing_v5" / "benchmark" / "POST_FREEZE_LOG_V5.md").read_text(encoding="utf-8")
    changed = sorted(p for p, digest in record.items() if not (REPO / p).is_file() or F.sha256_file(REPO / p) != digest)
    for path in changed:
        assert path.startswith(SOFT_AFTER_THE_FREEZE), f"{path} defines a model, a score, a group, an order or the test and may not change after the freeze"
        assert path in log, f"{path} changed after the freeze and POST_FREEZE_LOG_V5.md does not name it"
    for path in ("repurposing_v5/atlas_v5/ordering_v5.py", "repurposing_v5/benchmark/PROTOCOL_V5.md", "repurposing_v5/benchmark/stack_v5/rules_v5.json",
                 "repurposing_v5/benchmark/stack_v5/stack_v5.py", "repurposing_v5/benchmark/freeze_and_score_sealed_D.py", "repurposing_v5/benchmark/stack_v5/cdg_predictions_v5.csv"):
        assert path in record and path not in changed, path
    assert "\u2014" not in log, "no em dash"


def test_the_run_refuses_without_a_record_after_a_change_in_a_dirty_tree_and_a_second_time(tmp_path, monkeypatch):
    repo = tiny_repo(tmp_path, monkeypatch)
    record_path, marker = repo / "frozen.json", repo / "marker.json"
    with pytest.raises(SystemExit, match="no freeze record"):
        F.run(repo, record_path, marker, repo / "results", check_clean=False)
    F.write_freeze(record_path, repo, head="abc123")
    monkeypatch.setattr(F.registered, "model_ids", F.registered.model_ids)
    (repo / "a.txt").write_text("changed", encoding="utf-8")
    with pytest.raises(SystemExit, match="differ from the freeze record"):
        F.run(repo, record_path, marker, repo / "results", check_clean=False)
    (repo / "a.txt").write_text("one", encoding="utf-8")
    monkeypatch.setattr(F, "working_tree_is_clean", lambda _repo=repo: False)
    with pytest.raises(SystemExit, match="not clean"):
        F.run(repo, record_path, marker, repo / "results")
    marker.write_text("{}", encoding="utf-8")
    with pytest.raises(SystemExit, match="never scored again"):
        F.run(repo, record_path, marker, repo / "results", check_clean=False)


def test_a_builder_that_stops_is_recorded_as_the_result_and_the_run_does_not_score(tmp_path, monkeypatch):
    repo = tiny_repo(tmp_path, monkeypatch)
    record_path, marker = repo / "frozen.json", repo / "marker.json"
    F.write_freeze(record_path, repo, head="abc123")
    with pytest.raises(SystemExit, match="could not be built"):
        F.run(repo, record_path, marker, repo / "results", check_clean=False, builder_command=[sys.executable, "-c", "import sys; print('structure check: too few diseases'); sys.exit(3)"],
              block_d_file=repo / "no_such_block_d.csv")
    recorded = json.loads(marker.read_text(encoding="utf-8"))
    assert recorded["result"] == "block D could not be built" and recorded["builder_exit_code"] == 3 and "too few diseases" in recorded["builder_output_tail"]
    assert not (repo / "results").exists(), "nothing was scored"
    with pytest.raises(SystemExit, match="never scored again"):
        F.run(repo, record_path, marker, repo / "results", check_clean=False)


def test_a_full_run_on_a_stand_in_block_scores_the_registered_models_once(tmp_path, monkeypatch):
    """A stand-in for block D (a slice of the development labels) and for block C (a slice of block B), small draws and two models: the path of the real run."""
    if not F.scorer.PYTHON.is_file():
        # A fresh checkout has no environment folder in the package: it is not kept in the repository, and a runner installs the pinned packages into its own interpreter.
        # The scorer is a frozen file and names that folder, so the test points it at the interpreter that is running the tests, which holds the same pinned packages.
        monkeypatch.setattr(F.scorer, "PYTHON", Path(sys.executable))
    repo = tiny_repo(tmp_path, monkeypatch)
    record_path, marker = repo / "frozen.json", repo / "marker.json"
    F.write_freeze(record_path, repo, head="abc123")
    truth_dir = REPO / "repurposing_v4" / "benchmark" / "truth_v4"
    stand_in_d = tmp_path / "stand_in_D.csv"
    pd.read_csv(truth_dir / "truth_v4_dev.csv", dtype=str).head(260).to_csv(stand_in_d, index=False)
    stand_in_c = tmp_path / "stand_in_C.csv"
    pd.read_csv(truth_dir / "truth_v4_v3B_regression.csv", dtype=str).head(160).to_csv(stand_in_c, index=False)
    F.run(repo, record_path, marker, tmp_path / "results", check_clean=False, builder_command=[sys.executable, "-c", "pass"], draws=20,
          block_d_file=stand_in_d, block_c_file=stand_in_c, only=("P1", "P2"))
    recorded = json.loads(marker.read_text(encoding="utf-8"))
    assert recorded["result"] == "scored" and recorded["rows"] == 2 * 2 + 2
    table = pd.read_csv(tmp_path / "results" / "model_scorecard_blocks_C_D_v5.csv")
    assert sorted(set(zip(table["track"], table["block"], table["model"]))) == [("drug", "C", "P1"), ("drug", "C", "P2"), ("drug", "D", "P1"), ("drug", "D", "P2"),
                                                                              ("nutrient", "D", "P1"), ("nutrient", "D", "P2")]
    assert table.loc[table["model"] == "P1", "registered_test_passed"].notna().all() and (table["covered"] > 0).all()
    with pytest.raises(SystemExit, match="never scored again"):
        F.run(repo, record_path, marker, tmp_path / "results", check_clean=False, builder_command=[sys.executable, "-c", "pass"], block_d_file=stand_in_d, block_c_file=stand_in_c)
