"""The release builder: the track record of a rule with the blind block next to the training one, built only after the one-shot run.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(V5 / "benchmark"))
sys.path.insert(0, str(V5 / "benchmark" / "stack_v5"))
import build_release_v5 as R  # noqa: E402
import stack_v5 as S  # noqa: E402

TRUTH = V5.parent / "repurposing_v4" / "benchmark" / "truth_v4"


def test_the_sentence_says_what_limits_the_number():
    row = {"pairs_training": 40, "hits_training": 10, "low_training": 0.14, "high_training": 0.41, "pairs_blind": 0, "hits_blind": 0, "low_blind": 0.0, "high_blind": 1.0}
    text = R.sentence(row)
    assert "10 of 40 leads found by this rule were a known treatment (25 percent, 95 percent interval 14 to 41)" in text
    assert "not the chance that this lead works in CDG" in text and "never seen" not in text
    row.update({"pairs_blind": 20, "hits_blind": 3, "low_blind": 0.05, "high_blind": 0.36})
    assert "On diseases that the method had never seen, 3 of 20 leads were a known treatment (15 percent, 95 percent interval 5 to 36)" in R.sentence(row)
    assert "no record" in R.sentence({**row, "pairs_training": 0, "hits_training": 0})
    assert "—" not in R.sentence(row)
    single = R.sentence({**row, "pairs_training": 1, "hits_training": 0, "pairs_blind": 1, "hits_blind": 0, "low_blind": 0.0, "high_blind": 0.79})
    assert "0 of 1 lead found by this rule was a known treatment" in single and "0 of 1 lead was a known treatment" in single, "one lead takes the singular"
    assert "1 leads" not in single and "1 lead were" not in single


@pytest.mark.parametrize("track", ["drug", "nutrient"])
def test_the_track_record_counts_each_block_with_the_definition_of_the_ranker(track, tmp_path):
    stand_in_blind = tmp_path / "stand_in_blind.csv"
    pd.read_csv(TRUTH / "truth_v4_v3B_regression.csv", dtype=str).to_csv(stand_in_blind, index=False)
    everything = (*S.TRAINING_TRUTH, stand_in_blind)
    frame = R.track_record(track, (stand_in_blind,), everything)
    ranker = S.Ranker(track)
    assert list(frame.columns) == R.COLUMNS and list(frame["rule"]) == ranker.table.positive_rules(track)
    records = S.records(ranker.counts, ranker.table, track)
    for _, row in frame.iterrows():
        n, h, _k = ranker.counts.totals(row["rule"])
        assert (row["pairs_training"], row["hits_training"]) == (n, h) and abs(row["record_frozen"] - round(records[row["rule"]]["p"], 4)) < 1e-9
        assert row["pairs_blind"] <= row["pairs_training"] and row["pairs_all"] >= row["pairs_training"], row["rule"]
    assert (frame["sentence"].str.len() > 40).all()
    with_pairs = frame[frame["pairs_training"] > 0]
    assert with_pairs["sentence"].str.contains("not the chance that this lead works in CDG").all()
    assert frame[frame["pairs_training"] == 0]["sentence"].str.contains("no record").all()


def test_the_release_is_built_only_after_the_one_shot_run(monkeypatch, tmp_path):
    monkeypatch.setattr(R, "MARKER", tmp_path / "no_marker.json")
    with pytest.raises(SystemExit, match="one-shot run has not happened"):
        R.main()
