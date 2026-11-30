#!/usr/bin/env python3
"""The track record of every rule, after the blocks were scored: the table that readers see (protocol sections 4.4, 4.6 and 10).

For each rule of each track this counts, with the definition of `stack_v5.RuleCounts` (a pair is a gene and a ChEMBL parent, scored with a positive score, on a gene that
has a labelled item of the track; a true treatment is a `positive_strict` or `positive_weak` label):
- the diseases used to build the method (the development and block B labels): the record that the frozen model uses;
- the diseases never seen (block D, scored once, blind);
- all blocks together (development, block B, block C and block D), which is the record updated with every label and is printed beside the frozen one.
The sentence of a rule says: "for other genetic diseases with a known treatment, n of N leads found by this rule were a known treatment (x percent, 95 percent interval a
to b); this is the rule's past record, not the chance that this lead works in CDG", with a second sentence for the diseases never seen when block D has pairs of the rule.
This module may read block C and block D (protocol section 2) and only after the marker of the one-shot run exists. It never changes a frozen model or a list order.

usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/build_release_v5.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V5 = HERE.parent
sys.path.insert(0, str(V5 / "shared"))
sys.path.insert(0, str(HERE / "stack_v5"))
import paths_v5  # noqa: E402
import stack_v5 as stack  # noqa: E402
from io_v5 import write_csv  # noqa: E402

MARKER = HERE / "results" / "BLOCK_D_SCORED_V5.json"
BLOCK_D_FILE = paths_v5.SEALED_D_DIR / "truth_v5_sealed_D.csv"
OUT = HERE / "results" / "rule_track_record_v5.csv"
COLUMNS = ["track", "rule", "family", "tested", "pairs_training", "hits_training", "rate_training", "low_training", "high_training", "record_frozen",
           "pairs_blind", "hits_blind", "rate_blind", "low_blind", "high_blind", "pairs_all", "hits_all", "record_all", "sentence"]


def _percent(value: float) -> str:
    return f"{100 * value:.0f}"


def _lead(n: int) -> tuple[str, str]:
    """The noun and the verb for a count of leads: "1 lead ... was", "20 leads ... were"."""
    return ("lead", "was") if n == 1 else ("leads", "were")


def sentence(row: dict) -> str:
    """The plain-English sentence of a rule, with its limit."""
    n, h = int(row["pairs_training"]), int(row["hits_training"])
    if n == 0:
        return "This rule listed no lead on the genes of the labels used to build the method, so it has no record; its place rests on the record of its family."
    noun, verb = _lead(n)
    text = (f"For other genetic diseases with a known treatment, {h} of {n} {noun} found by this rule {verb} a known treatment "
            f"({_percent(h / n)} percent, 95 percent interval {_percent(row['low_training'])} to {_percent(row['high_training'])}); "
            "this is the rule's past record, not the chance that this lead works in CDG.")
    nb = int(row["pairs_blind"])
    if nb:
        noun_b, verb_b = _lead(nb)
        text += (f" On diseases that the method had never seen, {int(row['hits_blind'])} of {nb} {noun_b} {verb_b} a known treatment "
                 f"({_percent(int(row['hits_blind']) / nb)} percent, 95 percent interval {_percent(row['low_blind'])} to {_percent(row['high_blind'])}).")
    return text


def counts_for(track: str, label_paths: tuple[Path, ...], ranker: stack.Ranker) -> stack.RuleCounts:
    """Rule counts on a set of label files, opened here because the release is built after the blocks were scored."""
    labels = stack.TrainingLabels(track, ranker.library, paths=label_paths, allow_sealed=True)
    return stack.RuleCounts(ranker.pairs, labels)


def track_record(track: str, blind_paths: tuple[Path, ...], all_paths: tuple[Path, ...]) -> pd.DataFrame:
    ranker = stack.Ranker(track)
    table = ranker.table
    training = stack.records(ranker.counts, table, track)
    blind = counts_for(track, blind_paths, ranker)
    everything = counts_for(track, all_paths, ranker)
    updated = stack.records(everything, table, track)
    rows = []
    for rule in table.positive_rules(track):
        n, h, _ = ranker.counts.totals(rule)
        nb, hb, _ = blind.totals(rule)
        na, ha, _ = everything.totals(rule)
        low, high = stack.wilson(h, n)
        low_b, high_b = stack.wilson(hb, nb)
        row = {"track": track, "rule": rule, "family": table.family(rule), "tested": training[rule]["tested"], "pairs_training": n, "hits_training": h,
               "rate_training": round(h / n, 4) if n else "", "low_training": round(low, 4), "high_training": round(high, 4), "record_frozen": round(training[rule]["p"], 4),
               "pairs_blind": nb, "hits_blind": hb, "rate_blind": round(hb / nb, 4) if nb else "", "low_blind": round(low_b, 4), "high_blind": round(high_b, 4),
               "pairs_all": na, "hits_all": ha, "record_all": round(updated[rule]["p"], 4)}
        row["sentence"] = sentence(row)
        rows.append(row)
    return pd.DataFrame(rows, columns=COLUMNS)


def build(blind_paths: tuple[Path, ...] | None = None, all_paths: tuple[Path, ...] | None = None) -> pd.DataFrame:
    block_d = (BLOCK_D_FILE,) if blind_paths is None else blind_paths
    everything = (*stack.TRAINING_TRUTH, paths_v5.SEALED_C, BLOCK_D_FILE) if all_paths is None else all_paths
    return pd.concat([track_record(track, block_d, everything) for track in ("drug", "nutrient")], ignore_index=True)


def main() -> None:
    if not MARKER.exists():
        raise SystemExit("the one-shot run has not happened: the release is built after block D was scored")
    frame = build()
    write_csv(OUT, frame)
    print(f"wrote {OUT.name}: {len(frame)} rules")


if __name__ == "__main__":
    main()
