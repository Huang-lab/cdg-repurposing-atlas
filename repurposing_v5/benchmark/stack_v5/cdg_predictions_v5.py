#!/usr/bin/env python3
"""The predicted leads of the frozen ranker for the 198 CDG genes: what the model that block D tests would show before the evidence and the safety layers.

For each track and each CDG gene this lists every library parent that a positive rule reaches, with the K1 score, the rule that gave it, the record of that rule, and
whether any rule that reaches it is above the bar (tested, record at least 1 in 20). Items that a negative rule reaches are listed apart and are never predicted leads.
The transporter donor-loading candidates of `methods/donor_augmentation_v5` are added as their own rule: they are shown in the main list although no record backs them,
because the class has helped patients with two CDGs.
Gene symbols are never written here: the genes come from the CDG gene table of version 3 and the engines.
CDG genes are not training genes, so every training cluster counts in their records.

Output: `cdg_predictions_v5.csv` next to this script (one row per gene, track and parent), deterministic.
usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/stack_v5/cdg_predictions_v5.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared"))
import stack_v5 as stack  # noqa: E402
from io_v5 import write_csv  # noqa: E402

CDG_GENES = REPO / "repurposing_v3" / "shared" / "cdg_gene_universe_v2.csv"
DONOR_PAIRS = REPO / "repurposing_v5" / "methods" / "donor_augmentation_v5" / "donor_pairs_v5.csv"
COLUMNS = ["gene", "track", "parent", "therapeutic_id", "name", "k1_score", "best_rule", "best_record", "best_rule_tested", "above_the_bar", "rules_that_fire",
           "rules_above_the_bar", "negative_rule", "donor_loading"]


def representative(library: pd.DataFrame, parent: dict[str, str]) -> dict[str, tuple[str, str]]:
    """For every parent, the form with the shortest name and then the lowest identifier, and its name."""
    forms: dict[str, list[tuple[int, str, str]]] = {}
    for tid, name in zip(library["therapeutic_id"], library["name"]):
        forms.setdefault(parent[tid], []).append((len(name), tid, name))
    return {p: (min(f)[1], min(f)[2]) for p, f in forms.items()}


def predictions_for_track(track: str, genes: list[str]) -> pd.DataFrame:
    ranker = stack.Ranker(track)
    library = pd.read_csv(stack.LIBRARY[track], dtype=str).fillna("")
    rep = representative(library, ranker.library.parent)
    rows = []
    for gene in genes:
        sub = ranker._by_gene.get(gene)
        if sub is None or sub.empty:
            continue
        rec = ranker.records_for(gene)
        scores = ranker.rank_gene(gene)
        per_parent: dict[str, dict] = {}
        for rule, parent, strength in zip(sub["rule"], sub["parent"], sub["score"]):
            entry = per_parent.setdefault(parent, {"rules": [], "negative": []})
            (entry["negative"] if ranker.table.rules[rule]["sign"] < 0 else entry["rules"]).append(rule)
        for parent, entry in sorted(per_parent.items()):
            positive = entry["rules"]
            above = [r for r in positive if stack.above_the_bar(rec[r])]
            best = max(positive, key=lambda r: (rec[r]["p"], r)) if positive else ""
            tid, name = rep.get(parent, (parent, parent))
            rows.append({
                "gene": gene, "track": track, "parent": parent, "therapeutic_id": tid, "name": name,
                "k1_score": round(scores[parent], 10) if parent in scores else 0.0,
                "best_rule": best, "best_record": round(rec[best]["p"], 6) if best else "", "best_rule_tested": bool(best and rec[best]["tested"]),
                "above_the_bar": bool(above), "rules_that_fire": ";".join(sorted(positive)), "rules_above_the_bar": ";".join(sorted(above)),
                "negative_rule": ";".join(sorted(set(entry["negative"]))), "donor_loading": False,
            })
    return pd.DataFrame(rows, columns=COLUMNS)


def donor_rows(genes: set[str]) -> pd.DataFrame:
    """The transporter donor-loading candidates that are shown in the main list (the same row for each library that holds the sugar is collapsed)."""
    pairs = pd.read_csv(DONOR_PAIRS, dtype=str).fillna("")
    shown = pairs[(pairs["shown_in_main_list"] == "True") & pairs["gene"].isin(genes)]
    rows = []
    for (gene, library, tid, name), _group in shown.groupby(["gene", "library", "therapeutic_id", "precursor"]):
        track = "drug" if library == "drug" else "nutrient"
        rows.append({"gene": gene, "track": track, "parent": tid, "therapeutic_id": tid, "name": name, "k1_score": 0.0, "best_rule": "DONOR_LOADING_TRANSPORTER",
                     "best_record": "", "best_rule_tested": False, "above_the_bar": True, "rules_that_fire": "DONOR_LOADING_TRANSPORTER",
                     "rules_above_the_bar": "DONOR_LOADING_TRANSPORTER", "negative_rule": "", "donor_loading": True})
    return pd.DataFrame(rows, columns=COLUMNS)


def build() -> pd.DataFrame:
    genes = sorted(set(pd.read_csv(CDG_GENES, dtype=str)["gene"]))
    frames = [predictions_for_track(track, genes) for track in ("drug", "nutrient")] + [donor_rows(set(genes))]
    frame = pd.concat(frames, ignore_index=True)
    return frame.sort_values(["gene", "track", "k1_score", "name"], ascending=[True, True, False, True]).reset_index(drop=True)


def main() -> None:
    frame = build()
    write_csv(HERE / "cdg_predictions_v5.csv", frame)
    lead = frame[frame["above_the_bar"] & (frame["negative_rule"] == "")]
    print(f"{len(frame)} rows; above the bar and without a negative rule: {len(lead)} rows on {lead['gene'].nunique()} genes")
    print(lead.groupby("track")["gene"].nunique().to_dict(), "genes with a predicted lead per track")


if __name__ == "__main__":
    main()
