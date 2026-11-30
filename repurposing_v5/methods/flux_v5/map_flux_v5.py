#!/usr/bin/env python3
"""The stored version 3 flux scores, mapped to version 4 item identifiers and written as inputs for the rule table of version 5 (protocol section 4.2).

No solver is rerun: the two version 3 result files are read as they are stored, and only the item identifier changes (`v3_id_map_v5.py`).

`flux_bypass/` (library `L_nutr_clean_v4`)
  Source `repurposing_v3/methods/metabolic_v2/results/scores_long.csv.gz`: a flux balance screen of the extended Human-GEM, where the score of a gene and a
  nutrient is the mean restored fraction of the objectives that the knockout blocks (plus tie-breaks of 1e-5 for a true bypass and 1e-6 per rank of the uptake route).
  Output columns `gene, intervention_id, score, layer`; the maximum score is kept per gene and item as in `map_v3_nutrients_to_v4.py` and rounded to 6 decimals;
  the layer is `FB_full` when the score is at least 0.99 and `FB_partial` otherwise.
`flux_accumulation/` (library `L_drug_approved_v4`)
  Source `repurposing_v3/methods/accumulation_v2/results/scores_long.csv.gz`, the strict-rule file (the relaxed file is not used): approved drugs that inhibit a
  reaction upstream of a metabolite that piles up when the gene is lost; the layer is `FA_lever`.
  The score is the version 3 lever score (1000 times the benefit, 100 if tolerated, 10 over the number of steps, the phase and 1 over the number of model targets).
  The column `motivated_by_cdg_truth` is True when the lever uses a reaction that a row of `MOTIVATED_BY_TRUTH.csv` names and that row cites a CDG truth row (T01 to T33):
  the family lever of the gene-free uptake route of 1,5-anhydroglucitol, and its forced side reaction, were written for two curated CDG treatments.
  `hits.csv` of version 3 (the hits of the CDG genes) is used to check the result: every hit is a stored pair with the same score, its clinical stage tells which
  drugs are approved, and its caveat marks the same pairs as truth-motivated.

Each folder also holds `universe_genes.txt` and `scope.json` (the version 3 scope, with the library and the unlisted score as the version 3 scope has them) and
`run_summary.json` (rows in and out, drops by reason, the sha256 of the source, the equivalence report).
Run from the repository root: repurposing_v5/.venv/bin/python -I repurposing_v5/methods/flux_v5/map_flux_v5.py
The same inputs give the same bytes: there is no time stamp, and the files are written by `io_v5`.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "shared"))
import io_v5  # noqa: E402
import paths_v5  # noqa: E402
import v3_id_map_v5 as M  # noqa: E402

BYPASS_RESULTS = paths_v5.V3 / "methods" / "metabolic_v2" / "results"
ACCUMULATION_DIR = paths_v5.V3 / "methods" / "accumulation_v2"
ACCUMULATION_RESULTS = ACCUMULATION_DIR / "results"
FULL_THRESHOLD = 0.99
BYPASS_LIBRARY = "L_nutr_clean_v4"
ACCUMULATION_LIBRARY = "L_drug_approved_v4"
CDG_TRUTH_ID = re.compile(r"^T\d{2}\b")
REACTION_ID = re.compile(r"\bMCX_\w+")
COMMAND = "repurposing_v5/.venv/bin/python -I repurposing_v5/methods/flux_v5/map_flux_v5.py"


def build_flux_bypass(out_dir: Path) -> dict:
    source = BYPASS_RESULTS / "scores_long.csv.gz"
    frame = M.read_table(source)
    frame["score"] = pd.to_numeric(frame["score"])     # raises on a value that is not a number: nothing is dropped silently
    library = M.library_table(BYPASS_LIBRARY)
    projected, report = M.project(frame[["gene", "intervention_id", "score"]], set(library["therapeutic_id"]), M.v3_to_v4_map())
    merged = projected.groupby(["gene", "intervention_id"], as_index=False)["score"].max()
    merged["score"] = merged["score"].round(6)
    merged["layer"] = ["FB_full" if score >= FULL_THRESHOLD else "FB_partial" for score in merged["score"]]
    merged = merged.sort_values(["gene", "intervention_id"], kind="mergesort").reset_index(drop=True)
    io_v5.write_csv(out_dir / "scores_long.csv.gz", merged)
    genes = M.write_scope_files(
        out_dir, BYPASS_RESULTS, BYPASS_LIBRARY,
        "Flux balance bypass screen of version 3 (metabolic_v2) on Human-GEM v2.1.1 and the cdgx extension: stored scores projected onto L_nutr_clean_v4 by the column v3_ids of "
        "L_therapeutics_v4, no solver rerun. Score = mean restored fraction of the blocked objectives, with tie-breaks for a true bypass and the uptake route; layer FB_full when the "
        "score is at least 0.99, FB_partial otherwise. Scores only for genes with an objective blocked in the strict knockout; unlisted pairs are unscored (tied at the minimum).")
    summary = {
        "method": "flux_bypass_v5",
        "command": COMMAND,
        "source": M.describe_source(source, frame),
        "mapping": {"table": M.relative(M.THERAPEUTICS), "column": "v3_ids", "target_library": BYPASS_LIBRARY},
        **report,
        "rows_merged_by_maximum": int(report["rows_after_projection"] - len(merged)),
        "rows_out": int(len(merged)),
        "genes_out": int(merged["gene"].nunique()),
        "items_out": int(merged["intervention_id"].nunique()),
        "layers": {k: int(v) for k, v in merged["layer"].value_counts().sort_index().items()},
        "layer_rule": f"FB_full when score >= {FULL_THRESHOLD}, FB_partial otherwise",
        "equivalence_groups_reporting_only": M.equivalence_report(merged),
        "universe_genes": len(genes),
        "universe_genes_missing_from_gene_universe_v4": M.genes_missing_from_v4_universe(genes),
    }
    io_v5.write_json(out_dir / "run_summary.json", summary)
    return summary


def motivated_reaction_ids() -> set[str]:
    """Reaction identifiers named by the rows of `MOTIVATED_BY_TRUTH.csv` that cite a CDG truth row (an identifier T01 to T33)."""
    truth = M.read_table(ACCUMULATION_DIR / "MOTIVATED_BY_TRUTH.csv")
    ids: set[str] = set()
    for item, truth_ids in zip(truth["item"], truth["truth_ids"], strict=True):
        if CDG_TRUTH_ID.match(truth_ids):
            ids.update(REACTION_ID.findall(item))
    return ids


def check_against_hits(frame: pd.DataFrame, projected: pd.DataFrame) -> dict:
    """Compare the version 3 hits of the CDG genes with the strict scores, the library and the motivated flag (nothing here changes an output)."""
    hits = M.read_table(ACCUMULATION_RESULTS / "hits.csv")
    stored = {(g, i): float(s) for g, i, s in zip(frame["gene"], frame["intervention_id"], frame["score"], strict=True)}
    motivated = {(g, i) for g, i, flag in zip(frame["gene"], frame["intervention_id"], frame["motivated_by_cdg_truth"], strict=True) if flag}
    mapped = {(g, v3) for g, v3 in zip(projected["gene"], projected["v3_intervention_id"], strict=True)}
    in_scores = [(g, i) in stored for g, i in zip(hits["gene"], hits["intervention_id"], strict=True)]
    score_mismatch = [abs(float(v) - round(stored[(g, i)], 3)) > 1e-9 for g, i, v in zip(hits["gene"], hits["intervention_id"], hits["score_value"], strict=True) if (g, i) in stored]
    approved = [stage == "approved" for stage in hits["max_clinical_stage"]]
    kept = [(g, i) in mapped for g, i in zip(hits["gene"], hits["intervention_id"], strict=True)]
    caveat_flag = ["truth-motivated" in caveat for caveat in hits["caveats"]]
    flag = [(g, i) in motivated for g, i in zip(hits["gene"], hits["intervention_id"], strict=True)]
    return {
        "hits_rows": int(len(hits)),
        "hits_rows_that_are_stored_pairs": int(sum(in_scores)),
        "hits_rows_with_a_different_score": int(sum(score_mismatch)),
        "hits_rows_with_stage_approved": int(sum(approved)),
        "hits_rows_kept_in_the_approved_drug_library": int(sum(kept)),
        "hits_rows_where_approved_stage_differs_from_library_membership": int(sum(a != k for a, k in zip(approved, kept, strict=True))),
        "hits_rows_marked_truth_motivated_in_the_caveat": int(sum(caveat_flag)),
        "hits_rows_where_the_flag_differs_from_the_caveat": int(sum(a != b for a, b in zip(caveat_flag, flag, strict=True))),
    }


def build_flux_accumulation(out_dir: Path) -> dict:
    source = ACCUMULATION_RESULTS / "scores_long.csv.gz"
    frame = M.read_table(source)
    frame["score"] = pd.to_numeric(frame["score"])
    reactions = motivated_reaction_ids()
    frame["motivated_by_cdg_truth"] = [bool(reactions & set(levers.split(";"))) for levers in frame["lever_reactions"]]
    library = M.library_table(ACCUMULATION_LIBRARY)
    library_ids = set(library["therapeutic_id"])
    projected, report = M.project(frame[["gene", "intervention_id", "score", "motivated_by_cdg_truth"]], library_ids, M.v3_to_v4_map())
    merged = projected.groupby(["gene", "intervention_id"], as_index=False).agg(score=("score", "max"), motivated_by_cdg_truth=("motivated_by_cdg_truth", "max"))
    merged["score"] = merged["score"].round(6)
    merged["motivated_by_cdg_truth"] = merged["motivated_by_cdg_truth"].astype(bool)
    merged["layer"] = "FA_lever"
    merged = merged[["gene", "intervention_id", "score", "layer", "motivated_by_cdg_truth"]].sort_values(["gene", "intervention_id"], kind="mergesort").reset_index(drop=True)
    io_v5.write_csv(out_dir / "scores_long.csv.gz", merged)
    genes = M.write_scope_files(
        out_dir, ACCUMULATION_RESULTS, ACCUMULATION_LIBRARY,
        "Forced accumulation and inhibitor levers of version 3 (accumulation_v2, strict-rule file): stored scores projected onto L_drug_approved_v4 by the column v3_ids of "
        "L_therapeutics_v4, no solver rerun. Layer FA_lever; the score is the version 3 lever score (benefit, tolerance, closeness of the lever, phase). Pairs without a "
        "beneficial lever are unscored. motivated_by_cdg_truth marks the pairs that rest on the reactions that MOTIVATED_BY_TRUTH.csv ties to curated CDG treatments.")
    names = dict(zip(library["therapeutic_id"], library["name"], strict=True))
    flagged = merged[merged["motivated_by_cdg_truth"]]
    summary = {
        "method": "flux_accumulation_v5",
        "command": COMMAND,
        "source": M.describe_source(source, frame),
        "mapping": {"table": M.relative(M.THERAPEUTICS), "column": "v3_ids", "target_library": ACCUMULATION_LIBRARY},
        "relaxed_rule_file_not_used": "repurposing_v3/methods/accumulation_v2/results/scores_long_relaxed.csv.gz",
        **report,
        "rows_merged_by_maximum": int(report["rows_after_projection"] - len(merged)),
        "rows_out": int(len(merged)),
        "genes_out": int(merged["gene"].nunique()),
        "items_out": int(merged["intervention_id"].nunique()),
        "layers": {"FA_lever": int(len(merged))},
        "motivated_by_cdg_truth": {
            "criterion": "the lever reactions of the pair include a reaction named by a row of MOTIVATED_BY_TRUTH.csv whose truth_ids start with a CDG truth id (T01 to T33)",
            "reaction_ids": sorted(reactions),
            "pairs": int(len(flagged)),
            "genes": sorted(flagged["gene"].unique()),
            "items": [{"intervention_id": i, "name": names[i]} for i in sorted(flagged["intervention_id"].unique())],
            "not_flagged_genes": sorted(set(merged["gene"]) - set(flagged["gene"])),
        },
        "hits_csv_check": check_against_hits(frame, projected),
        "equivalence_groups_reporting_only": M.equivalence_report(merged),
        "universe_genes": len(genes),
        "universe_genes_missing_from_gene_universe_v4": M.genes_missing_from_v4_universe(genes),
    }
    io_v5.write_json(out_dir / "run_summary.json", summary)
    return summary


def run(out_root: str | Path | None = None) -> dict:
    root = Path(out_root) if out_root is not None else HERE
    return {"flux_bypass": build_flux_bypass(root / "flux_bypass"), "flux_accumulation": build_flux_accumulation(root / "flux_accumulation")}


def main() -> None:
    result = run()
    for name, summary in result.items():
        print(f"{name}: rows in {summary['rows_in']}, dropped {summary['rows_dropped_by_reason']}, rows out {summary['rows_out']}, layers {summary['layers']}")


if __name__ == "__main__":
    main()
