#!/usr/bin/env python3
"""The models that are scored once on block D, per track (protocol section 5), as functions from a set of genes to a table (gene, intervention_id, score).

1. P1, the primary model: K1 without popularity.        2. P2: K1 with the popularity tie-break for unlisted items.
3. The frozen version 4 rankers of the track (the dev-only stack with its popularity prior, and its gene-specific order), so that both versions meet the same unseen block.
4. Each engine or evidence source alone, and K1 with each source left out in turn.
The list is closed at the freeze: this file is hashed in the freeze record.
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Callable

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
import stack_v5 as stack  # noqa: E402

V4_STACK = REPO / "repurposing_v4" / "benchmark" / "stack_v4"
V4_RANKERS = {"drug": "D_v4_approved_devonly", "nutrient": "N_v4_nutr_devonly"}
ENGINE_SCORE_FILES = {   # source of the rule table -> its own scores (an engine alone, with the score it ranks by)
    "metabolic_drug_v5": REPO / "repurposing_v5" / "methods" / "metabolic_drug_v5" / "scores_long.csv.gz",
    "target_chaperone_v5": REPO / "repurposing_v5" / "methods" / "target_chaperone_v5" / "scores_long.csv.gz",
    "suppressor_drug_v5": REPO / "repurposing_v5" / "methods" / "suppressor_drug_v5" / "scores_long.csv.gz",
    "flux_v5/flux_accumulation": REPO / "repurposing_v5" / "methods" / "flux_v5" / "flux_accumulation" / "scores_long.csv.gz",
    "flux_v5/flux_bypass": REPO / "repurposing_v5" / "methods" / "flux_v5" / "flux_bypass" / "scores_long.csv.gz",
    "cofactors_v5": REPO / "repurposing_v5" / "methods" / "cofactors_v5" / "components_long.csv.gz",
}


def _read_scores(path: Path, genes: set[str]) -> pd.DataFrame:
    frame = pd.read_csv(path, usecols=["gene", "intervention_id", "score"], dtype={"gene": str, "intervention_id": str})
    return frame[frame["gene"].isin(genes)].reset_index(drop=True)


def model_ids(track: str) -> list[str]:
    table = stack.RuleTable()
    sources = stack.sources_of(table, track)
    return ["P1", "P2", "V4_devonly", "V4_genespec"] + [f"ENGINE__{s}" for s in sources] + [f"K1_without__{s}" for s in sources]


def build_models(track: str) -> dict[str, Callable[[set[str]], pd.DataFrame]]:
    """The registered models of a track, each a function of the genes to score. The rankers are built once and shared."""
    ranker = stack.Ranker(track)
    models: dict[str, Callable[[set[str]], pd.DataFrame]] = {
        "P1": lambda genes: ranker.scores_for(genes, popularity=False),
        "P2": lambda genes: ranker.scores_for(genes, popularity=True),
        "V4_devonly": lambda genes: _read_scores(V4_STACK / V4_RANKERS[track] / "scores_long.csv.gz", genes),
        "V4_genespec": lambda genes: _read_scores(V4_STACK / V4_RANKERS[track] / "scores_gene_specific.csv.gz", genes),
    }
    for source in stack.sources_of(ranker.table, track):
        models[f"ENGINE__{source}"] = lambda genes, s=source: _read_scores(ENGINE_SCORE_FILES[s], genes)
    for source in stack.sources_of(ranker.table, track):
        models[f"K1_without__{source}"] = lambda genes, s=source: stack.Ranker(track, exclude_sources=(s,)).scores_for(genes, popularity=False)
    assert list(models) == model_ids(track)
    return models
