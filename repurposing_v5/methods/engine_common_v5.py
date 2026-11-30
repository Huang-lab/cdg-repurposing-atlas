#!/usr/bin/env python3
"""Small helpers that the version 5 engines share, so that each fix is made once and tested once.

Action types of a ChEMBL record are a string of tokens joined by ';' (for example `ANTAGONIST;BINDING AGENT`).
Version 4 tested them by substring, so `ANTAGONIST` and `INVERSE AGONIST` were read as activators because they contain `AGONIST` (known defect 25).
"""
from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

ACTIVATOR_TOKENS = frozenset({"ACTIVATOR", "AGONIST", "PARTIAL AGONIST", "OPENER", "POSITIVE ALLOSTERIC MODULATOR", "POSITIVE MODULATOR"})
INHIBITOR_TOKENS = frozenset({"INHIBITOR", "ANTAGONIST", "BLOCKER"})


def action_tokens(action_types: str) -> list[str]:
    """The tokens of an action-type string, stripped; an empty string has none."""
    return [token.strip() for token in (action_types or "").split(";") if token.strip()]


def has_action(action_types: str, tokens: frozenset[str]) -> bool:
    """True when at least one token of the string is exactly one of `tokens`."""
    return any(token in tokens for token in action_tokens(action_types))


def is_activator_assay(action_types: str) -> bool:
    return has_action(action_types, ACTIVATOR_TOKENS)


def is_inhibitor_assay(action_types: str) -> bool:
    return has_action(action_types, INHIBITOR_TOKENS)


# ---- The forms of one drug (known defect 14) ----
# Version 4 multiplied the score of a drug form that is not in the version 3 library by 0.999 (and of the siblings of the matched form by 0.998),
# to prefer the free base over its salts. But 74% of the library rows are version 3 forms and 96% of the labelled forms of multi-form drugs are,
# so ties were broken in favour of true treatments. Version 5 gives every form of a drug the same score and breaks ties once, by identifier,
# which has no relation to the labels (the labelled form has the lowest identifier of its drug in 24% of cases, about what chance gives).
SIBLING_STEP = 1e-5


def stereo_group_of(df_drug) -> dict[str, str]:
    """The group key of every library row: forms of one drug share it, and stereoisomers such as glucose and galactose do not."""
    sys.path.insert(0, str(REPO / "repurposing_v4" / "shared"))
    import drug_safety_v4 as ds  # noqa: E402  (frozen and pure)

    meta, _ = ds.build_stereo_safe_drug_groups(df_drug)
    return {tid: m["group_key"] for tid, m in meta.items()}


def break_ties_by_identifier(scores: dict[tuple[str, str], float], group_of: dict[str, str]) -> dict[tuple[str, str], float]:
    """Order the forms of one drug that carry the same score for a gene by identifier: the first keeps its score, each next one is `SIBLING_STEP` lower."""
    buckets: dict[tuple[str, str, float], list[str]] = defaultdict(list)
    for (gene, tid), score in scores.items():
        buckets[(gene, group_of.get(tid, tid), score)].append(tid)
    out = dict(scores)
    for (gene, _group, score), tids in buckets.items():
        if len(tids) > 1:
            for rank, tid in enumerate(sorted(tids)):
                out[(gene, tid)] = round(score - SIBLING_STEP * rank, 5)
    return out


# ---- A row that borrows the identifier of another drug inherits none of its mechanisms (known defect 26) ----
# Version 4 copied the ChEMBL mechanism and bioactivity records of a molecule to every library row that carries its identifier. 96 library rows are
# "approved" only because they share the flat structure (the first block of the InChIKey) with an approved drug and have no max-phase-4 record of their own.
# 33 of them carry the ChEMBL identifier of a different approved drug, so they received that drug's records: cytidine took those of cytarabine,
# D-dopa those of levodopa, and the stereoisomers of tetrahydrobiopterin, retinol and vitamin D3 those of the drug they resemble.
# The other 63 have a ChEMBL record of their own (lucerastat, arbaclofen, duvoglustat), so their records are theirs and are kept.
# A rule on the stereo layer of the InChIKey was measured instead and not used, because it also marks the same drug written another way (ENGINE_CHANGES_V5.md).
SKELETON_SOURCE = "chembl_approved_conn14"
CHEMBL_RECORD_SOURCE = "chembl_approved_v4"


def skeleton_only_ids(df_drug) -> set[str]:
    """The library rows whose only link to an approved drug is the skeleton match (the test of `build_atlas_v4.py`, which leaves them out of the CDG tables)."""
    out = set()
    for tid, sources in zip(df_drug["therapeutic_id"], df_drug["sources"]):
        tokens = {t.strip() for t in (sources or "").split(";") if t.strip()}
        if SKELETON_SOURCE in tokens and CHEMBL_RECORD_SOURCE not in tokens:
            out.add(tid)
    return out


def borrowed_identifier_ids(df_drug) -> set[str]:
    """The skeleton-only rows that carry the ChEMBL identifier of a different approved drug (another InChIKey under the same identifier)."""
    skeleton = skeleton_only_ids(df_drug)
    keys_of_real: dict[str, set[str]] = defaultdict(set)
    for tid, cid, key in zip(df_drug["therapeutic_id"], df_drug["chembl_id"], df_drug["inchikey"]):
        if tid not in skeleton and cid:
            keys_of_real[cid].add(key)
    return {tid for tid, cid, key in zip(df_drug["therapeutic_id"], df_drug["chembl_id"], df_drug["inchikey"])
            if tid in skeleton and cid in keys_of_real and key not in keys_of_real[cid]}


def without_borrowed_records(frame, df_drug):
    """The mechanism or bioactivity records (a table with the column `therapeutic_id`) without those of the rows that borrow another drug's identifier."""
    return frame[~frame["therapeutic_id"].isin(borrowed_identifier_ids(df_drug))].reset_index(drop=True)


# ---- Every rule that fires for a pair, not only the winning one ----
# The scores file of an engine keeps the strongest rule of each (gene, drug) pair. The ranker of version 5 scores a lead by the record of the best rule that
# fires for it, so each engine also writes `layer_scores_long.csv.gz` with one row for every pair and every rule (layer) that fires, with that rule's own score.

def update_layer_score(store: dict, key: tuple, layer: str, score: float) -> None:
    """Keep, for a pair and a rule, the strongest score: the highest positive one or the lowest negative one."""
    layers = store.setdefault(key, {})
    prev = layers.get(layer)
    if prev is None or (score > 0 and score > prev) or (score < 0 and score < prev):
        layers[layer] = score


def layer_rows(store: dict, group_of: dict[str, str]) -> list[dict]:
    """The rows (gene, intervention_id, layer, score) of the file, in a fixed order, with ties among forms of one drug broken by identifier within each rule."""
    by_layer: dict[str, dict[tuple[str, str], float]] = defaultdict(dict)
    for (gene, tid), layers in store.items():
        for layer, score in layers.items():
            by_layer[layer][(gene, tid)] = score
    rows = []
    for layer in sorted(by_layer):
        tied = break_ties_by_identifier(by_layer[layer], group_of)
        for (gene, tid), score in sorted(tied.items()):
            if abs(score) >= 1e-6:
                rows.append({"gene": gene, "intervention_id": tid, "layer": layer, "score": round(score, 5)})
    return rows
