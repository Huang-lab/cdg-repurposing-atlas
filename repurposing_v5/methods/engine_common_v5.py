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
