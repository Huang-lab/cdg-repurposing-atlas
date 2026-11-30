#!/usr/bin/env python3
"""Small helpers that the version 5 engines share, so that each fix is made once and tested once.

Action types of a ChEMBL record are a string of tokens joined by ';' (for example `ANTAGONIST;BINDING AGENT`).
Version 4 tested them by substring, so `ANTAGONIST` and `INVERSE AGONIST` were read as activators because they contain `AGONIST` (known defect 25).
"""
from __future__ import annotations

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
