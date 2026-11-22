"""Shared helpers: paths, input loading, text cleaning.

All paths are relative to the litcheck/ folder (the parent of code/).
"""
from __future__ import annotations

import csv
import html
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "inputs"
SYN_DIR = ROOT / "synonyms"
OUT_DIR = ROOT / "retrieval"
LOG_DIR = ROOT / "logs"
QUALITY_DIR = ROOT / "quality"
SUMMARY_CSV = ROOT / "retrieval_summary.csv"

_TAG_RE = re.compile(r"<[^>]*>")
_BLANKS_RE = re.compile(r"\s+")


def strip_html(text: str | None) -> str:
    """Remove HTML tags (no space is inserted, so '<i>R</i>' becomes 'R'), unescape entities,
    collapse blanks."""
    if not text:
        return ""
    out = html.unescape(_TAG_RE.sub("", text))
    return _BLANKS_RE.sub(" ", out).strip()


def load_pairs() -> list[dict]:
    with (INPUTS / "pairs_blinded.csv").open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load_names() -> dict[str, dict]:
    """intervention_id -> {name, chebi_id} from inputs/L_nutr_names.csv (raw name, tags kept)."""
    with (INPUTS / "L_nutr_names.csv").open(newline="", encoding="utf-8") as fh:
        return {r["intervention_id"]: r for r in csv.DictReader(fh)}


def load_equivalence() -> dict[str, dict]:
    """intervention_id -> row of inputs/equivalence.csv (group_id, group_name, ...)."""
    with (INPUTS / "equivalence.csv").open(newline="", encoding="utf-8") as fh:
        return {r["intervention_id"]: r for r in csv.DictReader(fh)}
