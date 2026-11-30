"""Shared helpers of the version 5 evidence layer: where things live, and how text is cleaned and compared.

Adapted from `repurposing_v3/litcheck/code/common.py` (copied, never imported).
Everything that is written goes to the package or to the work folder outside the repository (`paths_v5.work_dir()`, environment variable CDG_V5_WORK).
"""
from __future__ import annotations

import html
import re
import sys
import unicodedata
from pathlib import Path

CODE_DIR = Path(__file__).resolve().parent
V5 = CODE_DIR.parents[2]
REPO = V5.parent
HARVEST_DIR = V5 / "evidence" / "harvest"

# `python -I` ignores PYTHONPATH, so the shared modules of the package are put on the path here.
for _folder in (V5 / "shared", CODE_DIR):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))

import paths_v5  # noqa: E402

UNIVERSE_CSV = REPO / "repurposing_v3" / "shared" / "cdg_gene_universe_v2.csv"
RESCUE_MAP_CSV = REPO / "repurposing_v3" / "shared" / "cdg_gene_rescue_map.csv"

_TAG_RE = re.compile(r"<[^>]*>")
_BLANKS_RE = re.compile(r"\s+")
_NON_ALNUM_RE = re.compile(r"[^a-z0-9]+")


def work_harvest_dir() -> Path:
    """The folder of this step in the work folder (cache, logs, one file per gene and form)."""
    path = paths_v5.work_dir() / "harvest"
    path.mkdir(parents=True, exist_ok=True)
    return path


def strip_html(text: str | None) -> str:
    """Remove HTML tags (no space is inserted, so '<i>R</i>' becomes 'R'), unescape entities, collapse blanks."""
    if not text:
        return ""
    out = html.unescape(_TAG_RE.sub("", text))
    return _BLANKS_RE.sub(" ", out).strip()


def text_norm(text: str | None) -> str:
    """Lower case, accents removed, every run of other characters one blank, one blank at each end.

    Hyphens, commas, slashes and brackets become blanks, as in a PubMed phrase search, so 'PMM2-CDG' and 'PMM2 CDG' compare equal.
    The blank at each end lets a whole-word test be a plain substring test.
    """
    if not text:
        return " "
    plain = unicodedata.normalize("NFKD", html.unescape(text)).encode("ascii", "ignore").decode("ascii").lower()
    return " " + _NON_ALNUM_RE.sub(" ", plain).strip() + " "


def contains_term(norm_text: str, term: str) -> bool:
    """True when the term occurs in the normalised text as whole words."""
    norm_term = text_norm(term).strip()
    return bool(norm_term) and f" {norm_term} " in norm_text


def slug(text: str) -> str:
    """A file-name-safe form of a gene or form name."""
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")
