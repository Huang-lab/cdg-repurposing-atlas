#!/usr/bin/env python3
"""Every path this package uses, in one place.

Version 7 is self-contained: it reads nothing outside `repurposing_v7/` and writes nothing outside `repurposing_v7/` and its work folder.
Every input it needs was copied into `inputs/` once, with its origin and its hash recorded in `inputs/INPUTS_MANIFEST.json`, so the package can be read, run and checked on its own.
No other module of this package builds a path from `__file__` or climbs out of the package, and `tests/test_v7_scaffold.py` enforces both.

The evaluation blocks in `inputs/truth/used_blocks/` had each been opened before this version was designed, so none of them is blind.
Only the modules named by `MAY_READ_USED_BLOCKS` may read them, which keeps every engine, builder and page away from the answers.
"""
from __future__ import annotations

import os
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1]

RELEASE = PACKAGE / "release.json"
INPUTS = PACKAGE / "inputs"
OUTPUTS = PACKAGE / "outputs"
PUBLIC = PACKAGE / "public"
TESTS = PACKAGE / "tests"
CODE = PACKAGE / "rp7"

INPUTS_MANIFEST = INPUTS / "INPUTS_MANIFEST.json"
LIBRARY = INPUTS / "library"
NETWORKS = INPUTS / "networks"
MODEL = INPUTS / "model"
ENGINE_CACHES = INPUTS / "engine_caches"
TRUTH = INPUTS / "truth"
USED_BLOCKS = TRUTH / "used_blocks"
SAFETY = INPUTS / "safety"
CDG_EVIDENCE = INPUTS / "cdg_evidence"
CDG_CATALOG = INPUTS / "cdg_catalog"
ASSETS = INPUTS / "assets"

ENGINE_OUTPUTS = OUTPUTS / "engines"
RANK_OUTPUTS = OUTPUTS / "rank"
BENCHMARK_OUTPUTS = OUTPUTS / "benchmark"
FACTS = OUTPUTS / "facts"
FACTS_FILE = FACTS / "facts.json"

FREEZE_RECORD = BENCHMARK_OUTPUTS / "PROTOCOL_FROZEN.json"
SCORED_MARKER = BENCHMARK_OUTPUTS / "SCORED_MARKER.json"

# The modules of this package that may name a file of `inputs/truth/used_blocks/`, enforced by `tests/test_v7_scaffold.py`.
MAY_READ_USED_BLOCKS = ("paths.py", "score.py")


class NotForYou(PermissionError):
    """Raised when code asks for a path it is not allowed to read or to write."""


def assert_not_used_block(path: str | Path) -> None:
    """Refuse a path that leads into the evaluation blocks that have already been opened."""
    resolved = Path(path).resolve()
    if resolved == USED_BLOCKS.resolve() or USED_BLOCKS.resolve() in resolved.parents:
        raise NotForYou(f"{resolved} is an evaluation block that has been opened; only {' and '.join(MAY_READ_USED_BLOCKS)} may read it")


def work_dir() -> Path:
    """The folder outside the repository for caches, screenshots and anything else too large to keep: `CDG_V7_WORK`, by default `~/.cache/cdg_v7_work`."""
    path = Path(os.environ.get("CDG_V7_WORK") or Path.home() / ".cache" / "cdg_v7_work").expanduser()
    path.mkdir(parents=True, exist_ok=True)
    return path


def in_package(path: str | Path) -> bool:
    resolved = Path(path).resolve()
    return resolved == PACKAGE.resolve() or PACKAGE.resolve() in resolved.parents


def check_writable(path: str | Path) -> Path:
    """Return the path when this package may write there, and raise otherwise.

    Version 7 writes only into `outputs/`, `public/`, its own documents and its work folder.
    `inputs/` is read-only: what is there was copied in once and is checked against `inputs/INPUTS_MANIFEST.json`, so a run that rewrote it would hide the change.
    """
    resolved = Path(path).resolve()
    inputs = INPUTS.resolve()
    if resolved == inputs or inputs in resolved.parents:
        raise NotForYou(f"{resolved} is a copied input; version 7 never writes into inputs/")
    for root in (OUTPUTS.resolve(), PUBLIC.resolve(), work_dir().resolve()):
        if resolved == root or root in resolved.parents:
            return resolved
    if resolved.parent == PACKAGE.resolve() and resolved.suffix == ".md":
        return resolved
    raise NotForYou(f"version 7 writes only inside outputs/, public/, its own documents and its work folder, not to {resolved}")
