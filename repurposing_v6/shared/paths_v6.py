#!/usr/bin/env python3
"""Every path outside `repurposing_v6/` that version 6 code reads or writes, in one place.

Versions 3, 4 and 5 are frozen archives: version 6 reads their committed tables and never writes into them.
Version 6 writes only inside `repurposing_v6/` and inside its work folder outside the repository (`CDG_V6_WORK`, default `~/.cache/cdg_v6_work`).

Block C (`SEALED_C`) and block D (`SEALED_D`) were already opened once in versions 4 and 5, so neither is blind for version 6.
Even so, no engine, stacker or table builder in version 6 may read them: only `score_v6.py` reads them once after `PROTOCOL_FROZEN_V6.json` is written,
to report used non-blind regression checks alongside `dev_v4` and `v3_B_regression`.
"""
from __future__ import annotations

import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
V3 = REPO / "repurposing_v3"
V4 = REPO / "repurposing_v4"
V5 = REPO / "repurposing_v5"
V6 = REPO / "repurposing_v6"
SHARED = V6 / "shared"
METHODS = V6 / "methods"
BENCHMARK = V6 / "benchmark"
ATLAS_V6 = V6 / "atlas_v6"
SITE = REPO / "standalone_reports"

LIBRARY_V4 = V4 / "shared" / "library_v4"
GENE_UNIVERSE_V5 = V5 / "shared" / "gene_universe_v5" / "gene_universe_v5.csv"
PATHWAY_V5_DIR = V5 / "shared" / "pathway_v5"
SAFETY_V5_DIR = V5 / "shared" / "safety_v5"
DONOR_V5_CSV = V5 / "methods" / "donor_augmentation_v5" / "donor_pairs_v5.csv"
FLUX_V5_DIR = V5 / "methods" / "flux_v5"
EVIDENCE_V5_LISTS = V5 / "atlas_v5" / "cdg_198_treatment_hypotheses_v5.csv"
EVIDENCE_V5_AVOID = V5 / "atlas_v5" / "cdg_198_tried_or_avoid_v5.csv"
EVIDENCE_V5_SOURCES = V5 / "atlas_v5" / "cdg_v5_evidence_sources.csv"

TRUTH_V4_DIR = V4 / "benchmark" / "truth_v4"
DEV_V4 = TRUTH_V4_DIR / "truth_v4_dev.csv"
REG_B_V4 = TRUTH_V4_DIR / "truth_v4_v3B_regression.csv"
TRUTH_DEV_V4 = DEV_V4
TRUTH_B_V4 = REG_B_V4
SEALED_C = TRUTH_V4_DIR / "sealed_C" / "truth_v4_sealed_C.csv"
SEALED_D = V5 / "benchmark" / "truth_v5" / "sealed_D" / "truth_v5_sealed_D.csv"

# Modules in repurposing_v6/ allowed to name SEALED_C or SEALED_D in code (enforced by test_v6_scaffold.py).
MAY_READ_USED_BLOCKS = ("paths_v6.py", "score_v6.py")


def assert_not_used_block(path: str | Path) -> None:
    """Raise PermissionError if `path` resolves to used evaluation block C or block D."""
    resolved = Path(path).resolve()
    if resolved in (SEALED_C.resolve(), SEALED_D.resolve()) or "sealed_" in str(resolved).lower():
        raise PermissionError(f"used evaluation block {resolved} may only be read by score_v6.py")


def work_dir() -> Path:
    """The work folder outside the repository; created on first use."""
    path = Path(os.environ.get("CDG_V6_WORK") or Path.home() / ".cache" / "cdg_v6_work").expanduser()
    path.mkdir(parents=True, exist_ok=True)
    return path


def in_package(path: str | Path) -> bool:
    resolved = Path(path).resolve()
    return resolved == V6.resolve() or V6.resolve() in resolved.parents


def check_writable(path: str | Path) -> Path:
    """Return resolved path if inside `repurposing_v6/` or `work_dir()`; raise PermissionError otherwise."""
    resolved = Path(path).resolve()
    for root in (V6.resolve(), work_dir().resolve()):
        if resolved == root or root in resolved.parents:
            return resolved
    raise PermissionError(f"version 6 code writes only inside repurposing_v6/ or its work folder, not to {resolved}")
