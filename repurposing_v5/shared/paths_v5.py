#!/usr/bin/env python3
"""Every path that version 5 code reads or writes outside its own modules, in one place.

Versions 3 and 4 are frozen: version 5 reads them and never writes into them.
Version 5 writes only inside its own package and inside a work folder outside the repository.
The work folder (environment variable `CDG_V5_WORK`, default `~/.cache/cdg_v5_work`) holds downloads and large intermediate files, because the
manifest tool lists every file of a package and every tracked file must stay under 5 MB.

Block C (`SEALED_C`) may be read only by the modules that section 2 of `benchmark/PROTOCOL_V5.md` names; a test checks that no other module names it.
"""
from __future__ import annotations

import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
V3 = REPO / "repurposing_v3"
V4 = REPO / "repurposing_v4"
V5 = REPO / "repurposing_v5"
SITE = REPO / "standalone_reports"

LIBRARY_V4 = V4 / "shared" / "library_v4"
TRUTH_V4 = V4 / "benchmark" / "truth_v4"
SEALED_C = TRUTH_V4 / "sealed_C" / "truth_v4_sealed_C.csv"
SEALED_D_DIR = V5 / "benchmark" / "truth_v5" / "sealed_D"

# The modules that may read block C (protocol section 2). Tests, which only hash it, are not modules of the package.
MAY_READ_BLOCK_C = ("paths_v5.py", "build_block_D_v5.py", "freeze_and_score_sealed_D.py", "build_release_v5.py")


def work_dir() -> Path:
    """The work folder outside the repository; it is created on first use."""
    path = Path(os.environ.get("CDG_V5_WORK") or Path.home() / ".cache" / "cdg_v5_work").expanduser()
    path.mkdir(parents=True, exist_ok=True)
    return path


def check_writable(path: str | Path) -> Path:
    """Return the resolved path, or refuse: version 5 writes only inside its own package or its work folder."""
    resolved = Path(path).resolve()
    for root in (V5.resolve(), work_dir().resolve()):
        if resolved == root or root in resolved.parents:
            return resolved
    raise PermissionError(f"version 5 code writes only inside repurposing_v5/ or its work folder, not to {resolved}")


def in_package(path: str | Path) -> bool:
    """True when the path is inside the version 5 package, that is, when the file would be tracked and listed in the manifest."""
    resolved = Path(path).resolve()
    return resolved == V5.resolve() or V5.resolve() in resolved.parents
