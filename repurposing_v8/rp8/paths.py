#!/usr/bin/env python3
"""Every path this package uses, in one place.

Version 8 is self-contained: it reads nothing outside `repurposing_v8/` and writes nothing outside `repurposing_v8/` and its work folder.
Every input it needs was copied into `inputs/` once, with its origin and its hash recorded in `inputs/INPUTS_MANIFEST.json`, so the package can be read, run and checked on its own.
No other module of this package builds a path from `__file__` or climbs out of the package, and `tests/test_v8_scaffold.py` enforces both.

The evaluation blocks in `inputs/truth/used_blocks/` had each been opened before this version was designed, so none of them is blind.
Only the modules named by `MAY_READ_USED_BLOCKS` may read them, which keeps every engine, builder and page away from the answers.
The answer list that no earlier version opened is built after the freeze and is read by nothing but the scorer, and only the modules named by `MAY_READ_BLOCK_E` may name it.
The tables it is built from are read by nothing but its builder (`MAY_READ_BLOCK_E_SOURCES`), because a method that could read what the answers were made of could be fitted to them.
All three lists of modules are paths relative to the package, never bare file names, so a module that happens to be called `score.py` somewhere else gets no such permission.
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
CODE = PACKAGE / "rp8"

INPUTS_MANIFEST = INPUTS / "INPUTS_MANIFEST.json"
LIBRARY = INPUTS / "library"
NETWORKS = INPUTS / "networks"
MODEL = INPUTS / "model"
ENGINE_CACHES = INPUTS / "engine_caches"
TRUTH = INPUTS / "truth"
USED_BLOCKS = TRUTH / "used_blocks"
# The tables that the answer list built after the freeze is made from. Only the module that builds it may name them, so that no method can read what the answers were made of.
BLOCK_E_SOURCES = INPUTS / "block_e_sources"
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
# The order of the kinds of lead, written from the development list alone and named by the freeze record, so that the order that is scored is the order that is shown.
KINDS_ORDER = BENCHMARK_OUTPUTS / "kinds_order.json"
# The answer list that no earlier version opened. It is written once, after the freeze and before the score, and nothing may read it but the scorer.
BLOCK_E_ANSWERS = BENCHMARK_OUTPUTS / "block_e_answers.csv"

# The modules of this package that may name a file of `inputs/truth/used_blocks/` or the new answer list, as paths relative to the package, enforced by `tests/test_v8_scaffold.py`.
MAY_READ_USED_BLOCKS = ("rp8/paths.py", "rp8/benchmark/score.py")
MAY_READ_BLOCK_E = ("rp8/paths.py", "rp8/benchmark/score.py", "rp8/benchmark/block_e.py")
MAY_READ_BLOCK_E_SOURCES = ("rp8/paths.py", "rp8/benchmark/block_e.py")


class NotForYou(PermissionError):
    """Raised when code asks for a path it is not allowed to read or to write."""


def assert_not_used_block(path: str | Path) -> None:
    """Refuse a path that leads into the evaluation blocks that have already been opened."""
    resolved = Path(path).resolve()
    if resolved == USED_BLOCKS.resolve() or USED_BLOCKS.resolve() in resolved.parents:
        raise NotForYou(f"{resolved} is an evaluation block that has been opened; only {' and '.join(MAY_READ_USED_BLOCKS)} may read it")


def assert_not_block_e(path: str | Path) -> None:
    """Refuse the path of the answer list that no earlier version opened. Only the builder that writes it and the scorer that reads it may name it."""
    if Path(path).resolve() == BLOCK_E_ANSWERS.resolve():
        raise NotForYou(f"{Path(path).resolve()} is the answer list that has not been opened; only {' and '.join(MAY_READ_BLOCK_E)} may name it")


def has_run(stage: str) -> bool:
    """Whether a stage that runs once has left its mark: the freeze record, the answer list built after the freeze, and the marker of the score. Any other stage may be run again."""
    marks = {"freeze": FREEZE_RECORD, "block_e": BLOCK_E_ANSWERS, "score": SCORED_MARKER}
    return stage in marks and marks[stage].is_file()


def _work_path() -> Path:
    return Path(os.environ.get("CDG_V8_WORK") or Path.home() / ".cache" / "cdg_v8_work").expanduser()


def work_dir() -> Path:
    """The folder outside the repository for caches, screenshots and anything else too large to keep: `CDG_V8_WORK`, by default `~/.cache/cdg_v8_work`."""
    path = _work_path()
    path.mkdir(parents=True, exist_ok=True)
    return path


def machine_paths() -> tuple[str, ...]:
    """The places on the machine that is running the build, as text: the home folder, the folder the package sits in, and the work folder.

    No file this package writes may contain one of them. Such a path means nothing anywhere else, it says who ran the build, and in version 7 one reached a committed file
    that the freeze then named, which could not be corrected without scoring a second time. A record names the work folder by what it is and never by where it is.
    """
    found = {str(Path.home()), str(PACKAGE), str(PACKAGE.parent), str(_work_path()), str(_work_path().resolve())}
    return tuple(sorted(name for name in found if len(name) > 1))   # not the root of the file system, which a container may call home, and which would match every path


def in_package(path: str | Path) -> bool:
    resolved = Path(path).resolve()
    return resolved == PACKAGE.resolve() or PACKAGE.resolve() in resolved.parents


def check_writable(path: str | Path) -> Path:
    """Return the path when this package may write there, and raise otherwise.

    Version 8 writes only into `outputs/`, `public/`, its own documents and its work folder.
    `inputs/` is read-only: what is there was copied in once and is checked against `inputs/INPUTS_MANIFEST.json`, so a run that rewrote it would hide the change.
    """
    resolved = Path(path).resolve()
    inputs = INPUTS.resolve()
    if resolved == inputs or inputs in resolved.parents:
        raise NotForYou(f"{resolved} is a copied input; version 8 never writes into inputs/")
    for root in (OUTPUTS.resolve(), PUBLIC.resolve(), work_dir().resolve()):
        if resolved == root or root in resolved.parents:
            return resolved
    if resolved.parent == PACKAGE.resolve() and resolved.suffix == ".md":
        return resolved
    raise NotForYou(f"version 8 writes only inside outputs/, public/, its own documents and its work folder, not to {resolved}")
