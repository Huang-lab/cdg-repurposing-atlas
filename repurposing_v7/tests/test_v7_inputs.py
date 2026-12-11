"""Every input is the file it says it is, and every copy is the file it came from.

Two questions, asked separately on purpose.

The first can be asked anywhere, with nothing but this package: does `inputs/` hold exactly what `inputs/INPUTS_MANIFEST.json` records?
That is what makes the package portable, and it is the question `run.py inputs` asks before any stage runs.

The second needs the archived packages, versions 3 to 6, which were removed from the working tree on 10 Dec 2026 and can be opened from the history (ARCHIVES.md): is each copy byte for byte the file it was copied from?
Where the archives are present it is asked and must pass; where they are not it is skipped, unless `CDG_REQUIRE_ARCHIVES=1` says they must be there, so that a skipped check cannot hide a drifted copy.
"""
from __future__ import annotations

import csv
import os
from pathlib import Path

import pytest

from rp7 import inputs, io, paths

ARCHIVES = paths.PACKAGE.parent
REQUIRED = os.environ.get("CDG_REQUIRE_ARCHIVES") == "1"
MANIFEST = inputs.manifest()
FILES = MANIFEST["files"]
# Where a copy came from is read from the manifest and never written here, so this file names no folder outside the package either.
ORIGINS_PRESENT = all((ARCHIVES / e["origin"]["path"]).is_file() for e in FILES if e["kind"] == "copied")
needs_archives = pytest.mark.skipif(
    not REQUIRED and not ORIGINS_PRESENT,
    reason="the files these copies came from are not in the working tree (versions 3 to 6 were removed on 10 Dec 2026; ARCHIVES.md says how to open them from the history, and with them present set CDG_REQUIRE_ARCHIVES=1 to require this check)",
)


def test_inputs_hold_exactly_what_the_manifest_records():
    assert not inputs.differences(), "run: python3 -I scripts/vendor_v7_inputs.py"


def test_every_input_says_what_it_is_for_and_where_it_came_from():
    seen = set()
    for entry in FILES:
        path = entry["path"]
        assert path not in seen, f"{path} is listed twice"
        seen.add(path)
        assert entry["kind"] in ("copied", "derived"), path
        assert len(entry["role"]) > 20, f"{path} does not say what it is for"
        assert len(entry["sha256"]) == 64 and entry["bytes"] > 0, path
        upstream = entry["upstream"]
        assert upstream["source"], f"{path} does not say what resource it came from"
        if entry["kind"] == "copied":
            assert entry["origin"]["path"] and entry["origin"]["sha256"] == entry["sha256"], f"{path} does not record the file it was copied from"
        else:
            assert entry["derivation"], f"{path} is derived and does not say how"


def test_no_input_is_near_the_size_a_tracked_file_may_be():
    for entry in FILES:
        assert entry["bytes"] < io.MAX_COMMITTED_BYTES, f"{entry['path']} is {entry['bytes']:,} bytes"


def test_the_whole_of_what_version_7_reads_is_small_enough_to_keep():
    total = sum(entry["bytes"] for entry in FILES)
    assert total < 25_000_000, f"the inputs are {total:,} bytes; a package anyone can clone should stay well under that"


@needs_archives
def test_every_copy_is_byte_for_byte_the_file_it_came_from():
    """The claim that version 7 reads the same data as the versions before it, checked rather than asserted."""
    missing, differing = [], []
    for entry in FILES:
        if entry["kind"] != "copied":
            continue
        origin = ARCHIVES / entry["origin"]["path"]
        if not origin.is_file():
            missing.append(entry["origin"]["path"])
        elif io.sha256_file(origin) != entry["sha256"]:
            differing.append(entry["origin"]["path"])
    assert not missing, f"the file a copy came from is gone: {missing}"
    assert not differing, f"a copy no longer matches the file it came from: {differing}"


@needs_archives
def test_the_derived_table_can_be_made_again_and_comes_out_the_same():
    """A derived input is only trustworthy if the recipe in the manifest still produces it."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("vendor_v7_inputs", ARCHIVES / "scripts" / "vendor_v7_inputs.py")   # the one script that bridges the archives and this package
    vendor = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(vendor)
    again = vendor.build_gene_catalog().encode("utf-8")
    entry = next(e for e in FILES if e["kind"] == "derived")
    assert io.sha256_bytes(again) == entry["sha256"], f"{entry['path']} is no longer what its recipe produces"


def test_the_gene_catalog_covers_every_cdg_gene():
    with open(paths.CDG_CATALOG / "gene_catalog.csv", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 198, f"the catalog holds {len(rows)} genes"
    assert len({r["gene"] for r in rows}) == 198
    for column in ("gene", "disorder", "default_direction"):
        assert all(r[column] for r in rows), f"a gene has no {column}"
    assert {r["default_direction"] for r in rows} <= {"LoF", "GoF", "mixed", "unresolved"}


def test_the_answer_keys_that_were_opened_are_kept_apart_from_the_rest():
    """Blocks C and D sit in their own folder, so the rule about who may read them is a rule about one folder and not about four file names."""
    opened = sorted(p.name for p in paths.USED_BLOCKS.iterdir() if p.is_file())
    assert opened == ["block_c.csv", "block_c_hashes.txt", "block_d.csv", "block_d_hashes.txt"]
    unopened = sorted(p.name for p in paths.TRUTH.iterdir() if p.is_file())
    assert unopened == ["block_b.csv", "development.csv"]


def test_the_manifest_records_the_release_the_copies_were_taken_from():
    commit = MANIFEST["taken_from_commit"]
    assert len(commit) == 40 and all(c in "0123456789abcdef" for c in commit), "the manifest records the commit the copies were taken from"
    assert "reads nothing outside its own folder" in MANIFEST["note"]


def test_the_manifest_is_the_only_file_in_inputs_that_is_not_an_input():
    recorded = {Path(entry["path"]) for entry in FILES}
    found = {p.relative_to(paths.INPUTS) for p in paths.INPUTS.rglob("*") if p.is_file()}
    assert found - recorded == {Path("INPUTS_MANIFEST.json")}
