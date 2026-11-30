"""The scaffold of version 5: where it may write, how it writes, and the protocol that is written before any result.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import ast
import gzip
import json
import os
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
sys.path.insert(0, str(V5 / "shared"))
import io_v5  # noqa: E402
import paths_v5  # noqa: E402

PROTOCOL = V5 / "benchmark" / "PROTOCOL_V5.md"
FROZEN = V5 / "benchmark" / "PROTOCOL_FROZEN_V5.json"
EM_DASH = chr(0x2014)


@pytest.fixture()
def work(tmp_path, monkeypatch):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    return tmp_path / "work"


def test_version_5_writes_only_inside_its_package_or_its_work_folder(work):
    assert paths_v5.check_writable(V5 / "shared" / "x_v5.py") == (V5 / "shared" / "x_v5.py").resolve()
    assert paths_v5.check_writable(work / "downloads" / "a.csv").name == "a.csv"
    for forbidden in (REPO / "repurposing_v4" / "atlas_v4" / "x.csv", REPO / "repurposing_v3" / "README.md", REPO / "standalone_reports" / "x.html", REPO / "README.md"):
        with pytest.raises(PermissionError):
            paths_v5.check_writable(forbidden)
    assert paths_v5.in_package(V5 / "tests" / "t.py") and not paths_v5.in_package(work / "a.csv")


def test_the_work_folder_is_outside_the_repository_by_default(monkeypatch, tmp_path):
    monkeypatch.delenv("CDG_V5_WORK", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    folder = paths_v5.work_dir()
    assert folder == tmp_path / ".cache" / "cdg_v5_work" and folder.is_dir()
    assert not paths_v5.in_package(folder) and REPO.resolve() not in folder.resolve().parents


def test_writers_are_deterministic_and_stop_before_the_size_limit(work):
    frame = pd.DataFrame({"gene": ["B", "A"], "score": [0.5, 0.25]})
    first = io_v5.write_csv(work / "t.csv.gz", frame)
    bytes_first = first.read_bytes()
    second = io_v5.write_csv(work / "t.csv.gz", frame)
    assert bytes_first == second.read_bytes(), "the same table must give the same bytes"
    assert bytes_first[4:8] == b"\x00\x00\x00\x00", "a gzip file carries no time stamp"
    assert gzip.decompress(bytes_first).decode().splitlines() == ["gene,score", "B,0.5", "A,0.25"], "rows keep the order that the caller gave"
    assert b"\r" not in gzip.decompress(bytes_first)
    out = io_v5.write_json(work / "t.json", {"b": 1, "a": [2, 1]})
    assert out.read_text() == '{\n  "a": [\n    2,\n    1\n  ],\n  "b": 1\n}\n'
    assert io_v5.sha256_file(out) == io_v5.sha256_file(io_v5.write_json(work / "t2.json", {"a": [2, 1], "b": 1}))
    # a file in the package would be tracked and must stay under 5 MB; the same bytes are allowed in the work folder
    big = "x" * (io_v5.MAX_COMMITTED_BYTES + 1)
    io_v5.write_text(work / "big.txt", big)
    with pytest.raises(ValueError):
        io_v5.write_text(V5 / "tests" / "too_big_for_the_package.txt", big)
    assert not (V5 / "tests" / "too_big_for_the_package.txt").exists()


def _code_names_block_c(source: str) -> bool:
    """True when the code (an identifier or a string literal, not a comment or a docstring) names block C."""
    tree = ast.parse(source)
    docstrings = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body and isinstance(node.body[0], ast.Expr) \
                and isinstance(node.body[0].value, ast.Constant) and isinstance(node.body[0].value.value, str):
            docstrings.add(id(node.body[0].value))
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and re.search(r"sealed_c", node.id, re.I):
            return True
        if isinstance(node, ast.Attribute) and re.search(r"sealed_c", node.attr, re.I):
            return True
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docstrings and re.search(r"sealed_c", node.value, re.I):
            return True
    return False


def test_only_the_named_modules_may_read_block_c():
    """Sections 2 and 11 of the protocol: block C is read by the block D builder (gene and cluster columns), the scoring runner, the release builder and the hash checks.

    The check is on code, so a comment or a docstring that explains that something is disjoint from block C does not count.
    """
    assert _code_names_block_c("p = 'repurposing_v4/benchmark/truth_v4/sealed_C/x.csv'") and _code_names_block_c("SEALED_C = 1")
    assert not _code_names_block_c('"""disjoint from sealed_C"""\n# also sealed_C\nx = 1\n') and not _code_names_block_c("def f():\n    'sealed_C docstring'\n    return 1\n")
    allowed = set(paths_v5.MAY_READ_BLOCK_C)
    for folder, subfolders, names in os.walk(V5):
        subfolders[:] = [d for d in subfolders if d not in {".venv", "tests", "__pycache__", ".pytest_cache", ".ruff_cache"}]
        for name in sorted(names):
            if name.endswith(".py") and _code_names_block_c((Path(folder) / name).read_text(encoding="utf-8")):
                assert name in allowed, f"{Path(folder, name).relative_to(V5)} names block C in code but is not one of {sorted(allowed)}"


def test_the_protocol_exists_and_fixes_what_the_plan_promised():
    text = PROTOCOL.read_text(encoding="utf-8")
    headings = re.findall(r"^## (\d+) ", text, flags=re.M)
    assert headings == [str(n) for n in range(1, 15)], headings
    for needle in (
        "ab6845d2e53c229a565d9c8b31e72367cb2b5e73",    # the DDIEM commit
        "bf71d119fc2cd7eaf66f8c5ef386a9076dccf883",    # the git blob of the file that block D is built from
        "20261130",                                     # the seed
        "p_r = (h_r + 10 q_f) / (n_r + 10)",           # the record of a rule
        "ECO:0007121",                                  # what counts as clinical
        "No `contraindicated` label is built from DDIEM",   # so G5 is not assessable on D by design
        "the safety gate G5 is not assessable on block D by design",
        "No data row of the RDF file or of the CSV export was read",
    ):
        assert needle.lower() in text.lower(), needle
    for omim in ("162300", "227810", "232400", "234500", "248360", "261600", "602522", "606785", "608643", "611283"):
        assert omim in text, omim
    assert "non-commercial research use only" in text.lower()


def test_the_protocol_follows_the_house_style():
    """No em dash and one sentence per physical line, as for the documents of the other packages."""
    text = PROTOCOL.read_text(encoding="utf-8")
    assert EM_DASH not in text
    in_code = False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code or not line.strip() or line.lstrip().startswith(("|", "#")):
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"


def test_block_d_does_not_exist_before_the_freeze():
    """Stage-aware: until PROTOCOL_FROZEN_V5.json is written, no block D file may exist; afterwards the freeze must come first (tested then)."""
    if FROZEN.exists():
        record = json.loads(FROZEN.read_text(encoding="utf-8"))
        assert record["frozen_utc"], "a freeze record carries its time"
        return
    assert not paths_v5.SEALED_D_DIR.exists() or not any(paths_v5.SEALED_D_DIR.iterdir())
    assert not (V5 / "shared" / "SEALED_D_HASHES.txt").exists()
