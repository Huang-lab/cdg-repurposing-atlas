#!/usr/bin/env python3
"""Deterministic writers for version 6: identical inputs produce identical bytes, and committed files stay under 4.8 MB."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
from pathlib import Path

import pandas as pd

from paths_v6 import check_writable, in_package

MAX_COMMITTED_BYTES = 4_800_000


def _put(path: str | Path, data: bytes) -> Path:
    target = check_writable(path)
    if in_package(target) and len(data) > MAX_COMMITTED_BYTES:
        raise ValueError(f"{target.name} would be {len(data):,} bytes; a file in the package must stay under {MAX_COMMITTED_BYTES:,}")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)
    return target


def write_text(path: str | Path, text: str) -> Path:
    return _put(path, text.encode("utf-8"))


def write_lines(path: str | Path, lines: list[str] | tuple[str, ...]) -> Path:
    return write_text(path, "\n".join(lines) + "\n")


def write_json(path: str | Path, obj) -> Path:
    return write_text(path, json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n")


def write_csv(path: str | Path, frame: pd.DataFrame) -> Path:
    """Write DataFrame as LF-terminated UTF-8 CSV; `.gz` paths use mtime=0 for byte-exact reproducibility."""
    data = frame.to_csv(index=False, lineterminator="\n").encode("utf-8")
    if str(path).endswith(".gz"):
        buffer = io.BytesIO()
        with gzip.GzipFile(fileobj=buffer, mode="wb", mtime=0) as handle:
            handle.write(data)
        data = buffer.getvalue()
    return _put(path, data)


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()
