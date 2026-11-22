#!/usr/bin/env python3
"""Rewrite repurposing_v3/MANIFEST.sha256 (the sha256 of every file of the package, sorted by path), or verify it with --check.

usage: python3 scripts/update_manifest.py [--check]

Run it after any edit under repurposing_v3/; the freeze records that name a file's hash (benchmark/B_FREEZE.json, methods/*/PROTOCOL_FROZEN.json,
shared/SEALED_HASHES.txt) are separate and are never rewritten by this script.
The file has one line per file, "<sha256>  <path relative to repurposing_v3>", in the format that `sha256sum -c` reads.
"""
import hashlib
import sys
from pathlib import Path

PKG = Path(__file__).resolve().parent.parent / "repurposing_v3"
MANIFEST = PKG / "MANIFEST.sha256"
SKIP_DIRS = {"__pycache__", ".pytest_cache", ".ruff_cache", ".venv"}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def files() -> list[str]:
    out = []
    for p in PKG.rglob("*"):
        rel = p.relative_to(PKG)
        if not p.is_file() or rel.as_posix() == "MANIFEST.sha256" or p.name == ".DS_Store" or SKIP_DIRS & set(rel.parts):
            continue
        out.append(rel.as_posix())
    return sorted(out)


def main() -> int:
    if "--check" in sys.argv:
        listed = dict(reversed(line.split("  ", 1)) for line in MANIFEST.read_text(encoding="utf-8").splitlines() if line.strip())
        have = files()
        bad = [f for f in have if listed.get(f) != sha256(PKG / f)]
        extra = sorted(set(listed) - set(have))
        print(f"{len(have)} files, {len(bad)} differ or are not listed, {len(extra)} listed but missing")
        for f in (bad + extra)[:20]:
            print("  ", f)
        return 1 if bad or extra else 0
    lines = [f"{sha256(PKG / f)}  {f}" for f in files()]
    MANIFEST.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"{len(lines)} files written to {MANIFEST.relative_to(PKG.parent)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
