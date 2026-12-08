#!/usr/bin/env python3
"""Rewrite MANIFEST.sha256 of a package (the sha256 of every file of the package, sorted by path), or verify it with --check.

usage: python3 scripts/update_manifest.py [--check] [--package repurposing_v3|repurposing_v4|repurposing_v5|repurposing_v6|repurposing_v7|repurposing_v8|site_v6|all]

The default is every package.
Run it after any edit under repurposing_v3/, repurposing_v4/, repurposing_v5/, repurposing_v6/, repurposing_v7/, repurposing_v8/ or site_v6/; the freeze records that name a file's hash (repurposing_v3/benchmark/B_FREEZE.json,
repurposing_v3/methods/*/PROTOCOL_FROZEN.json, repurposing_v3/shared/SEALED_HASHES.txt, repurposing_v4/benchmark/PROTOCOL_FROZEN_V4.json,
repurposing_v4/shared/SEALED_C_HASHES.txt, repurposing_v5/benchmark/PROTOCOL_FROZEN_V5.json, repurposing_v5/shared/SEALED_D_HASHES.txt,
repurposing_v6/benchmark/PROTOCOL_FROZEN_V6.json) are separate and are never rewritten by this script.
Each manifest has one line per file, "<sha256>  <path relative to the package>", in the format that `sha256sum -c` reads.
"""
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PACKAGES = ("repurposing_v3", "repurposing_v4", "repurposing_v5", "repurposing_v6", "repurposing_v7", "repurposing_v8", "site_v6")
SKIP_DIRS = {"__pycache__", ".pytest_cache", ".ruff_cache", ".venv"}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def files(pkg: Path) -> list[str]:
    out = []
    for p in pkg.rglob("*"):
        rel = p.relative_to(pkg)
        if not p.is_file() or rel.as_posix() == "MANIFEST.sha256" or p.name == ".DS_Store" or SKIP_DIRS & set(rel.parts):
            continue
        out.append(rel.as_posix())
    return sorted(out)


def check(pkg: Path) -> int:
    manifest = pkg / "MANIFEST.sha256"
    if not manifest.exists():
        print(f"{pkg.name}: MANIFEST.sha256 is missing; run scripts/update_manifest.py")
        return 1
    listed = dict(reversed(line.split("  ", 1)) for line in manifest.read_text(encoding="utf-8").splitlines() if line.strip())
    have = files(pkg)
    bad = [f for f in have if listed.get(f) != sha256(pkg / f)]
    extra = sorted(set(listed) - set(have))
    print(f"{pkg.name}: {len(have)} files, {len(bad)} differ or are not listed, {len(extra)} listed but missing")
    for f in (bad + extra)[:20]:
        print("  ", f)
    return 1 if bad or extra else 0


def write(pkg: Path) -> int:
    lines = [f"{sha256(pkg / f)}  {f}" for f in files(pkg)]
    (pkg / "MANIFEST.sha256").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"{len(lines)} files written to {pkg.name}/MANIFEST.sha256")
    return 0


def main() -> int:
    chosen = PACKAGES
    if "--package" in sys.argv:
        name = sys.argv[sys.argv.index("--package") + 1]
        if name != "all":
            if name not in PACKAGES:
                print(f"unknown package {name!r}; choose one of {', '.join(PACKAGES)} or all")
                return 2
            chosen = (name,)
    status = 0
    for name in chosen:
        pkg = ROOT / name
        status |= check(pkg) if "--check" in sys.argv else write(pkg)
    return status


if __name__ == "__main__":
    sys.exit(main())
