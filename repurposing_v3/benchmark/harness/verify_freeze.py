#!/usr/bin/env python
"""Check every SHA-256 listed in a PROTOCOL_FROZEN.json against the files of the method directory (coordinator tool).

Usage: python -I verify_freeze.py <method_dir>
Prints the number of hashes checked and every mismatch or missing file; exit code 1 on any mismatch.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

root = Path(sys.argv[1])
frozen = json.loads((root / "PROTOCOL_FROZEN.json").read_text(encoding="utf-8"))
checked, bad, missing = 0, [], []


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def is_hash(v):
    return isinstance(v, str) and len(v) == 64 and all(c in "0123456789abcdef" for c in v)


def walk(x, key=""):
    global checked
    if isinstance(x, dict):
        for k, v in x.items():
            if is_hash(v):
                cands = [root / k, root / "results" / k, root / "code" / k, root / "config" / k] + (
                    [Path(k)] if os.path.isabs(k) else [])
                hit = next((c for c in cands if c.is_file()), None)
                if hit is None:
                    missing.append(k)
                else:
                    checked += 1
                    if sha(hit) != v:
                        bad.append(str(hit))
            else:
                walk(v, k)
    elif isinstance(x, list):
        for it in x:
            walk(it, key)


walk(frozen)
print(f"{root.name}: {checked} hashes checked, {len(bad)} mismatches, {len(missing)} not located")
for b in bad:
    print("  MISMATCH", b)
for m in missing[:10]:
    print("  not located", m)
sys.exit(1 if bad else 0)
