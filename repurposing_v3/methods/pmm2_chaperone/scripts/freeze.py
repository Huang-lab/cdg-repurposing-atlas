#!/usr/bin/env python3
"""Write or verify SHA-256 hashes of the frozen benchmark inputs and the protocol.

Usage:
    python3 -I scripts/freeze.py write    (writes PROTOCOL.sha256 and benchmark/FROZEN_HASHES.txt with a UTC time)
    python3 -I scripts/freeze.py verify   (exits 1 if any hash differs)
"""
import glob
import hashlib
import os
import sys
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = [
    "benchmark/actives.csv", "benchmark/known_inactives.csv", "benchmark/external_actives.csv", "benchmark/external_excluded.csv",
    "benchmark/decoys.csv", "benchmark/decoy_pool.csv", "benchmark/decoy_matching_report.csv", "benchmark/clusters.csv",
    "benchmark/structures/receptors.csv", "benchmark/structures/external_site_check.csv", "benchmark/structures/pmm2_variant_map.csv",
    "benchmark/structures/pmm2_pockets.csv", "benchmark/structures/alphafold_vs_crystal.csv",
    "requirements.lock", "tools/bin/vina.sha256",
]
FILES += sorted(os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, "benchmark", "structures", "*", "receptor.pdbqt")))
FILES += sorted(os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, "benchmark", "structures", "*", "receptor.box.txt")))


def sha(path):
    h = hashlib.sha256()
    with open(os.path.join(ROOT, path), "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    mode = sys.argv[1]
    frozen = os.path.join(ROOT, "benchmark", "FROZEN_HASHES.txt")
    if mode == "write":
        stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        with open(frozen, "w") as fh:
            fh.write(f"# Frozen benchmark inputs, written {stamp}, before any strategy was run on any benchmark compound.\n")
            for f in FILES:
                fh.write(f"{sha(f)}  {f}\n")
        with open(os.path.join(ROOT, "PROTOCOL.sha256"), "w") as fh:
            fh.write(f"{sha('PROTOCOL.md')}  PROTOCOL.md  (frozen {stamp})\n")
        print("frozen at", stamp)
    else:
        bad = 0
        for line in open(frozen):
            if line.startswith("#") or not line.strip():
                continue
            digest, path = line.split()
            if sha(path) != digest:
                print("CHANGED:", path)
                bad += 1
        want = open(os.path.join(ROOT, "PROTOCOL.sha256")).read().split()[0]
        if sha("PROTOCOL.md") != want:
            print("CHANGED: PROTOCOL.md")
            bad += 1
        print("verify:", "OK" if not bad else f"{bad} file(s) changed")
        sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
