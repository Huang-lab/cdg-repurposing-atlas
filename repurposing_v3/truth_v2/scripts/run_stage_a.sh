#!/bin/bash
# Rebuild Stage A from the cached downloads (network only if a cached file is missing).
set -euo pipefail
T="$(cd "$(dirname "$0")/.." && pwd)"
ROOT="$(cd "$T/.." && pwd)"
bash "$T/scripts/fetch_stage_a.sh"
python3 -I "$T/scripts/fetch_chembl.py" "$T"
mkdir -p "$T/build"
python3 -I "$T/scripts/build_universe.py" "$ROOT" "$T/build/gene_universe.csv"
python3 -I "$T/scripts/build_libraries.py" "$ROOT" "$T/build"
python3 -I "$T/tests/test_library.py" "$T/build"
