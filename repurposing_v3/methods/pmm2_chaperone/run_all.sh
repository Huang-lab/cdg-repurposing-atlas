#!/usr/bin/env bash
# Rebuild the PMM2 chaperone benchmark and its results from the cached downloads (data/raw) and the pinned environment.
# Network is needed only for `uv` to fill its cache the first time; every data step reads data/raw.
# Usage:  bash run_all.sh                  full run (hours; docking is the slow step)
#         SKIP_COMPUTE=1 bash run_all.sh   rebuild the benchmark and verify the frozen hashes, run the tests, skip conformers, docking and metrics
#         WORKERS=3 bash run_all.sh        number of parallel jobs (default 3)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
WORKERS="${WORKERS:-3}"
export UV_CACHE_DIR="$PWD/.uv-cache"

# 1 environment (CPython 3.12, hashes pinned in requirements.lock)
[ -d .venv ] || ~/.local/bin/uv venv --python 3.12 .venv
~/.local/bin/uv pip sync --require-hashes requirements.lock

# 2 Vina 1.2.7 and Boost 1.87.0 from the cached release archives (skipped when the binary exists)
[ -x tools/bin/vina ] || bash scripts/build_vina.sh
mkdir -p tools
[ -f tools/nonet.sb ] || printf '(version 1)\n(allow default)\n(deny network*)\n' > tools/nonet.sb

# 3 derived text, benchmark tables, structures, decoys, clusters; then verify the benchmark equals the frozen one
bash scripts/rebuild_derived.sh
PY=".venv/bin/python -I"
$PY scripts/build_actives.py
$PY scripts/build_external.py
$PY scripts/prep_structures.py
$PY scripts/build_decoys.py
$PY scripts/build_clusters.py
$PY scripts/pmm2_variant_map.py
python3 -I scripts/freeze.py verify

# 4 strategies and metrics
if [ "${SKIP_COMPUTE:-0}" != "1" ]; then
  $PY scripts/prepare_ligands.py --set bench --workers "$WORKERS"
  $PY scripts/run_ligand_strategies.py
  $PY scripts/run_docking.py --workers "$WORKERS"      # resumable; reads and appends results/docking_scores.tsv
  $PY scripts/metrics.py
fi

# 5 tests (the slow known-answer docking test needs RUN_SLOW=1)
.venv/bin/python -m pytest -q tests
