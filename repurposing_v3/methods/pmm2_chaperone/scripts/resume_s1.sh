#!/usr/bin/env bash
# Resume the pre-registered S1 (and S2) docking from the cached results.
# - Reads results/docking_scores.tsv and skips every (receptor, molecule) pair that is already there.
# - Same settings as the frozen protocol: Vina 1.2.7, exhaustiveness 8, one mode, seed 20261119, one CPU per job; the queue order of DEVIATIONS D11 is built into scripts/run_docking.py.
# - Use at most 3 workers while other sessions share the machine; stop it any time with scripts/stop_run.sh (it only signals the process tree of logs/run_docking.pid).
# After a stop or a finish, re-evaluate with:  .venv/bin/python -I scripts/metrics.py
# The gate is then applied at the largest decoy depth (5, 10, 20, 30, 40 or 50) that is complete for every group; nothing else changes.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
python3 -I scripts/freeze.py verify
nohup .venv/bin/python -I scripts/run_docking.py --workers "${WORKERS:-3}" >> logs/run_docking_resume.log 2>&1 &
echo $! > logs/run_docking.pid
echo "docking resumed, pid $(cat logs/run_docking.pid); progress: wc -l results/docking_scores.tsv (1,976 jobs in total, header included)"
