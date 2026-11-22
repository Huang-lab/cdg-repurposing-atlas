#!/usr/bin/env bash
# Rebuild every deliverable of the direction-aware target baseline from the on-disk response cache (offline, no network), score it on the dev truth, run the tests.
#   ./run_all.sh            offline rebuild (CDG_OFFLINE=1), manifest, dev scoring (three variants), tests
#   ./run_all.sh --online   same, but missing cache entries are fetched (public hosts only, at most 2 requests per second per host)
# Environment: ../.venv (requirements.lock.txt) and ../.venv_scorer (shared/harness/requirements.lock.txt) are created with uv when missing.
# REPURPOSING_ROOT (default: two folders above this one) is the folder that holds shared/.
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$PATH"
export REPURPOSING_ROOT="${REPURPOSING_ROOT:-$(cd ../.. && pwd)}"
SH="$REPURPOSING_ROOT/shared"
PY=../.venv/bin/python
SC=../.venv_scorer/bin/python
if [ ! -x "$PY" ]; then uv venv --python 3.13 ../.venv; uv pip install --python "$PY" -r ../requirements.lock.txt; fi
if [ ! -x "$SC" ]; then uv venv --python 3.13 ../.venv_scorer; uv pip install --python "$SC" -r "$SH/harness/requirements.lock.txt"; fi
if [ "${1:-}" != "--online" ]; then export CDG_OFFLINE=1; fi
mkdir -p results logs
"$PY" -I code/_launch.py u_run 2>&1 | tee logs/run_all_u_run.out | tail -n 5
"$PY" -I code/_launch.py make_manifest
TRUTH=("$SH/truth_v2_dev.csv" "$SH/library_v2/truth_cdg33_mapped.csv")
score() {  # score <scores> <scope> <out prefix> <label>
  "$SC" -I "$SH/harness/score.py" --scores "$1" --scope "$2" --truth "${TRUTH[@]}" --pop-truth "${TRUTH[@]}" \
        --library-dir "$SH/library_v2" --out "$3" --label "$4" > "$3.stdout" 2>&1
}
score results/scores_long.csv.gz results/scope.json results/benchmark_dev dev
cp results/benchmark_dev_pairs.csv results/benchmark_dev.csv
score results/scores_long_incompatible_below_unlisted.csv.gz results/scope_incompatible_below_unlisted.json results/benchmark_dev_incompatible_below_unlisted dev_incompatible_below_unlisted
"$PY" -I -m pytest -q tests
echo "run_all.sh finished"
