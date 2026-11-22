#!/usr/bin/env bash
# Rebuild the v2 cofactor sweep from the cached inputs in data/.
#
#   ./run_all.sh                 offline: uses the downloads in data/ (fetch steps only fill missing cache entries)
#   CDG_REFETCH=1 ./run_all.sh   also refreshes the UniProt cache for genes added to the universe
#
# Stage 1 (evidence layers) and Stage 2 (scores with the frozen tuned weights, dev benchmark).
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$PATH"

if [ ! -x .venv/bin/python ]; then
  uv venv --python 3.12 .venv
  uv pip install --python .venv/bin/python -r requirements.lock.txt
fi
PY=".venv/bin/python -I"
mkdir -p logs build results/stage1

# 0. universe (frozen universe of the coordinator if present, else Human-GEM 2.1.1 plus CDG genes)
$PY code/fetch_v2.py universe
if [ "${CDG_REFETCH:-0}" = "1" ]; then
  $PY code/fetch_v2.py uniprot
fi

# 1. unit and rule tests that need no layer output
$PY -m pytest -q -p no:cacheprovider tests/test_stage1.py -k "not stage1_outputs"

# 2. disease variants, structures (cached), layers, direction rule, safety flags
$PY code/layers.py variants > logs/variants_stdout.json
$PY code/fetch_v2.py alphafold > logs/alphafold_stdout.txt
$PY code/layers.py all > logs/layers_all.json
$PY code/direction_rerun.py > logs/direction_rerun_stdout.json
$PY code/safety.py > logs/safety_stdout.txt

# 3. Stage 2: component table with default weights, LOCO tuning on dev, then the final scores with the
#    frozen weights (config/weights_tuned.json is the frozen config; TUNE=1 re-derives it)
if [ "${TUNE:-0}" = "1" ] || [ ! -f config/weights_tuned.json ]; then
  $PY code/score_v2.py > logs/score_default_stdout.json
  $PY code/tune.py > logs/tune_stdout.json
fi
$PY code/score_v2.py --weights "${WEIGHTS:-config/weights_tuned.json}" > logs/score_stdout.json
if [ ! -x .venv_score/bin/python ]; then
  uv venv --python 3.12 .venv_score
  uv pip install --python .venv_score/bin/python -r ../shared/harness/requirements.lock.txt
fi
# dev benchmark: external dev truth plus the CDG-33 rows mapped to library ids
DEV="../shared/truth_v2_dev.csv ../shared/library_v2/truth_cdg33_mapped.csv"
# shellcheck disable=SC2086
.venv_score/bin/python -I ../shared/harness/score.py --scores results/scores_long.csv.gz --scope results/scope.json \
  --truth $DEV --pop-truth $DEV --library-dir ../shared/library_v2 --out results/benchmark_dev --label dev \
  > logs/benchmark_dev_stdout.txt

# 4. output checks, manifest, lint
$PY -m pytest -q -p no:cacheprovider tests/
$PY code/manifest.py
.venv/bin/ruff check code tests
echo "done"
