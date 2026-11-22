#!/usr/bin/env bash
# Score results/ with the shared harness on the CDG-33 mapped truth (dev smoke test).
set -euo pipefail
cd "$(dirname "$0")/.."
S=../shared
if [ ! -d .venv_score ]; then
  "${UV:-$HOME/.local/bin/uv}" venv --python 3.12 .venv_score
  "${UV:-$HOME/.local/bin/uv}" pip install --python .venv_score/bin/python -r $S/harness/requirements.lock.txt
fi
.venv_score/bin/python -I $S/harness/score.py --scores results/scores_long.csv.gz --scope results/scope.json \
  --truth $S/truth_v2_dev.csv $S/library_v2/truth_cdg33_mapped.csv --pop-truth $S/truth_v2_dev.csv $S/library_v2/truth_cdg33_mapped.csv \
  --library-dir $S/library_v2 --out results/benchmark_dev --label dev "$@"
