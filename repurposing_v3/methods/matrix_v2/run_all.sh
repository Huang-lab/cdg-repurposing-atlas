#!/usr/bin/env bash
# Rebuild every deliverable of the MATRIX baseline from the data manifest, score it on the dev truth, run the tests.
#   ./run_all.sh              uses the files in data/ (no network); the MATRIX score shards are read, read only, from ../../kg_controls/data/matrix_scores
#   ./run_all.sh --download   first fetches the public inputs into data/ (Orphadata, MONDO, Monarch bulk file, ChEBI flat files; about 140 MB)
# Environment: ../.venv (requirements.lock.txt) and ../.venv_scorer (shared/harness/requirements.lock.txt) are created with uv when missing.
# REPURPOSING_ROOT (default: two folders above this one) is the folder that holds shared/ and kg_controls/.
# Limits: DuckDB runs with 3 threads and a 6 GB memory limit.
# SKIP_DEV_SCORING=1 and SKIP_TESTS=1 skip the dev scoring and the tests (for a heavily loaded machine); the score files are the same either way.
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$PATH"
export REPURPOSING_ROOT="${REPURPOSING_ROOT:-$(cd ../.. && pwd)}"
SH="$REPURPOSING_ROOT/shared"
PY=../.venv/bin/python
SC=../.venv_scorer/bin/python
if [ ! -x "$PY" ]; then uv venv --python 3.13 ../.venv; uv pip install --python "$PY" -r ../requirements.lock.txt; fi
if [ ! -x "$SC" ]; then uv venv --python 3.13 ../.venv_scorer; uv pip install --python "$SC" -r "$SH/harness/requirements.lock.txt"; fi
mkdir -p work results logs
if [ "${1:-}" = "--download" ]; then "$PY" -I code/fetch_data.py; fi
"$PY" -I code/parse_orphadata.py   > logs/parse_orphadata.out
"$PY" -I code/map_genes.py         > logs/map_genes.out
"$PY" -I code/map_drugs.py         > logs/map_drugs.out
"$PY" -I code/score_matrix.py all  > logs/score_matrix.out
"$PY" -I code/make_manifest.py
if [ "${SKIP_DEV_SCORING:-0}" = "1" ]; then echo "dev scoring skipped"; [ "${SKIP_TESTS:-0}" = "1" ] || "$PY" -I -m pytest -q tests; echo "run_all.sh finished"; exit 0; fi
TRUTH=("$SH/truth_v2_dev.csv" "$SH/library_v2/truth_cdg33_mapped.csv")
score() {  # score <scores> <scope> <out prefix> <label>
  "$SC" -I "$SH/harness/score.py" --scores "$1" --scope "$2" --truth "${TRUTH[@]}" --pop-truth "${TRUTH[@]}" \
        --library-dir "$SH/library_v2" --out "$3" --label "$4" > "$3.stdout" 2>&1
}
score results/scores_long.csv.gz results/scope.json results/benchmark_dev dev
cp results/benchmark_dev_pairs.csv results/benchmark_dev.csv
score results/scores_long.csv.gz results/scope_with_L_nutr.json results/benchmark_dev_with_L_nutr dev_with_L_nutr
if [ "${SKIP_TESTS:-0}" != "1" ]; then "$PY" -I -m pytest -q tests; fi
echo "run_all.sh finished"
