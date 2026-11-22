#!/usr/bin/env bash
# Sensitivity variant of the forced-input level: wild-type reference, knockout and residual screens, tolerability (reused table).
# Usage: code/run_variant.sh <name> <forced_fraction>      (the primary run uses 0.5; x0.5 is 0.25 and x2 is 1.0)
set -euo pipefail
cd "$(dirname "$0")/.."
NAME="$1"; FF="$2"; GENES="${3:-build/sens_genes.txt}"   # restricted to the dev genes and the genes with an accumulating metabolite in the primary run
export CDG_WORKERS=3 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=".venv/bin/python -I"
$PY code/wt_reference.py --forced-fraction "$FF" --out "build/wt_reference_${NAME}.pkl"
$PY code/run_screen.py --genes "$GENES" --tag "${NAME}" --forced-fraction "$FF" --ref "build/wt_reference_${NAME}.pkl" --state ko
$PY code/run_screen.py --genes "$GENES" --tag "${NAME}_res10" --forced-fraction "$FF" --ref "build/wt_reference_${NAME}.pkl" --state res10
$PY code/run_tolerance.py --tag "${NAME}" --forced-fraction "$FF" --ref "build/wt_reference_${NAME}.pkl"
