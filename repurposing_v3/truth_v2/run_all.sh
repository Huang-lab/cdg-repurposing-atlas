#!/bin/bash
# Rebuild every truth_v2 product from cached inputs.
# Stage A outputs go to build/ (the frozen copies in shared/library_v2 are never overwritten by this script).
# Stage B reads the curated inputs in work/ (Treatable-ID 2021 curation, GeneReviews extraction files,
# review overrides, mapping overrides) and writes private_out/.
# Stage C writes build/baseline_adjacency.csv.gz.
# Network is used only if a cached download is missing.
set -euo pipefail
T="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$T/.." && pwd)"
cd "$T"
mkdir -p build logs private_out

echo "== Stage A"
bash scripts/run_stage_a.sh > logs/run_stage_a.log 2>&1
for f in gene_universe.csv L_nutr.csv L_drug.csv; do
  if cmp -s "build/$f" "$ROOT/shared/library_v2/$f"; then echo "build/$f identical to frozen copy"; else echo "build/$f DIFFERS from frozen copy"; fi
done

echo "== Stage B"
python3 -I scripts/parse_tid2021.py "$T"
python3 -I scripts/build_chembl_rows.py "$T"
python3 -I scripts/build_truth.py "$ROOT"
python3 -I tests/verify_quotes.py "$ROOT" > logs/verify_quotes.log
tail -1 logs/verify_quotes.log
python3 -I tests/test_truth_parts.py "$ROOT"

echo "== Stage C"
python3 -I scripts/build_adjacency.py "$ROOT" build/baseline_adjacency.csv.gz
if cmp -s build/baseline_adjacency.csv.gz "$ROOT/shared/library_v2/baseline_adjacency.csv.gz"; then echo "baseline identical to published copy"; else echo "baseline DIFFERS from published copy"; fi
