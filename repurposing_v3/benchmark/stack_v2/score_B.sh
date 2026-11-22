#!/bin/bash
# Score the five frozen rankers once on sealed block B (coordinator only; Amendment 2). Usage: bash score_B.sh
set -e
SR="${BUILD_TREE:?set BUILD_TREE to the folder that holds benchmark_v2 and the method folders}"
cd $SR/benchmark_v2/harness
POP="$SR/shared/truth_v2_dev.csv $SR/shared/library_v2/truth_cdg33_mapped.csv"
POPA="$POP $SR/benchmark_v2/private/truth_v2_sealed_A.csv"
for k in N1_nutr_primary N2_nutr_dev_plus_A N3_nutr_with_metabolic D1_drug_without_matrix D2_drug_with_matrix; do
  pop="$POP"; [ "$k" = "N2_nutr_dev_plus_A" ] && pop="$POPA"
  echo "== $k $(date +%H:%M:%S)"
  .venv/bin/python -I score.py --scores $SR/benchmark_v2/stack_v2/$k/scores_long.csv.gz --scope $SR/benchmark_v2/stack_v2/$k/scope.json \
     --truth $SR/benchmark_v2/private/truth_v2_sealed_B.csv --pop-truth $pop --library-dir $SR/shared/library_v2 \
     --out $SR/benchmark_v2/results/stack_v2_${k}_sealedB --label "$k sealed B (Amendment 2)" > $SR/benchmark_v2/results/stack_v2_${k}_sealedB.log 2>&1
  tail -n 4 $SR/benchmark_v2/results/stack_v2_${k}_sealedB.log | cut -c1-300
done
echo "all B scored $(date +%H:%M:%S)"
