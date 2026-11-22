#!/bin/bash
# Exploratory ablation on spent block A (rankers trained on dev only). Usage: bash run_ablation.sh
cd "$(dirname "$0")"
SR="${BUILD_TREE:?set BUILD_TREE to the folder that holds benchmark_v2 and the method folders}"
PY=$SR/benchmark_v2/harness/.venv/bin/python
for k in ab_priors_only ab_adjacency_only ab_cofactors_only ab_cofactors_metabolic_no_adj ab_full_with_metabolic; do
  OMP_NUM_THREADS=2 $PY -I $SR/benchmark_v2/harness/stack.py config_$k.json $k > log_$k.txt 2>&1 || { echo "FAILED $k"; tail -5 log_$k.txt; continue; }
  (cd $SR/benchmark_v2/harness && $PY -I score.py --scores $SR/benchmark_v2/ablation_A/$k/scores_long.csv.gz --scope $SR/benchmark_v2/ablation_A/$k/scope.json \
     --truth $SR/benchmark_v2/private/truth_v2_sealed_A.csv --pop-truth $SR/shared/truth_v2_dev.csv $SR/shared/library_v2/truth_cdg33_mapped.csv \
     --library-dir $SR/shared/library_v2 --out $SR/benchmark_v2/ablation_A/${k}_A --label "$k on sealed A (exploratory ablation)" --nboot 4000 --nperm 5000 > $SR/benchmark_v2/ablation_A/${k}_A.log 2>&1)
  echo "done $k"
done
echo "ablation done"
