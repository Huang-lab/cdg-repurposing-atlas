#!/bin/bash
cd "$(dirname "$0")"
SR="${BUILD_TREE:?set BUILD_TREE to the folder that holds benchmark_v2 and the method folders}"
PY=$SR/benchmark_v2/harness/.venv/bin/python
for k in full no_ctd_tier ctd_tier_only keyword_only product_only transported_only km_pathway_only; do
  OMP_NUM_THREADS=2 $PY -I $SR/benchmark_v2/harness/stack.py $k/config.json $k/stack > $k/log.txt 2>&1 || { echo "FAILED $k"; continue; }
  (cd $SR/benchmark_v2/harness && $PY -I score.py --scores $SR/benchmark_v2/ablation_A/components/$k/stack/scores_long.csv.gz --scope $SR/benchmark_v2/ablation_A/components/$k/stack/scope.json \
     --truth $SR/benchmark_v2/private/truth_v2_sealed_A.csv --pop-truth $SR/shared/truth_v2_dev.csv $SR/shared/library_v2/truth_cdg33_mapped.csv \
     --library-dir $SR/shared/library_v2 --out $SR/benchmark_v2/ablation_A/components/${k}_A --label "cofactor component ablation $k on spent block A" --nboot 4000 --nperm 5000 > $SR/benchmark_v2/ablation_A/components/${k}_A.log 2>&1)
  echo "done $k"
done
echo "components done"
