#!/bin/bash
cd "$(dirname "$0")"
SR="${BUILD_TREE:?set BUILD_TREE to the folder that holds benchmark_v2 and the method folders}"
PY=$SR/benchmark_v2/harness/.venv/bin/python
for k in N1_devonly N3_devonly; do
  OMP_NUM_THREADS=2 $PY -I $SR/benchmark_v2/harness/stack.py config_$k.json $k > log_$k.txt 2>&1
  (cd $SR/benchmark_v2/harness && $PY -I score.py --scores $SR/benchmark_v2/cdg33_check/$k/scores_long.csv.gz --scope $SR/benchmark_v2/cdg33_check/$k/scope.json --truth $SR/shared/library_v2/truth_cdg33_mapped.csv --pop-truth $SR/shared/truth_v2_dev.csv --library-dir $SR/shared/library_v2 --out $SR/benchmark_v2/cdg33_check/${k}_cdg33 --label "$k on the 33-row CDG truth (descriptive; methods were built on these rows)" --nboot 4000 --nperm 5000 > $SR/benchmark_v2/cdg33_check/${k}_cdg33.log 2>&1)
  echo "done $k"
done
