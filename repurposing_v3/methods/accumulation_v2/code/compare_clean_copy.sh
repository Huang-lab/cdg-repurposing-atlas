#!/usr/bin/env bash
# Compare the outputs of a clean-copy rebuild (CORE=1 ./run_all.sh inside <copy>) with the outputs of this directory.
# Usage: code/compare_clean_copy.sh <copy_dir>
set -uo pipefail
cd "$(dirname "$0")/.."
COPY="${1:-clean_copy_test}"
status=0
for f in results/scores_long.csv.gz results/scores_long_relaxed.csv.gz results/scope.json results/universe_genes.txt results/hits.csv \
         results/levers.csv results/accumulation_by_gene.csv results/universe_summary.json results/benchmark_dev_pairs.csv \
         results/benchmark_dev_summary.json results/benchmark_dev_declared_class_pairs.csv results/benchmark_dev_declared_class_summary.json \
         results/recovered_rows.csv results/gain_by_cluster.csv build/tolerance.json build/drug_targets.csv build/wt_reference.pkl; do
  a=$(shasum -a 256 "$f" | cut -d' ' -f1); b=$(shasum -a 256 "$COPY/$f" | cut -d' ' -f1)
  if [ "$a" = "$b" ]; then echo "SAME  $f  ${a:0:16}"; else echo "DIFF  $f  ${a:0:16} ${b:0:16}"; status=1; fi
done
exit $status
