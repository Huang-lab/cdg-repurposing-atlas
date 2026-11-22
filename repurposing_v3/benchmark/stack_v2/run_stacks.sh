#!/bin/bash
# Build the five frozen rankers of Amendment 2 (coordinator). Usage: bash run_stacks.sh
set -e
cd "$(dirname "$0")"
PY=../harness/.venv/bin/python
for k in N1_nutr_primary N2_nutr_dev_plus_A N3_nutr_with_metabolic D1_drug_without_matrix D2_drug_with_matrix; do
  echo "== $k $(date +%H:%M:%S)"
  OMP_NUM_THREADS=2 $PY -I ../harness/stack.py config_$k.json $k > log_$k.txt 2>&1
  tail -n 14 log_$k.txt | head -n 8
done
echo "all stacks done $(date +%H:%M:%S)"
