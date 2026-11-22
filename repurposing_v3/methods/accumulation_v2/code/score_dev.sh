#!/usr/bin/env bash
# Run the shared scorer on the dev truth: (1) default (every covered L_drug positive), (2) rows of the declared mechanism class only.
# Usage: code/score_dev.sh [scores.csv.gz] [outprefix] [nboot] [nperm]
set -euo pipefail
cd "$(dirname "$0")/.."
SC="${1:-results/scores_long.csv.gz}"
OUT="${2:-results/benchmark_dev}"
NB="${3:-10000}"
NP="${4:-10000}"
PY=".venv_score/bin/python -I"
DEV1=../shared/truth_v2_dev.csv
DEV2=../shared/library_v2/truth_cdg33_mapped.csv
LIB=../shared/library_v2
CLS="results/dev_truth_declared_class.csv"
mkdir -p results
$PY - <<'PYEOF'
import csv, json
scope = json.load(open("results/scope.json"))
classes = set(scope["mechanism_classes"])
rows = []
for p in ("../shared/truth_v2_dev.csv", "../shared/library_v2/truth_cdg33_mapped.csv"):
    with open(p, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f)
        fields = r.fieldnames
        rows += [(row, p) for row in r]
keep = [row for row, _ in rows if row["mechanism_class"] in classes]
allf = ["truth_id", "gene", "intervention_id", "label", "mechanism_class", "cluster_id"]
with open("results/dev_truth_declared_class.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=allf, extrasaction="ignore")
    w.writeheader()
    w.writerows(keep)
print("declared-class dev rows:", len(keep), "of", len(rows))
PYEOF
echo "=== dev, scorer default (every covered L_drug positive) ==="
$PY harness/score.py --scores "$SC" --scope results/scope.json --truth $DEV1 $DEV2 --library-dir $LIB --pop-truth $DEV1 $DEV2 \
  --out "${OUT}" --label dev --nboot "$NB" --nperm "$NP" > /dev/null
$PY - <<PYEOF
import json
s = json.load(open("${OUT}_summary.json"))
print(open("${OUT}_summary.md").read())
PYEOF
echo "=== dev, rows of the declared mechanism class only ==="
$PY harness/score.py --scores "$SC" --scope results/scope.json --truth "$CLS" --library-dir $LIB --pop-truth $DEV1 $DEV2 \
  --out "${OUT}_declared_class" --label dev_declared_class --nboot "$NB" --nperm "$NP" > /dev/null
cat "${OUT}_declared_class_summary.md"
cp "${OUT}_pairs.csv" "${OUT}.csv"
