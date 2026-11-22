#!/bin/bash
# Rebuild the primary nutrient ranker N1 from the files of this package and compare it with the frozen record (benchmark/B_FREEZE.json).
# Usage: bash benchmark/reproduce_N1.sh [python]   (default python: python3; needs numpy, pandas, scikit-learn, scipy as pinned in benchmark/harness/requirements.lock.txt)
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(dirname "$HERE")"
PY="${1:-python3}"
OUT="$(mktemp -d)"
"$PY" -I - "$ROOT" "$OUT" <<'PYEOF'
import json, sys
root, out = sys.argv[1], sys.argv[2]
lib = f"{root}/shared/library_v2"
cfg = {"library_dir": lib, "libraries": ["L_nutr"],
       "dev_truth": [f"{root}/shared/truth_v2_dev.csv", f"{lib}/truth_cdg33_mapped.csv"],
       "methods": [{"name": "cofactors_v2", "scores": f"{root}/methods/cofactors_v2/results/scores_long.csv.gz",
                    "scope": f"{root}/methods/cofactors_v2/results/scope.json"}],
       "adjacency": f"{lib}/baseline_adjacency.csv.gz", "max_listed_per_gene": 0,
       "C_grid": [0.003, 0.01, 0.03, 0.1, 0.3, 1.0], "folds": 8, "seed": 20261119}
json.dump(cfg, open(f"{out}/config.json", "w"), indent=1)
PYEOF
OMP_NUM_THREADS=2 "$PY" -I "$HERE/harness/stack.py" "$OUT/config.json" "$OUT/N1" > "$OUT/log.txt" 2>&1
"$PY" -I - "$HERE/B_FREEZE.json" "$OUT/N1/scores_long.csv.gz" <<'PYEOF'
import hashlib, json, sys
frozen = json.load(open(sys.argv[1]))["rankers"]["N1_nutr_primary"]["files"]["scores_long.csv.gz"]
got = hashlib.sha256(open(sys.argv[2], "rb").read()).hexdigest()
print("frozen   ", frozen)
print("rebuilt  ", got)
print("IDENTICAL" if frozen == got else "DIFFERENT")
sys.exit(0 if frozen == got else 1)
PYEOF
