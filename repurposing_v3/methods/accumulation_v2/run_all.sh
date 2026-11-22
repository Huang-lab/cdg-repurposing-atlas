#!/usr/bin/env bash
# Rebuild every result of the accumulation module from the pinned inputs (CPU only, at most 3 worker processes).
# Usage: ./run_all.sh            full run (core + sensitivity variants of the forced-input level)
#        CORE=1 ./run_all.sh     core only (screens, tolerability, scores, dev benchmark, tests)
# The frozen extension (data/model/Human-GEM_cdgx.xml, build/cdgx_primary.pkl) is an input, not rebuilt here (see metabolic_v2/).
set -euo pipefail
cd "$(dirname "$0")"
export CDG_WORKERS=3 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
UV="${UV:-$HOME/.local/bin/uv}"
if [ ! -d .venv ]; then
  "$UV" venv --python 3.12 .venv
  "$UV" pip install --python .venv/bin/python -r requirements.lock.txt
fi
if [ ! -d .venv_score ]; then
  "$UV" venv --python 3.12 .venv_score
  "$UV" pip install --python .venv_score/bin/python -r harness/requirements.lock.txt
fi
PY=".venv/bin/python -I"
mkdir -p build results logs
# 1. inputs: the frozen extension must match its freeze record
$PY - <<'PYEOF'
import hashlib, json
rec = json.load(open("data/model/EXTENSION_FROZEN.json"))["sha256"]
for path, key in (("data/model/Human-GEM_cdgx.xml", "build/Human-GEM_cdgx.xml"), ("build/cdgx_primary.pkl", "build/cdgx_primary.pkl"),
                  ("data/model/patch.tsv", "extension/patch.tsv")):
    h = hashlib.sha256(open(path, "rb").read()).hexdigest()
    assert h == rec[key], f"{path}: checksum differs from the extension freeze record"
print("frozen extension inputs verified")
PYEOF
# 2. drug-target table from ChEMBL (cached pages are reused; a missing page is downloaded politely)
bash code/fetch_chembl_mech.sh
$PY code/fetch_chembl_targets.py
$PY code/build_drug_targets.py
# 3. model arrays, wild-type reference, screens (knockout, 10 % residual), tolerability, scores
$PY code/acc_system.py
$PY code/wt_reference.py
$PY code/run_screen.py --tag primary
$PY code/run_screen.py --tag res10 --state res10
$PY code/run_tolerance.py --tag primary
$PY code/make_results.py
# 4. benchmark on the dev truth, recovery table, tests
bash code/score_dev.sh
.venv_score/bin/python -I code/recovery_report.py > results/recovery_report.txt
$PY -m unittest discover -s tests -v
# 5. sensitivity (forced-input level x0.5 and x2, tolerability threshold, depth, isozyme rule)
if [ -z "${CORE:-}" ]; then
  $PY code/make_sens_genes.py
  bash code/run_variant.sh f0.25 0.25
  bash code/run_variant.sh f1.0 1.0
  $PY code/sensitivity.py
fi
$PY code/make_manifest.py
echo "run_all finished"
