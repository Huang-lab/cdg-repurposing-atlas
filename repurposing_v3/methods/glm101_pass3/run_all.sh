#!/usr/bin/env bash
# Pass 3 (GLM101 layout reconstruction), from the frozen Stage 1 inputs to the Stage 2 outputs.  Run: bash glm101_pass3/run_all.sh
# Offline: figure images, QuickGO files and the pass 2 protein table are already on disk (see network_hosts.md); nothing under proteomics/ is written.
set -euo pipefail
cd "$(dirname "$0")"
G="$(pwd)"
export R_LIBS="${R_LIBS:-$G/../../repro/rlib_default}"
export RSCRIPT=/usr/local/bin/Rscript
[ -d .venv ] || ~/.local/bin/uv venv -q --python 3.12 .venv
~/.local/bin/uv pip sync -q --python .venv/bin/python requirements.lock.txt
PY="$G/.venv/bin/python"
mkdir -p logs results data

# 1. Stage 1 inputs are frozen: rebuild them (deterministic) and check they are byte-identical to the hashes in the protocol
"$PY" -I code/digitise_heatmaps.py "$G" >/dev/null
"$PY" -I code/build_documented_values.py "$G" >/dev/null
"$PY" -I code/build_exclusion_list.py "$G" >/dev/null
"$PY" -I tests/test_inputs.py "$G"

# 2. audited data preparation (refuses if the protocol hashes do not match), layout reconstruction, layout freeze
"$PY" -I code/prepare_data.py "$G" > logs/prepare_data.log
"$PY" -I tests/test_audit.py "$G"
"$PY" -I code/layout.py "$G" > logs/layout.log 2>&1
shasum -a 256 results/layout_acceptance.json | awk '{print $1"  results/layout_acceptance.json"}' > logs/layout_frozen.sha256
date -u +%FT%TZ >> logs/layout_frozen.sha256

# 3. contrasts and known-rescue, from the frozen layout only
"$PY" -I code/run_stage2.py "$G" > logs/stage2.log 2>&1

# 4. known-answer test of the reconstruction code
"$PY" -I tests/test_known_answer.py "$G"
"$PY" -I code/post_hoc_rescue.py "$G" > logs/post_hoc.log
