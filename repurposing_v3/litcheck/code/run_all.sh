#!/usr/bin/env bash
# Rebuild everything from inputs/ with the caches (cache/ holds every HTTP response by request hash).
# Finished requests cost no network; pairs whose output file is up to date are skipped.
# Extra arguments go to code/quality_checks.py (for example --skip-network).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
cd "$ROOT"

# local environment only: no global installs, no sudo
if [ ! -x .venv/bin/python ]; then
  uv venv .venv
fi
.venv/bin/python -I -c "import requests, pytest, ruff" 2>/dev/null || uv pip install --python .venv/bin/python --quiet requests pytest ruff
PY=".venv/bin/python -I"

$PY -m ruff check code tests                # lint
$PY code/synonyms.py                       # UniProt and EBI OLS4 (ChEBI) synonym tables -> synonyms/
$PY code/retrieve.py                       # Europe PMC Q1/Q2 and ClinicalTrials.gov T1 -> retrieval/ (resumable, at most 3 threads)
$PY code/retrieve.py --retry-unavailable   # one more pass for pairs whose source did not answer
$PY code/summarize.py                      # retrieval_summary.csv
$PY -m pytest -q tests                     # unit tests and checks on the finished outputs
$PY code/quality_checks.py "$@"            # builder identity, re-run of 10 random pairs, zero-record pairs -> quality/
$PY code/zero_record_diagnostics.py        # gene terms alone and intervention terms alone for the zero-record pairs -> quality/
