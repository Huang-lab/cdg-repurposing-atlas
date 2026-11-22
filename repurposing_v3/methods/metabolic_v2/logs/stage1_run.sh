set -e
cd "$(dirname "$0")/.."
.venv/bin/python -I extension/apply_patch.py
CDG_WORKERS=3 .venv/bin/python -I code/coverage_v2.py primary
