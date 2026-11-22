#!/bin/bash
# Verify the package against the cached sources. No network needed.
set -euo pipefail
cd "$(dirname "$0")"
python3 -I tests/check_quotes.py
python3 -I tests/check_style.py
echo "run_all.sh: all checks passed"
