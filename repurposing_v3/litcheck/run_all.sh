#!/usr/bin/env bash
# Thin wrapper: the real script is code/run_all.sh.
exec "$(cd "$(dirname "$0")" && pwd)/code/run_all.sh" "$@"
