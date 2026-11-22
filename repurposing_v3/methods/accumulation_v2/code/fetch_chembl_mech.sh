#!/usr/bin/env bash
# Download every ChEMBL drug-mechanism record (about 7,600) and the target components of the mechanism targets.
# Public ChEMBL REST API, generic user agent, at most 1 request per second, every response cached on disk.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=data/chembl_mech
mkdir -p "$OUT"
UA="generic-client"
base="https://www.ebi.ac.uk/chembl/api/data"
off=0
while true; do
  f="$OUT/mechanism_$(printf '%05d' $off).json"
  if [ ! -s "$f" ]; then
    curl -s -m 120 -A "$UA" -H "Accept: application/json" "$base/mechanism.json?limit=1000&offset=$off" -o "$f"
    sleep 1
  fi
  nxt=$(python3 -c "import json,sys; d=json.load(open('$f')); print(d['page_meta']['next'] or '')")
  [ -z "$nxt" ] && break
  off=$((off+1000))
done
echo "mechanism pages: $(ls $OUT | wc -l)"
