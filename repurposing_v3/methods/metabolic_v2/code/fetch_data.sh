#!/usr/bin/env bash
# Download the pinned Human-GEM release (public GitHub, generic user agent) and verify checksums.
set -euo pipefail
cd "$(dirname "$0")/.."
TAG=v2.1.1
D=data/humangem_v2.1.1
mkdir -p "$D"
for f in Human-GEM.xml genes.tsv reactions.tsv metabolites.tsv; do
  [ -s "$D/$f" ] || curl -sS -L -m 900 -A "generic-client" -o "$D/$f" "https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/$TAG/model/$f"
done
echo "dc0efd8009a8b680bde7040440f2e3592027dd118833445092ebd8d7bc425ddf  $D/Human-GEM.xml" | shasum -a 256 -c -
