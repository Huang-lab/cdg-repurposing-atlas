#!/bin/bash
# Usage: getpmc.sh PMID PMCID ; writes text/PMID.txt
V="$(cd "$(dirname "$0")/.." && pwd)"
f=$("$V/scripts/epmc.sh" xml "$2")
python3 -I "$V/scripts/x2t.py" "$f" "$V/text/$1.txt"
