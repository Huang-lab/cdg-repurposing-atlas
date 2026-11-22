#!/bin/bash
# Cached Europe PMC fetcher. Usage: epmc.sh search "<query>" | epmc.sh xml PMCID | epmc.sh meta PMID
set -u
D="$(cd "$(dirname "$0")/.." && pwd)/downloads/epmc"
mode=$1; arg=$2
key=$(printf '%s' "$mode:$arg" | shasum -a 256 | cut -c1-24)
out="$D/$mode-$key"
if [ ! -s "$out" ]; then
  case $mode in
    search) url="https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&pageSize=25&resultType=lite&query=$(python3 -c 'import sys,urllib.parse;print(urllib.parse.quote(sys.argv[1]))' "$arg")";;
    meta) url="https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&query=EXT_ID:$arg%20AND%20SRC:MED";;
    xml) url="https://www.ebi.ac.uk/europepmc/webservices/rest/$arg/fullTextXML";;
  esac
  sleep 0.6
  curl -s --max-time 45 -A generic-client -o "$out" -w '%{http_code}\n' "$url" >&2
  printf '%s\t%s\t%s\n' "$mode" "$arg" "$(date -u +%FT%TZ)" >> "$D/../fetch_log.tsv"
fi
echo "$out"
