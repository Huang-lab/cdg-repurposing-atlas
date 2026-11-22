#!/bin/bash
# Cached NCBI E-utilities fetcher. Usage: ncbi.sh pmc PMCID | ncbi.sh abs PMID | ncbi.sh search "<pubmed query>"
set -u
D="$(cd "$(dirname "$0")/.." && pwd)/downloads/ncbi"
mode=$1; arg=$2; B=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
key=$(printf '%s' "$mode:$arg" | shasum -a 256 | cut -c1-24); out="$D/$mode-$key"
if [ ! -s "$out" ]; then
  case $mode in
    pmc) url="$B/efetch.fcgi?db=pmc&id=${arg#PMC}&retmode=xml";;
    abs) url="$B/efetch.fcgi?db=pubmed&id=$arg&retmode=xml";;
    search) url="$B/esearch.fcgi?db=pubmed&retmax=12&sort=relevance&term=$(python3 -c 'import sys,urllib.parse;print(urllib.parse.quote(sys.argv[1]))' "$arg")";;
  esac
  sleep 0.5
  curl -s --max-time 60 -A generic-client -o "$out" -w '%{http_code}\n' "$url" >&2
  printf '%s\t%s\t%s\n' "$mode" "$arg" "$(date -u +%FT%TZ)" >> "$D/../fetch_log.tsv"
fi
echo "$out"
