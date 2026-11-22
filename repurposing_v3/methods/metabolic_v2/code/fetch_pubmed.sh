#!/usr/bin/env bash
# Cached PubMed E-utilities lookups (esearch + efetch abstracts) for the few literature-backed patch rows.
set -euo pipefail
cd "$(dirname "$0")/.."
q="$1"; tag="$2"
D=data/pubmed; mkdir -p "$D"
if [ ! -s "$D/$tag.esearch.json" ]; then
  curl -sS -A generic-client -G "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi" --data-urlencode "db=pubmed" --data-urlencode "term=$q" --data-urlencode "retmax=5" --data-urlencode "retmode=json" -o "$D/$tag.esearch.json"; sleep 0.6
fi
ids=$(python3 -c "import json,sys;print(','.join(json.load(open('$D/$tag.esearch.json'))['esearchresult']['idlist']))")
if [ -n "$ids" ] && [ ! -s "$D/$tag.abstracts.txt" ]; then
  curl -sS -A generic-client "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=$ids&rettype=abstract&retmode=text" -o "$D/$tag.abstracts.txt"; sleep 0.6
fi
echo "$tag: $ids"
