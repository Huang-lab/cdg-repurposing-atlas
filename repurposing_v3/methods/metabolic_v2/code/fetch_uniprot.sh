#!/usr/bin/env bash
# UniProtKB reviewed human entries (catalytic activity, cofactor, EC, Rhea, Ensembl, location) as one TSV stream.
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=data/uniprot_human_reviewed/uniprot_human_reviewed.tsv.gz
if [ -s "$OUT" ]; then echo "cached: $OUT"; exit 0; fi
URL='https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true&fields=accession,gene_primary,gene_synonym,protein_name,xref_ensembl,ec,cc_catalytic_activity,cc_cofactor,cc_subcellular_location,rhea&format=tsv&compressed=true'
curl -sS -A generic-client -D data/uniprot_human_reviewed/headers.txt -o "$OUT.part" "$URL"
mv "$OUT.part" "$OUT"
