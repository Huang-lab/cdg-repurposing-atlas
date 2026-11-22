#!/usr/bin/env bash
# Public ChEMBL release file mapping UniProt accessions to ChEMBL target ids (about 1 MB).
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/chembl_37
[ -s data/chembl_37/chembl_uniprot_mapping.txt ] || curl -sS -L -m 300 -A "generic-client" -o data/chembl_37/chembl_uniprot_mapping.txt "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/chembl_uniprot_mapping.txt"
