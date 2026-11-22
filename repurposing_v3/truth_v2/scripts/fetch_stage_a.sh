#!/bin/bash
# Fetch every Stage A input (cached; rerun needs no network once files exist).
set -u
T="$(cd "$(dirname "$0")/.." && pwd)"
cd "$T"
M="$T/data_manifest.csv"
F() { python3 -I "$T/scripts/fetch.py" "$M" "$@"; }
( F downloads/hgnc/hgnc_complete_set.txt https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
  F downloads/repohub/repo-drug-annotation-20250818.txt https://repo-hub.broadinstitute.org/public/data/repo-drug-annotation-20250818.txt
  F downloads/repohub/repo-sample-annotation-20250818.txt https://repo-hub.broadinstitute.org/public/data/repo-sample-annotation-20250818.txt
  F downloads/mondo/mondo.obo https://purl.obolibrary.org/obo/mondo.obo ) &
( for f in compounds structures database_accession chemical_data relation names; do F downloads/chebi/$f.tsv.gz https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/$f.tsv.gz; done
  F downloads/unichem/src1src22.txt.gz https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id1/src1src22.txt.gz
  F downloads/unichem/src7src22.txt.gz https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id7/src7src22.txt.gz ) &
( F downloads/orphadata/en_product3_150.xml https://www.orphadata.com/data/xml/en_product3_150.xml
  F downloads/orphadata/en_product6.xml https://www.orphadata.com/data/xml/en_product6.xml ) &
wait
