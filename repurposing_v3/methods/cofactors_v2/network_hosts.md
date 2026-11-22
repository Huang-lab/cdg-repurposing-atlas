# Network hosts contacted (cofactors_v2)

All requests used the User-Agent `generic-client` and sent only public identifiers or file names.
Every logged request is in `logs/downloads.jsonl`.

| host | reason | requests |
|---|---|---|
| rest.uniprot.org | UniProtKB JSON for the 2,934 universe accessions (59 batches of 50) | 59 |
| ftp.uniprot.org | humsavar.txt (disease missense variants, release 2026_04) | 1 |
| ftp.ncbi.nlm.nih.gov | ClinVar variant_summary.txt.gz (458 MB) | 1 |
| alphafold.ebi.ac.uk | AlphaFold DB API metadata and PDB models for the structure targets | 720 logged |
| ftp.expasy.org | Rhea reactions flat file, directions table and README | 3 |
| www.efsa.europa.eu | EFSA UL overview PDF (`data/efsa_ul/ul.pdf`, fetched with curl; not in downloads.jsonl) | 1 |
| ods.od.nih.gov | tried once for NIH ODS fact sheets; HTTP 403 (Cloudflare check); not retried, nothing used | 2 (curl test) |
| www.ncbi.nlm.nih.gov | tried NCBI Bookshelf DRI tables; a reCAPTCHA page came back; stopped, file deleted, nothing used | 5 (curl test) |

ChEBI and CTD files were copied from the first program (`../cofactors/data/`), so `ftp.ebi.ac.uk` and `ctdbase.org` were not contacted again.
