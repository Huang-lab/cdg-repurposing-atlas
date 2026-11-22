# Network hosts contacted

All requests used the User-Agent `generic-client`, no credentials, and cached every response on disk.

- `storage.googleapis.com` - HGNC complete set (public download bucket).
- `repo-hub.broadinstitute.org` - Drug Repurposing Hub 2025-08-18 drug and sample annotation files.
- `s3.amazonaws.com` - probed the older Repurposing Hub bucket listing only (HTTP 416 on a range probe), no data used.
- `purl.obolibrary.org` (redirects to `github.com` release assets) - MONDO release 2026-11-03 `mondo.obo`.
- `ftp.ebi.ac.uk` - ChEBI flat files (release 257) and UniChem whole-source mappings (ChEMBL to PubChem, ChEBI to PubChem).
- `www.ebi.ac.uk` - ChEMBL REST API (molecule pages for max_phase at least 1, and drug_indication pages with max_phase_for_ind at least 3).
- `www.orphadata.com` - Orphadata product 3 classification 150 (rare inborn errors of metabolism) and product 6 (genes).
- `eutils.ncbi.nlm.nih.gov` - PMC JATS XML of the Treatable-ID papers and other open reviews (efetch).
- `pmc.ncbi.nlm.nih.gov` - one reachability probe of the PMC article page.
- `www.ncbi.nlm.nih.gov` - one probe of a GeneReviews chapter page, which returned a reCAPTCHA page; it was not bypassed and no Bookshelf page was used.
- `pubchem.ncbi.nlm.nih.gov` - PUG REST name-to-InChIKey lookups for intervention names that did not match a library name (compound names only), cached under `cache/pubchem/`.
- `ftp.ncbi.nlm.nih.gov` - GeneReviews index file (`pub/GeneReviews/`) and the public NCBI Literature Archive bulk file of GeneReviews (`pub/litarch/ca/84/gene_NBK1116.tar.gz`, 642 MB, open FTP without any gate), plus the LitArch file list.
