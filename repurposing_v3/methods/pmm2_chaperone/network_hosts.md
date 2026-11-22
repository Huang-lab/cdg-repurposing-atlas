# Hosts contacted

Every request used the generic User-Agent `generic-client`, no credentials, no cookies, at most 2 requests per second per host, and every response is cached under `data/raw/` with its SHA-256 in `data/manifest.tsv`.
No project description, person name or e-mail address was sent anywhere.
Queries contained only public gene symbols, UniProt and PDB accessions, compound names, PMIDs and DOIs.

| host | reason |
| --- | --- |
| www.ebi.ac.uk | Europe PMC REST API: literature search, abstracts and open full-text XML |
| api.openalex.org | open-access locations of the key papers (no key, no contact address sent) |
| digital.csic.es | institutional repository copies of open-access PMM2 papers (Segovia-Falquina 2022, Briso-Montiano 2022, Vilas 2020, Gamez 2018 and 2020) |
| repositorio.uam.es | tried for an accepted manuscript; it returned a login page, so nothing was used |
| patents.google.com | text of patent EP3275863A1, which names the screening hit of the 2017 PMM2 screen |
| www.biorxiv.org, api.biorxiv.org | open preprint on PMM2 conformational flexibility |
| onlinelibrary.wiley.com | free-to-read PDFs of two Human Mutation papers: HTTP 403, not retried, not bypassed |
| www.sciencedirect.com | open-access PDF of a Biochimie paper: HTTP 403, not retried, not bypassed |
| refubium.fu-berlin.de | repository copy of the same paper: it served a bot-check page, nothing was fetched past it |
| doi.org, linkinghub.elsevier.com | DOI redirect of a BBA paper (redirect page only) |
| rest.uniprot.org | UniProt record O15305 (PMM2 natural variants and features) |
| search.rcsb.org, data.rcsb.org, files.rcsb.org | RCSB PDB: structure search by UniProt accession, GraphQL ligand records, chemical component dictionary, coordinate files |
| alphafold.ebi.ac.uk | AlphaFold model AF-O15305-F1 (version 6) |
| pubchem.ncbi.nlm.nih.gov | PubChem PUG REST: SMILES of named drugs and tool compounds |
| s3.amazonaws.com | Broad Drug Repurposing Hub public download (data.clue.io bucket), release 2020-03-24 |
| api.github.com, github.com, codeload.github.com, release-assets.githubusercontent.com | AutoDock Vina v1.2.7 and Boost 1.87.0 release files (source archives and checksum files) |
| pypi.org, files.pythonhosted.org | Python wheels through `uv` (hashes pinned in `requirements.lock`) and the Meeko wheel |

Vina and the Meeko receptor preparation were run under a macOS sandbox profile that denies network access (`tools/nonet.sb`).
PDB2PQR, the RDKit steps and the Meeko ligand preparation were given local files only and were not sandboxed.
