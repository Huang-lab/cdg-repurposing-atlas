# Network hosts contacted (accumulation_v2)

All requests used the user agent `generic-client` (or the default agent of the package installer), carried only public identifiers (ChEMBL paging parameters, ChEMBL target ids) and are cached on disk.
No request contained a project description, a person's name or an e-mail address.

| host | reason |
| --- | --- |
| www.ebi.ac.uk | ChEMBL REST API: all drug-mechanism records (8 pages of 1,000) and the target records of the mechanism targets that the release mapping file does not resolve to a single protein (12 pages of 40); at most 1 request per second |
| pypi.org, files.pythonhosted.org | installation of the pinned Python packages into the per-task virtual environments with `uv pip install -r requirements.lock.txt` |

Local inputs copied from sibling folders (no network): the frozen extended model and patch (`metabolic_v2`), the ChEMBL release 37 UniProt mapping file and the Human-GEM v2.1.1 gene, metabolite and reaction tables (`metabolic`, `metabolic_v2`), and the shared libraries and dev truth (`shared`).
