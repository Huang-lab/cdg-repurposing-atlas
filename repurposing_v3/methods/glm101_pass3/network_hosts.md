# Network hosts contacted (pass 3)

- cdn.ncbi.nlm.nih.gov: five public figure images of PMC11166087 (Budhraja et al. 2024), 2026-11-19, User-Agent generic-client, 5 requests one second apart, all HTTP 200.
- pypi.org and files.pythonhosted.org (through uv): the pinned Python packages of `requirements.lock.txt`.

The supplement mmc1.pdf and mmc2.xlsx and the paper HTML were read from the pass 2 copies under `proteomics/data/`, without a new download.
- www.ebi.ac.uk: QuickGO human annotations of GO:0006695 and GO:0045540 for the exclusion list, 2026-11-19, 4 requests (2 refused with HTTP 400 for a wrong page-size parameter, 2 successful).

No other host was contacted.
