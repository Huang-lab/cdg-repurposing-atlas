# Hosts contacted

All requests used a generic client string, carried no project description, no personal name and no email address, and sent only public identifiers (gene symbols, compound names, PMIDs, PMCIDs, DOIs and neutral search terms).
No gate was bypassed, no login or key was used, and every response is cached on disk under `downloads/`, so a rerun needs no network.

| Host | Why | Calls |
| --- | --- | --- |
| www.ebi.ac.uk (Europe PMC REST) | literature search and open-access full text in JATS XML | 47 searches, 19 full-text requests |
| eutils.ncbi.nlm.nih.gov (NCBI E-utilities) | PubMed search, PubMed abstracts and PMC full text, after Europe PMC became slow and unreliable | 4 abstract batches, 24 PMC full-text requests, 23 searches (same cache) |
| pubchem.ncbi.nlm.nih.gov (PUG REST) | molecular weight of efavirenz, used to convert plasma concentrations to micromolar | 1 |

A timing note that belongs in the record: Europe PMC responses slowed to 16 seconds and one request hung for more than 25 minutes before I stopped my own curl process, which is why the fetchers were moved to NCBI E-utilities (typical response 0.3 seconds).
Both caches are kept.
Request rate stayed below 2 per second per host, with a 0.5 to 0.6 second sleep before each uncached request.
