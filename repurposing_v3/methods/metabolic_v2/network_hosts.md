# Network hosts contacted (metabolic_v2)

All requests used the User-Agent `generic-client`, carried only public identifiers, and are cached under `data/`.

| host | reason |
| --- | --- |
| rest.uniprot.org | one stream download of reviewed human UniProtKB entries (catalytic activity, cofactor, EC, Rhea, location) |
| rest.genenames.org | HGNC symbol to Ensembl gene id for genes absent from Human-GEM and from the CDG universe file |
| eutils.ncbi.nlm.nih.gov | PubMed abstracts for the literature-backed patch rows (1,5-AG6P, ribitol, fucose uptake, SLC39A8) |
