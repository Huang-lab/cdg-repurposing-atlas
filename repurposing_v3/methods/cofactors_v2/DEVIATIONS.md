# Deviations (cofactors_v2)

Times are local (EST), 2026-11-19.

- 16:40, universe: `shared/library_v2/gene_universe.csv` did not exist, so Stage 1 used the interim universe allowed by the brief (Human-GEM 2.1.1 genes plus CDG genes, 2,934 genes).
  The genes of inherited metabolic disorders that the frozen universe will add are not yet covered; `fetch_v2.py universe` switches to the frozen file automatically and `fetch_v2.py uniprot` fetches only the missing accessions.
- 16:50, reaction sides: the first attempt mapped UniProt reaction terms to ChEBI ids by position.
  A check showed UniProt lists the ids sorted by number (positional and name mapping agreed in only 33 of 1,022 fully named reactions), which had put SAM on the product side of methyltransferases.
  Replaced by the Rhea master equation (`rhea-reactions.txt.gz`, an extra source not named in the brief but implied by "Rhea reaction participants").
- 16:52, pathway reaction rule: the first version counted CoA released by acyl-CoA hydrolases and SAM transferred by methyltransferases as cofactor pathway (1,077 records).
  Added the carrier-release test and the attachment whitelist (28 synthesis or release records remain); both rules are general and tested on genes outside the truth set.
- 16:58, reactions without a UniProt physiological direction (2,724 participant rows): the written orientation is kept and flagged `as_written`; PMM2 is an example where the written orientation is the reverse of physiology, so Stage 2 must down-weight `as_written`.
- 16:59, safety sources: the NIH ODS fact sheets returned HTTP 403 and the NCBI Bookshelf DRI tables returned a reCAPTCHA page; neither was bypassed.
  The EFSA UL overview (version 11, August 2025) was used instead; it gives no value for cobalt, heme, CoQ10, lipoate, SAM, molybdopterin, BH4, carnitine, glutathione or sulfate (`not_in_source`).
- Environment: `pypdf==5.1.0` was added to the lock to read the EFSA PDF.
- ClinVar: 780 pathogenic missense variants were dropped because the RefSeq residue did not match the UniProt canonical residue (isoform differences); no liftover between isoforms was attempted.
- AlphaFold: 12 structure targets of the first pass (366 in the final pass) had no full-length model whose accession matched; their Km rows use the sequence window only.
  Models whose sequence differs from the current UniProt sequence are not used.
- Not reached in Stage 1: Human-GEM reactions as a second source of products for genes without UniProt catalytic activity (the metabolic agent covers the network); PDB experimental structures (AlphaFold only); a control null for the Km layer (enrichment near any functional site, for example substrate binding sites, which would show whether cofactor sites are special).
- 17:20, Stage 2a: the frozen universe (3,395 genes) replaced the interim one; UniProt entries of the interim-only genes stay in the cache but are ignored.
- 17:30, Stage 2a: the first smoke test missed SLC39A8 manganese because library metals are atoms and salts (CHEBI:18291 manganese atom) that ChEBI does not link to the ion forms UniProt uses; rule V2-5 was added and logged in MOTIVATED_BY_TRUTH.csv (MPR on CDG-33 went from 0.401 to 0.303).
- Stage 2a: inhibitory evidence cannot be ranked below unscored pairs by the shared scorer, so negative-score pairs are not listed; the contraindication side therefore has no effect on ranks.
- Stage 2a: `hits.csv` shows one member per equivalence group so that salts and hydrates do not fill the top 10.
- Stage 2b: four rules were written after reading the untuned dev misses and contraindicated pairs (MOTIVATED_BY_TRUTH.csv); leave-one-cluster-out protects only the weight choice, not the rule choice.
- Stage 2b: the tuner re-implements the scorer's percentile locally; its in-sample MPR (0.359) equals the official scorer's.
- Stage 2b: the remaining large dev misses are cross-gene treatments with no mechanistic link in the gene's own annotation (cholate for PEX genes, carnitine, betaine and folate for cobalamin genes, glucose for fatty-acid oxidation defects); they were left unscored rather than adding popularity-like rules.
