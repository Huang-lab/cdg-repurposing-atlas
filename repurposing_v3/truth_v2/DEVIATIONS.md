# Deviations

## Stage A (19 Nov 2026, before any treatment source was read)

- 17:05 local, amendment A1 to the L_nutr rule S1: Human-GEM exchange metabolites must also take part in an endogenous metabolic reaction.
  Reason: Human-GEM carries drug exchanges (metformin, paracetamol) that are not nutrients or endogenous metabolites.
- 17:00 local, amendment A2 to rule S2: roles are inherited along is_a only for mammalian metabolites.
  Reason: ChEBI places vitamin roles on classes (thiamine is_a vitamin B1 is_a B vitamin), so direct roles missed most vitamins, while unrestricted inheritance added hundreds of synthetic vitamin D analogues and inorganic salts.
- Amendment A3: isotope-labelled ChEBI entities are excluded (deuterated amino acids appeared as separate items).
- Amendment A4: Repurposing Hub drugs are matched to ChEMBL parents by exact name before InChIKey, because hub sample InChIKeys are often of salt forms; this removed about 570 duplicate hub-only records.
- A bug in the polymer filter (formula ending in "n") had removed Zn and Mn; fixed to look for ")n".
- ChEBI release 257 has no "trace element" or "dietary supplement" role; mineral nutrient, micronutrient and nutraceutical cover them.
- MONDO `mondo.obo` carries gene links as `has_material_basis_in_germline_mutation_in` with identifiers.org HGNC IRIs, not as `RO:0004003`; the parser reads that form.
- The Treatable-ID 2021 gene list is in Table 2 ("Overview of 116 treatableIDs and diagnostic tests"), not Table 1 (definitions and search terms); only its gene column was read in Stage A.
  One token, "MT-CPO2", did not map to HGNC and was dropped.
- 27 Orphanet gene symbols for unnamed loci (for example SPG14, DYT13) have no approved HGNC gene and were dropped.
- Known redundancy kept by rule: hydrates and salts of one mineral (for example several manganese(II) sulfate hydrates) are separate L_nutr items, because InChIKeys of multi-component substances differ and no structure toolkit is used to strip water.

## Stage B

- NCBI Bookshelf chapter pages answer automated requests with a reCAPTCHA page.
  This was not bypassed.
  GeneReviews chapters were instead read from the public NCBI Literature Archive bulk file on the open FTP server (`gene_NBK1116.tar.gz`, JATS NXML), which needs no login or challenge; the coordinator's note to use other open sources was followed in spirit, and this source is the same publisher text.
- GeneReviews chapters were read by five helper agents working offline from the cached NXML under one written brief (`work/GR_EXTRACTION_BRIEF.md`); every row they produced was checked mechanically against the cached text and then reviewed by the truth builder (see `SELF_QA.md`).
- Treatable-ID 2021 Table 3 rows that list "arginine or citrulline" for all urea cycle disorders were not turned into pairs where the compound is upstream of the block or is the accumulating substrate (arginine and citrulline in ARG1, citrulline in ASL and ASS1); they are in `rejected_candidates.csv` with the reason.
- Thiamine for pyruvate dehydrogenase deficiency (Table 3 row 172) was given only to PDHA1 and PDHB (the E1 subunits that bind thiamine pyrophosphate), not to DLAT, DLD and PDHX, because the rule "mechanism-matched" overrides "each causal gene" here.
- The MELAS row of Treatable-ID 2021 lists 14 mitochondrial genes; one token, "MT-CPO2", is a typo in the source and was dropped rather than guessed.
- ChEMBL drug_indication records were linked to genes through MONDO (inborn error of metabolism subtree, xrefs to MeSH and EFO, then `has_material_basis_in_germline_mutation_in`); the gene link is in `notes`, because the ChEMBL record itself names only the disease.
  Only approved indications (max_phase_for_ind 4) became positive_strict rows; phase 3 records went to `rejected_candidates.csv`, because reaching phase 3 does not show benefit.
  Records mapped through the vague term "movement disorder" were ignored.
- Salt forms named by a source (for example trientine hydrochloride, migalastat hydrochloride, fosdenopterin hydrobromide) are mapped to the parent compound in L_drug through `work/map_overrides.csv`.
- The 2012 and 2014 Treatable-ID papers were not fetched for cross-checks; the 2021 review and GeneReviews already gave more than the target counts, and time was spent on review instead.
- Open PMC reviews (source priority 4) were not used for the same reason.
- One helper agent (G4) wrote a temporary build script in the session scratchpad outside `truth_v2/` (`scratchpad/g4tmp/`); it contains no data beyond its own output and was not used by any pipeline step.
- Review overrides: 19 helper rows were dropped or relabelled after review (peptides that are not small molecules, generic drug cautions not tied to the defect, carnitine where the chapter restricts it to proven deficiency, one row whose source says there is no conclusive information, and two relabels); see `work/review_overrides.csv`.
- Genes that are approved HGNC symbols but outside the frozen universe (COQ8B, LSR, THAP11, ZNF143) are kept in the truth table and noted, and count as not covered.
