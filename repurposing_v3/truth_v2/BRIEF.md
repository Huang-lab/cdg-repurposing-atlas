# Brief: universe, libraries and external truth builder

Read `shared/COMMON_BRIEF_V2.md` and `shared/SPEC_BENCHMARK_V2.md` first.
You do not build a prediction method, and you never look at any method's output.
Your products are the evidence base that every method will be judged on, so correctness and traceability matter more than volume.

One exception to the write rule: Stage A may write into `shared/library_v2/` (and nowhere else outside your directory).

## Stage A: gene universe and libraries (labels-free). Do this first.

Rule: nothing you use in Stage A may come from a treatment label.
Do not include a compound because it is a known treatment.
Do not read `shared/truth_set.csv` during Stage A.
Write the inclusion rules down in `truth_v2/LIBRARY_RULES.md` before you build.

1. `shared/library_v2/gene_universe.csv`
   - Columns: `hgnc_symbol, hgnc_id, ensembl_gene_id, uniprot_acc, in_cdg198, in_humangem, imd_gene, default_direction, sources`.
   - Members: the 198 CDG genes (`shared/cdg_gene_universe_v2.csv`), every gene in Human-GEM v2.1.1 (the model and its `genes.tsv` are cached in `metabolic/data/`, which you may read and copy), and every gene associated with an inherited metabolic disorder in an open source (Orphanet via Orphadata product files and the ICIMD or MONDO "inborn error of metabolism" subtree, plus the genes in Table 1 of the Treatable-ID 2021 review, only as a gene list without treatments).
   - `default_direction`: `LoF` unless an open source (MONDO, Orphanet inheritance and mechanism) says otherwise; for the 198 CDG genes copy `desired_therapeutic_direction` semantics from `shared/cdg_gene_rescue_map.csv` (restore means LoF).
2. `shared/library_v2/L_nutr.csv`
   - Interventions that can be supplied as nutrient, vitamin, cofactor, metal or other trace element, amino acid, nucleoside or nucleobase, monosaccharide or sugar derivative, fatty acid, ketone, carnitine-type compound or other endogenous metabolite.
   - Inclusion rule, fixed before you look at any treatment source: metabolites with an exchange reaction in Human-GEM that map to a ChEBI id, plus ChEBI entities with a role of nutrient, vitamin, micronutrient, mineral nutrient, trace element, dietary supplement, cofactor, amino acid, nucleoside, nucleobase, monosaccharide, ketone body or fatty acid (ChEBI ontology is cached in `cofactors/data/`), restricted to small molecules with a PubChem record.
   - Columns: `intervention_id` (`N:<n>`), `name`, `chebi_id`, `pubchem_cid`, `inchikey`, `inchikey_connectivity`, `families`, `in_humangem_exchange`, `sources`.
3. `shared/library_v2/L_drug.csv`
   - Small-molecule drugs that are approved or in clinical development: the Broad Drug Repurposing Hub (latest release on its public download bucket; launched and phase 1 to 3), plus ChEMBL small molecules with `max_phase` of 1 or more (public REST, paged), mapped to PubChem and InChIKey.
   - Columns: `intervention_id` (`D:<n>`), `name`, `chembl_id`, `pubchem_cid`, `inchikey`, `inchikey_connectivity`, `max_phase`, `sources`.
4. The two libraries are disjoint on `inchikey_connectivity`; a compound that qualifies for both goes to L_nutr.
5. Write `shared/library_v2/LIBRARY_FROZEN.json` (counts, source versions and retrieval dates, SHA-256 of the three csv files, UTC time), then `SendMessage` to `main` with the counts and the path.
   After that message, do not change the three files.

## Stage B: external truth (labelled)

Goal: a sourced set of mechanism-matched treatments and contraindicated substances for treatable inherited metabolic disorders whose genes are NOT among the 198 CDG genes.

Sources, in priority order (all open, no logins):
1. Hoytema van Konijnenburg et al. 2021, Orphanet J Rare Dis 16:170, PMC8042729 (CC BY): the tables of 116 treatable intellectual-disability disorders with genes, treatments and evidence levels.
   Also its additional files if they are served without a gate, and the 2012 and 2014 Treatable-ID papers (PMC3458980; Leach et al. 2014 PMC4273454) for cross-checks.
2. GeneReviews chapters on NCBI Bookshelf for each disorder, to verify and enrich each pair (treatment and avoidance sections).
3. ChEMBL `drug_indication` (public REST) for Metabolism, Inborn Errors and descendants with `max_phase` 3 or more, mapped to genes through Orphanet or MONDO, adding only mechanism-matched drugs.
4. Open reviews (PMC) of treatable lysosomal, mitochondrial, peroxisomal, lipid and urea-cycle disorders, for pairs that the sources above lack.

Rules:
- Every row needs a source (PMID, DOI or URL) and a verbatim `quote` or table row that supports gene, intervention and label.
  No row from memory.
  Cache every source document under `truth_v2/cache/` and write `truth_v2/source_manifest.csv` (url, date, bytes, SHA-256).
- Fill the schema in `SPEC_BENCHMARK_V2.md` section 3.
  `positive_strict` for evidence levels 1 to 3, `positive_weak` for levels 4 and 5 or when the source says case reports only.
  `contraindicated` for an explicit restriction or avoidance of a substance (for example galactose in galactosemia, fructose in hereditary fructose intolerance, phenylalanine in PKU, leucine in MSUD); each needs its own quote.
  `symptomatic` for off-mechanism treatments, kept but not used for primary metrics.
  `no_benefit` only when a source states that the treatment was tried and failed.
- Mechanism-matched means the intervention acts on the biochemical defect (replace the product or a downstream metabolite, bypass the block, supply the cofactor or its precursor, lower the toxic substrate or block its production, scavenge the toxic metabolite, stabilise the protein, support uptake).
  Antiseizure drugs and the like are `symptomatic`.
- A disorder caused by several genes gives the pair to each causal gene.
- Interventions that are not a single compound (diets such as low-protein or ketogenic, enzyme replacement, gene therapy, transplantation) go to `truth_v2/private_out/rejected_candidates.csv` with the reason `not_a_compound` or similar.
  A restriction of one named substance is a `contraindicated` pair, not a rejected one.
- Map each intervention to the frozen libraries by ChEBI id, InChIKey connectivity layer or exact name.
  If it is not in L_nutr or L_drug set `library` to `out_of_library` and keep the row.
  Do NOT add anything to the frozen libraries.
- The 198 CDG genes are excluded from `truth_v2_all.csv`; list them in `truth_v2/private_out/cdg_overlap.csv`.
- Aim for at least 250 positive pairs over at least 100 genes and at least 40 contraindicated pairs.
  If the sources give fewer, report the real numbers and do not pad.

Outputs:
- `truth_v2/private_out/truth_v2_all.csv` (the coordinator will move it into a sealed location and delete your copy).
- `truth_v2/private_out/rejected_candidates.csv`, `truth_v2/private_out/cdg_overlap.csv`.
- `truth_v2/tests/verify_quotes.py` that checks, for every row, that the `quote` string occurs (after whitespace normalisation) in the cached source document, plus schema and duplicate checks.
  All rows must pass.
  Run it and keep its log.
- `truth_v2/README.md` with sources, rules, versions, dates, commands, and AGGREGATE counts only (by label, class, library, source, evidence level, covered/out-of-library); no gene-level label tables in the README or in your final report beyond five illustrative rows.
- `truth_v2/SELF_QA.md`: re-read a random 15% sample (at least 30 rows) against the cached source text, list any disagreement and how you fixed it.

When Stage B is done, `SendMessage` to `main` with the aggregate counts and the path, then give your final report.

## Stage C (only if Stage B is complete and you have time): adjacency baseline

`shared/library_v2/baseline_adjacency.csv.gz` with columns `gene, intervention_id, score`: score 1 if the intervention is a substrate, product or cofactor of an enzyme encoded by the gene in Human-GEM (use the reaction stoichiometry and the gene-protein rules, compartment-collapsed) or a UniProt cofactor or transported substance of the gene, mapped to the libraries by ChEBI; else 0 (omit zeros).
Do not use any truth label.
Document the rule in `truth_v2/BASELINE_RULES.md`.
