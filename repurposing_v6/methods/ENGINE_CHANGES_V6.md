# Engine and Nutrient Method Changes in Version 6

This document records every bug fix applied across the four approved-drug engines and the clean-nutrient builders in `repurposing_v6/methods/`.
Each engine runs deterministically across `PYTHONHASHSEED` values on the full 20,277-gene human protein-coding universe (`repurposing_v5/shared/gene_universe_v5/gene_universe_v5.csv` plus benchmark disease genes, 20,360 genes total).
Rule counts reported below are descriptive diagnostics computed on the development (`truth_v4_dev.csv`) and spent block B (`truth_v4_v3B_regression.csv`) labels only, never on block C or block D.
Every computational score remains an unvalidated bench hypothesis rather than a clinical recommendation.

## Summary of Engine Diagnostics on Development and Block B Labels

| Engine | Version 4 scored pairs | Version 4 true pairs (hit rate) | Version 5 scored pairs | Version 5 true pairs (hit rate) | Version 6 scored pairs | Version 6 true pairs (hit rate) | Version 4 CDG rows | Version 5 CDG rows | Version 6 CDG rows |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Metabolic drug (`metabolic_drug`) | 1,301 | 69 (5.30%) | 1,231 | 69 (5.61%) | 1,098 | 69 (6.28%) | 290 | 219 | 62 |
| Target and chaperone (`target_chaperone`) | 195 | 20 (10.26%) | 194 | 20 (10.31%) | 133 | 19 (14.29%) | 2 | 1 | 0 |
| Pathway suppressor (`suppressor_drug`) | 132 | 3 (2.27%) | 132 | 3 (2.27%) | 95 | 2 (2.11%) | 8 | 8 | 0 |
| Paralog and transcriptional (`paralog_tx`) | 3,859 | 4 (0.10%) | not run | not run | 5,745 | 8 (0.14%) | 2,484 | not run | 1,938 |

## 1. Metabolic Approved-Drug Engine (`metabolic_drug_v6`)

Version 6 carries forward all six version 5 repairs (sorted BFS traversal for hash-seed invariance, whole-token ChEMBL action matching, unbiased identifier tie-breaking, restriction of `M1_reactome` to the Reactome Metabolism tree, leaving-group `BY_PRODUCT_CHEBI` and `DEGRADATIVE_GENES` exclusions, and removal of skeleton-borrowed stereoisomer mechanisms) and fixes four structural biochemical bugs that remained in version 4 and version 5:

1. **Promiscuous Human-GEM homology-dump reactions (`> 15` genes) no longer seed false sphingolipid substrate-reduction paths.**
   In `Human-GEM`, legacy reactions `R_MAR00924` (22 genes) and `R_MAR00925` (28 genes) attach unrelated N-glycan, O-mannose, O-fucose, and proteoglycan transferases (`STT3B`, `B3GLCT`, `POMGNT1`, `B4GALT7`, `PIGZ`) to `digalactosylceramide` synthesis.
   Both version 4 and version 5 traversed backward from `digalactosylceramide` to `UGCG` and proposed glucosylceramide synthase inhibitors (`eliglustat` and `miglustat`) for those non-glycosphingolipid CDG disorders.
   `metabolic_drug_v6` restricts a gene's starting reaction set to specific reactions with at most 15 genes whenever the gene has at least one specific reaction (`active_rids = [r for r in rids if len(reactions[r]["genes"]) <= 15] or rids`), preserving true multi-member families such as the 15-gene mucin `GALNT` Tn-antigen reaction while eliminating `eliglustat` and `miglustat` on `STT3B`, `B3GLCT`, `POMGNT1`, and `B4GALT7`.
2. **Biosynthetic donor pools, dolichol lipid carriers, and glycolytic hexose-phosphates (`M1_PRECURSOR_HUBS`) stop backward `M1` starvation.**
   Backward `M1` traversal assumes that depleting an upstream precursor relieves toxic substrate accumulation, which is valid for catabolic blocks (`FAH`, `ALDOB`, `GBA`) but self-sabotaging when the traversed metabolite is a shared biosynthetic donor or rate-limiting lipid carrier.
   Version 5 still walked backward across `PI pool` and `myo-inositol` (`PIGA -> IMPA1 -> lithium`), across `di-trans,poly-cis-dolichal` (`DOLK`, `DPAGT1`, `DPM1`, `DPM2`, `DPM3`, `ALG5`, `POMT1`, `POMT2 -> SRD5A3 -> dutasteride/abiraterone`), across `farnesyl-PP` and `trans,trans,cis-geranyl-geranyl-pp` (`DHDDS`, `NUS1 -> FDPS -> bisphosphonates`), and across `fructose-6-phosphate` and `mannose-6-phosphate` (`MPI`, `PMM2`, `GFPT1`, `GNPNAT1`, `NANS -> acarbose/miglitol/voglibose`).
   Adding universal sugar nucleotides, `PI pool`/`myo-inositol`, dolichol/isoprenoid carriers, and central hexose-phosphates to `M1_PRECURSOR_HUBS` eliminates all of those precursor-starvation false positives while keeping all 69 true positive pairs on `dev_v4 + v3_B_regression`.
3. **Internal multi-step intermediates and upstream feeder enzymes are excluded from `M1` and `M2`.**
   Subtracting a gene's own reaction products (`subs_g_all - prods_g_all`) prevents reversible internal steps of multi-functional enzymes such as `CAD` (`(S)-dihydroorotate`) from treating downstream `DHODH` inhibitors (`leflunomide`, `teriflunomide`) as upstream substrate-reduction leads.
   In `M2_humangem_branch_shunt`, enzymes that produce any required substrate of the deficient enzyme in another step (such as two-step `FDPS` consuming `isopentenyl-pPP` to synthesize `farnesyl-PP` for `DHDDS` and `NUS1`) are no longer treated as competing branches, leaving `lonafarnib` (`FNTA` farnesyltransferase shunt) as the sole metabolic drug hypothesis on `DHDDS` and `NUS1`.
4. **Biosynthetic and glycogen-mobilization pathways are excluded from `M1_reactome_pathway_inhibitor`, and systemic CDG eligibility filters `cdg198_hits.csv`.**
   `BIOSYNTHETIC_MOBILIZATION_PW_RX` stops `M1_reactome_pathway_inhibitor` from proposing `GAA` alpha-glucosidase blockers (`miglitol`, `voglibose`) in `PGM1-CDG` glycogenolysis or `UMPS` blockers (`azaribine`) in `CAD-CDG` pyrimidine biosynthesis.

## 2. Target and Pharmacological Chaperone Engine (`target_chaperone_v6`)

`target_chaperone_v6` carries forward whole-token bioactivity action parsing, stereoisomer-safe mechanism filtering, unbiased identifier tie-breaking, and full 20,277-gene coverage, and fixes two remaining defects:

1. **Withdrawn and non-systemic topical antifungal/antiseptic entries are excluded from `T1c` ligand-chaperone promotion.**
   In version 5, the sole CDG row of `target_chaperone_v5` was `GALE -> haloprogin` (`T4:01535`, ATC `D01AE11`), a withdrawn topical halogenated antifungal whose empty-action ChEMBL bioactivity row fired `T1c_orthosteric_chaperone_hypothesis`.
   `drug_groups_v6.py` flags withdrawn agents, cytotoxic/immunosuppressive classes (`L01*`, `L04A*`), endocrine sex/pituitary/corticosteroid hormones (`G03*`, `H01*`, `H02*`, `H03*`), and non-oral topical `D01A*`/`D08A*` antiseptics and antifungals, removing `haloprogin` and increasing `dev_v4 + v3_B_regression` precision from 10.31% (20/194) to 14.29% (19/133).
2. **Case-insensitive gene-symbol matching covers `C18orf32` and `SMN1`.**
   Replacing version 4's uppercase-only symbol regex with `gene_universe_v5.csv` restores mixed-case HGNC symbols across all target and cascade rules.

## 3. Pathway Suppressor Engine (`suppressor_drug_v6`)

`suppressor_drug_v6` fixes the physical-interaction bug identified in the audit of version 5 (`suppressor_drug_v5`):

1. **`S1_ppi_or_complex_activator` requires physical binding or shared complex evidence (`cpx > 0`, `exp > 0`, or `org > 0`) rather than `STRING_db` pathway co-annotation.**
   In both version 4 and version 5, all surviving CDG rows of `suppressor_drug` (`CAD -> carglumic acid` via `CPS1`, `GALM/A4GALT -> migalastat` via `GLA`, `ALDOB/CANT1 -> mitapivat` via `PKLR`) arose solely from `STRING_db` KEGG metabolic pathway co-annotation (`db > 0.7`, `cpx = 0`, `exp = 0`), falsely treating non-interacting enzymes in adjacent pathways as physical complex partners.
   Requiring physical complex or experimental interaction support and excluding non-complex paralogs removes all 8 false CDG rows while retaining physical complex and OmniPath antagonist suppressor rules (`S0`, `S1`, `S3`).

## 4. Paralog and Transcriptional Upregulation Engine (`paralog_tx_v6`)

Version 5 dropped `paralog_tx_v4` entirely instead of repairing its paralog mapping and signature hygiene bugs.
`paralog_tx_v6` restores transcriptional own-gene (`TX1`) and compensating isoenzyme (`TX2`) upregulation as an explicit exploratory tier (`Tier_C`) with five bug fixes:

1. **Functionally compensating isoenzymes replace naive HGNC family pairs.**
   Version 4 paired any two members of an HGNC gene group up to 28 genes, falsely treating sequential non-redundant ER glycosyltransferases (`ALG3`, `ALG9`, `ALG12`), obligate multi-subunit complex components (`COG1-COG8`, `TRAPPC9/TRAPPC11`, `GET3/GET4`), distinct nucleotide-sugar transporters (`SLC35A1` CMP-Sia, `SLC35A2` UDP-Gal, `SLC35A3` UDP-GlcNAc), and single-step mitochondrial `CPS1` for 5-step cytosolic `CAD` as compensating paralogs.
   `paralog_tx_v6` excludes ComplexPortal multi-subunit co-members (`<= 15` subunits), requires paralogs with EC annotations to cover at least half of the deficient enzyme's EC activities (`len(shared_ec) * 2 >= len(gene_ec)`), rejects pairs whose reactions in `Human-GEM` are disjoint, excludes non-compensating sequential/subunit families (`ALG*`, `COG*`, `TRAPPC*`, `GET*`, `VPS*`, `EXOC*`, `DPM*`, `PIG*`, `SLC35*`), and recovers `SMN1 <-> SMN2` from shared UniProt `Q16637`.
2. **Case-insensitive symbol lookup (`upper_to_sym`) covers `C18orf32` and all 20,277 human genes.**
3. **Version 3 library tie-breaking bias (`0.999 * score` on `not has_v3`) is removed** and replaced by `break_ties_by_identifier`.
4. **Connectivity-unified stereoisomer-safe drug grouping (`drug_groups_v6`)** prevents systemic endocrine hormones (`estradiol`, `testosterone`, `dexamethasone`, `hydrocortisone`), `L01*`/`L04A*` cytotoxics/immunosuppressants, and withdrawn drugs from appearing in CDG exploratory hypotheses.
5. **On `dev_v4 + v3_B_regression`, true positive hits double from 4/3,859 (0.10%) in version 4 to 8/5,745 (0.14%) in version 6**, while false CDG rows fall from 2,484 to 1,938 across 134 CDG genes (29 genes with true isoenzyme `TX2` support).

## 5. Clean Nutrient Builders (`nutrients_v6`)

`build_nutrients_v6.py` repairs three defects in the mapped cofactor and flux-bypass nutrient inputs and separates organic from metal cofactor channels so generic divalent metal keywords cannot drown out specific metabolic bypasses:

1. **Leaving-group by-products (`BY_PRODUCT_CHEBI`, 55 rows) and degradative-enzyme cleavage products (`DEGRADATIVE_GENES`, 9 rows) are removed** from cofactor supply scoring (fixing Defect 51).
2. **Glycosyltransferase acceptor-substrate false positives (`B4GALT1 + N-acetylglucosamine`, 2 rows) and disqualified own-route substrates (`PMM2 + mannose`, `GALT/GALK1/GALE + galactose`) are zeroed or penalized** using `donor_pairs_v5.csv` (fixing Defect 40).
3. **Separate `cofactors_organic_v6`, `cofactors_metal_v6`, and `flux_bypass_v6` tables** allow the ordinal nutrient stacker (`stack_v6.py`) to learn distinct weights for specific organic bypasses (`mannose` on `MPI`, `fucose` on `SLC35C1`, `uridine` on `CAD`, `galactose` on `SLC35A2`/`PGM1`) versus generic divalent metal cofactors, while `donor_loading_cdg_v6.csv` retains all 40 candidate transporter and transferase donor-loading pairs across 38 CDG genes.
