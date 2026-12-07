# Known Defects and Scientific Limits of Version 6 (`KNOWN_DEFECTS.md`)

Every consumer of `repurposing_v6` should read these open limitations before interpreting any table row or benchmark figure.
Every lead in version 6 is an unvalidated bench hypothesis and never medical advice.

## 1. No Fresh Unblinded Benchmark Block Exists in Version 6

1. **Block C (`sealed_C`, 44 drug pairs across 24 non-metabolic disease clusters) and Block D (`sealed_D`, 21 drug pairs and 16 nutrient pairs across metabolic disorders) were already opened once in versions 4 and 5.**
   Although `repurposing_v6` enforces in code (`paths_v6.MAY_READ_USED_BLOCKS`) that only `score_v6.py` reads `sealed_C` or `sealed_D` after `PROTOCOL_FROZEN_V6.json` is written, the repository already contained the version 4 and version 5 post-mortem analyses when version 6 was designed.
   Consequently, all Block C and Block D numbers in version 6 measure regression stability and bug-fix behavior rather than prospective blind validation.
2. **Statistical power on Block D remains low.**
   With 21 covered drug pairs (12 clusters) and 16 covered nutrient pairs (6 clusters, below the 20-pair `G1_power` gate), neither `D_v6_approved_devonly` (`verdict = not validated`) nor `N_v6_nutr_devonly` (`verdict = inconclusive (power)`) validates prospective discovery on unseen metabolic diseases.

## 2. Most Approved-Drug Coverage Still Comes From Exploratory Cell-Line Signatures (`Tier_C`)

1. **Of the 144 CDG genes with Track A approved-drug leads, 43 carry published CDG evidence or mechanistic pathway/target leads (`Tier_E`, `Tier_A`, or `Tier_B`), whereas 101 carry only exploratory transcriptional/paralog leads (`Tier_C`).**
2. **Standalone `paralog_tx_v6` achieved 0 top-10 hits on Block B, Block C, and Block D (`hit_rate = 0.14%`, 8 of 5,745 pairs on `dev_v4 + v3_B_regression`).**
   Raising mRNA levels in immortalized cancer cell lines (`LINCS` and `GEO`) frequently reflects cell-stress or off-target responses and does not guarantee increased protein abundance, proper ER/Golgi folding, or restored glycosylation in patient cells.

## 3. Upstream Substrate-Reduction and Transferase Donor-Loading Limits

1. **Upstream metabolic inhibitors (`M1`, 1.7%-3.2% hit rate) and branch shunts (`M2`) remain much lower-precision hypotheses than direct product or cofactor supply (`M3`, 20.9%-24.3% hit rate).**
   Even after `M1_PRECURSOR_HUBS` removes shared donor-sugar and dolichol starvation paths, inhibiting an upstream enzyme in glycosphingolipid or polyol metabolism (such as `eliglustat` on `ST3GAL5` or `B4GALNT1`, where downstream gangliosides are already depleted while upstream precursors accumulate) requires careful biochemical evaluation.
2. **Transferase donor-loading (`Tier_B_Donor_Loading_Transferase_Or_Support`) assumes that raising intracellular donor concentration improves residual catalytic flux (`Km` rescue).**
   It cannot rescue complete catalytic null alleles and depends on oral bioavailability, intact activation enzymes, and intact Golgi transport.

## 4. Literature Grading, Drug Catalogs, and Safety Label Boundaries

1. **CDG literature evidence (`Tier_E`) was harvested from PubMed titles/abstracts and ClinicalTrials.gov records and graded under automated rubrics in version 5.**
   Full texts were not systematically read, 1 of 345 cited records (`PMID:43010644` / preprint or unindexed record) did not resolve in the automated title/abstract check, and no clinical CDG specialist or glycosylation biochemist has audited the combined version 6 tables.
2. **Not every approved-drug entry in `L_drug_approved_v4.csv` is confirmed by ChEMBL 35 `max_phase == 4`.**
   Rows carrying `approval_basis = v3_library_or_repurposing_hub` come from older repurposing catalogs and may represent regional, discontinued, or salt-specific products; always verify current human formulation availability.
3. **Safety grades (`S1` to `S3`) summarize United States DailyMed labels, ChEMBL boxed warnings, DILIrank, and NAM upper intake limits only.**
   Grade `S1` or `S2` means no automated trigger fired in those specific US tables, never that an intervention is safe in pediatric or multisystem CDG patients; no dose, route, or clinical schedule is implied anywhere in this package.
4. **20 of the 198 CDG genes still have zero rows across Track A, Track B, and published CDG interventions** (including poorly characterized structural/trafficking genes such as `C18orf32`).
