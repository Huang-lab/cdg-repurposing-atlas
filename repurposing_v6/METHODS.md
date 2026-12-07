# How Version 6 Works (`METHODS.md`)

For non-commercial research use only.
Every entry produced by version 6 is a laboratory hypothesis and never medical advice.

## 1. Two Candidate Tracks and Gene Universe

Version 6 scores the frozen candidate libraries of version 4 across all 20,277 human protein-coding genes in `gene_universe_v5.csv` (including mixed-case `C18orf32` and `SMN1`):

1. **Track A (Approved Human Drugs)**: 4,398 rows in `L_drug_approved_v4.csv` (3,522 equivalence groups).
2. **Track B (Clean Supplementable Nutrients)**: 356 rows in `L_nutr_clean_v4.csv` (232 equivalence groups).

## 2. Five Bug-Fixed Computational Channels

1. **Metabolic Pathway Engine (`metabolic_drug_v6`)**: traverses `Human-GEM` and `Reactome` metabolism pathways to score direct reaction products and vitamin cofactors (`M3`), competing branch shunts (`M2`), and upstream substrate-reduction inhibitors (`M1`).
   Version 6 removes promiscuous `> 15`-gene homology-dump reactions (`R_MAR00924`, `R_MAR00925`), blocks backward `M1` starvation across shared sugar nucleotides, dolichol carriers, phosphatidylinositol/myo-inositol pools, and glycolytic hexose-phosphates (`M1_PRECURSOR_HUBS`), subtracts internal multi-step products, and excludes upstream feeder enzymes from `M2` branch shunts.
2. **Target and Pharmacological Chaperone Engine (`target_chaperone_v6`)**: aligns ChEMBL mechanism and bioactivity records against loss-of-function or gain-of-function disease direction (`T1a`, `T1c`, `T2`, `T3`), using whole-token action matching, stereoisomer-safe grouping, and non-oral topical antiseptic/antifungal exclusions.
3. **Pathway Suppressor Engine (`suppressor_drug_v6`)**: scores curated loss-of-function repressors (`S0`), physical-complex or experimental binding-partner activators (`S1`, requiring `cpx > 0`, `exp > 0`, or `org > 0` rather than pathway co-annotation), and two-hop OmniPath signaling suppressors (`S3`).
4. **Cell-Line Transcriptional and Compensating Isoenzyme Engine (`paralog_tx_v6`)**: scores approved drugs whose LINCS or GEO perturbation signatures upregulate the deficient gene (`TX1`) or a functionally compensating backup isoenzyme (`TX2`, restricted to paralogs that are not co-complex subunits, cover at least half of annotated EC activities, and do not catalyze disjoint `Human-GEM` reactions).
5. **Clean Nutrient Channels (`nutrients_v6`)**: separates specific organic cofactors (`cofactors_organic_v6`), `Human-GEM` flux-bypass nutrients (`flux_bypass_v6`), divalent/trace metal annotations (`cofactors_metal_v6`), and candidate transporter and transferase nucleotide-sugar donor precursors (`donor_loading_cdg_v6.csv`), after removing leaving-group by-products, degradative-enzyme cleavage products, and glycosyltransferase acceptor substrates.

## 3. Layer-Split Sign-Constrained Ordinal Ranker (`stack_v6.py`)

Instead of pooling high-precision direct supply (`M3`, 24.3% hit rate on development and Block B) with low-precision upstream inhibition (`M1`, 1.7% hit rate) or pooling specific organic cofactors (13.1% hit rate) with divalent metal keywords (2.0% hit rate), `stack_v6.py` encodes each channel separately as zero-anchored `[0, 1]` excess-over-unlisted features.
Box-constrained L-BFGS-B optimizes an exact pairwise RankNet objective (`positive > unlabelled > contraindicated`) across 8 disease-cluster cross-validation folds over `C in [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]` and `lambda_safe in [0.5, 1.0, 3.0]`.
Upper bounds cap `paralog_tx_v6` (`<= 0.60`) and `cofactors_metal_v6` (`<= 1.20`) so exploratory transcriptional or metal-keyword hits never outrank validated biochemical supply or flux bypasses.
When ranking candidates for the 198 CDG genes, the gene-agnostic popularity weight (`prior:popularity`) is set to zero (`scores_gene_specific.csv.gz`), and zero gene-specific predictions are truncated.

## 4. CDG Eligibility Exclusions, Verified Literature, Safety Grades, and Safeguards

1. **Systemic CDG Drug Eligibility (`drug_groups_v6.py`)**: excludes cytotoxic antineoplastics (`L01*`), immunosuppressants (`L04A*`), systemic sex, pituitary, thyroid, and corticosteroid hormones (`G03*`, `H01*`, `H02*`, `H03*`) from blind predictions, withdrawn drugs, veterinary/pesticide/reagent entries, non-oral topical antiseptics and `D01A*` antifungals, and skeleton-only stereoisomer matches.
2. **Verified CDG Clinical and Laboratory Overlay**: integrates checked PubMed and ClinicalTrials.gov records from `repurposing_v5/atlas_v5/cdg_198_treatment_hypotheses_v5.csv` into `Tier_E_Verified_CDG_Evidence` (causal patient or laboratory rescues, ranked first) and `Tier_E_Symptom_Management_CDG_Report` (symptom-directed reports, ranked after causal mechanistic tiers and ahead of `Tier_C`).
3. **Tried-or-Avoid and Self-Sabotage Safeguards (`cdg_198_tried_or_avoid_v6.csv`)**: removes all 39 clinical-trial futilities, harm reports, restricted dietary sugars, and conflicting-evidence pairs from version 5 (propagated across chemical equivalence groups and pyranose/furanose ring synonyms) plus 29 biochemical self-sabotage pairs quarantined by `curation_v6.py`.
4. **Structured S1-S4 Safety Grading**: evaluates every Track A and Track B row with `repurposing_v5/shared/safety_v5/grade_v5.py`, flagging FDA boxed warnings, disease-organ toxicity overlaps, DILIrank liver-injury concerns, nutrient upper intake limits, and missing US labels (`S3`).
