# Benchmark and Ranking Protocol for Version 6 (`PROTOCOL_V6.md`)

This protocol fixes the inputs, feature groups, hyperparameter grids, safety constraints, and evaluation rules of `repurposing_v6` before scoring the benchmark blocks.
Every score produced by `repurposing_v6` is a research hypothesis for laboratory investigation and never a clinical treatment recommendation.

## 1. Status of Benchmark Blocks in Version 6

Version 6 introduces no new unblinded truth set and makes no claim of prospective blind validation on previously opened blocks:

1. **`dev_v4` (`repurposing_v4/benchmark/truth_v4/truth_v4_dev.csv`)**: in-sample development block used to fit `D_v6_approved_devonly` and `N_v6_nutr_devonly` via 8-fold leave-disease-cluster-out cross-validation.
2. **`v3_B_regression` (`repurposing_v4/benchmark/truth_v4/truth_v4_v3B_regression.csv`)**: spent regression check from version 3; combined with `dev_v4` only after benchmark scoring to fit the final CDG release rankers (`D_v6_approved_release` and `N_v6_nutr_release`) and to compute descriptive `layer_hit_rates_v6.csv`.
3. **`sealed_C` (`repurposing_v4/benchmark/truth_v4/sealed_C/truth_v4_sealed_C.csv`)**: **used, non-blind regression check** (opened once in version 4 on 29 Nov 2026 and checked again in version 5).
4. **`sealed_D` (`repurposing_v5/benchmark/truth_v5/sealed_D/truth_v5_sealed_D.csv`)**: **used, non-blind regression check** (built from DDIEM and opened once in version 5 on 30 Nov 2026).

Neither `sealed_C` nor `sealed_D` is read by any engine, nutrient builder, feature extractor, layer hit-rate script, or model trainer (`paths_v6.MAY_READ_USED_BLOCKS` permits only `paths_v6.py` and `score_v6.py`).
Because the repository already contains the version 4 and version 5 post-mortems on `sealed_C` and `sealed_D`, results on both blocks in version 6 measure regression stability and bug-fix impact rather than blind confirmatory proof.

## 2. Libraries, Universe, and Scorer

1. **Libraries**: `L_drug_approved_v4.csv` (4,398 approved-drug entries, 3,522 equivalence groups) for Track A and `L_nutr_clean_v4.csv` (356 clean supplementable nutrient entries, 232 equivalence groups) for Track B, scored with `equivalence_v4.csv` unchanged.
2. **Scoring universe**: `mendelian_druggable_universe_v6.txt` holds all human genes in `gene_universe_v5.csv` that are in `mendelian_druggable_universe_v4.txt`, in `CDG-198` (including `C18orf32`), in `uniprot_human_reviewed.csv.gz` with `has_uniprot_disease == "yes"` (including `SMN1`), in `in_v3_universe == "yes"`, or in `in_chembl_mech == "yes"`.
3. **No truncation of gene-specific predictions (Defect 44 fix)**: `stack_v6.py` writes every non-zero gene-specific prediction (`abs(s_specific) > 1e-9`) to both `scores_gene_specific.csv.gz` and `scores_long.csv.gz`, capping only the pure-popularity background (`abs(s_specific) <= 1e-9`) at 120 items per gene in `scores_long.csv.gz`.
4. **Scorer**: `repurposing_v4/benchmark/harness/score_v4.py` (wrapping the frozen `repurposing_v3/benchmark/harness/score.py`) is called unchanged with `nboot = 10000`, `nperm = 10000`, and `seed = 20261201`.

## 3. Layer-Split Ordinal Ranker (`stack_v6.py`)

`stack_v6.py` retains the zero-anchored sparse excess-over-unlisted encoding and box-constrained ordinal RankNet objective (`positive > unlabelled > contraindicated`) of `stack_v4.py`, with three structural upgrades:

1. **Expanded regularization grid (Defect 16 fix)**: 8-fold cluster-grouped CV searches `C_grid = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]` and `lambda_safe_grid = [0.5, 1.0, 3.0]` (`lambda_contra_ratio = 0.5`).
2. **Track A (`D_v6_approved`) layer-split features**:
   - `metabolic_supply_M3` (`M3_approved_product_or_cofactor`, `M3_reactome_pathway_metabolite`, `M3_contra_blocked_substrate`): direct product/cofactor supply and blocked-substrate penalties (`w_pos >= 0`, `w_neg <= 0`).
   - `metabolic_upstream_M1M2` (`M1_humangem_substrate_reduction`, `M1_reactome_pathway_inhibitor`, `M2_humangem_branch_shunt`): upstream substrate reduction and competing branch shunts (`w_pos >= 0`, `w_neg <= 0`).
   - `flux_accumulation_v5` (`FA_lever`): Human-GEM FBA accumulation inhibitor levers (`w_pos >= 0`, `w_neg <= 0`).
   - `target_direct_T1aT2` (`T1a_`, `T2_`, `T1_contra`): direct LoF pharmacological activator/chaperone, GoF blocker, and contraindicated inverse-direction penalty (`w_pos >= 0`, `w_neg <= 0`).
   - `target_indirect_T1cT3` (`T1c_`, `T1_mixed`, `T1_unresolved`, `T3_`): orthosteric ligand-binding and OmniPath signed cascade rules (`w_pos >= 0`, `w_neg <= 0`).
   - `suppressor_drug_v6` (`S0_`, `S1_`, `S3_`): physical-complex activator and OmniPath antagonist suppressor rules (`w_pos >= 0`, `w_neg <= 0`).
   - `paralog_tx_v6` (`TX1_`, `TX2_`): own-gene and compensating-isoenzyme transcriptional upregulation (`0 <= w_pos <= 0.60`, `w_neg <= 0`), bounded so exploratory LINCS perturbation signatures never outrank validated biochemical supply or direct target mechanisms.
   - `SignedAdjacency` (`sadj:product >= 0`, `sadj:cofactor_transport >= 0`, `sadj:substrate_only <= 0`, `sadj:pathway_substrate <= 0`, `-0.5 <= sadj:unsigned_only <= 0.5`) and `ScaledPriors` (`0 <= prior:popularity <= 0.80`, `prior:contraindicated <= 0`).
3. **Track B (`N_v6_nutr`) channel-split features**:
   - `cofactors_organic_v6`: bug-fixed organic cofactors, reaction products, and Km-rescue vitamins (`w_pos >= 0`, `w_neg <= 0`).
   - `flux_bypass_v6`: Human-GEM FBA metabolic bypass nutrients (`w_pos >= 0`, `w_neg <= 0`).
   - `cofactors_metal_v6`: trace and divalent metal cofactors (`0 <= w_pos <= 1.20`, `w_neg <= 0`), bounded so generic metal keyword matches do not outrank specific organic metabolic bypasses.
   - `SignedAdjacency` and `ScaledPriors` (`0 <= prior:popularity <= 0.80`, `prior:contraindicated <= 0`).

## 4. Two-Track CDG Release Tables and Evidence Integration

For the 198 CDG genes, `build_atlas_v6.py` uses the pure gene-specific rankers (`D_v6_approved_release/scores_gene_specific.csv.gz` and `N_v6_nutr_release/scores_gene_specific.csv.gz`, where gene-agnostic popularity priors have weight zero) combined with:

1. **Verified CDG clinical and laboratory evidence (`repurposing_v5/atlas_v5/cdg_198_treatment_hypotheses_v5.csv` and `cdg_v5_evidence_sources.csv`)**, displayed first in `Tier_E_Verified_CDG_Evidence` with checked PMID/NCT identifiers and never written from memory.
2. **Tried-or-avoid exclusions and callouts (`cdg_198_tried_or_avoid_v6.csv`)**, uniting all 39 verified tried-without-benefit, mixed-outcome, and restricted-diet CDG pairs from version 5 with quarantined biochemical self-sabotage pairs from `curation_v6.py`, removing any excluded pair from blind predictions and surfacing it prominently per gene.
3. **Structured S1-S4 safety grades (`repurposing_v5/shared/safety_v5/`)**, attached to every approved-drug and clean-nutrient row alongside plain-English hazard notes.
