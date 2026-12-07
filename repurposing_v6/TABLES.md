# Column Dictionary for Version 6 Deliverables (`TABLES.md`)

Every standalone CSV table in `repurposing_v6/atlas_v6/` (and copied byte-for-byte to `standalone_reports/`) uses UTF-8 encoding, LF line endings, and plain hyphens rather than em dashes.
Every row is a research hypothesis for bench testing and never a clinical recommendation.

## 1. `cdg_198_approved_drug_hypotheses_v6.csv` (Track A, up to 15 rows per gene)

- `gene`: HGNC gene symbol from the 198-gene CDG catalog.
- `rank_within_gene`: integer rank (`1` to `15`) within `gene`, ordered by tier, safety grade (`S1`/`S2` ahead of `S3` within computational tiers), and `gene_specific_score`.
- `drug_name`: canonical human medicine name after salt deduplication.
- `therapeutic_id`: identifier in `L_drug_approved_v4.csv` (`T4:...`).
- `chembl_id`: parent ChEMBL molecule identifier.
- `approval_basis`: `verified_cdg_literature`, `chembl_35_max_phase_4`, or `v3_library_or_repurposing_hub`.
- `evidence_tier`: `Tier_E_Verified_CDG_Evidence`, `Tier_A_Mechanistic_MultiSource`, `Tier_B_Mechanistic_Direct_Or_Supply`, `Tier_B_Mechanistic_Pathway_Or_Inhibitor`, `Tier_E_Symptom_Management_CDG_Report`, or `Tier_C_Transcriptional_Paralog_Exploratory`.
- `cdg_literature_status`: `patient_causal_benefit`, `lab_model_rescue`, `patient_symptom_report`, or `computational_prediction`.
- `cdg_evidence_level`: graded evidence level (`E3` to `E5`) when backed by published CDG literature, otherwise empty.
- `cdg_evidence_records`: semicolon-separated checked `PMID:...` or `NCT:...` identifiers from `cdg_v6_evidence_sources.csv`.
- `cdg_evidence_quote`: verbatim supporting excerpt from a checked abstract or trial record when available.
- `safety_grade`: structured grade (`S1`, `S2`, or `S3`) from `safety_v5`.
- `safety_reasons`: semicolon-separated structured trigger codes explaining `safety_grade`.
- `safety_summary`: plain-English summary of label warnings, organ overlaps, or missing-label cautions.
- `organ_flags`: semicolon-separated organ systems affected in the CDG disorder (`brain`, `liver`, `heart`, `kidney`, `blood_clotting`, `muscle`, `eye`, `bone`, `skin`, `hypoglycemia`).
- `gene_specific_score`: combined ordinal score from `D_v6_approved_release` with `prior:popularity` set to zero.
- `overall_priority_score`: combined ordinal score including empirical cross-disease popularity and contraindication offsets.
- `n_supporting_engines`: count of distinct evidence or computational sources supporting the row.
- `supporting_engines`: semicolon-separated engine names.
- `primary_engine`: highest-priority supporting source.
- `primary_layer`: specific rule code of `primary_engine`.
- `primary_layer_hit_rate`: historical true-treatment hit rate of `primary_layer` on `dev_v4 + v3_B_regression` (descriptive diagnostic, empty for literature-only rows).
- `mechanism_rationale`: plain-English description of the biochemical, target, or literature basis.
- `allele_stratum`: patient variant class most plausibly relevant to the mechanism.
- `architecture_class`: structural/functional class of the CDG protein.
- `chaperone_eligible`: `True` when structural criteria support pharmacological-chaperone testing.
- `oral`: `True` when `L_drug_approved_v4.csv` marks an oral formulation.
- `cns_mpo_5`: computed 0-to-5 central nervous system multiparameter score (empty when unavailable).
- `black_box_warning`: `True` when ChEMBL flags a boxed warning on any salt form in the drug group.
- `caveats`: plain-English limitations and warnings for bench follow-up.

## 2. `cdg_198_clean_nutrient_hypotheses_v6.csv` (Track B, up to 12 rows per gene)

- `gene`: HGNC gene symbol.
- `rank_within_gene`: integer rank (`1` to `12`) within `gene`.
- `nutrient_name`: canonical supplementable nutrient, monosaccharide, vitamin, or mineral name.
- `therapeutic_id`: identifier in `L_nutr_clean_v4.csv` (`T4:...`).
- `evidence_tier`: `Tier_E_Verified_CDG_Evidence`, `Tier_A_Nutrient_Bypass_Or_Cofactor`, `Tier_B_Donor_Loading_Transporter`, `Tier_B_Donor_Loading_Transferase_Or_Support`, or `Tier_C_Structural_Or_Metal_Support`.
- `cdg_literature_status`, `cdg_evidence_level`, `cdg_evidence_records`, `cdg_evidence_quote`: published CDG literature provenance as in Track A.
- `safety_grade`, `safety_reasons`, `safety_summary`, `organ_flags`: structured nutrient safety grade and intake-limit cautions from `safety_v5`.
- `gene_specific_score`: combined ordinal score from `N_v6_nutr_release` (with donor-loading floor when applicable) and zero popularity prior.
- `overall_priority_score`: combined ordinal score including popularity offset.
- `biochemical_role`: role category (`verified_cdg_patient_benefit`, `verified_cdg_lab_rescue`, `metabolic_flux_bypass`, `donor_transporter_loading`, `donor_transferase_loading`, `reaction_product`, `cofactor_or_transport`, `organic_cofactor_or_vitamin`, or `divalent_or_trace_metal`).
- `mechanism_rationale`: plain-English biochemical explanation.
- `also_approved_drug`: `True` when the nutrient is also an approved medicine.
- `caveats`: plain-English limitations and upper-intake hazard notes.

## 3. `cdg_198_tried_or_avoid_v6.csv`

- `gene`, `disease_form`: CDG gene and disease form.
- `intervention`, `library_id`, `track`: excluded or flagged treatment, library identifier, and track (`drug`, `nutrient`, or `other`).
- `reason_type`: `futility in a controlled trial`, `harm`, `conflicting evidence`, `documented mechanistic reason`, or `biochemical self-sabotage rule`.
- `evidence_records`, `evidence_quote`, `note`: checked PMID/NCT identifiers, verbatim quote (when from literature), and plain-English explanation.

## 4. `cdg_198_per_gene_summary_v6.csv` (198 rows)

One summary row per CDG gene reporting `disease_forms`, `architecture_class`, `n_known_missense`, `chaperone_eligible`, `n_verified_cdg_interventions`, `v6_mechanistic_or_ev_drugs`, `v6_exploratory_tx_drugs`, `v6_total_approved_drugs`, `v6_clean_nutrients`, `n_tried_or_avoid`, top Track A drug and tier/safety, top Track B nutrient and tier/safety, and `recommended_bench_assay`.

## 5. `cdg_v6_method_scorecard.csv` and `cdg_v6_evidence_sources.csv`

- `cdg_v6_method_scorecard.csv`: 44 benchmark evaluations across `dev_v4`, `v3_B_regression`, `sealed_C`, and `sealed_D` produced by `score_v6.py` using the frozen scorer (`10,000` bootstrap and permutation draws).
- `cdg_v6_evidence_sources.csv`: every PubMed and ClinicalTrials.gov record cited anywhere in version 6 with `record_id`, `record_type`, `title`, `year`, `check_result`, and `rows_citing`.
