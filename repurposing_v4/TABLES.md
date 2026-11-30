# What the columns of the v4 tables mean

These tables and standalone web pages are built by `atlas_v4/build_atlas_v4.py` and are public through `standalone_reports/`.
The explorer `CDG_v4_drug_repurposing_explorer.html` shows the latest version only, and `CDG_progression.html` is the separate page for version history, v3 comparisons, and audit corrections (built by `site/build_site.py`, not by `atlas_v4/`).
This work is for non-commercial research use only.
Every row is a computational hypothesis for the bench and never a recommendation or medical advice.
`METHODS.md` explains how the scores and tiers are made; this file says what each column holds and how far to trust it.

## `cdg_198_approved_drug_hypotheses_v4.csv` (Track A, 1,626 rows)

One row per gene and drug, at most 15 drugs per gene, for 166 of the 198 CDG genes.
The CDG table leaves out the drugs of the exclusion policy (`METHODS.md` section 4): oncology and immunosuppressant classes (including uncoded oncology combination agents), withdrawn drugs, veterinary, pesticide and reagent entries, topical antiseptics and insecticides, and items that are "approved" only through a chemical-skeleton match.
The 32 genes without a row are `ALG1`, `ALG11`, `ALG14`, `ARV1`, `B3GAT3`, `C18orf32`, `CHST8`, `COG1`, `COG3`, `COG8`, `CRPPA`, `FCSK`, `FKRP`, `GALNT12`, `GLS`, `GMPPA`, `GNPTG`, `GORAB`, `LYSET`, `MAN1B1`, `PIGS`, `PIGU`, `POMK`, `POMT2`, `RFT1`, `SLC35C1`, `TREX1`, `TRIP11`, `VMA12`, `VMA21`, `VMA22` and `VPS53`.

| Column | Meaning |
| --- | --- |
| `gene` | HGNC symbol of the CDG gene. |
| `rank_within_gene` | 1 is the lead to weigh first. The order is tier, then the zero-prior score, then the strongest raw engine score, then preferring non-atom formulations, then the name (see `METHODS.md` section 8). It is a reading order, not a measured probability of success. |
| `drug_name` | Name of the drug. Salt and mineral forms of the same drug are merged into one row per gene. |
| `therapeutic_id` | Identifier in the v4 library (`T4:` and five digits). |
| `chembl_id` | ChEMBL identifier of the drug. |
| `approval_basis` | Where the approval of the drug comes from. `chembl_35_max_phase_4`: a ChEMBL 35 record with `max_phase = 4` (1,251 rows). `v3_library_or_repurposing_hub`: the v3 library or the Drug Repurposing Hub, not confirmed by ChEMBL 35 (375 rows; each carries a caveat; check that a human product exists before ordering). |
| `evidence_tier` | How the lead was found. `Tier_A_Mechanistic_MultiSource`: two or more mechanistic sources agree (one row in the table). `Tier_B_Mechanistic_SingleSource`: one mechanistic source (141 rows; 135 of the 142 Tier A and B rows come from the metabolic engine). `Tier_C_Transcriptional_Paralog_Exploratory`: only the paralog and transcript engine found it (1,484 rows; this engine has no measurable skill on the benchmark blocks). `Tier_C_Structural_Or_Exploratory_Capped`: a hand-written rule capped a mechanistic lead (no row at present). |
| `gene_specific_score` | The zero-prior combined score of the release refit: the four engines and the metabolic adjacency, without the popularity and contraindication priors. Higher is a stronger signal. It is not a probability and is not comparable between genes. For Tier C rows it is almost constant (0.0256 to 0.0259). |
| `overall_priority_score` | The full combined score of the release refit, including both priors. Shown for information. A negative value means the drug is contraindicated for many other diseases in the labels; it then carries a caveat, and a Tier C row with a negative value is moved to the end of its tier. |
| `n_supporting_engines` | How many engines (counting curated records) list this drug for this gene. |
| `supporting_engines` | The names of those engines, separated by semicolons. `curated_biochemistry_v4` is a hand-written record, not a scored engine. |
| `primary_engine` | The engine whose hit was used for the explanation. Mechanistic engines come before the paralog engine, then the highest raw score. |
| `primary_layer` | The rule inside that engine that fired, for example `M1_humangem_substrate_reduction` or `TX2_paralog_up_LoF`. |
| `primary_layer_hit_rate` | The share of the (gene, drug) pairs that this rule scored on the development and block B genes that were a true treatment in the labels (`benchmark/results/layer_hit_rates_dev_and_B.csv`). For example 0.0135 for `M1_humangem_substrate_reduction`, 0.24 for `M3_approved_product_or_cofactor` and 0.0016 for `TX1_own_gene_up_LoF`. Empty for the hand-written CDG records (9 rows), which no benchmark tests. It describes the rule and not the drug, and it is a descriptive count, not a test. |
| `mechanism_rationale` | One sentence from the engine on why this drug is listed, cut at about 280 characters at a word boundary (`...` marks a cut). |
| `allele_stratum` | Plain-English guidance on which patient genetic variants the mechanism could help, derived from `primary_layer`. |
| `architecture_class` | The kind of protein (soluble enzyme, membrane glycosyltransferase, transporter and so on), from `methods/allele_strata_v4/cdg_198_modality_blueprint.csv`. |
| `chaperone_eligible` | `True` when the protein class and ligand data allow a pharmacological chaperone to be tried (133 of 198 genes). It does not say that a chaperone exists. |
| `oral` | `True` when the library marks the drug as given by mouth. |
| `cns_mpo_5` | A rough 0 to 5 score for likely entry into the brain (higher is better). A drug below 3.5 gets a caveat. It is a computed property of the molecule, not a measurement. |
| `black_box_warning` | `True` when the drug carries a boxed warning of the FDA (319 of 1,626 rows). It is a flag and not a removal rule. |
| `caveats` | Plain-text warnings: always that the row is a hypothesis; also low brain entry, a boxed warning, a drug that is harmful in other rare diseases, a biochemical rule or a curated note, the upstream-inhibitor warning with its hit rate, and the missing ChEMBL approval record. |

## `cdg_198_clean_nutrient_hypotheses_v4.csv` (Track B, 218 rows)

One row per gene and supplementable nutrient, cofactor, metal or approved nutrient drug, at most 12 per gene, for 110 genes (after removing non-supplementable endogenous intermediates, ammonia, and duplicate salt forms).

| Column | Meaning |
| --- | --- |
| `gene`, `rank_within_gene` | As above. The order is capped metals last, then the zero-prior score, then the overall score, then approved nutrient drugs first, then the name. |
| `nutrient_name`, `therapeutic_id` | The item and its v4 library identifier. |
| `evidence_tier` | `Tier_A_Nutrient_Cofactor_Bypass` is a zero-prior score of 0.45 or more (150 rows), `Tier_B_Nutrient_Support` is below 0.45 (66 rows), `Tier_C_Structural_Metal_Capped` is a structural metal that a rule capped (2 rows). These tiers are not the Track A tiers. They are a score cut-off and not a count of sources. |
| `gene_specific_score`, `overall_priority_score` | As above, from the nutrient release refit. |
| `biochemical_role` | Why the item is related to the gene: `reaction_product`, `cofactor_or_transport`, `substrate_only_caution` (the item is a substrate that may pile up), `curated_biochemistry` (hand-written) or `cofactor_or_metabolic_v4` (from the cofactor and metabolic engines). |
| `also_approved_drug` | `True` when the item is also an approved drug. |
| `caveats` | Plain-text warnings. |

The nutrient stack was not tested on unseen data (`METHODS.md` section 9).

## `cdg_198_per_gene_summary_v4.csv` (198 rows)

| Column | Meaning |
| --- | --- |
| `gene` | The CDG gene. |
| `architecture_class`, `chaperone_eligible` | As in Track A. |
| `n_known_missense` | The number of disease-causing missense variants known for the gene: the larger of the UniProt disease missense count and the variant count of the v3 pocket analysis (`n_disease_missense_known` of the blueprint). Before 28 Nov 2026 this column read 0 for every gene because of a wrong column name in the builder. |
| `v3_mech_drug_leads`, `v3_nutr_leads` | How many mechanistic drug leads and nutrient leads v3 had for the gene (10 genes and 114 genes have at least one). |
| `v4_mechanistic_approved_drugs`, `v4_exploratory_tx_approved_drugs`, `v4_total_approved_drugs` | Counts of Track A rows of Tier A or B, of Tier C, and in total. |
| `v4_clean_nutrients` | Count of Track B rows. |
| `top_approved_drug`, `top_approved_drug_tier`, `top_approved_drug_engines`, `top_approved_drug_score`, `top_approved_drug_oral`, `top_approved_drug_cns_mpo` | The rank 1 row of Track A. |
| `top_clean_nutrient` | The rank 1 row of Track B. |
| `recommended_bench_assay` | A suggested first assay for the gene, chosen from its protein class and, for GPI anchor and dolichol disorders, from its disease category. No glycosylation biochemist has read these suggestions. |

## `cdg_v4_method_scorecard.csv` (24 rows)

A copy of `repurposing_v4/benchmark/results/v4_confirmatory_scorecard.csv`.
One row per model and split: 8 models (the four engines, the two drug stacks, the two nutrient stacks) on 3 splits.

| Column | Meaning |
| --- | --- |
| `model`, `track` | The model and its track (approved drug or clean nutrient; `ZeroPrior` marks the zero-prior score). |
| `split` | `dev_v4`, `v3_B_regression` or `sealed_C`. |
| `split_role` | `development_in_sample` (the stacks were trained on it, so the numbers are not a test), `spent_in_v3` (scored in v3 before v4 was designed) or `sealed_one_shot` (scored once, after the freeze). Only `sealed_one_shot` rows are a one-shot test, and even those are not blind (`KNOWN_DEFECTS.md` item 2). |
| `n_library` | Items in the ranked library. |
| `pos_covered`, `pos_total`, `strict_covered` | True pairs that the model could rank, all true pairs of the split, and the covered pairs with strict evidence. |
| `mpr`, `mpr_cluster_balanced` | Mean percentile rank (0 is best, 0.5 is chance), and the same with every cluster weighted equally. |
| `gain_vs_shuffle`, `gain_jackknife_min`, `gain_drop_top2`, `shuffle_p` | The gene-specific gain, its smallest value after leaving out one cluster, its value after dropping the two most influential clusters, and the gene-shuffle p (9.999e-05 is the smallest value 10,000 shuffles can give, and means "below 0.0001"). |
| `mrr`, `top1_recall`, `top5_recall`, `top10_recall`, `top25_recall`, `top10_fold` | Mean reciprocal rank, share of covered pairs in the top 1, 5, 10 and 25, and the fold over chance of the top 10. |
| `diff_vs_pop`, `p_beats_pop` | The model's MPR minus the popularity table's MPR (negative means the model is better) and the one-sided p that the model is better. |
| `mrr_diff_vs_pop`, `p_mrr_vs_pop` | The model's MRR minus the popularity table's MRR (positive means the model is better) and its one-sided p. This is the secondary endpoint behind the verdict "validated on the secondary endpoint". |
| `diff_vs_adj`, `p_beats_adj` | The same against the adjacency table. |
| `contra_covered`, `contra_mw_p` | Contraindicated pairs covered, and the Mann-Whitney p that they rank below true treatments. |
| `G1_power` to `G5_safety`, `G3b_mrr_vs_popularity` | The gates of `METHODS.md` section 6. An empty cell means the gate could not be assessed. |
| `verdict` | `validated`, `validated on the secondary endpoint (MRR against popularity)`, `partly validated`, `not validated` or `inconclusive (power)`. |

On `sealed_C` the two nutrient stacks have 0 covered pairs because `sealed_C` holds no nutrient treatment, so their verdict is "inconclusive (power)".

## `CDG_v4_drug_repurposing_explorer.html`

A single offline page (embedded fonts and data) showing only the latest version (v4) in plain English.
It has five tabs.
Overview says what the explorer shows, how far to trust it, how many genes have a lead, and how the v4 methods did on other diseases.
Key results documents all main findings in one place: headline benchmark results, all 10 Block C top-10 hits, per-rule hit rates, notable drug and nutrient hypotheses across CDG pathways, the watchlist of questionable leads, coverage by protein class, and uncovered genes.
Genes holds a page for each of the 198 CDG genes, with every drug and clean nutrient lead, why it is listed, how often that rule worked on other diseases, plain-English variant and lab-assay guidance, and warnings.
Performance shows the v4 tests on Block C and Block B as interactive charts, a checks-at-a-glance table, the evidence ladder, the raw 24-row scorecard, and a glossary.
Methods explains how ranked lists are made, what the CDG tables exclude, how the test blocks were built, and what is still limited, with direct CSV download links for all four tables.
The scorecard file keeps the original scorer verdicts (`validated`, `validated on the secondary endpoint (MRR against popularity)`, `partly validated`, `not validated`, `inconclusive (power)`).
The page shows them as "Passed all checks", "Partial pass", "Some checks passed", "Did not pass" and "Too few cases", with the original scorer wording in each tooltip.
Its numbers are built from the tables above; if a number on the page differs from a table, the table is right.
The Download CSV button exports the scorecard on the Performance tab, Track B clean nutrients when viewing nutrients on the Genes tab, and all 22 columns of the Track A drug table elsewhere.

## `CDG_progression.html`

A separate offline page dedicated to project progression and version history so the main explorer stays focused on the latest version.
It belongs to no single version: `site/build_site.py` builds it from `site/templates/progression_template.html` and the facts file `atlas_v4/site_facts_v4.json`.
It holds the project timeline from Stage 1 to version 4, a side-by-side comparison of version 3 and version 4, what improved versus what was lost, interactive Block B comparison charts (v4 against v3), the full audit and corrections log (28 to 29 Nov 2026), and links to the archived version 3 atlas, deck, and tables.
