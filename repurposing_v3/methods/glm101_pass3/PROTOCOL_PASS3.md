# Pass 3 protocol: pre-registered reconstruction of the GLM101 channel layout (PXD050018)

Status: frozen in Stage 1, before any PXD050018 abundance value was read.
The SHA-256 of this file and the UTC time are in `PROTOCOL_PASS3.sha256`.
Any later change is logged in `DEVIATIONS.md` and is never edited into this file.
Every result that depends on the layout carries the label "layout reconstructed".

## 0. What was read before this file was written

- `shared/COMMON_BRIEF_V2.md`, `glm101_pass3/BRIEF.md`, `proteomics/README.md`, `proteomics/PROTOCOL_PASS2.md` and the pass 2 known-rescue output `proteomics/results/known_rescue_validation_pass2.csv`.
- Metadata files of `proteomics/data/pass2/PXD050018/`: `study_information.csv`, `extraction_provenance.json`, `master_check_pass2.json`, `analysis_definition.xml`, `settings_quantification.csv`, `schema_info.csv` and the first rows of `workflow_input_files.csv`.
- `protein_table_raw.csv.gz` (the abundance table) was NOT opened, not even its header.
- The paper (PMC11166087, saved by pass 2 as `proteomics/data/papers/PMC11166087.html`, plain text in `notes/PMC11166087_text.txt`), the five main figure images (downloaded from cdn.ncbi.nlm.nih.gov into `downloads/pmc_figures/`), the supplement mmc1.pdf (supplementary figures S1 to S4, images extracted into `downloads/suppl_images/`) and the header rows of the supplement mmc2.xlsx (glycopeptide fold changes only).
- The paper prints reviewer login details for the PRIDE record; they were not used and will not be used (no credentials, no access-gate bypass).

## 1. Documented facts

### 1.1 Design (paper, verified against the text)

- Budhraja et al. 2024, Mol Genet Metab 142:108487, PMID 38733638, PMC11166087, PRIDE PXD050018.
- Eight patient fibroblast lines (Table 1): P1 9 y M, P2 9 y F, P3 8 y M (PMM2-CDG); P4 19 y M, P5 17 y F, P6 17 y M (ALG2-CDG); P7 10 y F, P8 13 y F (ALG11-CDG).
- The three ALG2 individuals carry the same listed variants (c.176G>A; c.89_114del), although the text calls them "three different genotypes (all homozygous)"; this inconsistency is noted, not resolved.
- Each line was cultured "either with or without 1mM GLM101" for 24 h in glucose-free RPMI with 0.5 mM glucose and 10% dialysed FBS (section 2.2).
- Equal protein amounts were digested and TMT labelled, "upon normalization, the samples were pooled", 20% went to 12 bRPLC fractions for the proteome (sections 2.3 and 2.4).
- Figure 1B draws six groups in this order: PMM2 untreated (3), PMM2 treated (3), ALG2 untreated (3), ALG2 treated (3), ALG11 untreated (2), ALG11 treated (2), 16 samples, no healthy control and no pooled reference sample.
- Statistics in the paper: "Two sample t tests were used to compare two groups"; the volcano plots use "the average abundance of all treated individuals versus untreated individuals".

### 1.2 Channel metadata stored in the pdResult (pass 2 extraction, verified)

- Quantification method "TMTpro_18plex_16channels_Rohit": 16 channels 126, 127N, 127C, 128N, 128C, 129N, 129C, 130N, 130C, 131N, 131C, 132N, 132C, 133N, 133C, 134N named S1 to S16 (134C and 135N unused).
- Study "RB_PMM2_Glycomine_Fibro_TP2_122222", 12 raw files `122022_RB_PMM2-CDG_Glycomine_Fibro_TP_Fr1..12.raw` (Orbitrap Eclipse, December 2022), Proteome Discoverer 2.5.0.400.
- Every sample is of type "Sample", no sample is a reference or a control channel, the study definition has no factors, and the sample names carry the channel only.
- No document known to this project (paper, supplements, PRIDE record) maps channels to individuals or to treatment.

### 1.3 Documented protein-level effects (all in `notes/documented_values.csv`, 164 rows, 68 genes)

- Exact text values: HMGCR treated over untreated 3.6-fold in PMM2 (log2 1.848), 3.4-fold in ALG2 (1.766), 4.2-fold in ALG11 (2.070).
- Text "more than 2-fold" increases: PMM2 BACE1, SEMA7A, APCDD1L, AKR7A3, FDFT1, LDLR; ALG2 and ALG11 FADS2, FDFT1, SQLE, LDLR.
- Text top decreases: PMM2 SSR2, SEMA3D, C1S, DNAJB9; ALG2 C1S, SERPINB2; ALG11 ALDH1A3, SERPINB2.
- Discussion: HMGCR, BACE1 and LDLR up "across all CDG samples"; LAMP2 and ICAM1 "remained largely unchanged".
- Volcano plots (Fig 2A, S1A, S4A), 34 labelled proteins digitised by `code/volcano_snap.py` (eye-placed label positions snapped to the dot centroid, axes calibrated on the tick marks).
  Calibration check: the digitised HMGCR values are 1.85, 1.74 and 2.08 against the text values 1.85, 1.77 and 2.07, so the reading error is about 0.05 log2 or less.
  PMM2: SLBP 0.71, HMGCS1 0.64, RNF145 0.91, BACE1 1.35, ZNF768 0.76, HMGCR 1.85, FDFT1 1.05, LDLR 0.99, AKR7A3 1.06, SEMA7A 1.29, CPXM2 -0.90, C1S -1.19, SSR2 -2.56, SEMA3D -1.49.
  ALG2: CREB3L1 0.23, HMGCR 1.74, SQLE 1.04, LDLR 0.89, CERCAM 0.83, FDFT1 1.14, FILIP1 -0.85, SVEP1 -1.15, C1S -1.21, SERPINB2 -1.21.
  ALG11: RHBDD1 -0.19, EIF4EBP1 -0.70, SERPINB2 -1.24, ALDH1A3 -1.41, RNF145 1.05, SQLE 1.22, HMGCR 2.08, MSMO1 1.01, LDLR 1.12, FADS2 1.66.
  The LDLR and CERCAM dots of Fig S1A are 7 pixels apart and joined by leader lines, so their assignment carries extra uncertainty.
- Per-sample heatmaps (Fig 2B, S1B, S4B): 30 proteins each, columns P1 to P3 (P1, P2 for ALG11) treated and untreated, row-scaled by the authors; every cell digitised by `code/digitise_heatmaps.py` onto the figure's own colour bar (`notes/heatmap_values.csv`, 480 cells, median colour distance to the bar 2.8 RGB units, maximum 14.4).
  The heatmap labels P1 to P3 are indices within each disease; that they follow the order of Table 1 (P1 to P3, P4 to P6, P7 and P8) is an inference.
- Counts (Supplementary figure S3B and text): proteins with p < 0.05 and |log2FC| >= 0.58: PMM2 44, ALG2 36, 18 shared.
- Documented discrepancies: the text says "In ALG11-CDG, no proteins showed a significant increase or decrease of greater than 1.5 fold", while Fig S4A shows at least 9 labelled proteins beyond |log2FC| 0.58 above the p = 0.05 line; the text calls LDLR more than 2-fold up in ALG2, while Fig S1A places it at about 0.89 log2.
  Neither count statement nor any count is used for the layout; they are compared only in Stage 2.

## 2. The identifiability question

Can the layout (which two channels belong to one individual, which of the two is treated, and which disease each individual has) be recovered from the documented facts of section 1 plus structure in the data that does not depend on treatment?
The answer is given in two levels, because they need different evidence:
- Level O (pairing and orientation): which channels form the 8 donor pairs and which channel of each pair is treated.
  It needs only the shared GLM101 response (the sterol module HMGCR, LDLR, FDFT1, SQLE is documented as up in all three diseases), and it unlocks the pooled contrast.
- Level D (disease assignment): which 3, 3 and 2 pairs are PMM2, ALG2 and ALG11.
  It needs disease-specific evidence (the disease-specific volcano values and the per-individual heatmap patterns), which may be too weak because the documented responses are similar across diseases.
  It unlocks the per-disease contrasts, and per disease (section 5.4) it can unlock one disease without the others.
An honest outcome may be "Level O identified, Level D not identifiable".

## 3. Data preparation (identical for every step, fixed now)

- Input: `proteomics/data/pass2/PXD050018/protein_table_raw.csv.gz` (SHA-256 d2befcecea1b970fd663f40a081c5b9ccec10a3b0ef10e2eb32d708a674f10ce), read only.
- Row selection exactly as PROTOCOL_PASS2 section 2 (master protein code 0, ProteinFDRConfidence 3, not a contaminant, Homo sapiens, at least 2 peptides, chrY proteins removed).
- Gene symbol from the GN= field of the description; if a symbol occurs in more than one selected row, the row with the most PSMs is used, ties to the first row.
- log2 of the "Abundances (Grouped)" values, complete cases over all 16 channels, then per-channel median centring.
- The sex markers of section 5.5 are read from the same table before the chrY removal.

## 4. Search space (fixed now)

### 4.1 Step A: donor pairing, from the data, treatment-agnostic

- R = Pearson correlation matrix of the 16 channels over all prepared proteins, after centring each protein on its mean over the 16 channels; nothing about treatment is regressed out or used.
- All 2,027,025 perfect matchings of the 16 channels into 8 pairs are enumerated; the pairing M* maximises the sum of the 8 within-pair correlations; ties make the pairing not accepted.
- Pairing accepted only if all three hold:
  - A1: every channel's partner in M* is its single most correlated channel (reciprocal best partners).
  - A2: for every channel, r(partner) minus the largest r to any other channel is at least 0.05.
  - A3: in 1,000 bootstrap resamples of proteins (seed 20261119), M* is the best matching in at least 990.
- Reported, not used: whether the pairs are adjacent channels, and whether M* equals the pairing implied by the Figure 1B order (S1 to S3 PMM2 untreated, S4 to S6 PMM2 treated, S7 to S9 ALG2 untreated, S10 to S12 ALG2 treated, S13 and S14 ALG11 untreated, S15 and S16 ALG11 treated, with the k-th untreated paired to the k-th treated).
- If the pairing is not accepted, the reconstruction is rejected (section 7) and no other pairing rule is tried.

### 4.2 Steps B and C: orientation, disease assignment and individual labels, scored against documented values

- For pair p with channels a < b, d_p = x_a - x_b per protein; orientation o_p = +1 means channel a is treated.
- A layout is (o, pi, lambda): o in {+1, -1}^8 (256), pi a partition of the 8 pairs into PMM2 (3), ALG2 (3) and ALG11 (2) (560), lambda the labelling of the pairs of each disease to the heatmap individuals (3! x 3! x 2! = 72).
- Full space: 256 x 560 x 72 = 10,321,920 labelled layouts.
  lambda is profiled out (maximised within each disease), so the searched and reported space is the 143,360 layouts (o, pi).
- No smaller "figure order" space is used for selection; the Figure 1B layout and its rank are reported only.

## 5. Scoring and acceptance (fixed now)

### 5.1 Selection set and hold-out set

- The 68 named genes were split at gene level by `code/build_documented_values.py` (seed 20261119), stratified by whether the gene has a numeric value (exact text or volcano), with 40% of the genes of each stratum held out.
- The orientation core HMGCR, LDLR, FDFT1 and SQLE is always in the selection set.
- Hold-out (27 genes, 40%, never used for selection): AKR1C3 ALDH1A3 ANLN APCDD1L BACE1 C1S CYP51A1 DHCR7 EIF4EBP1 FAR1 HMGCS1 ICAM1 KIF23 LAMA4 LUM MSMO1 OR1M1 PAMR1 SEMA5A SOD2 SSPN SSR2 STAT1 STC2 SVEP1 TYMS ZNF768.
- Selection (41 genes): ADM AKR7A3 ANGPTL2 ANGPTL4 APOB C1R CEMIP CERCAM CHCHD2 CPXM2 CREB3L1 CXCL12 DNAJB9 FADS1 FADS2 FDFT1 FILIP1 GDAP1 GNAT3 GPNMB HIGD2A HMGCR HSPA5 LAMP2 LDLR RACGAP1 RHBDD1 RNF145 SEMA3D SEMA7A SERPINB2 SKP2 SLBP SNX9 SQLE SULF1 TNFRSF11B VWA5A WARS1 ZNF112 ZNF211.
- The hold-out numeric items are PMM2 HMGCS1 0.64, BACE1 1.35, ZNF768 0.76, C1S -1.19, SSR2 -2.56; ALG2 SVEP1 -1.15, C1S -1.21; ALG11 EIF4EBP1 -0.70, ALDH1A3 -1.41, MSMO1 1.01; each disease has 11 hold-out heatmap rows.
- Frozen inputs (SHA-256): notes/documented_values.csv 15399c45370754a2fc7048a4e94e0bac406981ead8a49bdc16f7e811bf6e3010, notes/holdout_split.csv 907527f2e7295bb6b8a36bbafbe7323a412b369efc3f2d6fb59ec4529b41979a, notes/heatmap_values.csv 8c6dcd1bf80722afd006bd73201e8c295cf87574b24f958f8aed583127617172.

### 5.2 Score of a layout (selection set only)

- The log2FC of disease d for gene g under a layout is the mean over the pairs of d of o_p d_p[g] (treated minus untreated).
- Numeric component: one item per (disease, gene), taking the first available of exact text value, volcano value, "more than 2-fold" bound, "top decreased", discussion "up", discussion "unchanged".
  Item loss, capped at 1: exact or volcano value v: |log2FC - v|; "more than 2-fold": max(0, 1 - log2FC); "decreased": max(0, log2FC); "up": max(0, -log2FC); "unchanged": max(0, |log2FC| - 0.58).
  N_loss = mean item loss over all quantified selection items of all three diseases.
- Heatmap component: for disease d, the digitised matrix of its selection rows that are quantified (columns Pk treated and Pk untreated) and the data matrix of the same rows and the channels given by (o, pi, lambda) are each centred and scaled per row over the columns; r_d is the Pearson correlation of the two flattened matrices, maximised over lambda; H = mean of r_PMM2, r_ALG2, r_ALG11.
- Total score T = H - N_loss.
- Genes not quantified in the prepared table are dropped and listed.
- The score decomposes over diseases, so the search is exact (no heuristic).

### 5.3 Level O acceptance (pairing and orientation)

All must hold:
- O1: the pairing is accepted (section 4.1).
- O2: for each pair, the core score c_p = mean over HMGCR, LDLR, FDFT1, SQLE of d_p has |c_p| >= 0.5 log2, at least 3 of the 4 core genes share its sign, and the orientation of the best layout equals sign(c_p) for all 8 pairs.
- O3 (hold-out): for each hold-out gene whose documented direction is the same in every disease where it is documented, the oriented d_p must agree in sign for at least 70% of the quantified such genes in every pair, and the mean over the 8 pairs must agree in sign for at least 90% of them.
- O4 (search-space-corrected chance probability): statistic T_best over the 143,360 layouts; null: every selection gene is replaced by a protein drawn at random without replacement from the same decile of variance across the 16 channels (a treatment-agnostic property), the core included, and the full search is repeated; B = 2,000 draws, seed 20261119; p_O = (1 + number of null T_best >= observed) / (B + 1) must be below 0.001 (so no null draw may reach the observed value).

### 5.4 Level D acceptance (disease assignment), overall and per disease

Overall Level D requires Level O and all of:
- D1 (margin): T of the best layout minus T of the best layout with a different partition pi is at least 0.05.
- D2 (stability): in 1,000 bootstrap resamples of the selection genes (seed 20261119, the full search repeated each time), the same partition is best in at least 950.
- D3 (chance probability of the disease-specific fit): statistic S_D = T_best minus the median over the 560 partitions of the best T given that partition; null as in O4 but with the four core genes kept, so that orientation evidence stays and only the disease-discriminating evidence is randomised; B = 2,000, seed 20261119; p_D must be below 0.001.
- D4 (hold-out, per disease, under the chosen layout):
  - every quantified hold-out numeric item has the documented sign and |log2FC - published| <= 0.5;
  - every quantified hold-out "decreased", "up" or "more than 2-fold" item has the documented direction, and the "unchanged" item ICAM1 has |log2FC| < 0.58;
  - the hold-out heatmap correlation r_d (with lambda chosen on the selection rows, not re-optimised) is at least 0.5;
  - for PMM2 and ALG2, r_d of the hold-out rows with the assigned 3 pairs exceeds r_d with the 3 pairs assigned to the other of the two; for ALG11, r_d with the assigned 2 pairs exceeds r_d with the best 2-pair subset of the PMM2 pairs and of the ALG2 pairs.
- D5 (sex, veto only): see section 5.5.
- Minimum evidence: at least 6 hold-out numeric items quantified overall and at least one per disease, otherwise Level D is not accepted.

Per-disease identification (also fixed now, used for the per-disease contrasts if overall Level D fails):
- Disease d is identified if Level O holds, p_D < 0.001, D4 holds for d, D5 does not veto d, the best layout in which d has a different pair set scores at least 0.05 lower, and d receives the same pair set in at least 950 of the 1,000 bootstrap resamples.

### 5.5 Sex consistency check (veto only, never a selector)

- Markers, fixed now: RPS4Y1, DDX3Y, EIF1AY, KDM5D, UTY, USP9Y, ZFY, NLGN4Y, using those quantified in the table with at least one unique peptide.
- Pair score = mean over markers and over the two channels of the median-centred log2 value.
- The check is informative only if the sorted pair scores show a gap of at least 1.0 log2 between the 4th and 5th highest pairs, so that 4 male-like and 4 female-like pairs are seen, as documented (4 M, 4 F); otherwise it is reported as uninformative and has no effect.
- If informative, the documented male counts per disease are PMM2 2, ALG2 2, ALG11 0; the chosen partition is vetoed (Level D not accepted) if at least 2 pairs are inconsistent in total, one inconsistency being tolerated as a possible annotation error (pass 2 found one in the SRD5A3 plex); per disease, d is vetoed if its own count is inconsistent.
- The individual-level agreement with Table 1 (which relies on the inferred mapping of heatmap labels) is reported only.

### 5.6 Reported only, never used for selection or acceptance

- The rank and score of the Figure 1B-order layout.
- The ALG2 and ALG11 protein levels in the pairs assigned to each disease (a lower level in ALG2 pairs would be biologically coherent with a frameshift allele, but no direction is documented in this plex).
- The ten best layouts with their scores, written to `results/layout_candidates.csv`.

## 6. Stage 2 analyses (only after acceptance, with the layout frozen first)

- The accepted layout, its scores and every acceptance check are written to `results/layout_acceptance.json`, whose SHA-256 is recorded in `logs/layout_frozen.sha256` before any contrast or known-rescue code is run.
- The known-rescue result must not influence the layout: no layout, threshold or hold-out item may change after a contrast or a known-rescue statistic has been computed, and the known-rescue code reads the layout only from the frozen JSON.
- Contrasts, as PROTOCOL_PASS2 section 4 and PROTOCOL.md: limma with eBayes (trend on log2 PSMs), design 0 + line + treatment, unit = patient line, residual df = lines - 1 (PMM2 2, ALG2 2, ALG11 1, pooled 7), BH, Tier 1 and Tier 2 gates, sign-flip permutations within lines as a sensitivity.
  - If Level O is accepted, the pooled contrast (8 lines) is run.
  - If overall Level D is accepted, the PMM2, ALG2 and ALG11 contrasts are run; otherwise only the contrasts of the diseases identified under section 5.4.
- Comparison with the paper (technical, never a gate): the counts of proteins with unpaired two-sample t-test p < 0.05 and |log2FC| >= 0.58 per disease against 44 (PMM2), 36 (ALG2), 18 shared and the ALG11 statements, and the log2FC of all named proteins against the documented values.
- Known-rescue validation: exactly PROTOCOL_PASS2 section 6 (12 pairings KRP2_1 to KRP2_12, Spearman rho over shared proteins, fraction of opposite sign, 10,000 pairing permutations with seed 20261119, one-sided toward reversal, the quarter with the largest |t|, rescue-sensitive if rho < 0 and p < 0.05 for the primary pairing), every row labelled "layout reconstructed".
  Pairings whose GLM101 effect is not available under the accepted level stay "untestable" with the reason.
  The result is also reported per disease using only the evidence for that disease (section 5.4).
- If a reversal of a disease signature is seen, the report states what it supports and what it does not: the plex has no healthy controls, there are three or fewer lines per disease, GLM101 contains liposomes whose sterol effect the authors themselves note, and a reversal in fibroblasts is not evidence of clinical benefit.

## 7. Rejection

- If Level O is not accepted, the layout stays unresolved: no contrast and no known-rescue statistic is computed, all 12 pairings stay "untestable", and the email to the authors (`email_to_authors.md`, sent only by the user if they choose) is the only route.
- If Level O is accepted but no disease is identified, only the pooled contrast and the three pooled known-rescue pairings (KRP2_4, KRP2_8, KRP2_12) are evaluated.
- In no case is the search space widened, a tolerance relaxed, a threshold changed, the hold-out reshuffled or another pairing rule tried after the data are seen.

## 8. Reproducibility and outputs

- Python 3.12 in `glm101_pass3/.venv` (pinned in `requirements.lock.txt`), R and limma as in pass 2, seed 20261119 everywhere, Python run with -I.
- The pass 2 code is referenced by path and never modified; nothing under `proteomics/` is written.
- Outputs: `results/layout_candidates.csv`, `results/layout_acceptance.json`, `results/glm101_contrasts.csv`, `results/known_rescue_validation_pass3.csv`, `README.md`, `DEVIATIONS.md`, `run_all.sh`, `tests/`.
