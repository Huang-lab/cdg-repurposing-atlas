# Statements to check

Each section is the text that a reader of the atlas sees for one method (Other methods tab).
The numbers come from the data file; the wording was written by hand.


## Drug ranker with MATRIX (key d2): verdict chip 'Not validated'

What it does: A logistic stack of the target matcher, the accumulation module, MATRIX scores and a drug popularity prior, trained on development data and frozen. The lists are the frozen model's scores for the 198 CDG genes.

In short: On sealed block B the true treatment of other disorders has a mean rank percentile of 0.062 (chance 0.5); 31% are in the top 25 of 11,155 drugs.

Facts shown:
- Sealed block B: 61 of 157 positives covered, 31 genes, 27 disorder clusters
- Mean rank percentile (chance 0.5): 0.062; the popularity table gets 0.338
- Recall in the top 10 / 25 / 100: 0.164 / 0.311 / 0.492
- Gene-specific gain over the gene-shuffle null (the gate asks for 0.02): +0.006; without one disorder cluster +0.003; without the two most influential +0.001
- Contraindicated pairs: 41 covered; Mann-Whitney p = 2.9e-4 (a small p means they rank worse than the treatments)
- Verdict of the scorer: not validated
- Recall at rank 1 (chance 0.01%): 6.6% of the covered pairs

How to read it: The stack finds true treatments of other disorders far above chance, but almost all of that comes from a fixed menu of drugs that tops every gene's list: ranking by the list of a random other gene gives a mean percentile of 0.068, against 0.062 for the right gene. For CDG genes the top 10 is therefore the same ten or so drugs for nearly every gene, and only a few entries beyond the menu are gene-specific.

Limits shown:
- MATRIX is a trained model, so sealed pairs may have been in its training data (possible train-test leakage).
- The 33-row CDG truth set was part of the stack's development data, so pairs from it are in-sample.
- No direction of effect, dose or safety is read; contraindicated drugs are not pushed down by the target and MATRIX parts.

Comparison-table row: {'test': 'sealed B', 'mpr': 0.06205553636904719, 'top25': 0.3114754098360656, 'gain': 0.005628937990021357, 'jack': 0.0027351681429104158, 'null': 0.06768447435906855, 'cdg33': 'in-sample (part of its development data)'}

Files named: benchmark/stack_v2/D2_drug_with_matrix/scores_long.csv.gz, benchmark/results/stack_v2_D2_drug_with_matrix_sealedB_summary.md


## Drug ranker without MATRIX (key d1): verdict chip 'Not validated'

What it does: The same stack as D2 without MATRIX: the target matcher, the accumulation module and the drug popularity prior. The lists are the frozen model's scores for the 198 CDG genes.

In short: On sealed block B the mean rank percentile is 0.312 (chance 0.5); the gene-specific gain is +0.022 but +0.003 once one disorder cluster is left out.

Facts shown:
- Sealed block B: 61 of 157 positives covered, 31 genes, 27 disorder clusters
- Mean rank percentile (chance 0.5): 0.312; the popularity table gets 0.338
- Recall in the top 10 / 25 / 100: 0.131 / 0.131 / 0.393
- Gene-specific gain over the gene-shuffle null (the gate asks for 0.02): +0.022; without one disorder cluster +0.003; without the two most influential +0.002
- Contraindicated pairs: 41 covered; Mann-Whitney p = 2.4e-5 (a small p means they rank worse than the treatments)
- Verdict of the scorer: not validated

How to read it: Without MATRIX the stack is weaker in raw terms but its gene-specific gain (+0.022) is larger than that of D2; it rests on a few disorders (one cluster carries it: +0.003 without it). For CDG genes the menu is the same as in D2 and the entries beyond it come from the target matcher and the accumulation module.

Limits shown:
- Possible train-test leakage through the drug-target knowledge bases; the 33-row CDG truth set was part of the development data.

Comparison-table row: {'test': 'sealed B', 'mpr': 0.31205884298006487, 'top25': 0.13114754098360656, 'gain': 0.02150750556612857, 'jack': 0.0032717095187615136, 'null': 0.33356634854619344, 'cdg33': 'in-sample (part of its development data)'}

Files named: benchmark/stack_v2/D1_drug_without_matrix/scores_long.csv.gz, benchmark/results/stack_v2_D1_drug_without_matrix_sealedB_summary.md


## Target matcher (key targets): verdict chip 'Not validated'

What it does: Lists the drugs and clinical candidates with a recorded action on the gene's protein (T1), a protein of the same family (T1c), a same-reaction paralog (T2) or a signed upstream regulator (T3), and judges whether the recorded action goes the way the gene needs.

In short: On sealed block A it has some enrichment (top-10 recall 0.099) but a mean percentile of 0.451; on CDG it names an agent for 8 of 198 genes.

Facts shown:
- Sealed block A: 71 of 162 positives covered, 31 genes, 17 disorder clusters
- Mean rank percentile (chance 0.5): 0.451; the popularity table gets 0.339
- Recall in the top 10 / 25 / 100: 0.099 / 0.099 / 0.099
- Gene-specific gain over the gene-shuffle null (the gate asks for 0.02): +0.048; without one disorder cluster +0.014; without the two most influential -0.001
- Contraindicated pairs: 29 covered; Mann-Whitney p = 0.31 (a small p means they rank worse than the treatments)
- Verdict of the scorer: not validated
- Genes of the whole universe with an agent in the library: 284 of 3,395 (results/run_summary.json of the method)
- 33-row CDG truth set (descriptive only): 0 of 21 positives in scope, 0 recovered
- CDG genes with any chemical matter: 98 of 198; with a recorded drug mechanism: 2

How to read it: The matcher is cautious and nearly silent: it names an agent for 8 of 198 CDG genes, and none of the 32 rows is a direction-compatible agent on the deficient protein itself. The 4 direction-compatible rows act through a paralog (carglumic acid on CPS1 for CAD) or through a signed upstream regulator, which is hypothesis grade. On the sealed block its gain over the shuffle null disappears when two disorder clusters are left out, and it ranks below a popularity table.

Limits shown:
- It cannot name a nutrient, a metal or a bypass substrate: they have no recorded target action on the gene.
- Direction comes from the recorded action type and says nothing about restoring function, tissue exposure or the patient's allele.
- Open Targets, DGIdb and ChEMBL are not independent of each other.

Comparison-table row: {'test': 'sealed A', 'mpr': 0.45085195169222414, 'top25': 0.09859154929577464, 'gain': 0.048325643777501426, 'jack': 0.014132882068360185, 'null': 0.49917759546972557, 'cdg33': '0 of 21 in scope'}

Files named: methods/targets_v2/results/hits_detailed.csv, atlas/inputs/other_methods/targets_gene_coverage.csv, benchmark/results/targets_sealedA_amended_summary.md


## MATRIX (key matrix): verdict chip 'Not validated'

What it does: Published drug-disease treatment scores (Every Cure MATRIX, a model on a biomedical knowledge graph). Each CDG gene takes the scores of the diseases that it causes; the table lists the 20 best-scored drugs.

In short: On sealed block A the true treatment has a mean rank percentile of 0.072 (chance 0.5) and beats the popularity table, but the same drugs rank high for any gene.

Facts shown:
- Sealed block A: 71 of 162 positives covered, 31 genes, 17 disorder clusters
- Mean rank percentile (chance 0.5): 0.072; the popularity table gets 0.339
- Recall in the top 10 / 25 / 100: 0.028 / 0.127 / 0.268
- Gene-specific gain over the gene-shuffle null (the gate asks for 0.02): -0.008; without one disorder cluster -0.015; without the two most influential -0.021
- Contraindicated pairs: 28 covered; Mann-Whitney p = 1 (a small p means they rank worse than the treatments)
- Verdict of the scorer: not validated
- Shuffling the gene (another gene's list): mean percentile 0.063, p = 0.99: no gene-specific information
- 33-row CDG truth set, v3 rescoring: 12 of 22 positives covered, mean percentile 0.140, none in the top 100; verdict inconclusive (power)
- 33-row CDG truth set, first program: 15 of 21 positives in scope, 0 recovered; best rank 261 (T12)

How to read it: MATRIX ranks the true treatment of other disorders very high, but it does so for any gene: a random other gene's list gives 0.063 against 0.072. Its lists are fixed menus of drugs for a disease (selegiline, riluzole and valproic acid are in the top 20 of 45% to 58% of the CDG genes), contraindicated drugs rank as high as treatments, it has no direction of effect and it cannot score nutrients. The disease that MATRIX scores is often not a CDG: ALDOB, for example, uses hereditary fructose intolerance.

Limits shown:
- Possible train-test leakage: MATRIX is trained on curated treatment pairs, and the public score table leaves out the pairs that it trained on (so known treatments can be missing).
- Unsigned: an inhibitor of a loss-of-function gene scores like an activator.
- Research use only (Every Cure).

Comparison-table row: {'test': 'sealed A', 'mpr': 0.0718271980606183, 'top25': 0.1267605633802817, 'gain': -0.008433974532989053, 'jack': -0.015290810156822335, 'null': 0.06339322352762924, 'cdg33': '15 of 21 in scope, 0 recovered'}

Files named: methods/matrix_v2/results/hits.csv, methods/matrix_v2/README.md, methods/matrix_v2/LEAKAGE_NOTE.md, benchmark/results/matrix_sealedA_amended_summary.md


## Accumulation and levers (key accumulation): verdict chip 'Not validated'

What it does: Finds which metabolite is forced to pile up when a gene is lost (flux balance on the extended Human-GEM) and which drug inhibits a protein that feeds the pile-up.

In short: Recovers 3 of 25 covered development pairs (nitisinone for HGD; empagliflozin for G6PC3 and SLC37A4); 2 CDG genes carry a scored drug.

Facts shown:
- Development data, declared class: 25 of 49 positives covered, mean percentile 0.440; the popularity table gets 0.322
- Gene-specific gain: +0.058, resting on three pairs; verdict not validated
- Sealed block A (exploratory): no covered positive has a scored pair: mean percentile 0.500, verdict not validated
- Genes screened / accumulating a metabolite / with a scored drug: 723 / 53 / 5; of 162 CDG genes: 4 / 2

How to read it: The module reaches very few genes. For CDG it names the sodium-glucose cotransporter (SGLT) inhibitors for G6PC3 and SLC37A4, where 1,5-anhydroglucitol-6-phosphate piles up; these are two rows of the 33-row CDG truth set (empagliflozin for G6PC3 and SLC37A4), so the recovery is a known positive and not a new finding, and the module attributes the uptake of 1,5-anhydroglucitol to the SGLT family after those rows were known.

Limits shown:
- A flux-balance hypothesis on a lumped model with declared forced inputs and no kinetics; paralogs are assumed expressed.
- The score is a tie between all inhibitors of the same transporter family.

Comparison-table row: {'test': 'development (declared class)', 'mpr': 0.44002689376961, 'top25': 0.12, 'gain': 0.05757531671896016, 'jack': None, 'null': None, 'cdg33': '2 recovered (G6PC3 and SLC37A4 with empagliflozin)'}

Files named: methods/accumulation_v2/results/hits.csv, methods/accumulation_v2/results/levers.csv, methods/accumulation_v2/README.md


## Flux bypass (key flux): verdict chip 'Not validated'

What it does: Knocks out each gene in the extended Human-GEM, finds which of 88 objectives (glycosylation precursors, glycan products, nucleotides, lipids, biomass) fall to at most 5 percent, and tests which single supplement restores them.

In short: Finds the four enzyme bypasses of the CDG truth set (mannose for MPI, galactose for PGM1, fucose for GFUS, uridine for CAD), but shows no gene-specific skill on the sealed test.

Facts shown:
- Sealed block A: 66 of 162 positives covered, 46 genes, 29 disorder clusters
- Mean rank percentile (chance 0.5): 0.486; the popularity table gets 0.146
- Recall in the top 10 / 25 / 100: 0.015 / 0.015 / 0.030
- Gene-specific gain over the gene-shuffle null (the gate asks for 0.02): +0.015; without one disorder cluster +0.008; without the two most influential +0.000
- Contraindicated pairs: 30 covered; Mann-Whitney p = 0.24 (a small p means they rank worse than the treatments)
- Verdict of the scorer: not validated
- 33-row CDG truth set (descriptive only): 5 of 21 positives in scope, 4 recovered; best rank 1 (T01)

How to read it: The model finds enzyme bypasses that the annotation ranker cannot see, and it is the source of the bypass leads of the atlas (a pathway map is drawn there where a route was found). On other disorders its gain over the shuffle null vanishes when two clusters are left out, so it is textbook logic encoded in a model, not a validated predictor.

Limits shown:
- No kinetics, transporter saturation, dose, tissue exposure or toxicity; the uptake is capped at 15 times the objective flux; the knockout is strict (isozymes do not buffer).
- Its scope (which genes and objectives count) was declared after the truth labels were seen.

Comparison-table row: {'test': 'sealed A', 'mpr': 0.4855713624797593, 'top25': 0.015151515151515152, 'gain': 0.014724173991826683, 'jack': 0.00781042268172754, 'null': 0.500295536471586, 'cdg33': '4 of 5 in scope recovered'}

Files named: methods/metabolic_v2/results/hits.csv, benchmark/results/metabolic_v2_sealedA_amended_summary.md


## Cell-line signatures (L1000) (key l1000): verdict chip 'Not scored on the sealed test'

What it does: Reads the LINCS L1000 consensus signatures of chemical compounds, CRISPR knockouts and shRNA knockdowns: which compounds raise the transcript of a deficient CDG gene (arm A) and which reverse the signature of the gene's knockdown (arm B).

In short: Gives class-level hypotheses: most of the classes that raise several CDG genes are cytotoxic; the others are mTOR inhibitor, bromodomain inhibitor and HDAC inhibitor. 42 compound-gene pairs reach tiers 1 and 2 on 12 genes.

Facts shown:
- Gene coverage: 149 of 198 CDG genes are in the L1000 gene space; 49 cannot be assessed
- Hits: 3,722 rows: 699 raise the transcript, 675 lower it (wrong direction), 2,348 reverse a knockdown signature; 79% of the up-regulators carry a flag
- HDAC inhibitor class as a calibration: raises 52 of 149 covered CDG genes (35%) and 31% of all genes; random gene sets of the same size reach the CDG count with p = 0.204
- 33-row CDG truth set (descriptive only): 12 of 21 positives in scope, 0 recovered; best rank 5144 (T09)

How to read it: L1000 does not rank by gene-specific treatment evidence; it shows which compound classes move a gene's transcript in cancer cell lines. HDAC inhibitors raise about a third of the covered CDG genes, but they raise about a third of all genes too, so this is a property of the class and not of CDG. Raising a transcript helps only an allele that keeps some function.

Limits shown:
- Cancer and immortalised cell lines, transcript level only, not patient-derived.
- A single compound hit is nominal: there is no valid per-pair false discovery rate; class-level results use a false discovery rate.
- Many compounds are cytotoxic or inducers of the unfolded protein response; they are flagged and left out here.

Comparison-table row: {'test': 'not scored', 'mpr': None, 'top25': None, 'gain': None, 'jack': None, 'null': None, 'cdg33': '12 in scope, 0 recovered'}

Files named: atlas/inputs/other_methods/l1000_hits_extended.csv.gz, atlas/inputs/other_methods/l1000_class_hits_armA.csv, atlas/inputs/other_methods/l1000_summary_numbers.json


## OREVID (ablated rebuild) (key orevid): verdict chip 'Not scored on the sealed test'

What it does: A knowledge-graph drug ranker (single-author preprint) rebuilt from public inputs without its QTL-direction and Orphanet-gene paths, plus the evidence-filtered panel that its website shows for 23 CDG genes.

In short: Does not place any treatment of the CDG truth set in its top 100 (best rank 306 of 7,751).

Facts shown:
- 33-row CDG truth set, rebuilt variant: 0 of the 7 rankable positives in the top 1, 3, 5, 10, 20, 50 or 100; best rank 306 of 7,751 (glycerol phenylbutyrate, PIGM-CDG), the others 1,534 to 4,863
- Its own popularity feature: ranks the truth drug better than the model on 7 of 7 rows
- 33-row CDG truth set (descriptive only): 11 of 21 positives in scope, 0 recovered; best rank 306 (T11)
- Rows listed here: 1,340 rebuilt-variant rows for 62 genes (the top 5 per gene are shown) and 96 panel rows for 23 genes

How to read it: The rebuilt OREVID proposes generic seizure, steroid and chorea drugs for CDG nodes (the same top drugs recur across genes) and does no better than its own popularity feature on the CDG truth set. It cannot propose mannose or govorestat (no node for them in the candidate set).

Limits shown:
- An ablated variant, not the production model; the panel rows are what the shipped panel displays and have no score.
- Unsigned: no direction of effect.
- Same code and data release as the author, so a reproduction and not an independent validation.

Comparison-table row: {'test': 'not scored', 'mpr': None, 'top25': None, 'gain': None, 'jack': None, 'null': None, 'cdg33': '11 in scope, 0 recovered'}

Files named: atlas/inputs/other_methods/orevid_ablation_hits.csv.gz, atlas/inputs/other_methods/orevid_panel_hits.csv, atlas/inputs/other_methods/orevid_full_summary.md


## Expression reversal (transcriptome and proteome) (key reversal): verdict chip 'Not scored on the sealed test'

What it does: Ranks L1000 compounds by how well their signature reverses the expression change of patient cells against controls: the NGLY1 transcriptome (the one contrast of four new series that passed the frozen gate) and the PMM2 organoid proteome.

In short: No compound passes the decoy test in either contrast, so the lists are nominal ranks.

Facts shown:
- NGLY1 contrast: 3 vs 3 donors; best decoy-corrected q 0.33 (no compound at q 0.10 or below); the signature is sex-confounded (20.5% of gate genes on chromosome X)
- PMM2 organoid contrast: 3 vs 2 lines, only the exploratory tier passes, sex unverified; best q 0.23
- 33-row CDG truth set, transcriptome arm: 2 of 21 positives in scope, 0 recovered; best rank 315 (T16)
- 33-row CDG truth set, proteomic arm: 1 of 21 positives in scope, 0 recovered

How to read it: Included for completeness. The top compounds are mostly unannotated screening compounds, and reversing a cancer-cell-line signature is not rescue of glycosylation. Neither contrast gives a hit that survives the decoy test.

Limits shown:
- One contrast per gene; patient cells against controls with few units.
- L1000 signatures come mostly from cancer lines.

Comparison-table row: {'test': 'not scored', 'mpr': None, 'top25': None, 'gain': None, 'jack': None, 'null': None, 'cdg33': '3 in scope, 0 recovered'}

Files named: atlas/inputs/other_methods/transcriptome_reversal_hits.csv, atlas/inputs/other_methods/proteomic_reversal_hits.csv


## Page-level statements

- Not validated means that the gain over a shuffled gene list stayed below 0.02 or rested on one or two disorders. It does not mean that the list is random: a mean percentile of 0.06 is far better than chance (0.5).
- A menu is not a finding. When the same drugs top the list of nearly every gene, the ranking says how often a drug treats metabolic disorders and not what is wrong in this gene.
- The 33-row CDG truth set was known while these methods were built, so what it shows is descriptive and not a test.
- Intro: None of them passed the sealed test as a gene-specific ranker, but several rank the true treatments of other disorders far above chance.
- Slide titles: 'Some methods beat chance; none passes the gene-specific gate'; 'About ten drugs top nearly every gene in both stacks'; 'The target matcher names an agent for only 8 of 198 genes'; 'MATRIX ranks the same drugs high for many CDG genes'; 'Accumulation and flux bypass reach few genes'; 'L1000 gives class hypotheses, mostly cytotoxic ones'; 'OREVID and expression reversal: nominal lists only'.
- Slide: both SGLT rows (G6PC3 and SLC37A4 with empagliflozin) are known positives of the 33-row CDG truth set, not new findings.
- Slide: 'Only the nutrient ranker passed the sealed test in part.'
- TxGNN is not shown: it was discarded (held-out AUROC 0.384 against 0.5).
