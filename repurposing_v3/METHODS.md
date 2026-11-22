# Methods: how the results are produced

This file explains how each part of the program works, in the order a reader meets it.
It describes frozen methods and cites the files that hold their code, configuration and results.
Every number that comes from a run is in the result files named here, not in this text alone.

## 1 Question and scope

The question is which software finds true treatments, tested on data it never saw, and what that means for congenital disorders of glycosylation (CDG).
A method is useful only if a sealed external test says so.
The test uses treatable inherited metabolic disorders that are not CDG; CDG genes never enter a test block.
Every hit is a hypothesis for the bench and never a recommendation.

## 2 Library, genes and labels

- Two item libraries were frozen before any label was collected: 1,613 nutrients, cofactors and metals (1,572 after merging stereo and salt forms) and 11,155 drugs (`shared/library_v2/LIBRARY_FROZEN.json`).
- The gene universe has 3,395 genes.
- Labels come from GeneReviews treatment sections, the Treatable-ID 2021 review and ChEMBL indications for non-CDG genes: 1,276 labelled pairs (639 positive, 288 contraindicated); a 192-row quality check agreed on 189 rows (`truth_v2/SELF_QA.md`).
- Genes that share a disorder form one cluster and a cluster is never split. There are 136 clusters and 218 genes: development (43 clusters, 224 positives), sealed block A (42 clusters, 162) and sealed block B (51 clusters, 157).
- Hashes of the sealed files were written before the first method was scored (`shared/SEALED_HASHES.txt`).

Sources (gene list and identifiers): [Ng et al. 2024, Mol Genet Metab](https://doi.org/10.1016/j.ymgme.2024.108476); [PanelApp UK, panel 25, version 8.8](https://panelapp.genomicsengland.co.uk/panels/25/); [PanelApp Australia, panel 68, version 2.3](https://panelapp-aus.org/panels/68/); [Seal et al. 2026, Nucleic Acids Res (HGNC)](https://www.genenames.org/); [UniProt Consortium 2025, Nucleic Acids Res](https://www.uniprot.org/).
Sources (labels of the sealed test): [GeneReviews (Adam et al., eds)](https://www.ncbi.nlm.nih.gov/books/NBK1116/); [Hoytema van Konijnenburg et al. 2021, Orphanet J Rare Dis](https://doi.org/10.1186/s13023-021-01727-2); [Zdrazil et al. 2024, Nucleic Acids Res (ChEMBL)](https://www.ebi.ac.uk/chembl/); [NCBI Literature Archive (GeneReviews bulk file)](https://ftp.ncbi.nlm.nih.gov/pub/litarch/).
Sources (names and structures of the items): [Malik et al. 2026, Nucleic Acids Res (ChEBI)](https://www.ebi.ac.uk/chebi/); [Corsello et al. 2017, Nat Med (Drug Repurposing Hub)](https://repo-hub.broadinstitute.org/repurposing); [Kim et al. 2026, Nucleic Acids Res (PubChem)](https://pubchem.ncbi.nlm.nih.gov/); [Chambers et al. 2013, J Cheminform (UniChem)](https://www.ebi.ac.uk/unichem/).

## 3 The nutrient and cofactor ranker

The ranker has three parts: evidence layers, an additive score and a stack.
Its code and frozen configuration are in `methods/cofactors_v2` and `benchmark/stack_v2/N1_nutr_primary`; the protocol is `methods/cofactors_v2/PROTOCOL_V2.md`.

### 3.1 Evidence layers

Each layer turns public annotation into evidence for a (gene, item) pair.
No truth file was read when the layers were written; the rules written after reading development labels are listed in `MOTIVATED_BY_TRUTH.csv`.

- UniProt tiers: tier 1 is an experimental cofactor comment or transported substance, 2 the same without experiment, 3 an activity regulator or activator, 4 a bound ligand or co-substrate, 5 a salvage precursor of a transported nucleotide sugar, 6 a CTD activity record and 7 a CTD expression record (the weakest).
- Variants near the site: disease missense variants (UniProt humsavar, ClinVar) within 6 angstrom of a cofactor binding site in an AlphaFold model, tested against a uniform-position null.
- Pathway records: UniProt PATHWAY comments, cofactor keywords, reactions that make, activate or attach a cofactor, and transport reactions.
- Reaction products and substrates: participants of the gene's catalytic reactions in the physiological direction (Rhea, UniProt), with currency metabolites removed.
- Safety flags from the EFSA tolerable upper intake overview are reported but not used in ranking.

Sources (annotation read by the layers): [UniProt Consortium 2025, Nucleic Acids Res](https://www.uniprot.org/); [Bansal et al. 2022, Nucleic Acids Res (Rhea)](https://www.rhea-db.org/); [Landrum et al. 2025, Nucleic Acids Res (ClinVar)](https://www.ncbi.nlm.nih.gov/clinvar/); [Bertoni et al. 2026, Nucleic Acids Res (AlphaFold DB)](https://alphafold.ebi.ac.uk/); [Davis et al. 2026, Nucleic Acids Res (CTD)](https://ctdbase.org/); [EFSA 2025 (UL overview, version 11)](https://www.efsa.europa.eu/sites/default/files/assets/UL_Summary_tables.pdf); [Malik et al. 2026, Nucleic Acids Res (ChEBI)](https://www.ebi.ac.uk/chebi/).

### 3.2 Additive score

For a gene g and an item n the score is the weighted sum of the layers present.

`score = 0.5 T + 0.5 K + 0.5 P + 1 W + 1 R + 4 E + 1 X - 1 S`

T is the tier mapped to 7 points for tier 1 down to 1 point for tier 7.
K is the smaller of 4 and the negative log of the variant p value.
P is the route points of a pathway record, up to 3.
W is 1 for a cofactor keyword and R is 2 for a product in the physiological direction and 1 otherwise.
E marks a pathway end product, X a transported species and S a pathway substrate, which is subtracted.
A plain substrate has weight 0.
The weights come from a grid of 46,656 vectors scored by leave-one-cluster-out on development data only, and are frozen in `methods/cofactors_v2/config/weights_tuned.json`.

### 3.3 Stack

The additive score alone does not beat a table of how often an item treats other disorders, so the ranker adds that table on purpose.
Features per gene and item are the percentile of the item inside the gene's list, a listed flag, a popularity prior, a contraindication prior and a reaction-adjacency flag.
The popularity prior is the log of one plus the number of training disorder clusters in which the item is a positive, leaving out the gene's own cluster; the contraindication prior is built the same way from contraindicated pairs.
Reaction adjacency is 1 when the item is a substrate, product or cofactor of an enzyme of the gene in Human-GEM or UniProt.
An L2 logistic regression on standardised features with cluster-balanced weights is fitted on development data; its strength C is chosen by leave-cluster-out cross-validation on the mean percentile of held-out positives (`benchmark/harness/stack.py`).

### 3.4 Release model for CDG genes

For the CDG hit table the same features are refit on every labelled block (development, A, B and the 33-row CDG truth); the table lists the top 10 per gene and the top 5 gene-specific items.
The release model is not itself scored on any block; its evidence is the block B verdict of the frozen ranker (`benchmark/release`).

## 4 Other methods that were tested

- Flux bypass (`methods/metabolic_v2`): Human-GEM v2.1.1 extended with a patch of 1,407 rows (written by rules and curated additions) is used to knock out each of 723 genes, find which of 88 general objectives (glycosylation precursors, glycan products, nucleotides, lipids, biomass) fall to at most 5 percent of wild type, and test each supplement alone.
- Accumulation (`methods/accumulation_v2`): how much a metabolite is forced to pile up when a gene is lost, and which enzyme inhibitor lowers the pile-up.
- Target matcher (`methods/targets_v2`): drugs with a recorded action on the gene's protein, a paralog or a signed regulator, judged for direction.
- MATRIX (`methods/matrix_v2`): published drug-disease scores taken for the gene's disease nodes; unsigned, and a fixed menu for every gene.
- PMM2 chaperone docking (`methods/pmm2_chaperone`) and the GLM101 proteome re-analysis (`methods/glm101_pass3`): small targeted studies that could not be completed or tested.

Sources (flux bypass): [Orth et al. 2010, Nat Biotechnol](https://doi.org/10.1038/nbt.1614); [Robinson et al. 2020, Sci Signal](https://doi.org/10.1126/scisignal.aaz1482); [Human-GEM v2.1.1 (GitHub)](https://github.com/SysBioChalmers/Human-GEM); [Ebrahim et al. 2013, BMC Syst Biol (COBRApy)](https://github.com/opencobra/cobrapy); [Huangfu and Hall 2018, Math Program Comput (HiGHS)](https://github.com/ERGO-Code/HiGHS); [Bornstein et al. 2008, Bioinformatics (libSBML)](https://sbml.org/software/libsbml/); [UniProt Consortium 2025, Nucleic Acids Res](https://www.uniprot.org/); [Bansal et al. 2022, Nucleic Acids Res (Rhea)](https://www.rhea-db.org/); [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/); [Veiga-da-Cunha et al. 2019, PNAS](https://doi.org/10.1073/pnas.1816143116).
Sources (accumulation module): [Robinson et al. 2020, Sci Signal](https://doi.org/10.1126/scisignal.aaz1482); [Human-GEM v2.1.1 (GitHub)](https://github.com/SysBioChalmers/Human-GEM); [Ebrahim et al. 2013, BMC Syst Biol (COBRApy)](https://github.com/opencobra/cobrapy); [Huangfu and Hall 2018, Math Program Comput (HiGHS)](https://github.com/ERGO-Code/HiGHS); [Bornstein et al. 2008, Bioinformatics (libSBML)](https://sbml.org/software/libsbml/); [Zdrazil et al. 2024, Nucleic Acids Res (ChEMBL)](https://www.ebi.ac.uk/chembl/); [Veiga-da-Cunha et al. 2019, PNAS](https://doi.org/10.1073/pnas.1816143116); [Wortmann et al. 2020, Blood](https://doi.org/10.1182/blood.2019004465).
Sources (target matcher): [Zdrazil et al. 2024, Nucleic Acids Res (ChEMBL)](https://www.ebi.ac.uk/chembl/); [Buniello et al. 2025, Nucleic Acids Res (Open Targets)](https://platform.opentargets.org/); [Cannon et al. 2024, Nucleic Acids Res (DGIdb 5.0)](https://dgidb.org/); [Türei et al. 2026, Nucleic Acids Res (OmniPath)](https://omnipathdb.org/); [Lo Surdo et al. 2026, Nucleic Acids Res (SIGNOR 4.0)](https://signor.uniroma2.it/); [UniProt Consortium 2025, Nucleic Acids Res](https://www.uniprot.org/); [Kim et al. 2026, Nucleic Acids Res (PubChem)](https://pubchem.ncbi.nlm.nih.gov/); [Sheils et al. 2021, Nucleic Acids Res (Pharos)](https://pharos.nih.gov/).
Sources (MATRIX): [Hempstead et al. 2025, REPO4EU (Every Cure platform)](https://doi.org/10.58647/rexpo.25000098.v1); [MATRIX code (GitHub, Every Cure)](https://github.com/everycure-org/matrix); [MATRIX scores (Hugging Face, Every Cure)](https://huggingface.co/datasets/everycure/matrix-scores); [MATRIX drug and disease lists (Hugging Face)](https://huggingface.co/everycure); [DeLuca et al. 2026, Nucleic Acids Res](https://doi.org/10.1093/nar/gkaf1312); [Fajgenbaum et al. 2025, Lancet Haematol](https://doi.org/10.1016/S2352-3026(24)00278-3).
Sources (PMM2 chaperone docking): [Eberhardt et al. 2021, J Chem Inf Model (AutoDock Vina 1.2)](https://github.com/forlilab/AutoDock-Vina); [RDKit 2026.09.2](https://github.com/rdkit/rdkit); [Burley et al. 2025, Nucleic Acids Res (RCSB PDB)](https://www.rcsb.org/); [Bertoni et al. 2026, Nucleic Acids Res (AlphaFold DB)](https://alphafold.ebi.ac.uk/); [UniProt Consortium 2025, Nucleic Acids Res](https://www.uniprot.org/); [Corsello et al. 2017, Nat Med (Drug Repurposing Hub)](https://repo-hub.broadinstitute.org/repurposing); [Kim et al. 2026, Nucleic Acids Res (PubChem)](https://pubchem.ncbi.nlm.nih.gov/); [Jeffryes et al. 2026, Nucleic Acids Res (Europe PMC)](https://europepmc.org/); [Priem et al. 2022, OpenAlex](https://openalex.org/).
Sources (GLM101 proteome): [PRIDE PXD050018](https://www.ebi.ac.uk/pride/archive/projects/PXD050018); [Budhraja et al. 2024, Mol Genet Metab](https://doi.org/10.1016/j.ymgme.2024.108487); [Ritchie et al. 2015, Nucleic Acids Res (limma)](https://bioconductor.org/packages/limma/); [Binns et al. 2009, Bioinformatics (QuickGO)](https://www.ebi.ac.uk/QuickGO/).

## 5 How a method is scored

- Percentile: the items are ranked for the gene and the true treatment gets the mid-rank percentile (items strictly better plus half of the ties) divided by the library size; chance is 0.5.
- Top-k recall counts ties against the method; the mean reciprocal rank is a second endpoint.
- Gene-shuffle null: the same ranking is applied to another gene; the gain is observed minus null.
- Intervals come from a cluster bootstrap; a jackknife drops one cluster and a second check drops the two most influential clusters.
- Baselines: a popularity table that leaves the evaluated cluster out, and reaction adjacency.
- Contraindicated pairs are tested against the positives with a one-sided Mann-Whitney test.
- Gates on block A: G1 at least 20 covered positives; G2 percentile below 0.5, shuffle p below 0.01 and (amended) a gain of at least 0.02 that survives the jackknife and dropping two clusters; G3 beats both baselines with p below 0.05 (G3b adds the reciprocal rank); G4 top-10 recall at least three times chance; G5 contraindicated pairs rank worse than positives.
- Verdicts: validated, partly validated (skill and baselines pass, safety does not), not validated, inconclusive for power.
- Three gate amendments were written after block A was scored and before block B was opened; Amendment 2 fixed how block B would be used. Block B was opened once, for five frozen rankers (`benchmark/B_FREEZE.json`, 20 Nov 2026 15:20:57 UTC).
- The scorer is `benchmark/harness/score.py` with 15 tests; each method has a `PROTOCOL_FROZEN.json` with the hashes of its code, configuration and outputs, checked by `benchmark/harness/verify_freeze.py`.

## 6 Blinded literature check

- Pairs: 116 hits and 189 matched controls (the same compound paired with another CDG gene, and the same gene paired with a popularity-matched compound) plus 16 calibration pairs (8 textbook positives and 8 nonsense pairs).
- Records: public abstracts (Europe PMC) and trial records (ClinicalTrials.gov) found by gene and compound name.
- Grading: graders saw records without labels and graded each pair from E0 (nothing found) to E5 (established) by `litcheck/RUBRIC.md`; a second grader read a random 25 percent.
- The analysis plan (primary outcome E3 or higher; Fisher exact tests, gene-level bootstrap, Holm adjustment) was hashed before any retrieval.
- Result: calibration passed, the primary criterion was not met (0 in every group), and the secondary outcome (E2 or higher) was 13 of 72 specific hits against 0 of 72 controls (`benchmark/results/litcheck_v3_summary.md`).

Sources (records searched): [Jeffryes et al. 2026, Nucleic Acids Res (Europe PMC)](https://europepmc.org/); [Zarin et al. 2011, N Engl J Med (ClinicalTrials.gov)](https://clinicaltrials.gov/data-api/api); [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/).

## 7 Pathway maps, tiers and the atlas

The atlas explains the rows of the CDG hit table; it changes no rank.
Its code is in `atlas/code` and one command rebuilds it (`atlas/run_atlas.sh`).

### 7.1 Model and graph

- The extended Human-GEM (`methods/metabolic_v2/model`) is read from SBML.
- A directed graph links the non-currency substrates of each reaction to its non-currency products in the directions the bounds allow.
- Currency and cofactor species (ATP, ADP, NAD(P)H, CoA, water, phosphate, nucleotide leaving groups and similar) never link two steps; nucleotides are allowed only for nucleoside and nucleotide sugar routes.
- Carbon hubs and amino acids (pyruvate, glutamate, acetyl-CoA and similar) cannot be intermediates of a route, though they may be its source or target.
- A transport or antiport reaction links only the same species across compartments.
- Reactions without a gene are used only if they are transport, diffusion or a row of the extension patch (identifier prefix MCX_); conjugation reactions (UGT, SULT) are never used.
- A nucleotide keeps its base.
  A reaction that only moves a phosphate between nucleotides (UDP and CDP to UMP and CTP) links nucleotides of the same base only, and a phosphate donor's leaving group (the diphosphate of UTP or GTP) is not a conversion product of the other substrate.
  tRNA, RNA, DNA and thioredoxin pools never link two steps.
- A few conversions that Human-GEM lists only in the direction opposite to the physiological one are barred (5,6-dihydrouracil to uracil, galactitol to galactose, lactose-6-phosphate to lactose), as are promiscuous side activities met during development (UGP2 on galactose-1-phosphate, N-acetylneuraminate lyase in the synthesis direction, pyruvate kinase as a nucleoside diphosphate kinase) and two gene symbols that the model lists beside the real catalyst (CEMP1, APOBEC4).

Sources (model and solver): [Robinson et al. 2020, Sci Signal](https://doi.org/10.1126/scisignal.aaz1482); [Human-GEM v2.1.1 (GitHub)](https://github.com/SysBioChalmers/Human-GEM); [Huangfu and Hall 2018, Math Program Comput (HiGHS)](https://github.com/ERGO-Code/HiGHS); [Bornstein et al. 2008, Bioinformatics (libSBML)](https://sbml.org/software/libsbml/).

### 7.2 Route search and balance check

- The cheapest route from the supplement's exchange species to the target is found by Dijkstra search; each step costs 1 plus a penalty for hubs, and a reversible step used backwards costs more (nucleotide kinases, which move a phosphate in either direction, are exempt).
  Among parallel reactions of one step the plainest one is shown: the one with the fewest extra species that are not currency, then the one with the most catalysing genes.
- A route is kept only if its reactions, run alone in a small linear program, consume the source at one unit and make the target with every route species balanced (currency, nucleotides and a few cell co-substrates are free).
  This rejects a pair of species that are the co-substrate and co-product of one reaction.
- If the best route fails the check, steps are banned in turn and the search repeats, up to a fixed budget.
- For a bypass the deficient gene's own reactions are removed first; the target is the product of its reaction or the objectives that the flux model restores.
  For a gene that makes a pool itself (CAD makes the pyrimidine nucleotides and their sugars), the balance check does not treat that pool as free, so a route may not consume it as a co-substrate: glucose cannot bypass CAD through UGP2, which needs the UTP that CAD makes, while uridine can.

### 7.3 Roles, tiers and maps

- Roles come from the evidence records of each pair: transported species, precursor of a transported sugar, bypass, product, cofactor or ligand, substrate, participant, pathway record, curated record only.
- The primary role follows a fixed priority; the map is drawn for it: the route ends at the product of the deficient step, at the cofactor of the enzyme, at the transported species, or at the substrate pool.
- Items are classed as supplement, participant (nucleotides, nucleotide sugars, activated cofactors) or bulk species by name rules and library labels; participants are shown with the supplements that reach them.
- Tier A is a supplement with a computed route or a direct transport mechanism, or an experimental cofactor record; B is weaker mechanism or a precursor-only item; C a participant of the gene's own reaction; D a toxicology-derived record without mechanism; E the generic base-rate list.
- Caps lower a tier and never raise it.
  B at most: a pair that the earlier prior-art check found contradicted, an item that humans do not absorb intact (lactose, chitobiose, galactosylglycerol), a phosphate ester, a transport record that has no transport reaction in the model, a salvage precursor of a nucleotide sugar on non-experimental evidence, a shared-pool cofactor (NAD, NADP, CoA, FAD, FMN) without disease variants clustering at its site (p below 0.05 with at least 5 variants), and a few curated gene and item pairs.
  C at most: toxic or waste items (oxalate, sulfite, galactitol), cobalt and nickel (no nutrient role in humans), the product of a degradative enzyme or of a mutarotase (the defect stores the substrate), an antiport partner (CMP for SLC35A1), a member of the pyridine nucleotide pool that is neither the annotated ligand nor its direct precursor, and a flux-model bypass for which no route and no precursor was found.
  AMP, ADP and ATP are energy currency and have no supply route; a nucleotide is reached only from a nucleoside or base of its own family (pyrimidine or purine).
  The lists behind the caps are hand-written in `atlas/code/leads.py`.
- Tiers are a transparent heuristic for reading; the sealed test validated the ranking and not the tiers or the routes.

### 7.4 Quality check

- The route finder is checked against textbook routes (`atlas/qa`): 20 of 20 on the set it was tuned on, and 10 of 12 at the first run on a set written before it was run, 11 of 12 after two defects of the test and of the balance check were fixed.
- The one route it cannot verify is the Leloir cycle with UDP-glucose as target, because UDP-glucose is also the catalytic carrier.
- A language model read sampled records for biochemical errors in four rounds, 194 different records in all, and a scan of every displayed route followed; the findings, the rules that they led to and the remaining errors are in `KNOWN_DEFECTS.md` item 31 and in `atlas/qa/review/`.
  It is not a review by a glycosylation biochemist.
- All 489 maps and all 76 slides were checked for text that overflows its box with the fonts embedded in the pages (`atlas/code/qa_overflow.py`, headless Chrome), every page of the atlas (242 routes) was opened at 390 and 1280 px without sideways scrolling or script errors, the pages need nothing outside themselves, and the build is byte-identical on repeat and from the package copy.
- 88 tests cover the route finder rules on a toy model, the renderer, the parsers and invariants of the built data (`atlas/tests`).

## 8 Reproducibility

- Python environments are pinned per method with hash-checked lock files; run Python with `-I`.
- `bash atlas/run_atlas.sh` rebuilds the atlas data, the Other methods data, both HTML pages and the route-quality tables, and checks every map and slide for overflowing text and every page of the atlas for sideways scrolling and script errors when Chrome is installed; with the same inputs, `PYTHONHASHSEED=0` and `SOURCE_DATE_EPOCH` it gives identical bytes.
- `bash benchmark/reproduce_N1.sh <python>` rebuilds the primary ranker and compares it with the frozen hash.
- `MANIFEST.sha256` lists every file; `SKIPPED_LARGE_FILES.tsv` lists files over 25 MB with their hashes.

## 9 Limits

- The sealed test used non-CDG disorders; a CDG benefit is a hypothesis.
- The ranker does not push contraindicated items down, and no lead carries a dose.
- A listed cofactor is not necessarily limiting; a route in a model ignores kinetics, transport saturation, tissue exposure and residual enzyme activity.
- Substrate amplification and cofactor supplementation cannot help a null allele; bypass can.
- The nutrient library lacks sialic acid and glucosamine as ranked items, and nucleoside precursors are thin.
- CTD-derived rows need citation and notification of CTD before any publication.

## 10 Other methods: top results

The tab "Other methods" of the atlas, the file `atlas/dist/cdg_other_methods_top_results.csv` and the section "Other methods" of the deck list the top results of every method that was run on the 198 CDG genes and that is not the nutrient ranker.
They change no rank and no tier of the nutrient leads.
Their purpose is that no result is hidden and that no list is read without its verdict.
The builder is `atlas/code/build_other_methods.py`; its data file is `atlas/data/other_methods.json`.

- What is listed: the two drug stacks D2 (target matcher, accumulation module, MATRIX and a drug popularity prior) and D1 (the same without MATRIX), each as the top 10 drugs of every CDG gene from its frozen `scores_long.csv.gz` (1,980 rows, 198 genes each); every row of the target matcher's CDG output (32 rows, 8 genes) with the first reason for silence per gene; the 20 best drugs per gene and disorder label of MATRIX (3,880 rows, 183 genes) with the disease node that was scored; the accumulation module (28 rows, 2 genes) and the flux bypass model (51 rows, 10 genes); the supported tiers of L1000 (187 rows, 69 genes) and the 14 compound classes of the table, with a flag for cytotoxic classes; the OREVID rebuild (top 5 per gene) and its shipped panel (431 rows, 64 genes); the top 10 of two expression-reversal contrasts (20 rows, 2 genes); 8,589 rows in all.
- TxGNN is not listed: it was discarded (held-out AUROC 0.384, chance 0.5).
- The menu: a drug that is in the top 10 of at least half of the CDG genes (the two stacks) or in the top 20 of at least a quarter of the genes with a MATRIX list.
  A menu says how often a drug treats metabolic disorders, not what is wrong in a gene; the pages mark it and show the entries beyond it.
- Every method carries its numbers from the scorer summaries in `benchmark/results` (block B for the two stacks, block A for the target matcher, MATRIX, accumulation and flux) or from the development run where no sealed score exists: mean percentile (chance 0.5), recall in the top 10, 25 and 100, the gene-specific gain over the gene-shuffle null (also without one and without two disorder clusters), the contraindicated pairs and the verdict.
  The builder reads them from the summaries and a test compares them; the L1000, OREVID and reversal methods were not scored on a sealed block and show the first program's scoreboard of the 33-row truth set instead.
- The 33-row CDG truth set was known while these methods were built, and the stacks were trained on it; a number from it is descriptive and never a test.
- Direction: the target matcher, the accumulation module and L1000 judge a direction (the recorded action goes the way the gene needs, or the compound raises the transcript); MATRIX, OREVID and the reversal arms do not, and the stacks carry no direction in their scores.
- The first-program tables that the v3 method folders do not hold (the L1000 hits and class results, the OREVID rebuild and panel, the two reversal arms, the per-gene coverage of the target matcher and the scoreboard) are kept as compact copies in `atlas/inputs/other_methods/`; `SOURCES.tsv` there lists the hash of every original and of every copy.

Sources (L1000): [Subramanian et al. 2017, Cell](https://doi.org/10.1016/j.cell.2017.10.049); [Evangelista et al. 2022, Nucleic Acids Res (SigCom LINCS)](https://maayanlab.cloud/sigcom-lincs/); [Xie et al. 2021, Curr Protoc (Enrichr)](https://maayanlab.cloud/Enrichr/); [Corsello et al. 2017, Nat Med (Drug Repurposing Hub)](https://repo-hub.broadinstitute.org/repurposing); [CLUE (LINCS2020 beta metadata)](https://clue.io/).
Sources (OREVID): [Quadrada Jane 2026, Preprints.org](https://doi.org/10.20944/preprints202610.1918.v3); [OREVID v1.3.0 (Zenodo, GitHub)](https://github.com/orevid-org/orevid); [OREVID website](https://orevid.org/); [Chandak et al. 2023, Sci Data](https://doi.org/10.1038/s41597-023-01960-3); [Buniello et al. 2025, Nucleic Acids Res (Open Targets)](https://platform.opentargets.org/); [Szklarczyk et al. 2025, Nucleic Acids Res (STRING)](https://string-db.org/); [Wei et al. 2024, Nucleic Acids Res (PubTator 3.0)](https://www.ncbi.nlm.nih.gov/research/pubtator3/); [Davis et al. 2026, Nucleic Acids Res (CTD)](https://ctdbase.org/); [Seal et al. 2026, Nucleic Acids Res (HGNC)](https://www.genenames.org/); [Vasilevsky et al. 2022, medRxiv (Mondo)](https://github.com/monarch-initiative/mondo); [Gargano et al. 2024, Nucleic Acids Res (HPO)](https://hpo.jax.org/); [FDA Orange Book and Purple Book](https://www.fda.gov/drugs/drug-approvals-and-databases/approved-drug-products-therapeutic-equivalence-evaluations-orange-book); [EMA medicines data](https://www.ema.europa.eu/en/medicines/download-medicine-data).
Sources (expression reversal): [GEO GSE197454](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197454); [PRIDE PXD044647](https://www.ebi.ac.uk/pride/archive/projects/PXD044647); [Clough et al. 2024, Nucleic Acids Res (GEO)](https://www.ncbi.nlm.nih.gov/geo/); [Perez-Riverol et al. 2025, Nucleic Acids Res (PRIDE)](https://www.ebi.ac.uk/pride/); [Corsello et al. 2017, Nat Med (Drug Repurposing Hub)](https://repo-hub.broadinstitute.org/repurposing); [CLUE (LINCS2020 beta metadata)](https://clue.io/); [Zdrazil et al. 2024, Nucleic Acids Res (ChEMBL)](https://www.ebi.ac.uk/chembl/); [Manole et al. 2023, Cell Rep](https://doi.org/10.1016/j.celrep.2023.113466); [Radenkovic et al. 2024, Cell Rep](https://doi.org/10.1016/j.celrep.2024.113883).
Sources (TxGNN, which is not listed): [Huang et al. 2024, Nat Med](https://doi.org/10.1038/s41591-024-03233-x); [TxGNN code (GitHub)](https://github.com/mims-harvard/TxGNN); [Chandak et al. 2023, Sci Data](https://doi.org/10.1038/s41597-023-01960-3).

## 11 Sources

Every method, database, dataset and paper named in this file is listed in `REFERENCES.md` with the version that the programme used, what it was used for and the check of its link.
The lines "Sources" under the sections above give the sources of that section as links.
The tables behind the list are in `atlas/inputs/sources/`: `references.csv` (99 curated sources), `literature.csv` (239 papers and trials, resolved through PubMed, Crossref, Europe PMC and ClinicalTrials.gov) and `checks.csv` (the result of every link and title check, written by `atlas/code/verify_references.py`).
`atlas/code/build_references.py` turns them into the Sources tab of the atlas, the Sources slides of the deck, `REFERENCES.md` and `cdg_sources.csv`, and stops when the tables are inconsistent.
Links were checked on 2026-11-22.
A checked link means that the identifier resolves and that the title is the one in the table, not that the source supports every sentence next to it.
Files of the package (code, frozen protocols, results) are named by their path and are not linked.

## 12 Confidence in a top hit

The tab Confidence of the atlas, the section "Confidence in hits" of the deck and the two tables `atlas/dist/cdg_method_confidence.csv` and `atlas/dist/cdg_compound_weights.csv` say how much weight the top hit of each method deserves and which compound of a gene to weigh first.
They change no rank and no tier of the nutrient leads.
The builder is `atlas/code/build_confidence.py`; its data file is `atlas/data/confidence.json`.

- The ladder has six rungs, set by the gates of the sealed test (section 5) and not by judgement.
  Rung 4 is a passed gene-specific gate (G2).
  Rung 3 is enrichment (G4, top-10 recall at least 3 times chance) without it.
  Rung 2 is a method that was scored with neither, or that is below chance on its own held-out diseases (the TxGNN refit).
  Rung 1 is a method that was not scored on a sealed block, and rung 0 has no ranked list.
  Rung 5 would be a prospective test at the bench or in patients; no method has reached it.
  The tests check every rung against its gates.
- Every number of the charts is read from the scorer summaries in `benchmark/results`.
  Three things come from the pair files next to them: the recall of a popularity table at each cutoff, the number of top-10 hits that a popularity table would not have shown, and the share of genes whose list holds at least one covered true treatment in the top k (the gene-level share).
  The interval of a gene-level share is a 95% interval from 10,000 bootstrap resamples of disorder clusters (seed 20261119); the intervals of the recall are the scorer's.
  The builder recomputes the recall of every method from its pair file and stops when it differs from the scorer's.
  Blocks A and B hold different disorders, and the nutrient library has 1,572 items against 11,155 drugs, so rows are compared within a library.
- The published benchmarks are in `atlas/inputs/benchmarks/published_benchmarks.csv`, one row per result that a paper reports (17 rows).
  A row names its source (an id of `references.csv` or a PubMed id of `literature.csv`), how much of the source was read, who tested (the authors or a third party), the design, the metric, the result with its numbers and what limits it.
  The sources were read on 22 Nov 2026: the full text of Huang et al. 2024 (TxGNN), the abstract and the README of the OREVID release, the abstracts of the L1000, Human-GEM and two connectivity-map evaluations, and the documentation of MATRIX at the pinned commit.
  The platform paper of MATRIX could not be read (the page answers scripts with a challenge and the Crossref record has no abstract) and no MATRIX performance number was found in its documentation or in the release notes that a search returned.
  The tests check that every source exists and that the numbers that the page and the deck quote are in the rows, and `atlas/code/verify_published_benchmarks.py` (it needs a network) finds every number of the column `result` in the text of its source; on 22 Nov 2026 none was missing.
- The weighing of the compounds of a gene is a reading rule and not a tested score.
  For each gene the builder collects every compound that a method names (the nutrient leads of tiers A to D, the entries of the drug stacks beyond their menu that the target matcher or the accumulation module also names, every row of the target matcher, the five best MATRIX entries beyond its menu, the accumulation and flux rows) and every compound of the 33-row truth set, and puts each one in a group.
  1. Weigh most: patient evidence for this gene (a row of the truth set of tier A or B, or a prior-art grade of E4 or E5 of the earlier shortlist for the item itself), or named by the nutrient ranker with a mechanism (tier A or B).
  2. Weigh next: weak evidence (truth set tier C or grade E3) or evidence for a symptom only; a participant that the ranker names with a mechanism (made in cells, not given as such); a route-backed bypass (tier A or B) that only the flux model names; a drug entry beyond the menu that the target matcher (a direct, complex or paralog row in the right direction) or the accumulation module ties to the gene's own protein or reaction.
  3. Weigh least: base-rate nutrients, menu drugs, participants and curated records of tiers C and D, entries that only MATRIX or a popularity prior names, signed-regulator and wrong-direction rows of the target matcher, and the entries of L1000, OREVID and expression reversal.
  4. Evidence against: a negative trial or negative knowledge of the truth set, or a pair that the earlier check found contradicted; it overrides the other groups.
  Within a group the order is the strength of the evidence, the tier, the gene-specific rank of the ranker, the best rung of the methods that name the compound and the overall rank.
  Agreement of several methods is not used, because the methods share inputs: both drug stacks contain the target matcher and the accumulation module, D2 also MATRIX, and the leads with a route use the flux model.
  An entry that only MATRIX or a popularity prior names is weighed least because MATRIX showed no gene-specific gain on the sealed test and the prior is the menu.
  The pair P15 (PMM2 and ADP-mannose) has the evidence level E5 in the earlier shortlist, which applies to the concept of mannose-1-phosphate replacement and not to the item; a note in `atlas/inputs/sources/pair_notes.csv` marks it and the weighing gives it no patient evidence.
  Of the 198 genes, 65 have a compound in the first group, 32 in the second and 4 have evidence against a compound; for the others nothing has more than hypothesis-level support.
  The weights of every compound of every gene (5,498 rows) are in `atlas/dist/cdg_compound_weights.csv`.

Sources (published benchmarks): [Huang et al. 2024, Nat Med](https://doi.org/10.1038/s41591-024-03233-x); [Quadrada Jane 2026, Preprints.org](https://doi.org/10.20944/preprints202610.1918.v3); [OREVID v1.3.0 (Zenodo, GitHub)](https://github.com/orevid-org/orevid); [MATRIX code (GitHub, Every Cure)](https://github.com/everycure-org/matrix); [Hempstead et al. 2025, REPO4EU (Every Cure platform)](https://doi.org/10.58647/rexpo.25000098.v1); [Subramanian et al. 2017, Cell](https://doi.org/10.1016/j.cell.2017.10.049); [Robinson et al. 2020, Sci Signal](https://doi.org/10.1126/scisignal.aaz1482).
Sources (independent evaluations of connectivity maps): [Lim and Pavlidis 2021, Sci Rep](https://doi.org/10.1038/s41598-021-97005-z); [Lin et al. 2020, Brief Bioinform](https://doi.org/10.1093/bib/bbz129).
