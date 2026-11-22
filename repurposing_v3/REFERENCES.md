# References and sources

This file lists the papers, repositories, databases and datasets behind the CDG atlas, the results deck and the package, with the version that the programme used and what it was used for.
It is written by `atlas/code/build_references.py` from the tables in `atlas/inputs/sources/`; do not edit it by hand.
Every link was checked on 2026-11-22 (`atlas/inputs/sources/README.md` says how).
A source marked "blocked" is a site that refuses scripted access; its title was checked through Crossref or PubMed and the link works in a browser.
The same content is in the atlas (tab Sources), in the deck (section Sources) and in `standalone_reports/cdg_sources.csv`.

## Methods and models

- **Huang et al. 2024, Nat Med** ([link](https://doi.org/10.1038/s41591-024-03233-x), [PubMed 39322717](https://pubmed.ncbi.nlm.nih.gov/39322717/))
  Huang K, Chandak P, Wang Q, Havaldar S, Vaid A, Leskovec J, et al. A foundation model for clinician-centered drug repurposing. Nature Medicine 30:3601-3613 (2024).
  Used for: TxGNN, a graph model for zero-shot drug repurposing, was fitted on the CDG data and scored on held-out diseases: its held-out indication AUROC was 0.384 against a chance level of 0.5, so it was discarded and is not listed among the other methods.
  The Confidence tab summarises its benchmarks (AUPRC against eight methods in random, zero-shot and nine disease-area splits, and a check against off-label use in electronic records).
  Used in: TxGNN, Confidence tab.
  Note: The medRxiv preprint of the same work is doi 10.1101/2023.03.19.23287458.
- **TxGNN code (GitHub)** ([link](https://github.com/mims-harvard/TxGNN))
  Zitnik Lab, Harvard University (mims-harvard). TxGNN: Zero-shot prediction of therapeutic use with geometric deep learning and clinician centered design. GitHub repository.
  Version used: commit 0e0203c3939f7d12da27aaf10e55daaff5424023.
  License or terms: MIT.
  Used for: Official public code of TxGNN.
  The program refitted its HeteroRGCN and DistMult-prototype architecture on leakage-aware splits of the CDG data, because the official pretrained weights could not be downloaded (both documented routes returned Google sign-in pages); the held-out result led to the discard of TxGNN.
  Used in: TxGNN.
  Note: Code of Huang et al. 2024 (txgnn_paper).
  The repository has no releases (GitHub API, checked 18 Nov 2026).
  The revision is the one recorded in the access check that the authors' archive keeps (not part of this repository).
- **TxGNN port (GitHub, cat-on-tree)** ([link](https://github.com/cat-on-tree/TxGNN))
  cat-on-tree (GitHub user). TxGNN version migration and reproduction (GitHub description, translated from Chinese). GitHub repository (2026).
  License or terms: MIT.
  Used for: Not used for any result; listed because it was checked as a possible replacement for TxGNN, which was discarded.
  Used in: TxGNN.
  Note: Checked on 19 Nov 2026 at the owner's request and not used for any result.
  GitHub shows a personal port of TxGNN (created 24 Sep 2026, MIT, no stars at the check on 21 Nov 2026).
- **Chandak et al. 2023, Sci Data** ([link](https://doi.org/10.1038/s41597-023-01960-3), [PubMed 36732524](https://pubmed.ncbi.nlm.nih.gov/36732524/))
  Chandak P, Huang K, Zitnik M. Building a knowledge graph to enable precision medicine. Scientific Data 10:67 (2023).
  Used for: PrimeKG is the knowledge graph behind OREVID; the OREVID rebuild could not propose mannose or govorestat because its candidate set has no node for them.
  Used in: OREVID, TxGNN.
  Note: TxGNN is also built on PrimeKG (the OREVID preprint retrains TxGNN on the same PrimeKG splits).
  The bioRxiv preprint is doi 10.1101/2022.05.01.489928.
- **DRKG (Ioannidis et al. 2020, GitHub)** ([link](https://github.com/gnn4dr/DRKG))
  Ioannidis VN, Song X, Manchanda S, Li M, Pan X, Zheng D, et al. DRKG - Drug Repurposing Knowledge Graph for Covid-19. GitHub repository (dataset) (2020).
  Version used: commit d4bb1974312013c4bd79a13e42c1d9492033f8c7.
  License or terms: Apache-2.0.
  Used for: Pretrained DRKG embeddings (TransE-L2, 97,238 entities, 107 relations) were scored for the Hetionet compound-treats-disease and GNBR treatment relations in the earlier stage 1-3 assessment; DRKG is not part of the v3 program.
  Used in: TxGNN.
  Note: DRKG has no journal paper: its README asks to cite the dataset (Ioannidis et al. 2020) and says that it integrates DrugBank, Hetionet, GNBR, STRING, IntAct and DGIdb, each with its own license.
  The repository path is gnn4dr/DRKG.
- **Biomni (Huang et al. 2025, bioRxiv)** ([link](https://github.com/snap-stanford/Biomni), [doi:10.1101/2025.05.30.656746](https://doi.org/10.1101/2025.05.30.656746), [PubMed 40501924](https://pubmed.ncbi.nlm.nih.gov/40501924/))
  Huang K, Zhang S, Wang H, Qu Y, Lu Y, Roohani Y, et al. Biomni: A General-Purpose Biomedical AI Agent. bioRxiv (preprint) (2025).
  Version used: commit 400c1f366b96a35ca253e13c9b06c5076af41d65.
  License or terms: Apache-2.0.
  Used for: Its pharmacology tool loaded the saved TxGNN predictions that the stage 1-3 assessment read; the two lookup files (predictions and name mapping) were verified byte for byte against Biomni's official public release.
  Used in: TxGNN.
  Note: The paper is a bioRxiv preprint; the program used only the public wrapper code.
- **Hempstead et al. 2025, REPO4EU (Every Cure platform)** ([link](https://doi.org/10.58647/rexpo.25000098.v1))
  Hempstead C, Alfonso N, Brokmeier P, Ford A, Goddeeris M, Heitmeier M, et al. Every Cure’s End-to-End AI-Enabled Drug Repurposing Platform: Integrating Human-in-the-Loop Expertise to Accelerate Impact. REPO4EU proceedings (30 Jun 2025) (2025).
  Used for: Describes the Every Cure MATRIX platform whose published drug-disease scores the program read.
  The scores are unsigned, give a fixed menu of drugs for each disease node, and carry a possible train-test leakage label.
  The Confidence tab records that the paper could not be read, so whatever numbers it reports are not in the atlas.
  Used in: MATRIX, drug ranker D2, Confidence tab.
  Note: Listed by Every Cure as its platform paper.
  The page the DOI points to (ScienceOpen) answers scripts with a Cloudflare challenge; the record was checked at Crossref.
- **MATRIX code (GitHub, Every Cure)** ([link](https://github.com/everycure-org/matrix))
  Every Cure. MATRIX pipeline repository of Every Cure (code and documentation). GitHub repository (2026).
  Version used: commit 233511014e57e440f3e955a415971475b4fbda84 (documentation).
  License or terms: Apache-2.0.
  Used for: Its documentation (ground-truth lists and the evaluation deep dive) was read for the leakage note: the pipeline trains on curated drug-disease treatment pairs, so sealed pairs may have been in its training data.
  The Confidence tab quotes what its documentation says about the evaluation (k-fold cross-validation, a time split, the metrics) and records that no performance number was found there.
  Used in: MATRIX, drug ranker D2, Confidence tab.
- **MATRIX scores (Hugging Face, Every Cure)** ([link](https://huggingface.co/datasets/everycure/matrix-scores))
  Every Cure. matrix-scores: predicted treatment scores for drug-disease pairs. Hugging Face dataset (10 parquet shards) (2026).
  Version used: commit 4a53314d0d354844464abd98409a406c42930691.
  Used for: The published score table (transformed_treat_score of every drug-disease pair): each CDG gene takes the scores of the diseases it causes, and 183 of the 198 CDG genes have a MATRIX list.
  Used in: MATRIX, drug ranker D2.
  Note: Dataset card: Every Cure KG v0.15.0 plus ARPA 5.5 proteomics edges; research use only; the dataset page shows no license tag.
- **MATRIX drug and disease lists (Hugging Face)** ([link](https://huggingface.co/everycure))
  Every Cure. drug-list and disease-list: the drugs and diseases that MATRIX scores. Hugging Face datasets (2026).
  Version used: drug-list commit dc75f85084baf6f014bb8242cacf14e2b301715d; disease-list commit c302a048c4018c94c855635a14849ca4a848e95f.
  License or terms: CC BY 4.0.
  Used for: The MATRIX drug list was mapped to the program's libraries (of 1,927 entries, 1,743 have scores; 1,406 map to the drug library, 141 to the nutrient library and 391 to neither) and the disease list defines the scored disease nodes.
  Used in: MATRIX, drug ranker D2.
  Note: Both dataset pages carry the license tag cc-by-4.0.
  An indications list (commit ac939696773dfcf2d3dd9801981bff2ca3fc8fcd) was copied but not used for scoring.
- **DeLuca et al. 2026, Nucleic Acids Res** ([link](https://doi.org/10.1093/nar/gkaf1312), [PubMed 41385096](https://pubmed.ncbi.nlm.nih.gov/41385096/))
  DeLuca M, Matentzoglu N, Sharp E, Li J, Hempstead C, Lim M, et al. Medicines, Diseases, Indications, and Contraindications (MeDIC): a foundational resource to support drug repurposing. Nucleic Acids Research 54:D1477-D1487 (2026).
  Used for: Background reference for the MATRIX drug and disease lists that the program read.
  Used in: MATRIX.
  Note: Listed because the Every Cure Hugging Face page names it as the description of how the MATRIX drug and disease lists were created; the program did not use the paper itself.
- **Fajgenbaum et al. 2025, Lancet Haematol** ([link](https://doi.org/10.1016/S2352-3026(24)00278-3), [PubMed 39909662](https://pubmed.ncbi.nlm.nih.gov/39909662/))
  Fajgenbaum DC, Nijim S, Mitchell G, Macak M, Bizon C, Tropsha A, et al. Pioneering a new field of computational pharmacophenomics to unlock the life-saving potential of existing medicines. The Lancet Haematology 12:e94-e96 (2025).
  Used for: Background reference on the Every Cure approach (computational pharmacophenomics).
  Used in: MATRIX.
  Note: Listed by Every Cure among its publications; the program did not use the paper itself.
- **Quadrada Jane 2026, Preprints.org** ([link](https://doi.org/10.20944/preprints202610.1918.v3))
  Quadrada Jané J. OREVID: Open, Evidence-Based Drug Repurposing with a Benchmark Against TxGNN. Preprints.org (MDPI), version 3 (2026).
  Used for: Describes OREVID, a knowledge-graph drug ranker.
  The program rebuilt it without its QTL-direction and Orphanet-gene paths and compared the author's population-level claims with the rebuild (within 0.015 on 35 comparisons); the rebuild is a reproduction and not an independent validation.
  The Confidence tab quotes its benchmark (zero-shot Recall@100, external approvals, the precision of the candidates that its website shows, a temporal test) and its re-run of TxGNN.
  Used in: OREVID, Confidence tab.
  Note: Single-author preprint, not peer reviewed.
  Crossref lists three versions (20, 22 and 27 Oct 2026); the row cites version 3, the one that the README of OREVID v1.3.0 names for citation.
  Which version the program read was not recorded.
  The preprints.org page answers scripts with HTTP 403.
- **OREVID v1.3.0 (Zenodo, GitHub)** ([link](https://github.com/orevid-org/orevid), [doi:10.5281/zenodo.23800955](https://doi.org/10.5281/zenodo.23800955))
  Quadrada Jané J. OREVID: Open Repurposing Evidence. Zenodo software release v1.3.0 (2026).
  Version used: tag v1.3.0.
  License or terms: Code MIT; data and results CC BY-NC-SA 4.0 (research use only).
  Used for: Release v1.3.0 of the OREVID code, rebuilt from public inputs with the feature set extra_no_ctd; its shipped panel for CDG nodes (docs/PANEL.md) was read as shipped output and not re-run.
  The Confidence tab reads its README for the benchmark table.
  Used in: OREVID, Confidence tab.
  Note: The Zenodo concept DOI (all versions) is 10.5281/zenodo.23323226, which the program's panel table cites together with v1.3.0; the DOI in this row is the record of v1.3.0 itself.
  The README of v1.3.0 gives the code license as MIT and the license of the data and results, which include the shipped panel docs/PANEL.md, as CC BY-NC-SA 4.0.
- **OREVID website** ([link](https://orevid.org/))
  Quadrada Jané J. OREVID: Open, evidence-based drug repurposing (website). orevid.org (2026).
  Used for: Website of OREVID; the program read its evidence-filtered panel for CDG nodes from the shipped file docs/PANEL.md of release v1.3.0.
  Used in: OREVID.
- **Evangelista et al. 2022, Nucleic Acids Res (SigCom LINCS)** ([link](https://maayanlab.cloud/sigcom-lincs/), [doi:10.1093/nar/gkac328](https://doi.org/10.1093/nar/gkac328), [PubMed 35524556](https://pubmed.ncbi.nlm.nih.gov/35524556/))
  Evangelista JE, Clarke DJB, Xie Z, Lachmann A, Jeon M, Chen K, et al. SigCom LINCS: data and metadata search engine for a million gene expression signatures. Nucleic Acids Research 50:W697-W709 (2022).
  Version used: consensus chemical signature matrix cp_mean_coeff_mat (S3 object dated 2022-03-30) and the SigCom data API.
  Used for: Consensus L1000 signatures of chemical compounds, CRISPR knockouts and shRNA knockdowns: the L1000 arms ask which compounds raise the transcript of a CDG gene and which reverse the signature of its knockdown, and the two expression-reversal contrasts (NGLY1 transcriptome, PMM2 proteome) were scored against the compound signatures.
  Used in: L1000 signatures, expression reversal.
- **Subramanian et al. 2017, Cell** ([link](https://doi.org/10.1016/j.cell.2017.10.049), [PubMed 29195078](https://pubmed.ncbi.nlm.nih.gov/29195078/))
  Subramanian A, Narayan R, Corsello SM, Peck DD, Natoli TE, Lu X, et al. A Next Generation Connectivity Map: L1000 Platform and the First 1,000,000 Profiles. Cell 171:1437-1452.e17 (2017).
  Used for: The L1000 platform and Connectivity Map data from which the consensus signatures derive; the transcriptional activity score (TAS) of a compound is carried in the L1000 and reversal tables.
  The Confidence tab quotes what the paper reports about the assay and about mechanism-of-action discovery.
  Used in: L1000 signatures, expression reversal, Confidence tab.
  Note: The bioRxiv preprint is doi 10.1101/136168.
- **Xie et al. 2021, Curr Protoc (Enrichr)** ([link](https://maayanlab.cloud/Enrichr/), [doi:10.1002/cpz1.90](https://doi.org/10.1002/cpz1.90), [PubMed 33780170](https://pubmed.ncbi.nlm.nih.gov/33780170/))
  Xie Z, Bailey A, Kuleshov MV, Clarke DJB, Evangelista JE, Jenkins SL, et al. Gene Set Knowledge Discovery with Enrichr. Current Protocols 1:e90 (2021).
  Used for: The Enrichr consensus up and down gene sets of chemical perturbations were compared with the SigCom matrix (mean containment of the Enrichr up set in the matrix top 250: 0.9995), and the Enrichr chemical and knockout consensus universes were used to count which CDG genes can be queried.
  Used in: L1000 signatures.
- **CLUE (LINCS2020 beta metadata)** ([link](https://clue.io/))
  Broad Institute (CLUE). CLUE: Connectivity Map data and tools portal (LINCS2020 beta metadata). clue.io.
  Used for: Perturbagen and signature metadata (LINCS2020 beta) named as a source of the expression-reversal tables.
  Used in: expression reversal, L1000 signatures.
  Note: The program's reversal tables cite CLUE LINCS2020 beta metadata next to the SigCom matrix, the Drug Repurposing Hub of 2020-03-24 and ChEMBL 37 chemical representations.
- **Robinson et al. 2020, Sci Signal** ([link](https://doi.org/10.1126/scisignal.aaz1482), [PubMed 32209698](https://pubmed.ncbi.nlm.nih.gov/32209698/))
  Robinson JL, Kocabaş P, Wang H, Cholley PE, Cook D, Nilsson A, et al. An atlas of human metabolism. Science Signaling 13:eaaz1482 (2020).
  Used for: Human-GEM is the genome-scale model of human metabolism that the flux bypass model, the accumulation module and the pathway maps of the atlas are built on (version 2.1.1, extended by a patch of 1,407 rows written by rules and curated additions); the truth builder read its gene and metabolite tables.
  The Confidence tab notes that its abstract names no test of predicting supplements that bypass a gene defect.
  Used in: flux bypass, accumulation module, pathway maps, nutrient ranker, sealed-test labels, Confidence tab.
- **Human-GEM v2.1.1 (GitHub)** ([link](https://github.com/SysBioChalmers/Human-GEM))
  SysBioChalmers. Human-GEM: The generic genome-scale metabolic model of Homo sapiens. GitHub repository (2026).
  Version used: tag v2.1.1.
  License or terms: CC-BY-4.0.
  Used for: Source of the model files in version 2.1.1 (released 7 Oct 2026) that the flux model, the accumulation module and the maps extend, and of the gene and metabolite tables that the truth builder read.
  Used in: flux bypass, accumulation module, pathway maps, sealed-test labels.
  Note: GitHub reports the CC-BY-4.0 license of the repository.
- **Ebrahim et al. 2013, BMC Syst Biol (COBRApy)** ([link](https://github.com/opencobra/cobrapy), [doi:10.1186/1752-0509-7-74](https://doi.org/10.1186/1752-0509-7-74), [PubMed 23927696](https://pubmed.ncbi.nlm.nih.gov/23927696/))
  Ebrahim A, Lerman JA, Palsson BO, Hyduke DR. COBRApy: COnstraints-Based Reconstruction and Analysis for Python. BMC Systems Biology 7:74 (2013).
  Version used: cobra 0.32.1 (pinned in methods/metabolic_v2/requirements.lock.txt).
  License or terms: GPL-2.0.
  Used for: COBRApy ran the flux balance analyses of the metabolic bypass model and the accumulation module.
  Used in: flux bypass, accumulation module.
- **Huangfu and Hall 2018, Math Program Comput (HiGHS)** ([link](https://github.com/ERGO-Code/HiGHS), [doi:10.1007/s12532-017-0130-5](https://doi.org/10.1007/s12532-017-0130-5))
  Huangfu Q, Hall JAJ. Parallelizing the dual revised simplex method. Mathematical Programming Computation 10:119-142 (2018).
  Version used: highspy 1.16.0 (pinned).
  License or terms: MIT.
  Used for: HiGHS solved the linear programs of the flux models (highspy); the pathway maps check the yield of every route with the same solver through SciPy 1.18.1 (linprog, method highs); a solver hang in the supplement screen is recorded in the README incidents.
  Used in: flux bypass, accumulation module, pathway maps.
- **Orth et al. 2010, Nat Biotechnol** ([link](https://doi.org/10.1038/nbt.1614), [PubMed 20212490](https://pubmed.ncbi.nlm.nih.gov/20212490/))
  Orth JD, Thiele I, Palsson BØ. What is flux balance analysis?. Nature Biotechnology 28:245-248 (2010).
  Used for: General reference for flux balance analysis, the method behind the flux bypass model and the accumulation module.
  Used in: flux bypass, accumulation module.
- **Bornstein et al. 2008, Bioinformatics (libSBML)** ([link](https://sbml.org/software/libsbml/), [doi:10.1093/bioinformatics/btn051](https://doi.org/10.1093/bioinformatics/btn051), [PubMed 18252737](https://pubmed.ncbi.nlm.nih.gov/18252737/))
  Bornstein BJ, Keating SM, Jouraku A, Hucka M. LibSBML: an API Library for SBML. Bioinformatics 24:880-881 (2008).
  Version used: python-libsbml 5.21.2 (pinned).
  Used for: Reads the SBML files of Human-GEM and of the extended model for the flux model, the accumulation module and the maps (python-libsbml is pinned in atlas/requirements.lock.txt and in the metabolic and accumulation methods).
  Used in: pathway maps, flux bypass, accumulation module.
- **Eberhardt et al. 2021, J Chem Inf Model (AutoDock Vina 1.2)** ([link](https://github.com/forlilab/AutoDock-Vina), [doi:10.1021/acs.jcim.1c00203](https://doi.org/10.1021/acs.jcim.1c00203), [PubMed 34278794](https://pubmed.ncbi.nlm.nih.gov/34278794/))
  Eberhardt J, Santos-Martins D, Tillack AF, Forli S. AutoDock Vina 1.2.0: New Docking Methods, Expanded Force Field, and Python Bindings. Journal of Chemical Information and Modeling 61:3891-3898 (2021).
  Version used: tag v1.2.7.
  License or terms: Apache-2.0.
  Used for: AutoDock Vina 1.2.7 (built with Boost 1.87.0) was run for the docking of the active compounds and property-matched decoys into PMM2 sites in the chaperone screen (exhaustiveness 8, seed 20261119); the docking was paused before it was completed and evaluated, so no docking score enters a result.
  Used in: PMM2 chaperone screen.
  Note: Original Vina paper: Trott and Olson 2010, J Comput Chem, doi 10.1002/jcc.21334 (PMID 19499576).
  The receptor and ligand preparation used Meeko 0.8.0 and PDB2PQR 3.8.0 (methods/pmm2_chaperone/README.md).
- **RDKit 2026.09.2** ([link](https://github.com/rdkit/rdkit))
  Landrum G and the RDKit contributors. RDKit: Open-source cheminformatics. GitHub repository.
  Version used: tag Release_2026_09_2.
  License or terms: BSD-3-Clause.
  Used for: Chemistry toolkit of the PMM2 chaperone screen: structure standardisation, descriptors for the property-matched decoys and the fingerprints of the ligand-based scores.
  Used in: PMM2 chaperone screen.
  Note: Pinned as rdkit 2026.9.2 in methods/pmm2_chaperone/requirements.lock.
- **Ritchie et al. 2015, Nucleic Acids Res (limma)** ([link](https://bioconductor.org/packages/limma/), [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007), [PubMed 25605792](https://pubmed.ncbi.nlm.nih.gov/25605792/))
  Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research 43:e47 (2015).
  Version used: limma 3.66.0 with R 4.5.
  License or terms: GPL (>= 2).
  Used for: Linear models with empirical Bayes moderation (trend on log2 PSMs, line-blocked design) for the GLM101 proteome contrasts of pass 3.
  Used in: GLM101 proteome check.
  Note: License as shown on the Bioconductor package page.

## Data resources

- **UniProt Consortium 2025, Nucleic Acids Res** ([link](https://www.uniprot.org/), [doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010), [PubMed 39552041](https://pubmed.ncbi.nlm.nih.gov/39552041/))
  The UniProt Consortium, Bateman A, Martin MJ, Orchard S, Magrane M, Adesina A, et al. UniProt: the Universal Protein Knowledgebase in 2025. Nucleic Acids Research 53:D609-D617 (2025).
  Version used: release 2026_04 (UniProtKB REST, reviewed human entries; humsavar 2026_04).
  License or terms: CC BY 4.0.
  Used for: UniProtKB gave the cofactor, binding-site, catalytic-activity, pathway and keyword annotation of the nutrient ranker, the EC numbers, families and ChEMBL cross-references of the target matcher, the transport, cofactor and Rhea annotation that the flux model's patch rows rest on, the protein function text, compartment and accession shown on every gene page of the atlas, the PMM2 entry (O15305) of the chaperone screen, and the gene synonyms of the literature-check queries.
  Used in: nutrient ranker, target matcher, gene list, atlas build, blinded literature check, flux bypass, PMM2 chaperone screen.
  Note: License text: UniProt FTP file LICENSE (CC BY 4.0).
- **Bansal et al. 2022, Nucleic Acids Res (Rhea)** ([link](https://www.rhea-db.org/), [doi:10.1093/nar/gkab1016](https://doi.org/10.1093/nar/gkab1016), [PubMed 34755880](https://pubmed.ncbi.nlm.nih.gov/34755880/))
  Bansal P, Morgat A, Axelsen KB, Muthukrishnan V, Coudert E, Aimo L, et al. Rhea, the reaction knowledgebase in 2022. Nucleic Acids Research 50:D693-D700 (2022).
  Version used: release of 2026-11-04 (rhea-reactions.txt.gz and rhea-directions.tsv).
  Used for: Reaction sides in equation order: the nutrient ranker's layer of reaction products and substrates in the physiological direction, and the transport reactions that put gene rules on gene-free Human-GEM transports.
  Used in: nutrient ranker, flux bypass.
- **Landrum et al. 2025, Nucleic Acids Res (ClinVar)** ([link](https://www.ncbi.nlm.nih.gov/clinvar/), [doi:10.1093/nar/gkae1090](https://doi.org/10.1093/nar/gkae1090), [PubMed 39578691](https://pubmed.ncbi.nlm.nih.gov/39578691/))
  Landrum MJ, Chitipiralla S, Kaur K, Brown G, Chen C, Hart J, et al. ClinVar: updates to support classifications of both germline and somatic variants. Nucleic Acids Research 53:D1313-D1321 (2025).
  Version used: variant_summary.txt.gz dated 2026-11-16.
  Used for: Pathogenic and likely pathogenic missense variants within 6 angstrom of a cofactor binding site (the Km-shift layer of the nutrient ranker).
  Used in: nutrient ranker.
- **Bertoni et al. 2026, Nucleic Acids Res (AlphaFold DB)** ([link](https://alphafold.ebi.ac.uk/), [doi:10.1093/nar/gkaf1226](https://doi.org/10.1093/nar/gkaf1226), [PubMed 41273079](https://pubmed.ncbi.nlm.nih.gov/41273079/))
  Bertoni D, Tsenkov M, Magana P, Nair S, Pidruchna I, Querino Lima Afonso M, et al. AlphaFold Protein Structure Database 2025: a redesigned interface and updated structural coverage. Nucleic Acids Research 54:D358-D362 (2026).
  Version used: API metadata and PDB models as served on 2026-11-19 (421 accessions).
  Used for: AlphaFold models gave the 3-D distance between disease missense variants and cofactor binding residues (the variant layer of the nutrient ranker) and the PMM2 model AF-O15305-F1 (version 6) of the chaperone screen.
  Used in: nutrient ranker, PMM2 chaperone screen.
  Note: Earlier database paper: Varadi et al. 2024, doi 10.1093/nar/gkad1011.
- **Jumper et al. 2021, Nature** ([link](https://doi.org/10.1038/s41586-021-03819-2), [PubMed 34265844](https://pubmed.ncbi.nlm.nih.gov/34265844/))
  Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, et al. Highly accurate protein structure prediction with AlphaFold. Nature 596:583-589 (2021).
  Used for: The structure prediction method behind the AlphaFold DB models of the variant layer.
  Used in: nutrient ranker.
- **Burley et al. 2025, Nucleic Acids Res (RCSB PDB)** ([link](https://www.rcsb.org/), [doi:10.1093/nar/gkae1091](https://doi.org/10.1093/nar/gkae1091), [PubMed 39607707](https://pubmed.ncbi.nlm.nih.gov/39607707/))
  Burley SK, Bhatt R, Bhikadiya C, Bi C, Biester A, Biswas P, et al. Updated resources for exploring experimentally-determined PDB structures and Computed Structure Models at the RCSB Protein Data Bank. Nucleic Acids Research 53:D564-D574 (2025).
  Version used: entries 7O0C, 7O1B, 7O4G, 7O58, 7O5Z, 2AMY and 2Q4R (PMM2).
  License or terms: CC0 1.0 (PDB archive data).
  Used for: Experimental structures of PMM2 and the ligand records that define the receptors and docking sites of the PMM2 chaperone screen (structure search, GraphQL ligand records, chemical component dictionary and coordinate files).
  Used in: PMM2 chaperone screen.
  Note: The entries are named in methods/pmm2_chaperone/README.md; the license is the one stated on the RCSB PDB policies page.
- **Davis et al. 2026, Nucleic Acids Res (CTD)** ([link](https://ctdbase.org/), [doi:10.1093/nar/gkag1041](https://doi.org/10.1093/nar/gkag1041), [PubMed 42922360](https://pubmed.ncbi.nlm.nih.gov/42922360/))
  Davis AP, Wiegers TC, Sciaky D, Barkalow F, Wyatt B, Wiegers J, et al. Comparative Toxicogenomics Database: update 2027. Nucleic Acids Research (advance article gkag1041) (2026).
  Version used: bulk reports CTD_chem_gene_ixns and CTD_chemicals, created 2026-10-29; the OREVID rebuild has its own download of the tables (release not recorded).
  License or terms: Terms in the header of the CTD bulk reports (http://ctdbase.org/about/legal.jsp): "1.
  All forms of publication (e.g., web sites, research papers, databases, software applications, etc.) that use or rely on CTD data must cite CTD." "2.
  All electronic or online applications must include hyperlinks from contexts that use CTD data to the applicable CTD data pages." "3.
  You must notify CTD, and describe your use of our data." "4.
  For quality control purposes, you must provide CTD with periodic access to your publication of our data.".
  Used for: Chemical-gene interaction records: tier 6 (activity) and tier 7 (expression only) of the nutrient ranker's evidence, and the tier D 'curated record only' leads of the atlas.
  Used in: nutrient ranker, atlas build, OREVID.
  Note: CTD-derived rows need citation and notification of CTD before any publication (no notification has been sent).
  The CTD site answers scripted requests with HTTP 302 and no Location header, so only the DOI of the paper could be checked by script; the terms are quoted from the bulk report header kept in methods/cofactors_v2/data/ctd_terms.
  Earlier update paper: doi 10.1093/nar/gkae883.
  The OREVID rebuild also downloaded the CTD tables (archive README), but its feature set extra_no_ctd leaves CTD out of the scores.
  Link check: the site refuses scripted access (blocked); see the note above.
- **EFSA 2025 (UL overview, version 11)** ([link](https://www.efsa.europa.eu/sites/default/files/assets/UL_Summary_tables.pdf))
  EFSA (European Food Safety Authority). Overview on Tolerable Upper Intake Levels as derived by the Scientific Committee on Food (SCF) and the EFSA Panel on Dietetic Products, Nutrition and Allergies (NDA). EFSA, version 11 (August 2025) (2025).
  Version used: version 11, August 2025.
  License or terms: Reproduction is authorised provided the source is acknowledged (first page of the PDF).
  Used for: Adult tolerable upper intake levels and safe levels: they are written as safety lines on the atlas pages and as flags in the hit tables, and are reported but not used in ranking.
  Used in: nutrient ranker, atlas build.
- **Malik et al. 2026, Nucleic Acids Res (ChEBI)** ([link](https://www.ebi.ac.uk/chebi/), [doi:10.1093/nar/gkaf1271](https://doi.org/10.1093/nar/gkaf1271), [PubMed 41312627](https://pubmed.ncbi.nlm.nih.gov/41312627/))
  Malik A, Arsalan M, Moreno C, Mosquera J, Félix E, Kizilören T, et al. ChEBI: re-engineered for a sustainable future. Nucleic Acids Research 54:D1768-D1778 (2026).
  Version used: release 257 (chebi_lite.obo and the flat files).
  License or terms: CC BY 4.0.
  Used for: Roles and structural classes that define the nutrient and cofactor library (1,613 items), InChIKeys and cross-references of both libraries, the mapping of MATRIX drugs to the library, and compound synonyms for the blinded literature check.
  Used in: sealed-test labels, nutrient ranker, MATRIX, blinded literature check.
  Note: License text: the ChEBI web site.
  Earlier paper: Hastings et al. 2016, doi 10.1093/nar/gkv1031.
- **Zdrazil et al. 2024, Nucleic Acids Res (ChEMBL)** ([link](https://www.ebi.ac.uk/chembl/), [doi:10.1093/nar/gkad1004](https://doi.org/10.1093/nar/gkad1004), [PubMed 37933841](https://pubmed.ncbi.nlm.nih.gov/37933841/))
  Zdrazil B, Felix E, Hunter F, Manners EJ, Blackshaw J, Corbett S, et al. The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. Nucleic Acids Research 52:D1180-D1192 (2024).
  Version used: ChEMBL_37 (release 2026-05-01) for the target matcher and the reversal tables; the REST API for the accumulation module, the drug library and the approved indications of the external truth.
  License or terms: CC BY-SA 3.0.
  Used for: Drug mechanisms and molecule records for the target matcher and the accumulation module; the drug library (max phase at least 1) and the approved indications (max phase for the indication at least 3) of the external truth; chemical representations for the reversal tables.
  Used in: target matcher, accumulation module, sealed-test labels, drug ranker D1, drug ranker D2, expression reversal.
  Note: License text: ChEMBL FTP README (Creative Commons Attribution-ShareAlike 3.0 Unported).
- **Buniello et al. 2025, Nucleic Acids Res (Open Targets)** ([link](https://platform.opentargets.org/), [doi:10.1093/nar/gkae1128](https://doi.org/10.1093/nar/gkae1128), [PubMed 39657122](https://pubmed.ncbi.nlm.nih.gov/39657122/))
  Buniello A, Suveges D, Cruz-Castillo C, Llinares MB, Cornu H, Lopez I, et al. Open Targets Platform: facilitating therapeutic hypotheses building in drug discovery. Nucleic Acids Research 53:D1467-D1475 (2025).
  Version used: release 26.09 (GraphQL API 26.9.0) for the target matcher; the OREVID v1.3.0 build pins release 26.06.
  License or terms: CC0 1.0.
  Used for: Drug and clinical-candidate mechanisms, homologues and drug-level verification for the target matcher; it records a drug mechanism for only 2 of the 198 CDG genes.
  Used in: target matcher, drug ranker D1, drug ranker D2, OREVID.
  Note: License text: Open Targets Platform documentation, page Licence.
  The OREVID v1.3.0 README pins release 26.06 for its own build.
- **Cannon et al. 2024, Nucleic Acids Res (DGIdb 5.0)** ([link](https://dgidb.org/), [doi:10.1093/nar/gkad1040](https://doi.org/10.1093/nar/gkad1040), [PubMed 37953380](https://pubmed.ncbi.nlm.nih.gov/37953380/))
  Cannon M, Stevenson J, Stahl K, Basu R, Coffman A, Kiwala S, et al. DGIdb 5.0: rebuilding the drug–gene interaction database for precision medicine and drug discovery platforms. Nucleic Acids Research 52:D1227-D1235 (2024).
  Version used: v5.0.13, data version 202610.
  Used for: Typed drug-gene interactions with directionality for the target matcher.
  Used in: target matcher, drug ranker D1, drug ranker D2.
  Note: This is the paper of major version 5, the version the program used.
  A later update paper exists (doi 10.1093/nar/gkag1191, published 19 Nov 2026).
- **Türei et al. 2026, Nucleic Acids Res (OmniPath)** ([link](https://omnipathdb.org/), [doi:10.1093/nar/gkaf1126](https://doi.org/10.1093/nar/gkaf1126), [PubMed 41251164](https://pubmed.ncbi.nlm.nih.gov/41251164/))
  Türei D, Schaul J, Palacio-Escat N, Bohár B, Bai Y, Ceccarelli F, et al. OmniPath: integrated knowledgebase for multi-omics analysis. Nucleic Acids Research 54:D652-D660 (2026).
  Version used: omnipath-server 0.1.5 (as reported by the first program).
  Used for: Signed regulator-target edges (36,867 signed edges, 22,196 of them SIGNOR-curated) for tier T3 of the target matcher, the signed upstream regulators.
  Used in: target matcher, drug ranker D1, drug ranker D2.
  Note: Earlier paper: Türei et al. 2021, Mol Syst Biol, doi 10.15252/msb.20209923.
- **Lo Surdo et al. 2026, Nucleic Acids Res (SIGNOR 4.0)** ([link](https://signor.uniroma2.it/), [doi:10.1093/nar/gkaf1237](https://doi.org/10.1093/nar/gkaf1237), [PubMed 41243950](https://pubmed.ncbi.nlm.nih.gov/41243950/))
  Lo Surdo P, Iannuccelli M, Karis K, Meo E, Omidi P, Tosoni M, et al. SIGNOR 4.0: the 2025 update with focus on phosphorylation data. Nucleic Acids Research 54:D682-D690 (2026).
  Used for: The causal signed interactions (SIGNOR-curated edges) that OmniPath supplied to tier T3 of the target matcher.
  Used in: target matcher, drug ranker D1, drug ranker D2.
  Note: Earlier paper: Lo Surdo et al. 2023, SIGNOR 3.0, doi 10.1093/nar/gkac883.
  The SIGNOR release inside the OmniPath server of the program was not recorded.
- **Kim et al. 2026, Nucleic Acids Res (PubChem)** ([link](https://pubchem.ncbi.nlm.nih.gov/), [doi:10.1093/nar/gkag1164](https://doi.org/10.1093/nar/gkag1164), [PubMed 43031545](https://pubmed.ncbi.nlm.nih.gov/43031545/))
  Kim S, Chen J, Cheng T, Gindulyte A, He J, He S, et al. PubChem 2027 update. Nucleic Acids Research (advance article gkag1164) (2026).
  Version used: PUG REST as served on 2026-11-19 and 2026-11-20.
  Used for: Compound names to InChIKeys for library mapping; PubChem CIDs as a requirement for nutrient library items (drug library items without a CID were kept); the molecular weight of efavirenz (to convert plasma concentrations to micromolar in the validation package); bioassay potency records of the target protein of each CDG gene (columns of the coverage table behind the block 'Why no gene has a fitting agent' of the target matcher); SMILES of named drugs and tool compounds for the PMM2 chaperone screen.
  Used in: sealed-test labels, bench validation plan, target matcher, PMM2 chaperone screen.
  Note: Earlier paper: Kim et al. 2025, doi 10.1093/nar/gkae1059.
- **Chambers et al. 2013, J Cheminform (UniChem)** ([link](https://www.ebi.ac.uk/unichem/), [doi:10.1186/1758-2946-5-3](https://doi.org/10.1186/1758-2946-5-3), [PubMed 23317286](https://pubmed.ncbi.nlm.nih.gov/23317286/))
  Chambers J, Davies M, Gaulton A, Hersey A, Velankar S, Petryszak R, et al. UniChem: a unified chemical structure cross-referencing and identifier tracking system. Journal of Cheminformatics 5:3 (2013).
  Version used: whole-source mappings src1src22 and src7src22.
  Used for: Cross-references from ChEMBL and ChEBI identifiers to PubChem CIDs when the drug and nutrient libraries were built.
  Used in: sealed-test labels.
- **Sheils et al. 2021, Nucleic Acids Res (Pharos)** ([link](https://pharos.nih.gov/), [doi:10.1093/nar/gkaa993](https://doi.org/10.1093/nar/gkaa993), [PubMed 33156327](https://pubmed.ncbi.nlm.nih.gov/33156327/))
  Sheils TK, Mathias SL, Kelleher KJ, Siramshetty VB, Nguyen DT, Bologa CG, et al. TCRD and Pharos 2021: mining the human proteome for disease biology. Nucleic Acids Research 49:D1334-D1346 (2021).
  Version used: GraphQL API pharos-api.ncats.io, queried on 2026-11-19; the release was not recorded.
  Used for: Target development level (Tclin, Tchem, Tbio, Tdark) and ligand and drug counts of the 198 CDG genes: columns of the coverage table behind the block 'Why no gene has a fitting agent' of the target matcher (175 genes Tbio, 16 Tchem, 7 Tdark).
  Used in: target matcher.
  Note: Pharos redistributes its primary sources under their individual licenses (Pharos About page).
- **Seal et al. 2026, Nucleic Acids Res (HGNC)** ([link](https://www.genenames.org/), [doi:10.1093/nar/gkaf1229](https://doi.org/10.1093/nar/gkaf1229), [PubMed 41287213](https://pubmed.ncbi.nlm.nih.gov/41287213/))
  Seal RL, Braschi B, Gray K, McClay J, Tweedie S, Bruford EA. Genenames.org: the HGNC and PGNC resources in 2026. Nucleic Acids Research 54:D1098-D1107 (2026).
  Version used: complete set downloaded 2026-11-19; REST API for symbol-to-Ensembl look-ups; the OREVID build has its own copy (not recorded).
  License or terms: CC0.
  Used for: Approved gene symbols for the 3,395-gene universe and the identity reconciliation of the 198 CDG genes.
  OREVID v1.3.0 also lists HGNC among its identifier sources.
  Used in: sealed-test labels, gene list, flux bypass, OREVID.
  Note: License text: HGNC license page.
  Earlier paper: Seal et al. 2023, doi 10.1093/nar/gkac888.
- **Rath et al. 2012, Hum Mutat (Orphanet)** ([link](https://www.orphadata.com/), [doi:10.1002/humu.22078](https://doi.org/10.1002/humu.22078), [PubMed 22422702](https://pubmed.ncbi.nlm.nih.gov/22422702/))
  Rath A, Olry A, Dhombres F, Brandt MM, Urbero B, Ayme S. Representation of rare diseases in health information systems: The orphanet approach to serve a wide range of end users. Human Mutation 33:803-808 (2012).
  Version used: products 3 (classification 150, rare inborn errors of metabolism) and 6 (gene associations), files dated 23 Jun 2026 on the server listing; the product 6 file of the MATRIX gene mapping was last modified 29 Jun 2026.
  License or terms: CC BY 4.0.
  Used for: Gene-disease associations of inborn errors of metabolism for the gene universe, and one of the sources of the gene-to-disease mapping of the MATRIX scores.
  Used in: sealed-test labels, MATRIX, gene list.
  Note: License text: the Orphadata web site (CC BY 4.0, conditions may apply).
- **Vasilevsky et al. 2022, medRxiv (Mondo)** ([link](https://github.com/monarch-initiative/mondo), [doi:10.1101/2022.04.13.22273750](https://doi.org/10.1101/2022.04.13.22273750))
  Vasilevsky NA, Matentzoglu NA, Toro S, Flack JE, Hegde H, Unni DR, et al. Mondo: Unifying diseases for the world, by the world. medRxiv (preprint) (2022).
  Version used: tag v2026-11-03 for the external truth; mondo.sssom.tsv of the master branch, fetched 2026-11-19, for the MATRIX mapping; the OREVID build has its own copy (not recorded).
  License or terms: CC-BY-4.0.
  Used for: Disease identity crosswalk: the inborn-error-of-metabolism subtree that links ChEMBL indications and gene-disease records of the external truth to genes, and the SSSOM cross-references (Orphanet and OMIM to MONDO) of the MATRIX gene-to-disease mapping.
  OREVID v1.3.0 also lists Mondo among its identifier sources.
  Used in: sealed-test labels, MATRIX, gene list, OREVID.
  Note: The paper is a medRxiv preprint.
  GitHub reports the CC-BY-4.0 license of the repository.
- **Gargano et al. 2024, Nucleic Acids Res (HPO)** ([link](https://hpo.jax.org/), [doi:10.1093/nar/gkad1005](https://doi.org/10.1093/nar/gkad1005), [PubMed 37953324](https://pubmed.ncbi.nlm.nih.gov/37953324/))
  Gargano MA, Matentzoglu N, Coleman B, Addo-Lartey EB, Anagnostopoulos AV, Anderton J, et al. The Human Phenotype Ontology in 2024: phenotypes around the world. Nucleic Acids Research 52:D1333-D1346 (2024).
  Used for: Phenotype ontology that OREVID v1.3.0 lists among its inputs for identifier mapping and ontologies, with HGNC and MONDO.
  Used in: OREVID.
  Note: Named in the README of OREVID v1.3.0; the archive README does not list it among the tables that the rebuild downloaded.
- **Putman et al. 2024, Nucleic Acids Res (Monarch)** ([link](https://monarchinitiative.org/), [doi:10.1093/nar/gkad1082](https://doi.org/10.1093/nar/gkad1082), [PubMed 38000386](https://pubmed.ncbi.nlm.nih.gov/38000386/))
  Putman TE, Schaper K, Matentzoglu N, Rubinetti VP, Alquaddoomi FS, Cox C, et al. The Monarch Initiative in 2024: an analytic platform integrating phenotypes, genes and diseases across species. Nucleic Acids Research 52:D938-D949 (2024).
  Version used: Monarch KG bulk file gene_disease.9606.tsv.gz of the latest release, last modified 12 Nov 2026.
  Used for: Causal human gene-disease associations with MONDO identifiers for the gene-to-disease mapping of the MATRIX scores.
  Used in: MATRIX.
- **Szklarczyk et al. 2025, Nucleic Acids Res (STRING)** ([link](https://string-db.org/), [doi:10.1093/nar/gkae1113](https://doi.org/10.1093/nar/gkae1113), [PubMed 39558183](https://pubmed.ncbi.nlm.nih.gov/39558183/))
  Szklarczyk D, Nastou K, Koutrouli M, Kirsch R, Mehryary F, Hachilif R, et al. The STRING database in 2025: protein networks with directionality of regulation. Nucleic Acids Research 53:D730-D737 (2025).
  Version used: STRING 12.5 (as named in the README of OREVID v1.3.0).
  License or terms: CC BY 4.0.
  Used for: Human protein interactions (confidence at least 700) that OREVID reads; the table was among the downloads of the OREVID rebuild.
  Used in: OREVID.
  Note: License as stated on the STRING access page.
  The paper describes version 12.5.
- **Corsello et al. 2017, Nat Med (Drug Repurposing Hub)** ([link](https://repo-hub.broadinstitute.org/repurposing), [doi:10.1038/nm.4306](https://doi.org/10.1038/nm.4306), [PubMed 28388612](https://pubmed.ncbi.nlm.nih.gov/28388612/))
  Corsello SM, Bittker JA, Liu Z, Gould J, McCarren P, Hirschman JE, et al. The Drug Repurposing Hub: a next-generation drug library and information resource. Nature Medicine 23:405-408 (2017).
  Version used: annotation files of 2025-08-18 for the drug library; annotation of 2020-03-24 for the L1000 and reversal tables and the PMM2 decoy pool.
  Used for: Drug names, mechanisms of action and clinical phase: part of the drug library (11,155 items), the compound annotation of the L1000 and reversal tables, and the decoy pool (Launched and Phase 1 to 3) of the PMM2 chaperone screen.
  Used in: sealed-test labels, L1000 signatures, expression reversal, PMM2 chaperone screen.
- **Jeffryes et al. 2026, Nucleic Acids Res (Europe PMC)** ([link](https://europepmc.org/), [doi:10.1093/nar/gkag1168](https://doi.org/10.1093/nar/gkag1168), [PubMed 43059365](https://pubmed.ncbi.nlm.nih.gov/43059365/))
  Jeffryes M, Bhatnagar R, Chandrasekaran U, Faulk L, Hassan I, Lewis-Ayling C, et al. Europe PMC in 2026. Nucleic Acids Research (advance article gkag1168) (2026).
  Used for: Search (15 records per pair) and open-access full texts in JATS XML for the blinded literature check and for the sources of the validation package; the PMM2 literature of the chaperone screen; also part of the first program's prior-art layer.
  Used in: blinded literature check, bench validation plan, PMM2 chaperone screen.
  Note: Earlier paper: Rosonovski et al. 2024, Europe PMC in 2023, doi 10.1093/nar/gkad1085.
  REST API: https://europepmc.org/RestfulWebService.
  Link check: the site refuses scripted access (blocked); see the note above.
- **Priem et al. 2022, OpenAlex** ([link](https://openalex.org/), [doi:10.48550/arXiv.2205.01833](https://doi.org/10.48550/arXiv.2205.01833))
  Priem J, Piwowar H, Orr R. OpenAlex: A fully-open index of scholarly works, authors, venues, institutions, and concepts. arXiv preprint (2022).
  Used for: Open-access locations of the key PMM2 papers for the chaperone screen (no key and no contact address sent).
  Used in: PMM2 chaperone screen.
  Note: The DOI is that of the arXiv preprint.
- **Zarin et al. 2011, N Engl J Med (ClinicalTrials.gov)** ([link](https://clinicaltrials.gov/data-api/api), [doi:10.1056/NEJMsa1012065](https://doi.org/10.1056/NEJMsa1012065), [PubMed 21366476](https://pubmed.ncbi.nlm.nih.gov/21366476/))
  Zarin DA, Tse T, Williams RJ, Califf RM, Ide NC. The ClinicalTrials.gov Results Database - Update and Key Issues. New England Journal of Medicine 364:852-860 (2011).
  Used for: Registered studies for each gene and intervention (API v2, first 20 studies per pair) in the blinded literature check; the trial ids of the 45-pair shortlist were resolved against it.
  Used in: blinded literature check, bench validation plan.
  Note: The paper describes the results database; the program used the API v2 documented at the URL.
- **NCBI E-utilities** ([link](https://www.ncbi.nlm.nih.gov/books/NBK25501/))
  NCBI (National Center for Biotechnology Information). Entrez Programming Utilities Help. NCBI Bookshelf NBK25501.
  Used for: PubMed abstracts and PMC full texts: the JATS XML of the Treatable-ID paper for the truth builder, abstracts and full texts for the validation package, and the PubMed abstracts behind the literature-backed patch rows of the flux model.
  Used in: sealed-test labels, bench validation plan, flux bypass.
- **Wei et al. 2024, Nucleic Acids Res (PubTator 3.0)** ([link](https://www.ncbi.nlm.nih.gov/research/pubtator3/), [doi:10.1093/nar/gkae235](https://doi.org/10.1093/nar/gkae235), [PubMed 38572754](https://pubmed.ncbi.nlm.nih.gov/38572754/))
  Wei CH, Allot A, Lai PT, Leaman R, Tian S, Luo L, et al. PubTator 3.0: an AI-powered literature resource for unlocking biomedical knowledge. Nucleic Acids Research 52:W540-W546 (2024).
  Used for: Part of the first program's prior-art evidence layer (with Europe PMC and ClinicalTrials.gov) that graded the 45-pair shortlist, and one of the inputs of the OREVID rebuild (relations mined from PubMed, shown by OREVID only as context).
  Used in: bench validation plan, OREVID.
- **FDA Orange Book and Purple Book** ([link](https://www.fda.gov/drugs/drug-approvals-and-databases/approved-drug-products-therapeutic-equivalence-evaluations-orange-book))
  US Food and Drug Administration. Approved Drug Products with Therapeutic Equivalence Evaluations (Orange Book) and Purple Book. fda.gov.
  License or terms: US public domain (as listed in the README of OREVID v1.3.0).
  Used for: Generic and biosimilar status, US patent and exclusivity dates and routes: tables among the downloads of the OREVID rebuild; OREVID uses them for display only.
  Used in: OREVID.
  Note: The Purple Book is at https://purplebooksearch.fda.gov/.
- **EMA medicines data** ([link](https://www.ema.europa.eu/en/medicines/download-medicine-data))
  European Medicines Agency. Download medicine data. ema.europa.eu.
  License or terms: Copyright European Medicines Agency, reuse with acknowledgement (as listed in the README of OREVID v1.3.0).
  Used for: EU generic and biosimilar status (centralised procedure only): the medicines table was among the downloads of the OREVID rebuild; OREVID uses it for display only.
  Used in: OREVID.
- **NCBI Literature Archive (GeneReviews bulk file)** ([link](https://ftp.ncbi.nlm.nih.gov/pub/litarch/))
  NCBI (National Center for Biotechnology Information). NCBI Literature Archive: GeneReviews bulk file gene_NBK1116.tar.gz. NCBI FTP (2026).
  Version used: gene_NBK1116.tar.gz retrieved 2026-11-19 (642 MB).
  Used for: The 112 GeneReviews chapters on treatable inherited metabolic disorders were read from this bulk file; they give most labels of the external truth.
  Used in: sealed-test labels.
  Note: The Bookshelf web pages answer with a reCAPTCHA and were not used.
- **GeneReviews (Adam et al., eds)** ([link](https://www.ncbi.nlm.nih.gov/books/NBK1116/))
  Adam MP et al. (editors). GeneReviews. University of Washington, Seattle; NCBI Bookshelf NBK1116.
  Used for: Treatment sections of 112 chapters (read through the NCBI Literature Archive) are the source of most positive and contraindicated labels of the sealed external test.
  Used in: sealed-test labels, drug ranker D1, drug ranker D2.
  Note: The Bookshelf web pages answer scripts with a reCAPTCHA page.
- **Hoytema van Konijnenburg et al. 2021, Orphanet J Rare Dis** ([link](https://doi.org/10.1186/s13023-021-01727-2), [PubMed 33845862](https://pubmed.ncbi.nlm.nih.gov/33845862/))
  Hoytema van Konijnenburg EMM, Wortmann SB, Koelewijn MJ, Tseng LA, Houben R, Stöckler-Ipsiroglu S, et al. Treatable inherited metabolic disorders causing intellectual disability: 2021 review and digital app. Orphanet Journal of Rare Diseases 16:170 (2021).
  License or terms: CC BY.
  Used for: Table 3 (193 therapy rows) was curated row by row into labels of the external truth (223 positives), and the gene column of its Table 2 seeded part of the gene universe of the truth builder.
  Used in: sealed-test labels, drug ranker D1, drug ranker D2.
  Note: PMC8042729; the CC BY license is stated in the truth builder README.
- **EBI OLS4** ([link](https://www.ebi.ac.uk/ols4/))
  EMBL-EBI. Ontology Lookup Service (OLS4). EMBL-EBI.
  Used for: ChEBI labels and synonyms of the intervention names for the queries of the blinded literature check.
  Used in: blinded literature check.
- **Binns et al. 2009, Bioinformatics (QuickGO)** ([link](https://www.ebi.ac.uk/QuickGO/), [doi:10.1093/bioinformatics/btp536](https://doi.org/10.1093/bioinformatics/btp536), [PubMed 19744993](https://pubmed.ncbi.nlm.nih.gov/19744993/))
  Binns D, Dimmer E, Huntley R, Barrell D, O'Donovan C, Apweiler R. QuickGO: a web-based tool for Gene Ontology searching. Bioinformatics 25:3045-3046 (2009).
  Version used: REST API, queried 2026-11-19.
  Used for: Human annotations of GO:0006695 and GO:0045540 (cholesterol biosynthesis and its regulation) for the exclusion list of the GLM101 proteome pass 3.
  Used in: GLM101 proteome check.
- **Amberger et al. 2019, Nucleic Acids Res (OMIM)** ([link](https://omim.org/), [doi:10.1093/nar/gky1151](https://doi.org/10.1093/nar/gky1151), [PubMed 30445645](https://pubmed.ncbi.nlm.nih.gov/30445645/))
  Amberger JS, Bocchini CA, Scott AF, Hamosh A. OMIM.org: leveraging knowledge across phenotype–gene relationships. Nucleic Acids Research 47:D1038-D1043 (2019).
  Used for: OMIM numbers of the phenotypes that the gene universe lists for 38 of the 198 CDG genes (column phenotypes of shared/cdg_gene_universe_v2.csv).
  Used in: gene list.
  Note: OMIM answers scripted requests with HTTP 403; the OMIM numbers are as recorded in the gene universe and were not re-read from the site.
  Link check: the site refuses scripted access (blocked); see the note above.

## Public omics datasets

- **Clough et al. 2024, Nucleic Acids Res (GEO)** ([link](https://www.ncbi.nlm.nih.gov/geo/), [doi:10.1093/nar/gkad965](https://doi.org/10.1093/nar/gkad965), [PubMed 37933855](https://pubmed.ncbi.nlm.nih.gov/37933855/))
  Clough E, Barrett T, Wilhite SE, Ledoux P, Evangelista C, Kim IF, et al. NCBI GEO: archive for gene expression and epigenomics data sets: 23-year update. Nucleic Acids Research 52:D138-D144 (2024).
  Used for: Repository of the transcriptome series that the program read (GSE145082, GSE8440 and the four newer series).
  Used in: omics datasets, expression reversal.
  Note: Earlier paper: Barrett et al. 2013, doi 10.1093/nar/gks1193.
- **Perez-Riverol et al. 2025, Nucleic Acids Res (PRIDE)** ([link](https://www.ebi.ac.uk/pride/), [doi:10.1093/nar/gkae1011](https://doi.org/10.1093/nar/gkae1011), [PubMed 39494541](https://pubmed.ncbi.nlm.nih.gov/39494541/))
  Perez-Riverol Y, Bandla C, Kundu DJ, Kamatchinathan S, Bai J, Hewapathirana S, et al. The PRIDE database at 20 years: 2025 update. Nucleic Acids Research 53:D543-D553 (2025).
  Used for: Repository of the proteomic datasets that the program read; result files were read by HTTP range requests after the file-size cap was lifted.
  Used in: omics datasets, expression reversal.
- **GEO GSE197454** ([link](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197454))
  Manole A, Gage FH, Marchetto MC, Williams AE. NGLY1 mutations cause protein aggregation in human neurons. GEO series GSE197454 (GPL16791) (2022).
  Used for: Human neurons, NGLY1 patient cells against wild type (3 against 3 donors): the NGLY1-WT unit-level signature passed the frozen reversal gate and was scored against L1000 compound signatures; it is sex-confounded (20.5% of gate genes on chromosome X) and no compound passes the decoy test.
  Used in: expression reversal, omics datasets.
  Note: Publication listed by GEO: omics_manole_2023.
- **GEO GSE266155** ([link](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266155))
  Shah R, Radenkovic S. Deciphering the Neurological Puzzle in ALG13-CDG Through Cutting-Edge Brain Organoid Modeling. GEO series GSE266155 (GPL24676) (2024).
  Used for: ALG13-Control contrast of the four newer transcriptome series; it did not pass the frozen reversal gate (the one pass is GSE197454).
  Used in: omics datasets.
  Note: Publication listed by GEO: omics_shah_2026.
- **GEO GSE251886** ([link](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE251886))
  Radenkovic S, Budhraja R, Klein-Gunnewiek T, King AT, Bhatia T, Ligezka A, et al. Neural and Metabolic Dysregulation in PMM2 deficient human in vitro neural models. GEO series GSE251886 (GPL20301) (2023).
  Used for: PMM2-Control contrast of the four newer transcriptome series (neural models); it did not pass the frozen reversal gate.
  Used in: omics datasets.
  Note: Publication listed by GEO: omics_radenkovic_2024.
- **GEO GSE330278** ([link](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330278))
  Amniouel S, A Shyr Z, Borschel W, Tambe M, Farkhondeh A, Zheng W. RNA-seq of NGLY1-deficient patient-derived iPSC glutamatergic neurons. GEO series GSE330278 (GPL16791) (2026).
  Used for: Second NGLY1-WT contrast of the four newer transcriptome series (iPSC glutamatergic neurons); it did not pass the frozen reversal gate.
  Used in: omics datasets.
  Note: GEO lists no publication for this series (submitted May 2026).
- **GEO GSE145082** ([link](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145082))
  Parrado A, Ruiz-Lafuente N, Hernández-Caselles T. Gene expression profile of PMM2_CDG (Congenital Disorder of Glycosylation) B lymphoblastoid cell lines (B-LCL). GEO series GSE145082 (GPL20844) (2020).
  Used for: PMM2 B-lymphoblastoid cell lines, 7 patient and 7 control donors: 21,771 genes tested, none at BH q below 0.05, so the reversal gate failed and no connectivity scoring was run.
  Used in: omics datasets.
  Note: Publication listed by GEO: omics_parrado_2022.
- **GEO GSE8440** ([link](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE8440))
  Lecca MR, Hennet T, Maag C, Berger E, Wagner U, Patrignani A. Expression data from Congenital disorders of Glycosylation type-1 patients (CDG-I). GEO series GSE8440 (GPL96) (2007).
  Used for: Fibroblasts of CDG type I patients: ALG6 (4 against 3 donors) and DPM1 (3 against 3) contrasts, each with one gene at BH q below 0.05 among 12,469 tested, so the gate failed; ALG12 had only two donors and was not used.
  Used in: omics datasets.
  Note: Publication listed by GEO: omics_lecca_2011.
- **PRIDE PXD044647** ([link](https://www.ebi.ac.uk/pride/archive/projects/PXD044647))
  Pandey A (submitter and lab head). Neural and Metabolic Dysregulation in PMM2 deficient human in vitro neural models. PRIDE project PXD044647 (2024).
  License or terms: Creative Commons Public Domain (CC0).
  Used for: PMM2-Control proteome contrast (3 against 2 lines) of neural models: it passes only the exploratory tier 2, is sex-unverified, and was scored against L1000 compound signatures in the PMM2 proteomic reversal (no compound passes the decoy test).
  Used in: expression reversal, omics datasets.
  Note: Publication listed by PRIDE: omics_radenkovic_2024.
- **PRIDE PXD044327** ([link](https://www.ebi.ac.uk/pride/archive/projects/PXD044327))
  Pandey A (submitter and lab head). Proteome and glycoproteome analysis of fibroblasts from patients with congenital disorders of glycosylation. PRIDE project PXD044327 (2023).
  License or terms: Creative Commons Public Domain (CC0).
  Used for: PMM2-Control and ALG1-Control fibroblast proteome contrasts (3 against 3 lines each): 0 to 3 significant proteins, so the gate failed; read from the PRIDE result files by HTTP range requests.
  Used in: omics datasets.
  Note: Publication listed by PRIDE: omics_ligezka_2023.
- **PRIDE PXD055397** ([link](https://www.ebi.ac.uk/pride/archive/projects/PXD055397))
  Pandey A (submitter and lab head). Glycoproteomic and proteomic alterations in SRD5A3-deficient fibroblasts. PRIDE project PXD055397 (2025).
  License or terms: Creative Commons Public Domain (CC0).
  Used for: SRD5A3-Control fibroblast proteome contrast (5 against 5 lines): 0 to 3 significant proteins, so the gate failed; read from the PRIDE result files by HTTP range requests.
  Used in: omics datasets.
  Note: Publication listed by PRIDE: omics_garapati_2024.
- **PRIDE PXD057756** ([link](https://www.ebi.ac.uk/pride/archive/projects/PXD057756))
  Pandey A (submitter and lab head). Mitochondrial dysfunction is a driver of cardiac complications in PGM1-CDG with implications for therapy. PRIDE project PXD057756 (2026).
  License or terms: Creative Commons Public Domain (CC0).
  Used for: PGM1-Control proteome contrast, one of the seven proteomic contrasts of which only the PMM2 contrast reached the exploratory tier.
  Used in: omics datasets.
  Note: Publication listed by PRIDE: omics_muffels_2025.
- **PRIDE PXD034364** ([link](https://www.ebi.ac.uk/pride/archive/projects/PXD034364))
  Pandey A (submitter and lab head). N-glycoproteomics and proteomics in NGLY1 deficient patient-derived dermal fibroblasts. PRIDE project PXD034364 (2023).
  License or terms: Creative Commons Public Domain (CC0).
  Used for: NGLY1-Control fibroblast proteome contrast, one of the seven proteomic contrasts of which only the PMM2 contrast reached the exploratory tier.
  Used in: omics datasets.
  Note: Publication listed by PRIDE: omics_budhraja_2023.
- **PRIDE PXD009906** ([link](https://www.ebi.ac.uk/pride/archive/projects/PXD009906))
  Guerrera IC (submitter and lab head). GlycoProteomics in CDG (congenital disorder of glycosilation). PRIDE project PXD009906 (2018).
  License or terms: EBI terms of use.
  Used for: Srd5a3 conditional knockout against control (mouse) proteome contrast, one of the seven proteomic contrasts of which only the PMM2 contrast reached the exploratory tier.
  Used in: omics datasets.
  Note: Publication listed by PRIDE: omics_medina_cano_2018.
- **PRIDE PXD050018** ([link](https://www.ebi.ac.uk/pride/archive/projects/PXD050018))
  Pandey A (submitter and lab head). Liposome-encapsulated mannose-1-phosphate therapy improves global N-glycosylation in different congenital disorders of glycosylation. PRIDE project PXD050018 (2024).
  License or terms: Creative Commons Public Domain (CC0).
  Used for: Proteome of cells treated with GLM101 (liposome-encapsulated mannose-1-phosphate): the treated against untreated split could be reconstructed, but the 16 TMT channels have no documented per-disease layout; the draft email to the authors (methods/glm101_pass3/email_to_authors.md) was never sent.
  Used in: omics datasets, bench validation plan, GLM101 proteome check.
  Note: Publication listed by PRIDE: omics_budhraja_2024.
- **PRIDE PXD034214** ([link](https://www.ebi.ac.uk/pride/archive/projects/PXD034214))
  Wessels HJCT (submitter), van Gool AJ (lab head). Plasma glycoproteomics delivers high-specificity disease biomarkers by detecting site-specific glycosylation abnormalities. PRIDE project PXD034214 (2022).
  License or terms: Creative Commons Public Domain (CC0).
  Used for: Plasma glycoproteomics of patients with CDG: downloaded and summarised descriptively (plasma glycoform traits); it was not one of the seven gated contrasts.
  Used in: omics datasets.
  Note: PRIDE lists two publications for the project: omics_wessels_2024 and Willems et al. 2023 (iScience 26:107257, PMID 37520696).
  The accession is named only in the file list of the deleted first-program package (the MANIFEST.sha256 of that package stays in the authors' archive that is not part of this repository).
- **Manole et al. 2023, Cell Rep** ([link](https://doi.org/10.1016/j.celrep.2023.113466), [PubMed 38039131](https://pubmed.ncbi.nlm.nih.gov/38039131/))
  Manole A, Wong T, Rhee A, Novak S, Chin SM, Tsimring K, et al. NGLY1 mutations cause protein aggregation in human neurons. Cell Rep 42:113466 (2023).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets, expression reversal.
  Note: Publication listed by GEO for GSE197454.
- **Shah et al. 2026, Cells** ([link](https://doi.org/10.3390/cells15020147), [PubMed 41597222](https://pubmed.ncbi.nlm.nih.gov/41597222/))
  Shah R, Budhraja R, Radenkovic S, Preston G, King AT, Sabry S, et al. Network Hypoactivity in ALG13-CDG: Disrupted Developmental Pathways and E/I Imbalance as Early Drivers of Neurological Features in CDG. Cells 15 (2026).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets.
  Note: Publication listed by GEO for GSE266155.
- **Radenkovic et al. 2024, Cell Rep** ([link](https://doi.org/10.1016/j.celrep.2024.113883), [PubMed 38430517](https://pubmed.ncbi.nlm.nih.gov/38430517/))
  Radenkovic S, Budhraja R, Klein-Gunnewiek T, King AT, Bhatia TN, Ligezka AN, et al. Neural and metabolic dysregulation in PMM2-deficient human in vitro neural models. Cell Rep 43:113883 (2024).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets, expression reversal.
  Note: Publication listed by GEO for GSE251886 and by PRIDE for PXD044647 (the paper table of the PMM2 proteomic contrast).
- **Parrado et al. 2022, Glycobiology** ([link](https://doi.org/10.1093/glycob/cwab087), [PubMed 34420056](https://pubmed.ncbi.nlm.nih.gov/34420056/))
  Parrado A, Rubio G, Serrano M, De la Morena-Barrio ME, Ibáñez-Micó S, Ruiz-Lafuente N, et al. Dissecting the transcriptional program of phosphomannomutase 2-deficient cells: Lymphoblastoide B cell lines as a valuable model for congenital disorders of glycosylation studies. Glycobiology 32:84-100 (2022).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets.
  Note: Publication listed by GEO for GSE145082.
- **Lecca et al. 2011, J Cell Mol Med** ([link](https://doi.org/10.1111/j.1582-4934.2010.01187.x), [PubMed 21029365](https://pubmed.ncbi.nlm.nih.gov/21029365/))
  Lecca MR, Maag C, Berger EG, Hennet T. Fibrotic response in fibroblasts from congenital disorders of glycosylation. J Cell Mol Med 15:1788-96 (2011).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets.
  Note: Publication listed by GEO for GSE8440.
- **Ligezka et al. 2023, Genes** ([link](https://doi.org/10.3390/genes14081585), [PubMed 37628636](https://pubmed.ncbi.nlm.nih.gov/37628636/))
  Ligezka AN, Budhraja R, Nishiyama Y, Fiesel FC, Preston G, Edmondson A, et al. Interplay of Impaired Cellular Bioenergetics and Autophagy in PMM2-CDG. Genes (Basel) 14 (2023).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets.
  Note: Publication listed by PRIDE for PXD044327.
- **Garapati et al. 2024, Glycobiology** ([link](https://doi.org/10.1093/glycob/cwae076), [PubMed 39360848](https://pubmed.ncbi.nlm.nih.gov/39360848/))
  Garapati K, Ranatunga W, Joshi N, Budhraja R, Sabu S, Kantautas KA, et al. N-glycoproteomic and proteomic alterations in SRD5A3-deficient fibroblasts. Glycobiology 34 (2024).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets.
  Note: Publication listed by PRIDE for PXD055397.
- **Muffels et al. 2025, Mol Ther Methods Clin Dev** ([link](https://doi.org/10.1016/j.omtm.2025.101540), [PubMed 40809676](https://pubmed.ncbi.nlm.nih.gov/40809676/))
  Muffels IJJ, Budhraja R, Radenkovic S, Shah R, Pandey A, Morava E, et al. Are viral vector-mediated therapies compatible with aberrant glycosylation?. Mol Ther Methods Clin Dev 33:101540 (2025).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets.
  Note: Publication listed by PRIDE for PXD057756 (its title concerns viral vector therapies; the project title concerns cardiac complications in PGM1-CDG).
- **Budhraja et al. 2023, J Inherit Metab Dis** ([link](https://doi.org/10.1002/jimd.12557), [PubMed 36102038](https://pubmed.ncbi.nlm.nih.gov/36102038/))
  Budhraja R, Saraswat M, De Graef D, Ranatunga W, Ramarajan MG, Mousa J, et al. N-glycoproteomics reveals distinct glycosylation alterations in NGLY1-deficient patient-derived dermal fibroblasts. J Inherit Metab Dis 46:76-91 (2023).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets.
  Note: Publication listed by PRIDE for PXD034364.
- **Medina-Cano et al. 2018, eLife** ([link](https://doi.org/10.7554/eLife.38309), [PubMed 30311906](https://pubmed.ncbi.nlm.nih.gov/30311906/))
  Medina-Cano D, Ucuncu E, Nguyen LS, Nicouleau M, Lipecka J, Bizot JC, et al. High N-glycan multiplicity is critical for neuronal adhesion and sensitizes the developing cerebellum to N-glycosylation defect. Elife 7 (2018).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets.
  Note: Publication listed by PRIDE for PXD009906.
- **Budhraja et al. 2024, Mol Genet Metab** ([link](https://doi.org/10.1016/j.ymgme.2024.108487), [PubMed 38733638](https://pubmed.ncbi.nlm.nih.gov/38733638/))
  Budhraja R, Radenkovic S, Jain A, Muffels IJJ, Ismaili MHA, Kozicz T, et al. Liposome-encapsulated mannose-1-phosphate therapy improves global N-glycosylation in different congenital disorders of glycosylation. Mol Genet Metab 142:108487 (2024).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets.
  Note: Publication listed by PRIDE for PXD050018 (the GLM101 treated proteome).
- **Wessels et al. 2024, J Adv Res** ([link](https://doi.org/10.1016/j.jare.2023.09.002), [PubMed 37683725](https://pubmed.ncbi.nlm.nih.gov/37683725/))
  Wessels HJCT, Kulkarni P, van Dael M, Suppers A, Willems E, Zijlstra F, et al. Plasma glycoproteomics delivers high-specificity disease biomarkers by detecting site-specific glycosylation abnormalities. J Adv Res 61:179-192 (2024).
  Used for: Describes the samples of a public dataset that the program read.
  Used in: omics datasets.
  Note: One of two publications that PRIDE lists for PXD034214; the other is Willems et al. 2023, PMID 37520696.

## Gene list and disease classification

- **Ng et al. 2024, Mol Genet Metab** ([link](https://doi.org/10.1016/j.ymgme.2024.108476), [PubMed 38653092](https://pubmed.ncbi.nlm.nih.gov/38653092/))
  Ng BG, Freeze HH, Himmelreich N, Blau N, Ferreira CR. Clinical and biochemical footprints of congenital disorders of glycosylation: Proposed nosology. Molecular Genetics and Metabolism 142:108476 (2024).
  Used for: The 2024 proposed nosology contributes 189 normalised genes to the 198-gene universe and the pathway groups shown on the gene pages (for example 5.2 Disorders of glycosphingolipid synthesis).
  Used in: gene list, atlas build.
  Note: Two genes of the 198-gene universe (B4GALT5 and RPN1) are in none of the panels or the nosology: the gene universe file names 2026 primary and emerging literature as their catalog source.
- **PanelApp UK, panel 25, version 8.8** ([link](https://panelapp.genomicsengland.co.uk/panels/25/))
  Genomics England. Congenital disorders of glycosylation (Version 8.8). Genomics England PanelApp, panel 25.
  Version used: version 8.8.
  Used for: One of the reconciled catalogs of the 198-gene universe.
  Used in: gene list.
- **PanelApp Australia, panel 68, version 2.3** ([link](https://panelapp-aus.org/panels/68/))
  Australian Genomics. Congenital Disorders of Glycosylation (Version 2.3). PanelApp Australia, panel 68.
  Version used: version 2.3.
  Used for: One of the reconciled catalogs of the 198-gene universe.
  Used in: gene list.
- **Martin et al. 2019, Nat Genet** ([link](https://doi.org/10.1038/s41588-019-0528-2), [PubMed 31676867](https://pubmed.ncbi.nlm.nih.gov/31676867/))
  Martin AR, Williams E, Foulger RE, Leigh S, Daugherty LC, Niblock O, et al. PanelApp crowdsources expert knowledge to establish consensus diagnostic gene panels. Nature Genetics 51:1560-1565 (2019).
  Used for: Describes PanelApp, the source of the UK and Australian gene panels in the gene universe.
  Used in: gene list.

## Evidence behind known treatments

- **Veiga-da-Cunha et al. 2019, PNAS** ([link](https://doi.org/10.1073/pnas.1816143116), [PubMed 30626647](https://pubmed.ncbi.nlm.nih.gov/30626647/))
  Veiga-da-Cunha M, Chevalier N, Stephenne X, Defour JP, Paczia N, Ferster A, et al. Failure to eliminate a phosphorylated glucose analog leads to neutropenia in patients with G6PT and G6PC3 deficiency. Proceedings of the National Academy of Sciences 116:1241-1250 (2019).
  Used for: Shows that G6PT (SLC37A4) and G6PC3 destroy 1,5-anhydroglucitol-6-phosphate; the 1,5-anhydroglucitol module of the extended model (side activities of hexokinase and ADP-glucokinase, G6PT import, G6PC3 dephosphorylation) cites it (PMID 30626647 in the patch rows).
  Used in: accumulation module, flux bypass.
- **Wortmann et al. 2020, Blood** ([link](https://doi.org/10.1182/blood.2019004465), [PubMed 32294159](https://pubmed.ncbi.nlm.nih.gov/32294159/))
  Wortmann SB, Van Hove JLK, Derks TGJ, Chevalier N, Knight V, Koller A, et al. Treating neutropenia and neutrophil dysfunction in glycogen storage disease type Ib with an SGLT2 inhibitor. Blood 136:1033-1043 (2020).
  Used for: Reports the SGLT2 inhibitor empagliflozin treating the neutropenia of four patients with glycogen storage disease type Ib (SLC37A4 deficiency) and explains it through 1,5-anhydroglucitol-6-phosphate, which G6PC3 deficiency shares; the paper treated no G6PC3 patient (abstract).
  It is the human precedent behind the empagliflozin row of SLC37A4 that the accumulation module reproduces; the G6PC3 row rests on the shared mechanism.
  Used in: accumulation module.
  Note: The truth set lists the empagliflozin rows as T09 (G6PC3) and T10 (SLC37A4) in shared/truth_set.csv.

## Literature behind the leads

The papers below were found through PubMed, Crossref, Europe PMC and ClinicalTrials.gov by identifier; each title is the one that the service returned.
A pair id (P01 to P45) is a row of the earlier shortlist (`validation_package/inputs/shortlist.csv`).
Under a pair, the tag after a paper says how the shortlist names it: "cited in the summary" (the one-line summary quotes it, sometimes as class-level precedent or as an analogy, which the summary says), "contrary evidence", "listed, not cited in the summary" (the pair's list of papers has it) and "named in the notes only" (context; not support for the pair).

### Prior art checked for the shortlist pairs

- **P02: CAD with uracil** (preclinical only, evidence E3)
  Summary of the earlier prior-art check: Only evidence is a foot-and-mouth disease virus host-cell study in which CAD ACTase-domain deletion was reversed by uracil (PMID 37162335); no CAD-deficiency patient or disease-model data.
  - [PMID 35985342](https://pubmed.ncbi.nlm.nih.gov/35985342/) Pal S, Kaplan JP, Nguyen H, et al. (2022). A druggable addiction to de novo pyrimidine biosynthesis in diffuse midline glioma. Cancer cell. [named in the notes only]
  - [PMID 37162335](https://pubmed.ncbi.nlm.nih.gov/37162335/) Yang P, Yuan Y, Sun Y, et al. (2023). The Host Protein CAD Regulates the Replication of FMDV through the Function of Pyrimidines' De Novo Synthesis. Journal of virology. [cited in the summary]
- **P03: CAD with uridine** (established, evidence E5)
  Summary of the earlier prior-art check: Uridine, UMP or uridine triacetate gives seizure control and haematological improvement in CAD deficiency: 10-patient cohort (PMID 32820246), 6 Chinese children (PMID 37096266) and several case series and reports.
  - [PMID 28007989](https://pubmed.ncbi.nlm.nih.gov/28007989/) Koch J, Mayr JA, Alhaddad B, et al. (2017). CAD mutations and uridine-responsive epileptic encephalopathy. Brain : a journal of neurology. [named in the notes only]
  - [PMID 32461667](https://pubmed.ncbi.nlm.nih.gov/32461667/) Del Caño-Ochoa F, Ng BG, Abedalthagafi M, et al. (2020). Cell-based analysis of CAD variants identifies individuals likely to benefit from uridine therapy. Genetics in medicine : official journal of the American College of Medical Genetics. [named in the notes only]
  - [PMID 32820246](https://pubmed.ncbi.nlm.nih.gov/32820246/) Rymen D, Lindhout M, Spanou M, et al. (2020). Expanding the clinical and genetic spectrum of CAD deficiency: an epileptic encephalopathy treatable with uridine supplementation. Genetics in medicine : official journal of the American College of Medical Genetics. [cited in the summary]
  - [PMID 36283272](https://pubmed.ncbi.nlm.nih.gov/36283272/) Zhou L, Xu H, Wu Y, et al. (2022). Generation of a human iPSC line BCHNCi001-A from a patient with uridine-responsive epileptic encephalopathy carrying biallelic CAD mutations. Stem cell research. [listed, not cited in the summary]
  - [PMID 37096266](https://pubmed.ncbi.nlm.nih.gov/37096266/) Zhou L, Fang F, Deng J, et al. (2023). [Clinical features of 6 children with uridine-responsive developmental epileptic encephalopathy 50 caused by CAD gene variants]. Zhonghua er ke za zhi = Chinese journal of pediatrics. [cited in the summary]
  - [PMID 38454370](https://pubmed.ncbi.nlm.nih.gov/38454370/) Duan L, Ye L, Yin R, et al. (2024). Novel CAD gene mutations in a boy with developmental and epileptic encephalopathy 50 with dramatic response to uridine therapy: a case report and a review of the literature. BMC pediatrics. [listed, not cited in the summary]
  - [PMID 42107916](https://pubmed.ncbi.nlm.nih.gov/42107916/) Sekhon G, Caballero AP, Eltze C, et al. (2026). Uridine-responsive epileptic encephalopathy: Precision treatment across the age spectrum - a case series. Seizure. [listed, not cited in the summary]
- **P04: GALE with D-galactose** (contradicted, evidence E3)
  Summary of the earlier prior-art check: Generalized GALE deficiency is managed by galactose and lactose restriction (GeneReviews, PMID 21290786); the only preclinical benefit is dietary monosaccharides in a hypomorphic gale worm model (PMID 39549362).
  Contrary evidence: strong: PMID 21290786 - infants with generalized GALE deficiency become ill on a lactose-containing diet and removal of galactose or lactose prevents or corrects the acute symptoms (the peripheral form is asymptomatic on any diet).
  - [PMID 21290786](https://pubmed.ncbi.nlm.nih.gov/21290786/) Fridovich-Keil J, Bean L, He M, et al. (2011). Epimerase Deficiency Galactosemia. GeneReviews® (University of Washington, Seattle). [contrary evidence]
  - [PMID 39549362](https://pubmed.ncbi.nlm.nih.gov/39549362/) Lucas-Rodríguez P, Brokate-Llanos AM, Hernandez-Curiel JM, et al. (2024). Monosaccharides improve symptoms of an animal model for type III galactosemia, through the activation of the insulin pathway. Biomedicine & pharmacotherapy = Biomedecine & pharmacotherapie. [cited in the summary]
  - [PMID 40879313](https://pubmed.ncbi.nlm.nih.gov/40879313/) Holland SH, Carmona-Martinez R, O'Neil D, et al. (2025). Galactose treatment rescues neuromuscular junction transmission in glutamine-fructose-6-phosphate transaminase 1 (Gfpt1) deficient mice. Human molecular genetics. [named in the notes only]
  - [NCT02218632](https://clinicaltrials.gov/study/NCT02218632) Children's University Hospital, Ireland (2012). Glycosylation in Patients With Galactosaemia. ClinicalTrials.gov. [named in the notes only]
- **P05: GALE with lactose** (contradicted, evidence E0)
  Summary of the earlier prior-art check: No benefit evidence; lactose-containing milk makes generalized GALE deficiency symptomatic and lactose restriction is the treatment (PMID 21290786).
  Contrary evidence: strong: PMID 21290786; weak: PMID 29409891 (dietary lactose restriction is the standard treatment of hereditary galactosemias, mainly GALT).
  - [PMID 9700591](https://pubmed.ncbi.nlm.nih.gov/9700591/) Alano A, Almashanu S, Chinsky JM, et al. (1998). Molecular characterization of a unique patient with epimerase-deficiency galactosaemia. Journal of inherited metabolic disease. [listed, not cited in the summary]
  - [PMID 21290786](https://pubmed.ncbi.nlm.nih.gov/21290786/) Fridovich-Keil J, Bean L, He M, et al. (2011). Epimerase Deficiency Galactosemia. GeneReviews® (University of Washington, Seattle). [contrary evidence]
  - [PMID 29409891](https://pubmed.ncbi.nlm.nih.gov/29409891/) Demirbas D, Coelho AI, Rubio-Gozalbo ME, et al. (2018). Hereditary galactosemia. Metabolism: clinical and experimental. [contrary evidence]
- **P06: GFPT1 with D-glucosamine** (preclinical only, evidence E3)
  Summary of the earlier prior-art check: Dietary glucosamine overcame the loss of de novo hexosamine synthesis in T-cell-specific Gfat1-deficient mice (PMID 36456551); no GFPT1-CMS muscle model or patient test was found.
  Contrary evidence: weak: glucosamine-6-phosphate did not rescue gfat1-null flies (PMID 32615907); myoblasts from three GFPT1-CMS patients show no global N-glycan defect (PMID 26501342).
  - [PMID 26501342](https://pubmed.ncbi.nlm.nih.gov/26501342/) Chen Q, Müller JS, Pang PC, et al. (2015). Global N-linked Glycosylation is Not Significantly Impaired in Myoblasts in Congenital Myasthenic Syndromes Caused by Defective Glutamine-Fructose-6-Phosphate Transaminase 1 (GFPT1). Biomolecules. [contrary evidence]
  - [PMID 32615907](https://pubmed.ncbi.nlm.nih.gov/32615907/) Chen P, Visokay S, Abrams JM (2020). Drosophila GFAT1 and GFAT2 enzymes encode obligate developmental functions. Fly. [contrary evidence]
  - [PMID 36456551](https://pubmed.ncbi.nlm.nih.gov/36456551/) Werlen G, Li ML, Tottone L, et al. (2022). Dietary glucosamine overcomes the defects in αβ-T cell ontogeny caused by the loss of de novo hexosamine biosynthesis. Nature communications. [cited in the summary]
  - [PMID 40082985](https://pubmed.ncbi.nlm.nih.gov/40082985/) Qin Q, Wei P, Usman S, et al. (2025). Gfa1 (glutamine fructose-6-phosphate aminotransferase) is essential for Aspergillus fumigatus growth and virulence. BMC biology. [listed, not cited in the summary]
  - [PMID 40879313](https://pubmed.ncbi.nlm.nih.gov/40879313/) Holland SH, Carmona-Martinez R, O'Neil D, et al. (2025). Galactose treatment rescues neuromuscular junction transmission in glutamine-fructose-6-phosphate transaminase 1 (Gfpt1) deficient mice. Human molecular genetics. [named in the notes only]
  - [PMID 42387671](https://pubmed.ncbi.nlm.nih.gov/42387671/) Ohno K, Nazim M, Zhang R, et al. (2026). Review of Congenital Myasthenic Syndrome Caused by Pathogenic Variants in GFPT1. Muscle & nerve. [named in the notes only]
- **P07: GFPT1 with N-acetyl-D-glucosamine** (novel untested, evidence E2)
  Summary of the earlier prior-art check: GlcNAc bypasses GFAT loss or reduction in a fungal ortholog and in cancer cells (PMIDs 40082985, 38267812) but has not been tested in GFPT1 patient cells or CMS models.
  - [PMID 36124412](https://pubmed.ncbi.nlm.nih.gov/36124412/) Allmeroth K, Hartman MD, Purrio M, et al. (2022). Hexosamine pathway activation improves memory but does not extend lifespan in mice. Aging cell. [listed, not cited in the summary]
  - [PMID 38267812](https://pubmed.ncbi.nlm.nih.gov/38267812/) Wei S, Ai M, Zhan Y, et al. (2024). TRIM14 suppressed the progression of NSCLC via hexosamine biosynthesis pathway. Carcinogenesis. [cited in the summary]
  - [PMID 38900808](https://pubmed.ncbi.nlm.nih.gov/38900808/) Alberione MP, González-Ruiz V, von Rohr O, et al. (2024). N-acetylglucosamine supplementation fails to bypass the critical acetylation of glucosamine-6-phosphate required for Toxoplasma gondii replication and invasion. PLoS pathogens. [named in the notes only]
  - [PMID 40082985](https://pubmed.ncbi.nlm.nih.gov/40082985/) Qin Q, Wei P, Usman S, et al. (2025). Gfa1 (glutamine fructose-6-phosphate aminotransferase) is essential for Aspergillus fumigatus growth and virulence. BMC biology. [cited in the summary]
  - [PMID 40879313](https://pubmed.ncbi.nlm.nih.gov/40879313/) Holland SH, Carmona-Martinez R, O'Neil D, et al. (2025). Galactose treatment rescues neuromuscular junction transmission in glutamine-fructose-6-phosphate transaminase 1 (Gfpt1) deficient mice. Human molecular genetics. [named in the notes only]
- **P08: GFPT1 with N-acetylneuraminic acid (sialic acid)** (novel untested, evidence E0)
  Summary of the earlier prior-art check: No record tests or proposes sialic acid for GFPT1 disorder; the only CDG use of sialic acid is NANS-CDG (class level, PMID 37340906).
  - [PMID 37340906](https://pubmed.ncbi.nlm.nih.gov/37340906/) den Hollander B, Brands MM, de Boer L, et al. (2023). Oral sialic acid supplementation in NANS-CDG: Results of a single center, open-label, observational pilot study. Journal of inherited metabolic disease. [cited in the summary]
- **P09: GFUS with L-fucose** (partially explored, evidence E4)
  Summary of the earlier prior-art check: One patient with biallelic GFUS variants normalised fucosylation within 4 weeks on oral L-fucose and improved over 19 months (PMID 34468083); the only other record is a review (PMID 34389986).
  - [PMID 34389986](https://pubmed.ncbi.nlm.nih.gov/34389986/) Hüllen A, Falkenstein K, Weigel C, et al. (2021). Congenital disorders of glycosylation with defective fucosylation. Journal of inherited metabolic disease. [cited in the summary]
  - [PMID 34468083](https://pubmed.ncbi.nlm.nih.gov/34468083/) Feichtinger RG, Hüllen A, Koller A, et al. (2021). A spoonful of L-fucose-an efficient therapy for GFUS-CDG, a new glycosylation disorder. EMBO molecular medicine. [cited in the summary]
  - [PMID 39446915](https://pubmed.ncbi.nlm.nih.gov/39446915/) Skurska E, Olczak M (2024). Interplay between de novo and salvage pathways of GDP-fucose synthesis. PloS one. [listed, not cited in the summary]
  - [PMID 40421778](https://pubmed.ncbi.nlm.nih.gov/40421778/) Skurska E, Olczak M (2025). GDP-fucose transporter SLC35C1: a potential regulatory role in cytosolic GDP-fucose and fucosylated glycan synthesis. FEBS open bio. [listed, not cited in the summary]
  - [NCT03354533](https://clinicaltrials.gov/study/NCT03354533) Orpha Labs (2012). Study of ORL-1F (L-fucose) in Patients With Leukocyte Adhesion Deficiency Type II. ClinicalTrials.gov. [named in the notes only]
- **P10: GNPNAT1 with N-acetyl-D-glucosamine** (novel untested, evidence E2)
  Summary of the earlier prior-art check: Gna1 loss in Aspergillus is rescued by the enzyme product (PPR107934) but exogenous GlcNAc failed to rescue GNA1-depleted Toxoplasma (PMID 38900808); no human GNPNAT1 model with GlcNAc was found.
  Contrary evidence: weak: PMID 38900808 - GlcNAc was used inefficiently and did not restore function in GNA1-depleted T. gondii.
  - [PMID 32591345](https://pubmed.ncbi.nlm.nih.gov/32591345/) Ain NU, Baroncelli M, Costantini A, et al. (2021). Novel form of rhizomelic skeletal dysplasia associated with a homozygous variant in GNPNAT1. Journal of medical genetics. [named in the notes only]
  - [PMID 35427807](https://pubmed.ncbi.nlm.nih.gov/35427807/) Sabbagh Q, Alkar F, Patte K, et al. (2022). A second individual with rhizomelic spondyloepimetaphyseal dysplasia and homozygous variant in GNPNAT1. European journal of medical genetics. [named in the notes only]
  - [PMID 36097642](https://pubmed.ncbi.nlm.nih.gov/36097642/) Elhossini RM, Ahmed HA, Otaify G, et al. (2022). A novel variant in GNPNAT1 gene causing a spondylo-epi-metaphyseal dysplasia resembling PGM3-Desbuquois like dysplasia. American journal of medical genetics. Part A. [named in the notes only]
  - [PMID 38900808](https://pubmed.ncbi.nlm.nih.gov/38900808/) Alberione MP, González-Ruiz V, von Rohr O, et al. (2024). N-acetylglucosamine supplementation fails to bypass the critical acetylation of glucosamine-6-phosphate required for Toxoplasma gondii replication and invasion. PLoS pathogens. [contrary evidence]
  - [doi:10.1101/2020.01.07.896944](https://europepmc.org/article/PPR/PPR107934) Lockhart DE, Stanley M, Raimi OG, et al. (2020). Targeting a critical step in fungal hexosamine biosynthesis. bioRxiv. [cited in the summary]
    Note on this paper: The preprint of PMID 32341126 (J Biol Chem 2020), as bioRxiv and Europe PMC record; the published version is the one to cite.
    The work is on the fungus Aspergillus fumigatus (Gna1), not on the human enzyme.
  - [doi:10.1101/2024.01.18.576165](https://europepmc.org/article/PPR/PPR789668) Alberione MP, González-Ruiz V, Rudaz S, et al. (2024). N-acetylglucosamine supplementation fails to bypass the critical acetylation of glucosamine-6-phosphate required for Toxoplasma gondii replication and invasion. bioRxiv. [listed, not cited in the summary]
    Note on this paper: Has the same title and the same authors as PMID 38900808 (PLoS Pathogens 2024), which is very likely its published version; bioRxiv, Europe PMC and Crossref do not link the two records.
- **P11: GNPNAT1 with N-acetylneuraminic acid (sialic acid)** (novel untested, evidence E0)
  Summary of the earlier prior-art check: No record links sialic acid to GNPNAT1 deficiency.
  - [PMID 32591345](https://pubmed.ncbi.nlm.nih.gov/32591345/) Ain NU, Baroncelli M, Costantini A, et al. (2021). Novel form of rhizomelic skeletal dysplasia associated with a homozygous variant in GNPNAT1. Journal of medical genetics. [named in the notes only]
  - [PMID 35427807](https://pubmed.ncbi.nlm.nih.gov/35427807/) Sabbagh Q, Alkar F, Patte K, et al. (2022). A second individual with rhizomelic spondyloepimetaphyseal dysplasia and homozygous variant in GNPNAT1. European journal of medical genetics. [named in the notes only]
  - [PMID 36097642](https://pubmed.ncbi.nlm.nih.gov/36097642/) Elhossini RM, Ahmed HA, Otaify G, et al. (2022). A novel variant in GNPNAT1 gene causing a spondylo-epi-metaphyseal dysplasia resembling PGM3-Desbuquois like dysplasia. American journal of medical genetics. Part A. [named in the notes only]
- **P12: MPI with D-mannose** (established, evidence E5)
  Summary of the earlier prior-art check: Oral D-mannose resolves hypoglycemia, diarrhea and enteropathy in MPI-CDG (5-child series PMID 40962549; cases PMIDs 41282383, 37908211); an adult who stopped mannose developed GI problems and anaemia (PMID 32963965).
  Contrary evidence: weak: PMIDs 41172867 and 42376639 - D-mannose is generally avoided in pregnancy because of limited safety data and animal fetal-toxicity signals.
  - [PMID 32963965](https://pubmed.ncbi.nlm.nih.gov/32963965/) Noman K, Hendriksz CJ, Radcliffe G, et al. (2020). Clinical outcomes in an adult patient with mannose phosphate isomerase-congenital disorder of glycosylation who discontinued mannose therapy. Molecular genetics and metabolism reports. [cited in the summary]
  - [PMID 37908211](https://pubmed.ncbi.nlm.nih.gov/37908211/) Rani S, Sahai I, Misra M (2023). A Case of Congenital Disorder of Glycosylation Type 1b Presenting as Hyperinsulinemic Hypoglycemia and Failure to Thrive. JCEM case reports. [cited in the summary]
  - [PMID 40962549](https://pubmed.ncbi.nlm.nih.gov/40962549/) Zhang Y, Li LT, Wang NL, et al. (2025). [Clinical characteristics and D-mannose treatment outcomes in 5 children with mannose phosphate isomerase-congenital disorders of glycosylation]. Zhonghua er ke za zhi = Chinese journal of pediatrics. [cited in the summary]
  - [PMID 41172867](https://pubmed.ncbi.nlm.nih.gov/41172867/) Martzolff L, Raynor A, Lebredonchel E, et al. (2025). Oral D-mannose therapy during pregnancy in a woman with MPI-CDG: A case report and management review. Molecular genetics and metabolism. [contrary evidence]
  - [PMID 41282383](https://pubmed.ncbi.nlm.nih.gov/41282383/) Odenthal J, Lin HC, Trieschmann K (2025). Protein losing enteropathy due to congenital disorder of glycosylation: A case report. SAGE open medical case reports. [cited in the summary]
  - [PMID 42376639](https://pubmed.ncbi.nlm.nih.gov/42376639/) Loh JHM, Khin MO, Bassett J, et al. (2026). Management of pregnancy and outcomes in a woman with mannose-6-phosphate isomerase deficiency (MPI-CDG). Molecular genetics and metabolism reports. [contrary evidence]
  - [NCT03404869](https://clinicaltrials.gov/study/NCT03404869) Orpha Labs (2015). Study of ORL-1M (D-mannose) in Patients With CDG-Ib. ClinicalTrials.gov. [listed, not cited in the summary]
- **P13: PGM1 with D-galactose** (established, evidence E5)
  Summary of the earlier prior-art check: D-galactose is the recommended treatment of PGM1-CDG (consensus guideline PMID 32681750; 5-patient series PMID 37181075; monitoring index PMID 34043239).
  Contrary evidence: weak: D-galactose does not correct the cardiomyopathy (PMIDs 36873091, 36709920); urine galactitol was elevated and fatigue did not improve in one adult (PMID 40242152).
  - [PMID 32681750](https://pubmed.ncbi.nlm.nih.gov/32681750/) Altassan R, Radenkovic S, Edmondson AC, et al. (2021). International consensus guidelines for phosphoglucomutase 1 deficiency (PGM1-CDG): Diagnosis, follow-up, and management. Journal of inherited metabolic disease. [cited in the summary]
  - [PMID 34043239](https://pubmed.ncbi.nlm.nih.gov/34043239/) Perales-Clemente E, Liedtke K, Studinski A, et al. (2021). A new D-galactose treatment monitoring index for PGM1-CDG. Journal of inherited metabolic disease. [cited in the summary]
  - [PMID 36709920](https://pubmed.ncbi.nlm.nih.gov/36709920/) Balakrishnan B, Altassan R, Budhraja R, et al. (2023). AAV-based gene therapy prevents and halts the progression of dilated cardiomyopathy in a mouse model of phosphoglucomutase 1 deficiency (PGM1-CDG). Translational research : the journal of laboratory and clinical medicine. [contrary evidence]
  - [PMID 36873091](https://pubmed.ncbi.nlm.nih.gov/36873091/) Altassan R, Albert-Brotons DC, Alowain M, et al. (2023). Successful heart transplantation in an infant with phosphoglucomutase 1 deficiency (PGM1-CDG). JIMD reports. [contrary evidence]
  - [PMID 37181075](https://pubmed.ncbi.nlm.nih.gov/37181075/) Radenkovic S, Johnsen C, Schulze A, et al. (2023). Novel insights into the phenotype and long-term D-gal treatment in PGM1-CDG: a case series. Therapeutic advances in rare disease. [cited in the summary]
  - [PMID 40242152](https://pubmed.ncbi.nlm.nih.gov/40242152/) Ambrose A, McCabe M, Hung C, et al. (2025). Outcome of creatine supplementation therapy in phosphoglucomutase-1 deficiency associated congenital disorders of glycosylation: Novel insights. Molecular genetics and metabolism reports. [contrary evidence]
  - [NCT03404856](https://clinicaltrials.gov/study/NCT03404856) Orpha Labs (2017). Study of ORL-1G (D-galactose) in Patients With Glycogen Storage Disease Type 14. ClinicalTrials.gov. [listed, not cited in the summary]
  - [NCT05402332](https://clinicaltrials.gov/study/NCT05402332) Eva Morava-Kozicz (2026). Evaluating the Efficacy and Safety of D-galactose in PGM1-CDG (AVTX-801). ClinicalTrials.gov. [listed, not cited in the summary]
- **P14: PGM1 with lactose** (partially explored, evidence E4)
  Summary of the earlier prior-art check: A woman with PGM1-CDG kept galactose intake through a lactose-supported diet in pregnancy (PMID 42969211); lactose-restricted diets worsened four patients (PMID 33342467); one patient did not respond to a lactose-rich diet (PMID 24878975).
  Contrary evidence: weak: PMID 24878975 - no improvement on a lactose-rich diet.
  - [PMID 24878975](https://pubmed.ncbi.nlm.nih.gov/24878975/) Ondruskova N, Honzik T, Vondrackova A, et al. (2014). Glycogen storage disease-like phenotype with central nervous system involvement in a PGM1-CDG patient. Neuro endocrinology letters. [contrary evidence]
  - [PMID 33342467](https://pubmed.ncbi.nlm.nih.gov/33342467/) Conte F, Morava E, Bakar NA, et al. (2020). Phosphoglucomutase-1 deficiency: Early presentation, metabolic management and detection in neonatal blood spots. Molecular genetics and metabolism. [cited in the summary]
  - [PMID 42969211](https://pubmed.ncbi.nlm.nih.gov/42969211/) Akyüzlüer Güneş MS, Koç Yekedüz M, Sürücü Kara İ, et al. (2026). Pregnancy in a Woman with PGM1-CDG: Longitudinal Metabolic Follow-up During a Lactose-Supported Diet. Journal of clinical research in pediatric endocrinology. [cited in the summary]
- **P15: PMM2 with ADP-mannose** (established, evidence E5)
  Summary of the earlier prior-art check: Mannose-1-phosphate replacement as liposomal GLM101 is in clinical development: Phase 2 results in 3 adults (PMID 42703731) and corrected glycosylation in PMM2-CDG fibroblasts (PMIDs 39053125, 38733638); ADP-mannose and acylated prodrugs themselves are untested.
  Note on this pair: The level E5 of this pair applies to the concept of mannose-1-phosphate replacement (liposomal M1P), not to ADP-mannose or to acylated M1P prodrugs, which the shortlist's own caveats rate E1 at most (PMID 17049852); read the pair as a novel agent inside an established concept.
  - [PMID 17049852](https://pubmed.ncbi.nlm.nih.gov/17049852/) Hardré R, Khaled A, Willemetz A, et al. (2007). Mono, di and tri-mannopyranosyl phosphates as mannose-1-phosphate prodrugs for potential CDG-Ia therapy. Bioorganic & medicinal chemistry letters. [listed, not cited in the summary]
  - [PMID 38733638](https://pubmed.ncbi.nlm.nih.gov/38733638/) Budhraja R, Radenkovic S, Jain A, et al. (2024). Liposome-encapsulated mannose-1-phosphate therapy improves global N-glycosylation in different congenital disorders of glycosylation. Molecular genetics and metabolism. [cited in the summary]
  - [PMID 39053125](https://pubmed.ncbi.nlm.nih.gov/39053125/) Shirakura T, Krishnamoorthy L, Paliwal P, et al. (2024). In vitro treatment with liposome-encapsulated Mannose-1-phosphate restores N-glycosylation in PMM2-CDG patient-derived fibroblasts. Molecular genetics and metabolism. [cited in the summary]
  - [PMID 39096554](https://pubmed.ncbi.nlm.nih.gov/39096554/) Vilas A, Briso-Montiano Á, Segovia-Falquina C, et al. (2024). HepG2 PMM2-CDG knockout model: A versatile platform for variant and therapeutic evaluation. Molecular genetics and metabolism. [listed, not cited in the summary]
  - [PMID 42703731](https://pubmed.ncbi.nlm.nih.gov/42703731/) Serrano M, Epifani F, Marino R, et al. (2026). Results From a Phase 2, Open-Label Study Evaluating the Safety, Tolerability, and Effect on Ataxia of GLM101 in Three Adult Patients With PMM2-CDG. Journal of inherited metabolic disease. [cited in the summary]
  - [NCT05549219](https://clinicaltrials.gov/study/NCT05549219) Glycomine, Inc. (2022). 24-Week Study to Assess the PD, Safety, Tolerability, and PK of GLM101 in Participants With PMM2-CDG. ClinicalTrials.gov. [listed, not cited in the summary]
  - [NCT06657859](https://clinicaltrials.gov/study/NCT06657859) Glycomine, Inc. (2024). Open-Label Extension Study to Assess GLM101 in PMM2-CDG Patients. ClinicalTrials.gov. [listed, not cited in the summary]
  - [NCT06892288](https://clinicaltrials.gov/study/NCT06892288) Glycomine, Inc. (2025). A Study to Assess the Efficacy and Safety of Weekly Doses of GLM101 in Participants With PMM2-CDG. ClinicalTrials.gov. [listed, not cited in the summary]
- **P16: ALG5 with miglustat** (novel untested, evidence E0)
  Summary of the earlier prior-art check: No record links miglustat or glucosylceramide synthase inhibitors to ALG5-CDG.
  - [PMID 40003936](https://pubmed.ncbi.nlm.nih.gov/40003936/) Best HL, Cook SR, Waller-Evans H, et al. (2025). Niemann-Pick C-like Endolysosomal Dysfunction in DHDDS Patient Cells, a Congenital Disorder of Glycosylation, Can Be Treated with Miglustat. International journal of molecular sciences. [named in the notes only]
- **P17: GALE with miglustat** (novel untested, evidence E0)
  Summary of the earlier prior-art check: No record links miglustat or glucosylceramide synthase inhibitors to GALE deficiency.
  - [PMID 40769148](https://pubmed.ncbi.nlm.nih.gov/40769148/) Longo J, DeCamp LM, Oswald BM, et al. (2025). Glucose-dependent glycosphingolipid biosynthesis fuels CD8+ T cell function and tumor control. Cell metabolism. [named in the notes only]
- **P19: ST3GAL5 with HDAC inhibitors** (novel untested, evidence E2)
  Summary of the earlier prior-art check: HDAC inhibitors (vorinostat among them) increased ST3GAL5 mRNA in neuroblastoma cells (PMID 30670592); no GM3 synthase deficiency model or patient test was found.
  - [PMID 17442906](https://pubmed.ncbi.nlm.nih.gov/17442906/) Almeida AM, Murakami Y, Baker A, et al. (2007). Targeted therapy for inherited GPI deficiency. The New England journal of medicine. [named in the notes only]
  - [PMID 30670592](https://pubmed.ncbi.nlm.nih.gov/30670592/) van den Bijgaart RJE, Kroesen M, Wassink M, et al. (2019). Combined sialic acid and histone deacetylase (HDAC) inhibitor treatment up-regulates the neuroblastoma antigen GD2. The Journal of biological chemistry. [cited in the summary]
  - [PMID 31445883](https://pubmed.ncbi.nlm.nih.gov/31445883/) Pode-Shakked B, Heimer G, Vilboux T, et al. (2019). Cerebral and portal vein thrombosis, macrocephaly and atypical absence seizures in Glycosylphosphatidyl inositol deficiency due to a PIGM promoter mutation. Molecular genetics and metabolism. [named in the notes only]
  - [PMID 36163359](https://pubmed.ncbi.nlm.nih.gov/36163359/) Kawashima N, Naito S, Hanamatsu H, et al. (2022). Glycosphingolipid GM3 prevents albuminuria and podocytopathy induced by anti-nephrin antibody. Scientific reports. [listed, not cited in the summary]
  - [PMID 41782195](https://pubmed.ncbi.nlm.nih.gov/41782195/) Sala-Coromina J, Marcé-Grau A, Masotto B, et al. (2026). Developmental and Epileptic Encephalopathy due to Biallelic Pathogenic Variants in PIGM. Annals of clinical and translational neurology. [named in the notes only]
  - [NCT02234024](https://clinicaltrials.gov/study/NCT02234024) DDC Clinic - Center for Special Needs Children (2014). Oral Supplementation of Gangliosides to Treat a Rare Metabolic Disorder. ClinicalTrials.gov. [named in the notes only]
- **P21: ATP6V1A with HDAC inhibitors** (novel untested, evidence E0)
  Summary of the earlier prior-art check: No record links HDAC inhibitors to ATP6V1A disorder; generic reports show HDAC inhibitors activating TFEB-driven lysosomal function (PMID 30059277) without naming ATP6V1A.
  - [PMID 30059277](https://pubmed.ncbi.nlm.nih.gov/30059277/) Zhang J, Wang J, Zhou Z, et al. (2018). Importance of TFEB acetylation in control of its transcriptional activity and lysosomal function in response to histone deacetylase inhibitors. Autophagy. [cited in the summary]
- **P22: ATP6AP2 with HDAC inhibitors** (novel untested, evidence E0)
  Summary of the earlier prior-art check: No record links HDAC inhibitors to ATP6AP2-CDG.
  - [PMID 38075676](https://pubmed.ncbi.nlm.nih.gov/38075676/) Fang Y, Wang YZ, Chen L, et al. (2023). Expanding the phenotype and metabolic basis of ATP6AP2-congenital disorder of glycosylation in a Chinese patient with a novel variant c.185G>A (p.Gly62Glu). Frontiers in genetics. [named in the notes only]
- **P23: CAMLG with mTOR inhibitors** (novel untested, evidence E0)
  Summary of the earlier prior-art check: No record links mTOR inhibitors to CAMLG deficiency; the CAMLG hits use rapamycin only as a dimerization tool (PMID 26675233).
  - [PMID 26675233](https://pubmed.ncbi.nlm.nih.gov/26675233/) Pfaff J, Rivera Monroy J, Jamieson C, et al. (2016). Emery-Dreifuss muscular dystrophy mutations impair TRC40-mediated targeting of emerin to the inner nuclear membrane. Journal of cell science. [cited in the summary]
  - [PMID 38075676](https://pubmed.ncbi.nlm.nih.gov/38075676/) Fang Y, Wang YZ, Chen L, et al. (2023). Expanding the phenotype and metabolic basis of ATP6AP2-congenital disorder of glycosylation in a Chinese patient with a novel variant c.185G>A (p.Gly62Glu). Frontiers in genetics. [named in the notes only]
  - [PMID 42264299](https://pubmed.ncbi.nlm.nih.gov/42264299/) Guo B, Li X, Yang Z, et al. (2026). ALG13 deficiency impairs cortical development via suppression of the PI3K/AKT/mTOR pathway. Journal of proteomics. [named in the notes only]
- **P24: VPS51 with mTOR inhibitors** (novel untested, evidence E0)
  Summary of the earlier prior-art check: No record links mTOR inhibitors to VPS51 disorder; yeast GARP-mutant studies use rapamycin to mimic autophagy induction (PMIDs 23169651, 23322149), not as a rescue.
  - [PMID 23169651](https://pubmed.ncbi.nlm.nih.gov/23169651/) Dotiwala F, Eapen VV, Harrison JC, et al. (2013). DNA damage checkpoint triggers autophagy to regulate the initiation of anaphase. Proceedings of the National Academy of Sciences of the United States of America. [cited in the summary]
  - [PMID 23322149](https://pubmed.ncbi.nlm.nih.gov/23322149/) Eapen VV, Haber JE (2013). DNA damage signaling triggers the cytoplasm-to-vacuole pathway of autophagy to regulate cell cycle progression. Autophagy. [cited in the summary]
- **P26: PRKCSH with mTOR inhibitors** (novel untested, evidence E2)
  Summary of the earlier prior-art check: Hepatocystin (PRKCSH) knockdown induces autophagy through an mTOR-dependent pathway (PMID 21681021); no test of an mTOR inhibitor in a PRKCSH model was found.
  Contrary evidence: weak: PRKCSH loss already engages mTOR signalling (PMID 21681021); mTOR inhibitors show variable and modest results in polycystic liver disease in general (PMID 42701438).
  - [PMID 21681021](https://pubmed.ncbi.nlm.nih.gov/21681021/) Yang J, Zhao Y, Ma K, et al. (2011). Deficiency of hepatocystin induces autophagy through an mTOR-dependent pathway. Autophagy. [contrary evidence]
  - [PMID 42701438](https://pubmed.ncbi.nlm.nih.gov/42701438/) Muñoz-Delgado DY, Zuñiga-Hernández LF, Barrios-Bermúdez H, et al. (2026). Scoping Review on Polycystic Liver Disease in PKD1/PKD2 Gene Carriers: Genetic Aspects, Pathophysiology, and Therapeutic Approaches. Journal of clinical and experimental hepatology. [contrary evidence]
  - [NCT00934791](https://clinicaltrials.gov/study/NCT00934791) Mayo Clinic (2009). Polycystic Liver Disease in Kidney Transplant. ClinicalTrials.gov. [named in the notes only]
  - [NCT01157858](https://clinicaltrials.gov/study/NCT01157858) Radboud University Medical Center (2010). Everolimus and LongActing Octreotide Trial in Polycystic Livers. ClinicalTrials.gov. [named in the notes only]
  - [NCT01632605](https://clinicaltrials.gov/study/NCT01632605) Medical University of Vienna (2009). The Vienna RAP Pilot Study. ClinicalTrials.gov. [named in the notes only]
- **P29: SLC39A8 with efavirenz** (novel untested, evidence E2)
  Summary of the earlier prior-art check: Efavirenz potentiates SLC39A8-mediated manganese and cadmium uptake with direct target engagement shown in cells (PMID 41178719); no SLC39A8-CDG variant or patient-cell test is described in the abstract.
  Contrary evidence: weak: the same potentiation increases uptake of toxic cadmium (PMID 41178719); the input note on efavirenz CNS toxicity was not verified here.
  - [PMID 41178719](https://pubmed.ncbi.nlm.nih.gov/41178719/) Damm-Ganamet KL, Moon C, Wickenden AD, et al. (2025). Allosteric modulation of the solute carrier transporter SLC39A8 potentiates manganese and cadmium uptake. The Journal of clinical investigation. [contrary evidence]
- **P33: GFPT1 with quercetin** (novel untested, evidence E1)
  Summary of the earlier prior-art check: A preprint predicts quercetin as the strongest binder of C. elegans GFAT-2 and human GFPT1, but quercetin did not change protein insolubility in worms (PPR1287987); binding direction is unknown.
  Contrary evidence: weak: docking cannot show activation, and GFAT1 inhibition is a stated antidiabetic strategy in related records (PMID 33868895), so the direction may be inhibitory.
  - [PMID 33868895](https://pubmed.ncbi.nlm.nih.gov/33868895/) Ukwenya VO, Adelakun SA, Elekofehinti OO (2021). Exploring the antidiabetic potential of compounds isolated from Anacardium occidentale using computational aproach: ligand-based virtual screening. In silico pharmacology. [contrary evidence]
  - [doi:10.64898/2026.07.28.741274](https://europepmc.org/article/PPR/PPR1287987) Vimal P, Agyal N, Shagun S, et al. (2026). Identification of conserved age-associated aggregation-prone proteins for natural molecule targeting during aging in Caenorhabditis elegans. bioRxiv. [cited in the summary]
- **P34: SLC39A8 with manganese** (established, evidence E5)
  Summary of the earlier prior-art check: Oral manganese (MnSO4, titrated, then galactose) is the recommended therapy of SLC39A8-CDG (GeneReviews PMID 37023243) with benefit in case reports and series (PMIDs 28749473, 41669571, 34246313, 39924855).
  Contrary evidence: weak: manganese is toxic in excess and needs dose titration and monitoring (PMIDs 28749473, 43036732, 42563869); no failure or worsening in SLC39A8-CDG was found.
  Note on this pair: PMID 34246313 describes no manganese treatment of its own patients: the abstract names therapy only as background and reports a spontaneous improvement of the transferrin glycan profile, so it does not show a benefit of manganese.
  Note on this pair: PMID 43036732 reports one infant with a variant of uncertain significance and no treatment; it says only that supplementation should be considered under specialist metabolic supervision with biochemical monitoring, so it supports the need for monitoring but does not show toxicity in excess.
  - [PMID 28749473](https://pubmed.ncbi.nlm.nih.gov/28749473/) Park JH, Hogrebe M, Fobker M, et al. (2018). SLC39A8 deficiency: biochemical correction and major clinical improvement by manganese therapy. Genetics in medicine : official journal of the American College of Medical Genetics. [contrary evidence]
  - [PMID 34246313](https://pubmed.ncbi.nlm.nih.gov/34246313/) Bonaventura E, Barone R, Sturiale L, et al. (2021). Clinical, molecular and glycophenotype insights in SLC39A8-CDG. Orphanet journal of rare diseases. [cited in the summary]
  - [PMID 37023243](https://pubmed.ncbi.nlm.nih.gov/37023243/) Park JH (2023). SLC39A8-CDG. GeneReviews® (University of Washington, Seattle). [cited in the summary]
  - [PMID 39924855](https://pubmed.ncbi.nlm.nih.gov/39924855/) Portela DMMC, Guimarães TG, de Morais STA, et al. (2025). Improvement of Motor Function in SLC39A8-Related Ataxia Through Manganese Supplementation: A Therapeutic Insight. Movement disorders clinical practice. [cited in the summary]
  - [PMID 41669571](https://pubmed.ncbi.nlm.nih.gov/41669571/) Varbanova V, Tacheva G, Paneva T, et al. (2026). Early Diagnosis and Targeted Therapy in SLC39A8-Congenital Disorder of Glycosylation: A Case Report From Bulgaria. Cureus. [cited in the summary]
  - [PMID 42563869](https://pubmed.ncbi.nlm.nih.gov/42563869/) Gospe SM Jr (2025). Manganese Neurotoxicity and Familial Disorders of Manganese Transport. Annals of the Child Neurology Society. [contrary evidence]
  - [PMID 43036732](https://pubmed.ncbi.nlm.nih.gov/43036732/) Sagri MN, Akbar A, Rehman B, et al. (2026). A Homozygous SLC39A8 p.Asn369Thr Variant in an Infant With Leigh-Like Encephalopathy. Case reports in genetics. [contrary evidence]
- **P35: TMEM165 with manganese** (partially explored, evidence E4)
  Summary of the earlier prior-art check: Manganese rescues glycosylation in TMEM165-deficient cells (PMIDs 27008884, 31415112, 35693943) and one patient improved on combined manganese and D-galactose (PMID 38013006).
  Contrary evidence: weak: supraphysiological manganese degrades TMEM165 in lysosomes (PMIDs 28270545, 31652305); ZIP11 and TMEM165 double deficiency exacerbates Mn2+ sensitivity (PMID 42531133); general Mn neurotoxicity (PMID 42563869).
  - [PMID 27008884](https://pubmed.ncbi.nlm.nih.gov/27008884/) Potelle S, Morelle W, Dulary E, et al. (2016). Glycosylation abnormalities in Gdt1p/TMEM165 deficient cells result from a defect in Golgi manganese homeostasis. Human molecular genetics. [cited in the summary]
  - [PMID 28270545](https://pubmed.ncbi.nlm.nih.gov/28270545/) Potelle S, Dulary E, Climer L, et al. (2017). Manganese-induced turnover of TMEM165. The Biochemical journal. [contrary evidence]
  - [PMID 28323990](https://pubmed.ncbi.nlm.nih.gov/28323990/) Morelle W, Potelle S, Witters P, et al. (2017). Galactose Supplementation in Patients With TMEM165-CDG Rescues the Glycosylation Defects. The Journal of clinical endocrinology and metabolism. [named in the notes only]
  - [PMID 31415112](https://pubmed.ncbi.nlm.nih.gov/31415112/) Vicogne D, Houdou M, Garat A, et al. (2020). Fetal bovine serum impacts the observed N-glycosylation defects in TMEM165 KO HEK cells. Journal of inherited metabolic disease. [cited in the summary]
  - [PMID 31652305](https://pubmed.ncbi.nlm.nih.gov/31652305/) Lebredonchel E, Houdou M, Hoffmann HH, et al. (2019). Investigating the functional link between TMEM165 and SPCA1. The Biochemical journal. [contrary evidence]
  - [PMID 35693943](https://pubmed.ncbi.nlm.nih.gov/35693943/) Durin Z, Houdou M, Morelle W, et al. (2022). Differential Effects of D-Galactose Supplementation on Golgi Glycosylation Defects in TMEM165 Deficiency. Frontiers in cell and developmental biology. [cited in the summary]
  - [PMID 38013006](https://pubmed.ncbi.nlm.nih.gov/38013006/) Durin Z, Raynor A, Fenaille F, et al. (2024). Efficacy of oral manganese and D-galactose therapy in a patient bearing a novel TMEM165 variant. Translational research : the journal of laboratory and clinical medicine. [cited in the summary]
  - [PMID 42531133](https://pubmed.ncbi.nlm.nih.gov/42531133/) Cui Y, Du F, Wang J, et al. (2026). SLC39A11 mediates intracellular manganese partitioning and adaptive iron transport. Cell reports. [contrary evidence]
  - [PMID 42563869](https://pubmed.ncbi.nlm.nih.gov/42563869/) Gospe SM Jr (2025). Manganese Neurotoxicity and Familial Disorders of Manganese Transport. Annals of the Child Neurology Society. [contrary evidence]
- **P36: SLC35A2 with D-galactose** (established, evidence E5)
  Summary of the earlier prior-art check: D-galactose improved 10 SLC35A2-CDG patients on the NPCRS and biochemical markers (PMID 32103184) and one patient over seven years (PMID 42927181).
  Note on this pair: The line 'none found in the screened records' above is incomplete: PMID 32103184 reports that one patient did not show any clinical improvement, and the abstract of PMID 42927181 mentions seven non-responder patients who showed no obvious clinical or biochemical response.
  - [PMID 32103184](https://pubmed.ncbi.nlm.nih.gov/32103184/) Witters P, Tahata S, Barone R, et al. (2020). Clinical and biochemical improvement with galactose supplementation in SLC35A2-CDG. Genetics in medicine : official journal of the American College of Medical Genetics. [cited in the summary]
  - [PMID 37278968](https://pubmed.ncbi.nlm.nih.gov/37278968/) Aledo-Serrano Á, Valls-Carbó A, Fenger CD, et al. (2023). D-galactose Supplementation for the Treatment of Mild Malformation of Cortical Development with Oligodendroglial Hyperplasia in Epilepsy (MOGHE): A Pilot Trial of Precision Medicine After Epilepsy Surgery. Neurotherapeutics : the journal of the American Society for Experimental NeuroTherapeutics. [listed, not cited in the summary]
  - [PMID 40576648](https://pubmed.ncbi.nlm.nih.gov/40576648/) Jáñez Pedrayes A, De Craemer S, Idkowiak J, et al. (2025). Glycosphingolipid synthesis is impaired in SLC35A2-CDG and improves with galactose supplementation. Cellular and molecular life sciences : CMLS. [listed, not cited in the summary]
  - [PMID 42542984](https://pubmed.ncbi.nlm.nih.gov/42542984/) Spyrou J, Lockhart PJ, Maljevic S, et al. (2026). Mild malformation of cortical development with oligodendroglial hyperplasia in epilepsy (MOGHE): genetics, mechanisms and precision therapy. Acta neuropathologica. [listed, not cited in the summary]
  - [PMID 42927181](https://pubmed.ncbi.nlm.nih.gov/42927181/) Liu Y, Daniel EJP, Zhang W, et al. (2026). Longitudinal analysis of clinical and biochemical outcomes during seven years of galactose supplementation in a patient with SLC35A2-CDG. Molecular genetics and metabolism reports. [cited in the summary]
  - [NCT04833322](https://clinicaltrials.gov/study/NCT04833322) Hospital Ruber Internacional (2021). Galactose Supplementation for the Treatment of MOGHE. ClinicalTrials.gov. [listed, not cited in the summary]
  - [NCT05402384](https://clinicaltrials.gov/study/NCT05402384) Eva Morava-Kozicz (2027). AVTX-801 D-galactose Supplementation in SLC35A2-CDG. ClinicalTrials.gov. [listed, not cited in the summary]
- **P37: SLC35C1 with L-fucose** (established, evidence E4)
  Summary of the earlier prior-art check: Oral L-fucose benefited LAD II or SLC35C1-CDG patients in three independent reports (PMIDs 41529427, 35338746, 32992000) and restored fucosylation in cell models (PMIDs 38843991, 35772493).
  Contrary evidence: weak: the cell-model report notes that fucose therapy has worked in some but not all known LAD II cases (PMID 38843991).
  - [PMID 32992000](https://pubmed.ncbi.nlm.nih.gov/32992000/) Cooper N, Li YT, Möller A, et al. (2020). Incidental diagnosis of leukocyte adhesion deficiency type II following ABO typing. Clinical immunology (Orlando, Fla.). [cited in the summary]
  - [PMID 35338746](https://pubmed.ncbi.nlm.nih.gov/35338746/) Tahata S, Raymond K, Quade M, et al. (2022). Defining the mild variant of leukocyte adhesion deficiency type II (SLC35C1-congenital disorder of glycosylation) and response to l-fucose therapy: Insights from two new families and review of the literature. American journal of medical genetics. Part A. [cited in the summary]
  - [PMID 35772493](https://pubmed.ncbi.nlm.nih.gov/35772493/) Skurska E, Szulc B, Maszczak-Seneczko D, et al. (2022). Incorporation of fucose into glycans independent of the GDP-fucose transporter SLC35C1 preferentially utilizes salvaged over de novo GDP-fucose. The Journal of biological chemistry. [cited in the summary]
  - [PMID 38843991](https://pubmed.ncbi.nlm.nih.gov/38843991/) Skurska E, Szulc B, Kreczko K, et al. (2024). Mutations in the SLC35C1 gene, contributing to significant differences in fucosylation patterns, may underlie the diverse phenotypic manifestations observed in leukocyte adhesion deficiency type II patients. The international journal of biochemistry & cell biology. [contrary evidence]
  - [PMID 40421778](https://pubmed.ncbi.nlm.nih.gov/40421778/) Skurska E, Olczak M (2025). GDP-fucose transporter SLC35C1: a potential regulatory role in cytosolic GDP-fucose and fucosylated glycan synthesis. FEBS open bio. [listed, not cited in the summary]
  - [PMID 41529427](https://pubmed.ncbi.nlm.nih.gov/41529427/) Starosta RT, He M, Gracie S, et al. (2026). L-fucose supplementation in a patient with global hypofucosylation and a mono-allelic variant in SLC35C1: Clinical improvement and assessment of biomarkers. Molecular genetics and metabolism. [cited in the summary]
  - [NCT03354533](https://clinicaltrials.gov/study/NCT03354533) Orpha Labs (2012). Study of ORL-1F (L-fucose) in Patients With Leukocyte Adhesion Deficiency Type II. ClinicalTrials.gov. [listed, not cited in the summary]
  - [NCT05462587](https://clinicaltrials.gov/study/NCT05462587) AUG Therapeutics (2022). A Study to Evaluate Efficacy and Safety of AVTX-803 in Patients With Leukocyte Adhesion Deficiency Type II. ClinicalTrials.gov. [listed, not cited in the summary]
  - [NCT05754450](https://clinicaltrials.gov/study/NCT05754450) AUG Therapeutics (2023). An Extension Study Assessing the Safety and Efficacy of AVTX-803 in Subjects With Leukocyte Adhesion Deficiency Type II. ClinicalTrials.gov. [listed, not cited in the summary]
- **P38: B4GALT1 with manganese** (novel untested, evidence E2)
  Summary of the earlier prior-art check: Mn2+ binds the B4GalT1 donor site (PMID 39737871) and Mn2+ is needed for galactose transfer in CHO cells (PMID 43016729), but no B4GALT1-CDG model or patient was tested with manganese.
  Contrary evidence: weak: manganese excess is neurotoxic (PMIDs 42563869, 33925013 and rat chronic dosing 32488470); the overload disorders SLC30A10 and SLC39A14 deficiency cause dystonia and parkinsonism (PMID 43020999); high-dose Mn in SLC39A8 deficiency needs monitoring to prevent toxicity (PMID 28749473).
  No report of manganese failing or worsening a glycosylation disorder was found.
  Note on this pair: PMID 43016729 shows that moderate combined Mn2+ and Fe3+ supplementation improved N-glycan galactosylation in CHO cells; its abstract reports no manganese depletion, so it does not show that Mn2+ is needed for galactose transfer.
  PMID 39737871 is a molecular-dynamics study of the loop closing of B4GALT1 with its UDP-Gal/Mn2+ donor, not a binding measurement.
  - [PMID 15449940](https://pubmed.ncbi.nlm.nih.gov/15449940/) Ramakrishnan B, Boeggeman E, Qasba PK (2004). Effect of the Met344His mutation on the conformational dynamics of bovine beta-1,4-galactosyltransferase: crystal structure of the Met344His mutant in complex with chitobiose. Biochemistry. [named in the notes only]
  - [PMID 28749473](https://pubmed.ncbi.nlm.nih.gov/28749473/) Park JH, Hogrebe M, Fobker M, et al. (2018). SLC39A8 deficiency: biochemical correction and major clinical improvement by manganese therapy. Genetics in medicine : official journal of the American College of Medical Genetics. [contrary evidence]
  - [PMID 33925013](https://pubmed.ncbi.nlm.nih.gov/33925013/) Tinkov AA, Paoliello MMB, Mazilina AN, et al. (2021). Molecular Targets of Manganese-Induced Neurotoxicity: A Five-Year Update. International journal of molecular sciences. [contrary evidence]
  - [PMID 39737871](https://pubmed.ncbi.nlm.nih.gov/39737871/) Tian J, Jia W, Dong H, et al. (2025). Molecular Mechanisms Underlying the Loop-Closing Dynamics of β-1,4 Galactosyltransferase 1. Journal of chemical information and modeling. [cited in the summary]
  - [PMID 42563869](https://pubmed.ncbi.nlm.nih.gov/42563869/) Gospe SM Jr (2025). Manganese Neurotoxicity and Familial Disorders of Manganese Transport. Annals of the Child Neurology Society. [contrary evidence]
  - [PMID 43016729](https://pubmed.ncbi.nlm.nih.gov/43016729/) Yu C, Yao X, Tian Z, et al. (2026). Transition metal ions and their oxide nanoparticles differentially regulate CHO cell growth, metabolism, and N-glycosylation. Frontiers in bioengineering and biotechnology. [cited in the summary]
  - [PMID 43020999](https://pubmed.ncbi.nlm.nih.gov/43020999/) Park J (2026). Too much and too little: inborn errors of manganese homeostasis. Molecular and cellular pediatrics. [contrary evidence]
- **P39: B4GALT7 with manganese** (novel untested, evidence E0)
  Summary of the earlier prior-art check: No record links manganese to B4GALT7 deficiency (spondylodysplastic Ehlers-Danlos syndrome).
  Contrary evidence: weak: manganese excess is neurotoxic (PMIDs 42563869, 33925013 and rat chronic dosing 32488470); the overload disorders SLC30A10 and SLC39A14 deficiency cause dystonia and parkinsonism (PMID 43020999); high-dose Mn in SLC39A8 deficiency needs monitoring to prevent toxicity (PMID 28749473).
  No report of manganese failing or worsening a glycosylation disorder was found.
  - [PMID 20236943](https://pubmed.ncbi.nlm.nih.gov/20236943/) Ramakrishnan B, Qasba PK (2010). Crystal structure of the catalytic domain of Drosophila beta1,4-Galactosyltransferase-7. The Journal of biological chemistry. [named in the notes only]
  - [PMID 28749473](https://pubmed.ncbi.nlm.nih.gov/28749473/) Park JH, Hogrebe M, Fobker M, et al. (2018). SLC39A8 deficiency: biochemical correction and major clinical improvement by manganese therapy. Genetics in medicine : official journal of the American College of Medical Genetics. [contrary evidence]
  - [PMID 33925013](https://pubmed.ncbi.nlm.nih.gov/33925013/) Tinkov AA, Paoliello MMB, Mazilina AN, et al. (2021). Molecular Targets of Manganese-Induced Neurotoxicity: A Five-Year Update. International journal of molecular sciences. [contrary evidence]
  - [PMID 42563869](https://pubmed.ncbi.nlm.nih.gov/42563869/) Gospe SM Jr (2025). Manganese Neurotoxicity and Familial Disorders of Manganese Transport. Annals of the Child Neurology Society. [contrary evidence]
  - [PMID 43020999](https://pubmed.ncbi.nlm.nih.gov/43020999/) Park J (2026). Too much and too little: inborn errors of manganese homeostasis. Molecular and cellular pediatrics. [contrary evidence]
- **P40: LARGE1 with manganese** (novel untested, evidence E2)
  Summary of the earlier prior-art check: In HEK cells expressing LARGE1, Mn2+ in the sugar feed was critical for matriglycan modification of an engineered antibody (PMID 39449325); no dystroglycanopathy model or patient was tested.
  Contrary evidence: weak: manganese excess is neurotoxic (PMIDs 42563869, 33925013 and rat chronic dosing 32488470); the overload disorders SLC30A10 and SLC39A14 deficiency cause dystonia and parkinsonism (PMID 43020999); high-dose Mn in SLC39A8 deficiency needs monitoring to prevent toxicity (PMID 28749473).
  No report of manganese failing or worsening a glycosylation disorder was found.
  - [PMID 28749473](https://pubmed.ncbi.nlm.nih.gov/28749473/) Park JH, Hogrebe M, Fobker M, et al. (2018). SLC39A8 deficiency: biochemical correction and major clinical improvement by manganese therapy. Genetics in medicine : official journal of the American College of Medical Genetics. [contrary evidence]
  - [PMID 33925013](https://pubmed.ncbi.nlm.nih.gov/33925013/) Tinkov AA, Paoliello MMB, Mazilina AN, et al. (2021). Molecular Targets of Manganese-Induced Neurotoxicity: A Five-Year Update. International journal of molecular sciences. [contrary evidence]
  - [PMID 39449325](https://pubmed.ncbi.nlm.nih.gov/39449325/) Zhong X, Yan GG, Chaturvedi A, et al. (2024). Metabolic Engineering of Glycofusion Bispecific Antibodies for α-Dystroglycanopathies. Antibodies (Basel, Switzerland). [cited in the summary]
  - [PMID 42563869](https://pubmed.ncbi.nlm.nih.gov/42563869/) Gospe SM Jr (2025). Manganese Neurotoxicity and Familial Disorders of Manganese Transport. Annals of the Child Neurology Society. [contrary evidence]
  - [PMID 43020999](https://pubmed.ncbi.nlm.nih.gov/43020999/) Park J (2026). Too much and too little: inborn errors of manganese homeostasis. Molecular and cellular pediatrics. [contrary evidence]
- **P41: GALNT2 with manganese** (novel untested, evidence E0)
  Summary of the earlier prior-art check: No record links manganese to GALNT2-CDG.
  Contrary evidence: weak: manganese excess is neurotoxic (PMIDs 42563869, 33925013 and rat chronic dosing 32488470); the overload disorders SLC30A10 and SLC39A14 deficiency cause dystonia and parkinsonism (PMID 43020999); high-dose Mn in SLC39A8 deficiency needs monitoring to prevent toxicity (PMID 28749473).
  No report of manganese failing or worsening a glycosylation disorder was found.
  - [PMID 28749473](https://pubmed.ncbi.nlm.nih.gov/28749473/) Park JH, Hogrebe M, Fobker M, et al. (2018). SLC39A8 deficiency: biochemical correction and major clinical improvement by manganese therapy. Genetics in medicine : official journal of the American College of Medical Genetics. [contrary evidence]
  - [PMID 33925013](https://pubmed.ncbi.nlm.nih.gov/33925013/) Tinkov AA, Paoliello MMB, Mazilina AN, et al. (2021). Molecular Targets of Manganese-Induced Neurotoxicity: A Five-Year Update. International journal of molecular sciences. [contrary evidence]
  - [PMID 42563869](https://pubmed.ncbi.nlm.nih.gov/42563869/) Gospe SM Jr (2025). Manganese Neurotoxicity and Familial Disorders of Manganese Transport. Annals of the Child Neurology Society. [contrary evidence]
  - [PMID 43020999](https://pubmed.ncbi.nlm.nih.gov/43020999/) Park J (2026). Too much and too little: inborn errors of manganese homeostasis. Molecular and cellular pediatrics. [contrary evidence]
- **P42: MGAT2 with manganese** (novel untested, evidence E2)
  Summary of the earlier prior-art check: Human MGAT2 was crystallised as a Mn2+-UDP donor analog complex (PMID 29666272) and the plant ortholog has an almost absolute Mn2+ requirement (PMID 2960375); no MGAT2-CDG model or patient was tested with manganese.
  Contrary evidence: weak: manganese excess is neurotoxic (PMIDs 42563869, 33925013 and rat chronic dosing 32488470); the overload disorders SLC30A10 and SLC39A14 deficiency cause dystonia and parkinsonism (PMID 43020999); high-dose Mn in SLC39A8 deficiency needs monitoring to prevent toxicity (PMID 28749473).
  No report of manganese failing or worsening a glycosylation disorder was found.
  - [PMID 2960375](https://pubmed.ncbi.nlm.nih.gov/2960375/) Szumilo T, Kaushal GP, Elbein AD (1987). Purification and properties of the glycoprotein processing N-acetylglucosaminyltransferase II from plants. Biochemistry. [cited in the summary]
  - [PMID 28749473](https://pubmed.ncbi.nlm.nih.gov/28749473/) Park JH, Hogrebe M, Fobker M, et al. (2018). SLC39A8 deficiency: biochemical correction and major clinical improvement by manganese therapy. Genetics in medicine : official journal of the American College of Medical Genetics. [contrary evidence]
  - [PMID 29666272](https://pubmed.ncbi.nlm.nih.gov/29666272/) Kadirvelraj R, Yang JY, Sanders JH, et al. (2018). Human N-acetylglucosaminyltransferase II substrate recognition uses a modular architecture that includes a convergent exosite. Proceedings of the National Academy of Sciences of the United States of America. [cited in the summary]
  - [PMID 33925013](https://pubmed.ncbi.nlm.nih.gov/33925013/) Tinkov AA, Paoliello MMB, Mazilina AN, et al. (2021). Molecular Targets of Manganese-Induced Neurotoxicity: A Five-Year Update. International journal of molecular sciences. [contrary evidence]
  - [PMID 42563869](https://pubmed.ncbi.nlm.nih.gov/42563869/) Gospe SM Jr (2025). Manganese Neurotoxicity and Familial Disorders of Manganese Transport. Annals of the Child Neurology Society. [contrary evidence]
  - [PMID 43020999](https://pubmed.ncbi.nlm.nih.gov/43020999/) Park J (2026). Too much and too little: inborn errors of manganese homeostasis. Molecular and cellular pediatrics. [contrary evidence]
- **P43: CAD with zinc** (novel untested, evidence E2)
  Summary of the earlier prior-art check: The CAD dihydroorotase domain binds one tightly bound zinc per chain and its histidine ligands were mapped (PMIDs 2871022, 7766613); zinc supplementation has not been tested in CAD deficiency.
  Contrary evidence: weak: excess zinc supplementation causes copper deficiency with myelopathy or anaemia (PMIDs 40866286, 41539972); nothing disorder-specific was found.
  - [PMID 1967494](https://pubmed.ncbi.nlm.nih.gov/1967494/) Simmer JP, Kelly RE, Rinker AG Jr, et al. (1990). Mammalian dihydroorotase: nucleotide sequence, peptide sequences, and evolution of the dihydroorotase domain of the multifunctional protein CAD. Proceedings of the National Academy of Sciences of the United States of America. [listed, not cited in the summary]
  - [PMID 2871022](https://pubmed.ncbi.nlm.nih.gov/2871022/) Kelly RE, Mally MI, Evans DR (1986). The dihydroorotase domain of the multifunctional protein CAD. Subunit structure, zinc content, and kinetics. The Journal of biological chemistry. [cited in the summary]
  - [PMID 7547862](https://pubmed.ncbi.nlm.nih.gov/7547862/) Williams NK, Manthey MK, Hambley TW, et al. (1995). Catalysis by hamster dihydroorotase: zinc binding, site-directed mutagenesis, and interaction with inhibitors. Biochemistry. [named in the notes only]
  - [PMID 7766613](https://pubmed.ncbi.nlm.nih.gov/7766613/) Zimmermann BH, Kemling NM, Evans DR (1995). Function of conserved histidine residues in mammalian dihydroorotase. Biochemistry. [cited in the summary]
  - [PMID 40866286](https://pubmed.ncbi.nlm.nih.gov/40866286/) Silva MTT (2026). Copper deficiency myelopathy induced by excessive zinc supplementation. Practical neurology. [contrary evidence]
  - [PMID 41539972](https://pubmed.ncbi.nlm.nih.gov/41539972/) Kim MJ, Tang MJ, Bruera E (2026). Prolonged zinc use for dysgeusia causing copper deficiency. Palliative & supportive care. [contrary evidence]
- **P44: PGM1 with glucose-1,6-bisphosphate** (novel untested, evidence E2)
  Summary of the earlier prior-art check: Glucose-1,6-bisphosphate is the cofactor and catalytic intermediate of PGM1 (PMIDs 29131453, 17804405); no record proposes raising it for PGM1-CDG, whereas for PMM2-CDG PMM1 inhibition or knockout is proposed and tested (class level, PMIDs 38458414, 40169095, 41968365).
  Note on this pair: The abstract of PMID 41968365 describes a prodrug of glucose-1,6-bisphosphate for PMM2-CDG and names no PMM1 inhibition or knockout, so it does not support the PMM1 part of the sentence above.
  - [PMID 16847318](https://pubmed.ncbi.nlm.nih.gov/16847318/) Cromphout K, Vleugels W, Heykants L, et al. (2006). The normal phenotype of Pmm1-deficient mice suggests that Pmm1 is not essential for normal mouse development. Molecular and cellular biology. [named in the notes only]
  - [PMID 17804405](https://pubmed.ncbi.nlm.nih.gov/17804405/) Maliekal P, Sokolova T, Vertommen D, et al. (2007). Molecular identification of mammalian phosphopentomutase and glucose-1,6-bisphosphate synthase, two members of the alpha-D-phosphohexomutase family. The Journal of biological chemistry. [cited in the summary]
  - [PMID 29131453](https://pubmed.ncbi.nlm.nih.gov/29131453/) Brás NF, Fernandes PA, Ramos MJ, et al. (2018). Mechanistic Insights on Human Phosphoglucomutase Revealed by Transition Path Sampling and Molecular Dynamics Calculations. Chemistry (Weinheim an der Bergstrasse, Germany). [cited in the summary]
  - [PMID 31454904](https://pubmed.ncbi.nlm.nih.gov/31454904/) Monticelli M, Liguori L, Allocca M, et al. (2019). β-Glucose-1,6-Bisphosphate Stabilizes Pathological Phophomannomutase2 Mutants In Vitro and Represents a Lead Compound to Develop Pharmacological Chaperones for the Most Common Disorder of Glycosylation, PMM2-CDG. International journal of molecular sciences. [named in the notes only]
  - [PMID 31636082](https://pubmed.ncbi.nlm.nih.gov/31636082/) Iyer S, Sam FS, DiPrimio N, et al. (2019). Repurposing the aldose reductase inhibitor and diabetic neuropathy drug epalrestat for the congenital disorder of glycosylation PMM2-CDG. Disease models & mechanisms. [named in the notes only]
  - [PMID 38458414](https://pubmed.ncbi.nlm.nih.gov/38458414/) Monticelli M, Hay Mele B, Wright DM, et al. (2024). Exploring ligand interactions with human phosphomannomutases using recombinant bacterial thermal shift assay and biochemical validation. Biochimie. [cited in the summary]
  - [PMID 40169095](https://pubmed.ncbi.nlm.nih.gov/40169095/) Monticelli M, Paris D, Monti MC, et al. (2025). Beneficial effects of Glc-1,6-P2 modulation on mutant phosphomannomutase-2. Biochimica et biophysica acta. Molecular cell research. [cited in the summary]
  - [PMID 41968365](https://pubmed.ncbi.nlm.nih.gov/41968365/) Sodano F, Monticelli M, Hay Mele B, et al. (2026). Lipo-Glc-1,6-P2: A Bioprecursor Prodrug for Phosphomannomutase-2 Congenital Disorder of Glycosylation. IUBMB life. [cited in the summary]
- **P45: GFPT1 with D-galactose** (preclinical only, evidence E3)
  Summary of the earlier prior-art check: Galactose rescued Gfpt1-deficient C2C12 myoblasts and muscle-specific Gfpt1 knockout mice (O-GlcNAcylation, neuromuscular transmission, fatigue, NMJ morphology; PMID 40879313); no patient report or trial in GFPT1-CMS was found.
  Contrary evidence: weak: galactose is restricted in generalized GALE deficiency (PMID 21290786); the rescue is proposed to run through GALE converting UDP-GalNAc to UDP-GlcNAc (PMID 40879313).
  - [PMID 21290786](https://pubmed.ncbi.nlm.nih.gov/21290786/) Fridovich-Keil J, Bean L, He M, et al. (2011). Epimerase Deficiency Galactosemia. GeneReviews® (University of Washington, Seattle). [contrary evidence]
  - [PMID 40879313](https://pubmed.ncbi.nlm.nih.gov/40879313/) Holland SH, Carmona-Martinez R, O'Neil D, et al. (2025). Galactose treatment rescues neuromuscular junction transmission in glutamine-fructose-6-phosphate transaminase 1 (Gfpt1) deficient mice. Human molecular genetics. [contrary evidence]
  - [PMID 42387671](https://pubmed.ncbi.nlm.nih.gov/42387671/) Ohno K, Nazim M, Zhang R, et al. (2026). Review of Congenital Myasthenic Syndrome Caused by Pathogenic Variants in GFPT1. Muscle & nerve. [named in the notes only]

### Mechanism-level prior art found by the blinded literature check

- [PMID 12913004](https://pubmed.ncbi.nlm.nih.gov/12913004/) Arnold SM, Kaufman RJ (2003). The noncatalytic portion of human UDP-glucose: glycoprotein glucosyltransferase I confers UDP-glucose binding and transferase function to the catalytic domain. The Journal of biological chemistry.
  Cited for: blinded literature check: UGGT1 with calcium.
- [PMID 22868768](https://pubmed.ncbi.nlm.nih.gov/22868768/) Dorfmueller HC, Fang W, Rao FV, et al. (2012). Structural and biochemical characterization of a trapped coenzyme A adduct of Caenorhabditis elegans glucosamine-6-phosphate N-acetyltransferase 1. Acta crystallographica. Section D, Biological crystallography.
  Cited for: blinded literature check: GNPNAT1 with CoA.
- [PMID 23894607](https://pubmed.ncbi.nlm.nih.gov/23894607/) Marucci A, di Mauro L, Menzaghi C, et al. (2013). GALNT2 expression is reduced in patients with Type 2 diabetes: possible role of hyperglycemia. PloS one.
  Cited for: blinded literature check: GALNT2 with glucose.
- [PMID 25242570](https://pubmed.ncbi.nlm.nih.gov/25242570/) Cotton TR, Joseph DD, Jiao W, et al. (2014). Probing the determinants of phosphorylated sugar-substrate binding for human sialic acid synthase. Biochimica et biophysica acta.
  Cited for: blinded literature check: NANS with PEP.
- [PMID 29131453](https://pubmed.ncbi.nlm.nih.gov/29131453/) Brás NF, Fernandes PA, Ramos MJ, et al. (2018). Mechanistic Insights on Human Phosphoglucomutase Revealed by Transition Path Sampling and Molecular Dynamics Calculations. Chemistry (Weinheim an der Bergstrasse, Germany).
  Cited for: shortlist pair P44; atlas lead: PGM1 with glucose-1,6-bisphosphate; blinded literature check: PGM1 with glucose-1,6-bisphosphate.
- [PMID 30262269](https://pubmed.ncbi.nlm.nih.gov/30262269/) Wang L, Guo X, Yi J, et al. (2018). The effects of long-term low selenium diet on the expression of CHST-3, CHST-12 and UST in knee cartilage of growing rats. Journal of trace elements in medicine and biology : organ of the Society for Minerals and Trace Elements (GMS).
  Cited for: blinded literature check: CHST3 with selenium.
- [PMID 31037987](https://pubmed.ncbi.nlm.nih.gov/31037987/) Qiao Q, Bouwman FG, van Baak MA, et al. (2019). Adipocyte abundances of CES1, CRYAB, ENO1 and GANAB are modified in-vitro by glucose restriction and are associated with cellular remodelling during weight regain. Adipocyte.
  Cited for: blinded literature check: GANAB with glucose.
- [PMID 32162606](https://pubmed.ncbi.nlm.nih.gov/32162606/) Scrimieri R, Locatelli L, Cazzola R, et al. (2019). Reactive oxygen species are implicated in altering magnesium homeostasis in endothelial cells exposed to high glucose. Magnesium research.
  Cited for: blinded literature check: MAGT1 with glucose.
  Note on this paper: PubMed lists a DOI for this paper that is not registered; the link goes to the PubMed record.
- [PMID 33897873](https://pubmed.ncbi.nlm.nih.gov/33897873/) Zhang X, Yu K, Ma L, et al. (2021). Endogenous glutamate determines ferroptosis sensitivity via ADCY10-dependent YAP suppression in lung adenocarcinoma. Theranostics.
  Cited for: blinded literature check: GFPT1 with glutamate.
- [PMID 36824040](https://pubmed.ncbi.nlm.nih.gov/36824040/) Hassan N, Gregson CL, Tang H, et al. (2023). Rare and Common Variants in GALNT3 May Affect Bone Mass Independently of Phosphate Metabolism. Journal of bone and mineral research : the official journal of the American Society for Bone and Mineral Research.
  Cited for: blinded literature check: GALNT3 with manganese.
- [PMID 38063077](https://pubmed.ncbi.nlm.nih.gov/38063077/) Zhang Z, Hu H, Luo Q, et al. (2024). Dihydroxyacetone phosphate accumulation leads to podocyte pyroptosis in diabetic kidney disease. Journal of cellular and molecular medicine.
  Cited for: blinded literature check: ALDOB with DHAP.
- [PMID 40836090](https://pubmed.ncbi.nlm.nih.gov/40836090/) Jacobs J, Lyubenova H, Potelle S, et al. (2025). A missing enzyme-rescue metabolite as cause of a rare skeletal dysplasia. Nature.
  Cited for: blinded literature check: TGDS with NAD+.
- [PMID 41363755](https://pubmed.ncbi.nlm.nih.gov/41363755/) Zhou Y, Song N, Hu H, et al. (2025). Discovery of a Novel Target Inhibitor Theaflavin against UDP-Glucose Pyrophosphorylase 2 and Its Role in Attenuating the Malignant Phenotype of Liver Cancer Cells via Perturbation of Glucose Metabolism. Journal of agricultural and food chemistry.
  Cited for: blinded literature check: UGP2 with glucose-1-phosphate.
- [PMID 41651821](https://pubmed.ncbi.nlm.nih.gov/41651821/) Sun H, Zhang M, Shi Y, et al. (2026). Molecular basis of collagen galactosylation by GLT25D1. Nature communications.
  Cited for: blinded literature check: COLGALT1 with UDP-galactose.
- [PMID 42119765](https://pubmed.ncbi.nlm.nih.gov/42119765/) Bakadlag R, Li S, Guilbert C, et al. (2026). CRISPR screen uncovers SLC26A2 as a modulator of tungsten toxicity in endochondral ossification. Environmental research.
  Cited for: blinded literature check: SLC26A2 with sulfate.
- [doi:10.1093/jas/skz258.659](https://pmc.ncbi.nlm.nih.gov/articles/PMC6898207/) Zhang J, Tang C, Zhang K (2019). PSIV-B-35 Late-Breaking: Integrating target metabolomic and global proteomic analyses reveals a selenium shift energy metabolism by regulating the redox state in skeletal muscle of pigs. Journal of Animal Science.
  Cited for: blinded literature check: PGM1 with selenium.

### Sources of the bench validation plan

- [PMID 8617881](https://pubmed.ncbi.nlm.nih.gov/8617881/) Panneerselvam K, Freeze HH (1996). Mannose corrects altered N-glycosylation in carbohydrate-deficient glycoprotein syndrome fibroblasts. The Journal of clinical investigation.
  Cited for: validation plan source S26.
- [PMID 9525984](https://pubmed.ncbi.nlm.nih.gov/9525984/) Niehues R, Hasilik M, Alton G, et al. (1998). Carbohydrate-deficient glycoprotein syndrome type Ib. Phosphomannose isomerase deficiency and mannose therapy. The Journal of clinical investigation.
  Cited for: validation plan source S32.
- [PMID 10929009](https://pubmed.ncbi.nlm.nih.gov/10929009/) Rush JS, Panneerselvam K, Waechter CJ, et al. (2000). Mannose supplementation corrects GDP-mannose deficiency in cultured fibroblasts from some patients with Congenital Disorders of Glycosylation (CDG). Glycobiology.
  Cited for: validation plan source S27.
- [PMID 11192870](https://pubmed.ncbi.nlm.nih.gov/11192870/) Marzolini C, Telenti A, Decosterd LA, et al. (2001). Efavirenz plasma levels can predict treatment failure and central nervous system side effects in HIV-1-infected patients. AIDS (London, England).
  Cited for: validation plan source S23.
- [PMID 11741891](https://pubmed.ncbi.nlm.nih.gov/11741891/) Ton VK, Mandal D, Vahadji C, et al. (2002). Functional expression in yeast of the human secretory pathway Ca(2+), Mn(2+)-ATPase defective in Hailey-Hailey disease. The Journal of biological chemistry.
  Cited for: validation plan source S44.
- [PMID 16339137](https://pubmed.ncbi.nlm.nih.gov/16339137/) DeRossi C, Bode L, Eklund EA, et al. (2006). Ablation of mouse phosphomannose isomerase (Mpi) causes mannose 6-phosphate accumulation, toxicity, and embryonic lethality. The Journal of biological chemistry.
  Cited for: validation plan source S29.
- [PMID 17384901](https://pubmed.ncbi.nlm.nih.gov/17384901/) Li J, Huang S, Chen J, et al. (2007). Identification and characterization of human uracil phosphoribosyltransferase (UPRTase). Journal of human genetics.
  Cited for: validation plan source S05.
- [PMID 19157945](https://pubmed.ncbi.nlm.nih.gov/19157945/) Higashidani A, Bode L, Nishikawa A, et al. (2009). Exogenous mannose does not raise steady state mannose-6-phosphate pools of normal or N-glycosylation-deficient human fibroblasts. Molecular genetics and metabolism.
  Cited for: validation plan source S28.
- [PMID 20130081](https://pubmed.ncbi.nlm.nih.gov/20130081/) Mukhopadhyay S, Bachert C, Smith DR, et al. (2010). Manganese-induced trafficking and turnover of the cis-Golgi glycoprotein GPP130. Molecular biology of the cell.
  Cited for: validation plan source S18.
- [PMID 20649602](https://pubmed.ncbi.nlm.nih.gov/20649602/) Apostolova N, Gomez-Sucerquia LJ, Moran A, et al. (2010). Enhanced oxidative stress and increased mitochondrial mass during efavirenz-induced apoptosis in human hepatic cells. British journal of pharmacology.
  Cited for: validation plan source S25.
- [PMID 21553393](https://pubmed.ncbi.nlm.nih.gov/21553393/) Kwakye GF, Li D, Kabobel OA, et al. (2011). Cellular fura-2 manganese extraction assay (CFMEA). Current protocols in toxicology.
  Cited for: validation plan source S20.
- [PMID 21949237](https://pubmed.ncbi.nlm.nih.gov/21949237/) Sharma V, Ichikawa M, He P, et al. (2011). Phosphomannose isomerase inhibitors improve N-glycosylation in selected phosphomannomutase-deficient fibroblasts. The Journal of biological chemistry.
  Cited for: validation plan source S56.
  Note on this paper: Has an erratum (J Biol Chem 2011;286(50):43588).
- [PMID 24499211](https://pubmed.ncbi.nlm.nih.gov/24499211/) Tegtmeyer LC, Rust S, van Scherpenzeel M, et al. (2014). Multiple phenotypes in phosphoglucomutase 1 deficiency. The New England journal of medicine.
  Cited for: validation plan source S33.
- [PMID 26501342](https://pubmed.ncbi.nlm.nih.gov/26501342/) Chen Q, Müller JS, Pang PC, et al. (2015). Global N-linked Glycosylation is Not Significantly Impaired in Myoblasts in Congenital Myasthenic Syndromes Caused by Defective Glutamine-Fructose-6-Phosphate Transaminase 1 (GFPT1). Biomolecules.
  Cited for: shortlist pair P06; validation plan source S11.
- [PMID 26637979](https://pubmed.ncbi.nlm.nih.gov/26637979/) Park JH, Hogrebe M, Grüneberg M, et al. (2015). SLC39A8 Deficiency: A Disorder of Manganese Transport and Glycosylation. American journal of human genetics.
  Cited for: validation plan source S38.
- [PMID 27008884](https://pubmed.ncbi.nlm.nih.gov/27008884/) Potelle S, Morelle W, Dulary E, et al. (2016). Glycosylation abnormalities in Gdt1p/TMEM165 deficient cells result from a defect in Golgi manganese homeostasis. Human molecular genetics.
  Cited for: shortlist pair P35; validation plan source S17; atlas lead: TMEM165 with manganese.
- [PMID 27231142](https://pubmed.ncbi.nlm.nih.gov/27231142/) Tuschl K, Meyer E, Valdivia LE, et al. (2016). Mutations in SLC39A14 disrupt manganese homeostasis and cause childhood-onset parkinsonism-dystonia. Nature communications.
  Cited for: validation plan source S41.
- [PMID 28007989](https://pubmed.ncbi.nlm.nih.gov/28007989/) Koch J, Mayr JA, Alhaddad B, et al. (2017). CAD mutations and uridine-responsive epileptic encephalopathy. Brain : a journal of neurology.
  Cited for: truth set entry B08; shortlist pair P03; validation plan source S02.
- [PMID 28270545](https://pubmed.ncbi.nlm.nih.gov/28270545/) Potelle S, Dulary E, Climer L, et al. (2017). Manganese-induced turnover of TMEM165. The Biochemical journal.
  Cited for: shortlist pair P35; validation plan source S16; atlas lead: TMEM165 with manganese.
- [PMID 28617415](https://pubmed.ncbi.nlm.nih.gov/28617415/) Wong SY, Gadomski T, van Scherpenzeel M, et al. (2017). Oral D-galactose supplementation in PGM1-CDG. Genetics in medicine : official journal of the American College of Medical Genetics.
  Cited for: validation plan source S34.
- [PMID 28749473](https://pubmed.ncbi.nlm.nih.gov/28749473/) Park JH, Hogrebe M, Fobker M, et al. (2018). SLC39A8 deficiency: biochemical correction and major clinical improvement by manganese therapy. Genetics in medicine : official journal of the American College of Medical Genetics.
  Cited for: shortlist pair P34; shortlist pair P38; shortlist pair P39; shortlist pair P40; shortlist pair P41; shortlist pair P42; validation plan source S39; atlas lead: B4GALT1 with manganese; atlas lead: B4GALT7 with manganese; atlas lead: GALNT2 with manganese; atlas lead: LARGE1 with manganese; atlas lead: MGAT2 with manganese; atlas lead: SLC39A8 with manganese.
- [PMID 28770436](https://pubmed.ncbi.nlm.nih.gov/28770436/) Ciavatta VT, Bichler EK, Speigel IA, et al. (2017). In vitro and Ex vivo Neurotoxic Effects of Efavirenz are Greater than Those of Other Common Antiretrovirals. Neurochemical research.
  Cited for: validation plan source S24.
- [PMID 28935103](https://pubmed.ncbi.nlm.nih.gov/28935103/) Rejzek M, Hill L, Hems ES, et al. (2017). Profiling of Sugar Nucleotides. Methods in enzymology.
  Cited for: validation plan source S54.
- [PMID 30913278](https://pubmed.ncbi.nlm.nih.gov/30913278/) Lee SU, Li CF, Mortales CL, et al. (2019). Increasing cell permeability of N-acetylglucosamine via 6-acetylation enhances capacity to suppress T-helper 1 (TH1)/TH17 responses and autoimmunity. PloS one.
  Cited for: validation plan source S07.
- [PMID 31415112](https://pubmed.ncbi.nlm.nih.gov/31415112/) Vicogne D, Houdou M, Garat A, et al. (2020). Fetal bovine serum impacts the observed N-glycosylation defects in TMEM165 KO HEK cells. Journal of inherited metabolic disease.
  Cited for: shortlist pair P35; validation plan source S15; atlas lead: TMEM165 with manganese.
- [PMID 31527311](https://pubmed.ncbi.nlm.nih.gov/31527311/) Mercadante CJ, Prajapati M, Conboy HL, et al. (2019). Manganese transporter Slc30a10 controls physiological manganese excretion and toxicity. The Journal of clinical investigation.
  Cited for: validation plan source S42.
- [PMID 31640729](https://pubmed.ncbi.nlm.nih.gov/31640729/) Grünert SC, Marquardt T, Lausch E, et al. (2019). Unsuccessful intravenous D-mannose treatment in PMM2-CDG. Orphanet journal of rare diseases.
  Cited for: validation plan source S30.
- [PMID 31652305](https://pubmed.ncbi.nlm.nih.gov/31652305/) Lebredonchel E, Houdou M, Hoffmann HH, et al. (2019). Investigating the functional link between TMEM165 and SPCA1. The Biochemical journal.
  Cited for: shortlist pair P35; validation plan source S43; atlas lead: TMEM165 with manganese.
- [PMID 32047113](https://pubmed.ncbi.nlm.nih.gov/32047113/) Horning KJ, Joshi P, Nitin R, et al. (2020). Identification of a selective manganese ionophore that enables nonlethal quantification of cellular manganese. The Journal of biological chemistry.
  Cited for: validation plan source S19.
- [PMID 32103184](https://pubmed.ncbi.nlm.nih.gov/32103184/) Witters P, Tahata S, Barone R, et al. (2020). Clinical and biochemical improvement with galactose supplementation in SLC35A2-CDG. Genetics in medicine : official journal of the American College of Medical Genetics.
  Cited for: truth set entry B03; shortlist pair P36; validation plan source S35; atlas lead: SLC35A2 with galactose; slide slc-constitutional.
- [PMID 32461667](https://pubmed.ncbi.nlm.nih.gov/32461667/) Del Caño-Ochoa F, Ng BG, Abedalthagafi M, et al. (2020). Cell-based analysis of CAD variants identifies individuals likely to benefit from uridine therapy. Genetics in medicine : official journal of the American College of Medical Genetics.
  Cited for: shortlist pair P03; validation plan source S01.
- [PMID 32591345](https://pubmed.ncbi.nlm.nih.gov/32591345/) Ain NU, Baroncelli M, Costantini A, et al. (2021). Novel form of rhizomelic skeletal dysplasia associated with a homozygous variant in GNPNAT1. Journal of medical genetics.
  Cited for: shortlist pair P10; shortlist pair P11; validation plan source S50.
- [PMID 32820246](https://pubmed.ncbi.nlm.nih.gov/32820246/) Rymen D, Lindhout M, Spanou M, et al. (2020). Expanding the clinical and genetic spectrum of CAD deficiency: an epileptic encephalopathy treatable with uridine supplementation. Genetics in medicine : official journal of the American College of Medical Genetics.
  Cited for: shortlist pair P03; validation plan source S03; atlas lead: CAD with uridine.
- [PMID 32962735](https://pubmed.ncbi.nlm.nih.gov/32962735/) Taday R, Grüneberg M, DuChesne I, et al. (2020). Dietary mannose supplementation in phosphomannomutase 2 deficiency (PMM2-CDG). Orphanet journal of rare diseases.
  Cited for: validation plan source S31.
- [PMID 34768831](https://pubmed.ncbi.nlm.nih.gov/34768831/) Liang ZL, Tan HW, Wu JY, et al. (2021). The Impact of ZIP8 Disease-Associated Variants G38R, C113S, G204C, and S335T on Selenium and Cadmium Accumulations: The First Characterization. International journal of molecular sciences.
  Cited for: validation plan source S21.
- [PMID 35427807](https://pubmed.ncbi.nlm.nih.gov/35427807/) Sabbagh Q, Alkar F, Patte K, et al. (2022). A second individual with rhizomelic spondyloepimetaphyseal dysplasia and homozygous variant in GNPNAT1. European journal of medical genetics.
  Cited for: shortlist pair P10; shortlist pair P11; validation plan source S52.
- [PMID 35693943](https://pubmed.ncbi.nlm.nih.gov/35693943/) Durin Z, Houdou M, Morelle W, et al. (2022). Differential Effects of D-Galactose Supplementation on Golgi Glycosylation Defects in TMEM165 Deficiency. Frontiers in cell and developmental biology.
  Cited for: truth set entry B07; shortlist pair P35; validation plan source S14; atlas lead: TMEM165 with manganese.
- [PMID 35772493](https://pubmed.ncbi.nlm.nih.gov/35772493/) Skurska E, Szulc B, Maszczak-Seneczko D, et al. (2022). Incorporation of fucose into glycans independent of the GDP-fucose transporter SLC35C1 preferentially utilizes salvaged over de novo GDP-fucose. The Journal of biological chemistry.
  Cited for: shortlist pair P37; validation plan source S36; atlas lead: SLC35C1 with α-L-fucose.
- [PMID 36097642](https://pubmed.ncbi.nlm.nih.gov/36097642/) Elhossini RM, Ahmed HA, Otaify G, et al. (2022). A novel variant in GNPNAT1 gene causing a spondylo-epi-metaphyseal dysplasia resembling PGM3-Desbuquois like dysplasia. American journal of medical genetics. Part A.
  Cited for: shortlist pair P10; shortlist pair P11; validation plan source S51.
- [PMID 36283272](https://pubmed.ncbi.nlm.nih.gov/36283272/) Zhou L, Xu H, Wu Y, et al. (2022). Generation of a human iPSC line BCHNCi001-A from a patient with uridine-responsive epileptic encephalopathy carrying biallelic CAD mutations. Stem cell research.
  Cited for: shortlist pair P03; validation plan source S53; atlas lead: CAD with uridine.
- [PMID 36456551](https://pubmed.ncbi.nlm.nih.gov/36456551/) Werlen G, Li ML, Tottone L, et al. (2022). Dietary glucosamine overcomes the defects in αβ-T cell ontogeny caused by the loss of de novo hexosamine biosynthesis. Nature communications.
  Cited for: shortlist pair P06; validation plan source S06.
- [PMID 37162335](https://pubmed.ncbi.nlm.nih.gov/37162335/) Yang P, Yuan Y, Sun Y, et al. (2023). The Host Protein CAD Regulates the Replication of FMDV through the Function of Pyrimidines' De Novo Synthesis. Journal of virology.
  Cited for: shortlist pair P02; validation plan source S04; atlas lead: CAD with uracil.
- [PMID 37257447](https://pubmed.ncbi.nlm.nih.gov/37257447/) Radenkovic S, Ligezka AN, Mokashi SS, et al. (2023). Tracer metabolomics reveals the role of aldose reductase in glycosylation. Cell reports. Medicine.
  Cited for: truth set entry C12; validation plan source S55.
- [PMID 37340906](https://pubmed.ncbi.nlm.nih.gov/37340906/) den Hollander B, Brands MM, de Boer L, et al. (2023). Oral sialic acid supplementation in NANS-CDG: Results of a single center, open-label, observational pilot study. Journal of inherited metabolic disease.
  Cited for: shortlist pair P08; validation plan source S48.
- [PMID 38224318](https://pubmed.ncbi.nlm.nih.gov/38224318/) Neu CT, Weilepp L, Bork K, et al. (2024). GNE deficiency impairs Myogenesis in C2C12 cells and cannot be rescued by ManNAc supplementation. Glycobiology.
  Cited for: validation plan source S47.
- [PMID 38843991](https://pubmed.ncbi.nlm.nih.gov/38843991/) Skurska E, Szulc B, Kreczko K, et al. (2024). Mutations in the SLC35C1 gene, contributing to significant differences in fucosylation patterns, may underlie the diverse phenotypic manifestations observed in leukocyte adhesion deficiency type II patients. The international journal of biochemistry & cell biology.
  Cited for: shortlist pair P37; validation plan source S37; atlas lead: SLC35C1 with α-L-fucose.
- [PMID 38900808](https://pubmed.ncbi.nlm.nih.gov/38900808/) Alberione MP, González-Ruiz V, von Rohr O, et al. (2024). N-acetylglucosamine supplementation fails to bypass the critical acetylation of glucosamine-6-phosphate required for Toxoplasma gondii replication and invasion. PLoS pathogens.
  Cited for: shortlist pair P07; shortlist pair P10; validation plan source S09; atlas lead: GNPNAT1 with N-acetylglucosamine; note on the paper PPR789668.
- [PMID 40082985](https://pubmed.ncbi.nlm.nih.gov/40082985/) Qin Q, Wei P, Usman S, et al. (2025). Gfa1 (glutamine fructose-6-phosphate aminotransferase) is essential for Aspergillus fumigatus growth and virulence. BMC biology.
  Cited for: shortlist pair P06; shortlist pair P07; validation plan source S08; atlas lead: GFPT1 with N-acetylglucosamine.
- [PMID 40576648](https://pubmed.ncbi.nlm.nih.gov/40576648/) Jáñez Pedrayes A, De Craemer S, Idkowiak J, et al. (2025). Glycosphingolipid synthesis is impaired in SLC35A2-CDG and improves with galactose supplementation. Cellular and molecular life sciences : CMLS.
  Cited for: shortlist pair P36; validation plan source S12; atlas lead: SLC35A2 with galactose; slide slc-models.
- [PMID 40879313](https://pubmed.ncbi.nlm.nih.gov/40879313/) Holland SH, Carmona-Martinez R, O'Neil D, et al. (2025). Galactose treatment rescues neuromuscular junction transmission in glutamine-fructose-6-phosphate transaminase 1 (Gfpt1) deficient mice. Human molecular genetics.
  Cited for: shortlist pair P04; shortlist pair P06; shortlist pair P07; shortlist pair P45; validation plan source S10.
- [PMID 41018607](https://pubmed.ncbi.nlm.nih.gov/41018607/) Driesen K, De Craemer S, Morava E, et al. (2025). Resolving Hexose-Phosphates by LC-MS Leads to New Insights in PGM1-CDG Pathophysiology. ACS omega.
  Cited for: validation plan source S13.
- [PMID 41178719](https://pubmed.ncbi.nlm.nih.gov/41178719/) Damm-Ganamet KL, Moon C, Wickenden AD, et al. (2025). Allosteric modulation of the solute carrier transporter SLC39A8 potentiates manganese and cadmium uptake. The Journal of clinical investigation.
  Cited for: shortlist pair P29; validation plan source S22.
- [PMID 41630898](https://pubmed.ncbi.nlm.nih.gov/41630898/) Huizing M, Ganguli A, Bolaños J, et al. (2026). Phase 1 Study of Oral N-Acetylmannosamine in Primary Podocytopathies. Kidney international reports.
  Cited for: validation plan source S49.
- [PMID 42149948](https://pubmed.ncbi.nlm.nih.gov/42149948/) Huang S, Harmsen I, Rahm M, et al. (2026). Cellular homeostasis of N-acetylneuraminic acid and non-canonical sialic acids is mediated by human N-acetylneuraminate lyase. Glycobiology.
  Cited for: validation plan source S46.
- [PMID 42563869](https://pubmed.ncbi.nlm.nih.gov/42563869/) Gospe SM Jr (2025). Manganese Neurotoxicity and Familial Disorders of Manganese Transport. Annals of the Child Neurology Society.
  Cited for: shortlist pair P34; shortlist pair P35; shortlist pair P38; shortlist pair P39; shortlist pair P40; shortlist pair P41; shortlist pair P42; validation plan source S40; atlas lead: B4GALT1 with manganese; atlas lead: B4GALT7 with manganese; atlas lead: GALNT2 with manganese; atlas lead: LARGE1 with manganese; atlas lead: MGAT2 with manganese; atlas lead: SLC39A8 with manganese; atlas lead: TMEM165 with manganese.
- [PMID 43016729](https://pubmed.ncbi.nlm.nih.gov/43016729/) Yu C, Yao X, Tian Z, et al. (2026). Transition metal ions and their oxide nanoparticles differentially regulate CHO cell growth, metabolism, and N-glycosylation. Frontiers in bioengineering and biotechnology.
  Cited for: shortlist pair P38; validation plan source S45; atlas lead: B4GALT1 with manganese.

### Sources of the 33-row CDG truth set

- [PMID 16767100](https://pubmed.ncbi.nlm.nih.gov/16767100/) Almeida AM, Murakami Y, Layton DM, et al. (2006). Hypomorphic promoter mutation in PIGM causes inherited glycosylphosphatidylinositol deficiency. Nature medicine.
  Cited for: truth set entry C02.
- [PMID 17442906](https://pubmed.ncbi.nlm.nih.gov/17442906/) Almeida AM, Murakami Y, Baker A, et al. (2007). Targeted therapy for inherited GPI deficiency. The New England journal of medicine.
  Cited for: truth set entry C02; shortlist pair P19.
- [PMID 26870666](https://pubmed.ncbi.nlm.nih.gov/26870666/) Evangelista T, Hanna M, Lochmüller H (2015). Congenital Myasthenic Syndromes with Predominant Limb Girdle Weakness. Journal of neuromuscular diseases.
  Cited for: truth set entry C15; truth set entry C16.
- [PMID 27147698](https://pubmed.ncbi.nlm.nih.gov/27147698/) Rodríguez Cruz PM, Belaya K, Basiri K, et al. (2016). Clinical features of the myasthenic syndrome arising from mutations in GMPPB. Journal of neurology, neurosurgery, and psychiatry.
  Cited for: truth set entry C15; truth set entry C16.
- [PMID 28007989](https://pubmed.ncbi.nlm.nih.gov/28007989/) Koch J, Mayr JA, Alhaddad B, et al. (2017). CAD mutations and uridine-responsive epileptic encephalopathy. Brain : a journal of neurology.
  Cited for: truth set entry B08; shortlist pair P03; validation plan source S02.
- [PMID 30873657](https://pubmed.ncbi.nlm.nih.gov/30873657/) Martínez-Monseny AF, Bolasell M, Callejón-Póo L, et al. (2019). AZATAX: Acetazolamide safety and efficacy in cerebellar syndrome in PMM2 congenital disorder of glycosylation (PMM2-CDG). Annals of neurology.
  Cited for: truth set entry C13.
- [PMID 31636082](https://pubmed.ncbi.nlm.nih.gov/31636082/) Iyer S, Sam FS, DiPrimio N, et al. (2019). Repurposing the aldose reductase inhibitor and diabetic neuropathy drug epalrestat for the congenital disorder of glycosylation PMM2-CDG. Disease models & mechanisms.
  Cited for: truth set entry C12; shortlist pair P44.
- [PMID 32103184](https://pubmed.ncbi.nlm.nih.gov/32103184/) Witters P, Tahata S, Barone R, et al. (2020). Clinical and biochemical improvement with galactose supplementation in SLC35A2-CDG. Genetics in medicine : official journal of the American College of Medical Genetics.
  Cited for: truth set entry B03; shortlist pair P36; validation plan source S35; atlas lead: SLC35A2 with galactose; slide slc-constitutional.
- [PMID 32266963](https://pubmed.ncbi.nlm.nih.gov/32266963/) Čechová A, Altassan R, Borgel D, et al. (2020). Consensus guideline for the diagnosis and management of mannose phosphate isomerase-congenital disorder of glycosylation. Journal of inherited metabolic disease.
  Cited for: truth set entry B01.
- [PMID 32294159](https://pubmed.ncbi.nlm.nih.gov/32294159/) Wortmann SB, Van Hove JLK, Derks TGJ, et al. (2020). Treating neutropenia and neutrophil dysfunction in glycogen storage disease type Ib with an SGLT2 inhibitor. Blood.
  Cited for: truth set entry C01.
- [PMID 33731878](https://pubmed.ncbi.nlm.nih.gov/33731878/) Yu SH, Wang T, Wiggins K, et al. (2021). Lysosomal cholesterol accumulation contributes to the movement phenotypes associated with NUS1 haploinsufficiency. Genetics in medicine : official journal of the American College of Medical Genetics.
  Cited for: truth set entry C10.
- [PMID 34389986](https://pubmed.ncbi.nlm.nih.gov/34389986/) Hüllen A, Falkenstein K, Weigel C, et al. (2021). Congenital disorders of glycosylation with defective fucosylation. Journal of inherited metabolic disease.
  Cited for: truth set entry B04; shortlist pair P09; atlas lead: GFUS with α-L-fucose.
- [PMID 34468083](https://pubmed.ncbi.nlm.nih.gov/34468083/) Feichtinger RG, Hüllen A, Koller A, et al. (2021). A spoonful of L-fucose-an efficient therapy for GFUS-CDG, a new glycosylation disorder. EMBO molecular medicine.
  Cited for: truth set entry B05; shortlist pair P09; atlas lead: GFUS with α-L-fucose.
- [PMID 34567084](https://pubmed.ncbi.nlm.nih.gov/34567084/) Park JH, Marquardt T (2021). Treatment Options in Congenital Disorders of Glycosylation. Frontiers in genetics.
  Cited for: truth set entry B01; truth set entry B02; truth set entry B03; truth set entry B04; truth set entry B06; truth set entry B08.
- [PMID 35503103](https://pubmed.ncbi.nlm.nih.gov/35503103/) Grünert SC, Derks TGJ, Adrian K, et al. (2022). Efficacy and safety of empagliflozin in glycogen storage disease type Ib: Data from an international questionnaire. Genetics in medicine : official journal of the American College of Medical Genetics.
  Cited for: truth set entry C01.
- [PMID 35506446](https://pubmed.ncbi.nlm.nih.gov/35506446/) Boulanger C, Stephenne X, Diederich J, et al. (2022). Successful use of empagliflozin to treat neutropenia in two G6PC3-deficient children: Impact of a mutation in SGLT5. Journal of inherited metabolic disease.
  Cited for: truth set entry C01.
- [PMID 35562242](https://pubmed.ncbi.nlm.nih.gov/35562242/) Boyer SW, Johnsen C, Morava E (2022). Nutrition interventions in congenital disorders of glycosylation. Trends in molecular medicine.
  Cited for: truth set entry B02; truth set entry B06.
- [PMID 35653343](https://pubmed.ncbi.nlm.nih.gov/35653343/) Hope KA, Berman AR, Peterson RT, et al. (2022). An in vivo drug repurposing screen and transcriptional analyses reveals the serotonin pathway and GSK3 as major therapeutic targets for NGLY1 deficiency. PLoS genetics.
  Cited for: truth set entry C06; truth set entry C07.
- [PMID 35693943](https://pubmed.ncbi.nlm.nih.gov/35693943/) Durin Z, Houdou M, Morelle W, et al. (2022). Differential Effects of D-Galactose Supplementation on Golgi Glycosylation Defects in TMEM165 Deficiency. Frontiers in cell and developmental biology.
  Cited for: truth set entry B07; shortlist pair P35; validation plan source S14; atlas lead: TMEM165 with manganese.
- [PMID 37238286](https://pubmed.ncbi.nlm.nih.gov/37238286/) Veiga-da-Cunha M, Wortmann SB, Grünert SC, et al. (2023). Treatment of the Neutropenia Associated with GSD1b and G6PC3 Deficiency with SGLT2 Inhibitors. Diagnostics (Basel, Switzerland).
  Cited for: truth set entry C01.
- [PMID 37257447](https://pubmed.ncbi.nlm.nih.gov/37257447/) Radenkovic S, Ligezka AN, Mokashi SS, et al. (2023). Tracer metabolomics reveals the role of aldose reductase in glycosylation. Cell reports. Medicine.
  Cited for: truth set entry C12; validation plan source S55.
- [PMID 38013006](https://pubmed.ncbi.nlm.nih.gov/38013006/) Durin Z, Raynor A, Fenaille F, et al. (2024). Efficacy of oral manganese and D-galactose therapy in a patient bearing a novel TMEM165 variant. Translational research : the journal of laboratory and clinical medicine.
  Cited for: truth set entry B07; shortlist pair P35; atlas lead: TMEM165 with manganese.
- [PMID 38277989](https://pubmed.ncbi.nlm.nih.gov/38277989/) Grünert SC, Derks TGJ, Mundy H, et al. (2024). Treatment recommendations for glycogen storage disease type IB- associated neutropenia and neutrophil dysfunction with empagliflozin: Consensus from an international workshop. Molecular genetics and metabolism.
  Cited for: truth set entry C01.
- [PMID 38821050](https://pubmed.ncbi.nlm.nih.gov/38821050/) Wilson MP, Kentache T, Althoff CR, et al. (2024). A pseudoautosomal glycosylation disorder prompts the revision of dolichol biosynthesis. Cell.
  Cited for: truth set entry C04.
  Note on this paper: Has an erratum (PMID 38870945, Cell 2024).
- [PMID 39466823](https://pubmed.ncbi.nlm.nih.gov/39466823/) Dalton HM, Young NJ, Berman AR, et al. (2024). A drug repurposing screen reveals dopamine signaling as a critical pathway underlying potential therapeutics for the rare disease DPAGT1-CDG. PLoS genetics.
  Cited for: truth set entry C05.
- [PMID 39557394](https://pubmed.ncbi.nlm.nih.gov/39557394/) Tsaknakis G, Boutakoglou E, Mavroudi I, et al. (2025). Successful repurposing of empagliflozin to treat neutropenia in a severe congenital neutropenia patient with G6PC3 mutations. Metabolism: clinical and experimental.
  Cited for: truth set entry C01.
- [PMID 40003936](https://pubmed.ncbi.nlm.nih.gov/40003936/) Best HL, Cook SR, Waller-Evans H, et al. (2025). Niemann-Pick C-like Endolysosomal Dysfunction in DHDDS Patient Cells, a Congenital Disorder of Glycosylation, Can Be Treated with Miglustat. International journal of molecular sciences.
  Cited for: truth set entry C03; shortlist pair P16.
- [PMID 40833945](https://pubmed.ncbi.nlm.nih.gov/40833945/) Wu B, Lu PJ, Drains M, et al. (2025). Ribitol treatment rescues dystroglycanopathy mice with common L276I mutation. PloS one.
  Cited for: truth set entry B09.
- [PMID 41089670](https://pubmed.ncbi.nlm.nih.gov/41089670/) Jalazo ER, Weisenfeld LA, Ligezka A, et al. (2025). Treatment of Single Patient With PMM2-Congenital Disorder of Glycosylation With Govorestat (AT-007), an Aldose Reductase Inhibitor. JIMD reports.
  Cited for: truth set entry C11.
- [PMID 41188357](https://pubmed.ncbi.nlm.nih.gov/41188357/) Sangiorgi L, Conrad EU, Shih F, et al. (2025). Palovarotene for patients with multiple hereditary exostosis: results of MO-Ped, a terminated, randomized, placebo-controlled, double-blind phase 2 trial. Scientific reports.
  Cited for: truth set entry C14.
- [PMID 41382066](https://pubmed.ncbi.nlm.nih.gov/41382066/) Takhman M, Shihab R, Hattab M, et al. (2025). Salbutamol in Congenital Myasthenic Syndrome: A Systematic Review. BMC neurology.
  Cited for: truth set entry C16.
- [PMID 42387671](https://pubmed.ncbi.nlm.nih.gov/42387671/) Ohno K, Nazim M, Zhang R, et al. (2026). Review of Congenital Myasthenic Syndrome Caused by Pathogenic Variants in GFPT1. Muscle & nerve.
  Cited for: truth set entry C15; shortlist pair P06; shortlist pair P45.
- [PMID 42530151](https://pubmed.ncbi.nlm.nih.gov/42530151/) Gretler DD, Hutchaleelaha A, Sinha U, et al. (2026). Safety, Tolerability, Pharmacokinetics, Food Effect of Ribitol, and Its Effect on QTcF in Healthy Adults: First-in-Human, Randomized, Double-Blind (Sponsor Unblinded), Placebo-Controlled Studies. Clinical pharmacology in drug development.
  Cited for: truth set entry B09.
- [PMID 42672098](https://pubmed.ncbi.nlm.nih.gov/42672098/) Aziz MC, Wilson J, Chow CY (2026). A drug repurposing screen reveals dopamine signaling as a candidate therapeutic pathway for PIGA-CDG. PLoS genetics.
  Cited for: truth set entry C09.
- [PMID 42839006](https://pubmed.ncbi.nlm.nih.gov/42839006/) Daghar H, Byeon SK, Maios C, et al. (2026). Repurposing the HMG-CoA reductase inhibitor atorvastatin for SRD5A3-congenital disorder of glycosylation. Communications medicine.
  Cited for: truth set entry C04.
- [NCT03442985](https://clinicaltrials.gov/study/NCT03442985) Clementia Pharmaceuticals Inc. (2018). An Efficacy and Safety Study of Palovarotene for the Treatment of MO. ClinicalTrials.gov.
  Cited for: truth set entry C14.
- [NCT03471143](https://clinicaltrials.gov/study/NCT03471143) Washington University School of Medicine (2019). Study of IV VTS-270 for Infantile Liver Disease Associated With Niemann-Pick Disease, Type C. ClinicalTrials.gov.
  Cited for: truth set entry C10.
- [NCT03643562](https://clinicaltrials.gov/study/NCT03643562) Mandos LLC (2018). Niemann-Pick Type C Treatment With Adrabetadex for Symptoms of Brain and Nervous System. ClinicalTrials.gov.
  Cited for: truth set entry C10.
- [NCT04679389](https://clinicaltrials.gov/study/NCT04679389) Mayo Clinic (2021). Acetazolamide Efficacy in Ataxia in PMM2-CDG. ClinicalTrials.gov.
  Cited for: truth set entry C13; slide negatives.
- [NCT04925960](https://clinicaltrials.gov/study/NCT04925960) Maggie's Pearl, LLC (2022). Oral Epalrestat Therapy in Pediatric Subjects With PMM2-CDG. ClinicalTrials.gov.
  Cited for: truth set entry C11; truth set entry C12; slide negatives.
- [NCT04958642](https://clinicaltrials.gov/study/NCT04958642) Mandos LLC (2015). Adrabetadex to Treat Niemann-Pick Type C1 (NPC1) Disease. ClinicalTrials.gov.
  Cited for: truth set entry C10.
- [NCT05027802](https://clinicaltrials.gov/study/NCT05027802) Ipsen (2022). A Rollover Study to Further Evaluate the Safety and Efficacy of Palovarotene Capsules in Male and Female Participants Aged ≥14 Years With Fibrodysplasia Ossificans Progressiva (FOP) Who Have Completed the Relevant Parent Studies. ClinicalTrials.gov.
  Cited for: truth set entry C14.

### SLC35A2 review

- [PMID 25778940](https://pubmed.ncbi.nlm.nih.gov/25778940/) Dörre K, Olczak M, Wada Y, et al. (2015). A new case of UDP-galactose transporter deficiency (SLC35A2-CDG): molecular basis, clinical phenotype, and therapeutic approach. Journal of inherited metabolic disease.
  Cited for: slide slc-constitutional.
- [PMID 30817854](https://pubmed.ncbi.nlm.nih.gov/30817854/) Ng BG, Sosicka P, Agadi S, et al. (2019). SLC35A2-CDG: Functional characterization, expanded molecular, clinical, and biochemical phenotypes of 30 unreported Individuals. Human mutation.
  Cited for: slide slc-models.
- [PMID 32103184](https://pubmed.ncbi.nlm.nih.gov/32103184/) Witters P, Tahata S, Barone R, et al. (2020). Clinical and biochemical improvement with galactose supplementation in SLC35A2-CDG. Genetics in medicine : official journal of the American College of Medical Genetics.
  Cited for: truth set entry B03; shortlist pair P36; validation plan source S35; atlas lead: SLC35A2 with galactose; slide slc-constitutional.
- [PMID 36307217](https://pubmed.ncbi.nlm.nih.gov/36307217/) Barba C, Blumcke I, Winawer MR, et al. (2023). Clinical Features, Neuropathology, and Surgical Outcome in Patients With Refractory Epilepsy and Brain Somatic Variants in the SLC35A2 Gene. Neurology.
  Cited for: slide slc-moghe.
- [PMID 37278968](https://pubmed.ncbi.nlm.nih.gov/37278968/) Aledo-Serrano Á, Valls-Carbó A, Fenger CD, et al. (2023). D-galactose Supplementation for the Treatment of Mild Malformation of Cortical Development with Oligodendroglial Hyperplasia in Epilepsy (MOGHE): A Pilot Trial of Precision Medicine After Epilepsy Surgery. Neurotherapeutics : the journal of the American Society for Experimental NeuroTherapeutics.
  Cited for: shortlist pair P36; atlas lead: SLC35A2 with galactose; slide slc-constitutional; slide slc-moghe.
- [PMID 39460689](https://pubmed.ncbi.nlm.nih.gov/39460689/) Yoon H, Ringland A, Anderson JJ, et al. (2024). Mouse models of Slc35a2 brain mosaicism reveal mechanisms of mild malformations of cortical development with oligodendroglial hyperplasia in epilepsy. Epilepsia.
  Cited for: slide slc-models.
- [PMID 39900685](https://pubmed.ncbi.nlm.nih.gov/39900685/) Liu X, Tang Q, Xia X, et al. (2025). Somatic variants in SLC35A2 leading to defects in N-glycosylation in mild malformation of cortical development with oligodendroglial hyperplasia in epilepsy (MOGHE). Acta neuropathologica.
  Cited for: slide slc-models.
- [PMID 40418734](https://pubmed.ncbi.nlm.nih.gov/40418734/) Lai D, Sosicka P, Williams DJ, et al. (2025). SLC35A2 loss-of-function variants affect glycomic signatures, neuronal fate and network dynamics. Brain : a journal of neurology.
  Cited for: slide slc-models.
- [PMID 40576648](https://pubmed.ncbi.nlm.nih.gov/40576648/) Jáñez Pedrayes A, De Craemer S, Idkowiak J, et al. (2025). Glycosphingolipid synthesis is impaired in SLC35A2-CDG and improves with galactose supplementation. Cellular and molecular life sciences : CMLS.
  Cited for: shortlist pair P36; validation plan source S12; atlas lead: SLC35A2 with galactose; slide slc-models.
- [PMID 41008563](https://pubmed.ncbi.nlm.nih.gov/41008563/) Itoh K, Kurogochi M, Kaname T, et al. (2025). Neuromuscular Defects in a Drosophila Model of the Congenital Disorder of Glycosylation SLC35A2-CDG. Biomolecules.
  Cited for: slide slc-models.
- [PMID 41144763](https://pubmed.ncbi.nlm.nih.gov/41144763/) Bartel TM, Ghosh C, Bisaha K, et al. (2026). Olig2-specific loss-of-function Slc35a2 results in hypomyelination and spontaneous seizures. Epilepsia.
  Cited for: slide slc-models.
- [PMID 41867720](https://pubmed.ncbi.nlm.nih.gov/41867720/) Mealer RG, Anderson JJ, Smith SL, et al. (2026). Disrupted O-GalNAc glycosylation as a mechanism and biomarker of SLC35A2-associated epilepsy. bioRxiv : the preprint server for biology.
  Cited for: slide slc-models.
- [PMID 42927181](https://pubmed.ncbi.nlm.nih.gov/42927181/) Liu Y, Daniel EJP, Zhang W, et al. (2026). Longitudinal analysis of clinical and biochemical outcomes during seven years of galactose supplementation in a patient with SLC35A2-CDG. Molecular genetics and metabolism reports.
  Cited for: shortlist pair P36; atlas lead: SLC35A2 with galactose; slide slc-constitutional.
- [doi:10.64898/2026.08.12.744424](https://doi.org/10.64898/2026.08.12.744424) Calabretta C, De Santis D, Grimsley G, et al. (2026). Different spatial profiles of aberrant N-glycans in pediatric and adult MOGHE brain tissue. openRxiv.
  Cited for: slide slc-models.

### Rows of the flux model extension that cite papers

- [PMID 18216183](https://pubmed.ncbi.nlm.nih.gov/18216183/) Cropp CD, Komori T, Shima JE, et al. (2008). Organic anion transporter 2 (SLC22A7) is a facilitative transporter of cGMP. Molecular pharmacology.
  Cited for: flux model row MCX_TR_MAM01948_ec; flux model row MCX_TR_MAM02016_ec; flux model row MCX_TR_MAM02034_ec.
- [PMID 26687144](https://pubmed.ncbi.nlm.nih.gov/26687144/) Riemersma M, Froese DS, van Tol W, et al. (2015). Human ISPD Is a Cytidyltransferase Required for Dystroglycan O-Mannosylation. Chemistry & biology.
  Cited for: flux model row MCX_CRPPA.
- [PMID 26923585](https://pubmed.ncbi.nlm.nih.gov/26923585/) Kanagawa M, Kobayashi K, Tajiri M, et al. (2016). Identification of a Post-translational Modification with Ribitol-Phosphate and Its Defect in Muscular Dystrophy. Cell reports.
  Cited for: flux model row MCX_CRPPA.
- [PMID 27130732](https://pubmed.ncbi.nlm.nih.gov/27130732/) Praissman JL, Willer T, Sheikh MO, et al. (2016). The functional O-mannose glycan on α-dystroglycan contains a phospho-ribitol primed for matriglycan addition. eLife.
  Cited for: flux model row MCX_CRPPA.
- [PMID 27194101](https://pubmed.ncbi.nlm.nih.gov/27194101/) Gerin I, Ury B, Breloy I, et al. (2016). ISPD produces CDP-ribitol used by FKTN and FKRP to transfer ribitol phosphate onto α-dystroglycan. Nature communications.
  Cited for: flux model row MCX_CRPPA; flux model row MCX_FKRP; flux model row MCX_FKTN; flux model row MCX_UPT_rbo_kin.
- [PMID 30626647](https://pubmed.ncbi.nlm.nih.gov/30626647/) Veiga-da-Cunha M, Chevalier N, Stephenne X, et al. (2019). Failure to eliminate a phosphorylated glucose analog leads to neutropenia in patients with G6PT and G6PC3 deficiency. Proceedings of the National Academy of Sciences of the United States of America.
  Cited for: flux model row MCX_ADPGK_15ag; flux model row MCX_G6PC3_15ag6p; flux model row MCX_HK_15ag; flux model row MCX_SLC37A4_15ag6p; flux model row MCX_UPT_15ag.
- [PMID 31699897](https://pubmed.ncbi.nlm.nih.gov/31699897/) Steimle BL, Smith FM, Kosman DJ (2019). The solute carriers ZIP8 and ZIP14 regulate manganese accumulation in brain microvascular endothelial cells and control brain manganese levels. The Journal of biological chemistry.
  Cited for: flux model row MCX_MN_IMPORT.
- [PMID 32047108](https://pubmed.ncbi.nlm.nih.gov/32047108/) Stribny J, Thines L, Deschamps A, et al. (2020). The human Golgi protein TMEM165 transports calcium and manganese in yeast and bacterial cells. The Journal of biological chemistry.
  Cited for: flux model row MCX_MN_GOLGI.
- [PMID 41075780](https://pubmed.ncbi.nlm.nih.gov/41075780/) Khan A, Yen FS, Unlu G, et al. (2025). Machine-learning-guided discovery of SLC25A45 as a mediator of mitochondrial methylated amino acid import and carnitine synthesis. Cell metabolism.
  Cited for: note on the paper 41075780; flux model row MCX_TR_MAM02527_ec.
  Note on this paper: The published abstract calls UNC93A a candidate plasma-membrane transporter of acetylglucosamine and the substrates of the study putative; the author manuscript (PMC12768559) shows the uptake of labelled N-acetylglucosamine by isotope tracing in cells that overexpress UNC93A (3.5 times higher, with the free N-acetylglucosamine depleted more than 8 times), and UniProt cites the paper as experimental evidence.
  The model row that cites it uses it for the plasma-membrane uniport of N-acetylglucosamine.

### Papers cited in the evidence notes of the Other methods tab

- [PMID 4092695](https://pubmed.ncbi.nlm.nih.gov/4092695/) Carrey EA, Campbell DG, Hardie DG (1985). Phosphorylation and activation of hamster carbamyl phosphate synthetase II by cAMP-dependent protein kinase. A novel mechanism for regulation of pyrimidine nucleotide biosynthesis. The EMBO journal.
  Cited for: target matcher row of CAD.
- [PMID 10806197](https://pubmed.ncbi.nlm.nih.gov/10806197/) Chang Q, Su K, Baker JR, et al. (2000). Phosphorylation of human glutamine:fructose-6-phosphate amidotransferase by cAMP-dependent protein kinase at serine 205 blocks the enzyme activity. The Journal of biological chemistry.
  Cited for: text of the target matcher page; target matcher row of GFPT1.
  Note on this paper: About phosphorylation of GFAT by protein kinase A and not by protein kinase C: it does not support the PRKCA rows of the target matcher that cite it.
  OmniPath lists PRKCA as the kinase of GFPT1 serine 205 under this PMID, and PhosphoSite lists PRKACA for the same residue, so the edge looks like a kinase assignment error in the databases.
- [PMID 12045255](https://pubmed.ncbi.nlm.nih.gov/12045255/) Nguyen G, Delarue F, Burcklé C, et al. (2002). Pivotal role of the renin/prorenin receptor in angiotensin II production and cellular responses to renin. The Journal of clinical investigation.
  Cited for: target matcher row of ATP6AP2.
- [PMID 15378030](https://pubmed.ncbi.nlm.nih.gov/15378030/) Gururaj A, Barnes CJ, Vadlamudi RK, et al. (2004). Regulation of phosphoglucomutase 1 phosphorylation and activity by a signaling kinase. Oncogene.
  Cited for: text of the target matcher page; target matcher row of PGM1.
  Note on this paper: About phosphorylation of PGM1 by PAK1 and not by PKN1: it does not support the PKN1 rows of the target matcher that cite it.
  HGNC gives PAK1 as an alias symbol of PKN1 and OmniPath lists both kinases for PGM1 under this PMID, so the edge looks like an alias mix-up in the databases.
- [PMID 23395175](https://pubmed.ncbi.nlm.nih.gov/23395175/) Kaasik K, Kivimäe S, Allen JJ, et al. (2013). Glucose sensor O-GlcNAcylation coordinates with phosphorylation to regulate circadian clock. Cell metabolism.
  Cited for: target matcher row of OGT.
- [PMID 29515166](https://pubmed.ncbi.nlm.nih.gov/29515166/) Han T, Zhan W, Gan M, et al. (2018). Phosphorylation of glutaminase by PKCε is essential for its enzymatic activity and critically contributes to tumorigenesis. Cell research.
  Cited for: target matcher row of GLS.
- [PMID 33754076](https://pubmed.ncbi.nlm.nih.gov/33754076/) Miao Y, Zheng Y, Geng Y, et al. (2021). The role of GLS1-mediated glutaminolysis/2-HG/H3K4me3 and GSH/ROS signals in Th17 responses counteracted by PPARγ agonists. Theranostics.
  Cited for: target matcher row of GLS.

### Published benchmarks of the methods

- [PMID 31774912](https://pubmed.ncbi.nlm.nih.gov/31774912/) Lin K, Li L, Dai Y, et al. (2020). A comprehensive evaluation of connectivity methods for L1000 data. Briefings in bioinformatics.
  Cited for: published benchmark l1000_methods of the Confidence tab.
- [PMID 34475469](https://pubmed.ncbi.nlm.nih.gov/34475469/) Lim N, Pavlidis P (2021). Evaluation of connectivity map shows limited reproducibility in drug repositioning. Scientific reports.
  Cited for: published benchmark l1000_repro of the Confidence tab.

### Other papers named in the deck

- [NCT04679389](https://clinicaltrials.gov/study/NCT04679389) Mayo Clinic (2021). Acetazolamide Efficacy in Ataxia in PMM2-CDG. ClinicalTrials.gov.
  Cited for: truth set entry C13; slide negatives.
- [NCT04925960](https://clinicaltrials.gov/study/NCT04925960) Maggie's Pearl, LLC (2022). Oral Epalrestat Therapy in Pediatric Subjects With PMM2-CDG. ClinicalTrials.gov.
  Cited for: truth set entry C11; truth set entry C12; slide negatives.

### Papers named in the notes of this registry

- [PMID 32341126](https://pubmed.ncbi.nlm.nih.gov/32341126/) Lockhart DEA, Stanley M, Raimi OG, et al. (2020). Targeting a critical step in fungal hexosamine biosynthesis. The Journal of biological chemistry.
  Cited for: note on the paper PPR107934.
- [PMID 38870945](https://pubmed.ncbi.nlm.nih.gov/38870945/) Wilson MP, Kentache T, Althoff CR, et al. (2024). A pseudoautosomal glycosylation disorder prompts the revision of dolichol biosynthesis. Cell.
  Cited for: note on the paper 38821050.

