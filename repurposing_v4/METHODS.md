# Methods of `repurposing_v4`, in plain English

This document explains how every library, engine, filter, ranker and test in `repurposing_v4/` works, in the order a reader meets them.
It describes frozen methods and names the files that hold their code, settings and results.
Every number that comes from a run is in the result files named here, and the tests check the headline numbers of this file against them.
This work is for non-commercial research use only.
Every ranked drug or nutrient is a computational hypothesis for laboratory bench testing and never a clinical recommendation or medical advice.

## 0 Words used in this document

- **Gene, treatment, pair.** A pair is one gene with one treatment (a drug or a nutrient) that a source says treats, or should not be given in, the disease of that gene.
- **Library.** The list of items a method ranks.
- **Ranked list.** For each gene, every item of the library ordered from the item the method likes most to the one it likes least.
- **Covered.** A true pair is covered when its treatment is in the library and its gene is in the method's gene universe.
  Only covered pairs can be ranked, so every recall figure is a share of covered pairs and not of all pairs.
- **Cluster.** Genes that cause the same disorder form one cluster.
  A cluster is never split between the development labels and a test block.
- **Top-10 recall.** The share of covered true pairs whose treatment sits in the top 10 of the gene's ranked list.
  Chance is 10 divided by the library size, which is 0.23% for 4,355 drugs.
- **Fold over chance.** Top-10 recall divided by chance.
  A fold depends on the library size, so folds of different libraries are not comparable.
- **Mean percentile rank (MPR).** The average position of the true treatment as a fraction of the list, where 0 is the top and 0.5 is chance.
  Lower is better.
- **Mean reciprocal rank (MRR).** The average of 1 divided by the rank of the true treatment.
  Higher is better.
  It rewards a method that puts true treatments very near the top.
- **Gene-specific gain.** How much better the true treatment is ranked for its own gene than for a randomly chosen other gene (a gene-shuffle null, 10,000 shuffles).
  A value near 0 means the method ranks the same drugs high for every gene.
- **Popularity table.** A baseline that ranks every item by how often it is a true treatment for the development diseases, and nothing else.
  A method that cannot beat it may only be learning which drugs are famous.
- **Adjacency table.** A baseline that ranks items that sit next to the gene's reactions in the metabolic network.
- **Contraindicated pair.** A drug that a source says should not be given in that disease.
- **Safety separation.** Whether contraindicated pairs rank lower than true treatments (a Mann-Whitney test).
  It needs at least 8 contraindicated pairs.
- **Frozen.** A file whose sha256 was written to a record before the test was scored, so a change shows up.
- **Development, spent, sealed.** The development labels (`dev_v4`) are used to train the combined ranker and were looked at while the engines were built, so results on them are not a test.
  A spent block (`v3_B_regression`) was scored before, so its result was known when v4 was designed.
  A sealed block (`sealed_C`) was scored once, after everything it is compared with was frozen.
- **Prior.** A part of the combined score that does not depend on the gene: the popularity prior (a drug that treats many diseases scores up) and the contraindication prior (a drug that is contraindicated in many diseases scores down).
- **Zero-prior score.** The combined score with both priors switched off.
  It uses the engines and the metabolic adjacency only.
- **Tier.** The label of how a CDG lead was found (section 8).
  It is not a probability and not a measure of validation.

## 1 The libraries: what is ranked

All drug rankings are restricted to the library `L_drug_approved_v4.csv`: 4,375 catalog rows that become 4,355 ranked items after 20 duplicate salt or form rows are merged.
The 4,355 items are 3,164 distinct drugs (2,878 ChEMBL parents and 286 rows without a ChEMBL identifier), so the chance of a top-10 hit is 0.23% per item and 0.32% when each drug is counted once.
The rows do not all rest on the same evidence of approval:
3,321 carry a ChEMBL 35 record with `max_phase = 4`;
958 come from the v3 library or the Drug Repurposing Hub and are not confirmed by ChEMBL 35 (most are old human drugs, but the group also holds veterinary drugs, pesticides and research reagents);
96 are "approved" only because they share the chemical skeleton with an approved drug (the first 14 characters of the InChIKey), which promoted enantiomers and stereoisomers such as lucerastat, dexsotalol, D-dopa and mannose (`build_library_v4.py`; the stereochemistry check that its comment promises is not in the code).
Six more drugs were added by hand on their regulatory status (sodium phenylbutyrate, levacetylleucine, arimoclomol, hemin, fludrocortisone, tauroursodeoxycholic acid); four of them are true treatments in the development or block B labels, and none is in block C.
Approved means approved somewhere and for something; the library is not a list of drugs that are on the market today (see `KNOWN_DEFECTS.md`).
The CDG tables leave out the entries that are clearly not human medicines (section 4).
A rough score for entering the brain (the five-part CNS MPO score, 0 to 5) is stored for 3,308 small molecules and is used only as a note in the tables, never to filter or rank.
The nutrient library (`L_nutr_clean_v4.csv`) has 1,078 catalog rows that become 1,045 ranked items.
It is the v3 list of nutrients, cofactors and metals with 544 endogenous lipid and nucleotide conjugates removed because nobody can give them as a supplement, while approved nutrient drugs such as N-acetyl-L-cysteine, D-glucosamine, sapropterin, cysteamine, betaine and sodium phenylbutyrate are kept.
The gene table (`gene_universe_v4.csv`) holds the 20,429 reviewed human UniProt entries, which map to 20,012 gene symbols; the approved-drug stacks score 7,206 of those genes (`mendelian_druggable_universe_v4.txt`).
The gene-symbol filter of the graph builder keeps only symbols made of capital letters, digits and hyphens, so 265 UniProt symbols are dropped, among them the CDG gene `C18orf32` and the two-gene entry `SMN1; SMN2`.
The table was built without reading any treatment label, and the direction of a disease is tagged from the UniProt text as loss of function (19,152 genes, 96%), mixed (707), gain of function (146) or unresolved (7), with dominant-negative terms counted as loss of function.
The gain-of-function rules therefore apply to few genes.
A free base and its salts are linked to the same ChEMBL mechanisms (7,436 mechanism rows) and activities (15,697 activity rows), so every form of a drug gets the same evidence.

## 2 The four engines

Each engine scores approved drugs for every gene of its universe on its own, using public databases and no treatment label.
An item that an engine does not list gets the score 0, so an engine can only add to or subtract from the neutral score.
The engines were built by reading their output on the development labels and on the CDG genes; the CDG genes never appear in a test block.

### 2.1 Metabolic engine (`metabolic_drug_v4`)

It looks for approved drugs that act on the metabolism around a deficient enzyme or transporter.
First, it walks the reactions of the extended Human-GEM v2.1.1 metabolic network in the correct direction (respecting which reactions are reversible) to find enzymes upstream of the blocked step, because a drug that inhibits one of them lowers the substrate that piles up (substrate reduction), and to find the products and bypasses downstream of it.
Enzymes that activate vitamins (for example `HLCS` with biotin and `TPK1` with thiamine) are exempted from the rule that blocks a build-up of substrate, because those substrates rescue the enzyme.
Second, it follows the official Reactome Metabolism and Transport branches (`R-HSA-1430728`, `R-HSA-382551`, `R-HSA-597592`) to link drugs that are small-molecule participants or enzyme modulators in the same pathway.
Third, it adds hand-written gap-fills for CDG genes where the network is silent (for example `PMM2` with clodronic acid, `NGLY1` with rabeprazole, `SLC26A2` with N-acetyl-L-cysteine).
The gap-fills apply only to CDG genes, so no benchmark gene benefits from them, and no benchmark tests them.
The `MAGT1` magnesium sulfate record is not in this engine; it is added when the CDG table is built (section 4).
A guard keeps sugar epimers (for example glucose and galactose) apart while salts stay together.
The rules of this engine are named M1 to M4.
M1 (upstream inhibitor, from the metabolic network and from Reactome pathways) and M2 (branch shunt) lower a substrate or divert a flux.
M3 (approved product or cofactor, and Reactome pathway metabolite) supplies a product or a cofactor of the pathway.
On the development and block B genes M1 and M2 hit a true treatment for 1.5% of the pairs they scored (15 of 997) and M3 for 17.6% (54 of 307); the counts are in `benchmark/results/layer_hit_rates_dev_and_B.csv`.
The upstream-inhibitor rules (M1) assume that a substrate that piles up is the problem.
In a biosynthetic loss-of-function gene they can lower a precursor that the pathway needs: the CDG table lists lithium, which lowers inositol, first for six GPI-anchor genes (`PIGA`, `PIGC`, `PIGH`, `PIGP`, `PIGQ`, `PIGY`), and the audit found further leads of this kind (`KNOWN_DEFECTS.md`).

### 2.2 Target and chaperone engine (`target_chaperone_v4`)

It matches what a drug does to its protein against how the gene fails.
For a gene that fails by loss of function, a drug that activates, potentiates or stabilizes the gene's protein, or acts as a pharmacological chaperone, scores up (for example ivacaftor and elexacaftor for `CFTR`, carglumic acid for `CPS1`, migalastat for `GLA`).
A drug that inhibits or blocks that protein scores below zero, so a likely harmful enzyme blocker sinks below the unlisted drugs (for example carbidopa for `DDC`).
For a gene that fails by gain of function the signs reverse: inhibitors and blockers score up, and agonists and channel openers do not.
It uses ChEMBL 35 mechanisms of action and human binding data of about 3 micromolar or better (pChEMBL 5.5 or higher), with stricter limits inside some rules (pChEMBL 6 in the metabolic engine, 6.5 for selective binders).
This engine is a lookup of what a drug is known to do to a protein, so it works when the disease gene is itself a drug target.
It lists a drug for only 2 of the 198 CDG genes (`CAD` and `GALE`), because CDG genes are rarely drug targets.
A text test for activators (`"AGONIST" in action_types`) also matches "ANTAGONIST" and "INVERSE AGONIST", so 262 of the 15,697 activity rows (1.7%), 248 of them with pChEMBL 6 or higher, are treated as activators and left out of the inhibitor rules of the metabolic and target engines.
This bug is in frozen code and affects the benchmark scores and the CDG tables alike.

### 2.3 Pathway suppressor engine (`suppressor_drug_v4`)

It looks one step away from the gene: its direct physical partners, the other members of its protein complex and the signed regulators that switch it on or off.
It uses 2,230 human ComplexPortal complexes, 72,400 directed OmniPath edges with conflicts resolved, and STRING v12 links of experimental score 500 or higher or database score 700 or higher (text-mining links are ignored, and the STRING rules are the same for every gene).
For a loss-of-function gene it never scores a plain inhibitor of a partner, to avoid hurting the pathway further (for example leflunomide for `CAD`, alendronate for `DHDDS`, miglitol for `PRKCSH` are blocked in this engine); only a signed repressor, or an activator of a partner in the same complex, scores up.
The metabolic engine had no such rule and still listed leflunomide for `CAD` and alendronate for `DHDDS`, so the biochemical rules of section 4 now quarantine these pairs in the CDG table.
For a gain-of-function gene it scores inhibitors of the direct partners.

### 2.4 Paralog and transcript engine (`paralog_tx_v4`)

It looks for approved drugs that raise the activity of the deficient gene itself, or of a paralog that could take over its job, in cell-line drug-response data (Enrichr LINCS Consensus and GEO drug perturbation signatures).
Paralog pairs come from curated HGNC gene groups with true complex partners removed (`STT3A` and `STT3B`, `MAGT1` and `TUSC3`, `SEC23A` and `SEC23B` are kept; `ALG11` and `ALG12`, `DPM1` and `DPM2`, `GMPPA` and `GMPPB`, `EXT1` and `EXT2` are not paralogs in this sense).
A drug that both raises and lowers the same gene in different datasets is dropped.
A raised transcript does not mean a working enzyme, and this engine measures only transcripts.
It has no measurable skill on blocks B and C (section 9), so everything it produces is labelled exploratory.

### 2.5 A tie-break that is correlated with the labels

The metabolic and target engines multiply the score of every drug that is not in the v3 library by 0.999, and the suppressor and paralog engines list the v3 form of a drug first (`has_v3`).
The code comment says that the aim is to prefer the free-base entry over its salt duplicates.
But 74.3% of the library rows are in the v3 library, while 98.2% of the true drugs of the development labels, 99.0% of those of block B and 100% of those of block C are (the reason for this difference was not traced).
Ties are therefore more often broken in favour of true drugs.
The audit estimated the size of the effect by dividing the factor out and re-ranking: the number of top-10 hits of the target engine would fall from 7 to 5 on block B and from 11 to 9 on block C, and that of the metabolic engine from 20 to 18 on block B.
These are approximate figures; block C was not re-scored in this review, and the effect on the combined stacks was not estimated.

## 3 The combined ranker (`stack_v4.py`)

The combined ranker adds the four engine scores and a few other signals into one score per gene and drug (`D_v4_approved_*` for drugs, `N_v4_nutr_*` for nutrients).
Its inputs are the engine scores, the signed adjacency of the item to the gene's reactions (`signed_adjacency_v4.csv.gz`: product, cofactor or transport partner, substrate only, pathway substrate, or unsigned) and the two priors, which are computed leaving the item's own disease cluster out.
It is fitted so that a true treatment ranks above an unlabelled item and an unlabelled item ranks above a contraindicated one, with limits on the sign of each weight: an engine can only help a drug, a contraindication signal can only hurt it, and the popularity prior is capped at 0.8.
The limits stop two errors of the v3 ranker: learning that "contraindicated elsewhere" helps a drug, and turning a tiny negative weight on a sparse engine into a big penalty that buried the textbook CDG bypasses.
Each engine enters as two numbers per drug, a positive part and a negative part, and both are computed from where the drug sits in the engine's list for that gene compared with the drugs the engine does not list (ranks, not raw scores).
A drug that the engine lists with a positive score gets a positive part close to 1 whatever its raw score, because each list holds at most 120 drugs of 4,355.
The combined ranker therefore sees which drugs an engine lists and in what order, and almost nothing of how strong a hit is; this is why many genes have several drugs with the same combined score.
The fit on the development labels gave these weights for drugs (`benchmark/stack_v4/D_v4_approved_devonly/coefficients.csv`): the metabolic engine 0.50, the target engine 0.14, the suppressor engine 0.02, the paralog engine 0.03, and the popularity prior 0.80, which is the cap, so the cap and not the data set the popularity weight.
Three kinds of fit exist:

- `*_devonly`: fitted on the development labels only and frozen before block C was scored.
  Every test number comes from these.
- `*_release`: refitted afterwards on all non-CDG labels and used only for the CDG tables.
  Their numbers are not tested (the same labels trained them).
- `N1_v4_devonly`, `N3_v4_devonly`: nutrient checks that the sign limits fix a v3 defect.

Each fit writes two score files: the full score (`scores_long.csv.gz`) and the zero-prior score (`scores_gene_specific.csv.gz`).
On block C the full score with priors puts none of 43 covered true drugs in the top 10, while the zero-prior score puts 10 there (section 9).
For that reason the CDG drug tables are ordered by the zero-prior score.
That choice was made after block C was scored.

## 4 Exclusion rules and hand-written biochemical rules

The libraries and the benchmark scores are frozen and keep every drug.
The CDG tables apply an exclusion policy when they are built (`atlas_v4/build_atlas_v4.py` and `shared/drug_safety_v4.py`), at the level of the whole salt family of a drug.
A drug is left out of the CDG tables when:

- it has any ATC code of the oncology class (`L01`, every subclass) or of the immunosuppressant class (`L04A`), or it has no ATC `L01` code but is cytotoxic, immunosuppressant, or a fixed-dose oncology combination component by name (cyclosporin, tacrolimus, tioguanine, aclarubicin, pirarubicin, actinomycin, forodesine, gimeracil, tipiracil, cedazuridine, and the names of `drug_safety_v4.py`);
- it is a poison, or ChEMBL flags it as withdrawn;
- it is withdrawn worldwide for severe toxicity without a ChEMBL flag (benfluorex, clobutinol, suprofen, ranitidine, diethylstilbestrol, tetramisole, tolrestat, benziodarone, prenylamine, nitrefazole, rofecoxib, alpidem, bepridil, buflomedil, indoprofen, floctafenine);
- it is a veterinary drug, a pesticide or a research reagent that came in through the v3 library (27 library rows, for example selamectin, lasalocid, chlorpyrifos, NECA);
- it is a neurotoxic topical antiseptic or topical pyrethroid insecticide/scabicide rather than a systemic human therapy (7 library rows: hexachlorophene, permethrin, phenothrin, benzyl benzoate, triclosan, parachlorophenol, phenol);
- it is "approved" only through the chemical-skeleton match of section 1 (96 library rows).

Together the rules leave out 641 of the 4,375 library rows (`ATLAS_V4_MANIFEST.json` gives the count of each reason).
Until 28 Nov 2026 only ATC `L01A` to `L01D` and two `L01XX` codes were removed, although this document said `L01` and `L04A`: the old table held 149 rows of such drugs (imatinib, sorafenib, lapatinib, vemurafenib, azathioprine, sirolimus and others), 25 of them as the first lead of a gene.
The ATC rule also removes a drug that carries an oncology or immunology code as a second use (celecoxib, eflornithine, 5-aminolevulinate).
Stereoisomers that share a chemical skeleton and carry different drug names are kept in separate groups so that a toxic antimetabolite does not erase the natural nucleoside (cytarabine against cytidine), while identical-name RepurposingHub and ChEMBL encoding variants of the same drug (such as acarbose and saxagliptin) are reunited so they keep their ChEMBL 35 approval confirmation.
Within each gene, salt and elemental forms (including carbonates and pure mineral salts such as lithium carbonate/citrate and calcium atom/gluconate) are deduplicated to one representative row.
A boxed warning is not a reason to remove a drug; it is flagged in the tables (`black_box_warning`, 319 rows) and in the caveat text.

The biochemical rules (`methods/curation_v4/biochemical_rules_v4.py`) are written by hand.
They quarantine candidate rows that an audit of CDG outputs found biochemically wrong: 73 rows in the current build (the count is of rows, not of distinct pairs).
Examples are androgen-pathway inhibitors for `SRD5A3` and iodide and oxalate for `SLC26A2`.
On 28 Nov 2026 three rules were added for leads whose stated mechanism is to inhibit an enzyme of the gene's own pathway, which the engines' own documentation already called self-sabotage:
DHODH inhibitors (leflunomide, teriflunomide) for `CAD`;
nitrogen-containing bisphosphonates, which inhibit FDPS and so lower the substrate of the cis-prenyltransferase, for `DHDDS` and `NUS1`;
and, for every gene, a lead whose reason is the inhibition of `SRD5A3`, the dolichol-pathway enzyme (abiraterone and dutasteride, for example, for the dolichol-pathway genes `ALG5`, `DOLK`, `DPAGT1`, `DPM1` to `DPM3`, `POMT1`, `POMT2`, `DHRSX`, `DHDDS` and `NUS1`).
The rules also cap structural zinc leads at Tier C on genes whose zinc is not exchangeable (`FKRP`, `NGLY1`, `CAD`, `PIGN`, `PIGO`, `PIGG`) and add the curated CDG leads (`PMM2` with clodronic acid, `NGLY1` with rabeprazole, `SLC26A2` with N-acetyl-L-cysteine, `MAGT1` with magnesium sulfate; the `MAGT1` record has a combined score of 0 and is added at a fixed value).
These rules were written after reading CDG outputs, they affect only CDG genes, and no test block checks them.
Questionable leads that do not break one of these rules are not removed: they carry a caveat, and `KNOWN_DEFECTS.md` lists the examples that the audit found.

## 5 The test labels and how they were split

- The labels outside the 198 CDG genes are in `benchmark/truth_v4/`.
  No CDG gene appears in any block (a test checks this).
- The labels of v3 (development, block A, block B) were taken from GeneReviews, the Treatable-ID review and ChEMBL by v3, with a quality check (`repurposing_v3/truth_v2/SELF_QA.md`).
- The labels that are new in v4 are a list that the authors wrote by hand in `benchmark/truth_v4/build_truth_v4.py` (a gene, a drug, a label, an evidence level, a source name and a one-line summary).
  The summary is a paraphrase and not a quotation, and the source names (FDA application numbers, GeneReviews chapters, PubMed identifiers) were not re-checked against the sources for this release.
- The clusters were assigned like this: every cluster that touches v3 development or block A goes to `dev_v4`; every cluster of v3 block B goes to `v3_B_regression`; the remaining new clusters were split into `dev_v4` and `sealed_C` by a seeded random search (seed `20261128`, 15,000 draws) that aimed to put about 65% of the new true pairs, contraindicated pairs and mechanism classes into `sealed_C`.
  The split used only the labels, never any method score.
- The result is `dev_v4` with 97 clusters (328 approved-drug positives, 89 contraindicated), `v3_B_regression` with 51 clusters (99 and 48), and `sealed_C` with 24 clusters (44 and 12).
- `sealed_C` was scored once, but it was not blind (section 7).
  It is not unseen at the level of the drug: 12 of its 44 true drugs are also a true drug for another disease in `dev_v4`, and 5 of its 12 contraindicated pairs name a drug that is contraindicated for another disease in `dev_v4`.
- `sealed_C` holds channelopathies and signalling, growth, neuromuscular, renal, vascular, blood and immune disorders.
  Its only metabolic enzyme gene is `G6PD`, and `G6PD` has contraindicated pairs but no true treatment.
  `sealed_C` therefore says little about metabolic engines.
- The hash of `sealed_C` was written to `shared/SEALED_C_HASHES.txt` when the file was made.

## 6 How a ranker is scored, and what the verdicts mean

`benchmark/harness/score_v4.py` is a thin wrapper that applies the frozen v3 scorer (`repurposing_v3/benchmark/harness/score.py`) to the v4 libraries.
The scorer reports, with 10,000 bootstrap draws over clusters and 10,000 gene shuffles (so the smallest possible p value is 9.999e-05, which means "below 0.0001"):

- top-k recall with intervals, in which ties count against the method;
- mean percentile rank and mean reciprocal rank;
- the gene-specific gain, its smallest value after leaving out one cluster, and its value after dropping the two most influential clusters;
- the comparison with the popularity table and the adjacency table;
- the safety separation.

Five gates give the verdict, with a minimum effect size of 0.02:

- **G1 power:** at least 20 covered true pairs.
- **G2 skill:** mean percentile rank below 0.5 with an interval that stays below 0.5, a gene-shuffle p below 0.01, a gene-specific gain of at least 0.02, and a gain of at least 0.01 after leaving out one cluster and after dropping the two most influential clusters.
- **G3 beats baselines:** a mean percentile rank lower than both the popularity and the adjacency tables by at least 0.02, one-sided p below 0.05. The secondary endpoint **G3b** asks for a higher reciprocal rank than the popularity table by at least 0.02, p below 0.05 (registered in v3 before block B was scored).
- **G4 enrichment:** at least 3 times chance in the top 10.
- **G5 safety:** contraindicated pairs rank below true treatments, p below 0.05.

The verdict is "validated" when G2, G3 and G4 pass and G5 does not fail.
It is "validated on the secondary endpoint (MRR against popularity)" when G2, G3b and G4 pass, the adjacency comparison does not fail and G5 does not fail, but the popularity comparison of G3 does not pass.
It is "partly validated" when G2 passes and the rest does not, and "not validated" when G2 fails.
It is "inconclusive (power)" when fewer than 20 pairs are covered.
"Validated on the secondary endpoint" is therefore a partial pass: the method ranks the right drug near the very top more often than a popularity table does, but its average rank is not better than the popularity table's.
The scorecard (`benchmark/results/v4_confirmatory_scorecard.csv`) shows every gate, the numbers behind G3b, and a column `split_role` that says whether a row is development (in-sample), spent in v3, or sealed.

## 7 What was frozen, and when

`benchmark/freeze_and_score_sealed_C.py --freeze` wrote `PROTOCOL_FROZEN_V4.json`: the sha256 of 31 files (the libraries, the scorer, the stack code, the four engines with their scores and settings, and the dev-only stacks with their weights and scores), at 20:55 UTC on 28 Nov 2026, with the sealed-file hash verified and `sealed_C_scored_before_freeze` set to false.
`--verify-and-score` then checked all hashes and scored every model on the three splits.
The runner skips any block C result that already exists, so block C is scored once.
Block C was not blind.
Its labels were written at 17:10 UTC on 28 Nov 2026 (`benchmark/truth_v4/split_report_v4.json`).
The four engines were run afterwards: the target and metabolic engines at 18:12 UTC, the paralog engine at 19:59 UTC and the suppressor engine at 20:02 UTC (`built_utc` in the `run_summary.json` of each engine), and the combined ranker was last edited at 20:53 UTC by its file time.
The freeze is stamped 20:55 UTC.
Comments in the frozen engine code name block C genes (`STAT1` and `STAT3` in the rule for genes of mixed direction, "JAK1/2 --> STAT1/3", `KCNH2` in the metabolic engine), and the ruxolitinib hit for `STAT1` comes from that rule.
The files cannot show whether those edits used the labels; they show that the authors knew the labels while finishing the engines.
What the freeze does guarantee is that no engine score was computed against block C before it.
`tests/test_v4_phase4.py` re-checks all 31 hashes and the sealed hash on every test run.
The freeze does not cover the development and block B truth files, the release refits, the atlas builder or the documents; `MANIFEST.sha256` covers every file of the folder.
The engines read frozen caches and need the internet (STRING, SigCom LINCS, UniProt, ChEMBL) only to be rebuilt from scratch; the stored caches make the repository self-contained.

## 8 How the CDG tables are built

The builder (`atlas_v4/build_atlas_v4.py`) turns the release scores for the 198 CDG genes into the tables of `TABLES.md`.

- **Track A (approved drugs).** For each gene it gathers every drug that any engine listed, removes the drugs that fail the exclusion rules and the biochemical rules of section 4, and merges salt forms.
  The tier says how the lead was found:
  Tier A is a drug found by two or more mechanistic sources (the metabolic, target, suppressor engines or a curated record);
  Tier B is a drug found by one mechanistic source;
  Tier C is a drug found only by the paralog and transcript engine, or capped by a rule.
  Within a gene the order is: tier; then, for Tier C only, rows with a negative overall priority score last; then the zero-prior score (highest first); then the strongest raw engine score; then the name.
  The overall priority score (which includes the priors) is shown for information and does not otherwise order the table, so two drugs with the same zero-prior score can sit in the opposite order of their overall priority scores.
  At most 15 drugs are kept per gene.
  The zero-prior score of Tier C rows is almost constant (0.0256 to 0.0259), so their order inside a gene comes from the raw engine score and then the name.
  Two columns say how far to trust a row:
  `approval_basis` is `chembl_35_max_phase_4` when a ChEMBL 35 record confirms the approval (1,251 rows) and `v3_library_or_repurposing_hub` otherwise (375 rows, with a caveat);
  `primary_layer_hit_rate` is the share of pairs that the rule behind the lead hit a true treatment on the development and block B genes (section 2.1), empty for the hand-written CDG records.
  Rows that come from an M1 or M2 rule carry a caveat with that rate.
  The text of the rationale is cut at about 280 characters at a word boundary, and "..." marks a cut.
- **Track B (nutrients).** For each gene it takes every nutrient with a positive zero-prior score and the curated records, removes non-supplements (water, phosphate, ammonia, nickel, cobalt, and endogenous phosphorylated or nucleotide cofactors such as NAD/NADP, AMP, CoA, DHAP, PRPP, and sugar phosphates while keeping supplementable precursors such as nicotinamide), merges anomers, hydrates, and mineral salts so duplicates do not crowd out distinct nutrients, and keeps at most 12 per gene.
  The Track B tiers are not the Track A tiers: Tier A is a zero-prior score of 0.45 or more, Tier B is below that, and Tier C is a structural metal capped by a rule.
- **Per-gene summary.** One row per CDG gene with the counts of v3 and v4 leads, the top lead of each track, the protein architecture, the number of known disease missense variants and a suggested bench assay.
  The bench assay is chosen from the protein class and, for GPI anchor and dolichol disorders, from the disease category.
  No glycosylation biochemist has read these suggestions.
- **Scorecard.** A copy of `benchmark/results/v4_confirmatory_scorecard.csv`.

Every row says in its caveats that it is a computational hypothesis for the bench.

## 9 What the results show and do not show

The table gives, for each Track A model, the gene-specific gain, the top-10 recall (the share of covered true pairs, with the number covered) and the verdict.
Block B is spent; block C was scored once but was not blind.
The numbers are in `benchmark/results/v4_confirmatory_scorecard.csv`.

| Model | Block B (spent): gain / top 10 / verdict | Block C (sealed): gain / top 10 / verdict |
| --- | --- | --- |
| Metabolic engine | +0.093 / 20.2% of 99 / partly validated | -0.002 / 0.0% of 44 / not validated |
| Target and chaperone engine | +0.035 / 7.1% of 99 / not validated | +0.168 / 25.0% of 44 / validated on the secondary endpoint (MRR against popularity) |
| Pathway suppressor engine | +0.003 / 0.0% of 99 / not validated | +0.022 / 4.5% of 44 / not validated |
| Paralog and transcript engine | -0.002 / 0.0% of 99 / not validated | +0.009 / 0.0% of 44 / not validated |
| Combined stack with priors (`D_v4_approved_devonly`) | +0.042 / 28.3% of 99 / validated on the secondary endpoint (MRR against popularity) | +0.093 / 0.0% of 43 / partly validated |
| Combined stack, zero prior (`D_v4_approved_genespec`) | +0.115 / 24.2% of 99 / partly validated | +0.179 / 23.3% of 43 / validated on the secondary endpoint (MRR against popularity) |

How to read it:

- The only models with a passing verdict on block C are the zero-prior stack and the target engine alone.
  Their top-10 hits are direct drug-target matches: ezogabine for `KCNQ2`, amiloride and triamterene for `SCNN1B` and `SCNN1G`, alpelisib for `PIK3CA`, leniolisib for `PIK3CD` and `PIK3R1`, ruxolitinib for `STAT1`, everolimus for `TSC1`.
  For 27 of the 43 covered pairs (63%) the zero-prior score tied the true drug with more than 1,000 other drugs, which means it had no signal.
- The full stack with priors beats the popularity table on mean percentile rank on block C (0.279 against 0.373) but ranks none of the true drugs in the top 10, so it fails the enrichment gate.
- The metabolic engine is the one that produces 135 of the 142 mechanistic CDG leads.
  It has partial validation on block B, which is spent, and none on block C, which holds no metabolic disease.
  No unseen test supports the engine that produces most of the CDG leads.
  Inside the engine, 85 of the 142 mechanistic rows come from the M1 and M2 rules (hit rate 1.5% on the development and block B genes) and 42 from the Reactome-metabolite and approved product or cofactor rules (17.6%).
- The paralog and transcript engine produces 1,484 of the 1,626 drug rows (Tier C) and has no measurable skill on either block.
- Track B nutrients: on block B the nutrient stack `N_v4_nutr_devonly` covers 90 of 155 pairs, has top-10 recall of 43.3% and separates contraindicated pairs (p = 0.000457, 21 pairs), but its gene-specific gain of +0.020 falls to +0.009 after dropping two clusters and it ties the popularity table (0.126 against 0.123), so its verdict is "not validated".
  Block C holds no nutrient treatment, so the nutrient stacks have no unseen test.
- Safety separation passes for the combined stacks on both blocks (p = 0.000705 for the zero-prior stack on block C with 12 pairs, p = 9.2e-11 for the stack with priors on block B with 48 pairs).
  The suppressor and paralog engines do not separate contraindicated pairs.

## 10 Known limits

External rare-disease recall tests whether a method generalizes across known monogenic treatments; it does not show clinical benefit in CDG patients.
No v4 prediction has been tested at the bench or in patients, and no rank implies a dose or an exposure.
`C18orf32` (1 of 198 CDG genes) is absent from `gene_universe_v4.csv`, and `SMN1` (1 of the 44 block C pairs) is absent from `mendelian_druggable_universe_v4.txt`.
The release refits are trained on all non-CDG labels after confirmatory scoring and are evaluated only through the frozen dev-only models' scorecard.
`KNOWN_DEFECTS.md` lists the rest, and `TABLES.md` says what every column of the public tables means.
