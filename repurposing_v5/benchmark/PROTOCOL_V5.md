# Protocol of version 5 (`repurposing_v5`)

Version 1.0, written on 30 Nov 2026 before any version 5 engine, ranker, label block or result exists.
This file fixes every decision that could be tuned after a result is seen.
A change is a dated amendment at the end, written before the result that it could affect is seen, and the result as registered here stays the primary one.
This work is for non-commercial research use only.
Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.

## 1 Question and what counts as success

Two questions are asked, and they are kept apart.

1. For each of the 198 CDG genes and each disease form of a gene, which approved drugs and supplementable nutrients have evidence in patients or in laboratory models of that condition, and which predicted leads come from rules that have a track record on other genetic diseases?
2. Do the rules behind the predicted leads work on genetic diseases that none of them was built or tuned on?

Question 2 is answered only by the registered test of section 7 on block D.
Whatever that test shows is reported, and a rule family that fails keeps no place in the main list.
Nothing in this protocol tests a lead in CDG cells or patients.

## 2 Label blocks and their roles

| Block | What it is | Role in version 5 | Who may read it |
| --- | --- | --- | --- |
| `dev_v4` | 97 clusters, 170 genes, 328 approved-drug and 217 nutrient positives | development: frozen models are fitted on it; every number on it is in sample | everyone |
| `v3_B_regression` | 51 clusters, 65 genes, 99 approved-drug and 90 nutrient positives | spent in version 3 and again in version 4; development for version 5, together with `dev_v4` | everyone |
| `sealed_C` | 24 clusters, 30 genes, 44 approved-drug positives and 12 contraindicated pairs, no nutrient | used and not blind: its labels were written before the version 4 engines were finished; scored once for the frozen version 5 models as a regression check, and used afterwards in the release refit | the scoring runner, the release builder, the hash checks, and the block D builder (gene and cluster columns only) |
| `sealed_D` | built from DDIEM after the freeze (section 6) | blind, scored once | the block D builder and the scoring runner |
| curated CDG set | 33 rows of `repurposing_v3/shared/truth_set.csv` | never used to fit, select or tune a frozen model; used for description only (section 8.3) | everyone |

Frozen models are fitted on `dev_v4` and `v3_B_regression` only.
Block C and block D are never used to choose a setting.
The version 4 verdicts on block C and block B stay as they are.

## 3 Libraries and universes

The libraries are those of version 4 and are not changed: `L_drug_approved_v4` (4,355 ranked items from 4,375 rows) and `L_nutr_clean_v4` (1,045 ranked items from 1,078 rows), with `equivalence_v4`.
The scored gene universe of version 5 is the version 4 universe plus the symbols that the version 4 symbol filter dropped (`C18orf32` and `SMN1` among them).
The drug track ranks the drug library and the nutrient track the nutrient library.
An item that is in both libraries is scored in both tracks.
A pair is covered when its item is in the library and its gene is in the scope of the model; recall figures are shares of covered pairs.

## 4 Models

### 4.1 Engines

Three engines are re-issued with documented faults fixed: `metabolic_drug_v5`, `target_chaperone_v5` and `suppressor_drug_v5`.
Each is first copied with only its paths changed and must give the version 4 `scores_long.csv.gz` byte for byte (see amendment 1 for the metabolic engine).
Then one commit per fault, each with a regression test and a before-and-after table on the development and block B labels (`methods/ENGINE_CHANGES_V5.md`), and no other rule is edited.
The faults are: the activator text test that also matches antagonists (item 25 of the version 4 list of defects), the tie-break by membership of the version 3 library (14), the dependence on hash order (22), the copying of mechanisms across stereoisomers (26), the Reactome root read as metabolic (27), a product that is a leaving group or a by-product, and the paralog rule that treats `CPS1` as a paralog of `CAD`.
The hand-written CDG gap-fills leave the engines.
The transcript and paralog engine is not carried forward.

### 4.2 Mapped engines

The stored scores of the version 3 flux bypass engine, the flux accumulation engine and the per-component cofactor evidence are mapped to version 4 item identifiers and used as further rules.
They are inputs and are not rerun.

### 4.3 Rules, families and the rule table

A rule is an engine layer group, or a cofactor evidence component, as listed in `benchmark/stack_v5/rules_v5.json`.
Each rule has a family: supply, reduce, direct, indirect or negative.
The rule table is frozen before block D exists.
Cofactor evidence is split by component and by metal against organic cofactor, and reaction adjacency is counted once.

### 4.4 The record of a rule

For a rule r, `n_r` is the number of scored pairs and `h_r` the number of those that are a true treatment, counted as in `layer_hit_rates.py` of version 4: a pair is a gene and a ChEMBL parent (or the library identifier where there is none), scored with a positive score, on a gene that has at least one labelled approved drug or nutrient in the training labels, and a true treatment is a label `positive_strict` or `positive_weak` for that gene and parent.
Pairs with any other label, or none, are not hits.
The family rate `q_f` pools the rules of the family.
The record of a rule is `p_r = (h_r + 10 q_f) / (n_r + 10)`.
A rule is tested when it has at least 20 scored pairs in at least 8 clusters; an untested rule takes the record of its family and is labelled untested.
When a pair is scored, the counts leave out the cluster of its own gene.
When a pair of a gene outside the training labels is scored (block D, block C, the CDG genes), all training clusters count.

### 4.5 The ranker K1 and its rivals

The default ranker K1 has no fitted weight.
For a gene and an item, `R` is the set of positive rules that fire and `N` the set of negative rules that fire.
If `N` is not empty, the item is ordered below every unlisted item, by the strength of its negative rule.
Otherwise the score is the best record among the rules in `R`, plus `1e-4` times the item's order inside that rule for the gene (1 for the engine's strongest, falling to 0), so that ties inside a rule are broken by the engine's own order.
An item that no rule lists is unlisted and ties at 0.
The primary model of each track is K1 in this form, with no popularity term, because this is the order that the CDG lists show.
The second model of each track adds a popularity tie-break for unlisted items only: `1e-9` times the log of one plus the number of training clusters in which the item is a positive, leaving out the cluster of the gene.
Popularity never raises an item above one that a rule lists.

Rivals are compared with K1 on the development and block B labels only: K0 (the version 4 encoding, one fitted weight pair per engine, on the fixed engines), K1b (K1 with the noisy-OR of the best records of the families instead of the maximum) and K2 (the sign-constrained pairwise fit of `repurposing_v4/benchmark/stack_v4/stack_v4.py` with a listed term and a strength term per rule).
The comparison is the cluster-balanced mean reciprocal rank of the gene-specific order, in nested 8-fold cluster cross-validation with 5 seeds (the seeds are 20261130 and the four that follow it).
K1 stays unless a rival wins by more than one standard error of the paired difference (cluster bootstrap, 2,000 resamples), and among rivals that do, the one with the fewest fitted weights is taken.
A rival must also keep a cross-validated safety AUC of 0.65 or more (the share of contraindicated pairs ranked below true treatments).
The curated CDG set plays no part in this choice.

### 4.6 The bar for a predicted lead

A predicted lead is shown in the main list only if its rule is tested and its record `p_r` is at least 0.05, or it comes from the donor-loading layer of section 4.7.
Popularity never lifts a lead over the bar.
After block D is scored, a rule family leaves the main list if it has at least 30 scored pairs on block D, its hit rate there is below 0.05, and a one-sided exact binomial test of a true rate of 0.05 or more gives a p value below 0.05; otherwise it stays.
The result is reported either way.

### 4.7 Donor loading (a CDG-specific idea outside the benchmark)

Donor loading raises the supply of a sugar donor by giving its salvageable precursor to a nucleotide-sugar transporter or a transferase that uses that donor.
Its classes are derived from `evidence_v1kinds_long.csv.gz` (kind `precursor_of_transported`) and `reaction_participants.csv.gz` (EC classes 2.4, 2.7.8 and 2.8.2) of version 3, not by choosing genes.
A precursor is disqualified when the gene lies on the precursor's own activation route, when the gene is a regulator of the donor pathway, and for dominant or gain-of-function forms; those pairs become avoid rows.
Only transporter donor loading, which has helped patients with two CDGs, is shown in the main list; donor loading of transferases is kept in the package and is not shown.
Every such row says that it needs some working protein and that no test on other diseases supports it.
Rules that were written because of a known CDG answer are listed in a `MOTIVATED_BY_TRUTH.csv` with the answer that motivated them.

## 5 Tracks and the models scored once on a sealed block

Two tracks are scored: the drug track and the nutrient track.
Block C has no nutrient treatment, so the nutrient track is scored on block D only.
Per track, these models are registered, and the list is closed at the freeze:

1. P1, the primary model (K1 without popularity).
2. P2, K1 with the popularity tie-break.
3. The frozen version 4 rankers of the track (`D_v4_approved_devonly` and `D_v4_approved_genespec`; `N_v4_nutr_devonly` and `N_v4_nutr_genespec`), so that both versions meet the same unseen block.
4. Each engine or evidence source alone, and K1 with each one left out in turn.

## 6 Block D

### 6.1 Source and pin

Block D is built from DDIEM (Drug Database for Inborn Errors of Metabolism), file `data/ddiem-data.2021-07-04.rdf` at commit `ab6845d2e53c229a565d9c8b31e72367cb2b5e73` of `bio-ontology-research-group/DDIEM` (2,219,471 bytes, git blob `bf71d119fc2cd7eaf66f8c5ef386a9076dccf883`).
The licence is stated as CC BY 4.0 in the README and as unspecified by the GitHub licence field; both are recorded.
No DDIEM data row has been read before the freeze (section 13).

### 6.2 What the builder does

The builder `benchmark/truth_v5/build_block_D_v5.py` is written and tested only on a synthetic file made from the schema `ddiem.shex`.
It runs once, after the freeze, with no hand edits and no pause.

1. It downloads the pinned file, checks its blob hash and stops if the hash differs.
2. A label-free structure check prints counts and stops the run, before any label is written, when the file is not what the schema promises: fewer than 150 diseases, fewer than 200 drugs, fewer than 300 procedures that name a drug, fewer than half of the drugs with any identifier, a shape violation, or fewer than 50 procedures that its evidence rule below classes as clinical.
   The same check prints the counts of the class and evidence types that it found, and no gene, drug or outcome.
3. The unit is a procedure that names a disease, crossed with the drugs it names and the genes of the disease.
4. Left out: every disease that has a gene in `dev_v4`, `v3_B_regression`, `sealed_C` or the 198 CDG genes, and every disease whose identifiers or label contain one of the ten OMIM disease numbers that comments of the DDIEM ontology file give as examples (162300, 227810, 232400, 234500, 248360, 261600, 602522, 606785, 608643 and 611283).
5. Clusters are the connected components of the graph of diseases and genes, merged where genes share a ComplexPortal complex.
6. A procedure is clinical when it carries an evidence class that is `ECO:0007121` (clinical study evidence used in manual assertion) or `ECO:0006017` (author statement supported from a referenced clinical study).
   Animal (`ECO:0000179`), cell-based (`ECO:0001565`) and curator-inference (`ECO:0000305`) evidence is not clinical.
   An evidence class that is not listed here counts as not clinical and is counted.
7. A pair is a positive when its procedure is of class metabolite replacement, dietary supplementation, activity modification (any child class), or functional complementation (any child class), is clinical, and has at least one recorded effect on a phenotype of the disease and no "failed to contribute" statement; it is `positive_strict` when two or more distinct clinical evidence records support it, and `positive_weak` otherwise.
   The exact meaning of the property that links a procedure to a phenotype was not verified before the freeze; it is read as a recorded effect on that phenotype.
8. A pair is `no_benefit` when it has a "failed to contribute" statement and no phenotype effect.
   A pair with both is dropped and counted.
   Symptomatic procedures are not counted.
   Dietary exclusions go to an exploratory avoid set that is not scored.
   No `contraindicated` label is built from DDIEM, so the safety gate G5 is not assessable on block D by design; the safety evidence of version 4 stays on blocks B and C.
9. Items are mapped to library identifiers by identifier first (ChEBI, PubChem compound, DrugBank through a hashed bridge table), then by exact equality of the lower-cased, salt-stripped name to a library name or ChEBI synonym.
   There is no fuzzy matching.
   Rows that do not map are dropped and counted by reason, and are never fixed by hand.
10. It writes `truth_v5_sealed_D.csv` in the columns of `truth_v4_dev.csv`, its sha256 to `shared/SEALED_D_HASHES.txt`, and a report of counts, and then the scoring runner scores every registered model once.

### 6.3 Coverage rule, per track

At least 40 covered positives in at least 25 clusters is confirmatory.
From 20 to 39 covered positives is reported as low power.
Fewer than 20 is "inconclusive (power)".
Block C is never pooled with block D, and no top-up or second source is added afterwards.
If the structure check stops the run, the result is "block D could not be built", the reason is reported, and the version 5 models are described as not tested on unseen diseases.

## 7 Gates, verdicts and the registered test

The scorer is the frozen version 3 scorer through `repurposing_v4/benchmark/harness/score_v4.py` (10,000 bootstrap draws over clusters and 10,000 gene shuffles, seed 20261130).
The gates G1 to G5, the effect floor of 0.02 and the verdict words are those of section 6 of `repurposing_v4/METHODS.md` and are not changed.
A track has passed its registered test only when all of these hold on block D for its primary model P1: the scorer's verdict is "validated" or "validated on the secondary endpoint (MRR against popularity)", at least 20 pairs are covered, the gene-shuffle p value is below 0.005, and the p value of the comparison with the popularity table that the verdict rests on is below 0.025 (a Bonferroni split over the two tracks).
The word "validated" alone is kept for the full verdict.
Every other model is reported with the same numbers and has no pass of its own.

Registered side analyses, all descriptive with intervals:
the hit rate of leads above against below the bar on block D (the test of the bar itself);
the paired difference to the frozen version 4 ranker on the pairs that both cover;
the record of each rule on block D against its record on the development labels;
a cluster-level permutation null and a cluster-bootstrap safety AUC, because the scorer's shuffle and Mann-Whitney tests ignore clusters.

## 8 The CDG evidence layer and the CDG literature test

### 8.1 What is collected

For every gene and disease form, the evidence layer collects what has been tried in patients or in laboratory models: from the curated version 3 records and from a harvest of ClinicalTrials.gov, PubMed and Europe PMC by gene, protein and disease names with treatment terms, blind to every lead.
Graders are separate agents that see the gene and form, the record and the rubric of `repurposing_v3/litcheck/RUBRIC.md`, and never a lead, the curated set or another grader.
Each row is stored with its study design, direction, kind of outcome, scope (cause, symptom, or general care), number treated, variants concerned, type of negative evidence, record identifier and a quote of at most 25 words.
Every row at model level or above and every negative row is graded twice, with a third grader for disagreements.
The 16 calibration pairs of version 3 gate the reading of the results: at least 6 of 8 positives at E4 or higher and at least 7 of 8 nonsense pairs at E1 or lower; if the gate fails, the table is reported as unreliable.

### 8.2 Hard checks by script

The identifier resolves and the title matches (similarity of at least 0.85), the quote is found in the stored record, the quote names the intervention and the record names the gene or its disorder, and no citation is written from memory.
A row that fails a check is a mention at most, or is dropped.

### 8.3 The CDG literature test and the retrodiction

The rule modules are frozen at the freeze of section 11, before the graded harvest is read.
After the freeze, for each rule family, the share of its leads on harvested genes that have evidence in a model or in patients (E3 or higher, not among the 33 curated rows) is compared with the same items on other CDG genes (the controls), by a one-sided Fisher exact test and a gene-level bootstrap of the risk difference.
A family is "confirmed" when the risk difference is at least 0.10 and the p value is below 0.05, and "not confirmed" otherwise.
The retrodiction of the 33 curated treatments by the frozen model, which has seen no CDG label, is reported with whole treatment families left out in turn and with every rule that was written because of a known answer flagged.
Neither analysis is a blind test.

## 9 The safety grade

Every row of the CDG lists carries a safety grade built only from structured public data, by fixed rules (`shared/safety_v5/SAFETY_RULES_V5.md`, written before the lists are built).
S1 is a nutrient with a human-use basis and no hazard; S2 is an approved medicine with a single-substance label and no trigger; S3 is caution with the reason stated; S4 is an excluded class and applies to predicted rows only.
A missing source is its own state and counts as caution, never as "no warning", and a class rule never deletes an evidence row.
The grade does not reorder groups 1 and 2; it orders rows inside group 3.
No safety sentence is written by a model.

## 10 The CDG lists

For each gene and disease form there are three groups in this order, and a separate block.

1. Group 1: used in patients with this condition, aimed at its cause, with benefit reported and no typed negative evidence.
2. Group 2: worked in a laboratory model of this condition.
3. Group 3: predicted, by a rule above the bar of section 4.6 or by donor loading of transporters.
4. A separate block: treatments aimed at a symptom, reported in genotyped patients.

Inside groups 1 and 2 the order is the evidence level, then the study design, then the K1 score, then the name.
Inside group 3 the order is the safety grade (S1 and S2 before S3), then the K1 score of the frozen model that block D tested, then the name.
A predicted row with a boxed warning and a matching organ flag leaves the main list.
Only harm, futility in a controlled trial and a documented mechanistic reason move a pair to the tried-or-avoid table; non-response in some patients and no effect on one organ are notes on the row, and conflicting evidence is its own state.
A gene with no lead that meets the bar says so, and the number of such genes is published.

## 11 Order of operations and the freeze

1. This protocol is committed first.
2. The engines are reproduced and fixed, the rule table and the ranker are built and chosen on the development and block B labels by section 4.5, and the donor-loading layer, the curated rule module and the tables that need no label are built.
3. The block D builder and its synthetic test file are written and tested.
4. `benchmark/freeze_and_score_sealed_D.py --freeze` writes `PROTOCOL_FROZEN_V5.json`: the sha256 of this protocol, the engines and their scores, the version 3 inputs used, the rule table, every registered model and its scores, the record and bar tables, the scorer, the block D builder and its synthetic file, the pinned DDIEM identifiers, the CDG table builder, the curated rule module and the lock file.
   The freeze is committed before anything else happens.
5. The single command that builds block D and scores once is run (section 6.2); it writes a marker that makes a second run refuse, and the marker is committed.
6. Only then are block C scored once for the version 5 models, the release refit made on all labels, the graded harvest read, and the CDG tables built.
7. A later change to the builder or to a rule is a dated amendment; the result as registered stays primary.

Tests keep this order: no block D file exists at the freeze commit, the scoring runner refuses a second run, the order of the primary model equals the order of the CDG lists, no gene symbol is written into engine or ranker code outside a short list, no code except the block D builder (gene and cluster columns), the scoring runner, the release builder and the hash checks reads block C, and the safety grade is a pure function of committed inputs.

## 12 What this protocol cannot remove

The authors know textbook treatments, so a rule can be shaped by what is known; rules instead of hand-picked pairs, a freeze before any contact with block D and a list of truth-motivated rules reduce this and do not remove it.
Block D is unseen for disease and gene and not for drug, and DDIEM was last updated in 2021.
Block D is metabolic only, so it tests the supply, flux and cofactor rules, and the direct-target rules keep only block C, which is not blind.
The builder cannot be checked against the real file before the freeze, so a misreading of its structure can lower the power of block D; the structure check stops the run before any label is written when the file is not what the schema promises.
Evidence levels come from titles, abstracts and trial records read by model graders and not from full texts.
Nothing here has been tested at the bench, and no glycosylation biochemist has reviewed the lists.

## 13 Contact with DDIEM before the freeze

On 30 Nov 2026 the schema file `ddiem.shex`, the ontology file `ddiem.owl` (class names, and the comments that give ten OMIM disease numbers with an example treatment each; those diseases are left out of block D), the README, the licence file, the list of file names and sizes of the repository, the first line of the CSV export (column numbers only), the DDIEM paper and the labels of the ECO terms it names were read.
No data row of the RDF file or of the CSV export was read or shown, and the RDF file has not been downloaded.

## 14 Amendments

### Amendment 1 (30 Nov 2026, before any engine fix other than the one it describes was applied, and before any version 5 result exists)

The copy of the metabolic engine did not reproduce the frozen version 4 scores: under every hash seed tested it gave a different score for 35 pairs of one drug (ubenimex), and its hits file depended on the seed.
The cause is the dependence on hash order that is fault 22 of the version 4 list of defects: the search meets reactions and metabolites in set order, and the score and the wording of a lead depend on what it meets first.
Sorting every set iteration (nine places) makes all seven runs identical, and the scores file then equals the frozen version 4 file byte for byte; the hits file keeps its 290 rows, order, scores and layers and differs only in the wording of 7 rows.
The copies of the target and suppressor engines reproduced the frozen files byte for byte under every seed tested.
The reproduction criterion of section 4.1 is therefore met by the metabolic copy once the fault 22 fix is in, and that fix is the first change to the metabolic engine.
The hashes are recorded in `methods/REPRODUCTION_V5.json`.

### Amendment 2 (30 Nov 2026, before the harvest of section 8.1 was run, and before any version 5 result exists)

The search code of version 3 knew the identifiers of nutrients only, so it cannot recognise a drug in a record.
The harvest therefore takes the names and salt forms that it matches in the retrieved records from the version 4 libraries (`L_drug_approved_v4` and `L_nutr_clean_v4`).
The queries themselves hold only the names of the gene, its protein and its disease forms, with generic treatment words.
No lead of any model and no curated row takes part in the choice of what is retrieved.
Whether a gene symbol is ambiguous (another gene or a common word uses it, for example `PIGS`, `PIGF`, `GLS`, `NPL` and `CAD`) is decided by measurement on the first records that PubMed returns for the symbol, against a context lexicon of the official name, the disease names and generic glycosylation-disorder words.
These probes were retrieved without any lead.
A symbol that is called ambiguous is searched together with its protein or disease names and never alone.
The rule, its result for every symbol and the cases that it gets wrong are reported in `evidence/harvest/HARVEST_NOTES_V5.md`.

### Amendment 3 (30 Nov 2026, before the freeze and before any version 5 result on a registered track exists)

Section 4.1 lists the copying of mechanisms across stereoisomers (known defect 26 of version 4) as a fault to fix.
The rule that the plan named, giving a mechanism record only to the rows of one stereo group, was measured on the stored tables and not used.
It cannot tell another stereoisomer from the same drug written another way, so it would remove true mechanisms (acarbose, betaine, fluoxetine hydrochloride).
The fix uses the signal of the library instead: a row that is approved only through the skeleton match and carries the ChEMBL identifier of a different approved drug inherits none of that drug's mechanism or bioactivity records (33 rows).
The fix for a product that is a leaving group also covers the genes whose enzyme degrades its substrate (the curated list of version 3, 17 genes), as the plan stated.
Their products and their pathway participants are no supply lead, and acetate, acetic acid, hydrogen peroxide and urea are never a supply lead.
The fault list of section 4.1 is otherwise unchanged, and the measurements are in `methods/ENGINE_CHANGES_V5.md`.

### Amendment 4 (30 Nov 2026, before the freeze and before any version 5 result on a registered track exists)

Section 4.1 lists the paralog rule that treats `CPS1` as a paralog of `CAD`.
The pair is not removed by name.
The rule for a complex partner or a paralog no longer transfers an activator, stabiliser or opener from a paralog to a loss-of-function gene, because such a drug acts at a site that belongs to one protein.
The rule for a complex partner and the rule for gain of function (inhibitors) are unchanged.
This removes 13 pairs on 8 genes, among them carglumic acid for `CAD`, and loses no true treatment on the development and block B labels.

### Amendment 5 (30 Nov 2026, before the freeze and before any version 5 result on a registered track exists)

Section 4.7 derives the classes of donor loading from the participants of reactions and names the EC classes 2.4, 2.7.8 and 2.8.2 for the transferases.
The participants table of version 3 stores no EC numbers, so a transferase is a gene that uses a nucleotide sugar (UDP-, GDP-, CMP- or CDP- sugar) as a substrate, and the lead is the free sugar of that donor's family that the libraries hold, by exact name.
The route of a precursor is read from the participants as well: a sugar phosphate of the family, or a neutral sugar that a reaction without a nucleotide-sugar substrate takes up.
Two facts that the table cannot show are curated in `methods/curation_v5/rules_v5.py` with their reason: the epimerase of the Leloir route (`GALE`, galactose and lactose are restricted in its deficiency, PMID 21290786) and the regulator `GMPPA`, which has no reaction of its own.
The same rule gives avoid rows for genes that are neither transporters nor transferases but lie on a route (galactose for `GALK1`, `GALM` and `GALT`, mannose for `PMM2`, fucose for `FCSK`).
Only experimental transport reactions of the transporter table count.

### Amendment 6 (30 Nov 2026, before the freeze and before any version 5 result on a registered track exists)

The bar of section 4.6 works on the record of a rule, and the record of a rule says nothing about a single item.
Rules with a good record list a few items for hundreds of genes: glucose, nicotinamide, nicotinate, the nicotinamide and flavin nucleotides, coenzyme A and some metal salts.
A display policy is added for predicted rows only, and it is not part of any model that block D tests.
An item that is above the bar for more than 100 genes of the 20,012-gene universe (0.5 percent) in its track is flagged `generic_metabolite` in `benchmark/stack_v5/cdg_predictions_v5.csv`, and a flagged item is not shown as a predicted lead.
The K1 score of a flagged row is unchanged, the row stays in the table, and an evidence row for the same item and gene is never touched.
The cut was chosen from the distribution of breadth before any record on block D was seen: it flags 5 items of the drug track and 16 of the nutrient track.
The hit rate of flagged against other leads on block D is reported as a side analysis.

### Amendment 7 (30 Nov 2026, before the freeze and before any DDIEM data row was read)

The structure check of section 6.2 stops the run on a shape violation, and the shape file `ddiem.shex` lists no type besides the class of each node.
An export made with the OWL API adds the type `owl:NamedIndividual` to every individual, and that type carries no information about a label.
The builder therefore tolerates exactly that one extra type, and any other extra type is still a shape violation that stops the run.
The ECO class of a procedure is read from the types of the procedure, from the types of its evidence nodes and from an exact ECO identifier in an evidence node, because the shape file has no slot for it.
Both choices are written in `benchmark/truth_v5/BUILDER_NOTES_V5.md`, which also lists the other reading choices of the builder.

### Amendment 8 (30 Nov 2026, before the freeze and before any version 5 result on a registered track exists)

Five choices about the evidence layer and the tables are written down here, because they decide what a reader sees.
The check of a cited record (section 8.2) is made row by row by `evidence/verify_cited_records_v5.py`: the identifier resolves, the record is not retracted, and its title or abstract names the gene or a name of its disorder.
The records of earlier rounds carry no expected title, so the title similarity of section 8.2 is replaced for them by this test; a symbol with other meanings counts only together with a word of the protein name, and a short supplement lists the names of the disorders of `SLC35C1`, `PGM1` and `MAGT1` that the gene catalog lacks.
A record that fails the check for a row stays in that row with a visible flag, and is never called checked.
A registered trial without reported results is a ninth study design (E4 in the rubric); it belongs to no group, because group 1 needs a benefit that is reported.
Predicted leads that are hormones (an ATC code of the sex hormones, the pituitary, corticosteroid or thyroid groups, or a steroid hormone name) are not shown, in both tracks, because they are not supplements and their effects reach far beyond the gene; evidence rows are never touched.
The five sources that were read against their abstracts on 30 Nov 2026 for the tried-or-avoid pairs of `MAGT1` magnesium and of galactose and lactose in the galactosemias are written as curated additions in `evidence/curated_additions_v5.csv`.
Until a run exists the scorecard file has no rows, and the explorer then says that block D was not scored.
