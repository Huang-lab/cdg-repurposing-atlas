# How version 5 works, in plain English

This file says how the lists of version 5 are made and tested, without code.
The decisions were written down before any result existed, in [`benchmark/PROTOCOL_V5.md`](benchmark/PROTOCOL_V5.md), and every change since then is an amendment at the end of that file.
This work is for non-commercial research use only.
Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.
Nothing here was tested at the bench by this project, and no glycosylation biochemist has reviewed the lists.

## 1 What the package produces

For each of the 198 genes behind congenital disorders of glycosylation (CDG), and for each disease form of a gene (recessive, dominant, somatic, X-linked or not resolved), there is one list.
The list has three groups in a fixed order and a separate block.
Group 1 holds treatments that were used in patients with this condition, aimed at its cause, with benefit reported.
Group 2 holds treatments that worked in a laboratory model of this condition.
Group 3 holds treatments that a rule predicts, where the rule has a past record above a bar, or that supply a sugar to a nucleotide-sugar transporter.
The symptom block holds treatments aimed at a symptom, reported in patients identified by their genotype.
A separate table lists what was tried and did not help, what may harm, and what must be restricted.
Evidence comes first: a prediction never sits above something that was used in patients.

## 2 Why the unit is a gene and a disease form

Evidence does not transfer between forms of a disease.
The evidence for empagliflozin concerns the recessive form of `SLC37A4`, and raising the activity of `GNE` is the wrong idea for its dominant form; both are hypotheses for the bench.
So every piece of evidence is attached to the form that its source names, and a source that does not say which form it means is shown under every form of its gene with a warning.

## 3 The labels and what each may be used for

There are five sets of labels, and the protocol fixes the role of each before any result.

- The development labels (97 clusters of related diseases) and block B (51 clusters) are what the method was built on.
  Every number on them is in sample.
- Block C (24 clusters) was written before the version 4 engines were finished.
  It is used again as a regression check and is not blind.
- Block D is built once from the public database of drugs for inborn errors of metabolism (DDIEM), after everything else is frozen, and is scored once.
  It is the only blind test.
  It contains metabolic diseases only, and it never contains a gene of another block or one of the 198 CDG genes.
- The 33 curated CDG treatments are never used to fit, choose or tune anything.
  They are described, and the lists are checked against them, as described in section 9.

A cluster is a group of related diseases and genes, and a cluster is never split between building and testing.

## 4 The engines

Three programs propose drug leads, and two stored sets of results of version 3 propose nutrient leads.

- The metabolic engine looks at the network of reactions of the human cell and at the pathways of Reactome.
  It proposes inhibitors of enzymes upstream of what piles up, products and cofactors that the gene's reaction makes or needs, and small molecules that take part in the gene's pathways.
- The target engine looks at drugs that act on the gene's own protein or on its partners, and at chaperone-like binders.
- The suppressor engine looks at drugs that act on interaction partners, signed suppressors and complexes of the gene.
- The stored flux results of version 3 give nutrients that restore the objective that a gene knockout blocks, and drugs that lower a metabolite that piles up.
- The stored cofactor evidence of version 3 gives nutrients that are cofactors, binders, transported substances or products of the gene's protein, split by component and by metal against organic item.

The engines of version 4 were copied and fixed, one fault at a time, each fix with its own commit, a regression test and a table of what it did to the rules on the development and block B labels (`methods/ENGINE_CHANGES_V5.md`).
The faults were these.

- The metabolic engine gave different scores under different hash seeds.
- A drug that blocks a receptor was read as an activator.
- Forms of one drug were ordered in favour of forms that happened to be in the version 3 library.
- Vesicle-trafficking pathways were read as metabolism, which made perampanel a lead for three trafficking genes.
- Library rows that borrow the identifier of another drug inherited its mechanisms (cytidine took those of cytarabine).
- Acetate, the leaving group of every deacetylation, and the products of genes whose enzyme degrades its substrate were listed as supplies.
- An activator of a paralog was treated as an activator of the gene (carglumic acid for `CAD`).
- Nine hand-written CDG rows were added to the engine after reading earlier CDG outputs; they are now proposals to the evidence layer.

Every rule that was written or kept after seeing a known CDG answer is listed in `methods/MOTIVATED_BY_TRUTH.csv` with the answer that motivated it.

## 5 How a lead is scored

A rule is one layer of an engine, or one kind or component of the cofactor evidence, and the rule table lists 17 rules for drugs and 36 for nutrients.
For a rule, the record is the share of its leads on other genetic diseases that were a known treatment, shrunk towards the rate of its family of rules (supply, reduce, direct, indirect).
The shrinking uses ten imaginary leads at the family rate, so a rule that fired a few times cannot claim a large record.
A rule is tested when it has at least 20 leads in at least 8 clusters; an untested rule takes the rate of its family and says so.
When a lead of a gene in the building labels is scored, the cluster of that gene is left out of the counts.
The score of a lead is the best record among the rules that point at it, plus a tiny term for how high the engine put it inside that rule.
An item that a negative rule reaches (an upstream substrate that accumulates, a drug that works against the gene's own protein) is ranked below everything that no rule lists.
There is no fitted weight, so every row can carry the sentence "for other genetic diseases with a known treatment, n of N leads found by this rule were a known treatment; this is the rule's past record, not the chance that this lead works in CDG".

A predicted lead is shown only if its rule is tested and its record is at least 1 in 20, or it supplies a sugar to a nucleotide-sugar transporter (donor loading, which has helped patients with two CDGs).
Popularity never lifts a lead over the bar.
Two further display rules apply to predicted rows only: an item that is above the bar for more than 100 genes of the universe (glucose, nicotinamide, the nicotinamide and flavin nucleotides, coenzyme A and some metal salts) is not shown, because the record of a rule says nothing about it, and hormones are not shown, because they are not supplements and their effects reach far beyond the gene.
Neither rule changes a score or touches an evidence row.

## 6 Donor loading

Some CDG genes carry a sugar-donor molecule into the Golgi or use it.
Giving the sugar from which the cell makes that donor (galactose for the carrier of UDP-galactose, fucose for the carrier of GDP-fucose) has helped patients with two CDGs.
The classes are read from reaction data, not chosen by gene: transporters from the stored transport reactions, transferases from the genes that use a nucleotide sugar as a substrate.
A sugar is disqualified, and becomes a tried-or-avoid row, when the gene sits on the route that makes the donor from that sugar (galactose for the genes of the Leloir route, mannose for `PMM2` and `GMPPB`, fucose for `FCSK`), when the gene only regulates the pathway (`GMPPA`), and for dominant or gain-of-function forms.
Only transporter donor loading is shown in the main list; donor loading of transferases is kept in the package and not shown.
Every such row says that it needs some working protein and that no test on other diseases supports it.

## 7 The choice between rankers

Three rivals of the default ranker were compared on the development and block B labels, by nested cross-validation over clusters with five seeds (`benchmark/results/rivals/RIVALS_V5.md`).
The default stays unless a rival beats it by more than one standard error and keeps a safety AUC of at least 0.65.
The default stays on both tracks.
On drugs the rival with two fitted weights per rule is 0.004 higher (a difference that is inside the noise) and does not reach the safety floor; on nutrients it is clearly worse.
The safety AUC of the default itself is 0.64 for drugs and 0.60 for nutrients, so the ranker is not what protects a reader: the safety layer and the tried-or-avoid table are.

## 8 The blind test on unseen diseases

Block D is built from the public DDIEM file at a pinned commit, after the freeze record is committed, in one command with no pause and no hand edit.
The builder first checks the hash of the file and runs a structure check that prints counts only; if the file is not what its schema promises, the run stops and the result is "block D could not be built".
A procedure that names a disease, crossed with its drugs and with the genes of the disease, is a unit.
Diseases that share a gene or a protein complex with any other block or with the 198 CDG genes are left out, as are the ten diseases that the DDIEM ontology gives as examples.
A pair is a true treatment when its procedure is a replacement, a supplement, an activity change or a functional complement, is backed by clinical evidence, and records an effect on a phenotype of the disease and no failure; items are matched to the libraries by identifier first and by exact name second, never by similarity.
Every registered model is scored once with the frozen scorer, with 10,000 bootstrap draws over clusters and 10,000 shuffles of genes.
The registered test needs the verdict "validated" (or validated on the secondary endpoint), at least 20 covered pairs, a shuffle p value below 0.005 and a p value against the popularity table below 0.025.
At least 40 covered pairs in at least 25 clusters is confirmatory, 20 to 39 is low power, and fewer is inconclusive; no pairs are added afterwards.
Block D is unseen for disease and gene, not for drug, and it holds metabolic diseases only, so it tests the supply, flux and cofactor rules and not the direct-target rules.

### What block D showed

Block D was built and scored once, after the freeze.
It holds 36 labelled pairs in 15 groups of related diseases.
The models covered 21 of them on the drug track (12 groups, a low-power test) and 16 on the nutrient track (6 groups, too few to judge).
The primary model did not pass its registered test on either track.
On the drug track the scorer's verdict was "not validated", and on the nutrient track it was "inconclusive for power".
A table of well-known drugs and nutrients ranked the covered pairs better than the primary model on both tracks: most of the covered true treatments are items that are also known treatments of many other genetic diseases, and the primary model has no term for how well known an item is.
Block C, which is not blind, passed as a regression check on the secondary endpoint.

The rules listed few leads on these genes, so block D hardly tested them.
For the genes of block D that have a known treatment, the rules listed 3 of the 25 known drug treatments and 1 of the 18 known nutrient treatments.
The flux rules listed no lead there at all.
A lead that a rule listed was a known treatment in 3 of 96 cases on the drug track and in 1 of 38 on the nutrient track, about 76 and 26 times as often as a random pick from the library, and most leads are still not in the database, which is not the same as not working.
The leads that the lists show had no hit on block D (none of 4 on the drug track and none of 14 on the nutrient track), and the only hits among the leads above the bar were generic metabolites that the display rule leaves out (1 of 2 and 1 of 11).
These numbers are too small to change a rule that was fixed before block D existed, and the rule is unchanged.
No rule family left the main list, because no family met the rule: it needs at least 30 scored pairs, a hit rate below 1 in 20, and an exact test that rejects a true rate of 1 in 20, which takes at least 59 scored pairs with no true treatment.
The largest family had 57 scored pairs, so staying in the list does not show that a family works.

Two checks of better than chance answer differently.
The scorer's shuffle test treats every true treatment as independent and gives p below 0.0001 on both tracks.
When each group of related diseases counts once, the p value is 0.001 on the drug track and 0.04 on the nutrient track.
The interval of the average position on the drug track runs from 0.34 to 0.50 and its upper end, 0.5003, is a hair above chance, which fails the skill check of the scorer.
The primary model also does not beat the table of well-known drugs, so the verdict is not "validated".
The safety order puts a contraindicated pair below a known treatment in 63 percent of comparisons on the drug track and 59 percent on the nutrient track (50 percent is chance), measured on the development and block B labels with groups of related diseases as the unit.
Against the version 4 ranker on the same pairs the differences were small, and the test does not show that version 5 places true treatments better.
On the nutrient track the interval of the difference excludes zero in favour of version 5 (from -0.0016 to -0.0002), and the gain is 0.0007 of the library.

What this means for the lists: the strength of version 5 is the evidence layer, where treatments used in patients and rescues in laboratory models come first with checked sources, and not the ranker of predicted leads.
Every predicted row says that it is a prediction, and quotes the past record of its rule and what block D showed.
The side analyses are in `benchmark/results/SIDE_ANALYSES_V5.md`, and every change to a frozen file after the freeze is in `benchmark/POST_FREEZE_LOG_V5.md`.

## 9 The evidence layer

Evidence comes from three places.

- The records of earlier rounds (the curated treatments, the benchmarks, the ranked candidates, the shortlist and the literature check of version 3) were put into one table, each source row mapped to study design, direction, outcome, scope and typed negative evidence, with the evidence level (E0 to E5) derived by a written rule.
- A harvest of PubMed and ClinicalTrials.gov by gene, protein and disease names, with generic treatment words and no drug name, blind to every lead.
  The queries never hold a library name, and a symbol that has other meanings is searched only together with its protein or disease names.
- Separate model graders read batches of those records.
  A grader sees the gene and form, the records and the rubric, never a lead, the curated set or another grader, and writes one row per intervention with a quote of at most 25 words that a script must find verbatim in the record.
  Every record that the first grader gives an E3 or higher, or a negative row, is graded again by an independent second grader, and disagreements go to a third.
  A calibration set of 16 pairs from version 3 gates the reading of the results.
  The graded harvest is opened only after the freeze, so it can serve as a CDG-specific test of the rule families.

Every cited record is checked by script: the identifier resolves, it is not retracted, and its title or abstract names the gene or its disorder.
The check does not show that a record says what a row claims, and the tables say so.

Only harm, futility in a controlled trial and a documented mechanistic reason move a pair to the tried-or-avoid table.
Non-response in some patients and no effect on one organ are notes on the row, and conflicting evidence is its own state.

### What the grading produced

The first pass read 3,989 records in 70 batches and wrote 716 rows that passed the hard checks; one more row was demoted to a mention and none was dropped.
579 of the records have a row, and the other 3,410 say nothing about an intervention.
The second pass read the 493 records that had a row at level E3 or higher or a negative row, and the third pass read the 102 records on which the first two passes disagreed.
The calibration gate passed: all 8 positive pairs reached E4 or higher and all 8 nonsense pairs stayed at E1 or lower.
Where the passes agree on an intervention, its direction and its type of negative evidence, the row of the first pass is taken, with the lower level when the levels differ by one step.
Where they disagree, the row of the third pass is taken if one of the others supports it, and a row that nobody supports becomes a mention.
The merged table has 698 rows for 112 genes and 509 records, 527 of them at level E3 or higher and 93 with a typed negative.
The graders are agents that were told to read only their batch, and a few listed the folder of their output once and saw only file names (`KNOWN_DEFECTS.md`).
The table is `evidence/evidence_graded_v5.csv.gz`, the rules of the merge are in `evidence/grading/MERGE_NOTES_V5.md`, and the counts of the run are in `evidence/grading/grading_run_summary_v5.json`.

### From rows to the groups of a list

Rows are pooled by gene, disease form and item.
An item is a library item, a group of equivalent library items, a concept, or the name that the grader wrote.
A concept is a measure that records name in several ways and that no library holds as one item: the diet of galactosemia, the diet of hereditary fructose intolerance, the ion of magnesium, a stem cell transplantation, G-CSF and a few classes of drugs.
Two small tables, curated by the builder and not yet read by the owner, pool the synonyms (`evidence/graded_name_aliases_v5.csv` and `evidence/graded_concepts_v5.csv`), and a name that says no measure ("dietary measures") is general care and is counted by no group.
A pair is in group 1 when it has benefit in patients (a guideline, a trial with results, a cohort of five or more, or a case report) aimed at the cause, in group 2 when its best benefit is a laboratory model, and in the symptom block when the benefit in patients is aimed at a symptom.
A direction of "mixed" counts as a benefit and the row carries a note.
A pair with typed negative evidence goes to the tried-or-avoid table, except when its benefit is the stronger evidence.
The order of strength is a trial with results, then a cohort or a guideline, then a report of patients, then a laboratory model.
A pair whose strongest typed negative record is at least as strong as its benefit is a conflict, which is its own state, and the tried-or-avoid row says what the strongest record against it is.
A pair whose benefit is stronger keeps its group and carries the note "harm or no benefit also reported", and the owner approved this rule on 1 Dec 2026 when the first graded evidence showed that the older rule removed mannose for `MPI-CDG` from its list.
Evidence never crosses disease forms, and the five genes with two forms and graded rows were separated by the words of their records.

### The second reading

A second reader opened the records behind group 1 and the tried-or-avoid table and checked each claim against its record.
The reader added the phase 3 trial of aceneuramic acid and two registered trials as curated records and wrote forty plain sentences that state one fact of a record each.
A third reading did the same for group 2, group 3 and the symptom block and added more sentences, so that 75 sentences in all are on rows of the tables, 58 on rows of the lists and 17 on rows of the tried-or-avoid table.
It also set aside 26 evidence rows whose records do not bear them out, on 29 findings (one for each record of a row): the record is about another disease (5), it reports no gene test (3), it is not a model of this condition (15), it does not show the effect that the row claims (4) or the item names no drug (2).
Each finding has a reason in one plain sentence and a quote that a script found in the record, and a set-aside row reaches no group.
Ten rows of group 2 whose outcome is called clinical now say that it was measured in an animal model and not in people.
On 1 Dec 2026 the owner withdrew six predicted leads that the reader judged biochemically wrong or misleading and that the builder re-checked against UniProt and ChEMBL: haloprogin for `GALE`, iodide for `SLC26A2`, N-acetylglucosamine for `B4GALT1`, azelaic acid for `SRD5A3`, and calcium and calcium gluconate for `TMEM165`.
They are in no table, and the other predicted rows that the reader doubted stay in group 3 with their warning.
Every record of a sentence is on a list of checked sources, and a script found each quote in its record.
A sentence changes no group, level or order.
The quote of a tried-or-avoid row comes from a record of the row, from its strongest negative record when that one has a quote, and it can state the benefit or the design and not the negative result.
A row that rests only on a rule of this project says so.
A predicted lead that supplies the product of a gene is not shown for a form that is a gain of function (sialuria), and one disqualified pair of the donor module was withdrawn after it was checked against UniProt.
An approval that is not confirmed says whether the item was not looked up or ChEMBL does not show phase 4.

### What the lists contain

Group 1 has 44 rows for 29 genes, group 2 has 97 rows for 61 genes, group 3 has 15 rows for 8 genes and the symptom block has 88 rows for 44 genes.
The tried-or-avoid table has 39 pairs for 27 genes, 14 of them conflicts.
For 103 of the 198 genes there is no row in any group.
Of the 44 rows of group 1, 29 rest on the graded literature alone, 11 on the graded literature and a curated record of version 3, and 4 on a curated record alone.
Of the 44 rows of group 1, 43 have the safety grade S3 (caution) and 1 has S2, because a missing label or intake reference counts as caution, and 21 of them have no grade at all because their item is in no library.
Every one of the 12 treatments that the project curated is in group 1 or group 2.
That check carries no weight as a test, because the curated treatments are among the inputs of the evidence layer.

### The literature test and the retrodiction

The protocol asked the graded literature one more question: do the leads of a family of rules have more evidence on the CDG genes than the same items have on other CDG genes?
The question was fixed before the graded literature was read, and the answer is a description and never a blind test, because some rules were written after a known CDG answer was seen.
A family is confirmed when the share of its leads with evidence in a model or in patients is at least 0.10 higher than the share of its controls and a one-sided exact test gives p below 0.05.
No family was confirmed.
The supply family had evidence for 1 of 140 leads against 6 of 8,595 control pairs, the reduce family for 0 of 202 against 5 of 13,286, the direct family for 0 of 35 against 1 of 2,053, and the indirect family for 1 of 156 against 2 of 3,642.
The largest difference in the shares is 0.0064, far below 0.10.
The test says almost nothing for or against a family, because it has almost nothing to compare: the graded literature holds 282 pairs of a gene and an item that count as evidence and are not curated, only 85 of them carry a library identifier that a lead can match, and 2 of those 85 are a lead of a family.
The retrodiction asks whether the frozen ranker would have listed the curated treatments that are positive.
Of the 22 items of those treatments, 19 are in a library of a track, 10 are leads of some rule, 3 are above the bar and 3 would be shown by the display rule, and 2 of those 3 would be shown only through donor loading, a layer that was drawn from the curated successes.
None of the 3 is a predicted row in the final lists, because each has a treatment in patients in group 1.
The ranker scores a ChEMBL parent, so mannose, galactose and glucose are one lead, and the lead for mannose on `MPI` is listed as glucose, which the display rule hides as a generic metabolite.
Taking a whole family of treatments out of the training labels changes the status of two items only (mannose for `MPI` and galactose for `PGM1`, which would be shown), and it cannot change which rules fire.
Resampling the training groups of diseases 1,000 times, 12 of the 36 shown leads that have a rule record keep their best rule above the bar in at least 95 percent of the resamples, and the least steady is haloprogin on `GALE`, above the bar in 83.3 percent.
The report, with the definitions, the sensitivity rows and the table of every curated treatment, is `benchmark/results/CDG_LITERATURE_TEST_V5.md`.

## 10 The safety layer

Every row gets a grade from structured public data only, by fixed rules, and no safety sentence is written by a model.
S1 is a nutrient with a human-use basis and no hazard; S2 is an approved medicine with a single-substance label and no trigger; S3 is caution, with the reason stated (a boxed warning, a narrow margin, a label warning that matches an organ this condition affects, a warning for children, a nutrient hazard, a class such as an anticoagulant with a clotting problem); S4 is an excluded class and applies to predicted rows only.
A missing label or intake reference is its own state and counts as caution, never as "no warning".
The sources are the US drug labels (openFDA, single-substance labels only), ChEMBL boxed warnings, the FDA liver-injury ranking, intake limits, and the organs each gene and form involves according to the Human Phenotype Ontology.
The grade orders the predicted group only and never reorders groups 1 and 2; a predicted row with a boxed warning and a matching organ leaves the main list.
A grade summarizes label-level information from US labels and implies no dose.

## 11 What each page and table says

[`TABLES.md`](TABLES.md) lists every column.
The explorer page shows start, a gene finder, a page per gene and form, the tried-or-avoid table, the test results with the blind block first, how the safety grades are made, and the methods and sources with plain download links.
Every number on a page carries what limits it, links go only to PubMed, a DOI or a trial registry, and nothing external is loaded.

## 12 Where to read more

- [`benchmark/PROTOCOL_V5.md`](benchmark/PROTOCOL_V5.md): every decision, and every amendment with its date.
- [`methods/ENGINE_CHANGES_V5.md`](methods/ENGINE_CHANGES_V5.md): each engine fix with its before and after table.
- [`CHANGES_FROM_V4.md`](CHANGES_FROM_V4.md): what changed from version 4 and what it did to the results.
- [`KNOWN_DEFECTS.md`](KNOWN_DEFECTS.md): the limits that remain.
