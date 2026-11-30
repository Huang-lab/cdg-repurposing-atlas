# Known defects and limits of version 5 (30 Nov 2026)

Each item says what is wrong or missing, what it affects, and what was done.
Every figure comes from the files named in `README.md`, `METHODS.md` and `TABLES.md`.
An item is marked "re-derived" when its number was reproduced from the repository for this document.
This work is for non-commercial research use only, and every lead is a hypothesis for the bench and never a recommendation.
Nothing here was tested at the bench by this project, and no glycosylation biochemist has reviewed the lists.

## The blind test

1. Block D is small (re-derived).
   It holds 36 labelled pairs in 15 groups of related diseases and 25 genes.
   None of the 36 pairs has two clinical records, so every one is a "weak" positive in the words of the builder.
   The models covered 21 pairs on the drug track (12 groups, "low power") and 16 on the nutrient track (6 groups), and 16 is below the 20 that the registered test needs, so the nutrient verdict is "inconclusive for power".
   The result is reported as it is, and no pair was added afterwards.
2. The registered test failed on both tracks (re-derived).
   The primary model was "not validated" on the drug track: the upper end of the resampled interval of its average position is 0.5003, a hair above chance, and it does not beat the table of well-known drugs.
   A table of well-known drugs and nutrients ranked the covered pairs better than the primary model on both tracks.
   The version 5 ranker is therefore not shown to find treatments on diseases it has not seen.
3. Block D hardly tested the rules (re-derived).
   On the labelled genes of block D the rules listed 96 leads on the drug track and 38 on the nutrient track, and the flux rules listed none.
   They listed 3 of the 25 known drug treatments and 1 of the 18 known nutrient treatments.
   Block D holds metabolic diseases only, so it cannot test the direct-target rules at all.
4. The leads that the lists show had no hit on block D (re-derived).
   Of the leads above the bar, the ones that the lists show were a known treatment in 0 of 4 cases (drugs) and 0 of 14 (nutrients).
   The only hits above the bar were generic metabolites that the display rule of amendment 6 leaves out: 1 of 2 on the drug track and 1 of 11 on the nutrient track.
   The rule was fixed before block D existed and the numbers are too small to change it, so it is unchanged and the finding is reported on the pages.
5. Two tests of better than chance answer differently (re-derived).
   The shuffle test of the scorer treats the pairs of one group of diseases as independent and gives p below 0.0001 on both tracks.
   Counting each group once gives p of 0.001 on the drug track and 0.04 on the nutrient track.
   Both are shown on the test page, with the reason.
6. Block D is unseen for disease and gene, not for drug, and its source was last updated in 2021.
   Its labels are the labels of the database (DDIEM), and they were not read against the papers behind them: the plan to read the labels against their papers could not be carried out, because the label file of block D keeps the gene, the disease, the item and the class and not the identifiers of the papers.
   A wrong label would lower the power of the test, and the size of that effect is not known.
7. Block C is not blind.
   Its labels were written before the version 4 engines were finished, and it was used again afterwards.
   Its verdict "validated on the secondary endpoint" for the primary model is a regression check, and the scorecard leaves the registered test empty for it.
8. The development blocks are not in the scorecard.
   The models were fitted on them, so every number on them is in sample, and the page says that the tables hold no row of this kind.

## The ranker and the rules

9. The ranker has no fitted weight: a lead scores the past record of the best rule that lists it (re-derived).
   A rule with fewer than 20 leads in 8 groups of diseases is untested and takes the rate of its family, and a lead of an untested rule is not shown as a predicted row.
   Most rules fire a few times, so most records are imprecise, and every row quotes the numbers behind its rule.
10. Some rules were written after seeing a known CDG answer.
    They are listed with the answer that motivated them in `methods/MOTIVATED_BY_TRUTH.csv`.
    The retrodiction of the curated CDG treatments is therefore a description and never a blind test.
11. The flux and cofactor inputs of the nutrient track are stored results of version 3, mapped to the version 4 identifiers, and no engine was run again for them.
    They cover fewer genes than the full universe, and on block D the flux rules listed no lead at all.
12. Donor loading is a CDG-specific idea with two known successes (galactose for `SLC35A2` and fucose for `SLC35C1`) and no test on other diseases.
    Only the transporter class is shown, and every such row says that it needs some working protein.
13. Eight faults of the engines of version 4 were fixed one at a time, each with a regression test and a table of what it did (`methods/ENGINE_CHANGES_V5.md`).
    The rest of the engine code was copied and was not audited again.
14. The transcript and paralog engine of version 4 is not carried forward, because it showed no skill on any block.
15. The choice between rankers was made on the development and block B labels (nested cross-validation, five seeds).
    The ranker with two fitted weights per rule is 0.004 higher on the drug track, which is inside the noise, and it does not reach the safety floor, so the ranker without a fitted weight stays.

## The evidence layer

16. Evidence levels come from titles, abstracts and trial records read by model graders under a fixed rubric.
    Full texts are not read, so evidence that only a full text shows is not detected.
    Every row that a grader gave a level of E3 or higher, and every negative row, is read again by a second grader, and disagreements go to a third.
17. The graders are agents that were given a folder with the brief, one batch and the checker, and were told to open nothing else.
    The harness cannot stop an agent from opening other files, so the blindness of a grader rests on that instruction and on the batches, which hold no lead.
    A few graders listed the folder of their output once and saw only the names of other batch files, and none opened a file outside its kit.
18. The rubric has no kind for surgery, organ transplantation, devices or exercise.
    A record whose only intervention is of that kind got no row, or a loosely coded one (one grader coded a liver transplantation as a cell therapy), so such treatments are under-counted.
19. Graders differ at the boundary of a laboratory model.
    Some count a rescue by the wild-type gene in patient cells as a treatment (E3) and some treat it as an assay and write no row.
    The second pass reads every record with an E3 row or a negative row and the third reads disagreements, which reduces the difference and does not remove it.
20. A check of every cited record shows that the identifier resolves, that the record is not retracted and that its title or abstract names the gene or its disorder.
    It does not show that the record says what a row claims, and the tables say so.
21. A symbol with other meanings (`CAD`, `GLS`, `PIGS` and others) is searched only with its protein or disease names, by a rule that was measured and not chosen by hand.
    A record counted by the gene name only can still concern another form of the disease (records on recessive glycogen storage disease type Ib are counted under the dominant form of `SLC37A4`), and the row carries that warning.

## The safety layer

22. A grade is made from structured public data only: the US labels of single-substance products (openFDA), boxed warnings (ChEMBL), the FDA ranking of liver injury, a class table, intake limits of nutrients and the organs that a gene and form involve in the Human Phenotype Ontology.
    A missing label or intake reference counts as caution and never as "no warning".
    A grade summarizes label-level information from the United States, implies no dose and is not a clinical assessment.

## Process

23. A few files of the freeze record changed after the freeze, and each change is declared in `benchmark/POST_FREEZE_LOG_V5.md` with its reason and what it cannot affect.
    A test keeps every file that defines a model, a score, a group or an order exactly as the freeze recorded it.
24. The table of the protocol that lists who may read block D names the block D builder and the scoring runner, while its section 7 asks for side analyses after the scoring.
    The two modules that make them read block D only after the scoring marker exists, and the log records the clarification.
25. The explorer is checked in headless Chrome at two widths and two themes (482 checks) and not in other browsers.
