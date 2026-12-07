# Known defects and limits of version 5 (1 Dec 2026)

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

16. The CDG literature test cannot tell whether a family of rules works (re-derived).
    No family was confirmed, and the test has almost nothing to compare: of the 282 pairs of a gene and an item that the graded literature counts as evidence and that are not curated, only 85 carry a library identifier, and 2 of those are a lead of a family.
    A further 55 pairs name an approved drug or a nutrient that the exact-name mapping did not find in a library.
    The genes that carry a lead are also the better studied ones: 73 of 129 of them have evidence on some item, against 26 of 61 of the other harvested genes.
    The report is `benchmark/results/CDG_LITERATURE_TEST_V5.md`, and it is a description and never a blind test.
17. The ranker scores a ChEMBL parent, so mannose, galactose and glucose are one lead (re-derived).
    The lead that stands for mannose on `MPI` and for galactose on `PGM1` is listed as glucose, which the display rule hides as a generic metabolite, and the known wrong lead of mannose for `PMM2` is a first lead of the drug track in the same way.
    When the sugars are taken out of the training labels the hiding turns off, so the display rule is fragile.
18. Two of the three known treatments that the display rule would show are shown only through donor loading, and none of the three is a predicted row in the final lists (re-derived).
    Donor loading was drawn from the curated successes (galactose for `SLC35A2`, fucose for `SLC35C1`), so the ranker did not find those two.
    Each of the three pairs (galactose for `SLC35A2`, fucose for `SLC35C1`, fucose for `GFUS`) has a row in group 1, and a predicted row never takes the place of an evidence row.
19. The harvest found no record for 8 genes (re-derived).
    They are `ALG5`, `ATP6V1E1`, `B4GAT1`, `C18orf32`, `OSTC`, `TGDS`, `VPS51` and `VPS53`, each with an ambiguous symbol that was searched only together with its protein and disease names.
    Neither PubMed nor the trial registry answered that query with a record, so the lists of these genes can only hold predictions, and a missing record may mean that the query was too narrow.

## The evidence layer

20. Evidence levels come from titles, abstracts and trial records read by model graders under a fixed rubric.
    Full texts are not read, so evidence that only a full text shows is not detected.
    Every row that a grader gave a level of E3 or higher, and every negative row, is read again by a second grader, and disagreements go to a third.
21. The graders are agents that were given a folder with the brief, one batch and the checker, and were told to open nothing else.
    The harness cannot stop an agent from opening other files, so the blindness of a grader rests on that instruction and on the batches, which hold no lead.
    A few graders listed the folder of their output once and saw only the names of other batch files, and none opened a file outside its kit.
22. The rubric has no kind for surgery, organ transplantation, devices or exercise.
    A record whose only intervention is of that kind got no row, or a loosely coded one (one grader coded a liver transplantation as a cell therapy), so such treatments are under-counted.
23. Graders differ at the boundary of a laboratory model.
    Some count a rescue by the wild-type gene in patient cells as a treatment (E3) and some treat it as an assay and write no row.
    The second pass reads every record with an E3 row or a negative row and the third reads disagreements, which reduces the difference and does not remove it.
24. A check of every cited record shows that the identifier resolves, that the record is not retracted and that its title or abstract names the gene or its disorder.
    It does not show that the record says what a row claims, and the tables say so.
25. A symbol with other meanings (`CAD`, `GLS`, `PIGS` and others) is searched only with its protein or disease names, by a rule that was measured and not chosen by hand.
    A record counted by the gene name only can still concern another form of the disease (records on recessive glycogen storage disease type Ib are counted under the dominant form of `SLC37A4`), and the row carries that warning.

26. The harvest reads a bounded number of records per gene and form (re-derived).
    PubMed gave the first 150 hits of a query by relevance, and the harvest kept the first 40 and every clinical trial, randomized trial, case report or review among them, at most 100 records; the registry gave the first 50 studies.
    A relevant paper that ranks lower, or that uses other names, is not read.
    Of the 198 genes, 112 have at least one graded row and 86 have none, which can mean that nothing was studied or that the harvest missed it.
    An example is `GNE`: the report of the international phase 3 trial of aceneuramic acid (PMID 31036580) was not among the harvested records, the second reading added it, and the pair is now a conflict in the tried-or-avoid table.
    A report that ranks lower or uses other names can still be missing for another pair.
27. Items that no library holds cannot be graded for safety (re-derived).
    Of the 698 graded rows, 290 name an item that no library holds by its exact name (a diet, a class of drugs, a biologic, the code of an investigational product), and 116 name one of the 17 concepts of the curated table.
    Such an item has no safety grade, and the row says that no grade could be built and that the item is unreviewed.
28. Names are pooled by two small curated tables, and they hold only what the builder could see (re-derived).
    The table of aliases has 41 lines (a synonym of a compound that a library holds), and the table of concepts has 199 names in 17 concepts (a measure that no library holds as one item, such as the diet of galactosemia or a stem cell transplantation).
    The builder curated both tables after reading the rows, and the owner has not yet read them (entry 8 of `benchmark/POST_FREEZE_LOG_V5.md`).
    A synonym that neither table lists stays a separate row of the same gene, and the match is by exact text, so a plural, a hyphen or a word order that the tables do not list keeps two rows apart.
    Only the salts of magnesium are pooled by their ion; the salts of another metal are separate items unless an alias joins them (manganese), so a trial of one salt does not count against the lead of another salt.

## The lists

29. A stronger benefit keeps its group when a weaker record reports harm or no benefit (re-derived).
    The rule was written for the curated records and did not fit the graded evidence, and the owner approved the change on 1 Dec 2026 (entry 7 of the log).
    The order of strength (a trial with results, then a cohort or a guideline, then a report of patients, then a laboratory model) is a judgment that was fixed after the graded evidence was seen.
    It changed exactly one row of the lists: mannose for `MPI-CDG` stays in group 1 with the note "harm or no benefit also reported".
30. A conflict is its own state, and 14 pairs are in it (re-derived).
    A pair is a conflict when its strongest typed negative record is at least as strong as its benefit, and the tried-or-avoid row says what that strongest record is.
    A conflict can be one case report against another, so it does not mean that the treatment is known not to work.
31. Seven rows of groups 1 and 2 rest on a curated entry that stores no record number, and two rows cite a flagged record (re-derived).
    The seven rows (3 in group 1 and 4 in group 2) rest on curated entries of version 3 that cite no PubMed or trial number, and each says so.
    Six of them have no record at all, and the seventh (`PIGM` with sodium phenylbutyrate) lists two records that the second reading added.
    Two rows (`GFPT1` with D-galactose and `GFUS` with L-fucose) cite a record that an earlier round attached and whose title or abstract does not name the gene or its disorder; each carries a warning.
32. Five genes have two forms in the rescue map and graded rows, and the records of their forms were separated by hand (re-derived).
    The five genes are `COG4`, `DHDDS`, `GNE`, `NUS1` and `SLC37A4`, and the packets of the two forms of each held the same records.
    The builder assigned 38 records to a form by words that the records say (for example "biallelic", "de novo", "GNE myopathy"), and a test checks that each phrase is in its record.
    A record that is not in the table is kept once with no form and shown under every form with a warning; no second person has read the table.
33. Group 2 mixes kinds of rescue (re-derived).
    The 97 rows of group 2 are the treatments that worked in a laboratory model of the condition, and they include drugs, nutrients, gene transfer and the removal of a harmful pathway, all at the level E3.
    Their order is the level, the design, the score of the ranker and the name, and not how likely an idea is to reach patients.
    A reader counted about 35 rows of group 2 whose compound acts downstream of the defect (the reader's count, not re-derived), and "aimed at the cause" is the reading of the model that graded the record or, when the record says nothing, a reading of the builder that the caveat of the row states.
    The group note of the explorer says that a laboratory result does not show that a compound works in patients and that many of these compounds act downstream of the defect.
34. The safety grade hardly separates the rows of group 1 (re-derived).
    Of the 44 rows of group 1, 43 are grade S3 (caution) and 1 is S2, because a missing label or intake reference counts as caution, and 21 of them have no grade at all because their item is in no library.
    The grade never reorders groups 1 and 2, so it is a warning on each row and not a ranking of the treatments.

35. The graded levels, directions and scopes are not edited, so a sentence of the second reading carries the correction (re-derived).
    D-galactose for `PMM2` is E5 although its trial was open-label, had 9 patients and found no significant improvement overall, L-fucose for `FUT8` is a benefit although the glycosylation response was limited, nicotinamide mononucleotide for `DHDDS` is E5 although its record is a preprint of six patients, and liver transplantation for `ATP6AP1` is aimed at the cause although the later review says that immune, neurological and pancreatic problems persisted.
    Each of these rows carries a sentence that states what the record says, and its level stays as it was graded.
36. 35 rows say that this project did not look up their approval (re-derived).
    An item that is in no drug library (a class, a diet, a biologic, or a combination with such a part) has no ChEMBL phase in the tables, and its row tells the reader to check that a human product exists; denosumab was looked up by hand and has phase 4.
37. 17 tried-or-avoid rows have no quote (re-derived).
    Ten rest only on a rule of this project and cite no record, and seven rest on curated entries that carry no quote.
38. The display rule for a gain of function covers one form (re-derived).
    A predicted supply lead is not shown for `GNE-CDG(ad)` (sialuria), the only form that the rescue map calls a gain of function; the other dominant forms have a reduced or altered function or are unresolved, and no lead was hidden for them.

39. Groups 2 and 4 were read once by one reader, and the rows that stay are not known to be right.
    An independent reader opened the cited records behind the rows of group 2, group 3 and the symptom block and judged them by hand; the counts of this item are the reader's and were not re-derived.
    For group 2 (114 rows at the time) the reader found 24 of the 79 compound, diet and biologic rows wrong or misleading and the 35 gene-transfer rows sound, and for the symptom block (96 rows at the time) 26 rows with a real problem, among them 7 of the 14 rows at level E5 that overstate their design.
    The third reading acted on the findings that a cited record confirmed: it set aside 26 evidence rows and the tables now carry 75 sentences of the two readings (the second reading wrote 40, the third wrote 38, and three sentences left with their rows), and a finding that no record confirmed was not written.
    Every sentence rests on an abstract or a registry entry, and no full text was read.
    A row that the reader did not flag was not read again, and the levels and designs of overstated rows were not edited (item 35), so a sentence on the row says what its record is.
    Items that name a class or a mechanism and no compound stay in group 2 and the symptom block (a copper chelator for `COG5`, a pharmacological chaperone for `PMM2`, corticosteroids for `COG6`), and one measure can stand under two names (nicotinamide mononucleotide and NMN for `DHDDS`), because the curated tables of aliases and concepts were not extended after the second reading.
40. The predicted rows of group 3 are the least reliable part of the lists, and six were withdrawn.
    Of the 22 predicted rows that stood at the time of the third reading, the reader judged 5 wrong, 10 misleading or weak, 2 defensible with label problems and 5 sound (the reader's count, not re-derived).
    The builder checked four of the clearest problems against the entries of UniProt, and of ChEMBL for haloprogin: N-acetylglucosamine for `B4GALT1` is the acceptor of the enzyme, iodide for `SLC26A2` competes with the anion that the transporter moves, haloprogin for `GALE` is recorded only as an inhibitor of the protein, and azelaic acid for `SRD5A3` is not a substrate, product or cofactor of the enzyme.
    The records of calcium for `TMEM165` show a rescue by manganese and none by calcium.
    The owner decided on 1 Dec 2026 to withdraw these five leads, which are six rows because calcium and calcium gluconate are two items, and they are in no table.
    The reader doubted other leads on the strength of entries of UniProt or ChEMBL: N-acetylglucosamine for `SLC35A2`, sialic acid and N-acetyl-D-mannosamine for `GNPNAT1` and `GFPT1`, and D-galactose for `SLC35D1`.
    No sentence was written for them, because a sentence takes PubMed and trial identifiers only, and the builder did not check them, so the leads keep their rows and the warning that a prediction is made for the gene as a whole.
    A predicted row names the code of its rule and not the reason why the item is there.
41. Inheritance is not resolved for 54 of the 209 forms (re-derived).
    The field comes only from the gene catalog of version 3, and a form that the catalog leaves open is shown as "not resolved", also for a gene that is known to have both a dominant and a recessive disease (`TREX1`), because no one filled the gaps by hand.
    Evidence never moves between forms, so a record that fits no form is shown under each form of its gene with a warning.
42. An independent audit of the numbers and the wording found points that this version did not change.
    The audit re-derived about 35 headline numbers from the tables and the result files, and they matched wherever they are stated, apart from three wrong numbers and six statements whose meaning was wrong; this version corrected the three numbers and five of the six statements.
    The label of group 1 in the table still says "no report of harm or failure", although 14 of its 44 rows carry a note of a weaker report of harm or no benefit (`TABLES.md` says so).
    The quote of a conflict row in the tried-or-avoid table comes from a record of the row and can state the benefit or the design and not the negative result.
    The status "laboratory rescue only" is given to every gene that has a group 2 row and no group 1 row, among them 17 genes that also have a row in the symptom block.
    The tried-or-avoid table has no column for the sentence that a pair is a hypothesis for the bench, which the explorer says on each gene page and in its footer.
    The documents use terms that only the explorer explains (the bar, a rule family, nested cross-validation, hash seed), they call the readers of the records the owner, the builder and a reader without saying that the readers are models and not biochemists, and the verdict word "validated" means that the scorer's test was passed and not that a result was shown at the bench.

## The safety layer

43. A grade is made from structured public data only: the US labels of single-substance products (openFDA), boxed warnings (ChEMBL), the FDA ranking of liver injury, a class table, intake limits of nutrients and the organs that a gene and form involve in the Human Phenotype Ontology.
    A missing label or intake reference counts as caution and never as "no warning".
    A grade summarizes label-level information from the United States, implies no dose and is not a clinical assessment.

## Process

44. A few files of the freeze record changed after the freeze, and each change is declared in `benchmark/POST_FREEZE_LOG_V5.md` with its reason and what it cannot affect.
    The file that decides which group a pair is in (`atlas_v5/groups_v5.py`) changed once, with the approval of the owner (entry 7), and is on the list of files that may change.
    A test keeps every file that defines a model, a score, a label, a rule or the order of a list exactly as the freeze recorded it.
45. The table of the protocol that lists who may read block D names the block D builder and the scoring runner, while its section 7 asks for side analyses after the scoring.
    The two modules that make them read block D only after the scoring marker exists, and the log records the clarification.
46. The explorer is checked in headless Chrome at two widths and two themes (488 checks) and not in other browsers.

## Changes made on 2 Dec 2026

Version 6 is now the latest version, and version 5 is deprecated and archived.
These changes touch `README.md`, `atlas_v5/explorer_v5_template.html`, `atlas_v5/render_explorer_v5.py`, the public pages of the site, `tests/test_v5_public_pages.py` and this file only.
No table, row, rank, score, safety grade, source check, frozen file or blind-test result changed.

1. When rendered with `--site-links` for `standalone_reports/`, `CDG_v5_treatment_hypothesis_explorer.html` carries a deprecation and archive banner at the top of every view stating that version 5 is deprecated and archived in favor of version 6 and linking to the version 6 explorer (`CDG_v6_drug_repurposing_explorer.html`), and its title says `(v5, deprecated and archived)`.
2. All five CSV tables of version 5 remain byte for byte unchanged.
3. The landing page and short routes (`/explorer`, `/drugs`, `/v6`, `/deck`, `/deck-v6`) now open version 6, while `/v5` opens the deprecated and archived explorer of version 5 and `CDG_progression.html` links all archived version 5 pages and tables.
4. `tests/test_v5_public_pages.py` keeps every check on the facts, literature test, progression narrative, plain words, links and tables of version 5, and updates its latest-versus-archived assertions to verify version 5 in its deprecated and archived role.

## Changes made on 7 Dec 2026: the public site serves only the latest version

On 7 Dec 2026 the owner of the repository decided that the public site serves only the latest version, and that the pages and tables of earlier versions stay in the repository and are no longer served.
This is a change of a requirement and not the repair of a failing check: every check named here passed before the change and passes after it, and none was loosened to make another pass.
These changes touch `tests/test_v5_public_pages.py`, `tests/test_v5_block_d.py`, `MANIFEST.sha256` and this file only.
No table, row, rank, score, safety grade, source check, frozen file or blind-test result changed.

1. The explorer and the five tables of version 5 that were served from `standalone_reports/` are now in `site_v6/served/`, byte for byte, together with the landing page and the progression page of 2 Dec 2026; the builder, the templates and the Chrome check of those pages are in `site_v6/`, and nothing in that folder is served.
2. The addresses `/v5` and `CDG_v5_treatment_hypothesis_explorer.html` will send a reader to the explorer of the latest version, and the names of the five tables to the landing page, which lists the tables of the latest version.
3. Every check that read a served copy, a page of the site or a template of the site now reads the same file in `site_v6/`, and requires of it exactly what it required before.
4. Two requirements about the live site were withdrawn from this package, and each has a successor in `site/tests/test_site.py`.
   `test_the_routes_of_vercel_json_point_at_files_that_exist` required `/explorer`, `/drugs`, `/v6`, `/deck`, `/deck-v6`, `/v5`, `/v4`, `/progression`, `/atlas` and `/deck-v3` to open pages that exist; its successor requires every address of `vercel.json` to open a file that is served, and every retired address to be sent to the latest version.
   The lines of `test_the_root_readme_and_the_agent_instructions_keep_the_rules_of_version_5` that required `README.md` to name version 6 as the latest and to list the routes were withdrawn; the rules of version 5 themselves are kept, word for word, and are now read from `ARCHIVES.md`, which is where the rules of the archives live.
5. `test_a_table_that_is_not_the_expected_one_is_never_cached` built four of its five bodies with `gzip.compress`, which writes the time of the run into the header, so the name pytest gave each case differed from run to run and no case could be selected by name.
   The bodies are now built with `mtime=0` and the five cases are named; what each case asserts is unchanged.
6. The explorer of version 5 still says in its banner that version 6 is the latest, because the page is kept exactly as it was served and was not rebuilt; the address in that banner is one of the addresses that is sent on.
7. The documents of this package name `standalone_reports/` and `scripts/copy_v5_pages.sh` where they were written, which is a record of what was true then; the script is now `site_v6/scripts/copy_v5_pages.sh` and writes into `site_v6/served/`.

The redirects described above went live on 7 Dec 2026, when version 7 was published and `standalone_reports/` came to hold the pages of the latest version only.
Every file this package once served is answered by one of them, which `site/tests/test_site.py` checks.
