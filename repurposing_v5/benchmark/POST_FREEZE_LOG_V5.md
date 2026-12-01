# Changes to frozen files after the freeze, version 5

The freeze record `PROTOCOL_FROZEN_V5.json` was committed on 30 Nov 2026 at 22:12:05 UTC, before block D existed.
It holds the hash of 118 files.
This log lists every file of that record that changed afterwards, why, and what the change cannot have touched.
This work is for non-commercial research use only.

The rule, which `tests/test_v5_freeze.py` enforces:

- A file that defines a model, a score, a label, a rule, an engine output or the test itself never changes after the freeze.
  That is every file of the record except the ones in the next point.
- Only these files may change, and only with an entry in this log that names the file: `atlas_v5/build_atlas_v5.py` and `atlas_v5/TABLES_SPEC_V5.md` (how the public tables are written), every file of `evidence/` (the harvest, the checks of cited records and the grading pipeline, whose inputs grow when the graded harvest arrives), and every file of `shared/safety_v5/` (the safety layer, which no model reads).
- `atlas_v5/groups_v5.py` and `atlas_v5/ordering_v5.py` decide which group a row is in and in what order, so they were in the first class: a change to either needs a change to the test that lists the files, which shows in git.
  `groups_v5.py` was moved to the list of files that may change on 1 Dec 2026, with the approval of the owner, for the one change in entry 7; `ordering_v5.py` is still in the first class.
- The protocol itself is in the first class.
  A decision taken after block D was scored is written here, never into the protocol.

Each entry says what changed, why, and which model, score or list order it can affect (none, so far).

## Entry 1 (30 Nov 2026, after the one-shot run): the scorecard column of the registered test

File: `repurposing_v5/atlas_v5/build_atlas_v5.py`, function `load_scorecard`.

What changed: the column `registered_test_passed` of the public scorecard is now empty for every block except block D.

Why: the one-shot runner evaluated the registered test on block C as well, for the primary model of the drug track, and the file of the run says `True` there.
The protocol (section 7) defines the registered test on block D only, and block C was written before the engines of version 4 were finished and is not blind.
A public scorecard that said "registered test passed: True" for block C would claim a blind pass that does not exist.
The explorer's contract check refused the table for this reason, and the mapping was corrected instead of the check.
The file of the run, `benchmark/results/model_scorecard_blocks_C_D_v5.csv`, is not edited: the one-shot output stays as the runner wrote it.

What it cannot affect: no registered model, no score, no label, no rule and no order of any list.
Block C keeps its verdict in the verdict column ("validated on the secondary endpoint" for the first model, "validated" for the second), and the table says that block C is a regression check on labels that were used before.

## Entry 2 (30 Nov 2026, after the one-shot run): reading block D after it was scored

No frozen file changed.

What is clarified: section 2 of the protocol names the block D builder and the scoring runner as the readers of block D, and section 7 requires side analyses on block D after the scoring (the hit rate of leads above against below the bar, the record of each rule on block D, the paired difference to version 4 and the cluster-level checks).
Those analyses cannot be made without reading block D once it was scored.

The modules that make them are `benchmark/build_release_v5.py` and `benchmark/side_analyses_v5.py`.
They read block D only after the marker of the one-shot run exists, and they never change a model, a score or a list.
A test (`test_only_the_named_modules_name_block_d_in_code`) lists the five modules that may name block D in code, and fails if another one does.

## Entry 3 (30 Nov 2026, after the one-shot run): the family check of section 4.6

No frozen file changed.

What was decided: no rule family leaves the main list.
The rule of section 4.6 needs at least 30 scored pairs on block D, a hit rate below 5 percent and a one-sided exact test that rejects a true rate of 5 percent at the level 0.05.
The largest family on block D has 57 pairs with 2 true treatments (p 0.45), and the family with no true treatment has 33 pairs (p 0.18).
The exact test needs at least 59 pairs with no true treatment to reject a true rate of 5 percent, so it could not reject that rate for any family.
The table builder and the predictions of the frozen ranker are therefore not changed by block D.
The counts, the leads above and below the bar, the generic metabolites and the comparison with version 4 are in `benchmark/results/SIDE_ANALYSES_V5.md`, and the tables are in `benchmark/results/side_analyses/`.

What stays open: the display policy of amendment 6 hides the generic metabolites, and on block D the only true treatments among the leads above the bar were generic metabolites (1 of 2 on the drug track, 1 of 11 on the nutrient track), while the leads that the lists would show had none (0 of 4 and 0 of 14).
The numbers are too small to change a policy that was fixed before block D existed, and the policy is not changed.
It is reported here and on the public pages.

## Entry 4 (30 Nov 2026, after the one-shot run and before any graded table existed): how the three grading passes are combined

No frozen file changed.

What was decided: the grading notes (`evidence/grading/GRADING_NOTES_V5.md`) say that how the passes become one table is for the owner to fix before the table is built, and the rule is fixed here and written out in `evidence/grading/MERGE_NOTES_V5.md`.
Where two graders agree on an intervention, its direction and its type of negative evidence, the row of the first grader is taken, with the lower level when the two levels differ by 1.
Where they disagree, the row of the third grader is taken if one of the other two sets supports it (the same intervention, direction and type of negative evidence), and a row that no other set supports becomes a mention at level E1.
A record that no E3-or-higher claim and no negative claim sent to a second grader is taken as the first grader wrote it.
The step grades nothing and reads no lead, no prediction and no label of any block, so it cannot reach a model, a score or a list order.

## Entry 5 (30 Nov 2026, after the one-shot run): the check of cited records also reads the graded harvest

File: `repurposing_v5/evidence/verify_cited_records_v5.py`.

What changed: the script that checks every cited record row by row (the identifier resolves, the record is not retracted, its title or abstract names the gene or a name of its disorder) now also reads `evidence/evidence_graded_v5.csv.gz` when that file exists.
Without the change every citation of a graded row would show "not yet checked" in the sources table.

Why: the graded rows were made after the freeze and cite records that the earlier files do not hold.
The check is the same one that the version 3 and curated rows get, and only identifiers go out, with the generic client name.

Its two outputs, `repurposing_v5/evidence/cited_records_v5.csv.gz` and `repurposing_v5/evidence/cited_rows_check_v5.csv.gz`, were written again and now also hold the graded records, so they changed too.

What it cannot affect: no registered model, no score, no label, no rule and no order of any list.
It does not change a row; it only decides which cited records the builder may keep in a row, as it does for every other source.

## Entry 6 (30 Nov 2026, after the one-shot run): names of items that no library holds keep their acronyms

File: `repurposing_v5/atlas_v5/build_atlas_v5.py`, functions `source_name` and `ItemCatalog.name_of_key`.

What changed: an item that no library holds is shown as its source wrote it, except that a long name written in capitals is set in lower case as library names are.
A short name in capitals (ACTH, IVIG, G-CSF, NMN, L-DOPA) is an acronym and keeps its case.
Before the change the builder set every name in capitals in lower case, which would have shown "acth" and "g-csf" for graded items.

Why: graded rows name many items that no library holds (biologics, diets, codes of investigational products), and their names are written by readers of papers and not copied from ChEMBL.

What it cannot affect: no registered model, no score, no label, no rule, no group and no order of any list.
It changes only the text of a name, and a test pins it.

## Entry 7 (1 Dec 2026, after the graded evidence existed): a harm that the benefit outweighs no longer removes a pair from its group

File: `repurposing_v5/atlas_v5/groups_v5.py`, function `classify`, and in `repurposing_v5/atlas_v5/build_atlas_v5.py` the sentence of the new note and the records that a group row cites.

Who decided: the owner, on 1 Dec 2026, when asked.
The rule had been written for the curated records and was wrong for graded evidence, and an automatic check blocked the edit of a file of the freeze record until the owner approved it.

What changed: before, any row of typed harm, futility or mechanistic reason against a pair that also had benefit put the pair in the tried-or-avoid table as `conflicting evidence` and in no group.
Now the pair is a conflict only if the strongest design among its negative rows is at least as strong as the strongest design of the benefit that the pair would earn (a trial with results is stronger than a cohort or a guideline, which are stronger than a report of patients, which is stronger than a model).
Otherwise the pair keeps its group and its level, the row says "harm or no benefit also reported", and the records of the negative rows are cited with the others.
The negative type `conflicting` still makes a conflict by itself.

Why: the known-answer check of the plan (the 12 curated treatments are in group 1 or 2) failed on the graded evidence.
Mannose for MPI-CDG has more than 20 patient reports of benefit, among them a guideline-level source and a cohort, and two records of harm (a result in a mouse or cell model, and one case of hemolytic jaundice), and the old rule removed it from the lists.
The controlled trials that found no benefit still make a conflict (magnesium for MAGT1, epalrestat for PMM2).

What it cannot affect: no registered model, no score, no label, no rule, no engine output, no block D result and no order of any list.
It changes which group a pair is in when graded evidence exists, and nothing that block D tested.
New tests pin the rule, and the known-answer checks run again on the rebuilt tables.

## Entry 8 (1 Dec 2026, after the graded evidence existed): the names of one measure are one item

Files: `repurposing_v5/evidence/grading/merge_graded_v5.py`, the new table `repurposing_v5/evidence/graded_concepts_v5.csv`, the table `repurposing_v5/evidence/graded_name_aliases_v5.csv`, and in `repurposing_v5/atlas_v5/build_atlas_v5.py` the reader name of one library item, the case of a name in capitals, and the notes of the tried-or-avoid rows.

What changed: the merge of the graded rows now joins the names that records give to one measure.
A curated table of concepts (a diet that galactosemia and hereditary fructose intolerance call by many names, the salts of magnesium as one ion, a hematopoietic stem cell transplantation under its abbreviations, G-CSF, a few classes of drugs named in the singular and the plural, and three rescues of a laboratory model by the wild-type gene) is tried before the libraries.
The alias table gained the names of hydroxypropyl-beta-cyclodextrin and of fucose, and "dietary" joined the words of a dose form that are stripped from a name.
A row whose whole intervention says no measure ("dietary measures", "treatment") is general care and is counted by no group.
The note of a conflict now says what its strongest negative record is, for example "The strongest record against it is a clinical trial, which found no benefit."
A harm, or a reason why a treatment should not work, that was seen only in a laboratory model is worded as such and not as harm in patients, and a tried-or-avoid row that cites no record says that no record is stored.
A name in capitals whose words are all short (AAV-FKRP, G-CSF) keeps its case, and one with a long word is set in lower case.
The name "UMP" of one library item is shown as "uridine monophosphate (UMP)", because the builder sets library names in capitals in lower case.

Why: the first lists of graded evidence showed the same measure on several rows of one gene (seven rows of the galactose-restricted diet for `GALT`, five of the fructose-restricted diet for `ALDOB`, three stem cell transplantations for `SEC23B`), which hides the evidence of the measure behind its wording.
The known-answer check of magnesium for `MAGT1` failed for the same reason: a cell rescue with magnesium chloride sat in group 2 while a controlled trial of magnesium sulfate that found no benefit sat in the tried-or-avoid table, as two items.
With one item the pair is a conflict, because its strongest record against it (a trial) is as strong as its benefit.

What it cannot affect: no registered model, no score, no label, no rule, no engine output, no block D result, `groups_v5.py` and `ordering_v5.py` are untouched, and the lists are still ordered by the frozen order.
It changes which row a record is pooled under, and so which group a pair is in when graded evidence exists, and nothing that block D tested.
A test pins the tables and the pooling, and the known-answer checks run again on the rebuilt tables.

## Entry 9 (1 Dec 2026, after the graded evidence existed): the second reading adds records, notes and exclusions to the evidence layer

Files: `repurposing_v5/evidence/curated_additions_v5.csv`, `repurposing_v5/evidence/checked_sources_v5.csv`, `repurposing_v5/evidence/disorder_synonyms_v5.csv`, `repurposing_v5/evidence/verify_cited_records_v5.py`, `repurposing_v5/evidence/cited_records_v5.csv.gz` and `repurposing_v5/evidence/cited_rows_check_v5.csv.gz`, and the new files `repurposing_v5/evidence/audit_notes_v5.csv` and `repurposing_v5/evidence/audit_exclusions_v5.csv`.

What changed: four curated additions cite the phase 3 trial of aceneuramic acid (PMID 31036580), the registered palovarotene trial (NCT03442985) and the registered acetazolamide trial (NCT04679389).
Forty sentences of at most 45 words, each with its records and a quote that the citation check found in one of them, state facts of the records behind group 1 and the tried-or-avoid table.
Four evidence rows of PIGT are set aside because their records describe paroxysmal nocturnal hemoglobinuria and not PIGT-CDG.
The citation check now reads the records of the notes and looks for every quote of a curated addition or a note in its record.

Why: an independent reader opened the cited records and found that the phase 3 trial of aceneuramic acid was missing, that two curated entries cited no record, and that several rows overstated what their records show.
Each finding was checked against the record before it was written, and a finding that could not be checked was not written.

What it cannot affect: no registered model, no score, no label, no rule, no engine output and no block D result.
No graded row and no row of the merged table was edited.
The change moves one pair (aceneuramic acid for GNE-CDG(ar)) from group 1 to the tried-or-avoid table and removes the four PIGT rows.

## Entry 10 (1 Dec 2026): the quote and the sentences of the tried-or-avoid rows, and the table spec

Files: `repurposing_v5/atlas_v5/build_atlas_v5.py` and `repurposing_v5/atlas_v5/TABLES_SPEC_V5.md`.

What changed: the quote of an avoid or conflict row comes from the strongest typed negative row of its pair when that row has a quote.
A conflict whose strongest negative row cites no record says "an entry of the curated record of version 3 that cites no record".
A row that only a rule of this project makes says that it is a rule of this project and not a published report.
The builder adds the audit notes to the caveats or the note of their row and their records to its records, and sets aside the rows of the audit exclusions.
The spec says what these sentences are.

Why: the quote of a mixed pair was often the half that reports a benefit, a sentence named a trial that the pair did not cite, and the reason "documented mechanistic reason" read as a published reason for rules that have no record.

What it cannot affect: no registered model, score, label, rule, engine output or block D result.
It changes the text of a quote, a note and a caveat, and the records listed on a row.

## Entry 11 (1 Dec 2026): a donor avoid pair that the second reading found wrong is withdrawn

File: `repurposing_v5/atlas_v5/build_atlas_v5.py`.

What changed: the pair N-acetylglucosamine for GNPNAT1 of the donor module is in no table and is not promoted to a lead.
The donor module is not edited.

Why: GNPNAT1 only makes N-acetylglucosamine 6-phosphate, and the sugar from food is phosphorylated by N-acetylglucosamine kinase to that product, so it enters below the step of GNPNAT1 (UniProt Q96EK6, Q9UJ70 and O95394).
The other ten pairs of the module that rest on a route or a regulator were checked against UniProt and kept.

What it cannot affect: no registered model, score, label, rule, engine output or block D result.
It removes one tried-or-avoid row.

## Entry 12 (1 Dec 2026): the wording of an approval that is not confirmed

File: `repurposing_v5/atlas_v5/build_atlas_v5.py`.

What changed: an item or a part of a combination that no drug library holds says that this project did not look up its approval and that the reader should check that a human product exists.
A combination of library medicines that all have ChEMBL phase 4 has phase 4.
Denosumab, looked up by hand in ChEMBL (CHEMBL1237023, phase 4), has phase 4.

Why: the old sentence said that ChEMBL did not confirm the approval, but the cause was that the drug library has small molecules only and the items were never looked up, and the builder had no status for a combination of approved medicines.

What it cannot affect: no registered model, score, label, rule, engine output or block D result.
It changes the approval status of 9 rows and the approval sentence of 48 rows, and no group, level or order.

## Entry 13 (1 Dec 2026): a predicted supply lead for a gain-of-function form is not shown

File: `repurposing_v5/atlas_v5/build_atlas_v5.py`.

What changed: a lead of the family supply is not shown in group 3 for a form that the rescue map calls a gain of function, which is only GNE-CDG(ad) (sialuria).
The pair is a tried-or-avoid row with the reason "documented mechanistic reason", no record, and the sentence that it is a rule of this project and not a published report.

Why: giving the product of a gene restores a missing activity, which is the wrong idea for an enzyme that is already overactive, and the donor module already holds the same for donor loading.

What it cannot affect: no registered model, score, label, rule, engine output, evidence row or block D result.
It removes one predicted row (N-acetyl-D-mannosamine for GNE-CDG(ad)) from group 3.

## Entry 14 (1 Dec 2026): the third reading of groups 2, 3 and 4 sets aside rows that their records do not bear out and adds sentences

Files: `repurposing_v5/atlas_v5/build_atlas_v5.py`, `repurposing_v5/atlas_v5/TABLES_SPEC_V5.md`, `repurposing_v5/evidence/verify_cited_records_v5.py`, `repurposing_v5/evidence/checked_sources_v5.csv`, `repurposing_v5/evidence/cited_records_v5.csv.gz` and `repurposing_v5/evidence/cited_rows_check_v5.csv.gz`, and the files `repurposing_v5/evidence/audit_notes_v5.csv` and `repurposing_v5/evidence/audit_exclusions_v5.csv`, which grew.

What changed: an independent reader opened the cited records behind group 2, group 3 and the symptom block, and each finding was checked against its record before it was written.
The audit exclusions now have 29 lines, each with one of five reason types (another disease, no gene test, not a model of this condition, effect not shown, item names no drug), a reason in one plain sentence and a quote that the citation check found in the record.
The builder sets an evidence row aside when exclusions name every record that the row cites, counts it, and stops when an exclusion names no row or when a set-aside row cites a record that no exclusion names.
26 evidence rows were set aside in all, among them the 4 rows of entry 9.
The audit notes grew from 40 to 77 sentences, 60 on rows of the lists and 17 on rows of the tried-or-avoid table.
A row of group 2 whose outcome kind is clinical now says that the outcome was measured in an animal model and not in people; this is ten rows, and the rule goes by the outcome kind because the design of a laboratory model is one word for patient cells and for an animal.
The citation check reads the record of each exclusion and looks for its quote, and 34 records were added to the list of checked sources.

Why: the reader found that a record in which the gene was knocked down in cancer cells, a poultry disease, a fungus or a tissue-specific knockout was accepted as a model of the condition, that a report with no gene test was counted as a genotyped patient, that one record reported caregiver interviews and not the results of a trial, and that several rows said more than their records show.

What it cannot affect: no registered model, score, label, rule, engine output or block D result.
No graded row and no row of the merged table was edited, and group 1, group 3 and the tried-or-avoid table did not change in size.
The change removes 17 rows from group 2 and 7 rows from the symptom block, so that the lists have 250 rows, 102 of the 198 genes have no row in any group (99 before), and the sources table has 346 records (366 before).

## Entry 15 (1 Dec 2026): six predicted leads that the owner withdrew are in no table

Files: `repurposing_v5/atlas_v5/build_atlas_v5.py`, `repurposing_v5/evidence/audit_notes_v5.csv`, `repurposing_v5/evidence/cited_records_v5.csv.gz` and `repurposing_v5/evidence/cited_rows_check_v5.csv.gz`.

What changed: the list `PREDICTIONS_WITHDRAWN` names six predicted leads (haloprogin for GALE, iodide for SLC26A2, N-acetylglucosamine for B4GALT1, azelaic acid for SRD5A3, and calcium and calcium gluconate for TMEM165), and the builder drops them from group 3, counts them in the accounting and writes no row for them in any table.
The two sentences of the third reading that were on the rows of calcium and calcium gluconate left with their rows, so that 75 sentences remain, 58 on rows of the lists and 17 on rows of the tried-or-avoid table.
The citation check was run again from its cache, and its two output files differ only in the lines of those two sentences and in the number of rows that cite PMID 28270545.

Why: on 1 Dec 2026 the owner answered "withdraw" to the question on the five predicted leads that a reader judged biochemically wrong or misleading and that the builder re-checked against the entries of UniProt and ChEMBL, which the list names.

What it cannot affect: no registered model, score, label, rule, engine output, graded row or block D result, and no row of group 1, group 2, the symptom block or the tried-or-avoid table.
The lists have 15 rows in group 3 for 8 genes, and 103 of the 198 genes have no row in any group (102 before).
The other predicted rows that the reader doubted stay in group 3.
