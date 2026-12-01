# Changes to frozen files after the freeze, version 5

The freeze record `PROTOCOL_FROZEN_V5.json` was committed on 30 Nov 2026 at 22:12:05 UTC, before block D existed.
It holds the hash of 118 files.
This log lists every file of that record that changed afterwards, why, and what the change cannot have touched.
This work is for non-commercial research use only.

The rule, which `tests/test_v5_freeze.py` enforces:

- A file that defines a model, a score, a label, a rule, an engine output or the test itself never changes after the freeze.
  That is every file of the record except the ones in the next point.
- Only these files may change, and only with an entry in this log that names the file: `atlas_v5/build_atlas_v5.py` and `atlas_v5/TABLES_SPEC_V5.md` (how the public tables are written), every file of `evidence/` (the harvest, the checks of cited records and the grading pipeline, whose inputs grow when the graded harvest arrives), and every file of `shared/safety_v5/` (the safety layer, which no model reads).
- `atlas_v5/groups_v5.py` and `atlas_v5/ordering_v5.py` decide which group a row is in and in what order, so they are in the first class: a change to either needs a change to the test that lists the files, which shows in git.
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
