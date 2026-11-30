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
