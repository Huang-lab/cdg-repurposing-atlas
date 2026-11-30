# Changes to the engines of version 4, one fault at a time

This file lists every change that version 5 made to the three engines it re-issues, in the order made.
Each change has its own commit, a regression test in `tests/test_v5_engines.py`, and a table of what it did to the rules on the development and block B labels.
The tables come from `benchmark/harness/engine_effect_v5.py`: for each rule, the (gene, drug) pairs with a positive score on the genes of the labels, how many of them are a true treatment, and how many rows the engine writes for the 198 CDG genes.
The counts describe the engines and are not a test, because the development labels were looked at while the engines were built.
`REPRODUCTION_V5.json` holds the hashes of the first step: the copies of the engines against the frozen version 4 files.

## Fault 22: the output depended on the hash seed (metabolic engine)

The search of the metabolic engine iterated sets in hash order, so the score of a lead and the wording of its rationale depended on which reaction or metabolite it met first.
Under any hash seed tested, the unchanged copy gave a different score for 35 pairs of one drug (ubenimex) than the frozen version 4 file, and its hits file differed under some seeds.
Nine set iterations are now sorted.
All seven runs tested are identical, the scores file equals the frozen version 4 scores byte for byte, and the hits file keeps its 290 rows, order, scores and layers; the wording of 7 rows changes (which of two equal precursors is named).
The target and suppressor engines did not depend on the seed in any run tested.

| Rule | Scored before | Scored after | True before | True after | CDG rows before | CDG rows after |
| --- | --- | --- | --- | --- | --- | --- |
| M1_humangem | 591 | 591 | 8 | 8 | 159 | 159 |
| M1_reactome | 271 | 271 | 7 | 7 | 38 | 38 |
| M2_humangem | 135 | 135 | 0 | 0 | 18 | 18 |
| M3_approved | 175 | 175 | 42 | 42 | 19 | 19 |
| M3_reactome | 132 | 132 | 12 | 12 | 47 | 47 |
| All rules | 1,304 | 1,304 | 69 | 69 | 290 | 290 |

## Fault 25: an antagonist was read as an activator (metabolic and target engines)

The two engines tested the action types of a bioactivity record by substring, so `ANTAGONIST` and `INVERSE AGONIST` matched `AGONIST` and the drug was treated as an activator and left out of the inhibitor rules.
The action types are tokens joined by ';', and an exact match of whole tokens is now used (`methods/engine_common_v5.py`).
262 of the 15,697 bioactivity records were read wrongly, 169 of them above the engines' thresholds (pChEMBL 6 or more, at most 15 targets), and 60 of those have no mechanism record for the same gene and drug.
The change is nearly inert.
The metabolic output is byte-identical, because the newly eligible pairs are receptor and channel genes that its network does not score.
The target engine gains 35 pairs and loses 19, and 810 scores shift, all in the rule for signed downstream cascades (T3, 1 true treatment in 77 pairs on the labels); no rule count on the labels and no CDG row changes.

| Rule (target engine) | Scored before | Scored after | True before | True after | CDG rows before | CDG rows after |
| --- | --- | --- | --- | --- | --- | --- |
| T1_mixed | 47 | 47 | 5 | 5 | 0 | 0 |
| T1a | 26 | 26 | 12 | 12 | 0 | 0 |
| T1c | 35 | 35 | 1 | 1 | 1 | 1 |
| T2 | 10 | 10 | 1 | 1 | 1 | 1 |
| T3 | 77 | 77 | 1 | 1 | 0 | 0 |
| All rules | 195 | 195 | 20 | 20 | 2 | 2 |
