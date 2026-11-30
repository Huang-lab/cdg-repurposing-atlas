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

## Fault 14: ties between forms of one drug were broken in favour of version 3 forms (all three engines)

Version 4 multiplied the score of a drug form that is not in the version 3 library by 0.999 (metabolic and target engines), gave the siblings of the matched form 0.998 times its score (metabolic engine), and listed the version 3 form first (suppressor engine).
The comment in the code says that the aim was to prefer the free base over its salts.
But 74% of the library rows are version 3 forms, and 96% of the labelled forms of drugs that have several library forms are (180 of 187), so ties were broken in favour of true treatments.
Breaking ties by identifier has no relation to the labels: the labelled form has the lowest identifier of its drug in only 24% of those cases, about what chance gives, and the lowest identifier is a version 3 form in 46% of the mixed groups.
Every form of a drug now gets the same score, and forms that carry the same score for a gene are ordered by identifier once, at output time, in `engine_common_v5.break_ties_by_identifier` (each next form is 0.00001 lower).
The representative form of a drug in the CDG hits files is the one with the shortest name and then the lowest identifier.

The rule counts do not change, because they collapse forms by parent drug.
The ranking does, and it is measured here with the frozen scorer on the development and block B labels (200 resamples, since only the counts and the ranks matter).
Top-10 hits are unchanged in every engine; mean percentile rank is unchanged; reciprocal rank falls, because the labelled form no longer always comes first among its salts.

| Engine | Labels | Covered | Top-10 hits before | Top-10 hits after | Reciprocal rank before | Reciprocal rank after |
| --- | --- | --- | --- | --- | --- | --- |
| Metabolic | development | 328 | 43 | 43 | 0.0749 | 0.0592 |
| Metabolic | block B | 99 | 20 | 20 | 0.1123 | 0.0987 |
| Target and chaperone | development | 328 | 10 | 10 | 0.0200 | 0.0185 |
| Target and chaperone | block B | 99 | 7 | 7 | 0.0338 | 0.0223 |
| Pathway suppressor | development | 328 | 3 | 3 | 0.0050 | 0.0050 |
| Pathway suppressor | block B | 99 | 0 | 0 | 0.0010 | 0.0010 |

The audit of version 4 estimated that the top-10 hits of the target engine would fall from 7 to 5 on block B and those of the metabolic engine from 20 to 18, by dividing the factor out of the stored scores; a full rerun without the factor shows no such fall, and a fall in reciprocal rank instead.

## Fault 27: the pathway-inhibitor rule read vesicle trafficking and protein modification as metabolism (metabolic engine)

Version 4 called a Reactome pathway metabolic when it lies under Metabolism, under Transport of small molecules or under Post-translational protein modification.
The third root brings the vesicle trafficking of the N-glycosylation pathway into the set (COPII and COPI transport, cargo concentration in the ER).
The rule "an inhibitor of an enzyme or transporter in the same small pathway" therefore paired the vesicle-trafficking genes `GOSR2`, `SEC23A` and `STX5` with perampanel and topiramate, which block receptors and channels.
That rule now counts only pathways under Reactome Metabolism (336 pathways of the 460 that version 4 used).
The rule for approved small molecules that take part in a pathway keeps the wider set, because the protein-modification pathways hold the sugar nucleotides and the transport pathways hold the vitamins.
`shared/pathway_v5/` holds the pinned parent and child table of Reactome release 98 (downloaded 30 Nov 2026), and a test shows that it reproduces the version 4 flag exactly (388 of 388 pathways of the version 4 table).

The engine loses 2,668 of its 34,308 scored pairs in the whole universe, all of them pairs of this rule.
12 more pairs that the rule scored are now scored by the substrate-reduction rule, which gives them a lower score.
The 23 CDG rows that go all belong to this rule.
No true treatment on the labels is lost.
The ranking is unchanged: top-10 hits are 43 and 20, mean percentile rank moves in the fourth decimal (0.4232 to 0.4231), and reciprocal rank is the same.

| Rule | Scored before | Scored after | True before | True after | CDG rows before | CDG rows after |
| --- | --- | --- | --- | --- | --- | --- |
| M1_humangem | 591 | 592 | 8 | 9 | 159 | 159 |
| M1_reactome | 271 | 242 | 7 | 6 | 38 | 15 |
| M2_humangem | 135 | 135 | 0 | 0 | 18 | 18 |
| M3_approved | 175 | 175 | 42 | 42 | 19 | 19 |
| M3_reactome | 132 | 132 | 12 | 12 | 47 | 47 |
| All rules | 1,304 | 1,276 | 69 | 69 | 290 | 267 |

| Engine | Labels | Covered | Top-10 hits before | Top-10 hits after | Mean percentile rank before | Mean percentile rank after |
| --- | --- | --- | --- | --- | --- | --- |
| Metabolic | development | 328 | 43 | 43 | 0.4232 | 0.4231 |
| Metabolic | block B | 99 | 20 | 20 | 0.4001 | 0.4001 |
