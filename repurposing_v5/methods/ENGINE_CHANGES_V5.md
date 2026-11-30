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

## Faults of the audit of the CDG lists: by-products, and the products of degradative genes (metabolic engine)

The audit of 30 Nov 2026 found acetate as a lead for 23 genes.
Acetate is the leaving group of every deacetylation (the acetate of `PIGL`), so a gene does not lack it, and the same holds for hydrogen peroxide and urea, which the pathway rule listed for genes of the labels (24 and 8 pairs, none a true treatment).
Separately, the enzyme of a gene such as `G6PC3`, `MAN2B2` or `PRKCSH` degrades, trims or dephosphorylates its substrate.
Its defect stores the substrate and does not lack the products, so glucose for `G6PC3` and mannose for `MAN2B2` were rescues by the wording of the rule only.
Two changes were made.
The product, cofactor and pathway-participant rules skip the species that are leaving groups or waste, given by ChEBI identifier (acetate, acetic acid, hydrogen peroxide and urea; three library rows).
The 17 genes of the curated list of degradative genes (copied unchanged from version 3 into `methods/curation_v5/rules_v5.py`, where a test compares the source text) get no product lead and no pathway-participant lead.
A cofactor of the enzyme and the rules of substrate reduction are unchanged for those genes.
Drugs that only have the word in their name (sodium phenylacetate, abiraterone acetate, benzoyl peroxide) are not touched, and a test checks this.

The curated list was written in version 3 after reading CDG outputs, so it is a rule that was motivated by known CDG answers and is entered in `MOTIVATED_BY_TRUTH.csv` when that file is written.
It touches only its 17 genes.
No true treatment on the labels is lost: the 39 pairs that the pathway rule loses on labelled genes are all by-product pairs without a hit.
The hit rate of that rule therefore rises from 12 of 132 to 12 of 93 pairs because items that were never leads are gone, and this is not a finding about the rule.
38 CDG rows go: acetate 23, mannose 5, glucose 6 (two of them the beta form), galactose 1 and three steroids that the pathway rule paired with a degradative gene.
Top-10 hits are unchanged on both label blocks.

| Rule | Scored before | Scored after | True before | True after | CDG rows before | CDG rows after |
| --- | --- | --- | --- | --- | --- | --- |
| M1_humangem | 592 | 592 | 9 | 9 | 159 | 159 |
| M1_reactome | 242 | 242 | 6 | 6 | 15 | 15 |
| M2_humangem | 135 | 135 | 0 | 0 | 18 | 18 |
| M3_approved | 175 | 173 | 42 | 42 | 19 | 12 |
| M3_reactome | 132 | 93 | 12 | 12 | 47 | 16 |
| All rules | 1,276 | 1,235 | 69 | 69 | 267 | 229 |

| Engine | Labels | Covered | Top-10 hits before | Top-10 hits after | Mean percentile rank before | Mean percentile rank after | Reciprocal rank before | Reciprocal rank after |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Metabolic | development | 328 | 43 | 43 | 0.4231 | 0.4231 | 0.0592 | 0.0594 |
| Metabolic | block B | 99 | 20 | 20 | 0.4001 | 0.4000 | 0.0987 | 0.0987 |

## Fault 26: mechanisms were copied to rows that carry another drug's identifier (all three engines)

Version 4 copied the ChEMBL mechanism and bioactivity records of a molecule to every library row that carries its identifier.
96 library rows are approved only because they share the flat structure (the first block of the InChIKey) with an approved drug, and have no max-phase-4 record of their own.
33 of them carry the ChEMBL identifier of a different approved drug, so they received that drug's records.
Cytidine took those of cytarabine (the lead of `TREX1` that the audit found), D-dopa those of levodopa, and the stereoisomers of tetrahydrobiopterin, retinol and vitamin D3 those of the drug they resemble.
The other 63 have a ChEMBL record of their own (lucerastat, arbaclofen, duvoglustat) and keep it.
The 33 rows now carry no mechanism and no bioactivity record (23 mechanism rows and 30 bioactivity rows).

The plan was to give a record only to the rows of one stereo group.
Two rules on the stereo layer of the InChIKey were measured and not used.
Marking a row that has the flat structure of a family member of the parent in the ChEMBL cache and another stereo layer would remove 124 mechanism rows and 188 bioactivity rows.
It also marks the same drug written another way (acarbose, betaine, fluoxetine hydrochloride).
Adding that the name differs too leaves 57 mechanism rows and 90 bioactivity rows, but it still marks rows that are the same drug under another name in the library (for example isoprenaline and alimemazine).
A first version of the fix that removed the records of all 96 skeleton-only rows lost one true pair on the labels (lucerastat for `GLA`, which has a record of its own), and was replaced by the rule above.
The stored tables hold no structures, so the signal of the library itself is used, which deviates from the wording of the plan (amendment 3 of the protocol).

On the labels no rule count changes except one pair of the substrate-reduction rule (no true treatment).
In the whole universe the metabolic engine loses 144 pairs on 143 genes and 106 pairs change score or layer, the target engine loses 98 pairs on 63 genes and 14 change, and the suppressor engine loses 103 pairs on 30 genes, gains 7 and changes 121 (a drug that is no longer excluded for a mechanism it never had comes back).
Cytidine has 91 pairs in the metabolic engine before and 34 after (the rest come from rules that need no mechanism), 32 and 0 in the target engine, and 5 and 0 in the suppressor engine.
Top-10 hits are unchanged on both label blocks; reciprocal rank moves for the target engine on block B and the suppressor engine on the development labels, each through single items.

| Rule (metabolic engine) | Scored before | Scored after | True before | True after | CDG rows before | CDG rows after |
| --- | --- | --- | --- | --- | --- | --- |
| M1_humangem | 592 | 591 | 9 | 9 | 159 | 158 |
| M1_reactome | 242 | 242 | 6 | 6 | 15 | 15 |
| M2_humangem | 135 | 135 | 0 | 0 | 18 | 18 |
| M3_approved | 173 | 173 | 42 | 42 | 12 | 12 |
| M3_reactome | 93 | 93 | 12 | 12 | 16 | 16 |
| All rules | 1,235 | 1,234 | 69 | 69 | 229 | 228 |

The target engine (195 scored pairs, 20 true, 2 CDG rows) and the suppressor engine (132 scored pairs, 3 true, 8 CDG rows) show the same counts before and after on the labels.

| Engine | Labels | Top-10 hits before | Top-10 hits after | Mean percentile rank before | Mean percentile rank after | Reciprocal rank before | Reciprocal rank after |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Metabolic | development | 43 | 43 | 0.4231 | 0.4231 | 0.0594 | 0.0594 |
| Metabolic | block B | 20 | 20 | 0.4000 | 0.4000 | 0.0987 | 0.0987 |
| Target and chaperone | development | 10 | 10 | 0.4803 | 0.4803 | 0.0185 | 0.0185 |
| Target and chaperone | block B | 7 | 7 | 0.4647 | 0.4647 | 0.0223 | 0.0307 |
| Pathway suppressor | development | 3 | 3 | 0.4955 | 0.4955 | 0.0050 | 0.0076 |
| Pathway suppressor | block B | 0 | 0 | 0.4951 | 0.4950 | 0.0010 | 0.0010 |

## Fault found in the audit: the paralog rule made carglumic acid a lead for `CAD` (target engine)

The rule for the pharmacology of a complex partner or a paralog gave carglumic acid a score of 1.8 for `CAD` (the only Tier A row of version 4), because `CAD` and `CPS1` share the EC number 6.3.4.16 in UniProt.
Carglumic acid mimics N-acetylglutamate, the activator of `CPS1` only, so it is no activator of `CAD`, whose enzyme is regulated by UTP and PRPP.
An activator or stabiliser binds a regulatory or binding site that belongs to one protein, while the shared catalytic site is what an inhibitor binds.
The rule therefore no longer transfers an activator, stabiliser or opener from a paralog to a loss-of-function gene.
A complex partner keeps the rule, and so does the paralog rule for gain of function, which transfers inhibitors.
The pair is not removed by name, and the change is general: 13 pairs on 8 genes of the whole universe go (all of the loss-of-function paralog rule, which has 257 pairs before), and one score changes.
No true treatment on the labels is lost, and the ranking is unchanged.
The pathway suppressor engine still lists carglumic acid for `CAD` through its rule for activators of interaction partners (score 0.229, a rule with 3 true pairs among 88 on the labels); that rule is not changed here.

| Rule (target engine) | Scored before | Scored after | True before | True after | CDG rows before | CDG rows after |
| --- | --- | --- | --- | --- | --- | --- |
| T1_mixed | 47 | 47 | 5 | 5 | 0 | 0 |
| T1a | 26 | 26 | 12 | 12 | 0 | 0 |
| T1c | 35 | 35 | 1 | 1 | 1 | 1 |
| T2 | 10 | 9 | 1 | 1 | 1 | 0 |
| T3 | 77 | 77 | 1 | 1 | 0 | 0 |
| All rules | 195 | 194 | 20 | 20 | 2 | 1 |

Top-10 hits (10 and 7), mean percentile rank (0.4803 and 0.4647) and reciprocal rank (0.0185 and 0.0307) of the target engine on the development and block B labels are the same before and after.

## The hand-written CDG gap-fills leave the metabolic engine

Version 4 added nine CDG rows by hand to the metabolic engine, after reading earlier CDG outputs: clodronic acid for `PMM2` and `PGM1` through the enzyme PMM1, four proton pump inhibitors for `NGLY1` through ENGASE, N-acetyl-L-cysteine for `SLC26A2` and `PAPSS2`, and tipiracil for `CAD`.
They fired for the CDG genes only, so no benchmark tested them, and their scores were fixed numbers and not measurements.
They no longer sit in the engine.
The thirteen ideas (the nine rows, and four levers that found no approved drug) are rows of `evidence/proposals_v5.csv`, with the source that was checked against its abstract on 30 Nov 2026 where there is one.
The evidence layer treats them like every other row: a proposal reaches a list only through a record that passes the checks of the protocol (section 8), and a proposal without a record stays out.
15 pairs of the engine go (the nine rows and the other forms of the same drugs), the label counts are unchanged because the rules fired for CDG genes only, and the 228 CDG rows become 219.

| Rule | Scored before | Scored after | True before | True after | CDG rows before | CDG rows after |
| --- | --- | --- | --- | --- | --- | --- |
| M1_humangem | 591 | 591 | 9 | 9 | 158 | 158 |
| M1_reactome | 242 | 242 | 6 | 6 | 15 | 15 |
| M2_humangem | 135 | 135 | 0 | 0 | 18 | 18 |
| M3_approved | 173 | 173 | 42 | 42 | 12 | 12 |
| M3_reactome | 93 | 93 | 12 | 12 | 16 | 16 |
| All rules | 1,234 | 1,234 | 69 | 69 | 228 | 219 |

## Every rule that fires for a pair is written (all three engines)

The scores file of an engine keeps the strongest rule of each (gene, drug) pair.
The ranker of version 5 scores a lead by the past record of the best rule that fires for it, and the rule that wins inside an engine is not always the rule with the best record (for example a pathway-metabolite rule can win over a product rule of lower score).
Each engine now also writes `layer_scores_long.csv.gz`, with one row for every pair and every rule that fires and that rule's own score (the strongest score of that rule for that pair; ties among the forms of one drug are broken by identifier inside each rule).
The scores file, the hits file, the gene list and the scope file are byte-identical to the state before this change in all three engines, so no number of the tables above moves.
The metabolic engine writes 151 KB, the target engine 156 KB and the suppressor engine 81 KB.
A test checks that every winning rule of the scores file is in the layer file with the same score, that there is one row per pair and rule, and that the file does not depend on the hash seed.
The rules of the suppressor engine hardly overlap (two pairs are reached by two rules), while the metabolic and target engines have many such pairs.
