# What changed from version 4, and what it did to the results

This file says what the check of version 4 found on 30 Nov 2026, what version 5 did about each finding, and what that did to the results.
Every figure comes from a file of the repository; the files are named in `README.md`, `METHODS.md` and `TABLES.md`.
An item is marked "re-derived" when its number was reproduced from the repository for this document.
This work is for non-commercial research use only, and every lead is a hypothesis for the bench and never a recommendation.
Version 4 stays in the repository, frozen and reproducible, as an archive.

## 1 What the check of version 4 found

- Known treatments were not at the top.
  Version 4 had 12 treatments that the project itself had curated as well supported (the strict positives of `repurposing_v3/shared/truth_set.csv`).
  In its tables 2 of the 12 were first for their gene, 6 were in the first three, and 4 were not in the tables at all (re-derived).
  Zinc stood above mannose for `MPI`, selenium above galactose for `PGM1`, and uridine was tenth for `CAD`.
- Sources were not checked.
  Five of the seven PubMed identifiers on the public pages pointed to papers about something else (the leads for `NGLY1`, `SLC26A2` and `MAGT1`).
  The first lead for `MAGT1`, magnesium, had been tested in a placebo-controlled crossover trial that found no change and was stopped.
- Most rows came from an engine without skill.
  Of the 1,626 drug rows, 1,484 came from the transcript and paralog engine, which showed no skill on any block, and 142 came from the other engines (re-derived).
  Some rows were rule artifacts: acetate, the leaving group of every deacetylation, was a lead for 23 genes; metformin was the first drug for `MPI` and `GFPT1`, and the alpha-glucosidase inhibitors acarbose and miglitol were among the first three drugs for `MPI`, `PMM2` and `GFPT1` (re-derived); lithium was a lead for seven genes of the GPI anchor.
- The ranker read only the position of a lead inside the list of an engine, so a weak hit counted as much as a strong one.
- The rules that give nearly every CDG lead had no test on diseases that they had not seen, and block C was not blind.
- Safety was thin.
  There was a class exclusion and a flag for a boxed warning.
  Of the 218 nutrient rows, 211 carried only the standard sentence "Research hypothesis for bench testing only; never clinical advice", none carried a hazard note of the nutrient, and manganese was first for 27 genes (re-derived).
- There was no place for treatments that were tried and did not help, such as epalrestat in `PMM2`.

## 2 What version 5 did about each finding

| Finding | What version 5 does |
| --- | --- |
| Known treatments not first | Evidence comes first: what was used in patients, then what worked in a laboratory model, then predictions. A prediction never sits above an evidence row. |
| Sources not checked | Every cited record is checked by script (the identifier resolves, the record is not retracted, its title or abstract names the gene or its disorder), the quote of a graded row must be found in the record, and nothing is cited from memory. |
| Engine without skill, rule artifacts | The transcript and paralog engine is not carried forward. Eight faults of the other engines were fixed one at a time, each with a regression test (`methods/ENGINE_CHANGES_V5.md`). |
| Ranker blind to strength | A lead is scored by the past record of the rule that lists it, with no fitted weight, and a prediction is shown only if the rule is tested and its record is at least 1 in 20. |
| No unseen test | Block D, built once from a public database after the freeze, was scored once. It is the only blind test, and it did not validate the primary model (`METHODS.md`, section 8). |
| Safety thin | Every row has a safety grade from structured public data, with a fixed sentence for every reason. A missing source counts as caution. |
| No place for failures | A table of what was tried or must be avoided, with harm, futility in a controlled trial and documented mechanistic reasons typed apart, and conflicting evidence as its own state. |
| One list per gene | One list per gene and disease form, because evidence does not transfer between forms. |

The corrections of the public pages of version 4 on 30 Nov 2026 (the five identifiers, the notes on magnesium for `MAGT1` and on galactose and lactose for `GALE` and `GALM`) are listed in `repurposing_v4/KNOWN_DEFECTS.md`.

## 3 What it did to the results

- The 12 treatments that the project curated are all in group 1 or group 2 of version 5 (re-derived).
  Eleven are the first row of their group (ten in group 1, and miglustat for `DHDDS` in group 2), and the combination of manganese and D-galactose for `TMEM165` is third (its two parts are first and second).
  This check carries no weight as a test: the curated treatments are among the inputs of the evidence layer, so it shows that the lists keep them, and not that the method finds them.
- The graded literature adds what no earlier round had.
  In group 1, 29 of the 44 rows rest on the graded literature alone, among them the diets for galactosemia and for hereditary fructose intolerance, two treatments of `GNE` myopathy that were tested in trials (N-acetylmannosamine and 6'-sialyllactose), nicotinamide mononucleotide for the dominant form of `DHDDS`, and stem cell transplantation for four genes (re-derived).
  Each of them is a report of a treatment in patients, shown with its source and its level, and none of them is a prediction.
- What went away is mostly the old predictions.
  Version 4 showed rows for 180 of the 198 genes; version 5 shows a predicted row for 8 genes and says "no lead meets the bar yet" for the genes that have none (re-derived).
  There is no row in any group for 103 genes, which means that the evidence layer holds no treatment in patients, in a model or aimed at a symptom for them and that no prediction meets the bar.
- The tried-or-avoid table holds 39 pairs on 27 genes, among them palovarotene for `EXT1` and `EXT2`, epalrestat for `PMM2`, magnesium for `MAGT1` (a conflict whose strongest record against it is the trial that found no benefit) and the sugars that a deficiency restricts (galactose for `GALT`, `GALK1`, `GALE` and `GALM`, and lactose for `GALT`, `GALE` and `GALM`).
- On the blind block the primary model of version 5 is not better than version 4 in a way that the test can show.
  On the pairs that both cover, the difference of the average position of a true treatment is +0.021 on the drug track (interval from -0.004 to +0.060) and -0.001 on the nutrient track, and the test does not show that version 5 places true treatments better (`benchmark/results/SIDE_ANALYSES_V5.md`).
  On the nutrient track the interval of that difference is from -0.0016 to -0.0002, which excludes zero in favour of version 5, and the gain is 0.0007 of the library.
  The strength of version 5 is therefore the evidence layer and not the ranker.

## 4 What did not change

- The libraries of drugs and nutrients and their item groups are those of version 4, so chance levels are comparable.
- The scorer, its gates and its seeds are those of version 3 and version 4; block D was scored with them once, and it is never scored again.
- Versions 3 and 4 are unchanged, apart from the corrections of 30 Nov 2026 to the public pages of version 4.
- Nothing here was tested at the bench, and no glycosylation biochemist has reviewed the lists.
