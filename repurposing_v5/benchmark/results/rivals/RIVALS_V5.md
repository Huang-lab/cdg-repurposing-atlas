# The default ranker K1 against its three rivals

This work is for non-commercial research use only.
Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.

## In short

- On the drug track, K1 stays.
- On the drug track, K2 beats K1 by more than one standard error, but its safety AUC (0.632) is below 0.65, so it is not eligible.
- On the nutrient track, K1 stays.

## What was compared

Protocol section 4.5 says that the default ranker K1 stays unless a rival beats it on the development and block B labels.

- K1 is the default ranker (the best record among the rules that fire), no fitted weight.
- K1b is K1 with the noisy-OR of the best record of each family of rules (1 minus the product of 1 minus each family's best record) instead of the single best record, no fitted weight.
- K0 is the version 4 encoding with one fitted weight pair per engine.
- K2 is the sign-constrained pairwise fit of version 4 with two weights per rule.

An engine is one of the programs that propose leads: the metabolic, target and chaperone, and suppressor engines, and the stored flux and cofactor evidence of version 3.
A rule is one layer of an engine or one kind of cofactor evidence, and the rule table of version 5 lists 17 rules for the drug track and 36 rules for the nutrient track.
K0 and K2 have fitted weights, so each outer fold fits them on its training clusters only, with the penalty chosen by a second cross-validation inside those clusters.
K1 and K1b have no fitted weight, but their records (how often each rule pointed at a true treatment) are counted on the training clusters of the fold only.

## How it was compared

The labels are the development and block B files, and nothing else is read: block C, block D and the curated CDG set play no part.
The clusters are the disorder clusters of the labels, and a cluster is never split between training and test.
The cross-validation has 8 outer folds and 5 random seeds (20261130, 20261131, 20261132, 20261133, 20261134).
The score is the cluster-balanced mean reciprocal rank.
For every true treatment of a gene we take 1 divided by the position of that item in the gene's ordered list of all library items.
Items that a model does not list tie below every listed item and share the middle position, exactly as the frozen scorer counts.
The reciprocal ranks are averaged inside a cluster and then over clusters, so every cluster counts once.
A value of 1 would mean that every true treatment is first, and 0.01 would mean that it is typically around position 100.
The safety AUC is the share of (contraindicated, true treatment) pairs in which the contraindicated pair ranks below the true treatment, with ties counting half.
It pools the test folds of a seed, and 0.5 is chance.
The standard error of a difference comes from a cluster bootstrap with 2,000 resamples and seed 20261130, paired over clusters, on the per-cluster scores averaged over the seeds.

The decision rule, as coded in `decide`:

- K1 stays unless a rival wins.
- A rival wins when its cluster-balanced mean reciprocal rank is above that of K1 by more than one standard error of the paired difference (cluster bootstrap, 2,000 resamples, seed 20261130, paired over clusters, averaged over the 5 seeds).
- A rival must also keep a cross-validated safety AUC of at least 0.65 (the mean over the 5 seeds) to be eligible.
- Among the rivals that win and are eligible, the one with the fewest fitted weights is taken (a tie goes to the larger gain, then to the name).

## Results for the drug track

There are 424 true-treatment pairs in 116 clusters that have one, and 136 contraindicated pairs; 132 clusters were spread over the folds.

| Model | Fitted weights | Cluster-balanced MRR | Difference from K1 | Standard error | 95% interval of the difference | Safety AUC | Wins by more than 1 SE | Eligible | Taken |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| K1 | 0 | 0.1324 | reference | reference | reference | 0.635 | - | - | yes |
| K1b | 0 | 0.1324 | -0.0001 | 0.0004 | -0.0010 to +0.0007 | 0.635 | no | no | no |
| K0 | 8 | 0.1354 | +0.0029 | 0.0081 | -0.0121 to +0.0198 | 0.644 | no | no | no |
| K2 | 34 | 0.1365 | +0.0040 | 0.0038 | -0.0033 to +0.0118 | 0.632 | yes | no | no |

Cluster-balanced MRR of each seed:

| Seed | K1 | K1b | K0 | K2 |
| --- | --- | --- | --- | --- |
| 20261130 | 0.1316 | 0.1314 | 0.1358 | 0.1357 |
| 20261131 | 0.1315 | 0.1321 | 0.1362 | 0.1361 |
| 20261132 | 0.1339 | 0.1337 | 0.1362 | 0.1385 |
| 20261133 | 0.1327 | 0.1320 | 0.1330 | 0.1340 |
| 20261134 | 0.1325 | 0.1326 | 0.1358 | 0.1381 |

Decision for the drug track: K1 stays.
K0 does not win by more than one standard error.
K1b does not win by more than one standard error.
K2 wins by more than one standard error but its safety AUC is below 0.65.
The safety AUC of K1 itself is 0.635 (lowest seed 0.635); K1 is the default and is not held to the floor.
On this measure K1 itself is below 0.65, so the floor is stricter than the default.
K0 has 8 fitted weights; in the outer fits 5.2 of them were not zero on average, and the penalty most often chosen was C = 10 with safety weight 3 (24 of 40 fits).
K2 has 34 fitted weights; in the outer fits 25.3 of them were not zero on average, and the penalty most often chosen was C = 0.1 with safety weight 1 (14 of 40 fits).

## Results for the nutrient track

There are 303 true-treatment pairs in 97 clusters that have one, and 91 contraindicated pairs; 116 clusters were spread over the folds.

| Model | Fitted weights | Cluster-balanced MRR | Difference from K1 | Standard error | 95% interval of the difference | Safety AUC | Wins by more than 1 SE | Eligible | Taken |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| K1 | 0 | 0.2541 | reference | reference | reference | 0.597 | - | - | yes |
| K1b | 0 | 0.2467 | -0.0073 | 0.0048 | -0.0180 to +0.0003 | 0.597 | no | no | no |
| K0 | 4 | 0.2266 | -0.0275 | 0.0169 | -0.0626 to +0.0032 | 0.657 | no | no | no |
| K2 | 72 | 0.2141 | -0.0400 | 0.0170 | -0.0771 to -0.0102 | 0.654 | no | no | no |

Cluster-balanced MRR of each seed:

| Seed | K1 | K1b | K0 | K2 |
| --- | --- | --- | --- | --- |
| 20261130 | 0.2551 | 0.2507 | 0.2267 | 0.2149 |
| 20261131 | 0.2541 | 0.2505 | 0.2267 | 0.2202 |
| 20261132 | 0.2536 | 0.2489 | 0.2267 | 0.2077 |
| 20261133 | 0.2539 | 0.2390 | 0.2260 | 0.2099 |
| 20261134 | 0.2536 | 0.2444 | 0.2267 | 0.2177 |

Decision for the nutrient track: K1 stays.
K0 does not win by more than one standard error.
K1b does not win by more than one standard error.
K2 does not win by more than one standard error.
The safety AUC of K1 itself is 0.597 (lowest seed 0.596); K1 is the default and is not held to the floor.
On this measure K1 itself is below 0.65, so the floor is stricter than the default.
The safety AUC of K2 is below 0.65 in its lowest seed (0.644) and reaches 0.65 on the mean over the seeds, which is the number that the rule uses.
K0 has 4 fitted weights; in the outer fits 3.0 of them were not zero on average, and the penalty most often chosen was C = 0.1 with safety weight 1 (35 of 40 fits).
K2 has 72 fitted weights; in the outer fits 32.0 of them were not zero on average, and the penalty most often chosen was C = 0.3 with safety weight 1 (14 of 40 fits).

## Fitted weights of each rival

K1b has no fitted weight, because its records are counts and not fitted numbers.
The numbers below are nominal: a weight that the sign constraint or the penalty holds at zero still counts, and the average number of weights that were not zero is given with the results of each track.
On the drug track, K0 has 8 fitted weights (one pair for each of 4 engines) and K2 has 34 (one pair for each of 17 rules).
On the nutrient track, K0 has 4 fitted weights (one pair for each of 2 engines) and K2 has 72 (one pair for each of 36 rules).

## Choices where the protocol is silent

K0 uses the engines of the rule table as its engines: the three version 5 engines and the mapped flux accumulation engine on the drug track, and the cofactor evidence and the mapped flux bypass engine on the nutrient track.
K0 reads their official score files, and it leaves out the popularity prior, the contraindication prior and the signed-adjacency feature of version 4, because those are not engines and K1 has none of them.
The strength term of K2 is the order of the item inside the rule for the gene, the same number that K1 adds as its order term (1 for the strongest, falling evenly to 0).
In K1b the order term is that of the rule with the highest record, and a tie of records goes to the larger order.
The penalty grid of K0 and K2 is the grid of version 4 (C of 0.1, 0.3, 1, 3 and 10, safety weight of 1 and 3, the weight of the contraindicated-below-unlabelled term being half of it), and the inner cross-validation has 4 folds.
C is the inverse strength of the penalty on the weights, so a larger C is a weaker penalty, and the safety weight says how much the fit cares that contraindicated pairs rank below true treatments.
The inner choice is the highest cluster-balanced MRR among the settings whose inner safety AUC reaches 0.65 (all settings when none does), and a tie goes to the stronger penalty.
Ranks are counted among the canonical library items of the frozen scorer (4,355 for drugs and 1,045 for nutrients), and a pair that names several forms of one drug takes the mean over them.
The folds are spread over every cluster that has a labelled gene, including clusters that have no true treatment, because their pairs also feed the records.
The safety AUC of a rival is the mean over the 5 seeds, and the lowest seed is reported next to it.
The standard error is the standard deviation of the bootstrap means, and a rival wins when its difference is larger than that number.

## What this does and does not show

The comparison only chooses the ranker that goes to the registered test on block D, and it is not a test on unseen diseases.
The engines and rules were written while the development labels were in view, so the cross-validated scores here are probably higher than they would be on a new disease, for all four models alike.
A small difference between two models is within what the 5 seeds and the cluster bootstrap can resolve, and the decision rule asks for more than one standard error for that reason.

## Run

The run took 8.5 minutes of wall-clock time in 5 worker process(es); this is the only line of the file that changes from run to run.
To repeat it, run `repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/stack_v5/compare_rivals_v5.py` from the repository root.
The inputs were these files (sha256, first 12 characters):

| File | sha256 |
| --- | --- |
| `repurposing_v4/benchmark/truth_v4/truth_v4_dev.csv` | 154a230e133f |
| `repurposing_v4/benchmark/truth_v4/truth_v4_v3B_regression.csv` | d00d90348d40 |
| `repurposing_v4/shared/library_v4/L_drug_approved_v4.csv` | ed303c9a2e5a |
| `repurposing_v4/shared/library_v4/L_nutr_clean_v4.csv` | 7ac0c7a01f40 |
| `repurposing_v4/shared/library_v4/equivalence_v4.csv` | 0e0096dd6af0 |
| `repurposing_v5/benchmark/stack_v5/compare_rivals_v5.py` | 4f276943fd48 |
| `repurposing_v5/benchmark/stack_v5/rivals_v5.py` | 5feed9b04d97 |
| `repurposing_v5/benchmark/stack_v5/rules_v5.json` | c100ad5283bf |
| `repurposing_v5/benchmark/stack_v5/stack_v5.py` | 7478b096e5b4 |
| `repurposing_v5/methods/cofactors_v5/components_long.csv.gz` | 21ef14d3b609 |
| `repurposing_v5/methods/flux_v5/flux_accumulation/scores_long.csv.gz` | d5899ff01800 |
| `repurposing_v5/methods/flux_v5/flux_bypass/scores_long.csv.gz` | d9185d980c02 |
| `repurposing_v5/methods/metabolic_drug_v5/layer_scores_long.csv.gz` | 0dc1cb10b86e |
| `repurposing_v5/methods/metabolic_drug_v5/scores_long.csv.gz` | 195350d47ba9 |
| `repurposing_v5/methods/metabolic_drug_v5/universe_genes.txt` | bfb0771824a0 |
| `repurposing_v5/methods/suppressor_drug_v5/layer_scores_long.csv.gz` | c4def13b77ac |
| `repurposing_v5/methods/suppressor_drug_v5/scores_long.csv.gz` | ef983a5c63a5 |
| `repurposing_v5/methods/target_chaperone_v5/layer_scores_long.csv.gz` | 4ed8cb44cc14 |
| `repurposing_v5/methods/target_chaperone_v5/scores_long.csv.gz` | 6c69bb00a762 |
