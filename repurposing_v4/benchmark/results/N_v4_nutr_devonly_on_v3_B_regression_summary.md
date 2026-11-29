# Benchmark v2 result (N_v4_nutr_devonly_on_v3_B_regression)

Library size 1045, universe genes 7206.
Positives covered: 90 of 155 (strict only: 12 of 18).
Uncovered reasons: intervention_outside_method_library 59, intervention_not_in_library 6.

Gene-specific gain over the shuffle null +0.020; smallest gain after leaving out one disorder cluster +0.015; gain after dropping the two most influential clusters +0.009.
MPR 0.126 (95% CI 0.072 to 0.198; chance 0.5), gene-shuffle p 0.0007999, n genes 45, n clusters 33, cluster-balanced MPR 0.143.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.233 | 0.152 to 0.322 | 0.0010 | 243.8 |
| 5 | 0.378 | 0.235 to 0.525 | 0.0048 | 79.0 |
| 10 | 0.433 | 0.275 to 0.571 | 0.0096 | 45.3 |
| 25 | 0.533 | 0.389 to 0.667 | 0.0239 | 22.3 |
| 100 | 0.833 | 0.753 to 0.908 | 0.0957 | 8.7 |
Baseline popularity: MPR 0.123; method minus baseline +0.003 (95% CI -0.031 to +0.042), one-sided p 0.5747.
Baseline adjacency: MPR 0.381; method minus baseline -0.255 (95% CI -0.333 to -0.165), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.322 against 0.108 (difference +0.213, 95% CI +0.108 to +0.345, one-sided p 9.999e-05); top-10 recall difference +0.189 (p 0.0029); top-25 difference +0.222 (p 9.999e-05); G3b met.
Secondary vs adjacency: MRR 0.322 against 0.075 (difference +0.247, 95% CI +0.151 to +0.357, one-sided p 9.999e-05); top-10 recall difference +0.233 (p 0.0005); top-25 difference +0.289 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 21, Mann-Whitney p 0.000457.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
