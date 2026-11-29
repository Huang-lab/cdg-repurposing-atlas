# Benchmark v2 result (N_v4_nutr_genespec_on_v3_B_regression)

Library size 1045, universe genes 7206.
Positives covered: 90 of 155 (strict only: 12 of 18).
Uncovered reasons: intervention_outside_method_library 59, intervention_not_in_library 6.

Gene-specific gain over the shuffle null +0.163; smallest gain after leaving out one disorder cluster +0.132; gain after dropping the two most influential clusters +0.131.
MPR 0.320 (95% CI 0.240 to 0.393; chance 0.5), gene-shuffle p 9.999e-05, n genes 45, n clusters 33, cluster-balanced MPR 0.296.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.044 | 0.009 to 0.108 | 0.0010 | 46.4 |
| 5 | 0.278 | 0.147 to 0.421 | 0.0048 | 58.1 |
| 10 | 0.378 | 0.238 to 0.535 | 0.0096 | 39.5 |
| 25 | 0.378 | 0.239 to 0.539 | 0.0239 | 15.8 |
| 100 | 0.378 | 0.238 to 0.533 | 0.0957 | 3.9 |
Baseline popularity: MPR 0.123; method minus baseline +0.197 (95% CI +0.123 to +0.270), one-sided p 1.
Baseline adjacency: MPR 0.381; method minus baseline -0.061 (95% CI -0.156 to +0.006), one-sided p 0.0358.
Secondary vs popularity: MRR 0.170 against 0.108 (difference +0.062, 95% CI -0.040 to +0.187, one-sided p 0.1404); top-10 recall difference +0.133 (p 0.118); top-25 difference +0.067 (p 0.3339); G3b not met.
Secondary vs adjacency: MRR 0.170 against 0.075 (difference +0.096, 95% CI +0.025 to +0.193, one-sided p 9.999e-05); top-10 recall difference +0.178 (p 0.0004); top-25 difference +0.133 (p 0.0132); G3b met.
Contraindicated pairs covered: 21, Mann-Whitney p 0.00907.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
