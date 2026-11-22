# Benchmark v2 result (cofactor component ablation transported_only on spent block A)

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.043; smallest gain after leaving out one disorder cluster +0.026; gain after dropping the two most influential clusters +0.017.
MPR 0.137 (95% CI 0.062 to 0.212; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.123.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.095 | 0.026 to 0.200 | 0.0006 | 149.7 |
| 5 | 0.214 | 0.104 to 0.385 | 0.0032 | 67.4 |
| 10 | 0.274 | 0.144 to 0.465 | 0.0064 | 43.0 |
| 25 | 0.560 | 0.352 to 0.768 | 0.0159 | 35.2 |
| 100 | 0.738 | 0.583 to 0.897 | 0.0636 | 11.6 |
Baseline popularity: MPR 0.177; method minus baseline -0.040 (95% CI -0.086 to -0.006), one-sided p 0.007748.
Baseline adjacency: MPR 0.390; method minus baseline -0.253 (95% CI -0.340 to -0.172), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.200 against 0.129 (difference +0.071, 95% CI +0.010 to +0.169, one-sided p 0.006748); top-10 recall difference -0.143 (p 0.8765); top-25 difference +0.107 (p 0.004999); G3b not met.
Secondary vs adjacency: MRR 0.200 against 0.055 (difference +0.145, 95% CI +0.077 to +0.240, one-sided p 0.0002499); top-10 recall difference +0.119 (p 0.004249); top-25 difference +0.357 (p 0.0002499); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.347.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
