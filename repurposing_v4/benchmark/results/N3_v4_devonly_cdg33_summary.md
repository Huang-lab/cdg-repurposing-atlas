# Benchmark v2 result (N3_v4_devonly on CDG33)

Library size 1572, universe genes 3380.
Positives covered: 10 of 22 (strict only: 9 of 13).
Uncovered reasons: intervention_outside_method_library 12.

Gene-specific gain over the shuffle null +0.324; smallest gain after leaving out one disorder cluster +0.306; gain after dropping the two most influential clusters +0.285.
MPR 0.115 (95% CI 0.014 to 0.221; chance 0.5), gene-shuffle p 9.999e-05, n genes 9, n clusters 9, cluster-balanced MPR 0.099.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.200 | 0.000 to 0.417 | 0.0006 | 314.4 |
| 5 | 0.400 | 0.111 to 0.700 | 0.0032 | 125.8 |
| 10 | 0.400 | 0.111 to 0.667 | 0.0064 | 62.9 |
| 25 | 0.400 | 0.111 to 0.667 | 0.0159 | 25.2 |
| 100 | 0.800 | 0.583 to 1.000 | 0.0636 | 12.6 |
Baseline popularity: MPR 0.512; method minus baseline -0.397 (95% CI -0.498 to -0.290), one-sided p 9.999e-05.
Baseline adjacency: MPR 0.401; method minus baseline -0.286 (95% CI -0.476 to -0.128), one-sided p 0.0002.
Secondary vs popularity: MRR 0.282 against 0.001 (difference +0.281, 95% CI +0.085 to +0.486, one-sided p 9.999e-05); top-10 recall difference +0.400 (p 0.0042); top-25 difference +0.400 (p 0.005499); G3b met.
Secondary vs adjacency: MRR 0.282 against 0.101 (difference +0.181, 95% CI +0.019 to +0.387, one-sided p 9.999e-05); top-10 recall difference +0.200 (p 0.1074); top-25 difference +0.200 (p 0.104); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": false, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "inconclusive (power)"}
Verdict: **inconclusive (power)**
