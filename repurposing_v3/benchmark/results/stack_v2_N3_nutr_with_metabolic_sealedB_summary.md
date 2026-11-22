# Benchmark v2 result (N3_nutr_with_metabolic sealed B (Amendment 2))

Library size 1572, universe genes 3380.
Positives covered: 88 of 157 (strict only: 12 of 19).
Uncovered reasons: intervention_outside_method_library 61, intervention_not_in_library 7, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.089; smallest gain after leaving out one disorder cluster +0.045; gain after dropping the two most influential clusters +0.037.
MPR 0.115 (95% CI 0.063 to 0.176; chance 0.5), gene-shuffle p 9.999e-05, n genes 44, n clusters 33, cluster-balanced MPR 0.101.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.091 | 0.036 to 0.180 | 0.0006 | 142.9 |
| 5 | 0.330 | 0.236 to 0.439 | 0.0032 | 103.6 |
| 10 | 0.386 | 0.246 to 0.551 | 0.0064 | 60.7 |
| 25 | 0.523 | 0.373 to 0.672 | 0.0159 | 32.9 |
| 100 | 0.795 | 0.680 to 0.900 | 0.0636 | 12.5 |
Baseline popularity: MPR 0.235; method minus baseline -0.119 (95% CI -0.216 to -0.044), one-sided p 9.999e-05.
Baseline adjacency: MPR 0.428; method minus baseline -0.313 (95% CI -0.377 to -0.250), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.230 against 0.074 (difference +0.155, 95% CI +0.070 to +0.265, one-sided p 9.999e-05); top-10 recall difference +0.193 (p 0.007899); top-25 difference +0.250 (p 0.0003); G3b met.
Secondary vs adjacency: MRR 0.230 against 0.055 (difference +0.174, 95% CI +0.103 to +0.267, one-sided p 9.999e-05); top-10 recall difference +0.239 (p 9.999e-05); top-25 difference +0.375 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 21, Mann-Whitney p 0.483.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
