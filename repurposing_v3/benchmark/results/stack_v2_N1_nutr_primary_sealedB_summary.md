# Benchmark v2 result (N1_nutr_primary sealed B (Amendment 2))

Library size 1572, universe genes 3380.
Positives covered: 88 of 157 (strict only: 12 of 19).
Uncovered reasons: intervention_outside_method_library 61, intervention_not_in_library 7, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.088; smallest gain after leaving out one disorder cluster +0.045; gain after dropping the two most influential clusters +0.036.
MPR 0.115 (95% CI 0.063 to 0.176; chance 0.5), gene-shuffle p 9.999e-05, n genes 44, n clusters 33, cluster-balanced MPR 0.101.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.080 | 0.028 to 0.160 | 0.0006 | 125.0 |
| 5 | 0.273 | 0.182 to 0.389 | 0.0032 | 85.7 |
| 10 | 0.364 | 0.244 to 0.494 | 0.0064 | 57.2 |
| 25 | 0.523 | 0.373 to 0.672 | 0.0159 | 32.9 |
| 100 | 0.795 | 0.680 to 0.900 | 0.0636 | 12.5 |
Baseline popularity: MPR 0.235; method minus baseline -0.119 (95% CI -0.216 to -0.044), one-sided p 9.999e-05.
Baseline adjacency: MPR 0.428; method minus baseline -0.313 (95% CI -0.376 to -0.249), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.195 against 0.074 (difference +0.121, 95% CI +0.061 to +0.205, one-sided p 9.999e-05); top-10 recall difference +0.170 (p 0.007899); top-25 difference +0.250 (p 0.0003); G3b met.
Secondary vs adjacency: MRR 0.195 against 0.055 (difference +0.140, 95% CI +0.095 to +0.204, one-sided p 9.999e-05); top-10 recall difference +0.216 (p 9.999e-05); top-25 difference +0.375 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 21, Mann-Whitney p 0.547.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
