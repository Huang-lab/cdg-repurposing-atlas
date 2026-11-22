# Benchmark v2 result (ab_full_with_metabolic on sealed A (exploratory ablation))

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.077; smallest gain after leaving out one disorder cluster +0.061; gain after dropping the two most influential clusters +0.058.
MPR 0.105 (95% CI 0.032 to 0.183; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.083.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.179 | 0.087 to 0.300 | 0.0006 | 280.7 |
| 5 | 0.357 | 0.212 to 0.547 | 0.0032 | 112.3 |
| 10 | 0.440 | 0.275 to 0.656 | 0.0064 | 69.2 |
| 25 | 0.667 | 0.461 to 0.868 | 0.0159 | 41.9 |
| 100 | 0.810 | 0.663 to 0.952 | 0.0636 | 12.7 |
Baseline popularity: MPR 0.177; method minus baseline -0.072 (95% CI -0.121 to -0.034), one-sided p 0.0002499.
Baseline adjacency: MPR 0.390; method minus baseline -0.285 (95% CI -0.375 to -0.199), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.281 against 0.129 (difference +0.152, 95% CI +0.055 to +0.270, one-sided p 0.00125); top-10 recall difference +0.024 (p 0.4014); top-25 difference +0.214 (p 0.0002499); G3b not met.
Secondary vs adjacency: MRR 0.281 against 0.055 (difference +0.226, 95% CI +0.140 to +0.335, one-sided p 0.0002499); top-10 recall difference +0.286 (p 0.0002499); top-25 difference +0.464 (p 0.0002499); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.0511.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
