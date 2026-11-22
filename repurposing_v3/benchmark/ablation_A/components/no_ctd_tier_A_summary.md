# Benchmark v2 result (cofactor component ablation no_ctd_tier on spent block A)

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.056; smallest gain after leaving out one disorder cluster +0.040; gain after dropping the two most influential clusters +0.033.
MPR 0.123 (95% CI 0.047 to 0.199; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.109.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.179 | 0.087 to 0.300 | 0.0006 | 280.7 |
| 5 | 0.381 | 0.230 to 0.586 | 0.0032 | 119.8 |
| 10 | 0.417 | 0.254 to 0.627 | 0.0064 | 65.5 |
| 25 | 0.643 | 0.435 to 0.848 | 0.0159 | 40.4 |
| 100 | 0.774 | 0.630 to 0.922 | 0.0636 | 12.2 |
Baseline popularity: MPR 0.177; method minus baseline -0.054 (95% CI -0.100 to -0.018), one-sided p 0.0009998.
Baseline adjacency: MPR 0.390; method minus baseline -0.267 (95% CI -0.357 to -0.183), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.285 against 0.129 (difference +0.156, 95% CI +0.063 to +0.273, one-sided p 0.0002499); top-10 recall difference +0.000 (p 0.4754); top-25 difference +0.190 (p 0.0002499); G3b not met.
Secondary vs adjacency: MRR 0.285 against 0.055 (difference +0.230, 95% CI +0.140 to +0.342, one-sided p 0.0002499); top-10 recall difference +0.262 (p 0.0002499); top-25 difference +0.440 (p 0.0002499); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.075.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
