# Benchmark v2 result (N1 residual (both) on spent block A (exploratory))

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.186; smallest gain after leaving out one disorder cluster +0.175; gain after dropping the two most influential clusters +0.165.
MPR 0.306 (95% CI 0.222 to 0.376; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.270.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.119 | 0.041 to 0.232 | 0.0006 | 187.1 |
| 5 | 0.262 | 0.139 to 0.431 | 0.0032 | 82.3 |
| 10 | 0.333 | 0.191 to 0.509 | 0.0064 | 52.4 |
| 25 | 0.381 | 0.241 to 0.564 | 0.0159 | 24.0 |
| 100 | 0.405 | 0.268 to 0.579 | 0.0636 | 6.4 |
Baseline popularity: MPR 0.177; method minus baseline +0.129 (95% CI +0.029 to +0.231), one-sided p 0.9948.
Baseline adjacency: MPR 0.390; method minus baseline -0.084 (95% CI -0.148 to -0.033), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.196 against 0.129 (difference +0.067, 95% CI -0.031 to +0.187, one-sided p 0.08873); top-10 recall difference -0.083 (p 0.7481); top-25 difference -0.071 (p 0.7288); G3b not met.
Secondary vs adjacency: MRR 0.196 against 0.055 (difference +0.141, 95% CI +0.076 to +0.233, one-sided p 0.0002499); top-10 recall difference +0.179 (p 0.0002499); top-25 difference +0.179 (p 0.0004999); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.144.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
