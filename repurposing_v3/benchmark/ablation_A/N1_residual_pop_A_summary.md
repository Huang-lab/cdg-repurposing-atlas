# Benchmark v2 result (N1 residual (pop) on spent block A (exploratory))

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.183; smallest gain after leaving out one disorder cluster +0.171; gain after dropping the two most influential clusters +0.161.
MPR 0.297 (95% CI 0.206 to 0.370; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.258.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.119 | 0.041 to 0.232 | 0.0006 | 187.1 |
| 5 | 0.262 | 0.139 to 0.431 | 0.0032 | 82.3 |
| 10 | 0.333 | 0.191 to 0.509 | 0.0064 | 52.4 |
| 25 | 0.405 | 0.262 to 0.590 | 0.0159 | 25.5 |
| 100 | 0.429 | 0.287 to 0.609 | 0.0636 | 6.7 |
Baseline popularity: MPR 0.177; method minus baseline +0.120 (95% CI +0.018 to +0.224), one-sided p 0.992.
Baseline adjacency: MPR 0.390; method minus baseline -0.093 (95% CI -0.160 to -0.041), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.197 against 0.129 (difference +0.068, 95% CI -0.029 to +0.187, one-sided p 0.08348); top-10 recall difference -0.083 (p 0.7481); top-25 difference -0.048 (p 0.6596); G3b not met.
Secondary vs adjacency: MRR 0.197 against 0.055 (difference +0.142, 95% CI +0.077 to +0.235, one-sided p 0.0002499); top-10 recall difference +0.179 (p 0.0002499); top-25 difference +0.202 (p 0.0004999); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.988.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
