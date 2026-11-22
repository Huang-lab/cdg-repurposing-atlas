# Benchmark v2 result (ab_cofactors_metabolic_no_adj on sealed A (exploratory ablation))

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.071; smallest gain after leaving out one disorder cluster +0.055; gain after dropping the two most influential clusters +0.047.
MPR 0.112 (95% CI 0.034 to 0.197; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.085.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.214 | 0.108 to 0.349 | 0.0006 | 336.9 |
| 5 | 0.321 | 0.186 to 0.500 | 0.0032 | 101.1 |
| 10 | 0.405 | 0.252 to 0.600 | 0.0064 | 63.6 |
| 25 | 0.643 | 0.439 to 0.841 | 0.0159 | 40.4 |
| 100 | 0.798 | 0.633 to 0.952 | 0.0636 | 12.5 |
Baseline popularity: MPR 0.177; method minus baseline -0.066 (95% CI -0.116 to -0.028), one-sided p 0.0002499.
Baseline adjacency: MPR 0.390; method minus baseline -0.278 (95% CI -0.374 to -0.187), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.295 against 0.129 (difference +0.166, 95% CI +0.057 to +0.301, one-sided p 0.00125); top-10 recall difference -0.012 (p 0.5356); top-25 difference +0.190 (p 0.0002499); G3b not met.
Secondary vs adjacency: MRR 0.295 against 0.055 (difference +0.240, 95% CI +0.146 to +0.362, one-sided p 0.0002499); top-10 recall difference +0.250 (p 0.0002499); top-25 difference +0.440 (p 0.0002499); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.336.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
