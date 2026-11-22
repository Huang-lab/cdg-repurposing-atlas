# Benchmark v2 result (cofactor component ablation product_only on spent block A)

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.037; smallest gain after leaving out one disorder cluster +0.020; gain after dropping the two most influential clusters +0.010.
MPR 0.143 (95% CI 0.070 to 0.217; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.137.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.036 | 0.000 to 0.089 | 0.0006 | 56.1 |
| 5 | 0.214 | 0.104 to 0.385 | 0.0032 | 67.4 |
| 10 | 0.238 | 0.122 to 0.412 | 0.0064 | 37.4 |
| 25 | 0.536 | 0.346 to 0.739 | 0.0159 | 33.7 |
| 100 | 0.738 | 0.598 to 0.884 | 0.0636 | 11.6 |
Baseline popularity: MPR 0.177; method minus baseline -0.034 (95% CI -0.078 to +0.000), one-sided p 0.02724.
Baseline adjacency: MPR 0.390; method minus baseline -0.247 (95% CI -0.332 to -0.166), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.151 against 0.129 (difference +0.023, 95% CI -0.009 to +0.064, one-sided p 0.09323); top-10 recall difference -0.179 (p 0.9505); top-25 difference +0.083 (p 0.005499); G3b not met.
Secondary vs adjacency: MRR 0.151 against 0.055 (difference +0.097, 95% CI +0.047 to +0.158, one-sided p 0.0002499); top-10 recall difference +0.083 (p 0.1012); top-25 difference +0.333 (p 0.00175); G3b not met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.436.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
