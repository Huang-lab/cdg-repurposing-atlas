# Benchmark v2 result (stack_v1_nutr sealed A (amended gate, equivalence ids fixed))

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.070; smallest gain after leaving out one disorder cluster +0.054; gain after dropping the two most influential clusters +0.050.
MPR 0.111 (95% CI 0.035 to 0.189; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.090.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.179 | 0.087 to 0.300 | 0.0006 | 280.7 |
| 5 | 0.357 | 0.212 to 0.547 | 0.0032 | 112.3 |
| 10 | 0.429 | 0.265 to 0.639 | 0.0064 | 67.4 |
| 25 | 0.667 | 0.461 to 0.868 | 0.0159 | 41.9 |
| 100 | 0.798 | 0.647 to 0.946 | 0.0636 | 12.5 |
Baseline popularity: MPR 0.177; method minus baseline -0.066 (95% CI -0.115 to -0.029), one-sided p 0.0004999.
Baseline adjacency: MPR 0.390; method minus baseline -0.279 (95% CI -0.370 to -0.193), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.276 against 0.129 (difference +0.147, 95% CI +0.051 to +0.265, one-sided p 0.00125); top-10 recall difference +0.012 (p 0.4374); top-25 difference +0.214 (p 0.0002499); G3b not met.
Secondary vs adjacency: MRR 0.276 against 0.055 (difference +0.221, 95% CI +0.136 to +0.330, one-sided p 0.0002499); top-10 recall difference +0.274 (p 0.0002499); top-25 difference +0.464 (p 0.0002499); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.0715.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
