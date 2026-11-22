# Benchmark v2 result (cofactor component ablation ctd_tier_only on spent block A)

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.062; smallest gain after leaving out one disorder cluster +0.046; gain after dropping the two most influential clusters +0.041.
MPR 0.118 (95% CI 0.043 to 0.194; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.095.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.131 | 0.048 to 0.239 | 0.0006 | 205.9 |
| 5 | 0.298 | 0.162 to 0.473 | 0.0032 | 93.6 |
| 10 | 0.333 | 0.196 to 0.523 | 0.0064 | 52.4 |
| 25 | 0.595 | 0.381 to 0.817 | 0.0159 | 37.4 |
| 100 | 0.774 | 0.610 to 0.935 | 0.0636 | 12.2 |
Baseline popularity: MPR 0.177; method minus baseline -0.059 (95% CI -0.107 to -0.022), one-sided p 0.0002499.
Baseline adjacency: MPR 0.390; method minus baseline -0.271 (95% CI -0.362 to -0.188), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.233 against 0.129 (difference +0.104, 95% CI +0.019 to +0.210, one-sided p 0.005999); top-10 recall difference -0.083 (p 0.7718); top-25 difference +0.143 (p 0.0002499); G3b not met.
Secondary vs adjacency: MRR 0.233 against 0.055 (difference +0.178, 95% CI +0.099 to +0.274, one-sided p 0.0002499); top-10 recall difference +0.179 (p 0.00175); top-25 difference +0.393 (p 0.0002499); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.261.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
