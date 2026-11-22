# Benchmark v2 result (ab_adjacency_only on sealed A (exploratory ablation))

Library size 1572, universe genes 3397.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.037; smallest gain after leaving out one disorder cluster +0.020; gain after dropping the two most influential clusters +0.009.
MPR 0.143 (95% CI 0.070 to 0.218; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.137.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.048 | 0.010 to 0.110 | 0.0006 | 74.9 |
| 5 | 0.214 | 0.104 to 0.385 | 0.0032 | 67.4 |
| 10 | 0.238 | 0.122 to 0.412 | 0.0064 | 37.4 |
| 25 | 0.524 | 0.319 to 0.739 | 0.0159 | 32.9 |
| 100 | 0.726 | 0.571 to 0.884 | 0.0636 | 11.4 |
Baseline popularity: MPR 0.177; method minus baseline -0.034 (95% CI -0.078 to -0.000), one-sided p 0.02424.
Baseline adjacency: MPR 0.390; method minus baseline -0.247 (95% CI -0.332 to -0.165), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.168 against 0.129 (difference +0.039, 95% CI +0.003 to +0.091, one-sided p 0.017); top-10 recall difference -0.179 (p 0.9505); top-25 difference +0.071 (p 0.01575); G3b not met.
Secondary vs adjacency: MRR 0.168 against 0.055 (difference +0.113, 95% CI +0.056 to +0.186, one-sided p 0.0002499); top-10 recall difference +0.083 (p 0.1012); top-25 difference +0.321 (p 0.002249); G3b not met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.43.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
