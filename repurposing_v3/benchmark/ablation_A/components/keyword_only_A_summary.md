# Benchmark v2 result (cofactor component ablation keyword_only on spent block A)

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.049; smallest gain after leaving out one disorder cluster +0.032; gain after dropping the two most influential clusters +0.024.
MPR 0.130 (95% CI 0.054 to 0.205; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.114.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.119 | 0.044 to 0.218 | 0.0006 | 187.1 |
| 5 | 0.333 | 0.191 to 0.525 | 0.0032 | 104.8 |
| 10 | 0.345 | 0.202 to 0.536 | 0.0064 | 54.3 |
| 25 | 0.571 | 0.359 to 0.793 | 0.0159 | 35.9 |
| 100 | 0.750 | 0.593 to 0.910 | 0.0636 | 11.8 |
Baseline popularity: MPR 0.177; method minus baseline -0.047 (95% CI -0.093 to -0.013), one-sided p 0.00125.
Baseline adjacency: MPR 0.390; method minus baseline -0.260 (95% CI -0.348 to -0.179), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.241 against 0.129 (difference +0.112, 95% CI +0.038 to +0.202, one-sided p 0.0002499); top-10 recall difference -0.071 (p 0.7368); top-25 difference +0.119 (p 0.002499); G3b not met.
Secondary vs adjacency: MRR 0.241 against 0.055 (difference +0.186, 95% CI +0.102 to +0.290, one-sided p 0.0002499); top-10 recall difference +0.190 (p 0.00175); top-25 difference +0.369 (p 0.0002499); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.169.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
