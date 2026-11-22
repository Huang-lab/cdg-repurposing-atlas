# Benchmark v2 result (cofactor component ablation km_pathway_only on spent block A)

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.055; smallest gain after leaving out one disorder cluster +0.039; gain after dropping the two most influential clusters +0.032.
MPR 0.124 (95% CI 0.048 to 0.200; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.111.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.155 | 0.074 to 0.270 | 0.0006 | 243.3 |
| 5 | 0.321 | 0.184 to 0.500 | 0.0032 | 101.1 |
| 10 | 0.345 | 0.206 to 0.536 | 0.0064 | 54.3 |
| 25 | 0.583 | 0.372 to 0.795 | 0.0159 | 36.7 |
| 100 | 0.762 | 0.603 to 0.922 | 0.0636 | 12.0 |
Baseline popularity: MPR 0.177; method minus baseline -0.053 (95% CI -0.099 to -0.017), one-sided p 0.0004999.
Baseline adjacency: MPR 0.390; method minus baseline -0.266 (95% CI -0.356 to -0.181), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.269 against 0.129 (difference +0.140, 95% CI +0.058 to +0.252, one-sided p 0.0002499); top-10 recall difference -0.071 (p 0.7253); top-25 difference +0.131 (p 0.002999); G3b not met.
Secondary vs adjacency: MRR 0.269 against 0.055 (difference +0.214, 95% CI +0.130 to +0.316, one-sided p 0.0002499); top-10 recall difference +0.190 (p 0.0002499); top-25 difference +0.381 (p 0.0002499); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.169.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
