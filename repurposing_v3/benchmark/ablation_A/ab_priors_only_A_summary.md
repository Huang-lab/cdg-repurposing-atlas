# Benchmark v2 result (ab_priors_only on sealed A (exploratory ablation))

Library size 1572, universe genes 3397.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.000; smallest gain after leaving out one disorder cluster +0.000; gain after dropping the two most influential clusters +0.000.
MPR 0.181 (95% CI 0.095 to 0.270; chance 0.5), gene-shuffle p 1, n genes 59, n clusters 35, cluster-balanced MPR 0.170.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0006 | 0.0 |
| 5 | 0.107 | 0.040 to 0.212 | 0.0032 | 33.7 |
| 10 | 0.107 | 0.040 to 0.211 | 0.0064 | 16.8 |
| 25 | 0.452 | 0.259 to 0.659 | 0.0159 | 28.4 |
| 100 | 0.667 | 0.496 to 0.839 | 0.0636 | 10.5 |
Baseline popularity: MPR 0.177; method minus baseline +0.003 (95% CI +0.003 to +0.004), one-sided p 1.
Baseline adjacency: MPR 0.390; method minus baseline -0.209 (95% CI -0.318 to -0.102), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.061 against 0.129 (difference -0.068, 95% CI -0.108 to -0.039, one-sided p 1); top-10 recall difference -0.310 (p 1); top-25 difference +0.000 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.061 against 0.055 (difference +0.006, 95% CI -0.036 to +0.043, one-sided p 0.3654); top-10 recall difference -0.048 (p 0.7846); top-25 difference +0.250 (p 0.02399); G3b not met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.972.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
