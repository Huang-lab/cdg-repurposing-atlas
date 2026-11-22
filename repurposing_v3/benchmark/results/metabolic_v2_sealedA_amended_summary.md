# Benchmark v2 result (metabolic_v2 sealed A (amended gate))

Library size 1572, universe genes 723.
Positives covered: 66 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, gene_outside_method_universe 19, intervention_not_in_library 6.

Gene-specific gain over the shuffle null +0.015; smallest gain after leaving out one disorder cluster +0.008; gain after dropping the two most influential clusters +0.000.
MPR 0.486 (95% CI 0.463 to 0.500; chance 0.5), gene-shuffle p 0.0002, n genes 46, n clusters 29, cluster-balanced MPR 0.488.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0006 | 0.0 |
| 5 | 0.015 | 0.000 to 0.049 | 0.0032 | 4.8 |
| 10 | 0.015 | 0.000 to 0.049 | 0.0064 | 2.4 |
| 25 | 0.015 | 0.000 to 0.049 | 0.0159 | 1.0 |
| 100 | 0.030 | 0.000 to 0.077 | 0.0636 | 0.5 |
Baseline popularity: MPR 0.146; method minus baseline +0.340 (95% CI +0.253 to +0.426), one-sided p 1.
Baseline adjacency: MPR 0.374; method minus baseline +0.111 (95% CI +0.044 to +0.191), one-sided p 0.9995.
Secondary vs popularity: MRR 0.009 against 0.154 (difference -0.145, 95% CI -0.231 to -0.082, one-sided p 1); top-10 recall difference -0.470 (p 1); top-25 difference -0.515 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.009 against 0.061 (difference -0.052, 95% CI -0.105 to -0.014, one-sided p 0.9983); top-10 recall difference -0.152 (p 0.9985); top-25 difference -0.212 (p 1); G3b not met.
Contraindicated pairs covered: 30, Mann-Whitney p 0.244.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": false, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
