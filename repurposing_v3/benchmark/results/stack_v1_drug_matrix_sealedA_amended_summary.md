# Benchmark v2 result (stack_v1_drug_matrix sealed A (amended gate))

Library size 11155, universe genes 3397.
Positives covered: 71 of 162 (strict only: 12 of 23).
Uncovered reasons: intervention_outside_method_library 85, intervention_not_in_library 6.

Gene-specific gain over the shuffle null -0.005; smallest gain after leaving out one disorder cluster -0.012; gain after dropping the two most influential clusters -0.021.
MPR 0.056 (95% CI 0.019 to 0.128; chance 0.5), gene-shuffle p 0.9672, n genes 31, n clusters 17, cluster-balanced MPR 0.070.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.070 | 0.013 to 0.173 | 0.0001 | 785.6 |
| 5 | 0.183 | 0.048 to 0.405 | 0.0004 | 408.5 |
| 10 | 0.225 | 0.086 to 0.471 | 0.0009 | 251.4 |
| 25 | 0.324 | 0.121 to 0.678 | 0.0022 | 144.5 |
| 100 | 0.592 | 0.418 to 0.824 | 0.0090 | 66.0 |
Baseline popularity: MPR 0.339; method minus baseline -0.283 (95% CI -0.398 to -0.103), one-sided p 0.0002499.
Baseline adjacency: MPR 0.493; method minus baseline -0.437 (95% CI -0.477 to -0.360), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.122 against 0.114 (difference +0.009, 95% CI +0.003 to +0.013, one-sided p 0.007748); top-10 recall difference +0.014 (p 0.3454); top-25 difference +0.113 (p 0.002); G3b not met.
Secondary vs adjacency: MRR 0.122 against 0.014 (difference +0.108, 95% CI +0.026 to +0.241, one-sided p 0.005749); top-10 recall difference +0.211 (p 0.00125); top-25 difference +0.310 (p 0.0002499); G3b met.
Contraindicated pairs covered: 29, Mann-Whitney p 2.19e-05.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
