# Benchmark v2 result (stack_v1_drug_nomatrix sealed A (amended gate))

Library size 11155, universe genes 3397.
Positives covered: 71 of 162 (strict only: 12 of 23).
Uncovered reasons: intervention_outside_method_library 85, intervention_not_in_library 6.

Gene-specific gain over the shuffle null +0.055; smallest gain after leaving out one disorder cluster +0.016; gain after dropping the two most influential clusters -0.001.
MPR 0.223 (95% CI 0.091 to 0.329; chance 0.5), gene-shuffle p 0.0002, n genes 31, n clusters 17, cluster-balanced MPR 0.216.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.070 | 0.013 to 0.173 | 0.0001 | 785.6 |
| 5 | 0.155 | 0.045 to 0.352 | 0.0004 | 345.6 |
| 10 | 0.211 | 0.073 to 0.458 | 0.0009 | 235.7 |
| 25 | 0.211 | 0.072 to 0.463 | 0.0022 | 94.3 |
| 100 | 0.423 | 0.207 to 0.769 | 0.0090 | 47.1 |
Baseline popularity: MPR 0.339; method minus baseline -0.116 (95% CI -0.208 to +0.010), one-sided p 0.04024.
Baseline adjacency: MPR 0.493; method minus baseline -0.270 (95% CI -0.404 to -0.155), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.116 against 0.114 (difference +0.003, 95% CI +0.000 to +0.007, one-sided p 0.01225); top-10 recall difference +0.000 (p 1); top-25 difference +0.000 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.116 against 0.014 (difference +0.102, 95% CI +0.021 to +0.236, one-sided p 0.007498); top-10 recall difference +0.197 (p 0.002999); top-25 difference +0.197 (p 0.002999); G3b met.
Contraindicated pairs covered: 29, Mann-Whitney p 6.29e-08.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
