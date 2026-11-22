# Benchmark v2 result (N3_devonly on the 33-row CDG truth (descriptive; methods were built on these rows))

Library size 1572, universe genes 3380.
Positives covered: 10 of 22 (strict only: 9 of 13).
Uncovered reasons: intervention_outside_method_library 12.

Gene-specific gain over the shuffle null -0.004; smallest gain after leaving out one disorder cluster -0.075; gain after dropping the two most influential clusters -0.155.
MPR 0.504 (95% CI 0.254 to 0.781; chance 0.5), gene-shuffle p 0.4021, n genes 9, n clusters 9, cluster-balanced MPR 0.532.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.100 | 0.000 to 0.250 | 0.0006 | 157.2 |
| 5 | 0.200 | 0.000 to 0.417 | 0.0032 | 62.9 |
| 10 | 0.200 | 0.000 to 0.417 | 0.0064 | 31.4 |
| 25 | 0.400 | 0.111 to 0.667 | 0.0159 | 25.2 |
| 100 | 0.400 | 0.111 to 0.700 | 0.0636 | 6.3 |
Baseline popularity: MPR 0.512; method minus baseline -0.008 (95% CI -0.279 to +0.290), one-sided p 0.4451.
Baseline adjacency: MPR 0.401; method minus baseline +0.103 (95% CI -0.132 to +0.334), one-sided p 0.8608.
Secondary vs popularity: MRR 0.150 against 0.001 (difference +0.148, 95% CI +0.016 to +0.291, one-sided p 0.006248); top-10 recall difference +0.200 (p 0.105); top-25 difference +0.400 (p 0.004749); G3b not met.
Secondary vs adjacency: MRR 0.150 against 0.101 (difference +0.049, 95% CI -0.000 to +0.096, one-sided p 0.03024); top-10 recall difference +0.000 (p 1); top-25 difference +0.200 (p 0.1012); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": false, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "inconclusive (power)"}
Verdict: **inconclusive (power)**
