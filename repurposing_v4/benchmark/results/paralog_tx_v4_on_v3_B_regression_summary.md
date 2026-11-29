# Benchmark v2 result (paralog_tx_v4_on_v3_B_regression)

Library size 4355, universe genes 20012.
Positives covered: 99 of 155 (strict only: 12 of 18).
Uncovered reasons: intervention_outside_method_library 50, intervention_not_in_library 6.

Gene-specific gain over the shuffle null -0.002; smallest gain after leaving out one disorder cluster -0.002; gain after dropping the two most influential clusters -0.002.
MPR 0.503 (95% CI 0.503 to 0.503; chance 0.5), gene-shuffle p 0.9902, n genes 43, n clusters 39, cluster-balanced MPR 0.503.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0002 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0011 | 0.0 |
| 10 | 0.000 | 0.000 to 0.000 | 0.0023 | 0.0 |
| 25 | 0.000 | 0.000 to 0.000 | 0.0057 | 0.0 |
| 100 | 0.000 | 0.000 to 0.000 | 0.0230 | 0.0 |
Baseline popularity: MPR 0.175; method minus baseline +0.328 (95% CI +0.260 to +0.394), one-sided p 1.
Baseline adjacency: MPR 0.440; method minus baseline +0.063 (95% CI +0.031 to +0.105), one-sided p 1.
Secondary vs popularity: MRR 0.000 against 0.098 (difference -0.098, 95% CI -0.168 to -0.039, one-sided p 1); top-10 recall difference -0.162 (p 1); top-25 difference -0.303 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.000 against 0.057 (difference -0.057, 95% CI -0.096 to -0.025, one-sided p 1); top-10 recall difference -0.121 (p 1); top-25 difference -0.121 (p 1); G3b not met.
Contraindicated pairs covered: 48, Mann-Whitney p 0.265.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": false, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
