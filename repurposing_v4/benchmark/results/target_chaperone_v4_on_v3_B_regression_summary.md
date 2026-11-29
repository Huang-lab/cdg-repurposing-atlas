# Benchmark v2 result (target_chaperone_v4_on_v3_B_regression)

Library size 4355, universe genes 20012.
Positives covered: 99 of 155 (strict only: 12 of 18).
Uncovered reasons: intervention_outside_method_library 50, intervention_not_in_library 6.

Gene-specific gain over the shuffle null +0.035; smallest gain after leaving out one disorder cluster +0.020; gain after dropping the two most influential clusters +0.010.
MPR 0.465 (95% CI 0.414 to 0.500; chance 0.5), gene-shuffle p 9.999e-05, n genes 43, n clusters 39, cluster-balanced MPR 0.455.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.010 | 0.000 to 0.036 | 0.0002 | 44.0 |
| 5 | 0.030 | 0.000 to 0.088 | 0.0011 | 26.4 |
| 10 | 0.071 | 0.015 to 0.156 | 0.0023 | 30.8 |
| 25 | 0.081 | 0.016 to 0.185 | 0.0057 | 14.1 |
| 100 | 0.081 | 0.017 to 0.183 | 0.0230 | 3.5 |
Baseline popularity: MPR 0.175; method minus baseline +0.289 (95% CI +0.192 to +0.373), one-sided p 1.
Baseline adjacency: MPR 0.440; method minus baseline +0.025 (95% CI -0.034 to +0.081), one-sided p 0.7929.
Secondary vs popularity: MRR 0.034 against 0.098 (difference -0.065, 95% CI -0.146 to +0.020, one-sided p 0.9267); top-10 recall difference -0.091 (p 0.9062); top-25 difference -0.222 (p 0.9889); G3b not met.
Secondary vs adjacency: MRR 0.034 against 0.057 (difference -0.024, 95% CI -0.075 to +0.035, one-sided p 0.8145); top-10 recall difference -0.051 (p 0.8552); top-25 difference -0.040 (p 0.7936); G3b not met.
Contraindicated pairs covered: 48, Mann-Whitney p 0.0418.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
