# Benchmark v2 result (target_chaperone_v4_on_dev_v4)

Library size 4355, universe genes 20012.
Positives covered: 328 of 411 (strict only: 67 of 77).
Uncovered reasons: intervention_outside_method_library 66, intervention_not_in_library 17.

Gene-specific gain over the shuffle null +0.020; smallest gain after leaving out one disorder cluster +0.012; gain after dropping the two most influential clusters +0.006.
MPR 0.480 (95% CI 0.459 to 0.496; chance 0.5), gene-shuffle p 9.999e-05, n genes 148, n clusters 77, cluster-balanced MPR 0.484.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.012 | 0.003 to 0.025 | 0.0002 | 53.1 |
| 5 | 0.030 | 0.007 to 0.072 | 0.0011 | 26.6 |
| 10 | 0.030 | 0.007 to 0.071 | 0.0023 | 13.3 |
| 25 | 0.040 | 0.008 to 0.084 | 0.0057 | 6.9 |
| 100 | 0.040 | 0.008 to 0.085 | 0.0230 | 1.7 |
Baseline popularity: MPR 0.177; method minus baseline +0.303 (95% CI +0.204 to +0.388), one-sided p 1.
Baseline adjacency: MPR 0.450; method minus baseline +0.030 (95% CI +0.000 to +0.066), one-sided p 0.9751.
Secondary vs popularity: MRR 0.020 against 0.090 (difference -0.070, 95% CI -0.106 to -0.031, one-sided p 1); top-10 recall difference -0.159 (p 0.9998); top-25 difference -0.357 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.020 against 0.050 (difference -0.030, 95% CI -0.067 to -0.001, one-sided p 0.9774); top-10 recall difference -0.070 (p 0.9946); top-25 difference -0.061 (p 0.9791); G3b not met.
Contraindicated pairs covered: 89, Mann-Whitney p 0.952.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
