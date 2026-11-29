# Benchmark v2 result (metabolic_drug_v4_on_dev_v4)

Library size 4355, universe genes 20012.
Positives covered: 328 of 411 (strict only: 67 of 77).
Uncovered reasons: intervention_outside_method_library 66, intervention_not_in_library 17.

Gene-specific gain over the shuffle null +0.070; smallest gain after leaving out one disorder cluster +0.067; gain after dropping the two most influential clusters +0.065.
MPR 0.423 (95% CI 0.392 to 0.445; chance 0.5), gene-shuffle p 9.999e-05, n genes 148, n clusters 77, cluster-balanced MPR 0.376.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.037 | 0.015 to 0.070 | 0.0002 | 159.3 |
| 5 | 0.116 | 0.073 to 0.178 | 0.0011 | 100.9 |
| 10 | 0.131 | 0.088 to 0.196 | 0.0023 | 57.1 |
| 25 | 0.149 | 0.107 to 0.211 | 0.0057 | 26.0 |
| 100 | 0.155 | 0.112 to 0.218 | 0.0230 | 6.8 |
Baseline popularity: MPR 0.177; method minus baseline +0.246 (95% CI +0.148 to +0.331), one-sided p 1.
Baseline adjacency: MPR 0.450; method minus baseline -0.027 (95% CI -0.045 to -0.011), one-sided p 0.0007999.
Secondary vs popularity: MRR 0.075 against 0.090 (difference -0.016, 95% CI -0.055 to +0.036, one-sided p 0.7176); top-10 recall difference -0.058 (p 0.8901); top-25 difference -0.247 (p 0.9999); G3b not met.
Secondary vs adjacency: MRR 0.075 against 0.050 (difference +0.025, 95% CI +0.010 to +0.046, one-sided p 0.0003); top-10 recall difference +0.030 (p 0.0147); top-25 difference +0.049 (p 0.0006999); G3b met.
Contraindicated pairs covered: 89, Mann-Whitney p 0.00041.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
