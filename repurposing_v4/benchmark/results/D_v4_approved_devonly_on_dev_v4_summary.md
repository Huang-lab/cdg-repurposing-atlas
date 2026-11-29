# Benchmark v2 result (D_v4_approved_devonly_on_dev_v4)

Library size 4355, universe genes 7206.
Positives covered: 328 of 411 (strict only: 67 of 77).
Uncovered reasons: intervention_outside_method_library 66, intervention_not_in_library 17.

Gene-specific gain over the shuffle null -0.146; smallest gain after leaving out one disorder cluster -0.173; gain after dropping the two most influential clusters -0.148.
MPR 0.157 (95% CI 0.093 to 0.230; chance 0.5), gene-shuffle p 1, n genes 148, n clusters 77, cluster-balanced MPR 0.162.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.095 | 0.060 to 0.146 | 0.0002 | 411.6 |
| 5 | 0.195 | 0.136 to 0.256 | 0.0011 | 170.0 |
| 10 | 0.311 | 0.206 to 0.408 | 0.0023 | 135.4 |
| 25 | 0.451 | 0.332 to 0.565 | 0.0057 | 78.6 |
| 100 | 0.643 | 0.500 to 0.764 | 0.0230 | 28.0 |
Baseline popularity: MPR 0.177; method minus baseline -0.020 (95% CI -0.047 to +0.003), one-sided p 0.0452.
Baseline adjacency: MPR 0.450; method minus baseline -0.293 (95% CI -0.363 to -0.215), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.163 against 0.090 (difference +0.072, 95% CI +0.042 to +0.119, one-sided p 9.999e-05); top-10 recall difference +0.122 (p 9.999e-05); top-25 difference +0.055 (p 0.0003); G3b met.
Secondary vs adjacency: MRR 0.163 against 0.050 (difference +0.113, 95% CI +0.078 to +0.150, one-sided p 9.999e-05); top-10 recall difference +0.210 (p 9.999e-05); top-25 difference +0.351 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 89, Mann-Whitney p 9.31e-31.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
