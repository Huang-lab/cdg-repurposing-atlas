# Benchmark v2 result (N_v4_nutr_devonly_on_dev_v4)

Library size 1045, universe genes 7206.
Positives covered: 216 of 411 (strict only: 17 of 77).
Uncovered reasons: intervention_outside_method_library 178, intervention_not_in_library 17.

Gene-specific gain over the shuffle null -0.097; smallest gain after leaving out one disorder cluster -0.117; gain after dropping the two most influential clusters -0.099.
MPR 0.116 (95% CI 0.060 to 0.194; chance 0.5), gene-shuffle p 1, n genes 117, n clusters 64, cluster-balanced MPR 0.103.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.157 | 0.093 to 0.265 | 0.0010 | 164.5 |
| 5 | 0.315 | 0.237 to 0.450 | 0.0048 | 65.8 |
| 10 | 0.486 | 0.367 to 0.619 | 0.0096 | 50.8 |
| 25 | 0.606 | 0.476 to 0.741 | 0.0239 | 25.4 |
| 100 | 0.838 | 0.723 to 0.921 | 0.0957 | 8.8 |
Baseline popularity: MPR 0.141; method minus baseline -0.025 (95% CI -0.060 to +0.026), one-sided p 0.1629.
Baseline adjacency: MPR 0.378; method minus baseline -0.262 (95% CI -0.331 to -0.164), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.249 against 0.133 (difference +0.116, 95% CI +0.063 to +0.199, one-sided p 9.999e-05); top-10 recall difference +0.130 (p 0.0002); top-25 difference +0.120 (p 9.999e-05); G3b met.
Secondary vs adjacency: MRR 0.249 against 0.071 (difference +0.179, 95% CI +0.131 to +0.258, one-sided p 9.999e-05); top-10 recall difference +0.338 (p 9.999e-05); top-25 difference +0.366 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 71, Mann-Whitney p 1.23e-14.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
