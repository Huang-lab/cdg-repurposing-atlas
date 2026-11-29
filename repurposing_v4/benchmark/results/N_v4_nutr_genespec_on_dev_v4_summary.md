# Benchmark v2 result (N_v4_nutr_genespec_on_dev_v4)

Library size 1045, universe genes 7206.
Positives covered: 216 of 411 (strict only: 17 of 77).
Uncovered reasons: intervention_outside_method_library 178, intervention_not_in_library 17.

Gene-specific gain over the shuffle null +0.149; smallest gain after leaving out one disorder cluster +0.144; gain after dropping the two most influential clusters +0.159.
MPR 0.343 (95% CI 0.281 to 0.381; chance 0.5), gene-shuffle p 9.999e-05, n genes 117, n clusters 64, cluster-balanced MPR 0.271.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.065 | 0.026 to 0.134 | 0.0010 | 67.7 |
| 5 | 0.236 | 0.167 to 0.350 | 0.0048 | 49.3 |
| 10 | 0.273 | 0.199 to 0.400 | 0.0096 | 28.5 |
| 25 | 0.315 | 0.238 to 0.440 | 0.0239 | 13.2 |
| 100 | 0.324 | 0.249 to 0.450 | 0.0957 | 3.4 |
Baseline popularity: MPR 0.141; method minus baseline +0.202 (95% CI +0.128 to +0.258), one-sided p 1.
Baseline adjacency: MPR 0.378; method minus baseline -0.035 (95% CI -0.055 to -0.015), one-sided p 0.0004.
Secondary vs popularity: MRR 0.151 against 0.133 (difference +0.017, 95% CI -0.035 to +0.085, one-sided p 0.2563); top-10 recall difference -0.083 (p 0.8754); top-25 difference -0.171 (p 0.9878); G3b not met.
Secondary vs adjacency: MRR 0.151 against 0.071 (difference +0.080, 95% CI +0.052 to +0.127, one-sided p 9.999e-05); top-10 recall difference +0.125 (p 9.999e-05); top-25 difference +0.074 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 71, Mann-Whitney p 0.00252.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
