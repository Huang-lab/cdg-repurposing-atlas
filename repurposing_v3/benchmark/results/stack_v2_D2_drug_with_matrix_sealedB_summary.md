# Benchmark v2 result (D2_drug_with_matrix sealed B (Amendment 2))

Library size 11155, universe genes 3397.
Positives covered: 61 of 157 (strict only: 6 of 19).
Uncovered reasons: intervention_outside_method_library 89, intervention_not_in_library 7.

Gene-specific gain over the shuffle null +0.006; smallest gain after leaving out one disorder cluster +0.003; gain after dropping the two most influential clusters +0.001.
MPR 0.062 (95% CI 0.017 to 0.108; chance 0.5), gene-shuffle p 0.008399, n genes 31, n clusters 27, cluster-balanced MPR 0.056.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.066 | 0.000 to 0.146 | 0.0001 | 731.5 |
| 5 | 0.115 | 0.017 to 0.246 | 0.0004 | 256.0 |
| 10 | 0.164 | 0.059 to 0.292 | 0.0009 | 182.9 |
| 25 | 0.311 | 0.164 to 0.492 | 0.0022 | 139.0 |
| 100 | 0.492 | 0.303 to 0.680 | 0.0090 | 54.9 |
Baseline popularity: MPR 0.338; method minus baseline -0.276 (95% CI -0.336 to -0.201), one-sided p 9.999e-05.
Baseline adjacency: MPR 0.500; method minus baseline -0.438 (95% CI -0.482 to -0.392), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.104 against 0.075 (difference +0.028, 95% CI +0.009 to +0.072, one-sided p 9.999e-05); top-10 recall difference +0.066 (p 0.0123); top-25 difference +0.213 (p 9.999e-05); G3b met.
Secondary vs adjacency: MRR 0.104 against 0.000 (difference +0.104, 95% CI +0.032 to +0.195, one-sided p 9.999e-05); top-10 recall difference +0.164 (p 0.0003); top-25 difference +0.311 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 41, Mann-Whitney p 0.000286.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
