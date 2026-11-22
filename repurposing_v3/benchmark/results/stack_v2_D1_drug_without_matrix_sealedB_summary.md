# Benchmark v2 result (D1_drug_without_matrix sealed B (Amendment 2))

Library size 11155, universe genes 3397.
Positives covered: 61 of 157 (strict only: 6 of 19).
Uncovered reasons: intervention_outside_method_library 89, intervention_not_in_library 7.

Gene-specific gain over the shuffle null +0.022; smallest gain after leaving out one disorder cluster +0.003; gain after dropping the two most influential clusters +0.002.
MPR 0.312 (95% CI 0.201 to 0.406; chance 0.5), gene-shuffle p 9.999e-05, n genes 31, n clusters 27, cluster-balanced MPR 0.274.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.066 | 0.000 to 0.146 | 0.0001 | 731.5 |
| 5 | 0.115 | 0.017 to 0.246 | 0.0004 | 256.0 |
| 10 | 0.131 | 0.029 to 0.265 | 0.0009 | 146.3 |
| 25 | 0.131 | 0.029 to 0.271 | 0.0022 | 58.5 |
| 100 | 0.393 | 0.234 to 0.577 | 0.0090 | 43.9 |
Baseline popularity: MPR 0.338; method minus baseline -0.026 (95% CI -0.089 to +0.020), one-sided p 0.1616.
Baseline adjacency: MPR 0.500; method minus baseline -0.188 (95% CI -0.299 to -0.094), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.094 against 0.075 (difference +0.018, 95% CI +0.001 to +0.062, one-sided p 0.0002); top-10 recall difference +0.033 (p 0.1315); top-25 difference +0.033 (p 0.1222); G3b not met.
Secondary vs adjacency: MRR 0.094 against 0.000 (difference +0.094, 95% CI +0.023 to +0.183, one-sided p 9.999e-05); top-10 recall difference +0.131 (p 0.0031); top-25 difference +0.131 (p 0.0038); G3b met.
Contraindicated pairs covered: 41, Mann-Whitney p 2.44e-05.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
