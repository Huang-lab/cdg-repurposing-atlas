# Benchmark v2 result (D_v4_approved_genespec_on_dev_v4)

Library size 4355, universe genes 7206.
Positives covered: 328 of 411 (strict only: 67 of 77).
Uncovered reasons: intervention_outside_method_library 66, intervention_not_in_library 17.

Gene-specific gain over the shuffle null +0.096; smallest gain after leaving out one disorder cluster +0.089; gain after dropping the two most influential clusters +0.086.
MPR 0.398 (95% CI 0.360 to 0.426; chance 0.5), gene-shuffle p 9.999e-05, n genes 148, n clusters 77, cluster-balanced MPR 0.349.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.040 | 0.018 to 0.073 | 0.0002 | 172.6 |
| 5 | 0.152 | 0.100 to 0.231 | 0.0011 | 132.8 |
| 10 | 0.159 | 0.106 to 0.235 | 0.0023 | 69.0 |
| 25 | 0.171 | 0.121 to 0.244 | 0.0057 | 29.7 |
| 100 | 0.210 | 0.154 to 0.288 | 0.0230 | 9.2 |
Baseline popularity: MPR 0.177; method minus baseline +0.221 (95% CI +0.113 to +0.315), one-sided p 1.
Baseline adjacency: MPR 0.450; method minus baseline -0.052 (95% CI -0.081 to -0.030), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.088 against 0.090 (difference -0.003, 95% CI -0.046 to +0.053, one-sided p 0.5177); top-10 recall difference -0.030 (p 0.7104); top-25 difference -0.226 (p 0.9992); G3b not met.
Secondary vs adjacency: MRR 0.088 against 0.050 (difference +0.038, 95% CI +0.019 to +0.064, one-sided p 9.999e-05); top-10 recall difference +0.058 (p 0.0005); top-25 difference +0.070 (p 0.0002); G3b met.
Contraindicated pairs covered: 89, Mann-Whitney p 0.000406.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
