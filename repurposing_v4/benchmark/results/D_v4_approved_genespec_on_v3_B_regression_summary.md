# Benchmark v2 result (D_v4_approved_genespec_on_v3_B_regression)

Library size 4355, universe genes 7206.
Positives covered: 99 of 155 (strict only: 12 of 18).
Uncovered reasons: intervention_outside_method_library 50, intervention_not_in_library 6.

Gene-specific gain over the shuffle null +0.115; smallest gain after leaving out one disorder cluster +0.103; gain after dropping the two most influential clusters +0.094.
MPR 0.377 (95% CI 0.298 to 0.432; chance 0.5), gene-shuffle p 9.999e-05, n genes 43, n clusters 39, cluster-balanced MPR 0.318.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.061 | 0.019 to 0.127 | 0.0002 | 263.9 |
| 5 | 0.202 | 0.117 to 0.320 | 0.0011 | 176.0 |
| 10 | 0.242 | 0.143 to 0.385 | 0.0023 | 105.6 |
| 25 | 0.263 | 0.158 to 0.420 | 0.0057 | 45.7 |
| 100 | 0.263 | 0.157 to 0.420 | 0.0230 | 11.4 |
Baseline popularity: MPR 0.175; method minus baseline +0.202 (95% CI +0.089 to +0.282), one-sided p 0.9995.
Baseline adjacency: MPR 0.440; method minus baseline -0.062 (95% CI -0.126 to -0.018), one-sided p 0.0009999.
Secondary vs popularity: MRR 0.138 against 0.098 (difference +0.040, 95% CI -0.042 to +0.146, one-sided p 0.176); top-10 recall difference +0.081 (p 0.1288); top-25 difference -0.040 (p 0.6524); G3b not met.
Secondary vs adjacency: MRR 0.138 against 0.057 (difference +0.081, 95% CI +0.036 to +0.151, one-sided p 9.999e-05); top-10 recall difference +0.121 (p 9.999e-05); top-25 difference +0.141 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 48, Mann-Whitney p 0.0211.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
