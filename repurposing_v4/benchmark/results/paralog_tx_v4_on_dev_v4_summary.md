# Benchmark v2 result (paralog_tx_v4_on_dev_v4)

Library size 4355, universe genes 20012.
Positives covered: 328 of 411 (strict only: 67 of 77).
Uncovered reasons: intervention_outside_method_library 66, intervention_not_in_library 17.

Gene-specific gain over the shuffle null +0.005; smallest gain after leaving out one disorder cluster +0.003; gain after dropping the two most influential clusters +0.002.
MPR 0.496 (95% CI 0.490 to 0.501; chance 0.5), gene-shuffle p 0.005299, n genes 148, n clusters 77, cluster-balanced MPR 0.497.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0002 | 0.0 |
| 5 | 0.003 | 0.000 to 0.011 | 0.0011 | 2.7 |
| 10 | 0.003 | 0.000 to 0.011 | 0.0023 | 1.3 |
| 25 | 0.003 | 0.000 to 0.011 | 0.0057 | 0.5 |
| 100 | 0.012 | 0.002 to 0.027 | 0.0230 | 0.5 |
Baseline popularity: MPR 0.177; method minus baseline +0.319 (95% CI +0.232 to +0.394), one-sided p 1.
Baseline adjacency: MPR 0.450; method minus baseline +0.046 (95% CI +0.026 to +0.076), one-sided p 1.
Secondary vs popularity: MRR 0.002 against 0.090 (difference -0.089, 95% CI -0.117 to -0.060, one-sided p 1); top-10 recall difference -0.186 (p 1); top-25 difference -0.393 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.002 against 0.050 (difference -0.048, 95% CI -0.082 to -0.026, one-sided p 1); top-10 recall difference -0.098 (p 1); top-25 difference -0.098 (p 1); G3b not met.
Contraindicated pairs covered: 89, Mann-Whitney p 0.776.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": false, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
