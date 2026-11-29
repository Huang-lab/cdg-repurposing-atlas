# Benchmark v2 result (suppressor_drug_v4_on_dev_v4)

Library size 4355, universe genes 20012.
Positives covered: 328 of 411 (strict only: 67 of 77).
Uncovered reasons: intervention_outside_method_library 66, intervention_not_in_library 17.

Gene-specific gain over the shuffle null +0.004; smallest gain after leaving out one disorder cluster +0.001; gain after dropping the two most influential clusters -0.000.
MPR 0.496 (95% CI 0.487 to 0.500; chance 0.5), gene-shuffle p 0.0017, n genes 148, n clusters 77, cluster-balanced MPR 0.497.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.003 | 0.000 to 0.010 | 0.0002 | 13.3 |
| 5 | 0.003 | 0.000 to 0.010 | 0.0011 | 2.7 |
| 10 | 0.009 | 0.000 to 0.025 | 0.0023 | 4.0 |
| 25 | 0.009 | 0.000 to 0.025 | 0.0057 | 1.6 |
| 100 | 0.009 | 0.000 to 0.026 | 0.0230 | 0.4 |
Baseline popularity: MPR 0.177; method minus baseline +0.318 (95% CI +0.230 to +0.394), one-sided p 1.
Baseline adjacency: MPR 0.450; method minus baseline +0.046 (95% CI +0.025 to +0.076), one-sided p 1.
Secondary vs popularity: MRR 0.005 against 0.090 (difference -0.085, 95% CI -0.116 to -0.053, one-sided p 1); top-10 recall difference -0.180 (p 1); top-25 difference -0.387 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.005 against 0.050 (difference -0.045, 95% CI -0.080 to -0.020, one-sided p 0.9999); top-10 recall difference -0.091 (p 1); top-25 difference -0.091 (p 1); G3b not met.
Contraindicated pairs covered: 89, Mann-Whitney p 0.391.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
