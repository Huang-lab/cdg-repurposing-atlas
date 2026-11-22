# Benchmark v2 result (targets sealed A (amended gate))

Library size 11155, universe genes 3395.
Positives covered: 71 of 162 (strict only: 12 of 23).
Uncovered reasons: intervention_outside_method_library 85, intervention_not_in_library 6.

Gene-specific gain over the shuffle null +0.048; smallest gain after leaving out one disorder cluster +0.014; gain after dropping the two most influential clusters -0.001.
MPR 0.451 (95% CI 0.366 to 0.500; chance 0.5), gene-shuffle p 0.0002, n genes 31, n clusters 17, cluster-balanced MPR 0.468.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.014 | 0.000 to 0.053 | 0.0001 | 157.1 |
| 5 | 0.085 | 0.000 to 0.215 | 0.0004 | 188.5 |
| 10 | 0.099 | 0.000 to 0.268 | 0.0009 | 110.0 |
| 25 | 0.099 | 0.000 to 0.268 | 0.0022 | 44.0 |
| 100 | 0.099 | 0.000 to 0.263 | 0.0090 | 11.0 |
Baseline popularity: MPR 0.339; method minus baseline +0.111 (95% CI -0.023 to +0.315), one-sided p 0.9395.
Baseline adjacency: MPR 0.493; method minus baseline -0.042 (95% CI -0.123 to +0.020), one-sided p 0.153.
Secondary vs popularity: MRR 0.040 against 0.114 (difference -0.074, 95% CI -0.238 to +0.036, one-sided p 0.9075); top-10 recall difference -0.113 (p 0.8575); top-25 difference -0.113 (p 0.8565); G3b not met.
Secondary vs adjacency: MRR 0.040 against 0.014 (difference +0.026, 95% CI -0.043 to +0.105, one-sided p 0.2499); top-10 recall difference +0.085 (p 0.1692); top-25 difference +0.085 (p 0.1547); G3b not met.
Contraindicated pairs covered: 29, Mann-Whitney p 0.308.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
