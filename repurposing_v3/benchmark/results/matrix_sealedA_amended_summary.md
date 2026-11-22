# Benchmark v2 result (matrix sealed A (amended gate))

Library size 11155, universe genes 1687.
Positives covered: 71 of 162 (strict only: 12 of 23).
Uncovered reasons: intervention_outside_method_library 85, intervention_not_in_library 6.

Gene-specific gain over the shuffle null -0.008; smallest gain after leaving out one disorder cluster -0.015; gain after dropping the two most influential clusters -0.021.
MPR 0.072 (95% CI 0.037 to 0.149; chance 0.5), gene-shuffle p 0.9866, n genes 31, n clusters 17, cluster-balanced MPR 0.092.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.014 | 0.000 to 0.029 | 0.0001 | 157.1 |
| 5 | 0.014 | 0.000 to 0.029 | 0.0004 | 31.4 |
| 10 | 0.028 | 0.000 to 0.064 | 0.0009 | 31.4 |
| 25 | 0.127 | 0.018 to 0.207 | 0.0022 | 56.6 |
| 100 | 0.268 | 0.074 to 0.393 | 0.0090 | 29.9 |
Baseline popularity: MPR 0.339; method minus baseline -0.268 (95% CI -0.390 to -0.075), one-sided p 0.0009998.
Baseline adjacency: MPR 0.493; method minus baseline -0.421 (95% CI -0.461 to -0.339), one-sided p 0.0002499.
Secondary vs popularity: MRR 0.028 against 0.114 (difference -0.086, 95% CI -0.239 to +0.005, one-sided p 0.965); top-10 recall difference -0.183 (p 0.999); top-25 difference -0.085 (p 0.7886); G3b not met.
Secondary vs adjacency: MRR 0.028 against 0.014 (difference +0.013, 95% CI -0.049 to +0.043, one-sided p 0.3262); top-10 recall difference +0.014 (p 0.3854); top-25 difference +0.113 (p 0.07523); G3b not met.
Contraindicated pairs covered: 28, Mann-Whitney p 1.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
