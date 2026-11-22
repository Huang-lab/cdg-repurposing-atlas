# Benchmark v2 result (matrix frozen, sealed A)

Library size 11155, universe genes 1687.
Positives covered: 71 of 162 (strict only: 12 of 23).
Uncovered reasons: intervention_outside_method_library 85, intervention_not_in_library 6.

MPR 0.072 (95% CI 0.037 to 0.147; chance 0.5), gene-shuffle p 0.9864, n genes 31, n clusters 17, cluster-balanced MPR 0.092.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.014 | 0.000 to 0.029 | 0.0001 | 157.1 |
| 5 | 0.014 | 0.000 to 0.029 | 0.0004 | 31.4 |
| 10 | 0.028 | 0.000 to 0.062 | 0.0009 | 31.4 |
| 25 | 0.127 | 0.019 to 0.208 | 0.0022 | 56.6 |
| 100 | 0.268 | 0.075 to 0.391 | 0.0090 | 29.9 |
Baseline popularity: MPR 0.339; method minus baseline -0.268 (95% CI -0.389 to -0.072), one-sided p 0.0013.
Baseline adjacency: MPR 0.493; method minus baseline -0.421 (95% CI -0.461 to -0.335), one-sided p 9.999e-05.
Contraindicated pairs covered: 28, Mann-Whitney p 1.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "verdict": "not validated"}
Verdict: **not validated**
