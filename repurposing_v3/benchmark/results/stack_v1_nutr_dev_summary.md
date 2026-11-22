# Benchmark v2 result (stack v1 dev (in sample))

Library size 1572, universe genes 3380.
Positives covered: 143 of 246 (strict only: 18 of 43).
Uncovered reasons: intervention_outside_method_library 86, intervention_not_in_library 17.

MPR 0.213 (95% CI 0.113 to 0.390; chance 0.5), gene-shuffle p 1, n genes 67, n clusters 39, cluster-balanced MPR 0.363.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.070 | 0.027 to 0.156 | 0.0006 | 109.9 |
| 5 | 0.210 | 0.141 to 0.357 | 0.0032 | 66.0 |
| 10 | 0.252 | 0.180 to 0.397 | 0.0064 | 39.6 |
| 25 | 0.497 | 0.295 to 0.612 | 0.0159 | 31.2 |
| 100 | 0.678 | 0.395 to 0.841 | 0.0636 | 10.7 |
Baseline popularity: MPR 0.204; method minus baseline +0.009 (95% CI -0.053 to +0.151), one-sided p 0.606.
Baseline adjacency: MPR 0.435; method minus baseline -0.223 (95% CI -0.341 to -0.016), one-sided p 0.0145.
Contraindicated pairs covered: 38, Mann-Whitney p 0.0354.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "verdict": "not validated"}
Verdict: **not validated**
