# Benchmark v2 result (dev)

Library size 11155, universe genes 1687.
Positives covered: 86 of 246 (strict only: 21 of 43).
Uncovered reasons: intervention_outside_method_library 143, intervention_not_in_library 17.

MPR 0.094 (95% CI 0.057 to 0.148; chance 0.5), gene-shuffle p 0.08759, n genes 42, n clusters 32, cluster-balanced MPR 0.126.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.012 | 0.000 to 0.043 | 0.0001 | 129.7 |
| 5 | 0.035 | 0.000 to 0.086 | 0.0004 | 77.8 |
| 10 | 0.058 | 0.016 to 0.115 | 0.0009 | 64.9 |
| 25 | 0.128 | 0.057 to 0.207 | 0.0022 | 57.1 |
| 100 | 0.209 | 0.124 to 0.299 | 0.0090 | 23.3 |
Baseline popularity: MPR 0.228; method minus baseline -0.134 (95% CI -0.210 to -0.058), one-sided p 0.0002.
Baseline adjacency: MPR 0.500; method minus baseline -0.406 (95% CI -0.442 to -0.354), one-sided p 9.999e-05.
Contraindicated pairs covered: 29, Mann-Whitney p 0.953.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "verdict": "not validated"}
Verdict: **not validated**
