# Benchmark v2 result (targets frozen, sealed A)

Library size 11155, universe genes 3395.
Positives covered: 71 of 162 (strict only: 12 of 23).
Uncovered reasons: intervention_outside_method_library 85, intervention_not_in_library 6.

MPR 0.451 (95% CI 0.368 to 0.500; chance 0.5), gene-shuffle p 9.999e-05, n genes 31, n clusters 17, cluster-balanced MPR 0.468.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.014 | 0.000 to 0.053 | 0.0001 | 157.1 |
| 5 | 0.085 | 0.000 to 0.222 | 0.0004 | 188.5 |
| 10 | 0.099 | 0.000 to 0.263 | 0.0009 | 110.0 |
| 25 | 0.099 | 0.000 to 0.272 | 0.0022 | 44.0 |
| 100 | 0.099 | 0.000 to 0.270 | 0.0090 | 11.0 |
Baseline popularity: MPR 0.339; method minus baseline +0.111 (95% CI -0.026 to +0.319), one-sided p 0.9409.
Baseline adjacency: MPR 0.493; method minus baseline -0.042 (95% CI -0.127 to +0.021), one-sided p 0.1609.
Contraindicated pairs covered: 29, Mann-Whitney p 0.308.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "verdict": "not validated"}
Verdict: **not validated**
