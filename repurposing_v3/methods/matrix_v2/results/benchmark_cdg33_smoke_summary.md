# Benchmark v2 result (cdg33_smoke)

Library size 11155, universe genes 1687.
Positives covered: 12 of 22 (strict only: 4 of 13).
Uncovered reasons: intervention_outside_method_library 10.

MPR 0.140 (95% CI 0.047 to 0.269; chance 0.5), gene-shuffle p 0.7336, n genes 11, n clusters 11, cluster-balanced MPR 0.149.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0001 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0004 | 0.0 |
| 10 | 0.000 | 0.000 to 0.000 | 0.0009 | 0.0 |
| 25 | 0.000 | 0.000 to 0.000 | 0.0022 | 0.0 |
| 100 | 0.000 | 0.000 to 0.000 | 0.0090 | 0.0 |
Baseline popularity: MPR 0.417; method minus baseline -0.277 (95% CI -0.411 to -0.117), one-sided p 0.0002.
Baseline adjacency: MPR 0.500; method minus baseline -0.360 (95% CI -0.453 to -0.229), one-sided p 9.999e-05.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": false, "G2_skill": false, "G3_beats_baselines": true, "G4_enrichment": false, "G5_safety": null, "min_covered": 20, "verdict": "inconclusive (power)"}
Verdict: **inconclusive (power)**
