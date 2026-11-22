# Benchmark v2 result (cdg33_smoke)

Library size 11155, universe genes 3395.
Positives covered: 12 of 22 (strict only: 4 of 13).
Uncovered reasons: intervention_outside_method_library 10.

MPR 0.500 (95% CI 0.500 to 0.500; chance 0.5), gene-shuffle p 1, n genes 11, n clusters 11, cluster-balanced MPR 0.500.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0001 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0004 | 0.0 |
| 10 | 0.000 | 0.000 to 0.000 | 0.0009 | 0.0 |
| 25 | 0.000 | 0.000 to 0.000 | 0.0022 | 0.0 |
| 100 | 0.000 | 0.000 to 0.000 | 0.0090 | 0.0 |
Baseline popularity: MPR 0.417; method minus baseline +0.083 (95% CI -0.000 to +0.208), one-sided p 0.8891.
Baseline adjacency: MPR 0.500; method minus baseline +0.000 (95% CI +0.000 to +0.000), one-sided p 1.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": false, "G2_skill": false, "G3_beats_baselines": false, "G4_enrichment": false, "G5_safety": null, "min_covered": 20, "verdict": "inconclusive (power)"}
Verdict: **inconclusive (power)**
