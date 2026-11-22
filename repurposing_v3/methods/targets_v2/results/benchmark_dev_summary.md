# Benchmark v2 result (dev)

Library size 11155, universe genes 3395.
Positives covered: 86 of 246 (strict only: 21 of 43).
Uncovered reasons: intervention_outside_method_library 143, intervention_not_in_library 17.

MPR 0.494 (95% CI 0.482 to 0.500; chance 0.5), gene-shuffle p 0.1148, n genes 42, n clusters 32, cluster-balanced MPR 0.498.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.012 | 0.000 to 0.036 | 0.0001 | 129.7 |
| 5 | 0.012 | 0.000 to 0.037 | 0.0004 | 25.9 |
| 10 | 0.012 | 0.000 to 0.037 | 0.0009 | 13.0 |
| 25 | 0.012 | 0.000 to 0.037 | 0.0022 | 5.2 |
| 100 | 0.012 | 0.000 to 0.036 | 0.0090 | 1.3 |
Baseline popularity: MPR 0.228; method minus baseline +0.266 (95% CI +0.192 to +0.331), one-sided p 1.
Baseline adjacency: MPR 0.500; method minus baseline -0.006 (95% CI -0.018 to +0.000), one-sided p 0.3529.
Contraindicated pairs covered: 29, Mann-Whitney p 0.86.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "verdict": "not validated"}
Verdict: **not validated**
