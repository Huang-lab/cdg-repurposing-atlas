# Benchmark v2 result (dev)

Library size 1572, universe genes 3378.
Positives covered: 133 of 246 (strict only: 18 of 43).
Uncovered reasons: intervention_outside_method_library 86, intervention_not_in_library 17, gene_outside_method_universe 10.

MPR 0.397 (95% CI 0.354 to 0.441; chance 0.5), gene-shuffle p 9.999e-05, n genes 65, n clusters 39, cluster-balanced MPR 0.353.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.030 | 0.005 to 0.082 | 0.0006 | 47.3 |
| 5 | 0.143 | 0.073 to 0.206 | 0.0032 | 44.9 |
| 10 | 0.188 | 0.108 to 0.270 | 0.0064 | 29.5 |
| 25 | 0.211 | 0.125 to 0.299 | 0.0159 | 13.2 |
| 100 | 0.211 | 0.123 to 0.298 | 0.0636 | 3.3 |
Baseline popularity: MPR 0.211; method minus baseline +0.186 (95% CI +0.102 to +0.249), one-sided p 1.
Baseline adjacency: MPR 0.430; method minus baseline -0.034 (95% CI -0.079 to +0.046), one-sided p 0.1965.
Contraindicated pairs covered: 38, Mann-Whitney p 0.0175.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "verdict": "partly validated"}
Verdict: **partly validated**
