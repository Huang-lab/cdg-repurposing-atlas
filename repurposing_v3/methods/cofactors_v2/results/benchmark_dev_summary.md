# Benchmark v2 result (dev)

Library size 1572, universe genes 3378.
Positives covered: 133 of 246 (strict only: 18 of 43).
Uncovered reasons: intervention_outside_method_library 86, intervention_not_in_library 17, gene_outside_method_universe 10.

MPR 0.359 (95% CI 0.301 to 0.403; chance 0.5), gene-shuffle p 9.999e-05, n genes 65, n clusters 39, cluster-balanced MPR 0.308.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.045 | 0.013 to 0.111 | 0.0006 | 70.9 |
| 5 | 0.173 | 0.110 to 0.247 | 0.0032 | 54.4 |
| 10 | 0.248 | 0.170 to 0.361 | 0.0064 | 39.0 |
| 25 | 0.286 | 0.198 to 0.407 | 0.0159 | 18.0 |
| 100 | 0.286 | 0.196 to 0.406 | 0.0636 | 4.5 |
Baseline popularity: MPR 0.211; method minus baseline +0.149 (95% CI +0.069 to +0.201), one-sided p 0.9999.
Baseline adjacency: MPR 0.430; method minus baseline -0.071 (95% CI -0.105 to -0.020), one-sided p 0.0021.
Contraindicated pairs covered: 38, Mann-Whitney p 0.00296.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "verdict": "partly validated"}
Verdict: **partly validated**
