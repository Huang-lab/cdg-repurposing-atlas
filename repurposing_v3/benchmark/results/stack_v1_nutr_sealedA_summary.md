# Benchmark v2 result (stack v1 (cofactors + priors), L_nutr, sealed A)

Library size 1572, universe genes 3380.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

MPR 0.180 (95% CI 0.089 to 0.275; chance 0.5), gene-shuffle p 9.999e-05, n genes 59, n clusters 35, cluster-balanced MPR 0.217.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.167 | 0.077 to 0.288 | 0.0006 | 262.0 |
| 5 | 0.333 | 0.190 to 0.516 | 0.0032 | 104.8 |
| 10 | 0.369 | 0.218 to 0.563 | 0.0064 | 58.0 |
| 25 | 0.607 | 0.405 to 0.812 | 0.0159 | 38.2 |
| 100 | 0.726 | 0.571 to 0.875 | 0.0636 | 11.4 |
Baseline popularity: MPR 0.177; method minus baseline +0.003 (95% CI -0.073 to +0.103), one-sided p 0.5232.
Baseline adjacency: MPR 0.390; method minus baseline -0.210 (95% CI -0.311 to -0.101), one-sided p 0.0003.
Contraindicated pairs covered: 32, Mann-Whitney p 0.0207.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "verdict": "partly validated"}
Verdict: **partly validated**
