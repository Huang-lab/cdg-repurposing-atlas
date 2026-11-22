# Benchmark v2 result (dev_with_L_nutr)

Library size 12727, universe genes 1687.
Positives covered: 218 of 246 (strict only: 38 of 43).
Uncovered reasons: intervention_not_in_library 17, gene_outside_method_universe 11.

MPR 0.196 (95% CI 0.150 to 0.274; chance 0.5), gene-shuffle p 9.999e-05, n genes 86, n clusters 56, cluster-balanced MPR 0.282.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.005 | 0.000 to 0.018 | 0.0001 | 58.4 |
| 5 | 0.014 | 0.000 to 0.037 | 0.0004 | 35.0 |
| 10 | 0.023 | 0.006 to 0.051 | 0.0008 | 29.2 |
| 25 | 0.083 | 0.039 to 0.129 | 0.0020 | 42.0 |
| 100 | 0.252 | 0.154 to 0.318 | 0.0079 | 32.1 |
Baseline popularity: MPR 0.213; method minus baseline -0.017 (95% CI -0.105 to +0.068), one-sided p 0.3674.
Baseline adjacency: MPR 0.457; method minus baseline -0.260 (95% CI -0.320 to -0.161), one-sided p 9.999e-05.
Contraindicated pairs covered: 67, Mann-Whitney p 0.00152.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "verdict": "partly validated"}
Verdict: **partly validated**
