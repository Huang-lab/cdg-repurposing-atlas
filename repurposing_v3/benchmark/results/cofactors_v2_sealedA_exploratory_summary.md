# Benchmark v2 result (cofactors_v2 exploratory secondary)

Library size 1572, universe genes 3378.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

MPR 0.323 (95% CI 0.235 to 0.392; chance 0.5), gene-shuffle p 9.999e-05, n genes 59, n clusters 35, cluster-balanced MPR 0.288.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.107 | 0.033 to 0.220 | 0.0006 | 168.4 |
| 5 | 0.250 | 0.128 to 0.413 | 0.0032 | 78.6 |
| 10 | 0.321 | 0.185 to 0.493 | 0.0064 | 50.5 |
| 25 | 0.369 | 0.233 to 0.545 | 0.0159 | 23.2 |
| 100 | 0.369 | 0.234 to 0.542 | 0.0636 | 5.8 |
Baseline popularity: MPR 0.177; method minus baseline +0.146 (95% CI +0.041 to +0.250), one-sided p 0.9964.
Baseline adjacency: MPR 0.390; method minus baseline -0.067 (95% CI -0.137 to -0.013), one-sided p 0.006699.
Secondary vs popularity: MRR 0.193 against 0.129 (difference +0.064, 95% CI -0.033 to +0.182, one-sided p 0.1064); top-10 recall difference -0.095 (p 0.7868); top-25 difference -0.083 (p 0.7464); G3b not met.
Secondary vs adjacency: MRR 0.193 against 0.055 (difference +0.138, 95% CI +0.074 to +0.228, one-sided p 9.999e-05); top-10 recall difference +0.167 (p 0.0005999); top-25 difference +0.167 (p 0.0003); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.134.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "verdict": "partly validated"}
Verdict: **partly validated**
