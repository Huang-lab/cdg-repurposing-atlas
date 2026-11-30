# Benchmark v2 result (drug__P2__C)

Library size 4355, universe genes 20012.
Positives covered: 44 of 44 (strict only: 40 of 40).

Gene-specific gain over the shuffle null +0.121; smallest gain after leaving out one disorder cluster +0.103; gain after dropping the two most influential clusters +0.084.
MPR 0.267 (95% CI 0.173 to 0.361; chance 0.5), gene-shuffle p 9.999e-05, n genes 29, n clusters 23, cluster-balanced MPR 0.277.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.045 | 0.000 to 0.116 | 0.0002 | 198.0 |
| 5 | 0.159 | 0.023 to 0.341 | 0.0011 | 138.6 |
| 10 | 0.205 | 0.056 to 0.378 | 0.0023 | 89.1 |
| 25 | 0.250 | 0.083 to 0.429 | 0.0057 | 43.5 |
| 100 | 0.364 | 0.191 to 0.549 | 0.0230 | 15.8 |
Baseline popularity: MPR 0.379; method minus baseline -0.112 (95% CI -0.180 to -0.047), one-sided p 0.0002.
Baseline adjacency: MPR 0.500; method minus baseline -0.233 (95% CI -0.331 to -0.137), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.117 against 0.004 (difference +0.113, 95% CI +0.027 to +0.212, one-sided p 0.0002); top-10 recall difference +0.205 (p 0.0011); top-25 difference +0.250 (p 0.0003); G3b met.
Secondary vs adjacency: MRR 0.117 against 0.000 (difference +0.117, 95% CI +0.032 to +0.212, one-sided p 9.999e-05); top-10 recall difference +0.205 (p 0.0008999); top-25 difference +0.250 (p 0.0004); G3b met.
Contraindicated pairs covered: 12, Mann-Whitney p 0.00047.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "validated"}
Verdict: **validated**
