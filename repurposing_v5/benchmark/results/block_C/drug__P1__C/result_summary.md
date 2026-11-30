# Benchmark v2 result (drug__P1__C)

Library size 4355, universe genes 20012.
Positives covered: 44 of 44 (strict only: 40 of 40).

Gene-specific gain over the shuffle null +0.167; smallest gain after leaving out one disorder cluster +0.134; gain after dropping the two most influential clusters +0.115.
MPR 0.330 (95% CI 0.238 to 0.416; chance 0.5), gene-shuffle p 9.999e-05, n genes 29, n clusters 23, cluster-balanced MPR 0.343.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.045 | 0.000 to 0.116 | 0.0002 | 198.0 |
| 5 | 0.159 | 0.023 to 0.341 | 0.0011 | 138.6 |
| 10 | 0.205 | 0.056 to 0.378 | 0.0023 | 89.1 |
| 25 | 0.250 | 0.083 to 0.429 | 0.0057 | 43.5 |
| 100 | 0.341 | 0.167 to 0.528 | 0.0230 | 14.8 |
Baseline popularity: MPR 0.379; method minus baseline -0.049 (95% CI -0.139 to +0.049), one-sided p 0.1435.
Baseline adjacency: MPR 0.500; method minus baseline -0.170 (95% CI -0.264 to -0.082), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.116 against 0.004 (difference +0.112, 95% CI +0.026 to +0.211, one-sided p 0.0005); top-10 recall difference +0.205 (p 0.0011); top-25 difference +0.250 (p 0.0003); G3b met.
Secondary vs adjacency: MRR 0.116 against 0.000 (difference +0.115, 95% CI +0.031 to +0.211, one-sided p 9.999e-05); top-10 recall difference +0.205 (p 0.0008999); top-25 difference +0.250 (p 0.0004); G3b met.
Contraindicated pairs covered: 12, Mann-Whitney p 0.000766.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "validated on the secondary endpoint (MRR against popularity)"}
Verdict: **validated on the secondary endpoint (MRR against popularity)**
