# Benchmark v2 result (target_chaperone_v4_on_sealed_C)

Library size 4355, universe genes 20012.
Positives covered: 44 of 44 (strict only: 40 of 40).

Gene-specific gain over the shuffle null +0.168; smallest gain after leaving out one disorder cluster +0.135; gain after dropping the two most influential clusters +0.116.
MPR 0.330 (95% CI 0.234 to 0.416; chance 0.5), gene-shuffle p 9.999e-05, n genes 29, n clusters 23, cluster-balanced MPR 0.343.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.045 | 0.000 to 0.116 | 0.0002 | 198.0 |
| 5 | 0.182 | 0.043 to 0.362 | 0.0011 | 158.4 |
| 10 | 0.250 | 0.089 to 0.426 | 0.0023 | 108.9 |
| 25 | 0.273 | 0.111 to 0.450 | 0.0057 | 47.5 |
| 100 | 0.341 | 0.167 to 0.532 | 0.0230 | 14.8 |
Baseline popularity: MPR 0.376; method minus baseline -0.046 (95% CI -0.135 to +0.052), one-sided p 0.1707.
Baseline adjacency: MPR 0.500; method minus baseline -0.170 (95% CI -0.265 to -0.082), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.141 against 0.006 (difference +0.135, 95% CI +0.032 to +0.254, one-sided p 0.0004); top-10 recall difference +0.250 (p 0.0002); top-25 difference +0.273 (p 0.0002); G3b met.
Secondary vs adjacency: MRR 0.141 against 0.000 (difference +0.140, 95% CI +0.037 to +0.262, one-sided p 9.999e-05); top-10 recall difference +0.250 (p 0.0002); top-25 difference +0.273 (p 0.0003); G3b met.
Contraindicated pairs covered: 12, Mann-Whitney p 0.00085.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "validated on the secondary endpoint (MRR against popularity)"}
Verdict: **validated on the secondary endpoint (MRR against popularity)**
