# Benchmark v2 result (D_v4_approved_devonly_on_sealed_C)

Library size 4355, universe genes 7206.
Positives covered: 43 of 44 (strict only: 39 of 40).
Uncovered reasons: gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.093; smallest gain after leaving out one disorder cluster +0.075; gain after dropping the two most influential clusters +0.057.
MPR 0.279 (95% CI 0.189 to 0.367; chance 0.5), gene-shuffle p 9.999e-05, n genes 28, n clusters 22, cluster-balanced MPR 0.294.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0002 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0011 | 0.0 |
| 10 | 0.000 | 0.000 to 0.000 | 0.0023 | 0.0 |
| 25 | 0.116 | 0.000 to 0.250 | 0.0057 | 20.3 |
| 100 | 0.326 | 0.146 to 0.525 | 0.0230 | 14.2 |
Baseline popularity: MPR 0.373; method minus baseline -0.093 (95% CI -0.154 to -0.036), one-sided p 9.999e-05.
Baseline adjacency: MPR 0.500; method minus baseline -0.221 (95% CI -0.314 to -0.130), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.012 against 0.006 (difference +0.007, 95% CI +0.001 to +0.014, one-sided p 0.005299); top-10 recall difference +0.000 (p 1); top-25 difference +0.116 (p 0.0433); G3b not met.
Secondary vs adjacency: MRR 0.012 against 0.000 (difference +0.012, 95% CI +0.005 to +0.020, one-sided p 9.999e-05); top-10 recall difference +0.000 (p 1); top-25 difference +0.116 (p 0.0403); G3b not met.
Contraindicated pairs covered: 12, Mann-Whitney p 0.00054.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": false, "G4_enrichment": false, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
