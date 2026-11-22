# Benchmark v2 result (dev)

Library size 11155, universe genes 723.
Positives covered: 73 of 246 (strict only: 18 of 43).
Uncovered reasons: intervention_outside_method_library 143, intervention_not_in_library 17, gene_outside_method_universe 13.

Gene-specific gain over the shuffle null +0.020; smallest gain after leaving out one disorder cluster +0.014; gain after dropping the two most influential clusters +0.007.
MPR 0.479 (95% CI 0.447 to 0.500; chance 0.5), gene-shuffle p 9.999e-05, n genes 37, n clusters 31, cluster-balanced MPR 0.452.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.014 | 0.000 to 0.051 | 0.0001 | 152.8 |
| 5 | 0.014 | 0.000 to 0.051 | 0.0004 | 30.6 |
| 10 | 0.041 | 0.000 to 0.109 | 0.0009 | 45.8 |
| 25 | 0.041 | 0.000 to 0.104 | 0.0022 | 18.3 |
| 100 | 0.041 | 0.000 to 0.104 | 0.0090 | 4.6 |
Baseline popularity: MPR 0.220; method minus baseline +0.259 (95% CI +0.165 to +0.335), one-sided p 1.
Baseline adjacency: MPR 0.500; method minus baseline -0.021 (95% CI -0.053 to -0.000), one-sided p 0.0129.
Secondary vs popularity: MRR 0.021 against 0.131 (difference -0.111, 95% CI -0.175 to -0.027, one-sided p 0.9948); top-10 recall difference -0.411 (p 0.9997); top-25 difference -0.411 (p 0.9999); G3b not met.
Secondary vs adjacency: MRR 0.021 against 0.000 (difference +0.021, 95% CI +0.000 to +0.061, one-sided p 0.0135); top-10 recall difference +0.041 (p 0.0416); top-25 difference +0.041 (p 0.0438); G3b met.
Contraindicated pairs covered: 23, Mann-Whitney p 0.166.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
