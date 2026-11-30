# Benchmark v2 result (drug__P2__D)

Library size 4355, universe genes 20012.
Positives covered: 21 of 36 (strict only: 0 of 0).
Uncovered reasons: intervention_outside_method_library 11, gene_outside_method_universe 4.

Gene-specific gain over the shuffle null +0.047; smallest gain after leaving out one disorder cluster +0.026; gain after dropping the two most influential clusters +0.001.
MPR 0.235 (95% CI 0.153 to 0.352; chance 0.5), gene-shuffle p 9.999e-05, n genes 12, n clusters 12, cluster-balanced MPR 0.269.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0002 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0011 | 0.0 |
| 10 | 0.048 | 0.000 to 0.125 | 0.0023 | 20.7 |
| 25 | 0.190 | 0.042 to 0.417 | 0.0057 | 33.2 |
| 100 | 0.286 | 0.111 to 0.500 | 0.0230 | 12.4 |
Baseline popularity: MPR 0.276; method minus baseline -0.041 (95% CI -0.114 to +0.010), one-sided p 0.1089.
Baseline adjacency: MPR 0.500; method minus baseline -0.265 (95% CI -0.346 to -0.148), one-sided p 0.0002.
Secondary vs popularity: MRR 0.021 against 0.029 (difference -0.008, 95% CI -0.025 to +0.011, one-sided p 0.7808); top-10 recall difference -0.048 (p 1); top-25 difference +0.095 (p 0.1091); G3b not met.
Secondary vs adjacency: MRR 0.021 against 0.000 (difference +0.021, 95% CI +0.007 to +0.038, one-sided p 9.999e-05); top-10 recall difference +0.048 (p 0.3452); top-25 difference +0.190 (p 0.006699); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
