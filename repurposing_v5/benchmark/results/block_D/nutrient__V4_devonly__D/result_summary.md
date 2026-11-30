# Benchmark v2 result (nutrient__V4_devonly__D)

Library size 1045, universe genes 20012.
Positives covered: 16 of 36 (strict only: 0 of 0).
Uncovered reasons: intervention_outside_method_library 18, gene_outside_method_universe 2.

Gene-specific gain over the shuffle null +0.002; smallest gain after leaving out one disorder cluster -0.001; gain after dropping the two most influential clusters -0.008.
MPR 0.100 (95% CI 0.037 to 0.293; chance 0.5), gene-shuffle p 0.07109, n genes 15, n clusters 6, cluster-balanced MPR 0.148.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0010 | 0.0 |
| 5 | 0.062 | 0.000 to 0.333 | 0.0048 | 13.1 |
| 10 | 0.125 | 0.000 to 0.556 | 0.0096 | 13.1 |
| 25 | 0.188 | 0.030 to 0.714 | 0.0239 | 7.8 |
| 100 | 0.875 | 0.444 to 1.000 | 0.0957 | 9.1 |
Baseline popularity: MPR 0.061; method minus baseline +0.039 (95% CI -0.012 to +0.195), one-sided p 0.9264.
Baseline adjacency: MPR 0.502; method minus baseline -0.402 (95% CI -0.465 to -0.213), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.044 against 0.064 (difference -0.020, 95% CI -0.087 to +0.042, one-sided p 0.8224); top-10 recall difference +0.000 (p 0.6397); top-25 difference +0.062 (p 0.3361); G3b not met.
Secondary vs adjacency: MRR 0.044 against 0.002 (difference +0.042, 95% CI +0.019 to +0.116, one-sided p 0.0003); top-10 recall difference +0.125 (p 0.09069); top-25 difference +0.188 (p 0.0158); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": false, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "inconclusive (power)"}
Verdict: **inconclusive (power)**
