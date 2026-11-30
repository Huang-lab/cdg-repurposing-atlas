# Benchmark v2 result (nutrient__P2__D)

Library size 1045, universe genes 20012.
Positives covered: 16 of 36 (strict only: 0 of 0).
Uncovered reasons: intervention_outside_method_library 18, gene_outside_method_universe 2.

Gene-specific gain over the shuffle null +0.004; smallest gain after leaving out one disorder cluster +0.001; gain after dropping the two most influential clusters -0.008.
MPR 0.069 (95% CI 0.028 to 0.190; chance 0.5), gene-shuffle p 0.07109, n genes 15, n clusters 6, cluster-balanced MPR 0.075.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0010 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0048 | 0.0 |
| 10 | 0.062 | 0.000 to 0.333 | 0.0096 | 6.5 |
| 25 | 0.188 | 0.030 to 0.714 | 0.0239 | 7.8 |
| 100 | 0.938 | 0.667 to 1.000 | 0.0957 | 9.8 |
Baseline popularity: MPR 0.061; method minus baseline +0.008 (95% CI -0.013 to +0.012), one-sided p 0.8796.
Baseline adjacency: MPR 0.502; method minus baseline -0.433 (95% CI -0.480 to -0.316), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.035 against 0.064 (difference -0.029, 95% CI -0.122 to +0.011, one-sided p 0.9353); top-10 recall difference -0.062 (p 1); top-25 difference +0.062 (p 0.3361); G3b not met.
Secondary vs adjacency: MRR 0.035 against 0.002 (difference +0.033, 95% CI +0.022 to +0.069, one-sided p 9.999e-05); top-10 recall difference +0.062 (p 0.3315); top-25 difference +0.188 (p 0.0158); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": false, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "inconclusive (power)"}
Verdict: **inconclusive (power)**
