# Benchmark v2 result (nutrient__ENGINE__cofactors_v5__D)

Library size 1045, universe genes 20012.
Positives covered: 16 of 36 (strict only: 0 of 0).
Uncovered reasons: intervention_outside_method_library 18, gene_outside_method_universe 2.

Gene-specific gain over the shuffle null +0.030; smallest gain after leaving out one disorder cluster -0.001; gain after dropping the two most influential clusters -0.007.
MPR 0.470 (95% CI 0.291 to 0.501; chance 0.5), gene-shuffle p 0.0005999, n genes 15, n clusters 6, cluster-balanced MPR 0.419.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0010 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0048 | 0.0 |
| 10 | 0.000 | 0.000 to 0.000 | 0.0096 | 0.0 |
| 25 | 0.062 | 0.000 to 0.429 | 0.0239 | 2.6 |
| 100 | 0.062 | 0.000 to 0.429 | 0.0957 | 0.7 |
Baseline popularity: MPR 0.061; method minus baseline +0.409 (95% CI +0.199 to +0.471), one-sided p 1.
Baseline adjacency: MPR 0.502; method minus baseline -0.032 (95% CI -0.219 to -0.000), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.007 against 0.064 (difference -0.057, 95% CI -0.174 to -0.008, one-sided p 0.9814); top-10 recall difference -0.125 (p 1); top-25 difference -0.062 (p 0.817); G3b not met.
Secondary vs adjacency: MRR 0.007 against 0.002 (difference +0.006, 95% CI +0.000 to +0.038, one-sided p 9.999e-05); top-10 recall difference +0.000 (p 1); top-25 difference +0.062 (p 0.3321); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": false, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": false, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "inconclusive (power)"}
Verdict: **inconclusive (power)**
