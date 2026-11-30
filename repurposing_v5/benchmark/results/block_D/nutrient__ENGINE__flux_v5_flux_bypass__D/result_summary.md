# Benchmark v2 result (nutrient__ENGINE__flux_v5_flux_bypass__D)

Library size 1045, universe genes 20012.
Positives covered: 16 of 36 (strict only: 0 of 0).
Uncovered reasons: intervention_outside_method_library 18, gene_outside_method_universe 2.

Gene-specific gain over the shuffle null +0.000; smallest gain after leaving out one disorder cluster +0.000; gain after dropping the two most influential clusters +0.000.
MPR 0.500 (95% CI 0.500 to 0.500; chance 0.5), gene-shuffle p 1, n genes 15, n clusters 6, cluster-balanced MPR 0.500.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0010 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0048 | 0.0 |
| 10 | 0.000 | 0.000 to 0.000 | 0.0096 | 0.0 |
| 25 | 0.000 | 0.000 to 0.000 | 0.0239 | 0.0 |
| 100 | 0.000 | 0.000 to 0.000 | 0.0957 | 0.0 |
Baseline popularity: MPR 0.061; method minus baseline +0.439 (95% CI +0.312 to +0.473), one-sided p 1.
Baseline adjacency: MPR 0.502; method minus baseline -0.002 (95% CI -0.010 to -0.000), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.002 against 0.064 (difference -0.062, 95% CI -0.179 to -0.026, one-sided p 1); top-10 recall difference -0.125 (p 1); top-25 difference -0.125 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.002 against 0.002 (difference +0.000, 95% CI +0.000 to +0.000, one-sided p 9.999e-05); top-10 recall difference +0.000 (p 1); top-25 difference +0.000 (p 1); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": false, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": false, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "inconclusive (power)"}
Verdict: **inconclusive (power)**
