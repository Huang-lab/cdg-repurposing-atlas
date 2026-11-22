# Benchmark v2 result (N2_nutr_dev_plus_A sealed B (Amendment 2))

Library size 1572, universe genes 3381.
Positives covered: 88 of 157 (strict only: 12 of 19).
Uncovered reasons: intervention_outside_method_library 61, intervention_not_in_library 7, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.023; smallest gain after leaving out one disorder cluster +0.017; gain after dropping the two most influential clusters +0.011.
MPR 0.082 (95% CI 0.037 to 0.134; chance 0.5), gene-shuffle p 9.999e-05, n genes 44, n clusters 33, cluster-balanced MPR 0.066.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.125 | 0.058 to 0.202 | 0.0006 | 196.5 |
| 5 | 0.364 | 0.227 to 0.511 | 0.0032 | 114.3 |
| 10 | 0.455 | 0.293 to 0.606 | 0.0064 | 71.5 |
| 25 | 0.614 | 0.450 to 0.747 | 0.0159 | 38.6 |
| 100 | 0.864 | 0.770 to 0.955 | 0.0636 | 13.6 |
Baseline popularity: MPR 0.125; method minus baseline -0.042 (95% CI -0.085 to -0.014), one-sided p 0.0003.
Baseline adjacency: MPR 0.428; method minus baseline -0.346 (95% CI -0.406 to -0.288), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.243 against 0.108 (difference +0.135, 95% CI +0.079 to +0.210, one-sided p 9.999e-05); top-10 recall difference +0.205 (p 0.0028); top-25 difference +0.295 (p 9.999e-05); G3b met.
Secondary vs adjacency: MRR 0.243 against 0.055 (difference +0.187, 95% CI +0.125 to +0.245, one-sided p 9.999e-05); top-10 recall difference +0.307 (p 9.999e-05); top-25 difference +0.466 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 21, Mann-Whitney p 0.152.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": true, "G3_adjacency": true, "G3_popularity": true, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
