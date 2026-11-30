# Benchmark v2 result (drug__K1_without__suppressor_drug_v5__D)

Library size 4355, universe genes 20012.
Positives covered: 21 of 36 (strict only: 0 of 0).
Uncovered reasons: intervention_outside_method_library 11, gene_outside_method_universe 4.

Gene-specific gain over the shuffle null +0.069; smallest gain after leaving out one disorder cluster +0.048; gain after dropping the two most influential clusters +0.029.
MPR 0.430 (95% CI 0.335 to 0.500; chance 0.5), gene-shuffle p 9.999e-05, n genes 12, n clusters 12, cluster-balanced MPR 0.407.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0002 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0011 | 0.0 |
| 10 | 0.095 | 0.000 to 0.238 | 0.0023 | 41.5 |
| 25 | 0.143 | 0.000 to 0.333 | 0.0057 | 24.9 |
| 100 | 0.143 | 0.000 to 0.333 | 0.0230 | 6.2 |
Baseline popularity: MPR 0.276; method minus baseline +0.154 (95% CI -0.010 to +0.256), one-sided p 0.9733.
Baseline adjacency: MPR 0.500; method minus baseline -0.071 (95% CI -0.165 to -0.000), one-sided p 0.0203.
Secondary vs popularity: MRR 0.015 against 0.029 (difference -0.014, 95% CI -0.037 to +0.011, one-sided p 0.865); top-10 recall difference +0.000 (p 0.6345); top-25 difference +0.048 (p 0.3866); G3b not met.
Secondary vs adjacency: MRR 0.015 against 0.000 (difference +0.015, 95% CI +0.000 to +0.032, one-sided p 0.0214); top-10 recall difference +0.095 (p 0.1028); top-25 difference +0.143 (p 0.0301); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
