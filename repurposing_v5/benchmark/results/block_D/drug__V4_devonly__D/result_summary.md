# Benchmark v2 result (drug__V4_devonly__D)

Library size 4355, universe genes 20012.
Positives covered: 21 of 36 (strict only: 0 of 0).
Uncovered reasons: intervention_outside_method_library 11, gene_outside_method_universe 4.

Gene-specific gain over the shuffle null +0.048; smallest gain after leaving out one disorder cluster +0.028; gain after dropping the two most influential clusters +0.003.
MPR 0.271 (95% CI 0.194 to 0.377; chance 0.5), gene-shuffle p 9.999e-05, n genes 12, n clusters 12, cluster-balanced MPR 0.311.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0002 | 0.0 |
| 5 | 0.095 | 0.000 to 0.222 | 0.0011 | 83.0 |
| 10 | 0.095 | 0.000 to 0.238 | 0.0023 | 41.5 |
| 25 | 0.143 | 0.000 to 0.333 | 0.0057 | 24.9 |
| 100 | 0.476 | 0.267 to 0.630 | 0.0230 | 20.7 |
Baseline popularity: MPR 0.276; method minus baseline -0.004 (95% CI -0.103 to +0.090), one-sided p 0.3951.
Baseline adjacency: MPR 0.500; method minus baseline -0.229 (95% CI -0.305 to -0.124), one-sided p 0.0002.
Secondary vs popularity: MRR 0.048 against 0.029 (difference +0.019, 95% CI -0.010 to +0.084, one-sided p 0.3184); top-10 recall difference +0.000 (p 0.6345); top-25 difference +0.048 (p 0.3505); G3b not met.
Secondary vs adjacency: MRR 0.048 against 0.000 (difference +0.048, 95% CI +0.007 to +0.113, one-sided p 0.0003); top-10 recall difference +0.095 (p 0.1028); top-25 difference +0.143 (p 0.031); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
