# Benchmark v2 result (dev_declared_class)

Library size 11155, universe genes 723.
Positives covered: 25 of 49 (strict only: 7 of 8).
Uncovered reasons: intervention_not_in_library 10, gene_outside_method_universe 9, intervention_outside_method_library 5.

Gene-specific gain over the shuffle null +0.058; smallest gain after leaving out one disorder cluster +0.039; gain after dropping the two most influential clusters +0.021.
MPR 0.440 (95% CI 0.342 to 0.500; chance 0.5), gene-shuffle p 9.999e-05, n genes 18, n clusters 13, cluster-balanced MPR 0.385.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.040 | 0.000 to 0.154 | 0.0001 | 446.2 |
| 5 | 0.040 | 0.000 to 0.158 | 0.0004 | 89.2 |
| 10 | 0.120 | 0.000 to 0.333 | 0.0009 | 133.9 |
| 25 | 0.120 | 0.000 to 0.333 | 0.0022 | 53.5 |
| 100 | 0.120 | 0.000 to 0.316 | 0.0090 | 13.4 |
Baseline popularity: MPR 0.322; method minus baseline +0.118 (95% CI -0.001 to +0.226), one-sided p 0.9702.
Baseline adjacency: MPR 0.500; method minus baseline -0.060 (95% CI -0.167 to -0.000), one-sided p 0.008399.
Secondary vs popularity: MRR 0.060 against 0.027 (difference +0.033, 95% CI -0.029 to +0.158, one-sided p 0.2393); top-10 recall difference +0.000 (p 0.5773); top-25 difference +0.000 (p 0.5709); G3b not met.
Secondary vs adjacency: MRR 0.060 against 0.000 (difference +0.060, 95% CI +0.000 to +0.187, one-sided p 0.009099); top-10 recall difference +0.120 (p 0.0319); top-25 difference +0.120 (p 0.0312); G3b met.
Contraindicated pairs covered: 1, not assessable.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
