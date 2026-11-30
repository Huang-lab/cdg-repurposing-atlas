# Benchmark v2 result (drug__V4_genespec__D)

Library size 4355, universe genes 20012.
Positives covered: 21 of 36 (strict only: 0 of 0).
Uncovered reasons: intervention_outside_method_library 11, gene_outside_method_universe 4.

Gene-specific gain over the shuffle null +0.084; smallest gain after leaving out one disorder cluster +0.045; gain after dropping the two most influential clusters +0.017.
MPR 0.409 (95% CI 0.304 to 0.503; chance 0.5), gene-shuffle p 0.0009999, n genes 12, n clusters 12, cluster-balanced MPR 0.400.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0002 | 0.0 |
| 5 | 0.048 | 0.000 to 0.167 | 0.0011 | 41.5 |
| 10 | 0.048 | 0.000 to 0.190 | 0.0023 | 20.7 |
| 25 | 0.143 | 0.000 to 0.333 | 0.0057 | 24.9 |
| 100 | 0.190 | 0.000 to 0.400 | 0.0230 | 8.3 |
Baseline popularity: MPR 0.276; method minus baseline +0.134 (95% CI -0.011 to +0.254), one-sided p 0.9466.
Baseline adjacency: MPR 0.500; method minus baseline -0.091 (95% CI -0.196 to +0.003), one-sided p 0.0306.
Secondary vs popularity: MRR 0.018 against 0.029 (difference -0.011, 95% CI -0.043 to +0.031, one-sided p 0.7248); top-10 recall difference -0.048 (p 0.8106); top-25 difference +0.048 (p 0.3866); G3b not met.
Secondary vs adjacency: MRR 0.018 against 0.000 (difference +0.018, 95% CI -0.000 to +0.051, one-sided p 0.0325); top-10 recall difference +0.048 (p 0.3445); top-25 difference +0.143 (p 0.0301); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
