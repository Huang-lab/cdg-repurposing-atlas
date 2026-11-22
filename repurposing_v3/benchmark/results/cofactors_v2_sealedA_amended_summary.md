# Benchmark v2 result (cofactors_v2 sealed A (amended gate))

Library size 1572, universe genes 3378.
Positives covered: 84 of 162 (strict only: 8 of 23).
Uncovered reasons: intervention_outside_method_library 71, intervention_not_in_library 6, gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.169; smallest gain after leaving out one disorder cluster +0.157; gain after dropping the two most influential clusters +0.152.
MPR 0.323 (95% CI 0.237 to 0.393; chance 0.5), gene-shuffle p 0.0002, n genes 59, n clusters 35, cluster-balanced MPR 0.288.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.107 | 0.034 to 0.216 | 0.0006 | 168.4 |
| 5 | 0.250 | 0.134 to 0.415 | 0.0032 | 78.6 |
| 10 | 0.321 | 0.182 to 0.492 | 0.0064 | 50.5 |
| 25 | 0.369 | 0.234 to 0.547 | 0.0159 | 23.2 |
| 100 | 0.369 | 0.231 to 0.548 | 0.0636 | 5.8 |
Baseline popularity: MPR 0.177; method minus baseline +0.146 (95% CI +0.045 to +0.242), one-sided p 0.9968.
Baseline adjacency: MPR 0.390; method minus baseline -0.067 (95% CI -0.136 to -0.013), one-sided p 0.006498.
Secondary vs popularity: MRR 0.193 against 0.129 (difference +0.064, 95% CI -0.032 to +0.182, one-sided p 0.09548); top-10 recall difference -0.095 (p 0.7801); top-25 difference -0.083 (p 0.7603); G3b not met.
Secondary vs adjacency: MRR 0.193 against 0.055 (difference +0.138, 95% CI +0.073 to +0.231, one-sided p 0.0002499); top-10 recall difference +0.167 (p 0.0007498); top-25 difference +0.167 (p 0.0004999); G3b met.
Contraindicated pairs covered: 32, Mann-Whitney p 0.134.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
