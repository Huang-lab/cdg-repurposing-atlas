# Benchmark v2 result (accumulation_v2 sealed A (amended gate, exploratory: dev verdict was not validated))

Library size 11155, universe genes 723.
Positives covered: 61 of 162 (strict only: 9 of 23).
Uncovered reasons: intervention_outside_method_library 85, gene_outside_method_universe 10, intervention_not_in_library 6.

Gene-specific gain over the shuffle null +0.000; smallest gain after leaving out one disorder cluster +0.000; gain after dropping the two most influential clusters +0.000.
MPR 0.500 (95% CI 0.500 to 0.500; chance 0.5), gene-shuffle p 1, n genes 25, n clusters 14, cluster-balanced MPR 0.500.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0001 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0004 | 0.0 |
| 10 | 0.000 | 0.000 to 0.000 | 0.0009 | 0.0 |
| 25 | 0.000 | 0.000 to 0.000 | 0.0022 | 0.0 |
| 100 | 0.000 | 0.000 to 0.000 | 0.0090 | 0.0 |
Baseline popularity: MPR 0.313; method minus baseline +0.187 (95% CI +0.072 to +0.372), one-sided p 1.
Baseline adjacency: MPR 0.492; method minus baseline +0.008 (95% CI -0.000 to +0.036), one-sided p 0.6648.
Secondary vs popularity: MRR 0.000 against 0.132 (difference -0.132, 95% CI -0.278 to -0.043, one-sided p 1); top-10 recall difference -0.246 (p 1); top-25 difference -0.246 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.000 against 0.017 (difference -0.016, 95% CI -0.070 to +0.000, one-sided p 0.6826); top-10 recall difference -0.016 (p 1); top-25 difference -0.016 (p 1); G3b not met.
Contraindicated pairs covered: 24, Mann-Whitney p 1.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": false, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
