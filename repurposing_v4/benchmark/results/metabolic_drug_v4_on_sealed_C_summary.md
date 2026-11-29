# Benchmark v2 result (metabolic_drug_v4_on_sealed_C)

Library size 4355, universe genes 20012.
Positives covered: 44 of 44 (strict only: 40 of 40).

Gene-specific gain over the shuffle null -0.002; smallest gain after leaving out one disorder cluster -0.002; gain after dropping the two most influential clusters -0.003.
MPR 0.500 (95% CI 0.500 to 0.500; chance 0.5), gene-shuffle p 0.7206, n genes 29, n clusters 23, cluster-balanced MPR 0.500.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0002 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0011 | 0.0 |
| 10 | 0.000 | 0.000 to 0.000 | 0.0023 | 0.0 |
| 25 | 0.000 | 0.000 to 0.000 | 0.0057 | 0.0 |
| 100 | 0.000 | 0.000 to 0.000 | 0.0230 | 0.0 |
Baseline popularity: MPR 0.376; method minus baseline +0.124 (95% CI +0.054 to +0.203), one-sided p 1.
Baseline adjacency: MPR 0.500; method minus baseline +0.000 (95% CI -0.000 to +0.000), one-sided p 0.882.
Secondary vs popularity: MRR 0.000 against 0.006 (difference -0.005, 95% CI -0.008 to -0.002, one-sided p 1); top-10 recall difference +0.000 (p 1); top-25 difference +0.000 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.000 against 0.000 (difference -0.000, 95% CI -0.000 to +0.000, one-sided p 0.87); top-10 recall difference +0.000 (p 1); top-25 difference +0.000 (p 1); G3b not met.
Contraindicated pairs covered: 12, Mann-Whitney p 0.155.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": false, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
