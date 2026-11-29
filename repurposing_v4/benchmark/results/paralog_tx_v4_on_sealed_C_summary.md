# Benchmark v2 result (paralog_tx_v4_on_sealed_C)

Library size 4355, universe genes 20012.
Positives covered: 44 of 44 (strict only: 40 of 40).

Gene-specific gain over the shuffle null +0.009; smallest gain after leaving out one disorder cluster -0.003; gain after dropping the two most influential clusters -0.003.
MPR 0.491 (95% CI 0.465 to 0.503; chance 0.5), gene-shuffle p 0.09769, n genes 29, n clusters 23, cluster-balanced MPR 0.492.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0002 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0011 | 0.0 |
| 10 | 0.000 | 0.000 to 0.000 | 0.0023 | 0.0 |
| 25 | 0.023 | 0.000 to 0.077 | 0.0057 | 4.0 |
| 100 | 0.023 | 0.000 to 0.075 | 0.0230 | 1.0 |
Baseline popularity: MPR 0.376; method minus baseline +0.115 (95% CI +0.038 to +0.199), one-sided p 0.9986.
Baseline adjacency: MPR 0.500; method minus baseline -0.009 (95% CI -0.036 to +0.003), one-sided p 0.363.
Secondary vs popularity: MRR 0.002 against 0.006 (difference -0.004, 95% CI -0.008 to -0.000, one-sided p 0.9779); top-10 recall difference +0.000 (p 1); top-25 difference +0.023 (p 0.3594); G3b not met.
Secondary vs adjacency: MRR 0.002 against 0.000 (difference +0.001, 95% CI -0.000 to +0.004, one-sided p 0.3506); top-10 recall difference +0.000 (p 1); top-25 difference +0.023 (p 0.3581); G3b not met.
Contraindicated pairs covered: 12, Mann-Whitney p 0.912.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": false, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
