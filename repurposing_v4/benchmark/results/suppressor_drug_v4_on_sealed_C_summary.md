# Benchmark v2 result (suppressor_drug_v4_on_sealed_C)

Library size 4355, universe genes 20012.
Positives covered: 44 of 44 (strict only: 40 of 40).

Gene-specific gain over the shuffle null +0.022; smallest gain after leaving out one disorder cluster +0.011; gain after dropping the two most influential clusters -0.001.
MPR 0.478 (95% CI 0.442 to 0.501; chance 0.5), gene-shuffle p 9.999e-05, n genes 29, n clusters 23, cluster-balanced MPR 0.479.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.045 | 0.000 to 0.116 | 0.0002 | 198.0 |
| 5 | 0.045 | 0.000 to 0.114 | 0.0011 | 39.6 |
| 10 | 0.045 | 0.000 to 0.115 | 0.0023 | 19.8 |
| 25 | 0.045 | 0.000 to 0.116 | 0.0057 | 7.9 |
| 100 | 0.045 | 0.000 to 0.116 | 0.0230 | 2.0 |
Baseline popularity: MPR 0.376; method minus baseline +0.102 (95% CI +0.023 to +0.186), one-sided p 0.9957.
Baseline adjacency: MPR 0.500; method minus baseline -0.022 (95% CI -0.058 to +0.001), one-sided p 0.1268.
Secondary vs popularity: MRR 0.046 against 0.006 (difference +0.040, 95% CI -0.006 to +0.110, one-sided p 0.1264); top-10 recall difference +0.045 (p 0.1245); top-25 difference +0.045 (p 0.1237); G3b not met.
Secondary vs adjacency: MRR 0.046 against 0.000 (difference +0.045, 95% CI -0.000 to +0.119, one-sided p 0.1227); top-10 recall difference +0.045 (p 0.1225); top-25 difference +0.045 (p 0.1254); G3b not met.
Contraindicated pairs covered: 12, Mann-Whitney p 0.648.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
