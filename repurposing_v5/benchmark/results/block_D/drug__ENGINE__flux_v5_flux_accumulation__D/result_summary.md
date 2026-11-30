# Benchmark v2 result (drug__ENGINE__flux_v5_flux_accumulation__D)

Library size 4355, universe genes 20012.
Positives covered: 21 of 36 (strict only: 0 of 0).
Uncovered reasons: intervention_outside_method_library 11, gene_outside_method_universe 4.

Gene-specific gain over the shuffle null +0.000; smallest gain after leaving out one disorder cluster +0.000; gain after dropping the two most influential clusters +0.000.
MPR 0.500 (95% CI 0.500 to 0.500; chance 0.5), gene-shuffle p 1, n genes 12, n clusters 12, cluster-balanced MPR 0.500.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.000 | 0.000 to 0.000 | 0.0002 | 0.0 |
| 5 | 0.000 | 0.000 to 0.000 | 0.0011 | 0.0 |
| 10 | 0.000 | 0.000 to 0.000 | 0.0023 | 0.0 |
| 25 | 0.000 | 0.000 to 0.000 | 0.0057 | 0.0 |
| 100 | 0.000 | 0.000 to 0.000 | 0.0230 | 0.0 |
Baseline popularity: MPR 0.276; method minus baseline +0.224 (95% CI +0.117 to +0.300), one-sided p 0.9997.
Baseline adjacency: MPR 0.500; method minus baseline -0.000 (95% CI -0.000 to -0.000), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.000 against 0.029 (difference -0.029, 95% CI -0.058 to -0.005, one-sided p 1); top-10 recall difference -0.095 (p 1); top-25 difference -0.095 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.000 against 0.000 (difference +0.000, 95% CI +0.000 to +0.000, one-sided p 9.999e-05); top-10 recall difference +0.000 (p 1); top-25 difference +0.000 (p 1); G3b not met.
Contraindicated pairs covered: 0, not assessable.

Gate: {"G1_power": true, "G2_skill": false, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": false, "G5_safety": null, "min_covered": 20, "min_gain": 0.02, "verdict": "not validated"}
Verdict: **not validated**
