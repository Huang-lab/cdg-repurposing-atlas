# Benchmark v2 result (metabolic_drug_v4_on_v3_B_regression)

Library size 4355, universe genes 20012.
Positives covered: 99 of 155 (strict only: 12 of 18).
Uncovered reasons: intervention_outside_method_library 50, intervention_not_in_library 6.

Gene-specific gain over the shuffle null +0.093; smallest gain after leaving out one disorder cluster +0.085; gain after dropping the two most influential clusters +0.076.
MPR 0.400 (95% CI 0.337 to 0.443; chance 0.5), gene-shuffle p 9.999e-05, n genes 43, n clusters 39, cluster-balanced MPR 0.348.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.051 | 0.011 to 0.110 | 0.0002 | 219.9 |
| 5 | 0.182 | 0.102 to 0.293 | 0.0011 | 158.4 |
| 10 | 0.202 | 0.114 to 0.323 | 0.0023 | 88.0 |
| 25 | 0.202 | 0.117 to 0.325 | 0.0057 | 35.2 |
| 100 | 0.202 | 0.116 to 0.328 | 0.0230 | 8.8 |
Baseline popularity: MPR 0.175; method minus baseline +0.225 (95% CI +0.144 to +0.291), one-sided p 1.
Baseline adjacency: MPR 0.440; method minus baseline -0.040 (95% CI -0.083 to -0.011), one-sided p 0.0018.
Secondary vs popularity: MRR 0.112 against 0.098 (difference +0.014, 95% CI -0.062 to +0.112, one-sided p 0.3482); top-10 recall difference +0.040 (p 0.2693); top-25 difference -0.101 (p 0.8677); G3b not met.
Secondary vs adjacency: MRR 0.112 against 0.057 (difference +0.055, 95% CI +0.018 to +0.114, one-sided p 0.0005); top-10 recall difference +0.081 (p 0.0022); top-25 difference +0.081 (p 0.0012); G3b met.
Contraindicated pairs covered: 48, Mann-Whitney p 0.00713.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
