# Benchmark v2 result (D_v4_approved_devonly_on_v3_B_regression)

Library size 4355, universe genes 7206.
Positives covered: 99 of 155 (strict only: 12 of 18).
Uncovered reasons: intervention_outside_method_library 50, intervention_not_in_library 6.

Gene-specific gain over the shuffle null +0.042; smallest gain after leaving out one disorder cluster +0.029; gain after dropping the two most influential clusters +0.019.
MPR 0.144 (95% CI 0.078 to 0.211; chance 0.5), gene-shuffle p 9.999e-05, n genes 43, n clusters 39, cluster-balanced MPR 0.159.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.141 | 0.081 to 0.216 | 0.0002 | 615.9 |
| 5 | 0.253 | 0.144 to 0.368 | 0.0011 | 219.9 |
| 10 | 0.283 | 0.154 to 0.432 | 0.0023 | 123.2 |
| 25 | 0.404 | 0.253 to 0.567 | 0.0057 | 70.4 |
| 100 | 0.586 | 0.436 to 0.747 | 0.0230 | 25.5 |
Baseline popularity: MPR 0.175; method minus baseline -0.031 (95% CI -0.085 to +0.009), one-sided p 0.05889.
Baseline adjacency: MPR 0.440; method minus baseline -0.295 (95% CI -0.355 to -0.229), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.205 against 0.098 (difference +0.106, 95% CI +0.051 to +0.186, one-sided p 9.999e-05); top-10 recall difference +0.121 (p 9.999e-05); top-25 difference +0.101 (p 0.0021); G3b met.
Secondary vs adjacency: MRR 0.205 against 0.057 (difference +0.147, 95% CI +0.089 to +0.212, one-sided p 9.999e-05); top-10 recall difference +0.162 (p 0.0005999); top-25 difference +0.283 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 48, Mann-Whitney p 9.22e-11.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "validated on the secondary endpoint (MRR against popularity)"}
Verdict: **validated on the secondary endpoint (MRR against popularity)**
