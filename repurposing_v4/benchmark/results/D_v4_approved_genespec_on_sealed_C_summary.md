# Benchmark v2 result (D_v4_approved_genespec_on_sealed_C)

Library size 4355, universe genes 7206.
Positives covered: 43 of 44 (strict only: 39 of 40).
Uncovered reasons: gene_outside_method_universe 1.

Gene-specific gain over the shuffle null +0.179; smallest gain after leaving out one disorder cluster +0.147; gain after dropping the two most influential clusters +0.129.
MPR 0.316 (95% CI 0.222 to 0.402; chance 0.5), gene-shuffle p 9.999e-05, n genes 28, n clusters 22, cluster-balanced MPR 0.327.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.023 | 0.000 to 0.077 | 0.0002 | 101.3 |
| 5 | 0.116 | 0.000 to 0.304 | 0.0011 | 101.3 |
| 10 | 0.233 | 0.073 to 0.417 | 0.0023 | 101.3 |
| 25 | 0.302 | 0.143 to 0.486 | 0.0057 | 52.7 |
| 100 | 0.372 | 0.200 to 0.561 | 0.0230 | 16.2 |
Baseline popularity: MPR 0.373; method minus baseline -0.056 (95% CI -0.149 to +0.048), one-sided p 0.1487.
Baseline adjacency: MPR 0.500; method minus baseline -0.184 (95% CI -0.276 to -0.096), one-sided p 9.999e-05.
Secondary vs popularity: MRR 0.108 against 0.006 (difference +0.103, 95% CI +0.014 to +0.226, one-sided p 0.0002); top-10 recall difference +0.233 (p 0.0013); top-25 difference +0.302 (p 9.999e-05); G3b met.
Secondary vs adjacency: MRR 0.108 against 0.000 (difference +0.108, 95% CI +0.019 to +0.229, one-sided p 9.999e-05); top-10 recall difference +0.233 (p 0.0012); top-25 difference +0.302 (p 9.999e-05); G3b met.
Contraindicated pairs covered: 12, Mann-Whitney p 0.000705.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": true, "G3_popularity": false, "G3b_mrr_vs_popularity": true, "G4_enrichment": true, "G5_safety": true, "min_covered": 20, "min_gain": 0.02, "verdict": "validated on the secondary endpoint (MRR against popularity)"}
Verdict: **validated on the secondary endpoint (MRR against popularity)**
