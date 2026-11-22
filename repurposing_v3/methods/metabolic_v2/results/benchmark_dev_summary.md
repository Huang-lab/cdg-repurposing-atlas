# Benchmark v2 result (dev)

Library size 1572, universe genes 723.
Positives covered: 92 of 246 (strict only: 17 of 43).
Uncovered reasons: intervention_outside_method_library 86, gene_outside_method_universe 51, intervention_not_in_library 17.

Gene-specific gain over the shuffle null +0.026; smallest gain after leaving out one disorder cluster +0.021; gain after dropping the two most influential clusters +0.016.
MPR 0.473 (95% CI 0.439 to 0.494; chance 0.5), gene-shuffle p 9.999e-05, n genes 44, n clusters 36, cluster-balanced MPR 0.441.

| k | recall | 95% CI | random | fold |
| --- | --- | --- | --- | --- |
| 1 | 0.033 | 0.000 to 0.085 | 0.0006 | 51.3 |
| 5 | 0.043 | 0.009 to 0.101 | 0.0032 | 13.7 |
| 10 | 0.054 | 0.012 to 0.122 | 0.0064 | 8.5 |
| 25 | 0.054 | 0.012 to 0.120 | 0.0159 | 3.4 |
| 100 | 0.054 | 0.013 to 0.120 | 0.0636 | 0.9 |
Baseline popularity: MPR 0.185; method minus baseline +0.288 (95% CI +0.224 to +0.349), one-sided p 1.
Baseline adjacency: MPR 0.399; method minus baseline +0.074 (95% CI +0.024 to +0.140), one-sided p 0.9982.
Secondary vs popularity: MRR 0.043 against 0.093 (difference -0.050, 95% CI -0.106 to +0.011, one-sided p 0.9504); top-10 recall difference -0.065 (p 0.946); top-25 difference -0.413 (p 1); G3b not met.
Secondary vs adjacency: MRR 0.043 against 0.060 (difference -0.017, 95% CI -0.068 to +0.040, one-sided p 0.7472); top-10 recall difference -0.098 (p 0.9799); top-25 difference -0.152 (p 0.999); G3b not met.
Contraindicated pairs covered: 34, Mann-Whitney p 0.278.

Gate: {"G1_power": true, "G2_skill": true, "G3_beats_baselines": false, "G3_adjacency": false, "G3_popularity": false, "G3b_mrr_vs_popularity": false, "G4_enrichment": true, "G5_safety": false, "min_covered": 20, "min_gain": 0.02, "verdict": "partly validated"}
Verdict: **partly validated**
