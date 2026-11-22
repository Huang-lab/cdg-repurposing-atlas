# Analysis plan for the blinded literature check (written 20 Nov 2026 before any retrieval or grade existed)

Units and groups (the key is `litcheck_key.csv`, held by the coordinator only):
- Hits: S hits (top 3 novel items by gene-specific evidence in the release ranker, 24 genes) and G hits (top 3 novel items of the combined release ranker, 15 genes).
- Controls: SW (same intervention as the S hit, another CDG gene matched on a weak literature proxy; isolates gene-specificity from intervention prominence), S (same gene, intervention matched on popularity stratum; SPEC section 9, but hits and controls can differ in general prominence), G (same gene as the G hit, popularity matched).
- Calibration: 8 strict positives of the 33-row CDG truth, 8 nonsense pairs.

Outcome: the grade of a pair by the E0 to E5 rubric.
Primary outcome: share with grade E3 or higher.
Secondary outcomes: E2 or higher, E4 or higher, mean grade.

Comparisons (each is a one-sided Fisher exact test that hits exceed controls, plus the risk difference with a 95% interval from a gene-level bootstrap with 10,000 resamples, resampling genes with all their pairs):
- P1 (primary): S hits against SW controls.
- P2: S hits against S controls.
- P3: G hits against G controls.
Holm adjustment over P1 to P3 for the reported adjusted p values.

Decision rule: enrichment is confirmed for the specific hits if P1 gives one-sided p below 0.05 and a risk difference of at least 0.10; otherwise the specific hit list is reported as not enriched over matched random pairs.

Sensitivity analyses (all reported): excluding bulk species (H+, H2O, O2, CO2, HCO3-, phosphate, diphosphate) from the hits; excluding hits that are in the 33-row CDG truth; stratifying S hits by evidence class (mechanistic, annotation tier only, reaction adjacency) as recorded in the hit table.

Quality checks that gate the reading of all results: at least 6 of 8 calibration positives graded E4 or higher and at least 7 of 8 nonsense pairs graded E1 or lower; a second independent grader on a random 25 percent of the graded pairs, with percent agreement and weighted kappa on the level reported.
If the calibration fails, the result is reported as unreliable.
