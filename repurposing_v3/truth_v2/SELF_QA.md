# Self-QA of the external truth

## Method

- A random sample of 192 rows (15% of 1282 rows at the time, seed 20261119, `work/qa_sample.csv`) was drawn from `truth_v2_all.csv`.
- An independent reviewer agent, who had not built any row and got the source files but not the reasoning, re-read every sampled row against its cached source in context (the GeneReviews section around the quote, Treatable-ID 2021 Table 3 with the paper's evidence-level definitions, or the ChEMBL JSON record).
- It judged gene, intervention, label and mechanism class for each row and wrote `work/qa_review.csv` (one verdict per row).
- Separately, `tests/verify_quotes.py` checks mechanically that every quote fragment of every row (truth, rejected and CDG overlap files) occurs in the cached source; it passes for all rows (`logs/verify_quotes.log`).

## Result

- 189 of 192 rows were judged correct; 3 disagreements (1.6%).
- No disagreement concerned the gene, the intervention identity or the mechanism class.

## Disagreements and fixes

1. Aceruloplasminemia, deferiprone, labelled no_benefit.
   The chapter's management summary lists deferiprone among the recommended iron chelators; the "no beneficial effects" sentence concerns one earlier case.
   Fix: the no_benefit row was dropped and a positive_weak row with the management-summary quote was added (`work/gr_out/G9_review_additions.csv`).
2. Primary hyperoxaluria type 3, stiripentol, labelled positive_weak.
   The chapter only says it is being investigated.
   Fix: dropped to `rejected_candidates.csv` (override in `work/review_overrides.csv`).
3. Isolated methylmalonic acidemia, 2,2-dimethylbutanoic acid (HST5040), labelled positive_weak.
   The chapter cites only primary-hepatocyte data and an ongoing trial.
   Fix: dropped for all five causal genes of the chapter.

## Borderline rows kept, as the reviewer also judged them acceptable

- Two glutaric acidemia type 1 no_benefit rows rest on "no robust evidence ... is beneficial", which is weaker than a failed trial.
- Nifedipine in hyperinsulinism is positive_weak although the chapter says it is only rarely effective.
- The MELAS taurine row carries Treatable-ID level 2b for every listed mitochondrial gene, because the paper does not name a gene subset.
- MELAS carnitine and creatine are positive_weak with mechanism "other".
- Idebenone in primary coenzyme Q10 deficiency is no_benefit, not contraindicated.

## Earlier review by the truth builder (before the sample)

Before sampling, the truth builder read every flagged call in the five helper reports and applied 19 overrides (`work/review_overrides.csv`): peptides and proteins that are not small molecules were dropped, generic drug cautions not tied to the defect were dropped, carnitine rows in long-chain fatty acid oxidation chapters that restrict it to proven deficiency were dropped, felbamate was relabelled symptomatic, and alpha-lipoic acid in cystinuria was lowered to positive_weak.
The truth builder also checked every non-exact library mapping by hand and added a salt-to-parent table (`work/map_overrides.csv`).

## Limits

- The sample error rate (3 of 192) suggests on the order of 1 to 4% of rows carry a contestable label; this is an estimate from one reviewer.
- Mechanism class is a judgement; the reviewer flagged only clear errors and found none.
