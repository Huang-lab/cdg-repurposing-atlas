# OREVID build on the CDG truth set - ablated variant, not the production model

This page is about the ablated variant, not the production model: OREVID v1.3.0 rebuilt from public inputs with feature set `extra_no_ctd` (method name `orevid_ablation_no_ctd`).
The only difference from the shipped archive is one constant, `PRODUCTION = "extra_no_ctd"` in `evaluation/txgnn.py` (`archive_diff.patch`).
The variant has no QTL direction path and no Orphanet genes path; the production model has both and was not run.
Research use only; OREVID is a single-author preprint; a hit is a hypothesis.

## What ran
- Core build S00 to S18: 19:15:04Z to 19:22:09Z on 2026-11-19 (7 min 5 s) after 5.9 GB of staged inputs; evaluation steps 23 min 45 s; every step in `steps.tsv`.
- Replica of the candidate walk of `DiseasePages.disease()`: 24 of 24 non-CDG test diseases match (checked before any CDG node was scored) and 91 of 91 scored nodes match (checked afterwards).
- Two scoring runs: 12 output files byte-identical.
- Not run, by decision: PubMed import, `release_checks g2b`, `web.annotate`, `web.panel`, all-disease `web.build`.
- Could not run: `export_bench external` and everything after it in `rebuild_all.sh` (no GPU TxGNN predictions), 5 pytest tests (need website data); one pytest failure by design (production-only relations).

## Truth set, ablated variant, not the production model
- Rank-based recall of the 7 rankable positives is 0 of 7 at K = 1, 3, 5, 10, 20, 50 and 100; best rank 306 of 7,751 (glycerol phenylbutyrate, PIGM-CDG), the others 1,534 to 4,863.
- D-galactose (T02, T03) is excluded by OREVID as a diagnostic agent; D-mannose (T01, T33) and govorestat (T21) are not in the candidate set.
- Negatives: acetazolamide for PMM2-CDG rank 358, epalrestat 603; no top-20 hit matches a negative row.
- OREVID's own popularity feature ranks the truth drug better than the model on 7 of 7 rows; among approved candidates the positives sit at mean percentile 61 (chance 50; post hoc).
- Nothing beyond popularity or MATRIX on this truth set (7 rows, descriptive only).

## What it proposes
- PMM2-CDG top 20: tolvaptan, vigabatrin, stiripentol, cannabidiol, estradiol cypionate, fluorouracil and others; OREVID would display none of them; D-mannose exists only as a ChEMBL-origin node and is not a candidate.
- 24 of 62 exact CDG nodes show anything; 154 of 1,240 top-20 slots are admitted by an evidence rule; 0 of 154 through a CDG-named sibling; generic seizure, steroid and chorea drugs dominate.
- CDG top-20 lists overlap more than reference lists (mean Jaccard 0.085 against 0.033).
- For 59 matched CDG nodes the ablated variant shows 98 percent of what the shipped production panel shows (inferred proxy, not a production run).

## Population level (author claims against observed)
- Within 0.015 on 35 comparisons: zero-shot recall at 100 0.815 against popularity 0.358; hard subset 0.553 against 0.203; areas 0.625 against 0.185; external 0.36 against 0.13.
- Temporal validation: OREVID minus popularity +0.146 and +0.148 in recall at 100 (primary), +0.038 and +0.041 for non-obvious positives.
- Same code on the same data release; a reproduction, not an independent validation, and not part of the CDG verdict.
