# Brief: SLC35A2 review draft and responder-study protocol outline

Read `shared/COMMON_BRIEF_V2.md` first (the sealed-set and benchmark parts do not concern you; the writing, privacy and honesty rules do).
Your inputs are copies in `slc35a2_review/inputs/`: the SLC35A2 literature ledger (`slc35a2_studies_v1.csv` with 38 studies, `slc35a2_claim_evidence_v1.csv` with 18 claims and their interpretation boundaries, `slc35a2_search_selection_log_v1.csv`, `slc35a2_fulltext_access_log_v1.csv`, `slc35a2_review_receipt_v1.json`), plus `cdg_validation_experiments.csv`, `cdg_evidence.csv` and `cdg_trial_checks.csv` for context.
The user trusts the ledger's literature statements, so you do not re-verify the science; your job is faithful synthesis.

## Goal

1. `draft_review.md`: a narrative review of SLC35A2-CDG therapy evidence, a draft for human authors.
   Suggested structure: title; abstract; introduction (biology of the UDP-galactose transporter, constitutional versus mosaic disease, clinical spectrum); methods (search and selection from the receipt and logs, cutoff 2026-11-12, the full-text definition); evidence by claim (follow claims C01 to C18 and their interpretation boundaries); treatment evidence (galactose and any other intervention in the ledger, with design, sample size, duration, outcomes, and limits per study); diagnostic and biomarker issues (normal transferrin does not exclude disease, spontaneous normalisation); heterogeneity and mosaicism as confounders; what is not known; limitations of the ledger; reference list built from the ledger's citation fields.
2. `protocol_outline.md`: a design proposal for a controlled responder study that follows from the evidence gaps: randomised, blinded, placebo-controlled n-of-1 or crossover and withdrawal designs where appropriate, separate pre-specified endpoints for seizures (diaries), EEG, development, quality of life and a glycosylation biomarker (transferrin isoforms or N-glycan profile, with the mosaicism caveat), dose-finding and safety monitoring, stratification by constitutional versus mosaic disease and by variant class, sample-size reasoning with explicit assumptions, and the statistical plan.
   Label it a proposal, not a regulatory document, and keep every number tied to a ledger row or an explicit assumption.
3. `claim_traceability.csv`: one row per factual statement that carries a number, a design or an outcome (statement id, section, the sentence, study_ids or claim_ids from the ledger, and for each the supporting field).
4. `OPEN_QUESTIONS.md`: places where the ledger is ambiguous, where two studies seem to overlap (the ledger says unique patients are not estimable), and what a human author must decide.

## Rules

- Every factual statement and every number must come from the ledger rows or be marked "(not in the ledger)" and kept to a minimum.
- Respect each claim's `interpretation_boundary`: do not pool effects, do not estimate a response rate, do not extrapolate blood mosaicism to brain burden, do not call an uncontrolled change a proven efficacy.
- Cite with the ledger's own citation keys or DOIs.
  Add a source that is not in the ledger only if you verify it (PMID or DOI, title, year) in Europe PMC, record it in `added_sources.csv`, and mark it in the text.
  Never write a citation or a number from memory.
- Do not state that a therapy is recommended.
  Mark the draft "DRAFT for human authors" at the top and leave author, affiliation and funding as placeholders.
- Style: plain hyphen, never the em dash; Markdown with one sentence per line; tables only where they help.
- Length: the review about 4,000 to 6,000 words, the protocol outline about 1,500 to 2,500 words.

## Self-check before you finish

Write `SELF_CHECK.md`: re-read at least 25 randomly chosen statements with numbers against the ledger rows and list any disagreement and how you fixed it; confirm that no sentence contradicts an interpretation boundary; confirm that there is no em dash in any file (`grep`).

Final report at most 400 words: what you wrote, the self-check result, the main ambiguities, and the file paths.
