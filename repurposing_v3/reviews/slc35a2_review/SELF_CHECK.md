# Self-check of the SLC35A2 drafts

Date: 2026-11-19.
Files checked: `draft_review.md`, `protocol_outline.md`, `claim_traceability.csv`, `OPEN_QUESTIONS.md`, `added_sources.csv`.

## 1. Automated number check (all statements)

`scripts/build_traceability.py` extracts every line of both drafts that carries a number, a design term or an outcome term, and writes 209 statements to `claim_traceability.csv`.
For each number in a statement it searches the fields of the cited ledger rows (study rows, claim rows, receipt, derived selection-log counts, registry rows) and, for sample-size lines, a recomputation of the sample-size formula.
Result after fixes: 114 statements have every number found in a cited field, 71 are design or outcome statements with ledger sources, 22 are design proposals in the protocol with no factual claim, and 2 are meta-statements in the review (one marked "not in the ledger as a quantity", one stating that the draft did not re-verify the ledger).
No statement has a number that is missing from its cited fields.
On the first run 31 statements were flagged; all were resolved as listed in section 4.
Limitation: this check confirms that a number occurs in a cited field, not that it is paired with the right outcome, which is why the manual check below was done.

## 2. Manual check of 28 randomly chosen numeric statements

The sample was drawn with `random.seed(20261119)` from the 114 statements whose numbers all matched, and each was re-read against the full ledger row.

| ID | Location | Sources | Result |
|---|---|---|---|
| T184 | protocol 7.1 | computed, A7, A8 | Agrees; labelled as assumptions |
| T092 | review 4.4 | S271 | Disagreement found and fixed: first version said GSL synthesis was impaired in "fibroblasts, CHO cells and serum"; the ledger title says impaired "in SLC35A2-CDG" and records that CHO changes were not all significant; reworded |
| T170 | protocol 5.5 | S52 | Agrees (glycomics 8 of 10); inference labelled |
| T104 | review 5.2 | E026, S52 | Agrees with `cdg_evidence.csv` E026 limitations |
| T171 | protocol 6.1 | S52 | Agrees (0.5/1.0/1.5 g/kg/day, six weeks each, 50 g/day) |
| T181 | protocol 7.1 table | computed | Agrees with recomputation (8, 17, 30) |
| T129 | review 8 | S282, S310 | Agrees |
| T046 | review C08 | C08, S271 | Agrees (2 mM) |
| T004 | review abstract | S52 | Agrees (10, 18 weeks, 28.7, 24.6, P=.008) |
| T055 | review C14 | C14, S264 | Agrees (47, 30/47, 26/47, 35.5 months) |
| T114 | review 6.4 | S52, S280 | Agrees; but the traceability script had mapped "2019 phenotyping" to S273, which the ledger does not state; mapping removed and the ambiguity logged in `OPEN_QUESTIONS.md` |
| T165 | protocol 5.1 | C04, C05 | Agrees (denominators 4 and 6) |
| T086 | review 4.2 | C05, C06 | Agrees (3 of 6, not 6 of 6) |
| T073 | review 4.1 | C03, C04 | Agrees (18 weeks) |
| T016 | review 1.2 | S287 | Agrees (2-14%, 19-53%) |
| T061 | review table 1 | S282 | Agrees (n = 1) |
| T128 | review 8 | S286 | Agrees |
| T015 | review 1.2 | S287 | Disagreement found and fixed: first version said "In surgical epilepsy tissue"; the ledger does not state surgical origin for S287; changed to "In epilepsy brain tissue" |
| T163 | protocol 5 | C06, S258 | Agrees (9 of 12) |
| T162 | protocol 4.4 | S52, S258 | Agrees (18 weeks, six months) |
| T039 | review C05 | C05 | Agrees |
| T172 | protocol 6.1 | S258 | Agrees (up to 1.5 g/kg/day) |
| T062 | review table 1 | S52 | Agrees, all 12 numbers |
| T005 | review abstract | S280 | Agrees (22 to 12; seven of eight comparators) |
| T180 | protocol 7.1 table | computed | Agrees with recomputation (32, 71, 126) |
| T093 | review 4.4 | C09, S271 | Agrees (10 micromolar each) |
| T099 | review 4.5 | NCT05402384 | Agrees (has_posted_results False, checked 2026-11-12) |
| T068 | review 4.1 | S52 | Agrees (10; glycomics 8) |

Result: 26 of 28 agreed on first reading; 2 wording disagreements were fixed, plus 1 traceability-mapping error.

## 3. Interpretation boundaries

Each claim's boundary was checked against every sentence that uses the claim.

| Claim | Boundary | Check |
|---|---|---|
| C01 | No blood-to-brain extrapolation, no pooling of contexts | Cohorts kept separate in review and protocol; VAF not used as a brain-burden predictor |
| C02 | Spontaneous normalisation complicates biomarkers | Stated in review 5.2 and protocol 5.5 |
| C03 | 10 patients, 18 weeks, not randomised efficacy | Called an uncontrolled change everywhere; the 4.1-point difference is used only as a labelled planning scenario, not as an effect estimate |
| C04 | Denominator four; co-treatment changes | Denominator 4 used; co-treatment named |
| C05 | Not 6/6 genotype-positive seizure response | 3 of 6 used throughout |
| C06 | No validated predictive genotype biomarker | Composite not used as a primary endpoint; no genotype prediction claimed |
| C07 | Index overlaps 2020; selected comparators; no pooling | Stated |
| C08 | 4 of 8 lines; no CNS target engagement | Stated |
| C09 | No justification for add-on | Add-ons excluded from protocol |
| C10 | Not a validated genotype-response rule | Effect modification exploratory only |
| C11 | Increased firing is not a universal endpoint | Stated in review and protocol 5.2 |
| C12 | Direct comparison needed; later study abstract-only | Stated |
| C13 | No universal single biomarker; two preprints | Stated; protocol uses several biomarkers as secondary |
| C14 | Not a comparator to galactose | Section 4.3 says so explicitly |
| C15 | Twelve tissues are not twelve patients | Stated |
| C16 | Species and intervention differ | Stated |
| C17 | Delivery, exposure, rescue, safety unestablished | Stated |
| C18 | No pooling; specialist assessment, not prescribing | Draft states that no therapy is recommended; protocol is labelled a proposal |

No sentence was found that pools effects, estimates a response rate, extrapolates blood mosaicism to brain burden, or calls an uncontrolled change proven efficacy.
The protocol uses "responder" only for a pre-specified, blinded within-study rule, not for the pilots.

## 4. Fixes made during drafting and checking

- Removed "focal" from "drug-resistant focal epilepsy" (not a ledger term).
- Replaced an unsourced sentence on the biochemical rationale for galactose with a statement that the rationale is not in the ledger.
- Replaced "blood is often variant-negative" in the protocol with the exact ledger finding (five brain-positive, blood-negative cases in [@287]).
- Reworded the EEG denominator sentence to say which participants formed it is not in the ledger.
- Added claim identifiers to summary and conclusion sentences so that each is traceable.
- Added the pilot citations to the feasibility sentence in protocol 7.3.
- Changed "45 screened records" to "45 records", because the log records retrieval and decision, not a screening stage.
- Fixed T092 and T015 wording, and the T114 script mapping, as above.

## 5. Dashes and style

A grep for the em dash character (U+2014) returns 0 matches for every file I wrote (`draft_review.md`, `protocol_outline.md`, `OPEN_QUESTIONS.md`, `SELF_CHECK.md`, `claim_traceability.csv`, `added_sources.csv`, `scripts/build_traceability.py`).
En dashes from ledger titles were also replaced with plain hyphens.
Markdown prose has one sentence per line; table rows and list items are single lines.

## 6. Added sources and network use

No source outside the ledger was added, so `added_sources.csv` has a header only.
No network request was made; Europe PMC was not contacted.

## 7. Word counts

`draft_review.md`: about 6,080 words including about 730 words of reference list, so the body is about 5,350 words (target 4,000 to 6,000).
`protocol_outline.md`: about 2,840 words including tables; the prose is slightly above the 2,500-word target because of the assumptions register and the sample-size table.
