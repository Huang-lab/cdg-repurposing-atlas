# Open questions for the human authors

This file lists places where the SLC35A2 ledger is ambiguous, where studies seem to overlap, and decisions that the authors must take before the draft review or the protocol outline can be finalised.
Ledger keys such as [@52] and claim identifiers such as C03 refer to the files in `inputs/`.

## 1. Ledger inconsistencies and gaps

1. The 2020 constitutional pilot [@52] is in `slc35a2_studies_v1.csv` but has no row in `slc35a2_search_selection_log_v1.csv`.
   The log has 37 included records, and S52 brings the total to the 38 studies in the receipt.
   Authors should state how S52 entered the ledger (for example, carried over from the project's main evidence table) so the methods section is accurate.
2. The extraction depth for S52 differs between sources.
   The SLC35A2 ledger records "full-text pivotal sections" with locator "Results; Table 1; glycomics figures".
   The project's broader table `cdg_evidence.csv` (row E026) records "abstract / review record verified; no unverified quantitative efficacy claim extracted".
   The draft uses the SLC35A2 ledger values (NPCRS 28.7 to 24.6, P=.008), as the brief instructs, but authors should confirm the numbers against the paper before submission.
3. The ledger has no author names, journal names, volumes or pages, so the reference list is incomplete and must be completed from the DOIs.
4. Some ledger titles were normalised in the reference list to meet the house style: an em dash in [@278] and en dashes in [@279] were replaced by plain hyphens, a missing space was restored in [@277] ("inSLC35A2Encoding"), and a stray space was removed in [@272] ("SLC35A2 -associated").
   Authors should restore the publishers' exact titles.
5. The ledger does not state the chromosomal location or inheritance pattern of SLC35A2, although it mentions X-inactivation [@273] and a hemizygous variant [@315].
   If the authors want to state these, they need a verified source; none was added to `added_sources.csv`.
6. The ledger does not describe the biochemical rationale for galactose in detail, and the draft marks this as not in the ledger.
7. Two ledger keys come from different numbering ranges (S52 versus S258 to S315).
   This does not matter for the text but should be checked if the keys are converted to a reference manager.

## 2. Overlapping studies and patients

The receipt states that unique patients across studies are "not estimable from overlapping reports".
The ledger's `overlap` field records the following, and the authors must decide how to describe each one.

| Pair or group | What the ledger says | Question for authors |
|---|---|---|
| [@52] and [@280] | The seven-year index patient is patient 5 of the 2020 pilot; other overlaps are explicit; numbering inconsistencies prevent total deduplication | Which of the 8 comparators in [@280] were also pilot participants? |
| [@52] and a "2019 phenotyping" report | S52 "overlaps 2019 phenotyping and 2026 follow-up" | Which 2019 report is meant: [@273] (30 individuals) or [@285] (clinical, neuroradiological and biochemical features), both 2019? The draft does not name it. |
| [@273] and treatment cohorts | "Several patients later appear in treatment cohorts" | Which treatment cohorts, and how many patients? |
| [@258] and surgical series | "Postoperative participants; independence from surgical series not established" | Are any of the 12 pilot participants in [@264], [@268] or [@262]? |
| [@264] | "Aggregates earlier diagnostic/research series; not 47 wholly independent new cases" | Which earlier series ([@287], [@312], [@268], [@314] are candidates in the ledger)? |
| [@268] | "17 previously reported cases reassessed" | The denominator for "26 positive after reassessment" is not stated in the ledger. |
| [@262] | "Previously reported surgical tissue included" | Which cohorts contributed to the 59 genetically tested cases? |
| [@265], [@312], [@313], [@272] | Cohort or tissue overlap unresolved | Do these tissue glycan studies share specimens? If so, C13 has fewer independent supports than the count of records suggests. |
| [@277], [@286], [@293], [@283], [@285], [@291] | Foundational or case cohorts "may recur" or "possible overlap" | Are early cases re-reported in the 30-individual cohort [@273]? |
| [@282] | "May be described in later reviews" | Is the 2015 case one of the later treated patients? |
| [@266] and [@310] | "Not interchangeable" / "not same experiment" | No patient overlap, but the two Olig2 results conflict (C12). |

## 3. Ambiguous numbers or definitions

1. MOGHE pilot [@258]: the EEG denominator of 5 is recorded without saying which participants formed it.
2. MOGHE pilot [@258]: the definition of the composite response (9 of 12) is not in the ledger.
3. MOGHE pilot [@258]: the nature of the two tolerability events is not in the ledger.
4. MOGHE pilot [@258]: the ledger records 6 variant-positive participants among 12; the genetic status of the other 6 (variant-negative or untested) is not stated.
5. Constitutional pilot [@52]: glycomics were available for 8 of 10; the reason is not in the ledger.
6. Constitutional pilot [@52]: the "one non-improver" is not identified, and the co-treatment changes are not described.
7. Seven-year report [@280]: the threshold for "meaningful improvement" in the comparators is not in the ledger.
8. Paired sequencing study [@265]: "variants in ten samples" among "28 paired brain/blood cases"; it is unclear whether samples equal cases.
9. Surgical genetic cohort [@314]: 80 is the total MCD denominator, and the number of SLC35A2-positive cases is not in the ledger.
10. Olig2 study [@310]: the ledger had only the abstract; numbers (95 for behaviour, 8 and 8 for EEG) are abstract-level.
11. Registry record NCT04833322 lists an estimated enrolment of 8 and status "UNKNOWN", whereas the MOGHE pilot [@258] reports 12 participants; whether they are the same study is not stated in any input.
12. Registry record NCT05402384 is titled "AVTX-801 D-galactose Supplementation in SLC35A2-CDG"; the composition of AVTX-801 beyond this title, its dose and its endpoints are not in the inputs.

## 4. Evidence-depth questions

1. Claims C12 and C13 rest partly on abstract-only or preprint records ([@310], [@272], [@313]); the authors must decide whether to keep these in the main text or move them to a supplementary table.
2. 23 of 38 studies were read from abstracts, previews, preprint abstracts or metadata; the authors may wish to read the full text of studies that carry numbers in the draft, especially [@265], [@282], [@310] and [@312].
3. Several search queries named specific first authors and years (for example "Ng 2013 Winawer 2018", "Bartel 18697", "Sim ... 2023"), which suggests targeted retrieval of known papers; the methods should say so, because it limits claims of completeness.

## 5. Decisions the authors must take

1. Whether secondary reviews ([@259], [@261], [@267], [@278], [@292]) are cited as background only, as in this draft, or excluded.
2. Whether preprints are included in a peer-reviewed review.
3. Whether to report the within-group P value of the 2020 pilot, which the draft reports with a statement that it is not a comparative effect.
4. Whether to keep the surgical cohort [@264] in a therapy review, given the boundary that it is not a comparator to galactose (C14).
5. Whether to update the search beyond the 2026-11-12 cutoff and add a formal risk-of-bias assessment, which the ledger did not do.
6. For the protocol outline: which cohort comes first, whether variant-negative MOGHE is eligible, which developmental, quality-of-life and biomarker instruments to use, the safety laboratory panel, and how to coordinate with NCT05402384.
7. All sample-size assumptions A1 to A13 in `protocol_outline.md` need justified values from a statistician and clinicians; the ledger contains no within-patient variability or controlled effect size.
