# The journey of the CDG treatment-hypothesis atlas

From the first assessment on 12 Nov 2026 to version 8 on 9 Dec 2026, the clean-up of 10 Dec 2026, and the review of 17 Dec 2026.

This document tells how the work was built and how it was tested, version by version, including what failed.
It is written for the project owner, for collaborators, and for anyone who has to decide how far to trust a result.
It was written on 10 Dec 2026 from the files and the git history of the repository as it stood at commit `05c2acf`, the last commit before the clean-up that its last chapter describes.
Every number in it comes from a file or a commit that its chapter names, and where two files give two numbers for one thing, the chapter says so and does not choose.
The chapter on the review of 17 Dec 2026 was added on that day, and every number in it comes from a recount that the chapter says how it made.

**What this document is not.**
It is not a clinical document.
Every lead in this project is a hypothesis for a laboratory bench and never a clinical recommendation, and no lead has been tested at a bench.

## Contents

- [The story in one page](#the-story-in-one-page)
- [How to read this document](#how-to-read-this-document)
- [The ideas that carried through, and the mistakes that came back](#the-ideas-that-carried-through-and-the-mistakes-that-came-back)
- [Before version 3 (12 to 20 Nov)](#before-version-3-12-to-20-nov-four-stages-a-model-that-failed-and-a-first-program-that-was-deleted)
- [Version 3 (19 to 22 Nov)](#version-3-19-to-22-nov-a-test-that-the-methods-could-fail)
- [Version 4 (28 to 30 Nov)](#version-4-28-to-30-nov-two-lists-a-clinician-could-act-on-and-a-test-that-was-sealed-but-not-blind)
- [Version 5 (30 Nov to 1 Dec)](#version-5-30-nov-to-1-dec-evidence-first-and-a-blind-test-that-the-ranker-did-not-pass)
- [Version 6 (dated 2 Dec, in git from 7 Dec)](#version-6-dated-2-dec-in-git-from-7-dec-breadth-restored-and-a-freeze-that-could-not-be-checked)
- [Version 7 (7 Dec)](#version-7-7-dec-grade-instead-of-drop-one-path-for-every-lead-and-a-registered-test-that-did-not-pass)
- [Version 8 (7 to 9 Dec)](#version-8-7-to-9-dec-count-every-lead-and-open-the-answer-list-only-after-the-methods-are-frozen)
- [The public pages, version by version](#the-public-pages-version-by-version)
- [The clean-up of 10 Dec 2026](#the-clean-up-of-10-dec-2026-what-was-removed-what-was-kept-and-how-to-get-it-back)
- [The review of 17 Dec 2026](#the-review-of-17-dec-2026-what-two-issues-claimed-what-recounting-showed-and-what-was-done)
- [What is still open](#what-is-still-open)
- [Appendix A: the main result of each version, side by side](#appendix-a-the-main-result-of-each-version-side-by-side)
- [Appendix B: the history in commits](#appendix-b-the-history-in-commits)
- [Appendix C: words used in this document](#appendix-c-words-used-in-this-document)
- [Appendix D: where to start reading, and how to read what was removed](#appendix-d-where-to-start-reading-and-how-to-read-what-was-removed)

## The story in one page

The project asks one question about the 198 genes that cause congenital disorders of glycosylation (CDG): can a computer propose, for each gene, a drug or a nutrient that is worth testing at a bench, and how would anyone know whether the computer is any good?
The first half is easy to answer with a list.
The second half took eight versions, and most of what the project learned is about the second half.

| Version | When | What it asked or changed | What came out |
| --- | --- | --- | --- |
| Before version 3 | 12 to 20 Nov | Hand-built decision tables, saved look-ups of a published graph model (TxGNN), and a refit of that model on the project's own machine.<br>Then a programme that ran 75 tools. | The tables found no suitable agent for 180 of 209 gene and disease-form rows.<br>The refit ranked the known treatments of 265 held-out diseases worse than chance (AUROC 0.384, where a random order scores 0.515) and was discarded.<br>The programme recovered 8 of 21 known CDG treatments, all of them nutrients or cofactors, and none of the 12 drug ones, and each method's scope had been set after the answers were seen. |
| 3 | 19 to 22 Nov | Which software finds true treatments on answers it has never seen?<br>A sealed test of 1,276 labelled pairs for other genetic diseases, split by disease family, with seven methods and pass-or-fail gates written before any score. | No method reached plain "validated".<br>One nutrient ranker was partly validated: the true treatment was in its first ten for 36.4% of the 88 covered pairs of the sealed Block B, where chance is 0.64%.<br>For CDG genes it mostly repeated generic nutrients. |
| 4 | 28 to 30 Nov | Two lists a clinician could act on, approved drugs and clean nutrients, and a new sealed test, Block C. | One ranker found the true drug in its first ten for 10 of 43 pairs (23.3%) and was "validated on the secondary endpoint".<br>Block C was sealed but not blind, 91% of the drug rows came from an engine with no skill, and 5 of 7 PubMed identifiers on the public pages pointed to other papers. |
| 5 | 30 Nov to 1 Dec | Evidence first: one conservative list per gene and disease form, and a registered one-shot blind test, Block D. | The ranker did not pass: on drugs its mean percentile rank was 0.430, where 0.5 is chance, and a plain popularity table did better.<br>The lasting product was the evidence layer, 244 list rows for 95 of the 198 genes. |
| 6 | dated 2 Dec | Restore breadth, so that nearly every gene has a list. | 178 of 198 genes had a row, 93% of the drug rows came from a method with no measured skill, and the build was outside git, so its freeze could not be checked.<br>No fresh blind test. |
| 7 | 7 Dec, one day | Grade a candidate instead of dropping it, send every lead down one path, test what is shown, and register a test against the list of treatments that other diseases use. | The registered test did not pass: all methods together had a known treatment in the first ten for 35 of 140 genes where the common list had 37 (drugs), and 92 of 183 against 89 (nutrients). |
| 8 | 7 to 9 Dec | Count every lead, ask two questions of every method, and open a new answer list only after the methods are frozen. | On the new list, blind for medicines, 30 of 3,301 leads were known treatments (0.91%), 7.9 times chance (4.2 to 14).<br>There was no clear gain over the common list (+11.8 points, anywhere from -3.7 to +31.7), and nothing measured is about CDG. |
| The clean-up | 10 Dec | Remove the old code, and write this document. | Versions 3 to 6 and `site_v6/` left the working tree (2,507 files, about 250 MB) and stay in the history. |

**What the journey shows.**
- **The methods do better than guessing, at a low rate.**
  On the one blind list, about 1 lead in 110 is a known treatment of some other disease.
- **The hardest baseline is the plainest one**: the treatments that other diseases already use.
  In version 3 a popularity table beat the single methods, in version 5 it beat the primary ranker on both tracks, in version 7 the methods together could not be told apart from it, and in version 8 the test could neither show a gain over it nor rule one out.
- **Most of what makes the numbers trustworthy was found by looking again.**
  Audits found wrong identifiers (version 4), three wrong headline numbers (version 5) and a cap of five leads that flattered some methods (version 7), and reviews and a recount caught at least seven faults before the version 8 score.
- **No result is about CDG itself**, because every answer list is about other diseases, and no lead has been tested at a bench.

## How to read this document

Each chapter has the same parts, in the same order: the question, who did the work, what was built, how it was tested and what came out, what went wrong, what was decided and why, what it handed on, the loose ends in the record, and where the evidence is.
The chapters on the public pages and on the clean-up are shorter and have their own shape.

- **Who did the work.**
  The git history carries one author name for all 161 commits, so it cannot say who did what.
  The documents of each version describe the work in roles (the owner, a project lead, builders, graders, readers), and each chapter says what they say.
  Every answer list before version 8 was made by AI assistants and scripts under written rules, and no clinician has read any of them.
- **Times** are the author's local times (UTC minus five hours in winter) unless a file stamps them in UTC, as the freeze records do, so a freeze can fall on the next day there.
- **A file named with a commit**, such as `05c2acf:repurposing_v5/README.md`, is the file as it stood at that commit, and `git show 05c2acf:repurposing_v5/README.md` prints it.
  Versions 3 to 6 and `site_v6/` are read that way because the clean-up removed them from the working tree.
  A path without a commit is in the working tree now, with one exception: the folders of versions 3 to 6 and `site_v6/` are named without a commit only to say where something was kept or where it went, in sentences that make clear that the folder is gone.
- **How this document was made and checked.**
  Assistants read the files and the git history of each era and wrote a digest of it with a source for every claim, and the chapters were written from those digests.
  Eighty-one headline figures, at least three from each era, were then looked up again in the file named for them, and they agreed, apart from one disagreement between source documents that the digests had not flagged (the number of papers and trials of version 3), which is now in its chapter.
  A script checked that every commit id and every file path named here exists, in the working tree or at commit `05c2acf`.
  The other figures were not derived again, so each comes with its source, and the loose ends of each chapter list what the files could not settle.
- **Words** such as answer list, blind, freeze and chance are explained in Appendix C.
- **The numbers of different versions cannot be compared directly**, because each version changed the lists, the measure or the unit.
  Appendix A puts the main result of each version side by side and says what each one measures.

## The ideas that carried through, and the mistakes that came back

**Ideas that were kept from one version to the next.**
1. **Freeze first, score once.**
   Version 3 hashed the libraries and the protocol of each method before any label or score existed.
   Version 4 kept its scorer unchanged and wrote a runner that skips a result that already exists.
   Version 5 froze 118 files and scored Block D 32 seconds after the freeze commit.
   Version 7 froze with a time, a commit and a clean-tree flag.
   Version 8 made its three one-time stages refuse a second run and refuse to run inside a test, because a benchmark that can be scored again measures the person running it.
2. **Split by disease family, not by gene**, because the genes of one disease share treatments and a random split leaks answers (from version 3).
3. **Show the base rate beside every rate.**
   Version 3 put a popularity prior and a contraindication prior into its ranker on purpose, because without them it lost to a popularity table.
   Version 5 let each rule quote its own record ("n of N leads found by this rule were a known treatment").
   Version 7 compared the methods with the common-treatments list and not with chance, and version 8 prints chance and a range beside every rate.
4. **Say what is not blind.**
   "Scored once but not blind" (version 4), "no fresh unblinded benchmark block" (version 6), "every figure is an upper limit" (version 7), and in version 8 only the first look, and only above a floor of 30 genes in 20 disease groups, is called blind.
5. **Write the pass mark before the score, and change it in the open.**
   Version 3 amended its gate three times and declared the spent block used, version 5 logged eight amendments, and version 8 set the floor of its blind list after it knew how large the list was and said so in its protocol.
6. **Record a defect beside the frozen text and never edit the text.**
   Every package from version 3 to version 8 has a `KNOWN_DEFECTS.md`, and a correction is a dated entry.
7. **Check a number a second way.**
   The number audit of version 5 re-derived about 35 headline numbers, version 7 recounted its rates, and version 8 has an independent recount that imports nothing from the package and held all 196,268 figures that its pages show to the score.
8. **Write the public pages in plain English**, and say on them that a lead is a hypothesis for the laboratory (22 Nov, and the owner's request of 28 Nov).
9. **Respect an access gate.**
   Version 3 did not get around a captcha or a publisher block, and version 8 recorded that both download links of the TxGNN authors answered with a sign-in page, and left the model out.
10. **Keep an archive frozen, until the clean-up of 10 Dec**, which decided that a package that nothing reads is removed whole and kept in the history, because a copy that nothing reads can drift from the truth without anybody seeing.

**Mistakes that came back.**
- **The weakest method made most of the leads.**
  In version 4, 91% of the drug rows came from the paralog engine, which had no skill on Block B or Block C.
  In version 6 it was 93% (Tier C), and in version 7 transcription made 8,959 of 9,561 leads.
  In version 8 the method that raises the gene itself makes 8,866 of 15,778 leads, while the two methods that act on a protein make none for any CDG gene.
  Each version named this as a problem of the one before and then reproduced it in a smaller form.
- **Identifiers and matching.**
  Version 3's scorer dropped the equivalence groups that its ranker had written.
  Version 4 had 33 rows that carried another drug's identifier.
  Version 7 counted a Block D row with "and" in the gene cell as a gene, and its matching of drugs to nutrients turned ten sodium salts into one nutrient.
  Version 8 found that 2,045 of 9,979 Orphadata references lacked the leading zeros of MONDO and matched nothing, and it found that its drug-matching model compared drug and nutrient keys wrongly for 41 of 149 items.
- **A count that flattered a method.**
  Version 3's first gate "validated" a popularity-like ranker with a tiny shuffle p-value and almost no gain, and two disease families carried all of it.
  Version 7 counted at most five leads per disease with the hits kept first, so that 1 in 62 became 1 in 491 and 1 in 2,021.
- **A claim that outran its evidence and was cut back.**
  Version 4 made 37 dated corrections in three days, the number audit of version 5 found 3 wrong headline numbers and 6 statements wrong in meaning, and the deck of version 6 says "strong on Blocks B & C" over two verdicts of "partly validated".
  In version 8 a review found that 99 of 141 published CDG records and 53 of 88 symptom reports were in no table.
- **Documents that disagree about one number.**
  The loose ends of every chapter list such cases.
  Most are a count that was copied from a README into a defects file and a commit message at different times, and that then changed in one of them.

## Before version 3 (12 to 20 Nov): four stages, a model that failed, and a first program that was deleted

The records of these stages are in the folder `archive/` on the author's disk, and the repository does not hold them, apart from three small files (`ARCHIVES.md` says which and why).
So this chapter, and the version 3 deck in the history (`05c2acf:repurposing_v3/atlas/deck/slides/stages.html`), are the account of them that a reader of the repository can open.
The archive never numbers its stages, but the version 3 deck does: stages 1 to 3 all fall on 12 Nov, and stage 4 (the TxGNN series) on 17 and 18 Nov.

**The question.**
The first question was which approved or human-stage drugs could help each of the 198 CDG genes, starting from the causal genes and not from expression data.
The plan says that it "replaces the earlier expression-centered proposal", that coverage of all genes is mandatory, and that expression is only a data-gated secondary source.
After TxGNN failed (below), the question became which other software can find nutrient, cofactor and drug options.
Version 3 then asked the question that the rest of the work answers: which software has been shown, on data it never saw, to find true treatments?

**Who did the work.**
The plans of stage 4 record what "the user" selected, approved or delegated, such as running on the CPU first, a cap of 900 seconds and 28 GB, or one seed within ten hours, which reads as AI agents working in rounds of plan and approval.
Only the programme of 19 Nov says that it was run by model agents in one session, with a coordinator who re-verified hashes, recomputed benchmarks and fetched 13 cited records again.

**What was built.**
- **Stage 1, decision tables.**
  A gene universe of 198 rows, a rescue map of 209 gene and disease-form rows, 58 evidence records, 16 candidate contexts, 11 benchmarks, 5 proposed experiments, 52 trial checks and 16 rejected directions.
- **Stages 1 and 2, computational routes.**
  A random-walk network on the PrimeKG knowledge graph (40,980 nodes, 3,940 nominations), a donor-aware differential-expression analysis of two public data sets (three contrasts), an extraction of saved TxGNN look-ups (13,400 rows over 67 nodes), a graph-embedding score on DRKG (778,016 scores) and an 854-row index of model hits.
- **Stage 3, a review and a manuscript.**
  A ledger on SLC35A2 (seven queries, 38 studies, 18 claims and 15 full-text pivotal studies), a manuscript of 8,724 words, a 20-page PDF with 107 references and a 24-slide deck.
- **A portable release, v1.0.0**, which is a Python package, `cdg_assessment`, with a command `cdg`, eight refactored modules, 156 files in a zip of 30.8 MB, 13 unit tests and four levels of reproducibility (replay of the frozen results, a numerical rebuild from upstream data, assembly of the curated evidence, and a live refresh).
- **Stage 4, the TxGNN series.**
  TxGNN is a published graph neural network that scores drug and disease pairs.
  The series was a CPU pilot on 3,689 nodes, a benchmark on the full graph of 129,375 nodes, and a complete fit of one seed (9.03 accounted hours, a model bundle of 170 MB, 1,670,970 annotated scores and 28 tests).
- **The alternative-methods programme of 19 Nov**, which was the package called `repurposing_v2`: 3,447 files and 98 MB, a survey of 75 tools, a scoreboard of nine rows, a layer of prior art and a shortlist of 45 gene and treatment pairs.

**How it was tested, and what came out.**
- **The first assessment (stage 1).**
  All 198 genes and 209 rows were given an outcome: 180 "no suitable agent in the searched sources", 9 "nutrient benchmark only", 6 "exploratory model modifier", 4 "uncertain association", 4 "symptomatic myasthenic route", 3 "mechanism-specific human precedent", 1 "partial patient-cell rescue", 1 identity conflict and 1 CDG-specific investigational agent.
  The leads were empagliflozin for G6PC3, sodium phenylbutyrate for PIGM promoter defects, miglustat for dominant DHDDS and atorvastatin for SRD5A3.
  Three trials moved candidates down: epalrestat in PMM2 (42 participants, futility), acetazolamide (null, p = .84) and palovarotene (no efficacy).
  The authors concluded that the result was "a small set of mechanism-specific precedents and testable experimental leads, not a pan-CDG drug".
- **The network, the expression data, DRKG and the saved TxGNN look-ups** gave little.
  The unsigned network had at least three exact ties for first place in 74 of 197 mapped genes.
  Darapladib was the first filtered TxGNN nomination in 24 of 51 gene identities.
  All three expression contrasts failed the reversal gate that was written before them (for PMM2, 7 against 7 donors, 21,771 genes and no hit at q below 0.05), so no connectivity scoring was done and the rule was kept: after a failed gate, no scoring or permutation is allowed.
  DRKG had a defensible disease mapping for 12 of 209 rows, and mannose for MPI and fucose for SLC35C1 ranked first, but both pairs are in DRKG's training graph, so that is not a held-out validation.
  The saved TxGNN look-up was byte-identical to the public release, but how its relations and training split were made is unknown.
  The SLC35A2 evidence on galactose is uncontrolled and overlapping, and no pooled effect, response rate or number of unique patients was estimated.
- **TxGNN: pilot, benchmark, complete fit.**
  The pilot of 18 Nov (24 indication diseases, 171 positives) gave an indication average precision of 0.0126 against 0.178 for a popularity table that uses only the training data, and a "NO-GO" for nomination.
  The pilot was small and its nodes had been chosen with the labels in view, so the authors wrote that it is "not evidence that a properly trained full model cannot work", and they went on to a benchmark and one complete seed, with no second fit and no selection on the test.
  The complete fit used the pinned official architecture on PrimeKG, removed every held-out treatment edge and its reverse before pretraining, ranked every disease against all 7,957 drugs, and froze epoch 80 before the test.
  On the 265 held-out diseases (1,554 positives) its indication average precision was 0.0015, against 0.0018 for a seeded random order and 0.085 for popularity, its AUROC was 0.384 (random 0.515, popularity 0.880), and its recall at 20 was 0 (random 0.0023, popularity 0.160).
  On contraindications (228 diseases) it did only slightly better than random (AUROC 0.543 against 0.493) and far worse than popularity (0.954).
  Counted disease by disease, its AUROC was below 0.5 in 182 of 265 diseases, popularity beat it on AUROC in 245 and on average precision in 234, and it had no hit in the first 20 for any disease where popularity had one in 70.
  The authors' own words: the results "do not support using this model to nominate CDG therapies".
  The CDG nodes were reserved and have no indication labels, so accuracy for CDG itself cannot be estimated.
  Later documents add that 0 of 12 curated CDG treatments are in its top 500 of 7,957 drugs and that 104 drugs fill all 1,040 top-20 places over 52 contexts, 27 of them antibodies, but those figures cannot be derived again, because the predictions were deleted on 19 Nov.
- **The alternative-methods programme** scored methods on one 33-row CDG truth set with 21 positives.
  Only the two nutrient-aware methods recovered anything: the metabolic bypass model found 4 of 5 in-scope positives and the cofactor sweep 4 of 4, so 8 of 21 overall, all of them nutrient or cofactor rows.
  Nothing recovered any of the 12 drug and modifier positives, and both successes had declared their scope after the labels were known, so their recall shows coverage and not skill.
  Three of four new transcriptome series failed the unchanged gate, and the one that passed was confounded with sex; of seven proteomic contrasts only PMM2 organoids reached an exploratory tier; and no compound beat decoys in docking.
  The layer of prior art graded 45 pairs (30 novel, 7 established, 3 partly explored, 3 preclinical and 2 contradicted), the control check passed 6 of 8, and the rubric was not loosened to rescue the other two.
- **The audit of the portable release (19 Nov, on a Mac with an arm64 chip).**
  `verify` passed 111 files, the tests passed 21 of 21 (13 original, 8 new), and `catalog` was byte-identical offline.
  `replay` had 19 comparisons (15 byte-identical and 4 within tolerance), `omics` 8, `drkg` 5, and the routes `network` and `associations` could not be verified.

**What went wrong.**
- **The release crashed.**
  `cli.compare()` raised a TypeError on boolean columns whenever a table was not byte-identical, so `replay`, `omics` and `drkg` exited with an error after writing their outputs and never wrote `verification.json`.
  Other defects: tied p-values caused a false PMM2 failure, float32 scores could not meet a tolerance of 1e-12, memory was reported 1,024 times too large on macOS, 20 lint findings, a virtual environment picked Python 3.13 and not the tested 3.11, and the documented `cdg_code` command fails.
  A patch (v1.0.1, 12 files, 8 new tests) fixes them, but it was never applied to the archived zip, whose hash is unchanged since 12 Nov, and no `cdg_assessment` code exists anywhere in the repository.
- **Provenance went stale**: historical tables kept the wording that TxGNN was unavailable, and the correction lives in a machine-readable override and not in the tables.
- **A row carried the wrong benchmark**: the recessive DHDDS row carried the registry benchmark that applies only to the heterozygous disease, and a notebook cell corrected it.
- **Inputs could not be resolved**: the accession PXD05647 returned 404 and was not silently repaired, and an identity conflict for GLS blocked a row.
- **The pilot's nodes were chosen with the labels in view**, so its metrics are not an untouched benchmark; the notebook records this as a "final scope correction", and the 43 test nodes that the pilot had exposed were excluded from the final test.
- **Weights alone are not a model**: reloading only the weights changed the scores by up to 0.0038, so the bundle stores the fixed graph features and the random-number states.
- **A coverage audit before the fit** found Baratela-Scott syndrome for XYLT1 (added) and "CDG syndrome type 4" (left without a gene), and the reserved CDG groups rose from 67 to 69.
- **A manifest could not be written** because the result store lacks a rename, and it was repaired by a one-shot publication without changing any score.
- **Left open on 20 Nov**: the manuscript of 12 Nov has no addendum for stage 4, so it still says that training was not performed and that fresh inference is blocked; the counts of darapladib (24 of 51 in the notebook, 25 of 52 in the deck) were not reconciled; and a stale status file that showed the AP of epoch 60 was deleted and not fixed.

**What was decided, and why.**
- **Genetics first**, and coverage of every gene is mandatory.
- **Never relax a gate**: after a failed reversal gate there is no scoring and no permutation.
- **Agreement is not validation**: the methods share source data, so no model hit was promoted.
- **Go on after a pilot NO-GO**, because the pilot was tiny and label-informed, with one complete seed and no second fit.
- **Discard TxGNN** on the rule that "worse than chance or than other methods means discard", applied to the project's own fit and to the saved look-ups, while keeping the report and the evaluation tables as an "evidence stub".
  Version 3 says the verdict is on a refit and "says nothing against the authors' model".
  Who wrote the rule is not recorded: it appears only in the version 3 deck.
- **Triage the folder on 19 Nov**: 254 files and 838.1 MB were deleted (40 exact duplicates, 204 TxGNN artifacts, 3 regenerable score dumps and 7 stale files), and the TxGNN model bundle and its 1.67 million scores went with them.
- **Require alternative methods to be direction-aware, metabolite-aware where the biology is metabolic, benchmarked first and reproducible.**
- **Delete `repurposing_v2` on 20 Nov "at the owner's request"**, after saving a hash of every file; the reason is not recorded, and what was kept is its README, its manifest, its scoreboard and a note.
  The shortlist of 45 pairs lives on in version 3.
- **Reframe the test as validation "on data it never saw"**, because the first program's two nutrient-aware successes had declared their scope after the labels were known.

**What it handed on.**
Six tables and gate files of stage 1 are byte-identical in version 3's shared inputs, and version 3 holds the 33-row CDG truth and the 45-pair shortlist; compact copies of the first program's results and its scoreboard came with the hashes of their originals; and the reference ledger inside the portable zip became a dependency, so a reference number such as `[@N]` indexes a ledger of 320 entries and not the 107 references of the manuscript.
Version 3 changed the test (a sealed external test of 1,276 pairs, every method scored once).
It dropped TxGNN ("it was discarded (held-out AUROC 0.384, chance 0.5)") and kept L1000, OREVID and the reversal methods in the atlas with the first program's scoreboard, without a sealed score.
The brief of version 3 also says that unsigned network proximity "failed, because it ignores the direction of effect and produces ties".
Version 8 lists network proximity among its additions, and whether it is the method of 12 Nov is not stated.
Version 8 asked again for TxGNN weights on 8 Dec, got the same sign-in pages, cites the open issue that reports 0.032 against 0.437, and tracks three files of the TxGNN stage in git since 9 Dec, because its tests read them.

**Loose ends in the record.**
- The archive's README dates the model extension to 17 and 18 Nov, but its report says 12 Nov; version 8 says that stage 4 "first asked" for the trained model on 18 Nov, yet the 12 Nov report already records both links answering with sign-in pages, and the record of the 18 Nov check is named v2 with no v1 on disk.
- The headline "0.384 against chance 0.5" is the indication head only: the contraindication AUROC is 0.543, and seeded random scored 0.515 and not 0.5; and "popularity wins in 92% of diseases" is the AUROC count (245 of 265), where the count by average precision is 234.
- The report never uses the word "discard", and its main deliverables, the model bundle and the scores, were deleted, so only the report and 1.7 MB of tables remain.
- Six routes passed byte-exact comparisons on 12 Nov, yet on 19 Nov two could not be rerun for lack of inputs, and the audit's "seven" rounding-level tables do not match its counts of 4, 4 and 2.
- Some file counts do not add up (the version 3 slide says that 226 files remain where 477 minus 254 is 223, and the deletion note counts 3,447 files against 3,446 manifest lines), and `README_cdg_results.md` points to a PDF that the 19 Nov manifest lists as deleted.
- A plain popularity table (average precision 0.085) beat the graph neural network (0.0015) on its own graph, which is the plainest statement in the record of why a method needs a base rate.

**Where the evidence is.**
In the repository's history: `05c2acf:repurposing_v3/atlas/deck/slides/stages.html` (the stage definitions), `05c2acf:repurposing_v3/atlas/deck/slides/discard.html` (what was deleted and why) and `05c2acf:repurposing_v3/KNOWN_DEFECTS.md` (the first program seen from version 3).
In the working tree: `archive/3_stage4_txgnn_and_model_extension_2026-11-17/txgnn_cdg_complete_fit_v1/report_txgnn_cdg_complete_fit_v1.md` (the report of the complete fit), `archive/3_stage4_txgnn_and_model_extension_2026-11-17/txgnn_cdg_complete_fit_v1/evaluation/heldout_macro_metrics.csv` (its held-out metrics) and `archive/3_stage4_txgnn_and_model_extension_2026-11-17/cdg_txgnn_fresh_access_v2.json` (the blocked checkpoint links), which are the three tracked files, and `repurposing_v8/README.md` (the TxGNN decision).
On the author's disk only: the rest of `archive/`, namely `archive/1_stage1-3_reports_2026-11-12/cdg_integrated_assessment_v1.md` (the manuscript), `archive/2_bundles_and_audit/cdg_reproducibility_audit_2026-11-19.md` (the audit), `archive/4_alternative_methods_2026-11-19/cdg_discard_manifest_2026-11-19.csv` (the 19 Nov deletions) and `archive/README.md` (the folder map).

## Version 3 (19 to 22 Nov): a test that the methods could fail

**The question.**
The first program, called `repurposing_v2` in the files and deleted on 20 Nov (an archive of it stays off the repository), had listed hits for CDG genes and counted how many known CDG treatments they recovered.
It found that only methods aware of nutrients recovered any: its scoreboard recovered 8 of 21 CDG positives by at least one of nine methods and 13 by none.
Version 3's own brief says that those recall figures "were coverage, not skill", because the scope of each method had been declared after the answers were seen.
So version 3 asked a harder question: which software has been shown, on data it never saw, to find true treatments?
The project owner allowed methods to be tuned on the known CDG answers on one condition: skill had to show again on a sealed test made of other genetic diseases.
A naming trap follows from this: the labels `benchmark_v2`, `truth_v2` and `library_v2` inside the version 3 package belong to the second program, and the first program was `repurposing_v2`.

**Who did the work.**
AI agents working under a coordinator, with one human owner.
The files name a truth-builder agent, five agents that extracted rows from GeneReviews chapters, an independent reviewer agent, one builder agent per method, a retrieval agent, three blind graders and model reviewers of the atlas.
They shared one machine, with three cores and 8 GB each by rule, and the load once reached 320 to 470.

**What was built.**
- **A test bench.**
  The libraries were frozen before any answer was read: 1,613 nutrient, cofactor and metal items (1,572 after merging stereo and salt forms) and 11,155 drugs, scored against 3,395 genes (the 198 CDG genes, 2,870 genes of the Human-GEM metabolic model and 1,153 genes of inherited metabolic disorders, with overlaps).
  The answers were 1,276 labelled gene and treatment pairs for genes that are not CDG genes: 85 strict positives, 554 weak positives, 288 contraindicated, 275 symptomatic and 74 with no benefit.
  They were read from 112 GeneReviews chapters, a published table of treatable inherited metabolic disorders and the approved indications in ChEMBL.
  Every row kept a quote, a script found each quote in the cached source, and a second assistant re-read a random 15% of the rows and agreed with 189 of 192; the three that disagreed were fixed.
- **A split by disease family, not by gene.**
  Genes of one disease family share treatments, so a random split would leak answers.
  The 136 families were divided into a development part (43 families, 75 genes, 224 positives), a sealed Block A (42, 78, 162) and a sealed Block B (51, 65, 157).
  The 181 mitochondrial-genome rows and every CDG gene were left out of all three, because treatments of mitochondrial-genome diseases are copied from one or two disorders to 19 genes.
- **Seven methods**, each with a protocol that was frozen (hashed) before it was scored:
  1. a sweep of cofactor and annotation evidence for each gene and nutrient;
  2. a flux model that knocks out each of 723 genes in the Human-GEM metabolic network and tests which supplement restores the lost function;
  3. an accumulation model, which asks what piles up after a gene is lost and which enzyme inhibitor lowers it;
  4. a target matcher, the direction-aware matcher of the first program run again unchanged;
  5. MATRIX, the published disease-drug scores of the Every Cure knowledge graph, which gives the same fixed menu of 1,434 drugs for every gene;
  6. docking of small molecules to PMM2 (the gene of the most common CDG), as a study of its own;
  7. a reconstruction of the labelling layout of a published proteomics data set (PRIDE PXD050018: PMM2, ALG2 and ALG11 cell lines), because the authors' channel map was not available, also as a study of its own.
- **Five combined rankers**, frozen before Block B: three for nutrients (N1 to N3) and two for drugs (D1 and D2).
  Each is a regularised logistic regression over the rank of each method, a flag for being listed at all, a reaction-adjacency flag and two base-rate terms that the authors put in on purpose, a popularity prior and a contraindication prior, because the additive score alone lost to a plain popularity table.
- **The atlas.**
  A nine-tab page with 489 pathway maps, a 76-slide deck, a registry of 99 curated sources and some 240 papers and trials (one document says 239 and another 237), and 266 link checks, of which 263 were ok and 3 were blocked by publishers.
  The nutrient track gave 2,269 hit rows over the 198 genes, of which 1,806 are the weakest tier, a generic base-rate list.
- **A blinded literature check** of 321 gene and treatment pairs (116 method hits, 189 controls, 16 calibration pairs), planned and keyed before any record was retrieved.
- **Two evidence reviews and a bench-validation package** were also made: a draft review of SLC35A2 (38 studies and 18 claims, never pooled), and assay plans for GFPT1, GNPNAT1, CAD and SLC39A8 pairs.
  The plans were removed from the working tree on 22 Nov and stay in history.

**How it was tested, and what came out.**
The gates were written before the first score, and a method had to pass them one by one:

| Gate | What it asks |
| --- | --- |
| G1 | enough covered positives to say anything (at least 20) |
| G2 | the true treatments rank better than chance, beyond a gene-shuffle null, and still after dropping any one disease family or the two most influential |
| G3 | it beats a popularity table and a reaction-adjacency baseline |
| G4 | its top 10 holds at least three times the true treatments that chance would |
| G5 | contraindicated pairs rank worse than true treatments (the safety gate) |

The ranking measure is the mean percentile rank (MPR) of the true treatments inside each gene's list, where 0.5 is chance and lower is better.

- **Block A, single methods.**
  The cofactor sweep was partly validated (84 of 162 positives covered, MPR 0.323), and still lost to popularity (0.177) and failed the safety gate.
  The flux model (MPR 0.486), the accumulation model (0.500, no hit), the target matcher (0.451) and MATRIX (0.072, but no gain over the shuffle, because its menu is the same for every gene) were not validated.
- **Block B, five frozen rankers, scored once.**
  The primary nutrient ranker (N1) covered 88 of 157 positives and put the true treatment in its top 10 for 36.4% of them (95% interval 24.4% to 49.4%, where chance is 0.64%), with an MPR of 0.115 against 0.235 for a popularity table.
  Its verdict was "partly validated", because it failed the safety gate (p 0.547 on 21 contraindicated pairs).
  Adding the flux model (N3) added nothing.
  Both drug rankers were not validated (gains of +0.022 and +0.006) while passing the safety gate.
- **Which part carried it.**
  On Block A, after it was spent, the base-rate priors alone reached 10.7% in the top 10 and the full ranker 42.9%, while the cofactor sweep alone lost to popularity, so the skill sat in the sum.
  Seven genes of the coenzyme Q pathway supplied 7 of the 32 top-10 recoveries on Block B.
- **The literature check** found no novel pair with disease-level prior art: 0 of 72 gene-specific hits reached the primary grade, against 0 of 72 in each control group.
  At the weaker grade, 13 of 72 hits had a mechanism-level record against 0 of 72 in one control group and 2 of 72 in the other.
  The authors' reading was that the hits are real biochemical partners and that the check cannot show benefit; their own note adds that the primary grade cannot tell anything apart for novel leads, since none has disease-level prior art.
- **The two small studies** found nothing to build on.
  PMM2 docking was "not validated": its ligand strategies scored an AUROC of 0.110 and 0.307 and net charge alone scored 0.948.
  In the proteomics reconstruction, treatment was perfectly confounded with the labelling tag, and the correlations with known rescues were matched by 10 to 19% of random splits.
- **The authors' conclusion** was that no method reached plain "validated"; one ranker passed in part; and for CDG genes the ranker "mostly repeats generic nutrients".

**What went wrong.**
- **The gate had a flaw, and Block A paid for it.**
  A popularity-like stack "validated" with a tiny shuffle p-value and almost no gain.
  Three amendments (12:25 to 12:30 UTC on 20 Nov) made the gate demand a real gain that survives dropping the most influential disease families, because two families, the CFTR modulators and the KATP channel genes, carried all the gain.
  That spent Block A, which was declared used.
  A first draft of Amendment 1 compared the upper end of an interval with the null and was corrected 69 seconds after it was recorded.
- **An identifier bug.**
  The scorer dropped the equivalence groups that the ranker had written, which understated the first Block A result (MPR 0.180 became 0.111) and moved two comparisons across their thresholds (the gain over popularity from +0.003 to -0.066, and the safety p-value from 0.0207 to 0.0715).
  Top-1 recall also penalised tied groups, and the coordinator's scripts sorted scores as text.
- **The safety result was misdescribed, and the cause was in the ranker.**
  A defects item said that no ranker met the safety gate while the two drug rankers did, and the atlas and deck did not name the nutrient rankers that fail it; version 4 corrected both on 28 Nov.
  N1 had learned a positive weight (+0.107) on the "contraindicated elsewhere" prior, which means a treatment that is harmful for other genes ranked higher, while D1 and D2 learned small negative ones (-0.004 and -0.008).
- **A sign problem in sparse features.**
  A ranker trained only on development rows gave the flux features a slightly negative weight and pushed MPI with mannose, PGM1 with galactose, GFUS with fucose and CAD with uridine to the bottom of 1,572; N3 escaped only because the 33 CDG rows were in its training.
- **Machine trouble in the flux screen.**
  The solver stalled on four tasks, the last 30 were finished with a time limit, 12 wrong checkpoints were quarantined, and the genes were cut to 723 for machine load.
- **The tables lost three flux leads** (PGM1 and GALE with galactose, GFUS with fucose), noticed only because PGM1 with galactose was missing; the table grew from 2,266 to 2,269 rows.
- **The pages had errors**: "nan" text, "PMID nan" and "38063077.0" on lead cards, and a layout check described as 390 px wide that was really 500 px.
- **Citations were wrong in places**: shortlist papers that did not support their pairs, two kinase PubMed identifiers that named the wrong kinase, and a preprint that was a fungal study.
  A first review round of the route finder found 9 wrong and 24 questionable routes among 68 records, and each class of error became a rule.
- **Access gates were respected, which cost evidence**: seven of eight PMM2 enhancer hits were never read because of publisher blocks, an exploratory scoring of Block B was refused because Amendment 2 forbade it, and an email to the authors of the proteomics data was never sent.

**What was decided, and why.**
- Freeze the libraries and write the sealed hashes before any label or score exists, so that skill could only come from unseen data.
- Split by disease family and drop the mitochondrial-genome genes, because genes of one disease share treatments.
- Put the popularity and contraindication priors into the ranker on purpose, because without them it lost to a popularity table (development MPR of 0.359 to 0.397 against 0.211).
- Amend the gate rather than accept an empty "validated", declare Block A used, and use Block B once for five rankers registered in advance.
- Keep the flux model out of the primary ranker, because only methods that were "partly validated" or better may enter it, and test it in N3 instead.
- Show every method's top results beside its verdict: "no result hidden".
- Never get around an access gate, such as a captcha or a publisher block.
- Prune on 22 Nov everything that no reproduction reads and leave it in history; the commit that did it says that the history has to be rewritten before the repository is made public, because it still holds paper texts and author email addresses, and the repository is public today (see "What is still open").

**What it handed on.**
Version 4 became a separate package, so that no frozen file of version 3 was edited.
It inherited the gates, applied unchanged, the extended Human-GEM model, the CDG gene list and Block B as a regression set.
It replaced the 11,155-drug library with approved human drugs only, cleaned the nutrient list, replaced the five version 3 drug engines with four new ones, and built a ranker with sign limits and a cap on popularity, because the version 3 ranker could learn that "contraindicated elsewhere" helps a drug and could turn a tiny negative weight on a sparse method into a large penalty, which buried textbook CDG bypasses.
It gained mechanistic drug leads for 10 to 66 CDG genes and a nutrient safety p-value of 0.000457 where version 3 had 0.547, and it lost nutrient gain (+0.088 fell to +0.020, which is not validated).
The pages of version 3 stopped being served on 7 Dec.

**Loose ends in the record.**
- "Partly validated" has three meanings: the specification, the scoring code and the README define it differently.
- The specification says the split is by gene and stratified by mechanism class, but the code splits by disease family and balances counts.
- Amendment 2, timed 15:18:40 UTC, already quotes the Block A result of the flux method, whose freeze record is stamped 15:16:38 UTC, two minutes earlier; when Block A was scored for that method is not recorded in the files.
- The number of hashes per freeze is 27 to 63 in the README, 23 to 56 in a commit message and 37 to 63 in the files; the README counts 88 atlas tests, two commits count 99 and 103, and the files hold 86 test functions.
- The self-check samples 15% of 1,282 rows while the final truth has 1,276, and the library rules name Table 1 of the published table for genes where the README and the code use Table 2.
- The known defects say that 7 of 8 PMM2 "papers" could not be obtained, and the method README says that 7 of 8 "hits" of one 2017 screen could not.

**Where the evidence is** (all at commit `05c2acf`, readable with `git show`):
`05c2acf:repurposing_v3/shared/SPEC_BENCHMARK_V2.md` (the gates and the amendments), `05c2acf:repurposing_v3/benchmark/B_FREEZE.json` (the five frozen rankers, 20 Nov 15:20:57 UTC), `05c2acf:repurposing_v3/benchmark/results/stack_v2_N1_nutr_primary_sealedB_summary.md` (the main result), `05c2acf:repurposing_v3/benchmark/ablation_A/ablation_table.csv` (what each part of the ranker adds), `05c2acf:repurposing_v3/truth_v2/SELF_QA.md` (the 189-of-192 check) and `05c2acf:repurposing_v3/KNOWN_DEFECTS.md` (49 items).

## Version 4 (28 to 30 Nov): two lists a clinician could act on, and a test that was sealed but not blind

**The question.**
Version 3 had asked about any kind of treatment, and its best ranker mostly repeated generic nutrients.
Version 4 narrowed the question to two lists that a clinician could act on: approved human drugs, and clean nutrients that can really be supplemented.
It rebuilt the libraries, four mechanistic methods (called engines in the code) and the combined ranker, wrote 148 new hand-made label rows, and sealed a new test, Block C, made of 24 disease families.
The core of the build carries timestamps from 17:03:27 to 20:55:08 UTC on 28 Nov, a span of under four hours.
Git has no version 4 commit before 29 Nov 07:03, so whether there was earlier work is not shown by the record.

**What was built.**
- **Smaller libraries.**
  The drug library went from 11,155 items to 4,355 (4,375 rows, 3,164 distinct drugs), of which 3,321 rows carry a ChEMBL 35 record of an approved drug, 958 come from older lists with no such confirmation (some are veterinary or pesticide entries) and 96 count as approved only through a shared chemical skeleton.
  The nutrient library went from 1,572 items to 1,045, after 544 endogenous conjugates that nobody can supplement were dropped.
  The scored genes went from 3,395 to 7,206, taken from a graph of 20,012 genes whose disease direction (loss or gain of function) was read from UniProt text.
  The libraries were built at 17:03 on 28 Nov "without reading any treatment outcome label", and the labels were hashed seven minutes later.
- **New answers and a new sealed block.**
  The version 3 development part and Block A became the development list of version 4 (97 families, 328 approved-drug positives), and version 3's Block B became a regression set (51 families, 99 positives).
  148 hand-written rows were added, and clusters of new genes were split at random (seed 20261128) between development and the new Block C (24 families, 44 positives, 12 contraindicated); every Block C label comes from that hand-written list.
- **Four engines.**
  A metabolic engine (Human-GEM plus Reactome) with three layers: an upstream inhibitor (M1), a branch shunt (M2) and a product, cofactor or pathway metabolite (M3), and some hand-written CDG gap-fills.
  A target and chaperone engine (ChEMBL 35 mechanisms with the direction of action), which names a drug for only 2 CDG genes.
  A suppressor engine (STRING, ComplexPortal and OmniPath signs), with 8 CDG rows.
  A paralog engine (LINCS and GEO drug-perturbation signatures plus HGNC paralogs), with 2,484 CDG rows.
  The nutrient track reused the cofactor and metabolic engines of version 3 on the new list.
- **A new combined ranker** that repairs two faults of version 3: a free regression that could reward contraindicated pairs, and a global scaler that turned sparse negatives into huge penalties.
  It fits "true treatment above unlabelled above contraindicated" with sign limits (a method can only help a drug, a contraindication signal can only hurt it) and a popularity prior capped at 0.8.
  Each fit gives a full score and a zero-prior score, and the ones that were frozen before Block C used development rows only; refits on all 471 non-CDG positives feed the CDG tables alone.
- **The CDG tables.**
  Track A has 1,626 drug rows over 166 genes (1 Tier A, 141 Tier B and 1,484 Tier C) and Track B has 218 nutrient rows over 110 genes; 641 library rows were kept out by exclusion rules.
- **The first plain-English pages.**
  On 28 Nov, after the review of version 4 against version 3, the project owner asked that every atlas and page say all of this in plain English, because the pages are public.
  Commit `515c855` rewrote the landing page, the explorer of version 4 and the atlas and deck of version 3.
  The explorer opens with five things to know: nothing is tested in CDG, Block C is not blind, the best result covers only 2 of 198 genes, most leads are the weakest kind, and more than one in five has no ChEMBL 35 approval.
  A test recomputes the explorer's numbers from the tables and guards plain words and a 4.5 to 1 colour contrast.

**How it was tested, and what came out.**
- **A design check.**
  Two checks ran the new ranker on the version 3 library and labels, and a test required four textbook CDG bypass treatments that version 3 had buried to rank in the top 15% of the library.
  On version 3's CDG literature set it covered 10 of 22 cases, with a top-10 recall of 40% and the verdict "inconclusive (power)".
- **The development fit** chose the smallest value of both its grids, so the data did not bound the regularisation, and its development rows are in-sample, so their verdicts are not a test.
- **Block B, as a regression, because it was spent in version 3.**
  The drug ranker with priors covered 99 pairs and put the true drug in its top 10 for 28.3% of them (28 of 99, 123 times chance), with safety p 9.2e-11 on 48 contraindicated pairs.
  The nutrient ranker covered 90 pairs, with a top 10 of 43.3% and a safety p-value of 0.000457 where version 3 had 0.547, but its gain (+0.020) fell below the limit once two families were dropped, and it only tied popularity: "not validated".
- **Block C, the one-shot test.**
  Its labels were hashed at 17:10:20 UTC before any engine ran, with a note not to read, tune on or score Block C until every method was frozen.
  The engines ran from 18:12 to 20:02, and 31 files were hashed in a freeze record at 20:55:08.
  A runner then rechecked the hashes and scored eight models once, against the gates of version 3 and with its frozen scorer, and it skips Block C if a result already exists.
  - The ranker without priors covered 43 of 44 pairs and put the true drug in its top 10 for 10 of them (23.3%, where chance is 0.23%; interval 7.3% to 41.7%), with a reciprocal-rank gain over popularity of +0.1028 (p 0.0002), so it was "validated on the secondary endpoint".
    All 10 hits were drugs that act on the disease gene's own protein or on a direct partner, and for 27 of the 43 pairs the ranker tied the true drug with more than 1,000 others.
  - The ranker with priors beat popularity on mean percentile rank (0.279 against 0.373) but had 0 of 43 in its top 10, so it failed the enrichment gate and was "partly validated".
    No ranker passed on both measures.
  - Engine by engine, the target engine put 11 of 44 in its top 10 (25.0%), and the suppressor and paralog engines had gains of +0.022 and +0.009.
    The metabolic engine, which supplies 135 of the 142 mechanistic CDG leads, scored at chance (gain -0.002, mean percentile rank exactly 0.500).
    The nutrient rankers had no pair to score: "inconclusive (power)".
- **The hit rate of each rule**, measured on the development part and Block B only, showed that the upstream and branch rules (M1 and M2) found a true treatment for 15 of 997 pairs (1.5%), the product rule (M3) for 54 of 307 (17.6%), and the two paralog rules for 4 of 2,522 and 0 of 1,337.
  After this, 85 of the 142 mechanistic CDG rows carried a caveat.

**What went wrong.**
- **Block C was not blind, and "scored once" is not provable.**
  Its labels were sealed before the engines were built, but comments in the frozen engine code name Block C genes, and the files cannot show whether edits used the labels.
  "Scored once" rests on a runner that skips an existing result, and no result summary carries a time.
  Git keeps each frozen file in one commit made 15 hours after the freeze stamp, so only the stamps inside the files show the order.
  Block C has no metabolic disease and no nutrient treatment, so the metabolic engine and the nutrient rankers have no unseen test at all.
- **Early claims overreached, and a review cut them back on 28 Nov.**
  "Validated on both held-out tests" became "two different rankers passed on the two blocks".
  "From 16.4% to 28.3%" compared libraries of 11,155 and 4,355 items.
  "A mechanistic lead for 88 genes and 1,746 rows" became 66 genes and 1,647 rows, then 1,626 rows on 29 Nov.
  A column of known missense counts was 0 for every gene, 155 of 198 bench assays were generic, and continuous integration ran no test of version 4.
  In all, 37 dated corrections were made (25 on 28 Nov, 5 on 29 Nov and 7 on 30 Nov).
- **The tables needed hygiene.**
  The exclusions of oncology and immunosuppressant drugs were partial (149 rows, 25 of them a gene's first lead), and the exclusions rose from 617 to 641 rows on 29 Nov; lithium duplicates collapsed, and Track B lost ammonia and 41 non-supplementable intermediates (261 rows became 218).
- **Most leads rested on weak evidence.**
  1,484 of the 1,626 drug rows (91%) are Tier C from the paralog engine, which has no skill on Block B (p 0.99) or Block C (p 0.098), and 375 rows (23%) lack a ChEMBL 35 approval.
  Nine hand-written CDG gap-fills were written after reading earlier CDG outputs, and no benchmark tests them.
- **Sources were wrong.**
  A source check on 30 Nov found that 5 of 7 PubMed identifiers behind hand-written CDG leads had been "written from memory and never looked up", and that 2 of 4 in the development labels were wrong.
  Magnesium for MAGT1 rests on a trial that found no benefit, and galactose and lactose were listed for GALE and GALM, where diet restriction is the usual care.
- **Engine faults that version 5 had to correct**, found by its audit of this engine:
  - the metabolic engine did not reproduce itself (35 pairs of one drug differed, because it iterated over sets), and `PYTHONHASHSEED=0` does nothing under `python -I`;
  - a tie-break favoured drugs of the version 3 library, which were 74.3% of rows but 98.2%, 99.0% and 100% of the true drugs in development, B and C;
  - a text test read "ANTAGONIST" as an activator (262 of 15,697 activity rows);
  - mechanisms were copied onto 96 rows that were approved only by skeleton, 33 of which carried another drug's ChEMBL identifier;
  - a Reactome root was read as metabolic, which made perampanel a first lead for three trafficking genes (the fix removed 2,668 pairs and 23 CDG rows);
  - by-products were leads: acetate for 23 genes, plus peroxide, urea, glucose and mannose;
  - the paralog rule made carglumic acid, the only Tier A row, a lead for CAD because CAD and CPS1 share an enzyme number.
- **Smaller limits.**
  Six drugs were added by hand on regulatory status, four of them true treatments in the development or Block B labels; exported scores are cut at 120 per side per gene; and the libraries came from live services, so a rebuild may differ.

**What was decided, and why.**
- A separate package beside version 3, so that its frozen protocols and hashes stay as they were; and a library built before any label, so that outcomes could not shape the lists.
- A sign-constrained ranker, because Block B of version 3 had shown the failures of the free fit.
- Freeze 31 files, score once, and keep the scorer and the gates of version 3 unchanged, so that nothing was tuned for version 4.
- Order the CDG tables by the score without priors, a choice made after the ranker with priors scored 0% in the top 10 on Block C, and not registered beforehand.
- Refit release models on all labels, Block C included, after the scoring, for the CDG tables alone.
- Write the CDG gap-fills and biochemical rules by hand, after reading earlier CDG outputs, because Human-GEM lacks those steps; no benchmark tests them.
- Say "scored once but not blind", and "validated on the secondary endpoint" for a partial pass, never plain "validated".
- Replace a test floor with an exact number: a test that required at least 75 genes with a mechanistic lead now requires exactly 66, and it was not lowered.
- Leave frozen files alone for the source errors of 30 Nov: the frozen engine script keeps the retired PubMed identifiers and the table builder shows corrected sentences, and magnesium stays first for MAGT1 because tests require it, with a caveat that the evidence argues against it.
- Write every public page in plain English (28 Nov), archive earlier pages byte for byte (1 Dec), and, from 7 Dec, serve only the latest version: an owner's decision that changed a requirement and loosened no check.

**What it handed on.**
On 30 Nov a check of version 4 fed version 5: of 12 treatments the project had curated as well supported, 2 were first for their gene, 6 were in the first three and 4 were not in the tables at all, with zinc standing above mannose for MPI and uridine tenth for CAD.
Version 5 concluded that its own strength is the evidence layer and not the ranker.
It dropped the paralog engine, fixed eight engine faults, kept the libraries and the scorer, and added an evidence-first layer.
The metabolic engine's CDG rows went from 290 to 267 (the Reactome fix), 229 (by-products), 228 (copied mechanisms) and 219 (gap-fills removed).
The frozen rankers of version 4 were later scored on the fresh Block D of version 5 and were "not validated": the ranker with priors covered 21 of 36 pairs with a gain of +0.048 and a top-10 recall of 9.5%, and the ranker without priors had a gain of +0.084 and 4.8%.
The explorer of version 4 gained an archive banner naming version 5 on 1 Dec and version 6 on 2 Dec, and on 7 Dec it stopped being served; its explorer and four tables were kept byte for byte in `site_v6/served/`, a folder that the clean-up of 10 Dec removed from the working tree.

**Loose ends in the record.**
- The two checks of one thing disagree: the design test accepts a bypass anywhere in the top 15% of the library, while the check of 30 Nov found uridine tenth for CAD; the two were not compared on one list.
- The audit's estimate for the tie-break did not reproduce: top-10 counts did not change in version 5 and reciprocal rank fell.
- The data did not set several knobs: the popularity weight 0.80 is its cap, the regularisation sits at the edge of its grid, and the release refit, which includes the Block C labels, lifts the target weight from 0.1427 to 0.5066.
- The mechanistic rows moved during the era (162 then 142; metabolic rows 156 then 135; M1 and M2 rows 105 then 85), and the gene universe is 7,205, 7,206 or 7,207 genes depending on the file.

**Where the evidence is** (all at commit `05c2acf`):
`05c2acf:repurposing_v4/README.md` (results and the "not blind" statement), `05c2acf:repurposing_v4/KNOWN_DEFECTS.md` (53 items and every dated correction), `05c2acf:repurposing_v4/CHANGES_FROM_V3.md` (the hand-over and seven decisions), `05c2acf:repurposing_v4/benchmark/PROTOCOL_FROZEN_V4.json` (the freeze of 28 Nov 20:55:08 UTC), `05c2acf:repurposing_v4/benchmark/results/v4_confirmatory_scorecard.csv` (the scorecard), `05c2acf:repurposing_v4/benchmark/results/layer_hit_rates_dev_and_B.csv` (the hit rate of each rule) and `05c2acf:repurposing_v5/CHANGES_FROM_V4.md` (what the check of version 4 found).

## Version 5 (30 Nov to 1 Dec): evidence first, and a blind test that the ranker did not pass

**The question.**
An audit of version 4 on 30 Nov found that the tables ranked textbook treatments below weaker ones: of 12 treatments the project had curated as well supported, 2 were first for their gene, 6 were in the first three and 4 were absent, zinc stood above mannose for MPI, selenium above galactose for PGM1 and uridine was tenth for CAD; that five of seven PubMed identifiers on the public pages pointed to other papers; and that 1,484 of 1,626 drug rows came from an engine with no skill.
Version 5 answered with a different product: one conservative treatment list per gene and disease form, evidence first, instead of two long ranked lists.
It kept two questions apart.
The first was which approved drugs and nutrients have evidence in patients or laboratory models for each of 198 genes and 209 disease forms, and which predicted leads come from rules with a track record elsewhere.
The second was whether those rules work on diseases none of them was built on, which only a registered test on a new sealed block, Block D, could answer.
Git shows 69 commits, from 30 Nov 09:26 ("Scaffold repurposing_v5 and write its protocol before any result") to 1 Dec 11:48.

**Who did the work.**
The documents name roles and not people: the owner (who approved), a project lead, the builder, six graders (G1 to G6) and "independent readers".
The graders are agents, given a folder with the brief, one batch and the checker and told to open nothing else, so that their blindness rests on that instruction and on batches that hold no lead.
The documents call the readers of the records "the owner, the builder and a reader" without saying that the readers are models and not biochemists, a gap that the number audit of 1 Dec listed itself.
Every commit of the era carries one git identity, so the roles cannot be read from git.
Two parallel workers made the second and third readings of the evidence rows on 1 Dec, each on a branch of its own; the branches were removed in the clean-up of 10 Dec, and the chapter on that clean-up says what they held.

**What was built.**
- **A protocol and a freeze.**
  A 324-line protocol with 8 amendments was written before any result.
  The freeze record hashes 118 files, fixes the random seed (20261130) and 10,000 draws, and registers 12 drug models and 8 nutrient models.
- **Engines.**
  Three engines of version 4 were copied and then changed one fault at a time: 8 faults, each with a commit, a regression test and a before and after table.
  The paralog engine of version 4, which had no skill, was dropped.
- **One ranker with no fitted weight.**
  The ranker (K1) is a table of 53 rules (17 for drugs, 36 for nutrients), each with its own track record, p = (h + 10q) / (n + 10), which can be quoted in a sentence: "n of N leads found by this rule were a known treatment".
  A lead is shown only if its rule has at least 20 pairs in 8 disease families and p of at least 0.05, or is donor loading; items above the bar for more than 100 genes are hidden as generic metabolites.
- **Donor loading**, a rule that gives a sugar donor to a gene that cannot make it: 8 transporter pairs are candidates for the main list, 49 transferase pairs are kept but not shown, and galactose (for GALK1, GALM, GALT and GALE), mannose (for PMM2, GMPPB and GMPPA) and fucose (for FCSK) became avoid rows.
  The register of amendments lists this rule as motivated by known answers.
- **An evidence layer.**
  436 consolidated rows from version 3, and a literature harvest on 30 Nov of 6,244 index rows (4,774 distinct records) for 201 of 209 units and 190 genes, with queries free of any lead.
  Blind grading of 3,989 pairs of a unit and a record in 70 batches, and two more passes, gave 698 merged rows for 112 genes, 527 of them at grade E3 or higher and 93 with typed negative evidence.
  Every cited record was checked by script: 346 records, 345 checked and one flagged.
- **A safety layer.**
  Grades S1 to S4 by fixed rules from US drug labels, boxed warnings, a liver-injury list, intake limits and the organs of the Human Phenotype Ontology; no model writes a safety sentence.
- **The machinery of Block D**: a 1,305-line builder with 94 tests, a synthetic test file, a 4,095-row bridge to DrugBank and a 262-line one-shot runner.
- **The public tables**: lists of 244 rows (44 patient-evidence rows for 29 genes, 97 laboratory-model rows for 61, 15 predicted rows for 8, and a symptom block of 88 rows for 44); a tried-or-avoid table of 39 rows on 27 genes; a gene summary of 198 rows; a table of 346 sources; and one explorer page.
  Every one of the 198 genes is in the gene summary, but 103 have no list row.
- **Checks.**
  735 tests passed on 1 Dec, and the explorer had 488 browser checks.

**How it was tested, and what came out.**
- **Block D, the one-shot blind test.**
  It was built once from the DDIEM database (pinned at one commit), after the freeze, by a builder that had been tested on a synthetic file, with a label-free structure check first and no data row read beforehand.
  Diseases that had any gene in the development blocks, Block C or the 198 CDG genes were excluded.
  The registered test needed a "validated" verdict, 20 covered pairs, a shuffle p-value below 0.005 and a popularity comparison p-value below 0.025; 40 pairs in 25 families would be confirmatory, 20 to 39 low power and fewer inconclusive.
  The scoring is stamped 22:13:55 UTC on 30 Nov, 32 seconds after the freeze commit (22:13:23 UTC).
  Block D held 36 labelled pairs in 15 families for 25 genes; the drug track covered 21 pairs in 12 families and the nutrient track 16 in 6.
  Mean percentile rank, where 0 is best and 0.5 is chance (the number of true treatments in the first ten places is in brackets):

  | Model | Drugs | Nutrients |
  | --- | --- | --- |
  | The primary ranker, P1 | 0.430 (1) | 0.469 (0) |
  | The same with a popularity tie-break, P2 | 0.235 (1) | 0.069 (1) |
  | Version 4, gene-specific | 0.409 (1) | 0.470 (0) |
  | Version 4, with popularity | 0.271 (2) | 0.0997 (2) |
  | A plain popularity table | 0.276 | 0.061 |
  | Verdict for P1 | not validated | inconclusive (power) |

  On drugs, P1 failed the skill gate (the upper end of its interval was 0.5003) and ranked 0.154 worse than the popularity table (interval -0.009 to +0.258).
  The scorer's shuffle gives p = 0.0001 on both tracks, but counting each disease family once gives 0.0011 for drugs and 0.0359 for nutrients.
  Against version 4's ranker on the same pairs, P1 was no better on drugs (0.4302 against 0.4093) and better by 0.0007 of the library on nutrients (0.4693 against 0.4699).
  Without the metabolic engine the drug rank is 0.5007, and without the cofactor evidence the nutrient rank is 0.5, so each track's signal came from a single engine.
  The rules listed 96 drug and 38 nutrient leads on the labelled genes and found 3 of 25 and 1 of 18 known treatments (hit rates 3.1% and 2.6%); the leads that the lists would have shown were hits in 0 of 4 and 0 of 14, and the only hits above the bar were generic metabolites.
  No family of rules could leave the main list, because leaving needed an exact test that needs at least 59 pairs with no true treatment, and the largest family had 57 pairs with 2 true treatments.
  The authors' conclusion was: "The version 5 ranker is therefore not shown to find treatments on diseases it has not seen."
  The limits were that every pair is a weak positive, the labels were not read against their papers, the source dates from 2021, and Block D covers unseen diseases and genes but not unseen drugs, and holds metabolic diseases only, so the rules that act directly on a target were not tested.
- **Block C as a regression, which was not blind.**
  P1 covered 44 of 44 pairs, with a mean percentile rank of 0.330 and 9 true treatments in the first ten: "validated on the secondary endpoint".
- **A choice between rankers**, by nested cross-validation over disease families: on drugs a rival (K2) won by more than one standard error but its safety AUC of 0.632 was under the floor of 0.65, so K1 stayed; on nutrients the rival won, but needed 72 fitted weights.
- **A literature test of the rules on CDG** compared the leads that have grade E3 evidence in the CDG literature with the same items elsewhere, and none of the four families of rules was confirmed (for example "supply" had 1 of 140 against 6 of 8,595).
  Only 85 of 282 evidence pairs carry a library identifier and 2 are leads, so "not confirmed" says that the test cannot show a difference.
  Of the 22 items in the 21 curated positive treatments, 19 are in a library, 10 are leads and 3 would be shown, and 2 of those only through donor loading, which had been drawn from the curated successes.
- **Calibration of the graders** passed: 8 of 8 positive pairs at grade E4 or higher (6 needed) and 8 of 8 nonsense pairs at E1 or lower (7 needed).
- **The safety order** could not be checked on Block D, which has no contraindicated pair, so it was checked on the development list and Block B with each gene's disease family left out: the AUC was 0.6328 for drugs (137 contraindicated pairs) and 0.5937 for nutrients (92), where 0.5 is chance.
- **Outcome.**
  The primary ranker did not pass its registered blind test on either track, and no family of rules was confirmed on the CDG literature.
  The stated strength of the version is its evidence layer: 244 list rows for 95 of the 198 genes, and 103 genes with no row.

**What went wrong.**
- **Faults of version 4 that version 5 fixed**, found by the audit of 30 Nov (items 46 to 53 of its defects):
  the metabolic engine did not reproduce (35 pairs of one drug scored differently under every hash seed, and nine set iterations were sorted);
  antagonists were read as activators (262 of 15,697 records);
  ties between drug forms favoured true treatments, because 74% of library rows, and 180 of 187 labelled forms of drugs with several forms, are version 3 forms;
  a Reactome root made trafficking genes metabolic (perampanel for GOSR2, SEC23A and STX5; 23 CDG rows went);
  33 rows borrowed another drug's identifier;
  acetate led for 23 genes;
  carglumic acid for CAD came from a paralog rule;
  and nine hand-written rows became 13 proposals.
  The audit's estimate that removing the tie-break would cut top-10 hits (from 7 to 5 and from 20 to 18) was not confirmed: only the reciprocal rank fell.
  Two stereo-layer rules were measured and not used, and a first identifier fix lost a true pair (lucerastat for GLA).
- **The evidence rows were read three times, and each reading found rows that their records did not bear out.**
  The first reading was by model graders, after the freeze: pass 1 wrote 717 row lines, 716 passed, 1 was demoted and none dropped, and the merge turned 38 unsupported rows into mentions.
  The second reading (1 Dec, 08:19 to 10:07) concerned group 1 and the tried-or-avoid table.
  It found the phase 3 aceneuramic acid trial missing from the harvest, which had been capped at 100 PubMed records per form, and moved that pair from group 1 to tried-or-avoid.
  It added 4 curated rows citing 3 trials and 40 one-fact sentences with checked quotes, set aside 4 PIGT rows whose records describe a different disease (paroxysmal nocturnal hemoglobinuria), withdrew a wrong donor avoid row (N-acetylglucosamine for GNPNAT1) and hid a supply lead for sialuria.
  The third reading (10:52 to 11:12) concerned groups 2, 3 and 4: of 114 group 2 rows, 24 of 79 compound, diet and biologic rows were wrong or misleading; of 96 symptom rows, 26 had a real problem; and of 22 predicted rows, 5 were wrong, 10 misleading or weak, 2 defensible and 5 sound.
  29 findings set aside 26 evidence rows in all (the 4 of the second reading included), removed 17 group 2 rows and 7 symptom rows, and added 38 sentences (22 for symptoms, 13 for group 2 and 3 for group 3, with every quote found by script); 10 group 2 rows now say that a clinical outcome came from an animal model.
  The owner then withdrew six predicted rows (among them haloprogin for GALE and iodide for SLC26A2), which left the lists at 244 rows, 75 sentences and 103 genes with no row (99 before this reading); other doubted leads stay with a warning.
- **Graded levels were never edited**, even where a grade looks too high: D-galactose for PMM2 stays at E5 although the trial was open-label with 9 patients and no overall improvement, and a sentence carries the correction.
  Readers saw abstracts and registry entries only.
- **Reversals and process faults.**
  A freeze test could never fail, because a mixed-case needle was compared with a lower-cased path.
  The runner marked Block C "registered test passed: True", the explorer's contract check refused the table, and the mapping was corrected, not the check.
  On 1 Dec the known-answer check failed on the graded evidence: mannose for MPI-CDG, with over 20 patient reports, was removed by two harm records, and the owner approved a rule that a stronger benefit keeps its group.
  A numbers-and-wording audit re-derived about 35 headline numbers and found 3 wrong (for example 359 of 361 cited records pass, where the table says 345 of 346) and 6 statements wrong in meaning, and they were fixed.
- **The gene universe was never reconciled inside version 5**: the protocol says the scored universe adds the symbols that the version 4 filter dropped (C18orf32, SMN1), yet all three engines read the 20,012-gene file, the predictions table has no row for C18orf32, and its gene summary says "no lead meets the bar yet".
  No defects list or method document of version 5 mentions it, and version 6 later corrected it.

**What was decided, and why.**
- **The unit is a gene plus a disease form**, because evidence does not transfer between forms; 54 of 209 forms have unresolved inheritance.
- **Evidence above prediction**, because version 4 put zinc above mannose for MPI, selenium above galactose for PGM1 and uridine tenth for CAD.
- **No fitted weight**, so that each row can quote the track record of its rule; a rival ranker must win by one standard error and keep a safety AUC of 0.65.
- **Freeze before any contact with DDIEM**, test the builder on a synthetic file, run it once with no top-up, and where the builder had a choice take the reading that gives fewer labels.
- **Display rules, not model changes**: generic metabolites (a cut fixed before Block D), hormones and gain-of-function supply leads are hidden; the finding that only generic metabolites hit on Block D was reported and the rule left alone.
- **Confine post-freeze edits** to the table builder, the evidence and the safety files (and one other file once, with the owner's approval), each logged with what it cannot affect, under a hash test.
- **Caution by default**: a missing label counts as caution, the grade never reorders groups 1 and 2, and no model writes a safety sentence.
- **A narrow avoid rule**: only harm, futility in a controlled trial or a documented mechanistic reason move a pair to tried-or-avoid, and conflicting evidence is its own state.

**What it handed on.**
Version 6 said that it unites the breadth of version 4 with the literature, the safety grades and the tried-or-avoid table of version 5.
It took the lists of version 5 as its top evidence tier, grew the 39 avoid pairs to 68 rows with 29 new self-sabotage pairs, graded safety with the code of version 5 and read its gene table.
It raised the genes with any row from 95 to 178 and the genes with computed predictions from 8 to 175, and restored breadth "instead of hiding all computational rules with historical precision below 5%", with transferase donor loading and exploratory transcriptional leads.
It dropped the one-list-per-form layout, the 1-in-20 bar as a filter and any blind block, and said so: "No Fresh Unblinded Benchmark Block Exists in Version 6".
It corrected engine code that version 5 had copied and "not audited again" (the homology dumps of the metabolic model, precursor starvation, STRING co-annotation such as carglumic acid for CAD, which version 5 had left in), the clipped grid and the cut at 120 items of the stacker, and the gene universe.
Version 5 was made the latest public page on 1 Dec at 08:22; its README says that it was deprecated and archived on 2 Dec, an edit that entered git only on 7 Dec.

**Loose ends in the record.**
- Popularity beat the model: every model with a popularity term ranked the covered pairs better than P1 on both tracks, and each track's signal for P1 came from a single engine; the documents explain the first and do not comment on the second.
- Block C gave "validated on the secondary endpoint" while Block D gave "not validated".
- Counts differ between documents: the third reading found 22 predicted rows in the defects list and 21 in a commit (the 15 that remain, plus 6 withdrawn); the sentences of the second and third readings add up (40, 39 after one left, 77 after 38 were added, 75 after two more left) only through the text of the commits, while the log says "grew from 40 to 77" and the defects list "38 written, three left"; and the one cited record that version 6 says did not resolve (PMID 43010644) is marked "checked" in version 5's source table, which flags another (PMID 39446915), so which is right is not settled.
- How long version 5 was the live page is not recorded, because version 6's pages entered git only on 7 Dec.
- Version 6 blames the symbol bug for version 4's coverage of 43 of 44 on Block C, but version 5 covered 44 of 44 with the same 20,012-gene list.

**Where the evidence is** (all at commit `05c2acf`):
`05c2acf:repurposing_v5/README.md` (headline counts), `05c2acf:repurposing_v5/benchmark/PROTOCOL_V5.md` (the decisions and the eight amendments), `05c2acf:repurposing_v5/benchmark/PROTOCOL_FROZEN_V5.json` (the freeze record), `05c2acf:repurposing_v5/benchmark/POST_FREEZE_LOG_V5.md` (15 entries), `05c2acf:repurposing_v5/benchmark/results/model_scorecard_blocks_C_D_v5.csv` (22 scored rows), `05c2acf:repurposing_v5/KNOWN_DEFECTS.md` (46 items), `05c2acf:repurposing_v5/CHANGES_FROM_V4.md` (what the audit found) and `05c2acf:repurposing_v5/methods/ENGINE_CHANGES_V5.md` (each engine fix with numbers).

## Version 6 (dated 2 Dec, in git from 7 Dec): breadth restored, and a freeze that could not be checked

**The question.**
Version 5 had hidden every computational rule whose record was below 1 in 20, and 103 of the 198 genes were left with no row.
Version 6 asked for a list of approved human drugs (Track A) and a list of clean, supplementable nutrients (Track B) for each of the 198 genes and 209 disease forms, joining the breadth of version 4 to the verified literature, the safety grades S1 to S4 and the tried-or-avoid table of version 5, after repairing bugs in every engine.
It restored breadth "instead of hiding all computational rules with historical precision below 5%", and it kept the weakest leads in a tier of their own.
Every document gives 2 Dec as its release date, but git first holds it on 7 Dec at 15:38 (`a7fa1ca`), whose message says that it "was built and verified outside version control".
When the build began is therefore not recorded.
The commit of its CI job followed two minutes later (`7e557bf`, 15:40).

**Who did the work.**
All 111 commits up to the start of version 8 carry one author name, and `AGENTS.md` says that a human is always the primary author and that agents assist.
Which parts an AI wrote is not recorded; the deck says that the literature levels were read by "model graders".

**What was built.**
- **Libraries.**
  The documents give Track A 4,398 rows (3,522 groups) and Track B 356 rows (232 groups); the files disagree (see the loose ends).
- **Five repaired engines.**
  A metabolic engine (substrate reduction M1, branch shunt M2, product or cofactor supply M3); a target and chaperone engine; a suppressor engine; a paralog and transcription engine (own gene TX1, compensating isoenzyme TX2); and a nutrient engine (organic cofactors, flux bypass, metals and 40 donor-loading candidates across 38 genes).
- **A ranker** that is layer-split and sign-constrained (an ordinal RankNet), with 8-fold cross-validation grouped by disease family and a popularity prior bounded at 0.8.
  The drug model trained on 155 genes in 84 families and gave popularity its largest weight, 0.459.
- **The tables.**
  1,611 rows (1,376 for drugs and 235 for nutrients); 178 of the 198 genes have a row and 20 have none; 144 genes have a drug row, 123 a nutrient row and 91 checked CDG evidence (344 of 345 records checked).
  Of the 1,376 drug rows, 1,281 (93.1%) are Tier C, the exploratory leads from cell lines and paralogs.
  The safety grades are S1 for 3 rows, S2 for 188 and S3 for 1,420, and none S4, because S4 marks an excluded class.
  The tried-or-avoid table has 68 rows over 32 genes: 39 pairs from the literature or the diet, and 29 "self-sabotage" pairs kept in quarantine.
- **The package and its pages.**
  115 tracked files, 19 Python files (7,475 lines) and 22 test functions in 4 files; an offline explorer and a 26-slide deck, and the landing and progression pages that `site_v6/` kept whole (37 tracked files, removed from the working tree on 10 Dec).

**How it was tested, and what came out.**
Four lists of answers were used, all for genetic diseases other than CDG: the development list (in sample), Block B (spent in version 3), Block C (opened in version 4, 29 Nov) and Block D (opened in version 5, 30 Nov).
The scorer is that of version 4, with 10,000 draws and seed 20261201; 52 files were hashed first and the one-shot scorer wrote 44 evaluations.
Numbers are true treatments in the first ten places, over the pairs that a model covered:

| List | Combined drug ranker | Drug ranker with no popularity | Combined nutrient ranker | Nutrient ranker with no popularity |
| --- | --- | --- | --- | --- |
| Block B | 27 of 99, validated | 23 of 99, partly validated | 40 of 90, validated | 34 of 90, partly validated |
| Block C | 0 of 44, partly validated | 8 of 44, partly validated | no pair covered, inconclusive | no pair covered, inconclusive |
| Block D | 1 of 21, not validated | 2 of 21, not validated | 2 of 16, inconclusive | 0 of 16, inconclusive |

- **Across all 44 evaluations** the verdicts were 2 validated, 1 validated on the secondary endpoint, 10 partly validated, 21 not validated and 10 inconclusive.
- **The engines alone** on Block B found true treatments as follows: metabolic 20 of 99, target 7, suppressor 0, paralog 0; for nutrients organic cofactors 29 of 90, flux bypass 6 of 77 and metals 0.
  On Block C the target and chaperone engine alone found 8 of 44 and was "validated on the secondary endpoint".
- **Against popularity**, the combined drug model's mean position on Block B was 0.135 against 0.175 for a popularity list (p 0.018); on Block D its edge had p 0.297.
- **Which layer worked.**
  On the development list and Block B, direct supply (M3) hit 20.9% to 24.3%, against 1.7% to 3.2% for upstream inhibition (M1).
  The paralog and transcription engine found 8 of 5,745 pairs (0.14%) and had no hit in the first ten on B, C or D.
- **What the bug fixes did.**
  They cut the CDG rows of the metabolic engine from 290 (version 4) to 62, and those of the target and suppressor engines to 0.
- **The authors' conclusion** was that Blocks C and D had already been opened, so the numbers measure "regression stability and bug-fix impact rather than prospective blind validation", and that Block D is too small to say more.
  Version 6 states plainly: "No Fresh Unblinded Benchmark Block Exists in Version 6".

**What went wrong.**
- **The freeze could not be checked.**
  The build was outside git and the freeze record has no time and no commit, which version 7's protocol says left no way to tell afterwards whether the thing scored was the thing frozen.
  Hashing the files at the head of the history shows that all 52 files of the freeze match their recorded hashes today.
- **Nine in ten drug rows came from a method with no measured skill** (1,281 of 1,376), two of the five methods proposed nothing for any CDG gene, and 20 genes had no row.
- **Fixes removed where they should have lowered**: from the drug track, mannose for MPI and galactose for GALE went among 29 structure-matched entries, with all 112 hormone entries and the only suppressor lead.
- **Faults that version 7 found when it rebuilt the parts.**
  The parser of the metabolic model's gene rules kept only rules whose outer operator was "or", so ATP6V0A2, ATP6V1E1 and SLC9A7 lost every backup, and chained yes-or-no filters left 45 of 198 CDG genes with no backup.
  The tables were built under rules for the CDG genes while the benchmark scored a ranking that never decided a page, and in the earlier answer keys 154 of 328 drug-track answers were also counted as nutrient answers.
- **The word "validated" belongs to models with the popularity prior**, whereas the CDG tables use a ranker with no popularity that was fitted after the scoring.
- **The evidence was thin by its nature**: literature levels rest on titles and abstracts, and no expert audited the tables.

**What was decided, and why.**
- **Restore full two-track breadth** and not keep the strict bar of version 5, which had left 103 genes empty.
- **Keep the transcription and paralog leads as an explicit exploratory Tier C** and not discard coverage.
- **Set the gene-agnostic popularity weight to zero** when ranking the CDG genes.
- **Treat Blocks C and D as used and not blind**, and let only `score_v6.py` read them.

**What it handed on.**
On 7 Dec the owner decided that the public site serves only the latest version, so version 6 stopped being served when version 7 was published, and old addresses redirect to the latest version.
Its pages were kept in `site_v6/`, and its package stayed frozen as an archive, until the clean-up of 10 Dec removed both from the working tree.
Version 7 copied none of its 50 inputs from version 6: 23 come from version 5, 22 from version 4, 4 from version 3, and 1 is derived.
Its tried-or-avoid input is the 39-row table of version 5 and not the 68 rows of version 6, and the 29 self-sabotage pairs are not rows in version 7, which has a rule built on 9 hand-written patterns (whether it covers the same pairs is not shown).

**Loose ends in the record.**
- The library sizes disagree three ways: 4,398 and 356 rows in the documents, 4,355 and 1,045 in the benchmark results, and 4,375 and 1,078 rows in the files.
- The deck's results chart leaves out the combined drug ranker's 0 of 44 on Block C and shows the combined nutrient figure of 2 of 16 on Block D, where the figure of the ranker with no popularity is 0 of 16; and the title of the same slide says "strong on Blocks B & C", while both ranker verdicts on C are "partly validated".
- The comparison document says that sugar therapies for MPI, PGM1 and CAD are "Ranked #1 on both literature AND bug-fixed channel-split ranker (without hand-coded boosts)", but a test of version 7 says that the evidence overlay put mannose first, so it is not settled whether the ranker alone did.
- The grades S1 to S4 are advertised, and no published row has S4.

**Where the evidence is** (all at commit `05c2acf`; the folder was removed from the working tree on 10 Dec):
`05c2acf:repurposing_v6/KNOWN_DEFECTS.md` (the open limits and the change of 7 Dec), `05c2acf:repurposing_v6/CHANGES_FROM_V4_AND_V5.md` (a side-by-side comparison), `05c2acf:repurposing_v6/methods/ENGINE_CHANGES_V6.md` (each fix with counts before and after), `05c2acf:repurposing_v6/benchmark/PROTOCOL_V6.md` (the roles of the blocks and the scorer), `05c2acf:repurposing_v6/benchmark/results/v6_benchmark_scorecard.csv` (the 44 verdict rows), `05c2acf:repurposing_v6/atlas_v6/site_facts_v6.json` (every published count) and `05c2acf:site_v6/served/CDG_progression.html` (how the work changed from version 3 to version 6).

## Version 7 (7 Dec): grade instead of drop, one path for every lead, and a registered test that did not pass

**The question.**
Version 7 was started to fix three problems of version 6: its methods deleted candidates instead of grading them, nothing that was published had been tested, and the package read files outside itself.
The whole of it happened on one day.
The first commit is at 16:23 (`b1ba2d4`), the protocol and benchmark were committed at 17:21 (`a4d1adc`), the freeze was taken at 22:21:57 UTC (17:21:57 local) and the marker of the one score was written 12 seconds later, 58 minutes and 36 seconds after the first commit.
The score, the tables and the pages were committed at 17:37 (`8357cc3`), and the version was published at 17:56 (`f13b0e1`), with the site serving the latest version only.
The portal and slide format followed at 19:18 to 19:25, a correction of the counting of every lead at 21:46 (`eea1d55`), a hygiene exemption at 21:57 (`4811ca3`), and version 8 began at 22:14 (`573e7c5`).

**Who did the work.**
As for version 6: one author name on every commit, and the defects file credits "the owner of the repository" with the change of presentation on 7 Dec.

**What was built.**
- **One path for every lead.**
  `nominate(gene)` returns every lead with its method, grade and reason; the tables are built from it and the benchmark scores it, so a figure on a page and a figure in the scorecard describe the same thing.
- **Five methods**, in an engines folder of 725 lines: supply (S1 to S4), bypass (B1 and B2), donor (D1 and D2), borrowed (R1 to R3) and transcription (T1 to T4).
  Borrowed is the only method that reads the answer lists, and it always leaves out the gene's own disease group.
  Backups are graded P1 to P3 and not filtered, and the gene rules of the metabolic model are read as a sum of products.
- **One identity for a candidate**, the item key, which methods and answer keys both use, and anything edible belongs to the nutrient track only.
- **One register of 19 rules**: 11 remove a lead, 6 lower it and 2 mark it, and 8 of them were written after seeing a known answer.
  On the CDG genes the register removed 507 leads.
- **A package that reads nothing outside its folder.**
  Its 50 inputs (49 copied and 1 derived) were taken at commit `7e557bf`, each recorded with its origin and the hash of the copy and of the original, and a test forbids any code that names a folder outside the package.
- **Size.**
  37 Python files (6,248 lines) and 9 test files with 97 test functions.
- **Outputs.**
  For the CDG genes the two lead tables hold 9,546 leads (8,828 for drugs, 718 for nutrients), with 1,169 rows shown first, 190 genes with something and 8 with nothing; they add 55 published CDG records and a safeguard table of 55 rows over 27 genes.
  Public output is four pages and seven tables, and a deck.
- **The freeze record** names 33 files and carries the time, the commit and a flag that nothing was uncommitted.

**How it was tested, and what came out.**
- **Four answer lists in one shape**: the development list (used to build the methods), B (which judged earlier fixes), C (opened in version 4) and D (opened in version 5).
  None holds a CDG gene, and all had been opened before the design, so every figure is an upper limit and none is blind.
  They hold 1,209 answers (804, 312, 57 and 36) for 140 drug genes in 101 disease groups and 183 nutrient genes in 107 groups.
- **Four measures**: coverage, a known treatment in the first ten, precision stated as "at least", and harmful pairs shown.
- **The registered test** asks whether all the methods together beat the list of treatments that other diseases use, with a one-sided sign flip over disease groups (10,000 draws, seed 20261207) and a threshold of p below 0.025.
  The protocol says that the list of common treatments is the standard, because "beating it is the test; beating chance is not".
  The test did not pass:
  - on drugs, all methods together put a known treatment in the first ten for 35 of 140 genes and the common list for 37 of 140; the group-weighted shares are 0.27587 and 0.27885, a difference of -0.00297, with p 0.58884;
  - on nutrients, 92 of 183 against 89 of 183, shares 0.56204 and 0.50427, a difference of +0.05776, with p 0.23418.
- **Method by method**, as genes with a known treatment in the first ten (drugs, then nutrients): borrowed 38 of 140 and 63 of 183, supply 0 (it spoke for 1 gene) and 47, bypass 0 and 9, transcription 1 and 2, donor 0 and 0.
  Per lead, the methods together had 56 known treatments among 1,052 drug leads against 54 of 1,400 for the common list (nutrients 135 of 1,268 against 131 of 1,830).
  They put 0 of 142 harmful drug pairs and 15 of 140 harmful nutrient pairs in the first ten, against 4 and 34 for the common list.
  On answers particular to one disease, the methods found 1 of 71 drug genes and 9 of 40 nutrient genes, and the common list scores 0 there by construction.
- **The authors' conclusion**: neither track shows a clear difference, and knowing which treatments are common is about as good as everything that the methods do.
  Three methods (supply, bypass, borrowed) have a track record, transcription a weak one, and donor none, because its table covers only CDG genes.
- **The published rates were then corrected.**
  The first rate of each kind of lead had counted at most five leads from any one disease, with the hits kept first, which flattered the kinds that show many leads.
  Counting every lead, transcription T2 went from 7 of 433 (1 in 62) to 7 of 3,437 (1 in 491), transcription T3 from 4 of 246 (1 in 62) to 4 of 8,084 (1 in 2,021), bypass B1 from 9 of 36 (1 in 4) to 9 of 63 (1 in 7), and borrowed R2 from 108 of 300 (1 in 3) to 119 of 579 (1 in 5).
  T2 found 7 known treatments where chance gives about 2.4, and T3 found 4 where chance gives about 5.4.
  A recount reproduces every published count exactly for all 13 kinds of lead, and the registered test, the first-ten counts and every track-record label were unaffected.

**What went wrong.**
- **The cap of five leads** (the code is `sorted(outcomes, reverse=True)[:MOST_FROM_ONE_GROUP]`, with the cap at 5) was found on 7 Dec after the score, and the scorer stays unchanged, because a second score is forbidden.
- **The order of the leads**: the protocol says that leads are ordered by the low end of each kind's range, but the score used the order that a reader sees, and the defects file calls this the one place where the package did not do what its protocol said.
- **The weakest method still made the bulk**: transcription made 8,959 of the 9,561 leads shown for the CDG genes in the ranking summary, both tracks together (about 94%), after the README had named "93 of every 100" drug rows from the weakest method as the first problem to fix.
- **Methods that were left out.**
  Two ideas (target matching and interaction) were dropped as nearly blind to CDG, and a third, lowering an upstream supply, was left out in the rebuild, which version 8 calls "a mistake and not a finding".
- **A committed file holds the path of a machine**, could not be corrected without a new score, and was exempted in `.hygieneignore`.
- **A typed claim was wrong**: three quarters of drug answers were said to be shared across diseases, but the key gives 59% (153 of 259) for drugs and 88% (310 of 352) for nutrients.
- **Two faults found on 8 Dec stayed in the score.**
  A Block D row with the word "and" in the gene cell was counted as a gene, so the nutrient track tested 183 genes; and 18 drug items were matched to the wrong nutrient, which put 19 nutrient answers on one item that is tied for most used.
  For the matching fault, nothing was measured of how the registered nutrient test would have come out without it.

**What was decided, and why.**
- **Grade rather than drop**: a candidate is removed only for harm, a known artefact, or because nobody can obtain it.
- **Test the function that is shown.**
- **Compare with the common-treatments list and not with chance.**
- **Average within a disease group first and resample whole groups**, because two genes of one disorder are not independent facts.
- **Freeze with a time, a commit and a clean-tree flag, and refuse a second freeze or a second score**, because a benchmark that can be scored again measures the person running it.
- **Leave out the target-matching and interaction methods**, because one gene has an approved drug with a recorded mechanism, two have measured binding, none has a complex partner with an eligible activator, and a method added after the freeze has no score.
- **Keep the weak transcription method visible** with its grade and record, not hidden.
- **Record defects beside the frozen text and do not edit it**, and do not add an unopened list, which the defects file says was "considered for this release and not done".
- **Serve only the latest version** on the public site (the owner's decision of 7 Dec).

**What it handed on.**
Version 8 began 27 minutes and 44 seconds after the commit that corrected the cap, as a new package carrying the five methods unchanged, so that version 7 stays as published, with its defects on record.
Version 7 itself listed the order of the leads, the count of every lead, an independent recount, the path of the work folder and the missing methods as work for the next release, and version 8 took each of them.
Version 8 was published as the site, and version 7 archived, on 9 Dec at 00:30 (`aed06b2`); the pages of version 7 stay in `repurposing_v7/public/`.
Version 7 is the one earlier version that stays in the working tree, because the inputs of version 8 were copied from its inputs.

**Loose ends in the record.**
- Version 7 was built to repair version 6, yet none of its 50 inputs comes from version 6, so no table, engine output or ranker score of version 6 is an input.
- The ranking summary counts 9,561 leads for the CDG genes and the facts file 9,546, and the 1,169 rows that the facts file says are shown first are 55 above the sum of its counts by method (1,114); the reasons are not stated.
- The registered gap is group-weighted, so 35 against 37 genes is -0.003 and 92 against 89 is +0.058, and the benchmark page's "about 39" and "about 92" for the common list equal the weighted share times the number of genes.
- All methods together (35 of 140) trail borrowed alone (38 of 140) on drugs, and the cause is not explained.
- The docstring of the borrowed method says that the common list gets a hit "for 37 of every 100 genes", where the result is 37 of 140.
- A rule that lowers a supply for a gene that builds, quoted as "9 of 297" and "0 of 109" on the answer keys, can never fire in version 7, because no method sets its flag.
- The defects file counts 352 nutrient answers in one section and 351 in the note of 8 Dec.
- The published `release.json` still says "in preparation", by design, because the freeze names the file.

**Where the evidence is** (in the working tree, because version 7 stays):
`repurposing_v7/PROTOCOL.md` (written and frozen before the score), `repurposing_v7/KNOWN_DEFECTS.md` (12 numbered defects and the dated sections), `repurposing_v7/RESULTS.md` (generated, with the table of corrections), `repurposing_v7/outputs/benchmark/results.json` (every benchmark number), `repurposing_v7/inputs/INPUTS_MANIFEST.json` (the origin and hash of every input), `repurposing_v7/outputs/benchmark/PROTOCOL_FROZEN.json` (the time, the commit and the 33 hashes) and `repurposing_v7/rp7/benchmark/score.py` (the scorer, with the capped line).

## Version 8 (7 to 9 Dec): count every lead, and open the answer list only after the methods are frozen

**The question.**
Version 7's registered test had not passed on either track, and its rate for each kind of lead came from a count that kept at most five leads from any one disease, with the best ones first, which flattered the kinds that show many leads.
Version 8 was started on the same evening, with four stated aims: count every lead, ask two questions of every method, open a new answer list only after the methods are frozen, and read nothing outside its own folder.
It was built in 51 commits, by one author and with no co-author line, from Monday 7 Dec 22:14 (`573e7c5`) to Wednesday 9 Dec 21:11 (`05c2acf`); the three days hold 4, 34 and 13 commits.

**What was built.**
Thirteen methods run through one path, `nominate(gene)`, which returns every lead with its method, grade and reason; the public tables are built from it and the benchmark scores it.
Five methods are carried from version 7 unchanged, and eight were added.
Four of the eight are restored from earlier versions: acting on the gene's own protein (the method with the best record of version 6), acting on a protein linked to it, acting on a protein a few steps away (the first method of the whole work), and blocking a step before the broken one, which version 7 had left out by mistake.
Four are new: look-alikes of the natural substrate, rescue found in a model organism, the scores of a public drug-matching model, and alike clinical features.
The five carried methods write version 7's files byte for byte, but only with version 7's drug-to-nutrient matching put back, because version 8 corrected that matching.

| Method, in the words of the pages | Origin | CDG genes it speaks for | On approved medicines, in the most trusted list that has enough leads |
| --- | --- | --- | --- |
| Give back what the broken step made | carried | 142 of 198 | first look: 1 lead, too few |
| Feed a route around the block | carried | 10 | no lead for a test gene |
| Raise the sugar donor | carried | 27 | cannot be tested: its table covers only the 198 CDG genes |
| Borrow from a gene next door | carried | 95 | seen-before lists: 20 of 102, flagged as copying an earlier list's answers |
| Raise the gene itself in cells | carried | 146 | first look: 3 of 2,017, 1.2 times chance (0.0 to 3.2), not distinguishable |
| Act on the gene's own protein | restored | 0 | first look: 12 of 45, 165 times chance, from only 8 disease groups |
| Act on a protein linked to the gene's protein | restored | 0 | development list: 0 of 53, too few |
| Act on a protein a few steps away | restored | 3 | first look: 2 of 153, not distinguishable |
| Use a look-alike of the natural substrate | new | 108 | seen-before lists: 1 of 189, not distinguishable |
| Copy a rescue found in a model organism | new | 12 | seen-before lists: 3 of 37, too few |
| Use the scores of a public drug-matching model | new as a method | 183 | first look: 17 of 901, 22 times chance (7.0 to 35), better; flagged |
| Block a step before the broken one | restored | 15 | seen-before lists: 6 of 73, better (an upper limit) |
| Borrow from genes with alike clinical features | new | 184 | first look: 3 of 176, not distinguishable |

- **Sizes.**
  Every one of the 198 genes has at least one lead.
  15,778 leads are in the public tables (13,399 for medicines and 2,379 for nutrients; 4,008 in the main list and 11,770 exploratory), and a rule removed 1,073 candidates.
  The method that raises the gene itself in cells makes 8,866 of them; the two methods that act on a protein make none for any CDG gene.
- **A register of rules**, 19 in all (11 remove a lead, 6 lower it, 2 mark it), of which 8 were written after seeing a known answer, so that a method is not credited for what they produce.
- **Inputs.**
  68 files, 50 copied from version 7 and 18 fetched once by scripts that record the address, the release and the day of each file; nothing is fetched while the package runs.
- **Code and tests.**
  13 stages, three of which run once and refuse a second run; a freeze of 60 files; about 1,220 test functions in 41 files.
- **Outputs.**
  Twelve published tables in 16 files, and four pages: a start page, a report, a gene browser and a deck of slides.
- **A decision about a model.**
  TxGNN, the graph model of the first program, was not brought back.
  Both download links of its authors answered on 8 Dec with a sign-in page, the repository has no release, and an open issue reports a mean average precision of 0.032 where 0.437 was published; the project's own full fit of the model had ranked known indications of held-out diseases no better than a random order (average precision 0.0015 against 0.0018 for chance).
  A method without a base rate has no place in a release whose point is that every method has one, and the decision is recorded so that anyone who can supply a trained model of stated origin can reverse it.

**How it was tested.**
- **Five answer lists, all of other genetic diseases, and none holds a CDG gene.**
  The development list, on which the methods were built (811 answers); Blocks B, C and D, which earlier versions had opened (404 answers); and the first look, built after the freeze (144 answers: 123 known medicines and 21 known nutrients).
  Only the first look can be called blind, and only on a track with at least 30 genes in 20 disease groups.
  Every older list was made by AI assistants and scripts under written rules, and no clinician has read them.
- **The first look** was built once, after the freeze, by a script from rules that the freeze fixed: approval by the FDA, EMA or PMDA; the DrugCentral and MeDIC tables of which medicine treats which disease, joined to genes by Orphanet and MONDO identifiers and never by name; fifteen symptom-treating drug classes excluded; and any gene that a CDG catalogue or an earlier list names, or that shares a complex with one, dropped with its whole disease record.
- **Two questions for every method, and neither is a gate.**
  The first asks whether the share of its leads that are known treatments is above chance, with the range found by resampling whole disease groups (10,000 draws, seed 20261208), and "too few to tell" under 20 leads or 8 groups.
  The second asks whether the method adds to the common list, the treatments that most other disease groups use: the method's best three leads are put in place of the last three of that list's first ten, and the smallest gap that the data could have shown (80% power) is printed beside every comparison.
- **The order was fixed in the protocol**: build the methods against the development list, commit the protocol, freeze, build the first look, score once.
  The freeze record hashes 60 files (44 modules, the protocol, the manifest of the inputs, `release.json` and `run.py`, among others) and was taken at commit `c413d32` on Python 3.12.14, with nothing uncommitted.
  The code that only shows results is not in the freeze.
  The scoring stage refuses to run if anything frozen has changed, and the marker it writes makes a second score "a different benchmark".
- **An independent recount**, which imports nothing from the package, agreed with 12,922 of 12,928 figures at its first run; the six differences were one counting rule for what the first look's two sources draw on, and after it all 12,928 agreed.
  A third mode later held all 196,268 figures that the pages show to the score.

**What came out.**
All methods together, approved medicines and nutrients:

| List | What it is | Medicines | Nutrients |
| --- | --- | --- | --- |
| First look | built after the freeze | 30 of 3,301 leads (0.91%), 7.9 times chance (4.2 to 14), blind | 11 of 190, 40 times chance (22 to 66), too small to call blind |
| Seen-before lists | opened in earlier versions, so upper limits | 66 of 8,458, 13 times (7.7 to 21) | 66 of 1,484, 25 times (17 to 36) |
| Development list | the methods were built on it, so upper limits | 112 of 9,564, 18 times (12 to 28) | 163 of 3,141, 29 times (23 to 36) |

- **Better than guessing, and still a low rate**: about 1 lead in 110 on the first look, over 25 disease groups.
- **No clear gain over the common list.**
  On the first look, 5 genes gained a known treatment and 1 lost one, of 34, a net change of +11.8 points that the counts allow to be anywhere from -3.7 to +31.7, and a test on this many genes could only have seen a gap of about 27 points, so it neither shows a gain nor rules one out.
  On the lists that had been opened the gains were +19.7 and +13.1 points on the seen-before lists and +9.3 and +4.2 on the development list, one for each track, but those figures are upper limits.
- **The methods differ more than the headline.**
  Of the 12 that can be tested on the first look, 2 were better than guessing (acting on the gene's own protein, and the public drug-matching model), 3 could not be told from guessing and 7 had too few leads.
  The highest figure, 12 of 45, belongs to a method that made no lead for any of the 198 CDG genes, so it says nothing about CDG.
- **The drug-matching model may have been given some of its answers.**
  Its inputs include assessment reports of the European Medicines Agency, and 123 of the 123 known medicines of the first look (100%) were taken from them or from sources that draw on them.
- **On the published records of CDG genes**, which are checked but not blind because some rules were written after reading them, the methods' first ten leads held the published medicine for 0 of 12 genes, and a common-treatment list did for 5.
- **The authors' own conclusion** is that the methods were better than guessing, at a low rate, and that the test is too small to show or rule out a gain over the common list; nothing measured is about CDG, and nothing says that a lead for a CDG gene will work.

**What went wrong.**
- **The floor of the blind list was set after its size was known.**
  The plan proposed that a track needs 60 genes in 40 groups to be called blind; the rehearsal showed 34 genes in 25 groups for medicines and 15 in 11 for nutrients; and the owner set the floor at 30 in 20 on 8 Dec.
  Medicines pass and nutrients do not, and at 60 in 40 nothing could have been called blind.
  The protocol and the known defects say so.
- **One rehearsal printout went beyond counts.**
  It listed how many answers came from each record of a source, naming drugs and diseases by source number.
  None was looked up, no gene, drug or disease name was shown, nothing was chosen because of it, and the rules were already committed, but the slip is disclosed in the protocol, and it led to the rule that no rehearsal prints a row value.
- **The standard was written after version 7's result.**
  The owner judged that the registered test of version 7 was too strict, because an answer key records what has been tried, so a list of common treatments does well and a new idea has little chance; the new standard was registered before the score and is not a prediction of better results.
- **Faults of version 7 that version 8 recorded or corrected**:
  the registered test failed (drugs 35 of 140 genes against 37 of 140, nutrients 92 of 183 against 89 of 183, p 0.59 and 0.23);
  the score used an order that the protocol did not describe, and a lead with a better record could sit below one with a worse record, so the order is now fixed in a file that the freeze names;
  a frozen file held the path of a machine, so writers now refuse to write one;
  a row of Block D with "and" in the gene column was counted as a gene (version 7 tested 183 nutrient genes, version 8 leaves it out and tests 24);
  matching a drug to a nutrient took the last item that shared a name, so ten sodium salts became one nutrient (18 drug items change and 19 of 351 nutrient answers become drug answers);
  and the target and suppressor methods were left out as "nearly blind to CDG" and the upstream method by mistake.
- **Faults caught before the score**, by the 13 review commits that came before it (five more follow it) and by the recount:
  target matching counted genes whose only drugs push the wrong way, reaching more than a thousand genes it had nothing for;
  the register read two methods' sentences as one and removed the donor lead for galactose in B4GALT1 through a lactose rule;
  the rescue method offered the drug that works against a finding for 20 of 2,024 offers;
  the public drug-matching model compared drug and nutrient keys wrongly for 41 of 149 items;
  a script wrote "cannot be had" for a model from places that had not answered;
  the freeze could have let the builder of the first look be written after it and never hashed;
  and 2,045 of 9,979 Orphadata references lacked the leading zeros of MONDO and matched nothing.
  A mutation check of the builder of the first look (145 mutations, 33 surviving the first run) was part of the same practice.
- **Faults after the score**:
  the gene C18orf32 could not be opened from the start page, and a stale search hid the gene that an address named;
  99 of 141 published CDG records and 53 of 88 symptom reports were in no table until a review;
  and continuous integration failed twice on a fresh checkout on 9 Dec while passing on the author's disk (a freeze test that needed an environment folder, and three untracked archive files that the tests read).
- **Defects of the release, none of the result**:
  the old address of the medicines table opens the start page with a success status, because the table is now in two parts;
  `release.json` still says "in preparation" with version 7's date and cannot change, because the freeze names it (the served copy carries the real dates);
  1,036 of 3,120 knowledge-graph links through a protein read the wrong way round, and 15 of 502 through a clinical feature are reversed, found on 10 Dec (UTC) and not fixed, because that needs the 2.8 GB graph;
  and a trail on a lead says where a sentence comes from, not that it is true.
- **Limits of the design**: an answer list holds only what somebody wrote down, the first look is mostly not metabolic so even its blind figures concern diseases unlike CDG, nobody outside the project reviewed the lists, and nothing was tested at a bench.

**What was decided, and why.**
- **No popularity gate.**
  The common list is context for the second question and "not a bar a method has to clear"; a method that answers neither question well is still shown.
- **Restore exploratory methods when a base rate can be shown**, and leave out those that cannot (TxGNN).
- **Freeze, then build the first look, then score once**, and make the three stages refuse a second run and refuse to run inside a test; `run.py all` never runs them.
- **Set the floor at 30 genes in 20 groups** (above), with the slip disclosed rather than hidden.
- **Document every deviation from version 7** instead of making it silently: the Block D row and the drug-to-nutrient matching were each an owner's decision of 8 Dec, said in the protocol and in version 7's defects file.
- **Stand alone**: inputs are copied or fetched once by scripts and recorded with hash, address, release and day.
- **Hold out the disease group of a method that reads the answer lists**, and switch off the overlay, so that it cannot read its own answer.
- **Flag a leak by what a source draws on, not only by its name**, so that every figure that may be partly what its method was given is marked.
- **Label the published CDG records as checked but not blind.**
- **Say where the sources of a lead lie**: the HPO acknowledgement, release and citation sit on the method card and the sources slide rather than in every footer.
- **Verify in three ways**: reviews after each build, mutation checks, and the independent recount.

**What it handed on.**
Version 8 is the latest version and the one the site serves.
Its package is self-contained, its benchmark was frozen and scored once, and the stages that did it refuse a second run.
`repurposing_v8/RESULTS.md`, `TABLES.md`, `INPUTS.md` and `RULES.md` are generated from the facts, the tables, the manifest of the inputs and the register, so no number in them is typed.
It reads nothing from the earlier versions except through the copies in its own inputs, which is why version 7 stays in the working tree.

**Loose ends in the record.**
- The first look holds 161 answers from 42 disease records in the commit of the builder and 144 in the facts file and the pages; the reason is not stated.
- 15,798 leads were nominated and 15,778 published; a rule drops a lead whose item is already a published record, but the 20 are not accounted for one by one.
- The commit that changed the drug-to-nutrient matching says that 19 drug items differ and 130 are unchanged, and the protocol, after a review, says 18 and 131.
- The method that raises the gene itself reaches 140 genes in the universe record and speaks for 146 in the results; why is not stated.
- Version 7's table gives 35 of 140 against 37 of 140 and a difference of -0.3 per 100, where simple counts give -1.4, presumably because the figure is per disease group.
- The tried-or-avoid table has 68 pairs in version 6 and 55 rows in versions 7 and 8; the drop is not explained.
- `RESULTS.md` says the freeze and the score were on 9 Dec (UTC), and the commit messages say the go-aheads were given on 8 Dec (local time): the freeze record is stamped 2026-12-09T01:11:12Z, which is 20:11 on 8 Dec in the author's time zone, and the score 01:46:03Z, which is 20:46.

**Where the evidence is** (the working tree and the history; these files are in the working tree):
`repurposing_v8/PROTOCOL.md` (the standard, written before the score; sections 0, 7 and 8 matter most), `repurposing_v8/RESULTS.md` (every figure), `repurposing_v8/KNOWN_DEFECTS.md`, `repurposing_v8/outputs/benchmark/PROTOCOL_FROZEN.json` (the freeze, with the marker of the score beside it), `repurposing_v8/outputs/facts/facts.json` (counts per list), `repurposing_v8/rp8/benchmark/block_e.py` (the rules of the first look and its refusals), `repurposing_v8/rp8/engines/__init__.py` (which methods were carried and which added), `scripts/recount_rates.py` (the independent recount), `scripts/v8_txgnn_access.json` (the TxGNN access record) and the messages of the 51 commits, which hold most of the reasons.

## The public pages, version by version

The work was always meant to be read by people who are not data scientists, so the public pages changed with every version, and they are part of the journey.
The pages are a static site: Vercel serves the folder `standalone_reports/`, with no build step (`vercel.json`), and the headers on every page still say "noindex, nofollow", so that search engines do not list them.
Every page says that its leads are hypotheses for a laboratory and never a clinical recommendation, and that the data are for non-commercial research use only.

| Local time | Commit | What a visitor could see after it |
| --- | --- | --- |
| 22 Nov, 11:37 | `960116d` | The first public pages: the atlas and the deck of version 3, five tables and a start page with a ten-minute review path.<br>The headers said "noindex" until the laboratory decided to publish the pages widely. |
| 22 Nov, 12:31 | `39b6567` | The atlas became the "CDG Treatment Hypothesis Atlas", because its old name described only the nutrient leads, and it opened on a "Start here" tab for first-time visitors: what the atlas is in plain words, a finder for the 198 genes, how to read a lead and how the methods were tested.<br>The banner shrank to one line, "hypotheses for the lab, not advice". |
| 29 Nov, 07:03 | `515c855` | The explorer of version 4 and every other page were rewritten in plain English, because the owner asked on 28 Nov that the public pages say all of it that way. |
| 29 Nov, 21:45 | `7b95115` | The landing page, the explorer and the README showed only version 4; the timeline, the comparison of versions 3 and 4, the audit logs and the older pages moved to a separate progression page (`/progression`). |
| 1 Dec, 08:22 | `5cecf3e` | Version 5 became the latest, and the explorer of version 4 was archived with a banner.<br>The pages said in plain English that the blind test was not passed and that no family of rules was confirmed by the CDG literature. |
| 7 Dec, 15:38 and 16:08 | `a7fa1ca`, `ee275ce` | The pages of version 6, which had been built and served outside version control, entered git, and `site_v6/` (removed from the working tree on 10 Dec) kept all 29 of its pages and tables as they were served.<br>The record does not show on which day they replaced the pages of version 5. |
| 7 Dec, 17:56 | `f13b0e1` | Version 7 was published and the site began to serve only the latest version: `standalone_reports/` held 13 files (four pages, seven tables, a robots file and a release stamp), and the 29 files of version 6 were gone from it.<br>Every old file name and every short address was either served again or redirected, with temporary redirects, so that a wrong mapping can still be corrected.<br>Served names no longer carry a version, so that the next release needs no new redirect. |
| 9 Dec, 00:30 | `aed06b2` | Version 8 was published and version 7 archived.<br>The single file of approved-medicine leads that is now written in two parts is redirected. |
| 9 Dec, 21:11 | `05c2acf` | Every lead shows where it comes from, and every page and the covers of the deck say who developed the portal. |

**How a version becomes the site.**
`site/latest.json` names the folder of finished pages that the site publishes, today `repurposing_v8/public`.
`site/publish.py` is the only thing that writes into `standalone_reports/`: it copies that folder in and removes any file that the folder no longer holds, and `python3 -I site/publish.py --check` fails if the two differ.
Moving the site to a new version is one line in `site/latest.json` and one run of the script.
The tests of `site/tests/test_site.py` hold every earlier address to one promise: a link that anybody kept must still lead somewhere.
Those addresses are kept as data in `site/earlier_addresses.json` (27 file names and 10 short addresses), and each of them is checked against `vercel.json`.

**What the site serves today.**
Four pages, a start page, a report (the benchmark), a gene browser and a deck of slides, and 16 table files, and nothing else; the pages are the same, byte for byte, before and after the clean-up of 10 Dec.

**Where the retired pages went.**
- The pages of versions 3 to 6, with their tables, are in the history at commit `05c2acf` under `site_v6/served/`: the atlas of version 3 (`CDG_treatment_hypothesis_atlas.html`), the review deck of version 3 (`CDG_results_review.html`), the explorers of versions 4, 5 and 6, the deck of version 6, the progression page (`CDG_progression.html`) and 20 tables.
  `git show 05c2acf:site_v6/served/CDG_progression.html` prints the page that tells how the work changed from version 3 to version 6.
- The pages of version 7 are in `repurposing_v7/public/`, which stays in the working tree.
- The pages of version 8 are the site itself, in `repurposing_v8/public/`.

## The clean-up of 10 Dec 2026: what was removed, what was kept, and how to get it back

On 10 Dec 2026 the project owner asked for two things: to review and delete any old or bad code, and to put the entire journey of building and experiments into one clear document.
This document is the second.
The first came to three parts.

**The live code was already clean.**
Before anything was changed, the linter reported nothing across the repository, every package manifest matched its files, the hygiene check passed, and the tests passed: 1,789 for version 8 and the live site together, and 125 for version 7.
A scan for functions and constants of version 8 that nothing references found three in files that are not frozen, and they were deleted:
- `record_links` in `rp8/pages/parts.py`, a builder of PubMed and trial links that no page called;
- `PUBLISHED_LEVEL_NOTE` in `rp8/tables/build.py`, whose wording lives in `rp8/docs/build_docs.py`;
- `PIECES` in `rp8/tables/trail_map.py`, whose values the code writes out in place.

Two more unused definitions, `write_lines` in `rp8/io.py` and `SAFETY` in `rp8/paths.py`, sit in files that the freeze of version 8 pins by hash, and so do a few helpers that only the tests call.
They stay, because editing a pinned file would break the check that the scoring ran with exactly the frozen code, and that check matters more than a few unused lines.

**The old code was the archived versions.**
Versions 3, 4, 5 and 6 and `site_v6/` were removed from the working tree.
Together that was 2,507 tracked files, about 250 MB, 405 Python files and 96,586 lines of Python, counted at commit `05c2acf`:

| Folder | Tracked files | Size | Python files | Lines of Python |
| --- | --- | --- | --- | --- |
| `repurposing_v3/` | 1,759 | 163.5 MB | 274 | 44,122 |
| `repurposing_v4/` | 227 | 34.5 MB | 24 | 8,675 |
| `repurposing_v5/` | 369 | 11.2 MB | 86 | 35,988 |
| `repurposing_v6/` | 115 | 25.5 MB | 19 | 7,475 |
| `site_v6/` | 37 | 15.4 MB | 2 | 326 |

Nothing in the working tree reads them: no page, no table and no running stage of version 7 or 8.
The one thing that did was the check of how the inputs of version 7 were copied, which compared each copy with the file it came from in versions 3, 4 and 5, and that check now runs from the history (`ARCHIVES.md` says how).

Version 7 stays, for a different reason: the inputs of version 8 were copied from its inputs, and `scripts/vendor_v8_inputs.py` and the provenance tests of version 8 read its files, so removing it would have retired those checks.
The chain from an input of version 8 back to its public source is still checkable end to end: the copy is checked against version 7 in the working tree, and the 49 files that version 7 had copied from earlier versions still hash, in the history at commit `7e557bf`, to the values that version 7 recorded.

**A rule was changed on purpose.**
Until this day the repository's own rule was that an archive stays frozen and that a change to one is only ever a documented correction (`ARCHIVES.md`).
Removing five archives from the working tree breaks that rule, and it was decided as part of this clean-up, for three reasons.
A copy that nothing reads can drift from the truth without anybody seeing it.
It makes the repository about 250 MB lighter to read, search and test.
And it loses nothing, because every file stays in the history, where `ARCHIVES.md` says how to open it.
The rule that replaces it is that a package is removed whole: its folder, its line in `.gitignore`, its jobs in the workflow of continuous integration and its entry in the manifest tool go together, and this document gets a dated entry.

**What had to change so that nothing broke.**
- **The live site's old addresses.**
  A test used to read the pages of version 6 in `site_v6/served/` and check that every file the earlier site had served still answered.
  That list is now data in `site/earlier_addresses.json` (27 file names and 10 short addresses, such as `/explorer`, `/drugs` and `/v6`), and the test checks each of them against `vercel.json`, so that no link anybody kept can die when a version is removed.
- **Continuous integration.**
  Jobs for the packages `package` (the manifest of version 3), `atlas`, `v4`, `v5`, `v6` and `site_v6` were removed.
  The whole-repository lint that the `atlas` job ran moved into the `v8` job, and the `site` job, which had borrowed the locked environment of version 4 to run its tests, now uses that of version 8.
  The `v7` job no longer asks for the archives, because the files its two provenance checks need are not in the working tree, and without the request those two checks skip and say so.
- **The settings of the tools.**
  `.gitignore`, `.hygieneignore`, `.gitattributes`, `ruff.toml` and `scripts/update_manifest.py` lost their lines about the removed folders, which also took away the six exemptions of the large `scores_long.csv.gz` files of version 3 and the 71 files with CRLF line endings that were in it (four such files remain, two inputs each held by versions 7 and 8).
- **The script and the tests that pointed at the archives.**
  `scripts/vendor_v7_inputs.py` used to stop with the name of the first missing file.
  It now says that versions 3 to 6 were removed, points to `ARCHIVES.md`, writes nothing and exits with 2.
  The reason that the two provenance tests of version 7 print when they skip now says the same, because its old advice, to set `CDG_REQUIRE_ARCHIVES=1`, would have turned those two skips into failures in the working tree.
- **The documents.**
  `README.md`, `AGENTS.md`, `ARCHIVES.md` and the README of version 8 were brought in line, and one pointer in the README of version 8 to the truth builder's documents now names the commit that holds them.

**Stale working material was removed.**
Two leftover worktrees of the two parallel workers of version 5 (225 MB and 227 MB), and the two local branches that they held, were deleted after checking commit by commit that nothing on them is missing from the main line.
The branches held 12 commits (7 from 1 Dec 08:19 to 10:07 and 5 from 10:52 to 11:12).
Eleven of them had been committed again as cherry-picks on 1 Dec, with their author times kept, and those copies are on `origin/main`.
The twelfth, `029db12`, was an intermediate edit of two pinned figures in a document test, which says in its own message that the test fails until the document is updated, and the same state of that test arrives together with the document in `2446b31`.
The tips of the two branches were `6da8021` and `42add76`.
The commits are still in the object store as unreachable objects until git next collects its garbage (by default it keeps unreachable objects for two weeks), and `git branch recovered 42add76` brings one chain back until then.
One more local branch, `v7-round` (tip `4811ca3`, wholly inside the main line), was deleted too.
The local branch `v5-round` was left alone, because git refuses to delete it: its commits are all in the main line, but it is 28 commits ahead of its own remote branch.

**What was not touched.**
The folder `archive/` (the reports, bundles and model fits of the stages before version 3, apart from the three tracked files that the tests of version 8 read), the work folders that the packages write outside the repository, the branches on the remote, every file that a freeze record pins, and every generated document.

**What did not change.**
The pages that the site serves are byte for byte the same.
The history keeps its size: removing files from the working tree does not remove them from earlier commits, and the commit of 22 Nov that pruned version 3 (`b74897a`) says that its removed files, "among them paper texts and author email addresses, stay in the history before this commit; rewrite the history before the repository is made public".
That rewrite was not asked for and was not done, and GitHub reports the repository as public on 10 Dec 2026, so those files can be read in its history now.

**How it was checked afterwards.**
After the removal, the linter, the hygiene check, the secret-pattern tests, both manifests and `site/publish.py --check` passed, and the freeze check and the independent recount (6,468, 12,928 and 212,046 figures) agreed.
The tests gave 1,777 passed for version 8, run as continuous integration runs them with `CDG_REQUIRE_ARCHIVES=1`, and 12 for the live site, which together are the 1,789 of before.
For version 7 they gave 123 passed and 2 skipped, which is the 125 of before with its two provenance checks skipping.
The same checks were then run in a copy that holds only the files a commit would hold, made as a shallow clone because that is what continuous integration starts from, and the tests of version 8 again gave 1,777 passed.
Versions 7 and 8 were also each run alone in an empty folder, as the two "on its own" jobs do: version 7 gave 123 passed and 2 skipped, and version 8 gave 1,395 passed and 382 skipped, because a copy of it has no scripts or archive beside it; the same tests skip, and the same number, as in the version before the clean-up.
Last, commit `05c2acf` was opened as a worktree, and there `scripts/vendor_v7_inputs.py --check` passes and the 10 tests of the inputs of version 7 pass with `CDG_REQUIRE_ARCHIVES=1`, so the way back that `ARCHIVES.md` describes works.

**How to get it back.**
`git worktree add ../cdg-at-05c2acf 05c2acf` opens the whole repository as it stood before the clean-up, with every version in it; `ARCHIVES.md` has the other ways.

## The review of 17 Dec 2026: what two issues claimed, what recounting showed, and what was done

On 16 Dec 2026 a lab code review of version 8 after its score was filed as two issues on the repository, numbers 4 and 5.
Together they make about twenty claims, each with counts and file locations.
On 17 Dec 2026 each claim was counted again: from the published tables, from the frozen code, and, for the first look, from the DrugCentral dump that its sources were made from, which was read with the reader that `scripts/fetch_v8_inputs.py` itself uses.
Anything that needed a rebuilt list or a changed rule was run on a scratch copy outside the repository and written nowhere in it.
This chapter says what each count came to, what was done in the repository, and what was left for version 9.

**What could be done, and what could not.**
Version 8 was scored once, and the freeze record pins 60 of its files by hash.
Among them are the grouping of genes, the register of rules, the methods, the scorer and the builder of the first look.
The stages that froze, built and scored refuse to run a second time, so a defect in a pinned file or in a list that was scored can only be recorded, with its size, and left for a new release.
Four things could be done outside those files.
The script that makes the sources of the first look was mended, and a test now fails against the old reading.
Three sentences were added to the limits that every public page carries.
`RULES.md` now says beside two rules that they have not been applied to any lead.
And a new test file, `tests/test_v8_review_after_the_score.py`, recounts from the published tables each recorded defect that can be recounted from them, so that a sentence about it cannot go stale.
The counts that need a list built again (the parent links) or a computation that the package does not make (the coverage of the ranges by simulation, the hits that rest on a split complex, the correction for the number of figures) were made in a scratch copy, and no test holds them.
No pinned file, no scored list and no published lead was changed.

**What each claim came to.**
The first column says which issue and section the claim is from.
"Held" means the recount found what the review found, "not as stated" means it found something, and the cell says what.

| From | The claim | The recount | Done |
| --- | --- | --- | --- |
| #4 section 1 | The DrugCentral parent links of the first look's sources are wrong, and 24 answer decisions with them. | Held. The committed table equals the wrong reading of the dump. With the links put right, 15 of the 145 distinct answers listed should not be there and 9 right ones are missing, among them every answer of two genes, ADCY5 and NKX2-1. Medicines go from 7.94 to 8.13 times chance (range 4.15 to 14.18 becomes 4.23 to 14.06), nutrients from 40.4 to 38.8, and two kinds of lead move one label. The tracks that clear the floor of the blind list stay the same. | Script mended and tested. The table and the list keep the first reading, because they were scored. |
| #4 section 2 | 22 of the 30 blind hits on medicines come from the matching model and the method that acts on the gene's own protein, and without them the figure is 8 of 2,400 leads, 2.68 times chance, range 0.82 to 4.36. | Held, to the digit. 22 of 30 hits are on 901 leads that only the matching model, the method on the gene's own protein and the suppressor method proposed (by coincidence the same count as the matching model's own leads). Leads that any of the other ten methods proposed: 8 of 2,400. Leads that none of the three proposed: 3 of 2,327, 1.04 times chance, range 0.00 to 3.28. The protein method and the suppressor make no lead for any of the 198 CDG genes. | Recorded in the known defects, and as a limit on every page. |
| #4 section 2 | The matching model's public table masks training pairs on one disease node of a gene and leaves a sibling node whole: 12 of 17 hits. | Not as stated: 11 of 17 hits (65%) are on a whole node of a gene that has a masked node, against 390 of 901 leads (43%) of the method. Six hits are on masked nodes. 25 of the 31 genes with a lead of this method have a masked node. More often than the leads, not enough to show a leak. | Recorded. The method stays flagged. |
| #4 section 2 | The check of overlapping inputs says "none found" for the matching model on the nutrients of the lists seen before, although its graph holds approved treatments. | Held, as a limit of the check: it is arithmetic on the names of resources that the package records, so it sees only what is written down. | Recorded: "none found" means that this check found nothing. |
| #4 section 2 | The floor of the blind list was lowered after the rehearsal. | Already on record in the plan, the protocol and this document. How the size of the drug track moves with the cap on genes per disease was not recounted. | Nothing new. |
| #5 section 1 | Complexes with a gene that is already in a group are never merged: 235 split pairs, and 10 scored hits (7 on the development list, 3 on the lists seen before). | Not as stated. 3,661 of the 8,733 pairs of complex partners are in different groups. Hits that rest on it: 3 drug hits on the lists seen before, none on the development list, none on the first look. | Recorded. The grouping is frozen. |
| #5 section 1 | Two genes are in two lists under two symbols (GBA and GBA1, PTPS and PTS). | Held: HGNC:4177 and HGNC:9689, each with a different group in each list. | Recorded. |
| #5 section 2 | Chance is counted over 3,232 items, of which 140 are moved to the nutrient track and 204 are removed for every gene, and 25 of the 80 distinct answers of the first look are among those 204. | Held, to the digit. The figure on medicines is 7.94 as printed, 7.59 over the drug track alone, 7.09 over what can be offered with every answer still counted, and 8.88 over what can be offered with the answers that can be offered. The third counts answers that its own catalogue does not hold, so it is not a chance figure. The other two bracket the printed one. Nutrients hardly move (40.4 to 39.6). | Recorded, with a limit on the pages. |
| #5 section 2 | With 8 disease groups the bootstrap range covers the truth less often than 95%. | Held in kind. On data shaped like the first look of the protein method (45 leads, 8 groups) a 95% range covered the truth between 74% and 87% of the time for effects of 25 times chance or more, and its lower end was zero in 79% to 95% of trials at 25 and 50 times chance. | Recorded. |
| #5 section 2 | The zero-hit bound of 3 over the number of leads treats leads as independent. | The mechanism is real: with strong correlation inside groups the bound covers the truth in none of the zero-hit trials. No published label depends on it, because a method with no hit is "not distinguishable" or "too few to tell" whatever the bound. | Recorded. |
| #5 section 2 | Ranges and p-values disagree in 42 cells, and nothing is adjusted for the number of figures. | Held under the review's definition (a two-sided range against a one-sided p): 42 of 168 cells. Read in the same direction: 9. Cells where the pooled difference and the p lie on opposite sides: 8, not 3. A Bonferroni correction over the 35 informative method cells leaves the first look for every method together above chance (lower end 2.03 on medicines, 11.46 on nutrients) and takes the matching model and the protein method back to chance on medicines. 7 of the 11 main promotions of the development list survive a correction over 78. | Recorded. |
| #5 section 3 | Three molecules stand on both tracks: mesna, sodium oxybate and estropipate. | Not as stated: four, with L-arabinose. No list of answers names any of them. 20 rows of the table of every scored lead are on them, and 8 of the development table, none a hit, and for one gene the same molecule is scored on both tracks. For four genes the ranked table lists sodium oxybate and 4-hydroxybutyrate side by side, and none of the four is one of the 198 genes of the pages. | Recorded. |
| #5 section 3 | Stripping salt words reduces metal salts to bare metals: 12 items, barium sulfate, ferrous and ferric salts, 70 collisions. | One thing held: BARIUM SULFATE is moved to the nutrient barium(2+), and no lead on it is shown or removed. The other salts that the review names stay on the drug track, no ferrous or ferric item is in the catalogue, and 70 holds only under one definition of a collision. | Recorded as a latent mistake of the frozen catalogue. |
| #5 section 3 | The transcription lookup overwrites 39 colliding ChEMBL identifiers, silently, and none matches today. | Held, and it costs nothing today: 39 identifiers are held by 108 items, and none of the 39 is a key of the signatures. A larger loss was found beside it. 314 of the 1,563 signature groups, 158,772 of 799,409 rows (19.9%), can never match, because only a bare ChEMBL identifier is looked up (240 keys with a suffix, 74 entry numbers), and 90 of them are exact keys of items. | Recorded. The method is frozen. |
| #5 section 4 | The rule about a gene that builds rather than breaks down never fires. | Held. A second rule never fires either: the note that a medicine is also a nutrient, because all 140 such items are moved to the nutrient track before the register looks at them. With the move switched off in a scratch run, 5 leads each of MPI and PMM2 would carry the note. | `RULES.md` says so beside both. Two tests hold it to the code. |

**What the review did not say.**
Three more things came out of the recount.
- **About a third of the known medicines of the first look cannot be reached by any method.**
  42 of the 123 answers (25 of 80 distinct items) are items that the register removes for every gene, and 41 of the 42 are chemotherapy.
  The development list has 0.6% of its answers like that and the lists seen before 1.7%, and for five genes of the first look (CTR9, EWSR1, INHBA, TRIM28 and TRIP13) no known medicine can be offered.
- **Two real drugs lose all their leads to the rule about a borrowed record.**
  Ketorolac and pindolol each have one row that is a single mirror-image form, `(r)-ketorolac` and `pindolol-(-)`, carrying the identifier of the whole drug, and one such row removes the item: 14 and 17 leads, 31 in all.
- **The register offers sodium oxybate for ALDH5A1.**
  Succinic semialdehyde dehydrogenase deficiency is the disease in which 4-hydroxybutyrate, which is what sodium oxybate is, piles up.
  The ranked table holds both as leads for that gene, one on each track, and neither a rule of the register nor the list of harmful medicines of block B names this compound for it (block B names tiagabine, valproate and vigabatrin).
  ALDH5A1 is not one of the 198 genes of the pages and none of its leads was scored, so no page, no published table and no figure of the result holds these two leads, and a test holds that.
  The biochemistry is not in any file of the repository, so it is recorded for a biochemist or a clinician to confirm, and it is not corrected, because the ranked table is pinned.

**What it means for the result.**
Nothing that was scored changed, and the result stands as it was scored with the limits now stated.
Three findings move a figure if they are put right: the parent links (medicines 7.94 to 8.13), the catalogue that chance is counted over (7.59 to 8.88), and the grouping of complexes (three hits on the lists seen before).
The twin genes touch two genes of the older lists.
None of the changes to the first look turns the label that its pooled figure has, "better than guessing".
What the review does change is where a reader should look.
The pooled figure on medicines, 7.94 times chance, is carried by three methods, of which one may have been given its answers and two make no lead for any CDG gene.
The leads that any of the other ten methods proposed are 2.68 times chance with a range of 0.82 to 4.36, which cannot be told from guessing.
That is not new data.
It is the same table cut a different way, and it is the cut that does not depend on the three.

**What was changed in the repository.**
- `scripts/fetch_v8_inputs.py` reads a parent through DrugCentral's `parentmol` and stops if the dump breaks its own foreign key.
  Four tests were added for it, and the fixtures of the existing tests in `tests/test_v8_block_e_sources.py` were rewritten to the real schema, because they held no `parentmol` table and so encoded the wrong reading.
  Against the old script six of those tests fail.
  The committed table of DrugCentral keeps the first reading, because the first look was scored on it, so the script no longer writes what is committed.
  It now refuses to write any of its tables once the benchmark of the package has been scored, because the freeze pins every one of them and a run would have written over what was scored, and its check says beside that table that it is the first reading.
  The refusal looks for the marker of a scored benchmark beside the inputs that the script was pointed at, so the tests that write into a folder of their own are not held by it, and `--check` still runs.
  Five tests hold this.
- The report card carries three new limits, and the pages, the facts, `RESULTS.md` and the deck were generated again from it, and the served copy was published.
  The limit about the figure for chance says that counting it over only what can be offered would give a higher figure on medicines, and counting it over the medicines that are not also nutrients a lower one, so that the printed figure lies between the two.
- `RULES.md` says beside two rules that they have not been applied to any lead, from `DORMANT_RULES` in its generator.
- `KNOWN_DEFECTS.md` has a section "Found after the score", and its opening no longer says that no defect of the result is known.
  The test that held that sentence now holds the new one.
  Apart from the fixtures above, it is the only existing test that was changed, and no test was skipped or loosened.
- `tests/test_v8_review_after_the_score.py` and two tests in `tests/test_v8_rules.py` hold to the published tables and to the code the findings that can be recounted from them.
  One of them holds that the four genes whose leads offer sodium oxybate and 4-hydroxybutyrate are on no page and in no published table, and that the two leads for ALDH5A1 are in no scored list, so that a release which publishes the gene has to write a caution beside them first.
- The two manifests were written again.

**What is left for version 9.**
Each of these needs a file that the freeze pins, or a list that was scored.
- Rebuild the first look from the mended sources and score it, and say next to the first look that it was rebuilt.
- Merge complexes with a union-find over every source of groups (`rp8/known.py`), and read the symbols of every list through HGNC identifiers.
- Count chance over what can be offered, and print the other denominators beside it (`rp8/benchmark/measure.py`).
- Use group-aware ranges when there are fewer than about fifteen groups, a zero-hit bound that knows about groups, ranges and p-values that read the same direction, and a correction for the number of figures (`rp8/benchmark/estimators.py`).
- Print a row for the methods that speak for CDG genes beside "every method together" (`rp8/benchmark/score.py` and the verdict).
- Join the molecules that stand on both tracks by InChIKey, and stop a salt of a metal from matching the bare ion (`rp8/library.py`).
- Look the transcription signatures up by the key of the item and not by the bare identifier (`rp8/engines/transcription.py`).
- Apply the borrowed-record rule to an item only when every row of it borrows (`rp8/library.py`, `rp8/rules.py`).
- Either pass `builds_rather_than_breaks_down` to the register or remove the rule, and either make the note about a nutrient reachable or remove it (`rp8/nominate.py`, `rp8/rules.py`).
- Add a rule for a compound that a disease piles up, put 4-hydroxybutyrate for ALDH5A1 in it once it is confirmed, and have a biochemist read the leads of the 198 genes for the same gap, which nobody has done.
- Flag the pairs that a public table of a learned model masks on any disease node of the gene (`rp8/matrix.py`), and flag a graph that holds approved treatments in the check of overlapping inputs (`rp8/benchmark/ancestry.py`).

**How it was checked.**
The full gate of `AGENTS.md` was run on the working tree first, and it found three mistakes in the changes of this chapter and nothing else.
A new test named an answer list, which the guard in `tests/test_v8_scaffold.py` allows only to the scorer and to the tests of the guard, so that test now asks which lists name a symbol and names none.
The deck had been generated again after the served copy was last published, so the two differed and a manifest was stale.
And one sentence of the report card was longer than the linter allows.
All three were mended, and the pages, the documents and both manifests were generated again.
Then every job of `.github/workflows/ci.yml` was run in a fresh shallow clone of the last commit, with the files of the working tree laid over it, which is what a commit would hold.
- Hygiene and the secret patterns passed.
- Version 7 passed its freeze check, its manifest and its tests (125 passed and 2 skipped), and its freeze check and tests again from a copy of the package alone in an empty folder.
- Version 8 passed the linter, the checks of the vendored and fetched inputs, the freeze check, the independent recount of 6,468, 12,928 and 212,046 figures, every one of which agreed, its manifest, and its tests with `CDG_REQUIRE_ARCHIVES=1` (1,802 passed).
- The package of version 8 alone in an empty folder rebuilt its inputs and passed its tests (1,411 passed, and 391 skipped that need the scripts of the repository, which are not in that folder).
- The site passed the check of the publisher and its 12 tests.

The freeze check shows that none of the 60 pinned files changed.
The layout of the pages was checked in Chrome with `node site/qa/check_pages.mjs`, which the repository asks for by hand: 756 checks, none failed.
Recounting also caught two wrong sentences in these changes before they were published.
The share of the first look's answers that the wrong parent links change was first written as one in seven, and the count is one in ten that should not be there and one in fifteen missing.
And the nutrients were first said to lose almost nothing to a rule that ignores the gene, where the count is none, which a test now holds.

A second reading of the whole change, made by a reviewing agent that had not written any of it, raised five points, and three were acted on.
The limit about the figure for chance named only the direction in which counting over what can be offered moves it, and now names both.
The script that mended the parent links would have written over the table that the first look was scored on if somebody had run it, and now refuses to, and its check says which table is the first reading.
The reviewer also took the two leads for ALDH5A1 to be on the explorer and the deck with no caution, and asked for one beside them.
They are on neither: a count of the genes of the explorer, of every published table and of the scored leads found ALDH5A1 in none of them, so there is no page to write a caution on, and the sentences that had said "published" now say "ranked table".
A caution had been written for the tables and was taken out again, because nothing could show it.
The other two points stand as they are: the test of the unused rule cannot see a flag that is handed on through a wrapper, and the grouping of complexes was already recorded.

## What is still open

**About the science.**
- No lead has been tested at a bench.
- No clinician has read any answer list.
  Every list before version 8 was made by AI assistants and scripts under written rules, and an answer list holds only what somebody has written down.
- Nothing that was measured is about CDG.
  Every answer list is about other genetic diseases, and the first look of version 8 is mostly not metabolic, so even its blind figures concern diseases unlike CDG.
- The only blind test in the whole work is the first look of version 8, and only for medicines.
  Its nutrient track (15 genes in 11 disease groups) is below the floor of 30 genes in 20 groups.
- A gain over the common list has been neither shown nor ruled out: a test on the 34 genes of the first look could only have seen a gap of about 27 points.
- The method with the best figure on the first look (acting on the gene's own protein, 12 of 45) makes no lead for any of the 198 CDG genes, and the public drug-matching model may have been given its answers: its inputs include assessment reports of the European Medicines Agency, and all 123 known medicines of the first look were taken from them or from sources that draw on them.
- Most of the hits on medicines in the first look (22 of 30) are on leads that only the matching model, the protein method and the suppressor method proposed.
  The leads that any of the other ten methods proposed are 2.68 times chance with a range of 0.82 to 4.36, which cannot be told from guessing.
- More than half of the 15,778 leads (8,866) come from one method, the one that raises the gene itself in cells, whose record on the first look cannot be told from chance (3 of 2,017 leads, 1.2 times chance, with a range of 0.0 to 3.2).
- Nobody outside the project has reviewed the lists.

**About version 8, the release that the site serves.**
- The old address of the table of approved-medicine leads opens the start page with a success status, because the table is now in two parts.
- `repurposing_v8/release.json` still says "in preparation", with the date of version 7, and it cannot change, because the freeze names it; the copy that the site serves carries the real dates.
- 1,036 of 3,120 knowledge-graph links through a protein read the wrong way round, and 15 of 502 through a clinical feature are reversed.
  They were found after the release and not fixed, because the fix needs the 2.8 GB graph.
- A trail on a lead says where a sentence comes from, and not that it is true.
- The review of 17 Dec 2026 found defects that are recorded and not mended, because a pinned file or a scored list would have to change.
  They are the parent links in the sources of the first look, the grouping of complexes, the catalogue that chance is counted over, the transcription lookup, the borrowed-record rule, and two rules of the register that never fire.
  `KNOWN_DEFECTS.md` has each, and the chapter before this section says what is left for version 9.
- The register offers sodium oxybate and 4-hydroxybutyrate as leads for ALDH5A1, the gene whose deficiency piles up 4-hydroxybutyrate.
  The leads are in the ranked table only, because the gene is not one of the 198 of the pages and none of its leads was scored.
  This is recorded for a biochemist or a clinician to confirm, and it is not corrected.
- TxGNN is not in the release.
  Anyone who can supply a trained model of stated origin can reverse that decision, and the record says how.
- Two unused definitions, `write_lines` in `rp8/io.py` and `SAFETY` in `rp8/paths.py`, stay in files that the freeze pins by hash, because removing them would break the check that the scoring ran with exactly the frozen code.

**About the repository.**
- The history still holds the files that the commit of 22 Nov (`b74897a`) removed, among them paper texts and author email addresses, and that commit says "rewrite the history before the repository is made public".
  GitHub reports the repository as public on 10 Dec 2026, and `b74897a` is an ancestor of its `main`, so those files can be read in its history now.
  Removing folders from the working tree does not remove them from earlier commits, so the clone is no smaller, and the rewrite was neither asked for nor done.
  A rewrite would give a new id to every commit after the first of those files, which is nearly all of them, so the ids that this document and `ARCHIVES.md` name, `05c2acf` above all, would have to be changed with it.
- Version 7 stays in the working tree, because the inputs of version 8 were copied from its inputs and the provenance tests of version 8 read its files.
  Whether to retire it as well, by the same rule as the others, is a decision for the owner.
- The folder `archive/`, which holds the reports, bundles and model fits of the stages before version 3, is not in the repository (only three of its files are, and `ARCHIVES.md` says which and why), and the clean-up did not touch it.

## Appendix A: the main result of each version, side by side

The rows cannot be compared as numbers.
Each version changed the lists of answers, the measure or the unit, and the "blind" column says how much a result can be trusted as a test on answers that nobody had seen.
Every figure is from the chapter of its version, which names the file.

| Version | The test | What was measured | Result | Blind? |
| --- | --- | --- | --- | --- |
| Before 3 | A refit of TxGNN on 265 held-out diseases | AUROC of known indications (random 0.515, popularity 0.880) | 0.384; average precision 0.0015 (popularity 0.085); no true treatment in the first 20 for any disease | Held out, but not about CDG |
| Before 3 | The alternative-methods programme, on a 33-row CDG truth set | Known CDG treatments recovered | 8 of 21 (all nutrient or cofactor rows) and 0 of the 12 drug or modifier rows | No: the scope of the two successful methods was declared after the labels were known |
| 3 | Block A, single methods | Mean percentile rank, where 0.5 is chance | Cofactor sweep 0.323 (popularity 0.177), flux model 0.486, accumulation 0.500, target matcher 0.451, MATRIX 0.072 with no gain over a gene shuffle | Sealed, then declared used by the amendments |
| 3 | Block B, five frozen rankers, scored once | The true treatment in the first ten | Nutrient ranker N1: 36.4% of 88 covered pairs (24.4% to 49.4%; chance 0.64%), "partly validated"; drug rankers "not validated" | Sealed, scored once |
| 4 | Block C, eight models scored once | The true drug in the first ten | The ranker without priors: 10 of 43 covered pairs (23.3%; chance 0.23%), "validated on the secondary endpoint"; the ranker with priors 0 of 43 | Sealed but not blind |
| 5 | Block D, the registered one-shot test | Mean percentile rank, where 0.5 is chance | Drugs 0.430 (21 pairs covered), "not validated", and a popularity table 0.276; nutrients 0.469 (16 pairs), "inconclusive (power)" | Built after the freeze and scored once |
| 6 | Blocks B, C and D as a regression | 44 evaluations | 2 validated, 1 validated on the secondary endpoint, 10 partly validated, 21 not validated, 10 inconclusive | Not blind |
| 7 | Four lists, and a registered test against the common list | Genes with a known treatment in the first ten | Drugs 35 of 140 genes against 37 for the common list (p 0.589); nutrients 92 of 183 against 89 (p 0.234); the test did not pass | Not blind, so every figure is an upper limit |
| 8 | The first look, built after the freeze | The share of leads that are known treatments | Medicines: 30 of 3,301 (0.91%), 7.9 times chance (4.2 to 14).<br>Nutrients: 11 of 190, 40 times chance (22 to 66) | Blind for medicines; nutrients are too few to call blind |
| 8 | The same list, swapping the best leads for the last of the common list | Genes that gained a known treatment | Net +11.8 points (-3.7 to +31.7), where a gap of about 27 points was the smallest that the test could have seen | Blind for medicines |

Three things to keep in mind when reading across the rows:
- **The measures differ**: a mean percentile rank, a share of pairs with the true treatment in the first ten, and a share of leads that are true treatments are three different things, and only the last one is a rate that has a base rate in it.
- **The lists are not the same lists**: Block B of version 3 is a regression set in versions 4 to 7, and Blocks C and D were opened in versions 4 and 5, so from version 6 on every figure on them is an upper limit.
- **Blindness is stated in the chapter of each version.**
  Blocks A and B were sealed in version 3, and Block A was then declared used.
  Block C of version 4 was sealed but not blind.
  Block D of version 5, which holds metabolic diseases only, and the first look of version 8, which is mostly not metabolic, were built after a freeze.
  The lists that versions 6 and 7 scored had all been opened before.

## Appendix B: the history in commits

The repository has 161 commits between 22 Nov and 9 Dec 2026, all with one author name, and this table groups them by what they were doing.
The work before 22 Nov, and the build of version 6, are not in git.
Times are the local times of the commits.
The freeze records of the benchmarks give their times in UTC, so a freeze can fall on the next day there.

| Days | Commits | What the commits did |
| --- | --- | --- |
| 22 Nov | 17, `f12e0b4` to `e2f51b4` | The repository starts, and version 3 enters git as one tree in pieces (scaffolding and the manifest tool, the methods text, the truth sets, the sealed-test benchmark, the seven methods, the atlas and deck builder, the review page).<br>Then the first pruning (`b74897a`, "Remove the files that nothing in the reproduction uses") and a start page for first-time visitors. |
| 29 Nov | 4, `515c855` to `ecca2fc` | Version 4 and its drug lists, the public pages rewritten in plain English, and a separate progression page. |
| 30 Nov | 51, `d042a29` to `6ee31b8` | The sources of version 4 corrected.<br>Version 5 scaffolded with its protocol written before any result (`09b782a`, 09:26), its engines and rules, its freeze (`c4648c9`, 17:13) and the one-shot scoring of Block D (`9c169ad`, 17:27). |
| 1 Dec | 20, `c8f1ebc` to `bcb6e68` | The graded evidence table and the documents of version 5, version 5 made the public site, then the three readings of the evidence rows (`3f48132`, `2438891`) and the correction of every number and statement that an audit found wrong (`bcb6e68`). |
| 2 to 6 Dec | none | Version 6 is dated 2 Dec, but it was built and checked outside git, so these days leave no commit. |
| 7 Dec | 22, `a7fa1ca` to `37bf9ca` | Version 6 enters git with its pages and checks (`a7fa1ca`).<br>Version 7 is started (`b1ba2d4`, 16:23), its benchmark written (`a4d1adc`), scored once (`8357cc3`, 17:37) and published (`f13b0e1`, 17:56), then given the portal and slide format of the earlier site (`4162bf8`, 19:18) and a correction of the counting of every lead (`eea1d55`).<br>Version 8 is started (`573e7c5`, 22:14). |
| 8 Dec | 34, `7084019` to `5a015fc` | Eight methods are added one at a time, each followed by a review commit, then the freeze (`b3a9de2`, 20:13), the building of the unopened answer list (`4d4556c`, 20:25), the one score (`ee12fb6`, 20:52) and the report card and recount that show it. |
| 9 Dec | 13, `38ce07c` to `05c2acf` | Four pages and 29 slides (`38ce07c`), the documents (`e6d2fc4`), version 8 published as the site and version 7 archived (`aed06b2`, 00:30), two review rounds, and two repairs of what CI found on a fresh checkout (`5dcc6af`, `cc00e63`).<br>The last commit shows where each lead comes from and says who developed the portal (`05c2acf`). |

## Appendix C: words used in this document

| Word | What it means here |
| --- | --- |
| Answer list | Pairs of a gene and a treatment that is known to work (or to harm) for other genetic diseases, used to count how often a method's leads include a known treatment. No answer list contains a CDG gene. |
| Archive | An earlier version of the work. Version 7 is the one kept in the working tree, frozen apart from documented corrections, and versions 3 to 6 are read from the history at commit `05c2acf`. |
| AUROC, average precision | Two ways to score a ranking of candidates against the known answers. AUROC is the chance that a known treatment is ranked above a random other candidate, where 0.5 is chance and 1 is perfect. Average precision rewards putting the known treatments first, and its chance level is the share of known treatments among all candidates. |
| Base rate, chance | How often a lead picked at random would be a known treatment. A rate means little until it is shown beside its base rate. |
| Block | A named answer list. The development list is the one the methods were built on, Blocks A and B belong to version 3, Block C to version 4, Block D to version 5, and the "first look" of version 8 is the list its files call Block E. |
| Blind | Nobody had opened the answer list before the methods were frozen. A list that had been opened is called used, and a result on it measures regression and not blind confirmation. |
| CDG | Congenital disorders of glycosylation, a family of rare inherited diseases in which cells cannot build or attach sugar chains correctly. The project covers the 198 genes behind them. |
| Common list, popularity prior | The fact that some treatments, such as common vitamins, are true for many genes. A plain table of this beats many methods, so versions 3 to 8 measured against it. |
| Disease family (cluster) | A group of genes whose diseases share treatments. Splits between development and test parts are made by family so that answers cannot leak. |
| Donor loading | Supplying the sugar that a defective step needs as a building block, such as galactose, mannose or fucose, for the genes of the steps that make or use that sugar donor. |
| Evidence grade (E0 to E5) | How strong the published record of a gene and treatment pair is: E0 is no record and E1 a mention, E3 a laboratory model (for example a rescue in patient cells), E4 a case report, a small series or a trial without results, and E5 a trial with results, a cohort of five or more or a guideline. |
| Freeze | A record of the hash of every file that makes or scores predictions, written before the scoring, so that a later check refuses a file that has changed. |
| Gain | How much better the true treatments rank in their own gene's list than they would in the list of a randomly chosen other gene (the gene-shuffle null), so that it measures skill for a particular gene and not a general popularity. |
| Gate | A pass or fail criterion fixed before a score, as the gates G1 to G5 of version 3. Version 8 has no gates: it asks two questions of every method and shows each answer with its range, and a method that answers neither well is still shown. |
| Hash | A fingerprint of a file. Two files with the same hash are the same file, byte for byte. |
| Lead | A proposed treatment, a drug or a nutrient, for one gene. Every lead is a hypothesis for a laboratory bench and never a recommendation, a dose or medical advice. |
| Manifest | A list of the hash of every file of a package (`MANIFEST.sha256`), kept exact by `scripts/update_manifest.py`. |
| Mean percentile rank (MPR) | Where the true treatments fall inside each gene's ranked list, from 0 (first) to 1 (last), averaged. 0.5 is chance and lower is better. |
| Method (engine) | A rule or a model that proposes leads, for example "act on a protein linked to the gene's protein". Versions 4 to 7 call them engines in their code. |
| Ranker | A model that combines several methods into one ordered list for each gene. Versions 3 to 6 had rankers, and versions 7 and 8 have no fitted ranker: they grade each lead and order the kinds of lead by their track record. |
| Recount | A second implementation, which shares no code with the package, that recounts every rate from the published leads and says which figures differ. |
| Safety grade (S1 to S4) | S1 is a nutrient with a human-use basis and no hazard, S2 an approved medicine with a single-substance US label and no reason for caution, S3 caution (with a reason), and S4 an excluded class, which leaves the main list. |
| Scored once | A marker file that makes the scoring stage refuse a second run, because a benchmark that can be scored again until it looks good measures the person running it. |
| Tier (A to E) | The rung of a confidence ladder in the tables of versions 3 to 6, from A, the lead that can bear most weight, to E. In version 4, Tiers A and B were the mechanistic leads and Tier C the leads from the paralog and signature engine. |
| Top-10 recall | The share of true treatments that appear in the first ten places of a gene's list. |
| Track | A list of one kind of treatment. Track A is approved human drugs (called medicines in version 8) and Track B is clean nutrients that can really be supplemented. |
| Tried-or-avoid table | Pairs of a gene and a treatment that somebody has recorded as tried without benefit, harmful, or to be avoided, which the methods never propose (versions 5 to 8). |
| TxGNN | A published graph neural network that scores drug and disease pairs. The project refitted it in its stage 4 (17 to 18 Nov), found that it ranked known indications worse than chance, and has not used it since. |
| UTC and local time | Times in the commit log are local (UTC minus five hours in winter); times inside freeze records are UTC, so a freeze can fall on the next day there. |
| Verdict | One of the words "validated", "validated on the secondary endpoint", "partly validated", "not validated" and "inconclusive (power)", which the scorer gives by fixed rules. "Validated" means that the scorer's test was passed and never that a result was shown at a bench. |

## Appendix D: where to start reading, and how to read what was removed

**Where to start reading.**

| You want | Read |
| --- | --- |
| The result of the whole work in numbers | `repurposing_v8/RESULTS.md`, which is generated from the facts, so no number in it is typed |
| The standard that the last benchmark was held to | `repurposing_v8/PROTOCOL.md` |
| What is known to be wrong in the release | `repurposing_v8/KNOWN_DEFECTS.md` |
| Where every input came from | `repurposing_v8/INPUTS.md` |
| The register of rules that remove, lower or mark a lead | `repurposing_v8/RULES.md` |
| The rules of the repository and of the archives | `AGENTS.md` and `ARCHIVES.md` |
| The pages that the site serves | `repurposing_v8/public/`, which `site/publish.py` copies into `standalone_reports/` |
| The pages of version 7 | `repurposing_v7/public/` |
| The pages of versions 3 to 6 | `05c2acf:site_v6/served/` |
| The code and records of versions 3 to 6 | `05c2acf:repurposing_v3/`, `05c2acf:repurposing_v4/`, `05c2acf:repurposing_v5/` and `05c2acf:repurposing_v6/` |
| The stages before version 3 | the account in the first chapter of this document, and the folder `archive/` on the author's disk |

**How to read what the clean-up removed.**
Commit `05c2acf` holds every file of versions 3 to 6 and of `site_v6/`.
- `git show 05c2acf:repurposing_v5/README.md` prints one file.
- `git ls-tree -r --name-only 05c2acf repurposing_v5` lists the files of one folder.
- `git archive 05c2acf repurposing_v5 | tar -x -C <an empty folder>` writes one folder to disk.
- `git worktree add ../cdg-at-05c2acf 05c2acf` opens the whole repository as it stood then, with every version in it, and `git worktree remove ../cdg-at-05c2acf` takes it away again.

`ARCHIVES.md` has the rest: how to install the pinned environment of a package again, how to run the check of the inputs of version 7 against the files that they were copied from, and how to check that chain from the history alone.
