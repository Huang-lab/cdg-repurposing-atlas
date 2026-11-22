# Deviations, failures and surprises

## Deviations from the brief

1. Length.
   `BRIEF.md` asks for about 6,000 to 9,000 words in `validation_package.md`.
   The coordinator later capped the budget and asked for about 5,000 to 7,000 words with the rest moved to `OPEN_QUESTIONS.md`.
   The file is about 5,800 words and `manganese_plan.md` adds about 1,500, so the package follows the later instruction.
2. The self-check asks for at least 30 randomly chosen numeric statements to be re-opened.
   All 110 traceability rows were re-checked automatically instead, which is a superset.
3. No virtual environment or lock file was created, because the work needed only the system Python standard library and `curl`; nothing was installed.

## Failures and how they were handled

1. Europe PMC degraded badly during the run.
   One search request hung for more than 25 minutes with no timeout set; I stopped that single curl process (my own process id, by number, never a pattern kill) and added `--max-time` to the fetcher.
   The whole pipeline was then moved to NCBI E-utilities, which responded in about 0.3 seconds for the same queries.
2. Several Europe PMC full-text requests returned HTTP 500 (for example for PMC12529661 and PMC11166087), and some PMC records returned a page with no body text.
   Those articles are not open access, and no attempt was made to reach them another way.
   Where only an abstract was available, no number was taken beyond the abstract, and the missing value is recorded as "no published value found".
3. My first DOI column was partly written from my own reading rather than from the records, and 10 of 57 entries were wrong.
   All DOIs were overwritten from the cached PubMed XML.
   This is logged because it is exactly the failure mode the brief warns about.
4. Two quotes failed the first verbatim check and were corrected; see `SELF_CHECK.md`.

## Surprises worth reporting

1. The PMM2 plus mannose negative control is not negative in cells.
   1 mM mannose raises GDP-mannose in PMM-deficient fibroblasts from 2.3 to 2.7 pmol per million cells up to about 15.5 (S27), and a 20-patient retrospective of long-term oral mannose reports glycosylation improvement in the majority (S31), while intravenous mannose failed in a single patient (S30).
   The run plan's designated negative control therefore needs replacing, and the package says so and proposes a nutrient-gene mismatch instead.
2. Uracil is probably not usable in human cells at all.
   Human uracil phosphoribosyltransferase activity could not be demonstrated and the authors state that organisms above C. elegans lack the activity (S05).
   The shortlist grade of E3 for CAD plus uracil rests on one virology record (S04) and is an automatic classification; after reading both papers I demoted the arm to a mechanistic control.
3. The GFPT1 pairs may have no measurable baseline phenotype in the obvious model.
   Patient myoblasts from three GFPT1-CMS patients showed broadly similar N-glycan branching to controls (S11), which would make a rescue unmeasurable.
4. GlcNAc needs 40 to 80 mM to work in cells because it has no surface transporter and enters by macropinocytosis (S07), which is an osmotically serious concentration and makes the GFPT1 and GNPNAT1 GlcNAc arms much weaker than the model-based shortlist suggests.
5. Serum alone can create or erase the phenotype under study: in TMEM165 knockout cells the defect depends mainly on the manganese content of the fetal bovine serum lot (S15).
   Any CDG cell experiment without serum qualification is at risk of being a serum experiment.
6. The efavirenz arm is pharmacologically awkward: potentiation was shown at 20 micromolar (S22), while in one cohort CNS toxicity was three times more frequent above 4000 micrograms per litre, about 12.7 micromolar (S23, S57), and 20 micromolar reduced excitability in neurons ex vivo (S24).
7. In SLC35A2-CDG, protein glycosylation in patient fibroblasts is only minimally disturbed while glycosphingolipid synthesis carries the defect (S12).
   A package that reads only protein glycosylation would have called that established positive control a failure.

## Not done, by choice or by constraint

- No wet-lab work, no compute-heavy analysis; the machine was under heavy load from other sessions and this was a reading and writing task.
- Tier D, E and F pairs were not developed into assays, per the coordinator's instruction to prioritise the test-first pairs and the manganese plan; the tier F manganese pairs are handled generically by `manganese_plan.md` and listed in `OPEN_QUESTIONS.md`.
- No attempt to obtain full text behind any gate.
