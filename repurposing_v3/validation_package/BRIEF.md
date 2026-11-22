# Brief: assay-ready bench validation package for the test-first nutrient and cofactor hypotheses

Read `shared/COMMON_BRIEF_V2.md` first (the sealed-set and benchmark parts do not concern you; the writing, privacy, honesty and network rules do).
Your inputs are in `validation_package/inputs/`: `shortlist.csv` (45 prior-art-graded candidate pairs with tiers A to X, novelty verdicts, PMIDs and trial ids), `cdg_validation_experiments.csv` (five existing exposure-matched experiments with go/no-go gates), `evidence_table.csv` (prior-art records), `RUN_PLAN.md` (steps 1 to 3 are yours).
The pipeline is purely computational so far; this package turns the best hypotheses into experiments a laboratory could start.
A hit is a hypothesis, never a recommendation, and nothing here is clinical advice.

## Pairs

Test first (shortlist tiers A to C and the literature leads):
- GFPT1 with galactose, N-acetylglucosamine, glucosamine and sialic acid (N-acetylneuraminic acid, and N-acetylmannosamine as its precursor).
- GNPNAT1 with sialic acid and N-acetylglucosamine.
- CAD with cytidine and uracil.
- SLC39A8 with efavirenz (read the shortlist note: it may raise cadmium uptake, so treat the safety question first).
Established controls to include in every assay plan: MPI with mannose (positive), PMM2 with mannose (negative, mannose does not bypass PMM2), PGM1 with galactose, CAD with uridine, SLC35A2 with galactose, SLC35C1 with fucose, SLC39A8 with manganese.
Also step 2 of the run plan: how to establish whether manganese is limiting before any manganese supplementation (patient cells against controls, with a toxicity ceiling).

## What to deliver

1. `validation_package.md` (about 6,000 to 9,000 words, one sentence per line), with for each pair:
   - the hypothesis in one sentence, the biochemical logic, and what would falsify it;
   - cell models that exist and can be obtained without special access (patient fibroblast repositories, commercial knockout lines such as HAP1, isogenic options), noting what is known to be missing;
   - culture conditions that matter (glucose level, dialysed serum, galactose or uridine already in the medium), because they decide whether a supplement can show an effect;
   - concentration range and exposure time, each taken from a cited cell-culture or animal study, with the cytotoxicity ceiling where one is reported, and a dose-response design (number of points, spacing, time points);
   - readouts, with the assay named and a cited precedent: cell-surface lectin staining by flow cytometry, targeted LC-MS of nucleotide sugars (UDP-GlcNAc, CMP-sialic acid, GDP-fucose, UDP-Gal, GDP-mannose), N-glycan profiling, transferrin or other glycoprotein isoforms, proliferation or nucleotide-pool rescue for CAD, intracellular manganese by ICP-MS or a validated reporter for SLC39A8;
   - the pre-specified go/no-go rule (effect size, number of independent donor lines or clones, replicate structure, multiplicity control), the sample-size reasoning with explicit assumptions and variances taken from cited studies where possible, randomisation and blinding;
   - safety and interpretation limits (accumulation toxicity, osmotic load, combination effects, carrier or off-target effects).
2. `assay_matrix.csv`: one row per pair and control with columns pair, role (test, positive control, negative control), cell model, supplement, concentration range, time points, readout, go/no-go rule, key citation ids.
3. `manganese_plan.md`: the step 2 design (what to measure, how, which controls, the toxicity ceiling, the literature on manganese dependence of the Golgi glycosyltransferases and of the SLC39A8, SLC39A14, SLC30A10, TMEM165 and ATP2C1 axis, and what would show that manganese is limiting rather than merely listed as a cofactor).
4. `sources.csv`: every source (PMID or DOI or URL, title, year, what it was used for), and `claim_traceability.csv`: one row per number or protocol detail in the package (statement id, section, sentence, source id, short quote).
5. `OPEN_QUESTIONS.md` for what a laboratory lead must decide.

## Rules

- Every dose, concentration, duration, sample size, variance and every statement of the form "X has been shown to" needs a source (PMID, DOI or URL) and a verbatim quote or table row; no number from memory.
  If no open source gives a number, write "no published value found" and propose a pilot to establish it.
- Use Europe PMC and PMC open full text, ClinicalTrials.gov, and other open sources; do not bypass any gate.
- Note where the shortlist's prior-art grade is only an automatic classification and where you changed your mind after reading a paper.
- Never state that a supplement is safe at a dose for humans; for human data say what the studies reported and their limits.
- Style: plain hyphen, never the em dash; Markdown with one sentence per line.
- Self-check before you finish (`SELF_CHECK.md`): re-open at least 30 randomly chosen numeric statements in the sources and list any disagreement and its fix; confirm no em dash in any file.

Final report at most 500 words.
