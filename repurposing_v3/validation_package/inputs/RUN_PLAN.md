# Run plan

The steps follow from the scoreboard, the prior-art grades and the transcriptome gates.
Each step names the result that motivates it.

## Now: act on what works

1. Bench-test the nutrient hypotheses in patient cells.
   - Pairs: GFPT1 with galactose, N-acetylglucosamine, glucosamine and sialic acid; GNPNAT1 with sialic acid and N-acetylglucosamine; CAD with cytidine and uracil; SLC39A8 with efavirenz.
   - Motivation: the metabolic model recovers the textbook bypasses, and prior art finds most of these pairs untested.
   - Readout: transferrin glycoforms or an N-glycan profile at 24 to 72 hours, with a dose-response.
   - Controls: MPI with mannose as the positive control and PMM2 with mannose as the negative control.
2. Measure whether manganese is limiting before any manganese supplementation.
   - Motivation: UniProt lists Mn2+ for 25 genes, but a listed cofactor is not a limiting one.
   - Readout: cellular or Golgi manganese in patient cells against controls, with a toxicity ceiling.
3. Keep the established controls in every assay: MPI mannose, PGM1 galactose, CAD uridine, SLC35A2 galactose, SLC35C1 fucose, SLC39A8 manganese.

## Next: remove the blind spots

4. Extend Human-GEM for CDG.
   - Motivation: 64 of 198 genes are absent, fucose, N-acetylglucosamine and manganese have no uptake route, and 12 drug positives are unreachable.
   - Work: add the missing transporters, O-mannosylation and O-fucosylation reactions, and a 1,5-anhydroglucitol module for the SGLT2 class.
   - Rule: freeze the scope before reading any label.
5. Freeze a blind truth set v2 and rescore every method once.
   - Motivation: scopes were declared after the labels were seen.
   - Add GLM101 for PMM2 and galactose for GFPT1, which prior-art search found.
6. Ask the authors of the GLM101 proteome (PXD050018) for the TMT channel layout, then rerun the four GLM101 contrasts of proteomics pass 2.
   - Motivation: it is the only protein-level known-rescue test available, and the result file names its channels S1 to S16 only.
   - Cost: one email and a short rerun (`RUN_PASS2=1 bash run_all.sh`).
7. Profile isogenic CDG lines for signature reversal.
   - Motivation: three of four newer RNA series fail the gate and the pass is confounded with sex.
   - Design: at least three clones per genotype in one sex and batch, with RNA, proteome and a small compound set.

## Later: reach the drug rows

8. Fly or worm modifier screens with the Broad Drug Repurposing Hub library (2025-08-18 release) and Alliance orthologs.
   - Motivation: no method reaches the 12 drug and modifier positives.
9. PMM2 chaperone triage after a benchmark of published enhancers exists.
   - Motivation: no positive for it in the truth set, so it cannot be benchmarked today.
10. Graph models only through a masked-edge benchmark.
   - Motivation: MATRIX is a fair general model and has no CDG signal, and TxGNN is below chance.

## Decisions taken on 19 Nov 2026

- The 2 GB cap was lifted for three proteomes, and the agent read them by HTTP range requests.
  They fail the gate, and the GLM101 channel layout is the remaining blocker (step 6).
- The OREVID build was allowed, and it ran as the author's ablated variant because the production model needs a manual download and a 20 GB table.
  It adds nothing beyond MATRIX and popularity.
- The `CDG_discarded_2026-11-19` archive was deleted, and its manifest is kept as `cdg_discard_manifest_2026-11-19.csv`.
- Still open: meeting the CTD terms before any publication, and whether to run PMM2 chaperone docking.

## Not run, by choice

- The production OREVID model: it needs a manual Orphadata download and a 20 GB table, and the ablated variant that did run adds nothing.
- ULTRA and BioPathNet: unsigned graph models with the same blind spot for nutrients, and BioPathNet ships no weights.
- PMM2 chaperone docking: see step 9.
- Fly and worm screens: they need a laboratory.
