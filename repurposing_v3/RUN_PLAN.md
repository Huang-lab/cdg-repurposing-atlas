# Run plan after the validated-methods program

The order follows dependencies: bench evidence first, because no model can replace it.

1. Bench tests of the nutrient leads (`validation_package/validation_package.md`, `assay_matrix.csv`, `manganese_plan.md`).
   Start with the controls (MPI with mannose as positive, PMM2 with mannose as negative, CAD with uridine, SLC35A2 with galactose, SLC39A8 with manganese), then GFPT1 and GNPNAT1 with N-acetylglucosamine, galactose and sialic acid, CAD with cytidine and uracil, and the Mn-dependent glycosyltransferase genes with manganese after a manganese-limitation measurement.
   Every go or no-go rule is written in advance in the plan.
2. Widen the nutrient library (sialic acid, glucosamine, nucleoside precursors, more vitamers), refit the ranker with the same procedure, and confirm on treatment data that no block has seen (new GeneReviews chapters, Orphanet treatment statements, newly published Treatable-ID entries).
   A confirmation needs a new sealed block; blocks A and B are spent.
3. Add a safety layer to the nutrient ranker: the criterion G5 is not met, and a contraindication model trained on the 288 contraindicated pairs is the obvious next test.
4. Drug side: do not rank drugs with any model in this folder.
   Keep the literature-based tiers; test miglustat in DHDDS first; consider fly or worm modifier screens.
5. Lock the release: apply the v1.0.1 patch of the earlier software release, put this folder under git with a CI job that reruns the scorer tests and `verify_freeze.py` on every method.
6. Keep the atlas current: after any change to the hit table or the nutrient library run `bash atlas/run_atlas.sh`, check the 88 tests, the route-quality tables and the overflow check, and review the new tier A leads by hand before they are shown to anyone.
   Add the trial and negative-result tables of the evidence table to the atlas when they exist.
7. If a drug-side method is rerun or a new one is added, rebuild the Other methods tab with `bash atlas/run_atlas.sh`; the first-program tables in `atlas/inputs/other_methods/` are refreshed with `atlas/code/prepare_other_methods_inputs.py`, which needs the build tree.
   Do not read a drug list of a method that did not pass the sealed test as a recommendation.
8. Refresh the links before the atlas or the deck goes to anyone: run `atlas/code/verify_references.py` and `atlas/code/fetch_literature.py` (they need a network; commands are in `atlas/inputs/sources/README.md`), look at the sources with status fail or blocked in `atlas/inputs/sources/checks.csv`, and rebuild with `bash atlas/run_atlas.sh`.
   A moved page is fixed in `references.csv`; the builder stops on a failed check.
