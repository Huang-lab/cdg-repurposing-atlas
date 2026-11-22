# Deviations (accumulation_v2)

- 20 Nov 2026, design: the brief reads the "sink test" as the maximal flux into a temporary sink.
  That quantity measures how much of a metabolite the network can produce, not whether it lost its outlet, and it is the same in the wild type and in a state that blocks only the consumption of the metabolite.
  The accumulation test is therefore the minimum sink flux that forced inputs make unavoidable (`PROTOCOL.md`, section 3), which is the brief's step 3.
- 20 Nov 2026, design: the brief proposes forced uptake of the precursor at a fixed lower bound.
  With a hard bound, a lever that cuts the uptake route makes the problem infeasible; the forced inputs are therefore soft (a slack with a cost above that of the sink), and the refused input is the displaced load.
- 20 Nov 2026, design: disposal is restricted to physiological end products, and orphan enzymatic reactions that the wild type does not need are closed; neither is in the brief, and both were added because Human-GEM has exchange reactions and gene-free reactions for many intermediates that would otherwise remove every accumulation.
- Lever depth 6 instead of 2 (see `MOTIVATED_BY_TRUTH.csv`); the depth-2 result is reported as a sensitivity analysis.
- Residual-activity state (10 %) not computed: lean version, knockout only.
- Not implemented from the brief: forced production (c) coupling to a product that must still be made, and promiscuous-enzyme side reactions other than the 1,5-anhydroglucitol one.
- Drug mapping uses ChEMBL drug-mechanism records only (no activity-based links, no Open Targets, no DGIdb).
- The universe file lists 723 genes, not about 630 as the brief says; all 723 were screened.
- The scorer ignores `mechanism_classes` in `scope.json`; the primary benchmark file follows the scorer's default and a second file filters the dev truth to the declared class.
- 20 Nov 2026, order of work: a preliminary dev score of the knockout-only scores was computed and read (declared class: 3 of 25 rows recovered, MPR 0.440) before the 10 % residual fallback was added.
  The fallback was added for a label-free reason (116 knockout states have zero growth, so the growth floor is undefined) and changed no dev row; the verdict was the same before and after.
- 20 Nov 2026, explored and not adopted: forced lysosomal turnover (a basal flux of 0.001 through the 26 lysosomal sphingolipid reactions) was tried on GBA1, HEXA, GLA, GLB1, GALC, ARSA and ASAH1 (`exploration/explore10.py`).
  GM2, globotriaosylceramide, sulfatide and ceramide piled up, but GBA1 did not (glucosylceramide leaves the lysosome through a gene-free reversible transport) and no accumulating metabolite had a drug-addressable lever within the search depth.
  The test was suggested by the GBA1 and NPC1 dev rows; it would have added several arbitrary assumptions (which reactions, which flux, closing gene-free lipid transports), so it was dropped.
- 20 Nov 2026, determinism: the first complete knockout screen ran before every gene was started from a cleared simplex basis; it was discarded and the screens were rerun with a fresh start per gene and a separate LP for the wild-type baselines, so that results do not depend on worker scheduling (the rerun gave the same 53 accumulating genes and the same 31 scored pairs).
- 20 Nov 2026, sensitivity runs: a full-universe run for each forced-input level was started and stopped by pid after 21 minutes (the machine load had risen to about 30); the variants were rerun for the 116 genes that occur in the dev truth or accumulate in the primary run, and the other genes keep their primary scores.
  A gene that accumulates only at another forced level, and is not in the dev truth, is therefore not seen by the variants.
- Files copied from the first program (`hgem_core.py`, `cdgx_core.py`, `agents.py`, `annotate.py`) were not needed and were removed; the ChEMBL mapping is re-implemented in `code/build_drug_targets.py` with a bulk download of the mechanism records instead of the per-target calls of `agents.py`.
