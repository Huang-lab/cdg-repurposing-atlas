# Brief: PMM2 pharmacological chaperone triage behind a benchmark

Read `shared/COMMON_BRIEF_V2.md` first.
The sealed external truth of `SPEC_BENCHMARK_V2.md` does not apply to this task, because chaperones for PMM2 have their own small benchmark, but the same discipline does: a benchmark gate is fixed before any screening, and a screen that does not pass is reported as "not validated".
Compute budget for this task: up to 5 cores and 12 GB of memory, up to 6 hours of wall time, 30 GB of disk.

## Goal

Find out whether a structure- or ligand-based triage can recover published PMM2 stabilisers and activators better than property-matched decoys; if it can, screen approved and clinical-stage drugs for PMM2 stabilisers (hypotheses for the common destabilised missense variants such as F119L and R141H, and for dimer-interface variants); if it cannot, say so plainly.

## Stage 1: benchmark (do this first, and freeze it before any library screen)

1. Collect the published actives, with provenance (PMID or DOI, the table or figure, and the SMILES or structure you derived, with how you derived it):
   - The 2017 differential scanning fluorimetry screen of about 10,000 compounds: Yuste-Checa et al., Hum Mutat (eight compounds that raise PMM2 thermal stability, one of them optimised).
   - Celastrol and other proteostasis regulators (Vilas et al. 2020, Hsp90 route), noting that these are indirect.
   - Beta-glucose-1,6-bisphosphate (a substrate-like activator that closes the cap domain and stabilises PMM2; Monticelli et al. 2019).
   - Anything in Segovia-Falquina et al. 2022 and the later literature that names a small molecule that stabilises or activates PMM2 or its variants, and the aldose-reductase inhibitors that raised PMM2 activity (epalrestat and others from the 2019 worm and fibroblast work) with the caveat that their mechanism is not binding to PMM2.
   Record, for each, the assay (thermal shift, activity, cell-based), the variants tested and the effect size.
   Use only open full text; if a figure holds the structure, read the image and redraw the SMILES carefully, and flag the confidence.
2. Collect structural inputs: PDB entries of human PMM2 (for example complexes with Glc-1,6-bisphosphate or substrate analogues), the dimer interface, active-site and cap-domain residues, and the AlphaFold model; map the positions of the common pathogenic variants (F119L, R141H, D65Y, V231M, P113L and others from UniProt natural variants or ClinVar).
3. Build property-matched decoys for every active (50 per active, from the approved and clinical-stage compounds in `shared/library_v2/L_drug.csv` once it exists, otherwise from the Broad Drug Repurposing Hub public download), matched on molecular weight, logP, hydrogen-bond donors and acceptors, rotatable bonds and formal charge, with a maximum Tanimoto similarity of 0.35 to any active, and with known PMM2 stabilisers removed.
4. As a second, independent test of the method class, add an external set: ligands with deposited structures that act as pharmacological chaperones of other enzymes (for example glucocerebrosidase, alpha-galactosidase, acid alpha-glucosidase, hexosaminidase A, phenylalanine hydroxylase), with property-matched decoys, so that enrichment can be measured on more than ten actives.
5. Fix, in `PROTOCOL.md` and with a SHA-256 before any screen, the candidate scoring strategies (for example: docking into the active site and into the dimer-interface pockets with an engine that installs cleanly with uv on macOS arm64; shape and pharmacophore similarity to the known actives; a consensus), the metrics (AUROC and early enrichment at 1% and 5% with bootstrap intervals over actives), and the gate: AUROC with the 95% interval above 0.5 and enrichment factor at 5% of at least 2, on the PMM2 actives and on the external set separately.
   Only third-party code that you have read and that comes from a pinned release may run.
   If no docking engine can be installed safely, use ligand-based methods only and say so.

## Stage 2: screening (only the strategies that pass the gate)

1. Screen the approved and clinical-stage library (`shared/library_v2/L_drug.csv`, or the Repurposing Hub if the library is not yet frozen), after standardising structures (largest fragment, neutralise, tautomer, 3-D conformers).
2. Rank, cluster by scaffold, flag promiscuous and PAINS-like compounds, flag compounds with known toxicity at the likely dose, and annotate each top hit with the pocket and the variants it could plausibly help.
3. If no strategy passes the gate, do not screen; write what the benchmark showed, why (too few actives, chemotype bias, assay mismatch), and what data would be needed.

## Deliverables

`README.md` (exact commands, environment lock, versions, dates), `PROTOCOL.md` and its hash, `benchmark/actives.csv` with provenance, `benchmark/decoys.csv`, `benchmark/external_actives.csv`, `results/benchmark_results.csv`, `results/screen_hits.csv` (only if a strategy passed, with an explicit "not validated" label otherwise), `DEVIATIONS.md`, `run_all.sh` and tests.
Final report at most 500 words, and say clearly whether the approach is validated.
