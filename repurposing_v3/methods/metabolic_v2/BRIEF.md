# Brief: Human-GEM extension for CDG and general inherited metabolic disorders, and bypass scoring

Read `shared/COMMON_BRIEF_V2.md` and `shared/SPEC_BENCHMARK_V2.md` first.
The first-program method is in `metabolic/` (read its README, `code/`, `results/`, `PROTOCOL_FROZEN.json`; do not modify it).
Copy what you need into `metabolic_v2/` (code, and the cached Human-GEM files under `metabolic/data/`; do not copy virtual environments).

## Goal

Make the metabolic bypass method cover far more genes and mechanisms, then score every gene of the universe against the nutrient library so that it can be judged on a sealed external test.
You may now use the CDG truth (`shared/truth_set.csv`) and, once it exists, `shared/truth_v2_dev.csv` freely to guide the build.
The only protection against self-deception is that you must prefer general rules to gene-specific patches, and that you log every patch that was motivated by a particular truth row (`extension/MOTIVATED_BY_TRUTH.csv`).

## Stage 1: extend the model (does not need the library or the external truth)

Build a documented, versioned, machine-readable patch of Human-GEM v2.1.1 and an extended model file (SHA-256 recorded).

1. Patch format: `extension/patch.tsv` with one row per addition or correction: id, type (reaction, metabolite, transport, exchange, gpr_fix, cofactor_coupling), identifiers (ChEBI, Rhea, UniProt), stoichiometry and compartments, gene(s), bounds and reversibility, evidence (PMID, Rhea id, UniProt entry), confidence (A: Rhea plus reviewed UniProt; B: literature; C: inferred), rule that generated it.
   `extension/apply_patch.py` applies it to the cached model and writes `build/Human-GEM_cdgx.xml` plus a report.
2. Additions, in priority order (a principled, reviewable scheme; semi-automated additions from Rhea and UniProt catalytic-activity annotations are welcome, with compartment logic and manual review of the high-value ones):
   a. Nutrient and metal uptake gaps: L-fucose, N-acetylglucosamine, glucosamine, N-acetylneuraminic acid (sialic acid), N-acetylmannosamine, N-acetylgalactosamine, ribitol, 1,5-anhydroglucitol, Mn2+ and other trace metals, and any other uptake gap you find for the nutrient classes in `shared/library_v2/L_nutr.csv` once it exists.
      Annotate each uptake route with a plausibility class: `known_transporter` (gene list), `passive_or_pinocytosis`, `gapfilled_unknown`.
      Replace the first program's unlabelled gap-fill by these labelled routes, and keep a switch that disables the gap-filled ones.
   b. Pathways of the CDG genes that are absent from Human-GEM (64 of 198): O-mannosylation (POMT1/2, POMGNT1/2, B3GALNT2, POMK, FKTN, FKRP, ISPD/CRPPA, TMEM5/RXYLT1, B4GAT1, LARGE1/2), O-fucosylation (POFUT1/2, B3GLCT, GXYLT1/2, XXYLT1), GPI-anchor genes, dolichol-cycle genes, N-glycan processing genes and nucleotide-sugar and metal transporters (the SLC35 family, TMEM165, SLC39A8, SLC30A10, ATP2C1).
      For genes whose function is not a metabolic reaction (trafficking, complex assembly, V-ATPase assembly), do not invent reactions: list them in `extension/unmodelable_genes.csv` with a category.
   c. Gene-protein-rule corrections that the first program listed (PIGP, PIGY and PYURF as isozymes of the GPI-GlcNAc transferase, ALG12 for Dol-P-Man synthase, and any others you find), with the evidence.
   d. A 1,5-anhydroglucitol module (uptake, hexokinase phosphorylation to 1,5-anhydroglucitol-6-phosphate, SLC37A4 and G6PC3 dependent dephosphorylation in the ER) with 1,5-anhydroglucitol-6-phosphate as a dead-end metabolite when G6PC3 or SLC37A4 is lost.
   e. Optional switch `cofactor_coupling`: couple reactions to their catalytic cofactors with a tiny stoichiometric usage (metals and vitamin-derived cofactors from UniProt COFACTOR comments; the first program's `cofactors/data/uniprot/` has the 198 CDG entries, and you may fetch more from `rest.uniprot.org`), so that loss of a cofactor transporter or biosynthesis gene removes the dependent reactions and supplementing the cofactor or its precursor can restore them.
      Verify that wild-type solutions do not change when the cofactors are available.
3. Quality gates: mass and charge balance of every added reaction, a check that each added reaction can carry flux in at least one medium, Human-GEM metabolic tasks unchanged in the wild type, unit tests (known-answer cases such as MPI with mannose, PGM1 with galactose), and a coverage report: for the 198 CDG genes and for the whole universe, how many genes are now modelled, how many have a lost objective, and which remain unmodelable and why.
4. Write `extension/EXTENSION_REPORT.md`, freeze the extension (`extension/EXTENSION_FROZEN.json` with SHA-256 of the patch, the code and the output model), and send `main` a short message with the numbers.
   Then continue to Stage 2 if `shared/library_v2/LIBRARY_FROZEN.json` exists; otherwise stop and wait for a message (the coordinator will resume you).

## Stage 2: score the universe (needs the frozen library; use dev truth for tuning)

1. Objectives: define, before looking at the dev truth, one general objective set for any gene (the Human-GEM metabolic tasks plus a fixed list of product metabolites: nucleotide sugars, ATP and GTP, amino acids, lipids, cofactors, dolichol-linked intermediates, biomass).
   The first program used glycosylation precursors only; the general set is needed for non-CDG disorders.
2. States: knockout and 10% residual activity, with and without isozyme buffering (use the first program's strict mode as primary).
   A gene with no lost objective gets no scores (tied at the minimum).
3. Supplement screen over `L_nutr` (every library member that has an uptake route in the extended model; labelled gap-filled routes are allowed but flagged and have lower rank on ties).
   The earlier screen did about 2e5 LPs for 52 genes; the universe is about 30 times larger, so use a shadow-price (reduced cost) pre-screen per gene and objective with all uptakes closed to shortlist, then verify the shortlist by full LPs at the cap.
   Keep CDG_WORKERS at 3.
4. Score: restored fraction of the lost objectives (mean), with deterministic tie-breaks: true bypass above trivial end-product rescue, labelled known-transporter routes above passive and above gap-filled, then fewer side effects.
5. Deliver `results/scores_long.csv.gz`, `results/scope.json`, `results/hits.csv` (CDG genes, with the first-program schema), run `shared/harness/score.py` on the dev truth for `results/benchmark_dev.csv`, and report in the README the dev numbers with leave-one-gene-out where you tuned anything.
   Also report separately the effect of each extension (a, b, c, d, e) on dev recall, so that the contribution of each is visible.
6. Freeze: `PROTOCOL_FROZEN.json` and `FREEZE_STATEMENT.md` (SPEC section 7), then `SendMessage` to `main`.
   You may not change anything after the freeze.

## Notes

- Flux balance analysis cannot find suppressors, so inhibitor and substrate-reduction logic is not part of this task (a later task will use your frozen extended model).
- Reproducibility: `run_all.sh`, pinned environment, solver versions, seeds, and a test from a clean copy.
- Time-box Stage 1 to about 4 hours and Stage 2 to about 3 hours of wall time; report what you did not reach.
