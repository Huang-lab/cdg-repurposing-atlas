# metabolic_bypass_v2: extended Human-GEM bypass screen

Method version 2.0, frozen on 20 Nov 2026.
A hit is a hypothesis, never a recommendation.

## What it does

1. Stage 1 extends Human-GEM v2.1.1 with a reviewable patch (`extension/patch.tsv`, report in `extension/EXTENSION_REPORT.md`, hashes in `extension/EXTENSION_FROZEN.json`).
2. Stage 2 knocks out each gene of the Stage 2 gene set (strict mode: all reactions whose GPR names the gene) and finds the objectives that are blocked (maximum at most 5 % of wild type) among 88 general objectives (glycosylation precursors, glycan products, nucleotides, amino acids, lipids, cofactors, biomass; `code/protocol_v2.py`).
3. Every nutrient-library species that maps to an exchange of the model (`code/map_library.py`; 894 of 1,613 L_nutr items by ChEBI, equivalence group, metal group or name) is tested alone at a cap of medium plus 15 times the objective flux; exact group testing finds every restoring species.
4. Score = mean restored fraction over the gene's blocked objectives, with tie-breaks for true bypass over end-product rescue and known transporter over Human-GEM gene-free route over gap-filled route (`code/assemble_v2.py`).

## Results

- 723 genes attempted (`results/universe_genes.txt`), 197 with a blocked objective, 81 with at least one restoring species, 6,732 scored pairs (`results/scores_long.csv.gz`).
- CDG hits (`results/hits.csv`): 51 rows over 10 genes (CAD, PGM1, GNPNAT1, GFPT1, GALE, UGDH, MPI, PMM2, PAPSS2, GFUS); the new pathway genes (FKRP, CRPPA, POMK, SLC39A8, TMEM165, DHRSX and others) now have blocked objectives but no single nutrient restores them in a flux model.
- Dev benchmark (`results/benchmark_dev_summary.md`, shared scorer, truth_v2_dev plus CDG-33): 92 of 246 positives covered; MPR 0.473 (95 % CI 0.439 to 0.494), cluster-balanced MPR 0.441; gene-specific gain over the shuffle null +0.026, +0.021 after leaving out any one cluster, +0.016 after dropping the two most influential clusters; top-1 recall 0.033 (3 of 92), top-10 0.054; popularity baseline MPR 0.185 and adjacency 0.399 both beat the method; scorer verdict "partly validated" (G2 and G4 met, G3 not met).
  With the CDG-33 rows alone the verdict is "inconclusive (power)" (MPR 0.300 over 10 covered positives).
- The only external-dev positive ranked near the top is PNPO with pyridoxal (and pyridoxal 5'-phosphate); the other top ranks are the CDG textbook bypasses (MPI mannose, PGM1 galactose, GFUS fucose, CAD uridine).

## Tuning (leave-one-cluster-out)

Two weights were tuned on dev only (`code/tune_dev.py`, `results/tuning_loco.json`): gap-filled-only species weight (1 or 0) and end-product rescue weight (1 or 0.5).
In-sample MPR 0.4730 for the default (1, 1) against 0.4784 without gap-filled routes; the trivial weight changes nothing; the LOCO choice was the default in 35 of 36 clusters and the LOCO MPR is 0.4784.
The frozen protocol uses the untuned default (1, 1), which is also the setting declared before any dev score.
No popularity feature is used; scope.json does not set `unlisted_score` (no contraindication model).

## Contribution of each extension on dev (inferred from hit provenance, not from ablation reruns)

- a (uptake and metals): GFUS with L-fucose (rank 1) exists only through the gap-filled fucose uptake; without group a it would be unscored.
- b (absent pathways), c (GPR corrections), d (1,5-AG module): they add blocked objectives for some of the 28 newly modelled CDG genes but no dev positive gains a rank; T13 FKRP with ribitol stays unscored because a missing transfer step cannot be bypassed in flux balance.
- e (cofactor coupling): not part of the frozen scores; with coupling, SLC39A8 and TMEM165 loss blocks Mn-dependent matriglycan, but Mn cannot restore it in strict mode because the only import or Golgi route is removed.
Ablation reruns of the screen were not done (budget and machine load); this section is an inference.

## What the method cannot see

Kinetics and substrate augmentation (galactose for SLC35A2, fucose for SLC35C1, Mn for SLC39A8 and TMEM165, ribitol for FKRP), cofactor-responsive enzyme variants (B12, folate, thiamine responsiveness), toxicity and contraindication, drugs, trafficking and assembly genes, tissue specificity, and dose.
Most dev positives (cobalamin, folate, urea-cycle, branched-chain and peroxisomal disorders) fall in these blind spots or in genes without a blocked objective, so they tie at chance.

## Reproduce

`./run_all.sh` (CPU only, at most 3 workers; Python 3.12 with `requirements.lock.txt`; scorer environment from `shared/harness/requirements.lock.txt`).
Data sources and SHA-256 are in `data/manifest.tsv`; hosts in `network_hosts.md`; deviations in `DEVIATIONS.md` (including the coordinator-completed screen tasks, `COORDINATOR_NOTE_screen_stall.md`).
Exact command that regenerates the scores from the screen checkpoints: `.venv/bin/python -I code/screen_v2.py primary && .venv/bin/python -I code/assemble_v2.py primary --genes-file build/stage2_genes_symbols.txt`.
