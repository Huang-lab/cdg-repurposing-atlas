# Accumulation module: substrate reduction and by-product blocking (version 1.0)

Frozen on 20 Nov 2026 (see `PROTOCOL_FROZEN.json`).
No sealed label was read or requested (see `FREEZE_STATEMENT.md`).
A hit is a hypothesis, never a recommendation.

## What it does

Flux balance analysis cannot find suppressors, because an inhibition never raises a maximised flux.
This module asks instead how much of a metabolite is forced to pile up when a gene is lost, and how much a lever lowers that pile-up.
For each of the 723 universe genes it works in the frozen extended Human-GEM (`metabolic_v2`, SHA-256 in `data/model/EXTENSION_FROZEN.json`):

1. State: strict knockout of the gene (10 % residual activity when the knockout allows no growth; this affects 116 genes).
2. Forced inputs: the 20 amino acids, glucose, galactose, fructose, mannose, two fatty acids and inositol are taken up at a declared level, and the hexokinase side activity on 1,5-anhydroglucitol is obligatory.
3. Disposal: only physiological end products may leave the cell; gene-free enzymatic reactions that the wild type does not need are closed.
4. Accumulation test: for each non-hub reactant of the lost reactions, the minimum sink flux that the forced inputs make unavoidable, minus the same quantity in the wild type.
5. Levers: flux-carrying reactions on the carbon path to the accumulating metabolite (up to 6 steps), as isozyme groups, inhibited by 100 % and 50 %; benefit is the relative reduction of the accumulation; tolerability is the growth that the wild type keeps under the same inhibition.
6. Drugs: ChEMBL inhibitor-like mechanisms mapped to `L_drug`; strict rule (a drug must hit every isozyme of the group).
7. Score: `1000 * benefit + 100 * tolerated + 10 / steps + 4 * max_phase / 4 + 1 / n_model_targets`, best lever per (gene, drug).

The full declared rule, with every parameter, is `PROTOCOL.md`.
Truth-motivated items are in `MOTIVATED_BY_TRUTH.csv`; deviations from the brief are in `DEVIATIONS.md`.

## Result on the dev truth

Verdict of the shared scorer (amendment 1 gates): **not validated**, on both views below.
The approach is not validated on dev, and it reaches only a handful of genes.

| view | covered positives | MPR (95 % CI) | gain over the gene-shuffle null | gain without the worst cluster | gain without the two best clusters | top-10 recall | popularity MPR |
| --- | --- | --- | --- | --- | --- | --- | --- |
| dev rows of the declared class (`results/benchmark_dev_declared_class_summary.md`) | 25 of 49 | 0.440 (0.342 to 0.500) | +0.058 | +0.039 | +0.021 | 0.12 | 0.322 |
| every covered dev positive, scorer default (`results/benchmark_dev_summary.md`) | 73 of 246 | 0.479 (0.447 to 0.500) | +0.020 | +0.014 | +0.007 | 0.04 | 0.220 |

- Recovered rows (3 of the 25 covered rows of the declared class, `results/recovered_rows.csv`): HGD with nitisinone (rank 1 of 11,155, lever HPD, one reaction step from the accumulating homogentisate), and G6PC3 and SLC37A4 with empagliflozin (top 7-way tie with the other SGLT inhibitors, lever: the sodium-glucose cotransporter family on the 1,5-anhydroglucitol uptake route; this attribution is a truth-motivated patch).
- Gain by disorder cluster: HGD 35 %, G6PC3 33 %, SLC37A4 33 %, the other ten clusters about 0.
  So the gene-specific gain stands on three pairs, and the upper bound of the MPR interval is exactly 0.5 because only three of 13 clusters carry information.
- Missed (covered, unscored): ABCG5 and ABCG8, LDLR and APOB (ezetimibe, bempedoic acid, lomitapide), GBA1 and NPC1 and DHDDS (miglustat, eliglustat, venglustat), APRT (allopurinol, febuxostat), AGXT (stiripentol), MMUT, MMAA, MMAB and MCEE (metronidazole), SRD5A3 (atorvastatin), PMM2 (govorestat).
- The popularity baseline is better than the module on the declared class (MPR 0.322 against 0.440), because ezetimibe and miglustat recur across dev clusters; the module beats the adjacency baseline (0.500).
- Contraindicated pairs: only one is covered in the declared class, so the safety gate is not assessable there.

## Universe summary (`results/universe_summary.json`, `results/accumulation_by_gene.csv`, `results/levers.csv`)

- 723 genes screened; the knockout was used for 607 and the 10 % residual state for the 116 genes whose knockout allows no growth.
- 53 genes have at least one metabolite that is forced to pile up (77 metabolite records); 5 of them (FAH, FH, G6PC3, HGD, SLC37A4) have a beneficial lever that some drug inhibits under the strict rule, 6 under the relaxed rule (KYNU, lever IDO1 or TDO2 or IDO2).
- 690 levers were evaluated, 9 are beneficial; 31 (gene, drug) pairs over 15 drugs are scored; all other pairs are unscored.
- CDG genes: 162 of the 198 are in the screened universe; 4 have an accumulating metabolite (G6PC3, SLC37A4, GALK1 galactose, MPI mannose 6-phosphate) and 2 have scored pairs (G6PC3, SLC37A4); `results/hits.csv` lists them.
- Credible by construction: nitisinone for HGD and for FAH (tyrosine catabolism blocked after the HPD step).
  Not credible without further work: nitisinone for FH (fumarate fed partly by tyrosine catabolism; the pair disappears when the forced load is halved).

## Sensitivity (`results/sensitivity.md`)

- Forced-input level halved or doubled, tolerability threshold 0.80 or 0.95, lever depth 4, relaxed isozyme rule: the same three rows are recovered and the verdict does not change.
- Halved forced input removes FH (30 pairs); the relaxed rule adds KYNU (33 pairs).
- Depth 2 (the brief's two steps) loses G6PC3 (the 1,5-anhydroglucitol uptake route is three steps from 1,5-anhydroglucitol 6-phosphate in the ER) and the gain without the two best clusters becomes negative.
- The forced-input variants were run for the dev genes and the genes that accumulate in the primary run (116 genes); other genes keep their primary scores, which affects only the gene-shuffle null.

## What the method cannot see

- Lysosomal storage by glycosphingolipids: Human-GEM lumps them into pools, joins the lysosome and the cytosol by gene-free lipid transports, and has no forced turnover.
  A test with forced lysosomal turnover in the sphingolipid subsystems (not adopted, `DEVIATIONS.md`) made GM2, globotriaosylceramide and sulfatide pile up but gave GBA1 no accumulation and no drug-addressable lever.
- Accumulation that is forced by kinetics rather than stoichiometry: sorbitol, galactitol, 2,8-dihydroxyadenine, oxalate.
- Cholesterol absorption and lipoproteins (familial hypercholesterolaemia, sitosterolaemia), gut flora (metronidazole), organ-level pharmacology (renal handling of 1,5-anhydroglucitol by SGLT inhibitors).
- Toxic overflow products: only the accumulating metabolite itself is a target, not a downstream product.
- Drugs without a ChEMBL inhibitor-like mechanism (stiripentol), paralog expression (strict rule), activators and chaperones.
- A gene without an accumulating metabolite receives no score; for 670 of the 723 genes the model finds none.

## Verified and inferred

Verified (re-derived from saved files or tested):
- The wild-type maximum growth equals the first program's value (0.12963) and the wild type refuses no forced input (`tests/`).
- HGD accumulates homogentisate (0.0538) and HPD is the lever (benefit 1 at 100 %, 0.5 at 50 %); SLC37A4 and G6PC3 accumulate 1,5-anhydroglucitol 6-phosphate (0.005).
- The result of a gene does not depend on the order of processing (a test), and a rebuild of the core pipeline in a clean copy of this directory reproduces 17 output files byte for byte, including `scores_long.csv.gz` (`results/clean_copy_check.txt`, `logs/clean_copy_run.log`; the tie order of `hits.csv` was fixed after that rebuild and `make_results.py` was rerun in both directories; 14 tests pass in both).
- The dev numbers above come from the shared scorer, with 10,000 resamples and permutations.

Inferred: the biology of every accumulation (a model hypothesis), the drug-target links beyond the ChEMBL mechanism text, and that nitisinone's effect in FAH deficiency follows from the model.

## Commands

```
./run_all.sh              # full run, including the sensitivity variants of the forced-input level (about 40 minutes on a lightly loaded machine)
CORE=1 ./run_all.sh       # core only: screens, tolerability, scores, dev benchmark, tests
.venv/bin/python -I -m unittest discover -s tests -v     # 14 tests
bash code/score_dev.sh    # dev benchmark with the shared scorer
.venv/bin/python -I code/freeze_protocol.py             # write PROTOCOL_FROZEN.json
```

Environment: Python 3.12, `requirements.lock.txt` (cobra 0.32.1, highspy 1.16.0, numpy 2.5.5, scipy 1.18.1) and `harness/requirements.lock.txt` for the scorer.
At most three worker processes with `OMP_NUM_THREADS=1`; a full screen of the universe takes about 5 minutes on an idle machine.

## Data sources

| source | retrieved | use |
| --- | --- | --- |
| frozen extended Human-GEM `metabolic_v2/build/Human-GEM_cdgx.xml`, `patch.tsv` | 20 Nov 2026 (copy) | model |
| ChEMBL REST API, mechanism and target endpoints (7,561 mechanisms) | 20 Nov 2026 | drug-target links |
| ChEMBL release 37 `chembl_uniprot_mapping.txt` | 19 Nov 2026 (copy) | target to UniProt |
| Human-GEM v2.1.1 gene, metabolite and reaction tables | 19 Nov 2026 (copy) | gene symbols, formulas |
| `shared/library_v2` (`L_drug.csv`, `gene_universe.csv`), `shared/truth_v2_dev.csv`, `truth_cdg33_mapped.csv`, `harness/score.py` | read in place | library, dev truth, scorer |

SHA-256 of every input is in `data/manifest.tsv`; hosts contacted are in `network_hosts.md`.

## Files

- `results/scores_long.csv.gz` (primary, strict rule), `results/scores_long_relaxed.csv.gz` (sensitivity), `results/scope.json`, `results/universe_genes.txt`, `results/hits.csv` (CDG genes, first-program schema).
- `results/benchmark_dev.csv` (scorer output, default view), `results/benchmark_dev_declared_class_pairs.csv`, summaries as `.md` and `.json`, `results/recovered_rows.csv`, `results/scored_pairs_vs_dev_truth.csv`, `results/sensitivity.md`.
- `results/levers.csv`, `results/accumulation_by_gene.csv`, `results/universe_summary.json`.
- `PROTOCOL.md`, `MOTIVATED_BY_TRUTH.csv`, `DEVIATIONS.md`, `network_hosts.md`, `run_all.sh`, `tests/`, `exploration/` (scratch scripts of the design phase, not part of the pipeline), `results/clean_copy_check.txt` and `code/compare_clean_copy.sh` (reproducibility check), `results/gain_by_cluster.csv`.
