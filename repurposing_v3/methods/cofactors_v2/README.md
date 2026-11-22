# Cofactor, vitamin, metal and transport sweep v2 (method `cofactor_sweep_v2`)

This folder turns the first-program annotation sweep (`../cofactors/`) into evidence layers for every gene of the frozen universe (Stage 1) and an additive score over the frozen `L_nutr` (Stage 2a, default untuned weights).
Stage 2b added four dev-motivated rules, tuned the weights by leave-one-cluster-out on the external dev truth, and froze the method (`PROTOCOL_FROZEN.json`, `FREEZE_STATEMENT.md`).
A hit is a hypothesis, never a recommendation.
Rules are in `PROTOCOL_V2.md`; deviations in `DEVIATIONS.md`; hosts in `network_hosts.md`.
No truth file was read in Stage 1.
In Stage 2a only the CDG-33 mapped truth was read, by the shared scorer, and one rule (V2-5, metal atoms and salts) was written because of it (`MOTIVATED_BY_TRUTH.csv`).

## Reproduce

```bash
./run_all.sh                    # offline from data/ (about 1 minute)
CDG_REFETCH=1 ./run_all.sh      # also fetches UniProt entries for genes added to the universe
```

`run_all.sh` builds the pinned environment (`requirements.in`, `requirements.lock.txt` with hashes, Python 3.12 through `uv`), writes the universe, runs the rule tests, extracts disease variants, fills missing AlphaFold models, builds every layer, reruns the first-program code with and without the direction rule, writes the safety flags, runs all tests, writes `data/MANIFEST.tsv` and runs ruff.
It was tested from a clean copy (code, lock and data only) inside `build/clean/` during Stage 1: all Stage 1 outputs were byte-identical (not repeated after Stage 2a).

Individual steps (Python always in isolated mode):

```bash
.venv/bin/python -I code/fetch_v2.py universe|uniprot|humsavar|clinvar|alphafold
.venv/bin/python -I code/layers.py variants    # build/variants.json, build/structure_targets.txt
.venv/bin/python -I code/layers.py all         # results/stage1/*
.venv/bin/python -I code/direction_rerun.py    # rule D1 on the first-program hits
.venv/bin/python -I code/safety.py             # results/stage1/safety_flags.csv
.venv/bin/python -I code/score_v2.py           # Stage 2a scores, scope, hits
.venv/bin/python -I -m pytest -q tests/        # 17 tests
```

## Data sources (retrieved 2026-11-19 unless stated)

| source | use | version |
|---|---|---|
| UniProtKB REST, 3,369 entries for the 3,395 frozen-universe genes | cofactor, binding, catalytic activity, pathway, function, keywords, sequence | release 2026_04 |
| Rhea `rhea-reactions.txt.gz`, `rhea-directions.tsv` (ftp.expasy.org) | reaction sides in equation order | files dated 2026-11-04 |
| UniProt `humsavar.txt` | LP/P missense | 2026_04 |
| ClinVar `variant_summary.txt.gz` | P/LP missense SNVs | file dated 2026-11-16 |
| AlphaFold DB (API and PDB files) | 3-D distances for 421 accessions | as served |
| ChEBI `chebi_lite.obo.gz`, CTD bulk files | copied from the first program | chebi/257; CTD report 2026-10-29 |
| EFSA UL overview PDF | safety flags | version 11, August 2025 |
| Human-GEM 2.1.1 `genes.tsv` (from `../metabolic/data/`) | interim universe only | 2.1.1 |

Every file, with size, SHA-256, URL and time, is in `data/MANIFEST.tsv`.

## CTD terms

The CTD bulk-file header states that publications using CTD data must cite CTD, online applications must hyperlink to CTD pages, users must notify CTD of their use, and must give CTD periodic access to the publication (header text in `data/ctd_terms/`).
No notification was sent, because this project sends nothing about itself outside; the coordinator should meet these terms before publication.

## Stage 2b results (frozen tuned weights, `results/`)

Dev benchmark from the shared scorer (`results/benchmark_dev_summary.md`; dev truth plus CDG-33; 133 of 246 positives covered, 38 contraindicated covered):

| version | MPR (95% CI) | cluster-balanced MPR | top-10 recall | contraindicated vs positive, p | verdict on dev |
|---|---|---|---|---|---|
| Stage 2a untuned (`benchmark_dev_untuned_stage2a_*`) | 0.397 (0.354 to 0.441) | 0.353 | 0.188 | 0.0175 | partly validated |
| frozen tuned, in sample | 0.359 (0.301 to 0.403) | 0.308 | 0.248 | 0.003 | partly validated |
| frozen rules, leave-one-cluster-out weights (`results/tuning_report.json`, local re-implementation) | 0.363 | 0.321 | 0.256 | MPR of contraindicated 0.514 | |

Baselines on dev: popularity MPR 0.211 (better than the method, one-sided p 0.9999 for the method being better); adjacency MPR 0.430 (the method is better, difference -0.071, 95% CI -0.105 to -0.020, p 0.002).
Gene-shuffle p is 1e-4, so the score carries gene-specific signal; the gap to popularity is the shared-nutrient prior (carnitine, folinic acid, betaine, cholate for many disorders) that this mechanistic score does not model on purpose.
The leave-one-cluster-out estimate is computed with the final rules, which were themselves written after reading dev misses, so it is optimistic for the rules (it is honest only for the weights).

## Stage 2a results (default weights, superseded)

| file | content |
|---|---|
| `scores_long.csv.gz` | 13,219 listed pairs for 2,522 of 3,378 attempted genes |
| `score_components.csv.gz` | every component and evidence note per listed pair |
| `scope.json`, `universe_genes.txt` | scope: L_nutr; cofactor, transport and product classes; 3,378 genes |
| `hits.csv` | CDG gene-mechanism rows, top 10 per row with equivalence groups collapsed, with `limiting_evidence` |
| `benchmark_dev_*` | shared scorer on `truth_cdg33_mapped.csv` (smoke test, not a skill estimate) |

CDG-33 smoke test: 10 of 22 positives covered (the 12 others are drugs outside `L_nutr`); MPR 0.303 (95% CI 0.154 to 0.446), gene-shuffle p 0.0019, top-10 recall 0.30, top-25 0.40; verdict inconclusive (power).
By class: cofactor or vitamin responsive n = 3, MPR 0.171, top-10 0.33; product replacement or bypass n = 7, MPR 0.359, top-10 0.29.
Hit at top ranks: SLC35A2 galactose, SLC35C1 fucose (precursor of the transported nucleotide sugar), SLC39A8 and TMEM165 manganese (transport); missed (unscored): MPI mannose, PGM1 galactose, GFUS fucose, TMEM165 galactose, CAD uridine, FKRP ribitol.
The in-sample popularity baseline (MPR 0.152) is better, as expected when it is built from the same 10 pairs.

## Stage 1 results (`results/stage1/`)

| file | content | key numbers |
|---|---|---|
| `evidence_v1kinds_long.csv.gz` | first-program evidence kinds for every universe gene, tier 1 to 7 | 18,798 records; 1,322 genes with a family record of tier 1 to 5; 5,632 CTD expression-only records at tier 7 |
| `km_binding.csv` | per (gene, cofactor family): disease missense near the binding residues, window and 3-D, with uniform-position nulls | 1,039 rows; 503 with variants; 485 with an AlphaFold model; 121 rows (111 genes) with 3-D p below 0.05, 92 rows with window p below 0.05 |
| `cofactor_pathway.csv` | per (gene, family, route) | 621 records, 284 genes |
| `cofactor_keywords.csv` | cofactor-dependence keywords | 903 genes |
| `reaction_participants.csv.gz` | substrates and products in the physiological direction | 19,090 rows, 1,442 genes with a product; 2,787 rows only `as_written` |
| `family_expansion.csv` | ChEBI ids added to families | |
| `direction_rule_changes.csv`, `direction_rule_summary.json` | rule D1 | 39 of 433 first-program hits change: 29 unresolved to yes (NUS1 14, DHDDS 12, DHRSX, GALNT12, SEC23A 1 each), 10 unresolved to no (COG4 3, ALG8 2, SLC37A4 2, CHST8, DHRSX, GORAB 1 each); 18 stay unresolved |
| `safety_flags.csv` | adult UL or safe level per family, quoted | 12 dose-limited, 8 without UL, 10 not in the source |
| `layer_counts.json` | all counts | |

Spot checks of the Km layer on textbook cofactor-responsive enzymes (not truth rows): MMUT adenosylcobalamin site p = 6e-8 (20 of 205 variants within 6 angstrom), CBS PLP site p = 1.5e-6, PDHA1 thiamine diphosphate site p = 1e-5, MTHFR FAD site p = 0.024.

## Verified versus inferred

Verified: UniProt physiological directions agree with the Rhea directional ids in 7,196 of 7,196 cases; UniProt ChEBI cross-references are not in equation order (hence Rhea); humsavar residues match UniProt sequences in every case; outputs are byte-identical from a clean copy; the base rerun of the first-program code reproduces its `hits.csv` byte for byte.
Inferred: that variants near a cofactor site are the cofactor-rescuable ones (the null is uniform over positions, and pathogenic variants concentrate near any functional site, so the Km layer is not yet shown to be cofactor-specific); that the function-text route is meaningful (weakest route, noisy, for example cobalt for UROS through a cobalamin mention).

## Limits

- The layers now run on the frozen universe (3,395 genes, 3,369 UniProt entries); 17 genes without an accession are not attempted.
- Absence of a UniProt annotation is not evidence of independence.
- `as_written` reactions can be reversed relative to physiology (PMM2 is one).
- Rhea fallback by name is used for 222 reactions without a Rhea equation; unmatched terms are dropped.
