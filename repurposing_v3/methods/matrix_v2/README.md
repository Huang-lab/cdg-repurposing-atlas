# Every Cure MATRIX scores on the benchmark-v2 universe (method `matrix_scores`, first-program logic)

This rescoring maps each gene of `shared/library_v2/gene_universe.csv` to its causal disease nodes, takes the published MATRIX `transformed_treat_score` of every drug for those diseases, and maps the MATRIX drug list to the frozen libraries.
The score of a gene-library pair is the maximum over the gene's mapped, scored diseases and over the MATRIX drugs mapped to the library item.
MATRIX is unsigned (no direction of effect) and cannot see most nutrients.
A hit is a hypothesis, never a recommendation (Every Cure: "research use only, not medical advice").
Read `LEAKAGE_NOTE.md` (possible train-test leakage label) and `../DEVIATIONS.md` (every adaptation) with this file.
Nothing was tuned; the scores are the published ones and the first-program logic is unchanged.

## Dev result (shared scorer, `--truth truth_v2_dev.csv truth_cdg33_mapped.csv`, 1,687 genes)

| Quantity | Scope `L_drug` (declared in `scope.json`) | Variant `L_drug` + `L_nutr` (`scope_with_L_nutr.json`) |
| --- | --- | --- |
| Positives covered | 86 of 246 (strict 21 of 43) | 218 of 246 (strict 38 of 43); 11 are on genes outside the universe |
| Covered positives with a MATRIX score | 77 of 86 | 148 of 218 |
| MPR (chance 0.5), 95% interval | 0.094 (0.057 to 0.148), cluster-balanced 0.126 | 0.196 (0.150 to 0.274), cluster-balanced 0.282 |
| Gene-shuffle null mean, p | 0.098, p 0.088 | 0.202, p 0.0001 |
| Top-1, 5, 10, 25, 100 recall | 0.012, 0.035, 0.058, 0.128, 0.209 | 0.005, 0.014, 0.023, 0.083, 0.252 |
| Popularity baseline (MPR; method minus baseline, p) | 0.228; -0.134, p 0.0002 | 0.213; -0.017, p 0.37 |
| Adjacency baseline (MPR; method minus baseline, p) | 0.500; -0.406, p 0.0001 | 0.457; -0.260, p 0.0001 |
| Contraindicated pairs covered, Mann-Whitney p | 29 (all scored), 0.95 | 67 (33 unscored), 0.0015 |
| Verdict on dev | not validated (G2 and G5 fail) | partly validated (G3 fails) |

What the numbers mean:
- Almost all of the apparent skill is a fixed menu.
  MATRIX scores 1,434 of the 11,155 library drugs for every gene, so any scored positive gets a percentile below 0.13, and the gene-shuffle null (0.098) is nearly the observed MPR (0.094): which gene's list is used makes little difference.
- In the variant, the shuffle p is small only because the null is very narrow (0.202, interval 0.201 to 0.206); the observed MPR is 0.006 below it, a negligible gene-specific effect.
- MATRIX ranks the contraindicated drugs as well as the positives (28 of the 29 covered contraindicated pairs sit in the top 10% of their gene's ranking; median percentile 0.018 against 0.031 for positives): it carries no safety information.
  In the variant, the contraindicated pairs rank worse only because 33 of the 67 are nutrients that MATRIX cannot score (all 29 contraindicated drugs are scored and rank high).
- Per class (descriptive, fewer than 20 positives in most classes): detox or scavenger 0.026 (n 21), substrate reduction 0.113 (34), other 0.127 (17), product replacement or bypass 0.067 (10), chaperone 0.269 (3), cofactor 0.064 (1).
- The CDG-33 smoke test (`truth_cdg33_mapped.csv` alone, `results/benchmark_cdg33_smoke_summary.md`): 12 of 22 positives covered, MPR 0.140, none in the top 100, verdict inconclusive (power); it agrees with the first program (0 of 11 rankable rows in the top 100).

## What the run produced

- Gene to disease (`work/gene_mapping_summary.json`): 1,687 of 3,395 universe genes map to at least one MATRIX-scored disease node (183 of 198 CDG genes, 1,129 of 1,153 IMD genes, 1,179 of 2,870 Human-GEM genes); 3,777 distinct gene-MONDO pairs (3,600 scored), 2,841 distinct scored nodes, median 2 nodes per gene (maximum 25); Orphadata alone reaches 1,465 genes, the Monarch bulk file 1,686.
  Against the first program's frozen CDG mapping: 136 of its 146 gene-specific scored rows have their primary node among the generic nodes of the gene (diagnostic only).
- Drug mapping (`work/drug_mapping_summary.json`): of 1,927 non-deleted drug-list entries, 1,743 have scores; 1,406 entries map to `L_drug` (1,484 library items, 1,434 of them with a scored MATRIX drug) and 141 to `L_nutr` (171 items, 62 scored); 391 entries (332 with scores) map to neither (biologics, vaccines, cell therapies).
  The library items that MATRIX cannot score stay unlisted: 9,721 of 11,155 `L_drug` items and 1,551 of 1,613 `L_nutr` items (raw items; the scorer counts the equivalence groups of `L_nutr` once).
- `results/scores_long.csv.gz`: 2,523,303 gene-library pairs (`L_drug` 2,418,734; `L_nutr` 104,569) for 1,687 genes (each gene lists the 1,434 + 62 items that MATRIX scores); columns `gene, intervention_id, score, direction_ok` plus the best disease, best MATRIX drug, its rank in the disease and the gene-disease sources.
  `direction_ok` is the first program's frozen inhibitor rule (27 pairs `no`, 13 of them ACE) and is informational.
- `results/hits.csv`: top 20 of all Every Cure drugs for each of 194 CDG rescue-map rows with a mapped disease (3,880 rows, first-program schema; ordering by the maximum over the gene's mapped diseases, so it is not row-comparable with the first program's file).

## Exact commands

```bash
cd baselines_v2/matrix
./run_all.sh               # uses data/ (no network) and the MATRIX shards of ../../kg_controls/data/matrix_scores (read only); about 4 minutes on an unloaded machine
./run_all.sh --download    # first fetches the public inputs into data/ (about 140 MB; the ChEBI structure file is slow, about 15 minutes)
```

`run_all.sh` creates `../.venv` from `../requirements.lock.txt` and `../.venv_scorer` from `shared/harness/requirements.lock.txt` with `uv` (CPython 3.13.15) when they are missing, runs `code/parse_orphadata.py`, `map_genes.py`, `map_drugs.py`, `score_matrix.py all`, `make_manifest.py`, the shared scorer on the dev truth under both scopes, and the tests, always with `python -I`.
DuckDB runs with 3 threads and a 6 GB memory limit.
From a clean copy (code, data, tests; no `work/`, `results/`) `run_all.sh` reproduces the score, scope, gene-list and hit files and the mapping tables byte for byte (see `../README.md`); that run used `SKIP_DEV_SCORING=1 SKIP_TESTS=1` because the machine was overloaded, and the dev scoring and the 10 tests ran in place (all passed).
Tests (`tests/`, 10 tests): known-answer gene-to-disease and drug-to-library cases, the dropped connectivity route, file integrity, 40 randomly drawn scores recomputed from the original shards with plain dictionaries and one SQL query, the PMM2 top drug, the `hits.csv` schema.

## Data sources and retrieval dates

Listed with URL, time, size and sha256 in `data_manifest.tsv` (the ten score shards are re-hashed on every run and compared with the Hub values).

| Source | Version | Use |
| --- | --- | --- |
| everycure/matrix-scores (Hugging Face) | commit 4a53314d0d354844464abd98409a406c42930691, Every Cure KG v0.15.0 + ARPA 5.5 proteomics edges, 39,508,102 rows | scores (first program's copy, read only) |
| everycure/drug-list, disease-list | commits dc75f85084baf6f014bb8242cacf14e2b301715d, c302a048c4018c94c855635a14849ca4a848e95f (CC BY 4.0) | drug and disease lists (first program's copy) |
| Orphadata product 6 `en_product6.xml` | file dated 2026-06-23, fetched 2026-11-19 | gene-disease associations (CC BY 4.0) |
| MONDO `mondo.sssom.tsv` | master, fetched 2026-11-19 | Orphanet code to MONDO |
| Monarch KG bulk file `gene_disease.9606.tsv.gz` | release 2026-11-11, fetched 2026-11-19 | causal gene-disease associations |
| ChEBI flat files | release of 2026-11-05, fetched 2026-11-19 | ChEBI id to InChIKey |
| `shared/library_v2` | frozen 2026-11-19T22:08:27Z | gene universe, `L_drug`, `L_nutr` |

## Assumptions

- Gene to disease uses causal germline Orphadata types and the Monarch `biolink:causes` predicate only; a disease counts when the public table has a drug row for it (`../DEVIATIONS.md` M1).
- Drug mapping uses ChEBI id, full InChIKey and the first program's name rule, not connectivity-only InChIKey matches (M2, M3).
- A drug-disease pair that is missing from the public table is unscored for that disease (M4, `LEAKAGE_NOTE.md`).
- `scope.json` declares `L_drug`; the 62 nutrient items that MATRIX scores are listed in `scores_long.csv.gz` and available under `scope_with_L_nutr.json` (M5).

## Limits (what the method cannot see)

- Nutrients, cofactors, metals and bypass substrates as a class: 332 scored entries map to neither library and 1,551 of 1,613 `L_nutr` items have no score.
- Direction: MATRIX is unsigned, so an inhibitor of a loss-of-function gene scores like an activator.
- Gene to disease: genes without a causal disease node that MATRIX scores (1,708 of 3,395) are not listed; for the others the score is the disease's, shared by every gene of that disease, so genes of one disease get identical lists.
- The MATRIX drug list's synonyms and aggregation are used as they are (some are noisy, `../DEVIATIONS.md` M2).

## Files

`PROTOCOL_FROZEN.json` and `FREEZE_STATEMENT.md` (SPEC section 7), `LEAKAGE_NOTE.md`, `MOTIVATED_BY_TRUTH.csv`, `run_all.sh`, `code/`, `data/` (downloads) and `data/MANIFEST.tsv`, `data_manifest.tsv`, `tests/`, `work/` (parsed Orphadata, `gene_disease_map.csv`, `drug_to_library.csv`, the rejected connectivity-only matches, summaries, the extracted score slice), `results/` (`scores_long.csv.gz`, `scope.json`, `scope_with_L_nutr.json`, `universe_genes.txt`, `hits.csv`, `benchmark_dev*`, `benchmark_cdg33_smoke*`, `run_summary.json`).
