# Direction-aware target pharmacology on the benchmark-v2 universe (method `direction_aware_target`, first-program logic, version 1.0)

This is the first program's direction-aware drug-target matcher, rerun unchanged in logic on all 3,395 genes of `shared/library_v2/gene_universe.csv` against the drug library `L_drug` (11,155 items).
For every gene it lists the drugs and clinical candidates with a recorded mechanism on the gene's protein (tiers T1, T1c), on a same-reaction paralog (T2) or on a SIGNOR-signed upstream regulator (T3), and judges the recorded action against the direction that the gene needs.
Direction-compatible agents score 1 times the tier base score, direction-unresolved agents 0.25 times, direction-incompatible agents are not listed.
A hit is a hypothesis, never a recommendation.
Read `LEAKAGE_NOTE.md` (possible train-test leakage label) and `../DEVIATIONS.md` (every adaptation) with this file.
Nothing was tuned; the rules, thresholds and tier scores are those of the first program (`code/protocol.py`, AST hash unchanged).

## Dev result (shared scorer, `--truth truth_v2_dev.csv truth_cdg33_mapped.csv`, scope `L_drug`, 3,395 genes)

| Quantity | Value |
| --- | --- |
| Positives covered by the scope | 86 of 246 (strict 21 of 43); 143 are outside the method library (nutrients), 17 are not in any library |
| Positives with a score from the method | 1 (carglumic acid for CPS1, rank 1) |
| MPR (chance 0.5) | 0.494, 95% interval 0.482 to 0.500, cluster-balanced 0.498 |
| Gene-shuffle p (null mean 0.499) | 0.115 |
| Top-1, 5, 10, 25, 100 recall | 0.012 each (1 of 86) |
| Popularity baseline | MPR 0.228; method minus baseline +0.266, one-sided p 1 |
| Adjacency baseline | MPR 0.500; method minus baseline -0.006, one-sided p 0.35 |
| Contraindicated pairs covered | 29, none scored, Mann-Whitney p 0.86 |
| Verdict on dev | not validated (G2, G3 and G5 fail; G4 passes on one pair) |

The variant that ranks direction-incompatible agents below "no evidence" (`scope_incompatible_below_unlisted.json`) gives MPR 0.500, gene-shuffle p 0.80, contraindicated Mann-Whitney p 0.91, verdict not validated (`results/benchmark_dev_incompatible_below_unlisted_summary.md`).
The result is as poor as the first program predicted: the method names an agent for 284 of 3,395 genes (298 genes have a direction-compatible agent in some tier, 133 an unresolved one), and the dev truth is made of nutrients, cofactors and drugs that act through another protein.
The CDG-33 smoke test (`truth_cdg33_mapped.csv` alone) covers 12 of 22 positives and none is scored.

## What the universe run produced (`results/run_summary.json`)

- 3,395 genes attempted (all have an Open Targets record); 1,940 have a ChEMBL single-protein target; 3,983 gene-paralog pairs pass the frozen same-reaction rule (1,694 paralog genes); 36,867 signed edges, 22,196 of them SIGNOR-curated, 1,363 regulators.
- 86,624 claims, 69,394 agent records; 16,851 typed hits in the universe pass (tier and direction counts in `run_summary.json`).
- 5,072 compatible-or-unresolved agent-gene pairs; 3,697 map to `L_drug` (ChEMBL id 2,399, ChEMBL parent 776, name key 522 in the pair counts of `agent_to_library_map.csv`), 1,375 do not (712 distinct agents: biologics, cell therapies, preclinical tool compounds, unmatched names).
- `results/scores_long.csv.gz`: 2,890 scored gene-library pairs on 284 genes (`results/scores_long_incompatible_below_unlisted.csv.gz`: 7,103).
- CDG regression: `results/hits.csv`, `hits_detailed.csv` and `hits_untyped_claims.csv` are byte-identical to the first program's files (32 hits, 249 untyped or quarantined claims).

## Exact commands

```bash
cd baselines_v2/targets
./run_all.sh              # offline: reads only cache/, rebuilds results/, the manifest, the dev scoring and the tests (about 15 s)
./run_all.sh --online     # the same, but fetches whatever the cache lacks (public hosts, at most 2 requests per second per host)
```

`run_all.sh` creates `../.venv` from `../requirements.lock.txt` and `../.venv_scorer` from `shared/harness/requirements.lock.txt` with `uv` (CPython 3.13.15) when they are missing, and runs everything with `python -I`.
The acquisition itself (first fill of the cache) is `../.venv/bin/python -I code/_launch.py u_acquire_all` (about 17 minutes online); `code/_launch.py u_run` builds the results.
From a clean copy (code, cache, tests, requirements; no `results/`) `run_all.sh` reproduces every score and hit file byte for byte (sha256 compared on 2026-11-19, see `../README.md`).
Tests: `../.venv/bin/python -I -m pytest -q tests` (12 tests: byte-identity of the frozen code, protocol AST hash, the first program's own self-tests, byte-identical CDG hit files, universe direction classes, library-mapping known answers, score encoding, file integrity).
`tests/online_check_batched_equals_single.py` (needs network) re-runs the check that a batched Open Targets answer equals the first program's single-gene answer.

## Data sources and retrieval dates

All retrieved on 2026-11-19; cached under `cache/`, listed with URL, time, status, size and sha256 in `data_manifest.tsv` (summary: `data_manifest_by_source.tsv`).
First-program responses for the 198 CDG genes (14:49 to 15:08 UTC) are reused unchanged; the rest was fetched between 22:25 and 22:46 UTC.

| Source | Version | Use |
| --- | --- | --- |
| ChEMBL REST | ChEMBL_37 (release 2026-05-01) | mechanisms, molecules, molecule hierarchy |
| Open Targets Platform GraphQL | release 26.09 (API 26.9.0) | drug and clinical-candidate mechanisms, homologues, drug-level verification |
| DGIdb 5 GraphQL | v5.0.13, data version 202610 | typed interactions with directionality |
| UniProt REST | release 2026_04 | EC numbers, families, location, ChEMBL cross-reference |
| OmniPath | omnipath-server 0.1.5 (as reported by the first program) | SIGNOR signed edges |
| `shared/library_v2` | frozen 2026-11-19T22:08:27Z | gene universe (3,395), `L_drug`, direction column |

## Assumptions

- Direction of a gene comes from the universe `default_direction` (`../DEVIATIONS.md` T3).
- A salt, ester, hydrate or enantiomer of one active moiety receives the score of its agent (T8).
- `universe_genes.txt` lists every gene whose Open Targets record was retrieved (T9).

## Limits (what the method cannot see)

- Nutrients, cofactors, bypass substrates and drugs that act through another protein than the gene's own, a paralog or a SIGNOR regulator are invisible by construction.
- Only 284 of 3,395 genes have a listed library item; for the others the method is silent, and silence ranks at the minimum.
- Direction is read from the recorded action type; it does not say that an agent restores function, reaches the tissue or works on the patient's allele.
- The frozen name normalisation does not strip every counter-ion word (for example "dimaleate", "ditosylate"); the ChEMBL parent route recovers most of these, 712 agents stay outside `L_drug`.
- T2 relies on EC numbers, T3 on non-tissue-specific edge signs; both are hypothesis grade.

## Files

`PROTOCOL_FROZEN.json` and `FREEZE_STATEMENT.md` (SPEC section 7), `LEAKAGE_NOTE.md`, `MOTIVATED_BY_TRUTH.csv`, `run_all.sh`, `code/` (frozen first-program modules, `u_*.py` universe modules, `_launch.py`, `make_manifest.py`; the freeze tool is `../common/freeze.py`), `FROZEN_FIRST_PROGRAM_CODE.sha256`, `cache/`, `data_manifest*.tsv`, `tests/`, `results/` (`scores_long.csv.gz`, `scope.json`, `universe_genes.txt`, `hits*.csv`, `benchmark_dev*`, `agent_to_library_map.csv`, `gene_summary.csv`, `run_summary.json`, `source_versions.json`, the variant files).
