# Freeze statement: direction_aware_target 2.0 (universe run of the first-program logic 1.0)

No sealed label was read or requested.

Frozen at 2026-11-20T00:27:52Z (UTC).
The sealed files were not looked for, and no sealed result was seen.
The only truth files read are the dev files `shared/truth_v2_dev.csv` and `shared/library_v2/truth_cdg33_mapped.csv`.

What is frozen (hashes in `PROTOCOL_FROZEN.json`):
- every code file of `code/` and `tests/`, `run_all.sh`, the configuration files, the environment locks, the input data manifest;
- `results/scores_long.csv.gz`, `results/scope.json`, `results/universe_genes.txt`;
- the variant files listed under `variants_part_of_this_freeze_sha256`, which are part of this protocol version: the coordinator chooses which scope to score, the default is `results/scope.json` with `results/scores_long.csv.gz`.

Regenerate with `cd baselines_v2/targets && ./run_all.sh`.
A rerun from a clean copy produced byte-identical score, scope, gene-list and hit files.

The method is the first program's frozen method; nothing was tuned on the dev truth.
`MOTIVATED_BY_TRUTH.csv` is empty: no rule was written because of a truth row.
Dev results as they came are quoted in `PROTOCOL_FROZEN.json` and in `README.md`.
A pass on a sealed block must be labelled "possible train-test leakage" (`LEAKAGE_NOTE.md`).
