# PMM2 pharmacological chaperone triage behind a benchmark (interim)

Status on 2026-11-20 at about 00:22 UTC: Stage 1 (benchmark) is built and frozen, the ligand-based strategies are scored, the Vina site docking (S1) is paused and resumable, and no library was screened.
Verdict: the approach is NOT validated for PMM2 chaperone triage today.
A hit would be a hypothesis, never a recommendation, and there are no hits.

## 1. What was done

1. Collected the published PMM2 stabilisers and activators with provenance (`benchmark/actives.csv`): PMID or DOI, place in the source, a verbatim quote that a test checks against the cached open text, assay, variants, effect size, and how each SMILES was derived.
2. Collected an external set of 18 primary actives (plus 2 secondary) for five other enzymes (GBA1, GLA, GAA, HEXA, PAH): ligands with a deposited crystal structure that are documented chaperones (`benchmark/external_actives.csv`, rejected candidates with reasons in `benchmark/external_excluded.csv`).
3. Collected structures (seven PMM2 crystal structures, AlphaFold v6, UniProt variants), mapped the pathogenic variants onto them (`benchmark/structures/pmm2_variant_map.csv`), prepared seven docking receptors (`benchmark/structures/`).
4. Built 50 property-matched decoys per active from the Broad Drug Repurposing Hub (1,450 decoys, `benchmark/decoys.csv`, matching quality in `benchmark/decoy_matching_report.csv`).
5. Wrote `PROTOCOL.md` (strategies, metrics, gate, verdict rules) and froze it with the benchmark at 2026-11-19 22:30:39 UTC (`PROTOCOL.sha256`, `benchmark/FROZEN_HASHES.txt`), before any strategy was run on a benchmark compound.
6. Ran the ligand-based strategies and the baselines, and evaluated the gate (`results/benchmark_results.csv`, `results/gate_verdicts.csv`, `results/per_active_scores.csv`).
7. Started the Vina docking and paused it on instruction when the machine load reached 320 to 470 (`DEVIATIONS.md` D11).

## 2. The benchmark and its limits

- PMM2 set: 8 primary actives in 2 chemotype clusters (compound VIII, a urea, and seven sugar phosphates: alpha-Glc-1,6-P2, beta-Glc-1,6-P2, alpha-Man-1,6-P2, alpha-Glc-1-P, alpha-Glc-6-P, alpha-Man-1-P, alpha-Man-6-P).
  The effective sample size is close to two.
- Seven of the eight hits of the 2017 differential scanning fluorimetry screen (Yuste-Checa et al.) could not be recovered: the publisher page returns HTTP 403 for scripted access (not bypassed), and no open copy exists.
  Only compound VIII (1-(3-chlorophenyl)-3,3-bis(pyridin-2-yl)urea) is known, from the open text of Segovia-Falquina 2022, and the identity of the screening sample from patent EP3275863A1.
- Compound VIII has no crystal complex and its binding site is unknown, so a docking site for it cannot be validated.
- Indirect modulators (celastrol, epalrestat, other aldose reductase inhibitors, polyphenols and others) are recorded in `benchmark/actives.csv` with assay, variants and effect size, but they do not bind PMM2 by the evidence on file and are not part of the gate.
- The decoys cannot match the sugar phosphates (net charge -4, seven donors): approved drugs are less charged and less polar.
  A single property therefore separates the PMM2 actives from the decoys better than any strategy (section 3).
- The external set is dominated by iminosugars that bind the substrate site of glycosidases (8 clusters, one of them large).
- The PMM2 receptors are rigid single conformations of an enzyme whose cap and core domains close on ligand binding, and no discrete cavity exists at the dimer interface in the crystal structures.

## 3. Results (frozen protocol, primary actives, 50 decoys per active)

Pooled AUROC and enrichment factors at 1% and 5% of the pooled z-scored list; 95% intervals from 10,000 bootstrap resamples of the actives (the cluster interval resamples chemotype clusters; the EF intervals use 2,000 resamples).

| set (actives, clusters) | strategy | AUROC (95% CI) | AUROC cluster CI | EF1% | EF5% |
| --- | --- | --- | --- | --- | --- |
| PMM2 (8, 2) | S3 lig3d, leave-cluster-out | 0.110 (0.034-0.247) | 0.048-0.640 | 0.0 | 0.0 |
| PMM2 (8, 2) | S4 lig2d, leave-cluster-out | 0.307 (0.225-0.393) | 0.273-0.550 | 0.0 | 0.0 |
| PMM2 (8, 2) | best single property (net charge, lower) | 0.948 (0.845-0.993) | 0.500-0.985 | 30.6 | 14.6 |
| PMM2 (8, 2) | random control | 0.469 (0.294-0.659) | 0.160-0.521 | 0.0 | 0.0 |
| PMM2 (8, 2) | S3, leave-one-out (analog recognition, not gated) | 0.956 | | 51.0 | 17.0 |
| external (18, 8) | S3 lig3d, leave-cluster-out | 0.868 (0.740-0.969) | 0.583-0.963 | 45.9 | 12.2 |
| external (18, 8) | S4 lig2d, leave-cluster-out | 0.804 (0.697-0.896) | 0.558-0.897 | 10.2 | 7.8 |
| external (18, 8) | best single property (donors, higher) | 0.914 (0.880-0.941) | 0.852-0.935 | 10.2 | 5.5 |
| external (18, 8) | random control | 0.456 (0.287-0.627) | 0.217-0.565 | 5.1 | 3.3 |

Gate (`PROTOCOL.md` section 8): a strategy must have an AUROC lower bound above 0.5 and EF5% of at least 2 on the PMM2 set and on the external set separately.
- S3 and S4 fail on the PMM2 set (lower bounds 0.034 and 0.225, EF5% 0.0): verdict not validated.
  The leave-cluster-out references of a sugar phosphate are compound VIII only, so these strategies are worse than random on PMM2; the likely reason (inferred, not tested) is that the lipophilic decoys resemble compound VIII more than the sugar phosphates do.
- S3 and S4 pass the formal and the strict gate on the external set, but their AUROC (0.868 and 0.804) is below that of the best single property (0.914), so even there they show analog and property recognition, not specific skill.
- S1 (Vina site docking), S2 (interface docking, descriptive) and S5 (consensus of S1 and S3) are not evaluated; see section 4.
- The number of candidate tests is five; the expected number of false formal passes per set under the null is about 0.05 per test.

## 4. What was not completed

- S1 docking: 50 of 1,976 jobs are cached in `results/docking_scores.tsv` (all PMM2_P1, finished).
  Other sessions drove the machine load to 320 to 470, a Vina job took 60 to 150 s instead of 8 s, and the work was paused at 23:16:46 UTC on the coordinator's instruction.
  No scoring parameter was changed (Vina 1.2.7, exhaustiveness 8, seed 20261119, one CPU per job).
  The queue order is fixed in `scripts/run_docking.py` so that a stopped run holds a balanced nested subset of the decoys (DEVIATIONS D11).
- S2 (PMM2 interface docking) was not started, and S5 is not defined without S1.
- No library screen was run, because no strategy passed (`results/SCREEN_NOT_RUN.md`; `results/screen_hits.csv` has only a header).
- The pose-reproduction check, the slow known-answer docking test and a clean-copy test of `run_all.sh` were not run (DEVIATIONS D17, D19).

## 5. Exact commands

Run everything from this directory.

```bash
# environment (CPython 3.12, hashes pinned) and Vina 1.2.7 + Boost 1.87.0 built from the pinned release archives
export UV_CACHE_DIR="$PWD/.uv-cache"
~/.local/bin/uv venv --python 3.12 .venv
~/.local/bin/uv pip sync --require-hashes requirements.lock
bash scripts/build_vina.sh

# rebuild the benchmark from the cached downloads (data/raw) and verify it equals the frozen one
bash scripts/rebuild_derived.sh
.venv/bin/python -I scripts/build_actives.py
.venv/bin/python -I scripts/build_external.py
.venv/bin/python -I scripts/prep_structures.py
.venv/bin/python -I scripts/build_decoys.py
.venv/bin/python -I scripts/build_clusters.py
.venv/bin/python -I scripts/pmm2_variant_map.py
python3 -I scripts/freeze.py verify

# strategies and metrics
.venv/bin/python -I scripts/prepare_ligands.py --set bench --workers 3
.venv/bin/python -I scripts/run_ligand_strategies.py
.venv/bin/python -I scripts/metrics.py

# tests (73 pass, 1 slow test is skipped unless RUN_SLOW=1)
.venv/bin/python -m pytest -q tests
```

Resume the paused S1 docking later (continues from the cached results with the same settings and the same queue; use at most 3 workers while the machine is shared):

```bash
bash scripts/resume_s1.sh              # starts scripts/run_docking.py --workers 3 in the background; WORKERS=n overrides
wc -l results/docking_scores.tsv       # 1,976 jobs plus the header when finished
bash scripts/stop_run.sh               # stops only the process tree of logs/run_docking.pid
.venv/bin/python -I scripts/metrics.py # re-evaluate; the gate uses the largest decoy depth that is complete
```

`bash run_all.sh` chains the steps (set `SKIP_COMPUTE=1` to skip conformers, docking and metrics); it has not been tested from a clean copy.
If S1 passes the formal gate on both sets, the screen of the 4,220-compound library follows `PROTOCOL.md` section 9; otherwise no library is screened.

## 6. Versions, sources and dates

- CPython 3.12.14, RDKit 2026.09.2, Meeko 0.8.0, PDB2PQR 3.8.0, PROPKA 3.5.1, Biopython 1.88, gemmi 0.7.5, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.1, scikit-learn 1.9.1, PyMuPDF 1.28.2 (`requirements.lock`).
- AutoDock Vina 1.2.7 built from the GitHub release v1.2.7 and Boost 1.87.0 (binary SHA-256 in `tools/bin/vina.sha256`).
- Every download was made on 2026-11-19; the manifest `data/manifest.tsv` has URL, time, size and SHA-256, and `network_hosts.md` lists the hosts and reasons.
- Decoy pool: Broad Drug Repurposing Hub release 2020-03-24 (Launched and Phase 1 to 3).
  `shared/library_v2/L_drug.csv` did not exist.
- Structures: PDB 7O0C, 7O1B, 7O4G, 7O58, 7O5Z, 2AMY, 2Q4R (PMM2), AlphaFold AF-O15305-F1 v6, and the receptors and references listed in `benchmark/structures/receptors.csv`.

## 7. What the method class cannot see

- Binding at a site that no structure shows (compound VIII), allosteric or interface effects of a chaperone, conformational selection, and effects that go through cell biology (proteostasis, polyol flux).
- The tested strategies use only the shape and pharmacophore of known actives or a rigid-receptor docking score; they cannot tell a stabiliser from a binder that does not stabilise.

## 8. Files

- `PROTOCOL.md`, `PROTOCOL.sha256`, `benchmark/FROZEN_HASHES.txt`, `DEVIATIONS.md`, `network_hosts.md`.
- `benchmark/`: `actives.csv`, `decoys.csv`, `external_actives.csv`, `external_excluded.csv`, `known_inactives.csv`, `clusters.csv`, `decoy_pool.csv`, `decoy_matching_report.csv`, `structures/`.
- `results/`: `benchmark_results.csv`, `gate_verdicts.csv`, `per_active_scores.csv`, `ligand_scores.tsv`, `docking_scores.tsv` (partial), `screen_hits.csv` (header only), `SCREEN_NOT_RUN.md`, `CODE_HASHES_BEFORE_DOCKING.txt`.
- `scripts/`, `tests/`, `run_all.sh`, `requirements.in`, `requirements.lock`.
