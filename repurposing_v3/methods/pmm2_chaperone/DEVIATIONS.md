# Deviations, defects and surprises

Times are UTC on 2026-11-19 and 2026-11-20, taken from the shell clock.
Times before the freeze are approximate (plus or minus 15 minutes).
No deviation below was chosen by looking at a docking or enrichment result of a benchmark active.
Nothing was run on any benchmark compound before the freeze at 22:30:39, except the technical checks listed under D12.

## Before the freeze

- D1 The brief calls beta-Glc-1,6-P2 "a substrate-like activator".
  The source (Monticelli 2019, Results 2.3 and 2.4) shows that it is not an activator: it inhibits PMM2 mildly and acts as a classical chaperone (about +4 C).
  It is included as a stabiliser, and the activator is alpha-Glc-1,6-P2.
- D2 Seven of the eight compounds that raised PMM2 stability in the 2017 screen (Yuste-Checa et al., Hum Mutat) could not be recovered.
  The publisher page returned HTTP 403 for scripted access (not retried, not bypassed), the paper is not in Europe PMC or PubMed Central, and no open repository copy exists.
  Open sources give the structure of compound VIII (Segovia-Falquina 2022 text), the screening conditions and the sample identity (patent EP3275863A1), and the abstract of the 2017 paper (four of the eight hits acted as potential chaperones).
  The PMM2 benchmark is therefore small: 8 primary actives in 2 chemotype clusters (compound VIII and seven sugar phosphates).
  With so few independent chemotypes the confidence intervals of every PMM2 metric are wide, and the cluster bootstrap on two clusters can only return a few distinct values.
- D3 ClinVar was not used.
  The variant map uses the 71 UniProt O15305 natural variants plus the variants characterised in Segovia-Falquina 2022.
- D4 `shared/library_v2/L_drug.csv` did not exist, so the decoys come from the Broad Drug Repurposing Hub (2020-03-24 release, Launched and Phase 1 to 3, 4,220 compounds after standardisation), as the brief allows.
- D5 Decoys needed more than "known stabilisers removed".
  Candidate decoys that are plausible binders of the target were excluded before scoring: known PDB ligands of each external target, glycomimetics for the glycosidases, pterins and catecholamine or aromatic amino-acid analogues for PAH, hexose phosphates for PMM2, and the open-chain fructose bisphosphate (fosfructose) by name.
  These rules were fixed from chemotype inspection of the decoy lists and not from any score.
- D6 "Install third-party code only after reading it" was interpreted as follows.
  AutoDock Vina 1.2.7 was built from the pinned GitHub source release after a search of the C++ sources for network, process and file-system calls (none except output files); Boost 1.87.0 was built from the release tarball after a SHA-256 check against the release checksum file; Meeko 0.8.0 is a pure Python wheel and was searched for network and process calls (its optional `chemtempgen.py` can download templates; it is not used).
  RDKit, NumPy, SciPy, pandas, scikit-learn, Biopython, gemmi, PDB2PQR, PROPKA, PyMuPDF, pytest, matplotlib and openpyxl are installed from binary or pure Python wheels with hashes pinned in `requirements.lock`; their sources were not read line by line.
  Vina and the Meeko receptor step ran under a macOS sandbox that denies network access.
- D7 The tautomer drawn by the source is kept for properties and docking; canonical tautomers are used only to remove duplicate structures (the RDKit canonical tautomer of celastrol was chemically odd).
- D8 The 6TN1 entry (unliganded GBA1, 0.98 A) contains eight crystallisation Mg2+ ions, one of them in the active site; they were dropped from the receptor.

## After the freeze

- D9 (about 22:56, coordinator instruction) The sustained core limit was lowered from 5 to 3 when the session resumed after a usage-limit interruption.
  The conformer preparation (2 minutes) had already run with 5 workers; docking and the later steps use at most 3 processes.
- D10 One decoy (imexon, a strained bicycle) failed conformer generation; by protocol it is scored as the worst value and counted.
- D11 (23:00 to 23:17) Machine contention, and the pause of the docking.
  Other sessions drove the load average from about 10 to between 320 and 470, so a Vina job fell from 8 s to 60-150 s of wall time and the 1,976 jobs of the frozen design could not be finished.
  The docking queue was re-ordered, with no change to any scoring parameter, so that any stopped run holds a balanced nested subset of the 50 decoys: first the PMM2 site docking to decoy depth 20, then the external set to depth 10, then deeper levels (the decoy rank is the property-match order fixed in `benchmark/decoys.csv`; the order is in `run_docking.py`, function `build_jobs`).
  The order was fixed before any docking score of an active was inspected.
  The run was restarted three times for this and for a priority change (lost in-flight jobs only), and was stopped at 23:16:46 on the coordinator's instruction.
  Result: 50 of the 1,976 jobs are cached in `results/docking_scores.tsv` (all PMM2_P1, level 0, all finished with status ok), the site docking S1 is incomplete for both sets, S2 (interface, descriptive) was not started, and S5 (consensus of S1 and S3) is therefore not defined.
  S1 resumes from the cache with unchanged settings: `bash scripts/resume_s1.sh` (see README.md).
  No library screen was run.
- D12 Technical checks before the freeze: the Meeko and Vina chain was tested on the natural ligand alpha-Glc-1,6-P2 on a first receptor build (about 22:09, one redocking, score only), and the timing of three decoys was measured on the final receptor at 23:00.
  No benchmark enrichment was computed before the metric code was hashed.
- D13 `prepare_ligands.py` embeds 20 conformers once; docking takes the lowest MMFF energy among the first 10 of them and the 3-D similarity uses all 20 (the protocol wording says "10 conformers" for docking).
- D14 (23:21 to 00:05) `metrics.py` was changed twice for run time and not for any definition: (a) the confidence intervals are computed only for the gate candidates, the random control and the best single property (other rows have point estimates), and the gate of the ligand-based strategies uses decoy depth 50 when no docking depth exists; (b) because the CPU share per process fell below 2%, the AUROC bootstrap was vectorised (the same pooled AUROC of each resample, 10,000 resamples) and the EF intervals use 2,000 resamples instead of 10,000; the stored SMILES are no longer re-standardised before the property baselines.
  The point estimates are unchanged by (a) and (b).
  The code hash after each change is in `results/CODE_HASHES_BEFORE_DOCKING.txt`.
- D15 A defect was found by the unit test `test_ionisation_states_of_common_groups`: a biguanide drawn in the tautomer N=C-N-C=N received two positive charges because the guard distance between amidine centres was three bonds, not four.
  The guard was set to four bonds (`chemlib.ionize_ph74`).
  Applying the old and the new code to all 4,259 structures of the decoy pool and the benchmark changes the net charge of none of them, so the frozen decoys, the decoy matching and the receptors are unaffected.
- D16 Two compounds of the descriptive list (suramin and theasinensin A) are too large and flexible for the descriptive docking and were left out of the job list.
- D17 The slow known-answer docking test (`RUN_SLOW=1 pytest tests/test_docking_known_answer.py`) was written but not run, because of D11.
  The pose-reproduction check of protocol section 6 (redocking of co-crystal ligands) was not run for the same reason.
- D18 The patent EP3275863A1 is an application that was withdrawn; it is used only for the identity of the screening hit and the screening conditions.
- D19 `run_all.sh` was written but not tested from a clean copy, because of the machine load (D11).
  Its pieces were run one by one in this directory, the full fast test suite passed (73 passed, 1 skipped slow test, 2 minutes), and the frozen hashes verify.
  A clean-copy run with `SKIP_COMPUTE=1 bash run_all.sh` is the first thing to do when the machine is quiet.

## Defects and surprises worth knowing

- The decoys cannot match the sugar phosphates: the closest approved or clinical-stage compounds have net charge between -4 and 0 and fewer donors.
  The best single property reaches AUROC 0.95 on the PMM2 set (net charge, lower is better) and 0.91 on the external set (donors, higher is better), so a strategy that merely rewards charge or polarity would look good.
- The ligand-based leave-cluster-out strategies are worse than random on the PMM2 set because the only references outside the cluster of a sugar phosphate are compound VIII, a lipophilic urea, and the decoys resemble it more than the sugar phosphates do.
- The number of hits of the 2017 screen (eight) and of potential chaperones among them (four) come from the abstract alone; the structures of seven hits are not available.
- External actives come from structure papers; several statements of chaperone activity are family-level statements (see the `notes` column of `benchmark/external_actives.csv`).
