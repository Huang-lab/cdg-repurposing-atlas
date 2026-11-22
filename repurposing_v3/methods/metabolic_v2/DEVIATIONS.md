# Deviations (metabolic_v2)

- 2026-11-19 17:16 local: worker-cap breach.
  I stopped a first coverage run by killing its parent process only; its three spawned workers (pids 21592 to 21595) kept running as orphans next to the restarted three-worker run, so the workspace briefly used 6 to 7 busy processes against the cap of 3.
  The orphan pids were stopped by pid (no pattern kill) when the coordinator reported it.
  From now on every run uses CDG_WORKERS=3, OMP_NUM_THREADS=1 and one HiGHS thread per worker (already set in hgem_core.LPModel), and a stopped run is stopped by its process group.

- 2026-11-19 19:25 local: restricted Stage 2 gene set and stopped the full coverage batch.
  The first full knockout-coverage batch (88 objectives x 2,977 model genes, strict and GPR-aware) ran for 2 h 10 min without a progress line while the machine load average was 200 to 450 and my 3 workers received 3 to 15 % CPU each; I could not estimate its remaining time, so I stopped it (pids 21999, 22259 to 22262, by pid).
  Declared before rerunning, label-free rule from the coordinator: the Stage 2 universe is restricted to genes of shared/library_v2/gene_universe.csv with imd_gene = yes or in_cdg198 = yes that map to the extended model.
  No truth row was used for this choice.
  The knockout scan is now strict mode only (the primary mode of the first program); the GPR-aware mode is not computed in Stage 2a.
  Results are checkpointed per objective (coverage) and per gene (screen) under build/, and every finished unit writes a progress line.
  The brief's shadow-price pre-screen is replaced by exact group testing (one LP with every candidate open answers "no restoring single candidate" for most states; positive groups are bisected); this is exact and needs fewer LPs than a per-candidate reduced-cost screen.
- 2026-11-20 02:45 local: with the machine idle (load about 2 to 7) the coordinator allowed up to 6 workers; the screen was restarted from its checkpoints with CDG_WORKERS=5.
- 2026-11-20 02:20 local: two patch defects found by the unit tests, fixed, and only the affected parts rerun.
  (1) Rule A_TRANSPORT wrote two GPR rows for the same gene-free transport when two mapped solutes share it (56 duplicate ids); the later row overwrote the earlier one.
  The rows are now merged (union of genes), which changed the strict reaction sets of 141 model genes, 19 of them in the Stage 2 gene list; reaction bounds are unchanged, so coverage and screen results of all other genes stay valid and the 19 genes are recomputed.
  (2) Rule E_COFACTOR scanned only Human-GEM reactions, so the curated reactions (LARGE, B4GAT1, Fringe, POMGNT1) were never coupled; they are now included.
- 2026-11-20 07:35 local: rule E_COFACTOR restricted to irreversible reactions.
  Gate G4 showed that coupling raised some wild-type maxima (GDP-Man 0.4898 to 0.4958): a usage term on a reversible reaction becomes a cofactor (and carbon) source when the flux runs backwards.
  Only group e (cofactor switch) changes; the primary model is unchanged.
- 2026-11-20 07:35 local: load average rose to 26, the screen was restarted from its checkpoints with CDG_WORKERS=3.
- 2026-11-20 08:45 to 09:58 local: the screen (606 of 631 tasks checkpointed) and the QC run stopped without a traceback (cause unknown, possibly an external stop); both restarted from checkpoints / for the missing gates only.
- 2026-11-20 10:00 local: screen tasks 101 to 130 were completed by the coordinator in fresh LP states after a stall; clearSolver per task.
  I had restarted the screen at 09:59 before reading the coordinator's note; I stopped that restart (my pid only) at once, so the coordinator's run is the only one writing the remaining checkpoints.
- 2026-11-20 10:02 local: the 19 Stage 2 genes whose reaction sets changed with the GPR merge were rescanned on the corrected model; none has a lost objective, before or after, so no screen result changes.
- 2026-11-20 10:20 local: the QC rerun (gates G3 and G4 for the corrected cofactor-coupled variant) had not finished after 2 h in the GLPK task checks; it was stopped before the freeze. The cofactor variant is not part of the frozen scores, and its G3/G4 status after the 07:35 rule change is reported as not verified.
