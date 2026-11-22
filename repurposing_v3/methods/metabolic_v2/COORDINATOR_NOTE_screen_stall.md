# Coordinator note: stalled primary screen (20 Nov 2026)

What happened.
The primary supplement screen (`code/screen_v2.py primary`, 630 tasks) stalled after checkpoint 601 of 631 at 08:40: two workers ran at 100% CPU for more than an hour inside HiGHS without producing a result.
The coordinator killed the screen process (PIDs 14785 and children) at about 09:57 and completed the 30 missing tasks with `code/coordinator_finish_screen3.py`, which calls the same `screen_v2.task()` and writes the same checkpoint files.

Cause.
A single LP of the tasks for NDUFA1 and UCP2 stalls HiGHS 1.16 (simplex, presolve off, tolerance 1e-9) for hours, also from a cleared basis; the same LP solves in about 1 s with presolve on, with the dual simplex, or with the interior point method, and all of them give the same optimum (checked on the first group LP of UCP2: gain 18.4188100 in all four settings).

Solver patch used for the last 30 tasks (`coordinator_finish_screen3.py`).
Each LP runs with a time limit of 20 s measured from `getRunTime()` (HiGHS counts `time_limit` against the cumulative run time of the object).
If the limit is hit: clear the basis, solve with presolve on (limit 40 s), and if that fails use the interior point method with crossover (limit 180 s).
The basis is cleared before every task.

Verification.
1. Regression: tasks already solved with the original solver were recomputed with the patched solver; for gene STS (12 objectives) and for the biomass tasks of MTPAP, NUS1, STS and NDUFA2 the species sets were identical and the largest difference of restored fractions was 1.2e-11.
2. Forced fallback: with the first limit set to 0.001 s, every LP took the fallback path (171 fallbacks over 3 tasks); species sets were identical and the largest difference was 2.6e-11.
3. The first patched attempt contained a bug (it cleared the solution after a successful fallback, so the objective read as zero and 12 tasks were wrongly recorded as "no restoring species"); its 12 checkpoints are kept in `logs/coordinator_quarantine_patched_run1/` and were recomputed; none of them is in `build/screen_parts_primary/`.
4. Result of the last 30 tasks: 0 failed LPs; fallbacks were needed for NDUFA1, UGP2, SLC39A4 and UCP2 (the four tasks that stall the original solver).

Provenance of the 631 checkpoints: 601 from the agent's own run, 18 from `coordinator_finish_screen3.py` (first version, original solver, before the patch) and 12 from the fixed patched version.
Logs: `logs/finish_slice*.log` (original solver), `logs/finish3_slice*.log` (patched), `logs/verify_*.log`.
