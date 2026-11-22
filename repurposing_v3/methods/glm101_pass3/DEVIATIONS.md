# Deviations and notes (pass 3)

## Stage 1

- The brief suggests scoring orientation and disease assignment in one step; the protocol splits the decision into Level O (pairing and orientation) and Level D (disease assignment, also per disease), because the documented sterol response is shared by all three diseases and could identify orientation without identifying disease.
  This is a design choice fixed before the data were opened, not a change after seeing results.
- The individual labelling inside each disease (3! x 3! x 2! = 72) is profiled out by maximisation, so the reported search space is 560 x 256 = 143,360 layouts (10,321,920 labelled layouts).
- The volcano values and the heatmap cells were digitised by code from the figure images, not read by eye; label positions were placed by eye and snapped to the nearest dot centroid.
- The paper's statement that no ALG11 protein changed significantly by more than 1.5-fold contradicts its Figure S4A; neither statement enters the layout score.
- The paper prints reviewer login details for the PRIDE record; they were not used.
- The coordinator asked for the Stage 1 summary by SendMessage to "main"; the runtime instructs that the final report go through the hand-back call only, so the summary is delivered there once, to avoid a duplicate.

## Pre-data amendments (version 1.1)

- At 2026-11-19T21:55:09Z the coordinator-requested amendments A (Level T fallback), B (circularity guard with a fixed exclusion list) and C (audit trail) were written to PROTOCOL_PASS3_ADDENDUM_v1.1.md, SHA-256 1c5e544188f1ecba3ca788ca9927650fffd3463a1729a6edc746bd5d884becd9, before the abundance table was opened.
- PROTOCOL_PASS3.md is unchanged.
- One more host was contacted for amendment B: www.ebi.ac.uk (QuickGO annotation download).

## Stage 2

- Interpretation of addendum A, fixed when the pairing result (not accepted) was first seen and before O2, O3 or O4 values were looked at: conditions O2 and O3 are defined on the donor pairs, so when the pairing is not accepted they cannot be evaluated, and the failure of Level O is then a failure "only because the pairing step fails"; Level T is therefore tested whenever the pairing is not accepted.
  O2, O3 and O4 are still computed on the unaccepted best matching and reported, but they do not gate Level T.
- Implementation details not spelled out in the protocol: the variance-decile null draws replacement proteins from all prepared proteins (named genes included); hold-out genes keep their identity in the nulls because they do not enter the score; in the bootstrap of the selection genes a gene drawn m times contributes m copies of each of its items and heatmap rows.
- The pairing step failed (A1 and A2 false, A3 876 of 1,000), so Level O was rejected, and Level T was tested under the interpretation above; Level T was accepted.
- Surprise: the Level T split is exactly the TMTpro tag type, all eight N channels (127N to 134N) treated and 126 plus all seven C channels untreated, so treatment is perfectly confounded with tag type in the reconstructed layout.
  Post hoc and descriptive only: every adjacent couple (126, 127N), (127C, 128N), ..., (133C, 134N) then holds one treated and one untreated channel, which would fit a layout of one individual per adjacent couple; this pairing was not pre-registered and no paired analysis was run on it.
- Surprise: the three tested known-rescue pairings meet the pre-registered rule with rho -0.40 to -0.49 in both versions (i) and (ii); the post hoc diagnostic H2 (all 6,435 balanced 8-versus-8 channel splits of the same plex) shows that 10% to 19% of arbitrary splits give an equally negative rho (range about -0.74 to +0.72), so the protein-label permutation null of PROTOCOL_PASS2 section 6 is anti-conservative for correlated proteome vectors, and the verdict was lowered post hoc to "not shown to be specifically rescue-sensitive".
- The sex check was uninformative (only DDX3Y and EIF1AY quantified with a unique peptide; gap between the 4th and 5th pair 0.08 log2).
- BACE1, named as up in all three diseases, is not in the prepared table (not quantified with the row filters), so its hold-out items were not evaluable.
- The comparison with the paper's per-disease counts (44, 36, 18 shared) is not possible because no per-disease contrast is allowed under Level T; the pooled unpaired count (unpaired t-test p < 0.05 and |log2FC| >= 0.58) is 39.

## Timeline of the layout freeze and of every post hoc step

- 21:56:03Z: abundance table first opened (`logs/abundance_first_opened.txt`), after both protocol freezes.
- 22:09:40Z: first layout freeze (`results/layout_acceptance.json` of run 1, SHA-256 987e15ef...2773, written to `logs/layout_frozen.sha256`), before `code/run_stage2.py` ran for the first time; no contrast or known-rescue number existed before this time.
- Everything below happened after the first contrast and known-rescue numbers were seen, is post hoc, and changed no layout, threshold, hold-out item or pairing (the layout JSON is produced by `code/layout.py` from the frozen inputs only and its decision content is identical in all three runs):
  - `code/post_hoc_rescue.py` (diagnostic H2 over all 6,435 channel splits and the log2 PSM partial correlation) and the added columns `post_hoc_note` and `verdict_after_post_hoc` of `results/known_rescue_validation_pass3.csv`; the pre-registered columns are unchanged.
  - The descriptive remark on adjacent N and C channel couples in this file and in README.md.
  - The reproducibility reruns: run 2 (`bash run_all.sh`) rewrote the layout JSON, which differed from run 1 only in a runtime field ("seconds"); the run 1 file was overwritten, so its byte-identity can no longer be shown, but all 13 other outputs of run 1 and run 2 are identical (`logs/hashes_run1.txt`, `logs/hashes_run2.txt`).
  - The runtime field was then removed from the JSON (it is printed to `logs/layout.log` instead) so that reruns are byte-identical; run 3 (22:37:49Z freeze, SHA-256 b6187d49...10bf) has JSON content identical to run 2 apart from that field (run 2 copy kept as `logs/layout_acceptance_run2_with_runtime.json`) and all other outputs identical (`logs/hashes_run3.txt`).
  In run 3 too the freeze (22:37:49Z) preceded the Stage 2 outputs (22:37:50Z).
- Found by the clean-copy reproduction: `tests/test_inputs.py` checked the audit log before `code/prepare_data.py` had created it, so in a fresh copy it failed; the audit check was moved to `tests/test_audit.py`, run right after the data preparation; no analysis code changed.
  The clean copy then reproduced all outputs (`logs/hashes_clean_copy.txt` identical to `logs/hashes_run3.txt`).
