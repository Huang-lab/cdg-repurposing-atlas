# Pass 3: pre-registered reconstruction of the GLM101 channel layout (PXD050018)

Every result here that depends on the layout is labelled "layout reconstructed".
The protocol is `PROTOCOL_PASS3.md` (v1.0) plus `PROTOCOL_PASS3_ADDENDUM_v1.1.md` (amendments A to C from the coordinator), both hashed in `PROTOCOL_PASS3.sha256` before the abundance table was opened.
`logs/abundance_first_opened.txt` shows that the table was first opened at 2026-11-19T21:56:03Z, after the v1.0 freeze (21:52:07Z) and the v1.1 freeze (21:55:09Z).
The layout decision was frozen in `logs/layout_frozen.sha256` before any contrast or known-rescue statistic was computed (first freeze 22:09:40Z, before the first Stage 2 run; current file 22:37:49Z, Stage 2 outputs 22:37:50Z).

## Outcome

| Level | What it decides | Result | Key values |
| --- | --- | --- | --- |
| Pairing (A1 to A3) | which two channels are one donor | not accepted | best matching joins 6 of 8 adjacent channel couples, within-pair r 0.31 to 0.65; A1 false, smallest partner gap -0.37 (needs 0.05), bootstrap 876 of 1,000 (needs 990) |
| Level O | pairing plus orientation | rejected | O2 false (two pairs, 128C/129C and 129N/130N, have core scores 0.14 and 0.26, under 0.5), O3 false (one pair 54% against the 70% minimum), p_O = 0.0005 |
| Level D | disease assignment | rejected | margin 0.009 (needs 0.05), bootstrap 469 of 1,000 (needs 950), p_D = 0.0005, hold-out failed in all three diseases (PMM2 SSR2 -1.89 vs -2.56, ALG2 SVEP1 -0.64 vs -1.15, ALG11 ICAM1 -0.63 vs unchanged); no disease identified |
| Level T (addendum A) | treated versus untreated, unpaired | accepted | treated = 127N, 128N, 129N, 130N, 131N, 132N, 133N, 134N; gap ratio g = 6.25 (needs 1.0); same split in 1,000 of 1,000 bootstraps; 24 of 24 hold-out direction genes agree; p_T = 0.0005 (minimum possible with 2,000 draws) |

- Sex check: uninformative (only DDX3Y and EIF1AY quantified; gap 0.08 log2).
- Figure 1B order: not rankable, because its implied pairing differs from the data pairing; it is also incompatible with the accepted treatment split.
- Treatment is perfectly confounded with TMTpro tag type (all N channels treated): an N-versus-C reporter artifact cannot be separated from treatment in this plex.

## Pooled unpaired contrast ("unpaired, treatment split only", 16 channels, residual df 14)

- 7,168 proteins, 116 at BH q < 0.05, Tier 1 3 up and 3 down, Tier 2 12 up and 11 down: Tier 2 reached (exploratory tier).
- Top proteins: HMGCR +1.85, LDLR +0.96, SQLE +0.99, FDFT1 +1.13, RNF145 +0.90, C1S -1.18, C1R -1.01, FILIP1 -0.78.
- Against the paper: the 36 quantified published numeric values (text and digitised volcano plots, all three diseases) correlate with the pooled log2FC at Pearson 0.983 with 100% sign agreement, hold-out genes included (`results/glm101_named_proteins.csv`).
- The paper's per-disease counts (PMM2 44, ALG2 36, 18 shared) cannot be compared, because no per-disease contrast is allowed under Level T; the pooled unpaired count by the paper's rule is 39.

## Known-rescue validation (`results/known_rescue_validation_pass3.csv`)

Nine pairings stay untestable in both versions (they need per-disease GLM101 effects, which Level T does not allow); their rows carry the reason.
The three pooled pairings, each in version (i) all shared proteins and (ii) without the 115 genes of the exclusion list:

| Pairing | Role | (i) rho, p | (ii) rho, p | Pre-registered verdict | After post hoc H2 |
| --- | --- | --- | --- | --- | --- |
| PMM2-Control vs pooled GLM101 | secondary | -0.487, 0.0001 | -0.492, 0.0001 | rule met (secondary, does not decide) | not specific |
| ALG1-Control vs pooled GLM101 | primary | -0.420, 0.0001 | -0.424, 0.0001 | rescue-sensitive | not shown to be specifically rescue-sensitive |
| SRD5A3-Control vs pooled GLM101 | primary | -0.404, 0.0001 | -0.405, 0.0001 | rescue-sensitive | not shown to be specifically rescue-sensitive |

Post hoc H2 (`results/post_hoc_rescue_diagnostics.csv`, descriptive): over all 6,435 balanced 8-versus-8 splits of the same 16 channels, 15%, 10% and 19% give a rho at least as negative (range about -0.74 to +0.72).
The disease vectors therefore share large axes of variation with any split of this plex, and the protein-permutation null of PROTOCOL_PASS2 section 6 is anti-conservative.
Removing the log2 PSM dependence does not change rho (partial rho -0.49, -0.42, -0.40).

## What this supports and what it does not

- Supported: the treated and untreated channels of PXD050018 can be told apart from the documented sterol response, and the pooled GLM101 effect reproduces the paper's published values closely.
- Not supported: any per-disease or per-individual layout, any paired analysis, and any claim that a disease signature is specifically reversed by GLM101.
- The plex has no healthy controls, there are at most three lines per disease, and there is no empty-liposome control, so carrier effects and mannose-1-phosphate effects cannot be separated (the authors themselves attribute the HMGCR, LDLR and BACE1 increases possibly to the liposomes).
- Treatment coincides with the N-versus-C tag type in the reconstructed layout.
- A reversal in fibroblasts would not, in any case, be evidence of clinical benefit.
- The channel map from the authors remains the only way to a per-disease answer; the draft email that asked for it, the full text of the paper and its figure crops were removed from this repository (the numbers read from the figures are in `notes/`).

## Exact commands

```
bash glm101_pass3/run_all.sh
```

`run_all.sh` syncs `.venv` from `requirements.lock.txt`, rebuilds the Stage 1 inputs and checks them against the frozen hashes (`tests/test_inputs.py`), runs `code/prepare_data.py` (audited, refuses on a protocol hash mismatch) and `tests/test_audit.py`, `code/layout.py` (about 10 minutes on one core), freezes the layout, runs `code/run_stage2.py` (limma through `code/contrast.R`, R 4.5 with limma 3.66.0 from `../../repro/rlib_default`, known-rescue with the unchanged pass 1 function), `tests/test_known_answer.py` (a synthetic plex with a planted layout must be recovered) and `code/post_hoc_rescue.py`.
A fresh copy of the directory (no results, data, logs or virtual environment), run with `bash run_all.sh`, reproduced all 14 outputs byte for byte (`logs/hashes_run3.txt` against `logs/hashes_clean_copy.txt`, gzip files compared on content); the run history and the one changed runtime field are in DEVIATIONS.md.

## Files

- Protocol and audit: `PROTOCOL_PASS3.md`, `PROTOCOL_PASS3_ADDENDUM_v1.1.md`, `PROTOCOL_PASS3.sha256`, `logs/abundance_first_opened.txt`, `logs/layout_frozen.sha256`, `DEVIATIONS.md`, `network_hosts.md`.
- Documented values: `notes/documented_values.csv`, `notes/holdout_split.csv`, `notes/heatmap_values.csv`, `notes/exclusion_list.csv`, digitised volcano values `notes/fig*_values.tsv`.
- Results: `results/layout_acceptance.json`, `results/layout_candidates.csv`, `results/layout_details/`, `results/glm101_contrasts.csv`, `results/de_glm101_pooled.csv.gz`, `results/glm101_named_proteins.csv`, `results/known_rescue_validation_pass3.csv`, `results/post_hoc_rescue_diagnostics.csv`.
- Nothing under `proteomics/` was written; pass 2 files were read only.
