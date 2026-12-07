# CDG treatment lists, version 5 (`repurposing_v5`)

**Status: Deprecated and archived (2 Dec 2026).**
Version 5 has been superseded by version 6 (`repurposing_v6/`), which restores two-track approved-drug and clean-nutrient breadth across all 198 CDG genes while carrying forward version 5's verified CDG literature, structured safety grades, and tried-or-avoid safeguards.
This package stays frozen and reproducible so earlier links, tables, and the one-shot Block D blind-test record can always be verified.

This folder is the version 5 package: treatment lists for the 198 genes behind congenital disorders of glycosylation (CDG), built on the branch `v5-round`.
It sits next to `repurposing_v3/` and `repurposing_v4/`, which stay frozen and reproducible.
This work is for non-commercial research use only.
Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.
Nothing here was tested at the bench by this project, and no glycosylation biochemist has reviewed the lists.

## The short version

- There is one list per gene and disease form (209 forms of 198 genes), in an order that puts evidence first.
  Group 1 holds what was used in patients with the condition, aimed at its cause, with benefit reported: 44 rows for 29 genes.
  Group 2 holds what worked in a laboratory model of the condition: 97 rows for 61 genes.
  Group 3 holds predictions by a rule that has a past record above a bar, and the supply of a sugar to a nucleotide-sugar transporter: 15 rows for 8 genes.
  The symptom block holds treatments aimed at a symptom, reported in genotyped patients: 88 rows for 44 genes.
  A separate table lists what was tried and did not help, what may harm and what must be restricted: 39 pairs for 27 genes.
  For 103 of the 198 genes the lists have no row at all, and the pages say so.
- Every row of the lists carries its study design, a safety grade with its reasons and the sentence that it is a hypothesis for the bench.
  A row that rests on a record also carries its level of evidence (E5 trial, cohort or guideline; E4 patient reports; E3 laboratory model; E2 mechanism only; E1 mention only; E0 nothing found) and its checked sources with a quote.
  A predicted row carries the past record of its rule instead of a level and a quote, and a row of the tried-or-avoid table carries its reason and a note.
- The ranker of predicted leads was tested once on metabolic diseases that it had never seen (block D), and it did not pass its registered test (`METHODS.md`, section 8).
  The strength of this version is the evidence layer, and the predictions are a short list of leads with a stated past record.
  A second check on the CDG literature did not confirm any family of rules either, and it has almost nothing to compare (`METHODS.md`, section 9).
- Versions 3 and 4 are archives.
  What changed, and what it did to the results, is in [`CHANGES_FROM_V4.md`](CHANGES_FROM_V4.md).

## What is here

- [`METHODS.md`](METHODS.md): how the lists are made and tested, in plain English.
- [`TABLES.md`](TABLES.md): every column of every public table.
- [`CHANGES_FROM_V4.md`](CHANGES_FROM_V4.md): what the check of version 4 found, what was done and what it did to the results.
- [`KNOWN_DEFECTS.md`](KNOWN_DEFECTS.md): the limits that remain, each with what it affects.
- [`benchmark/PROTOCOL_V5.md`](benchmark/PROTOCOL_V5.md): the protocol that fixed every decision before any result existed, with its amendments.
- [`benchmark/POST_FREEZE_LOG_V5.md`](benchmark/POST_FREEZE_LOG_V5.md): every change to a frozen file after the freeze, with its reason and what it cannot affect.
- [`benchmark/results/`](benchmark/results/): the results of block D, the side analyses and the CDG literature test.
- [`atlas_v5/`](atlas_v5/): the table builder, the explorer page and its checks, and the public tables.
- [`evidence/`](evidence/): the harvest of the literature, the grading pipeline and the graded evidence table, and the check of every cited record.
- [`methods/`](methods/): the engines (copied from version 4 and fixed one fault at a time), the donor-loading layer and the rule table.
- [`shared/`](shared/): the safety layer, the gene universe, the one module that names every outside path and the deterministic writers.
- [`tests/`](tests/): the tests of version 5.
- `requirements.in` and `requirements.lock.txt`: the hash-locked environment.

## The public files

The tables are in `atlas_v5/` and are copied byte for byte to `standalone_reports/`.

| File | What it holds |
| --- | --- |
| `cdg_198_treatment_hypotheses_v5.csv` | One list per gene and disease form, in the groups above. |
| `cdg_198_tried_or_avoid_v5.csv` | What was tried and did not help, what may harm, what must be restricted, and conflicting evidence. |
| `cdg_198_per_gene_summary_v5.csv` | One row per gene: the first lead of each group, the counts and the status of the gene. |
| `cdg_v5_method_scorecard.csv` | Every model on every block, with the role of the block. |
| `cdg_v5_evidence_sources.csv` | Every paper and trial that is cited, with the result of the check. |
| `CDG_v5_treatment_hypothesis_explorer.html` | The explorer page. |

## Reproduce and test

From the repository root:

```sh
uv venv repurposing_v5/.venv --python 3.12
uv pip install --python repurposing_v5/.venv/bin/python --require-hashes -r repurposing_v5/requirements.lock.txt
repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
python3 scripts/update_manifest.py --check --package repurposing_v5
SOURCE_DATE_EPOCH=1796083200 repurposing_v5/.venv/bin/python -I repurposing_v5/atlas_v5/build_atlas_v5.py
```

Downloads and large intermediate files go to a work folder outside the repository (`CDG_V5_WORK`, default `~/.cache/cdg_v5_work`).
Block D is built and scored once, by `benchmark/freeze_and_score_sealed_D.py`, and a marker refuses a second run; its result is in `benchmark/results/`.
