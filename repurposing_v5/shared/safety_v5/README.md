# Safety layer of version 5 (`shared/safety_v5/`)

This work is for non-commercial research use only.
Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.
Every safety statement is a summary of label-level information from US labels and public tables.
It is not a clinical assessment and it implies no dose.

This folder grades every treatment hypothesis row of a CDG list (S1 to S4) from structured public data, by fixed rules, with no sentence written by a model.
The rules are in [`SAFETY_RULES_V5.md`](SAFETY_RULES_V5.md), which was written before the data of this layer were retrieved.
The grade is `grade_v5.grade(item, gene, form, group, basis, track=None, far_above_intake=False)`, a pure function of the committed tables of this folder.

## What is here

- `SAFETY_RULES_V5.md`: the fixed rules, the choices made where the protocol is silent, and the dated changes.
- `sentences_v5.csv`, `lexicon_v5.csv`, `class_table_v5.csv`: the fixed sentences of every flag, the word lists and patterns that read a label, and the class table.
- `grade_v5.py`: the grade, and `safety_sort_key` (the grade orders group 3 and never reorders groups 1 and 2).
- `build_safety_v5.py`: builds the committed tables; `--offline` rebuilds them from the work folder without the network.
- `fetch_v5.py`, `labels_v5.py`, `drugs_v5.py`, `organs_v5.py`, `nutrients_v5.py`: the polite client and the readers of the sources.
- The committed tables: `drug_safety_v5.csv.gz` (one row per library drug), `label_quotes_v5.csv.gz` (quotes of at most 25 words with the label identifier), `dili_v5.csv.gz`, `organ_flags_v5.csv`, `organ_terms_v5.csv.gz`, `nutrient_items_v5.csv.gz`, `nutrient_limits_v5.csv` (every age band), `nutrient_hazards_v5.csv`.
- `sources_v5.json` (address, date, size and sha256 of every source and of every table) and `build_report_v5.json` (the counts of the build).

## Rebuild

From the repository root:

```sh
repurposing_v5/.venv/bin/python -I repurposing_v5/shared/safety_v5/build_safety_v5.py            # fetch what is missing, then build
repurposing_v5/.venv/bin/python -I repurposing_v5/shared/safety_v5/build_safety_v5.py --offline  # build from the work folder only
repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_safety.py
```

The downloads (about 1.8 GB of label files, the DILIrank workbook and the HPO files) stay in the work folder (`CDG_V5_WORK`, default `~/.cache/cdg_v5_work`, subfolder `safety_v5`) and never enter git.
The client name is `generic-client`, requests carry no name, e-mail or key, and a refusal (401, 403 or a challenge page) is recorded and never worked around.
