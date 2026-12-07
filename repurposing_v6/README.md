# CDG Repurposing Package Version 6 (`repurposing_v6`)

For non-commercial research use only.
Every row in this package is a hypothesis for laboratory evaluation and never a clinical recommendation, dose, or treatment guideline.

## What Version 6 Is

`repurposing_v6` unites the full two-track hypothesis breadth of version 4 (`repurposing_v4`) with the verified CDG literature, structured safety grading, and tried-or-avoid safeguards of version 5 (`repurposing_v5`), while repairing the underlying network, paralog, and cofactor bugs across all computational engines.
Earlier packages (`repurposing_v3/`, `repurposing_v4/`, and `repurposing_v5/`) remain frozen and reproducible as archives.

Across all 198 CDG genes (`gene_universe_v5.csv`), version 6 produces at least one approved-drug hypothesis, clean supplementable nutrient, or published CDG intervention for 178 of 198 genes (leaving 20 genes without a row, compared with 103 empty genes in version 5).
Every number reported in this package is bounded by the limits documented in `KNOWN_DEFECTS.md`, including the fact that 101 of the 144 genes on the approved-drug track carry only exploratory cell-line transcriptional leads (`Tier_C`) whose standalone method showed no benchmark skill.

## Index of This Package

- `benchmark/PROTOCOL_V6.md`: pre-scoring specification of benchmark block roles, libraries, layer-split ordinal rankers, and evaluation rules.
- `benchmark/PROTOCOL_FROZEN_V6.json`: SHA-256 freeze manifest covering 52 code, score, configuration, and scorer files verified before running the evaluation suite.
- `benchmark/score_v6.py`: freeze writer, freeze verifier, and one-shot scorer calling `repurposing_v4/benchmark/harness/score_v4.py` (`10,000` bootstrap and permutation draws, `seed = 20261201`).
- `benchmark/stack_v6/stack_v6.py`: layer-split sign-constrained ordinal pairwise ranker fixing the clipped regularization grid (Defect 16) and 120-item gene-specific truncation (Defect 44) of version 4.
- `methods/ENGINE_CHANGES_V6.md`: itemized record of every engine and nutrient builder bug fix with before-and-after counts on development and Block B labels.
- `METHODS.md`: plain-English description of the methods, combination weights, safety grades, and exclusion policies.
- `TABLES.md`: exact column dictionary for all six standalone CSV deliverables.
- `CHANGES_FROM_V4_AND_V5.md`: side-by-side comparison of versions 4, 5, and 6.
- `KNOWN_DEFECTS.md`: open scientific, statistical, and curation limitations of version 6.
- `atlas_v6/`: builder (`build_atlas_v6.py`), slide-deck builder (`build_deck_v6.py`), template (`explorer_v6_template.html`), standalone offline explorer (`CDG_v6_drug_repurposing_explorer.html`), 26-slide results deck (`CDG_v6_results_deck.html`), six CSV deliverables, `site_facts_v6.json`, and `ATLAS_V6_MANIFEST.json`.
- `tests/`: automated regression, freeze, hygiene, and public-page tests for version 6.

## Rebuilding and Verifying Version 6

From the repository root:

```sh
repurposing_v6/.venv/bin/python -I repurposing_v6/benchmark/score_v6.py --verify
SOURCE_DATE_EPOCH=1796169600 repurposing_v6/.venv/bin/python -I repurposing_v6/atlas_v6/build_atlas_v6.py
bash site_v6/scripts/copy_v6_pages.sh
repurposing_v6/.venv/bin/python -I -m pytest -q repurposing_v6/tests site_v6/tests
python3 scripts/update_manifest.py --check --package repurposing_v6
```

The pages and tables of version 6 are no longer served; `site_v6/` keeps them exactly as they were served, and `ARCHIVES.md` at the root of the repository says how to read them (see `KNOWN_DEFECTS.md`, "Changes made on 7 Dec 2026").
