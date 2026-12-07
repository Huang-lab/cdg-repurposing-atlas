# Agent instructions

For Claude Code, Copilot, Cursor and any other coding agent.
Edit this file when the repository changes.

## Authorship

A human is always the primary `Author:` of a commit; never commit as `Claude`, `Copilot` or a bot.
Check the commit and not the config: `git log -1 --format='%an <%ae> / committer %cn'`.
Add no agent as co-author unless the person who asked for the change says so.

## What is here

`repurposing_v6/` is the latest version (version 6, released on 2 Dec 2026): two-track approved-human-drug and clean-supplementable-nutrient lists across all 198 CDG genes, combining verified CDG clinical and laboratory evidence (Tier E), structured S1 to S4 safety grades, a 68-pair tried-or-avoid safeguard table, and bug-fixed metabolic, chaperone, suppressor, backup-isoenzyme and nutrient/donor-loading engines.
Read `repurposing_v6/README.md`, `repurposing_v6/METHODS.md` and `repurposing_v6/benchmark/PROTOCOL_V6.md` before changing anything in version 6.
`repurposing_v5/`, `repurposing_v4/` and `repurposing_v3/` are archives: they stay frozen and reproducible, and any change to an archive is a documented correction recorded in its `KNOWN_DEFECTS.md`.
`repurposing_v5/` is the deprecated and archived v5 package (released 1 Dec 2026): one conservative treatment list per gene and disease form, evidence first, a table of what was tried or must be avoided, and the one-shot blind test on Block D (`repurposing_v5/README.md`, `repurposing_v5/benchmark/PROTOCOL_V5.md`, `repurposing_v5/KNOWN_DEFECTS.md`).
`repurposing_v4/` is the archived v4 approved-human-drug and clean-nutrient package (`repurposing_v4/README.md`, `repurposing_v4/METHODS.md`, `repurposing_v4/KNOWN_DEFECTS.md`).
`repurposing_v3/` is the archived v3 nutrient, baseline and pathway-atlas package (`repurposing_v3/README.md`, `repurposing_v3/METHODS.md`, `repurposing_v3/KNOWN_DEFECTS.md`).
Both archived explorers (`CDG_v5_treatment_hypothesis_explorer.html` when rendered with `--site-links`, and `CDG_v4_drug_repurposing_explorer.html`) carry `#archive-banner` at the top linking to the explorer of version 6; none of the CSV tables of v3, v4 or v5 changed when they were archived.
`standalone_reports/` holds what is served: the landing page (`index.html`, latest version 6 only), the v6 explorer, the v6 26-slide results deck (`CDG_v6_results_deck.html`), its six CSV tables, the separate progression page (`CDG_progression.html`, `/progression`), the deprecated and archived v5 explorer (`/v5`) and its five CSV tables, the archived v4 explorer (`/v4`) and its four CSV tables, the archived v3 atlas, deck and five CSVs, and `robots.txt`.
`vercel.json` serves that folder: `/explorer`, `/drugs` and `/v6` open the v6 explorer, `/deck` and `/deck-v6` open the v6 slide deck, `/v5` opens the deprecated and archived v5 explorer, `/v4` opens the archived v4 explorer, and `/progression`, `/atlas` and `/deck-v3` open the progression page and the archived v3 pages.
`site/` builds `index.html` and `CDG_progression.html` from `site/templates/` and the per-version facts files (`repurposing_v4/atlas_v4/site_facts_v4.json`, `repurposing_v5/atlas_v5/site_facts_v5.json` and `repurposing_v6/atlas_v6/site_facts_v6.json`).
Every figure of those pages is a placeholder filled from a facts file, so no number is typed into a template; edit `site/templates/` or a version's facts builder and run `python3 -I site/build_site.py`.
Everything in `standalone_reports/` is public once deployed, so `site/tests/test_site.py` enforces the exact list of served files.
Public pages are written in plain English for readers who are not data scientists: no file names, column names or score codes in visible text, and every headline number states what limits it.
The work is for non-commercial research use only: keep that statement on the landing page, in the footer of every explorer and in the README.

## Version 6 and Version 5: the rules

- In version 6, the 52 pre-evaluation artifacts in `repurposing_v6/benchmark/PROTOCOL_FROZEN_V6.json` are verified by `repurposing_v6/benchmark/score_v6.py --verify`, and `repurposing_v6/benchmark/results/V6_SCORED_MARKER.json` prevents re-running `score_v6.py --run`.
- Block D (`sealed_D`) in `repurposing_v5/` was built once after the v5 freeze and scored once by `repurposing_v5/benchmark/freeze_and_score_sealed_D.py --run`, which wrote `BLOCK_D_SCORED_V5.json`; a second run is refused, so never rebuild or re-score it.
- Blocks B, C and D are used, not blind, regression checks for version 6; never read them from any module outside `paths_v6.MAY_READ_USED_BLOCKS` (or `paths_v5.MAY_READ_BLOCK_C` in v5).
- No citation is written from memory: every identifier in a public table comes from a record verified by script (`cdg_v6_evidence_sources.csv`, `cdg_v5_evidence_sources.csv` and `checked_sources_v4.csv`).
- `python -I` ignores `PYTHONHASHSEED`, so every set iteration in an engine or builder is sorted deterministically; tests run engines and builders under two hash seeds without `-I`.
- Work folders (`CDG_V6_WORK` default `~/.cache/cdg_v6_work` and `CDG_V5_WORK` default `~/.cache/cdg_v5_work`) stay outside the repository for caches and Chrome QA screenshots, keeping every tracked file under 5 MB.
- In archived `repurposing_v5/`, any file named in `PROTOCOL_FROZEN_V5.json` changes only with an entry in `POST_FREEZE_LOG_V5.md` and must satisfy `test_v5_freeze.py`.

## Frozen files: do not edit

A file named by any freeze record is hash-checked: `repurposing_v3/benchmark/B_FREEZE.json`, each `methods/*/PROTOCOL_FROZEN.json`, `shared/SEALED_HASHES.txt`, `repurposing_v4/benchmark/PROTOCOL_FROZEN_V4.json`, `repurposing_v4/shared/SEALED_C_HASHES.txt`, `repurposing_v5/benchmark/PROTOCOL_FROZEN_V5.json`, `repurposing_v5/shared/SEALED_D_HASHES.txt`, and `repurposing_v6/benchmark/PROTOCOL_FROZEN_V6.json`.
From `repurposing_v3/`, `python -I benchmark/harness/verify_freeze.py methods/<method>` must keep reporting 0 mismatches.
Run `python3 scripts/update_manifest.py` whenever a non-frozen file in a package is updated so every `MANIFEST.sha256` stays exact.
No line-ending conversion is allowed (`.gitattributes`).

## Rebuild and check

For v6 (latest), from the repository root:

```sh
bash scripts/copy_v6_pages.sh
repurposing_v6/.venv/bin/python -I -m pytest -q repurposing_v6/tests repurposing_v5/tests repurposing_v4/tests site/tests
repurposing_v6/.venv/bin/python -I -m ruff check .
node site/qa/check_site_pages.mjs
python3 scripts/update_manifest.py --check
bash scripts/check_hygiene.sh
```

`bash scripts/copy_v6_pages.sh` rebuilds `repurposing_v6/atlas_v6/`, copies `CDG_v6_drug_repurposing_explorer.html`, `CDG_v6_results_deck.html` and the six `cdg_*v6*.csv` tables byte for byte into `standalone_reports/`, and runs `python3 -I site/build_site.py`.

For archived v5 (rebuild only for a documented archive correction; `scripts/copy_v5_pages.sh` rewrites the v5 facts, explorer and site pages):

```sh
repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
node repurposing_v5/atlas_v5/qa/check_pages_v5.mjs --page standalone_reports/CDG_v5_treatment_hypothesis_explorer.html --no-sweep --no-variants
```

For archived v4 (rebuild only for a documented archive correction):

```sh
repurposing_v4/.venv/bin/python -I -m pytest -q repurposing_v4/tests site/tests
PYTHONHASHSEED=0 SOURCE_DATE_EPOCH=1795824000 repurposing_v4/.venv/bin/python -I repurposing_v4/atlas_v4/build_atlas_v4.py
cp repurposing_v4/atlas_v4/CDG_v4_drug_repurposing_explorer.html repurposing_v4/atlas_v4/cdg_*.csv standalone_reports/
python3 -I site/build_site.py
```

For archived v3, from `repurposing_v3/`:

```sh
PYTHONHASHSEED=0 SOURCE_DATE_EPOCH=1795132800 PY=atlas/.venv/bin/python bash atlas/run_atlas.sh
atlas/.venv/bin/python -I -m pytest -q atlas/tests
```

## Never commit

Raw data, cluster output (`*.stdout`, `logs/`), session logs, `tmp.*` and `scratch.*`, and absolute paths from your machine.
Write the build tree as `<build-tree>` in records and read it from an environment variable in scripts.
Run `scripts/check_hygiene.sh` before committing.

## Writing

Never use the em dash; use a plain dash.
In long Markdown files put each sentence on its own line.
Where a number is shown, say what limits it: every lead is a hypothesis for the bench and never a recommendation.

## Tests

Never weaken, skip or delete a failing test to make CI green; leave it failing and say so.
