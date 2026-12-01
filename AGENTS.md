# Agent instructions

For Claude Code, Copilot, Cursor and any other coding agent.
Edit this file when the repository changes.

## Authorship

A human is always the primary `Author:` of a commit; never commit as `Claude`, `Copilot` or a bot.
Check the commit and not the config: `git log -1 --format='%an <%ae> / committer %cn'`.
Add no agent as co-author unless the person who asked for the change says so.

## What is here

`repurposing_v5/` is the latest version (version 5, released on 1 Dec 2026, built on the branch `v5-round`): one treatment list per gene and disease form, evidence first, a table of what was tried or must be avoided, and one blind test that the ranker did not pass.
Read `repurposing_v5/README.md` for the index of the package and `repurposing_v5/benchmark/PROTOCOL_V5.md` before anything else, because the protocol fixes the label blocks, the ranker, the build of block D and the order of the freeze before any result existed.
`repurposing_v4/` and `repurposing_v3/` are archives: they stay frozen and reproducible, and a change to either is a correction that is written in its `KNOWN_DEFECTS.md`.
`repurposing_v3/` is the v3 package: the nutrient and baseline methods, their frozen protocols, the sealed-test results and the builder of the pathway atlas and the deck (`atlas/`).
`repurposing_v3/README.md` is its index, `METHODS.md` says how every v3 method works and `KNOWN_DEFECTS.md` lists the limits.
`repurposing_v4/` is the v4 approved-human-drug and clean-nutrient package: its pre-sealed-C freeze record (`benchmark/PROTOCOL_FROZEN_V4.json`), one-shot sealed-C confirmatory scorecard (`benchmark/results/v4_confirmatory_scorecard.csv`), explorer builder (`atlas_v4/`), and the facts file that the site builder merges into the progression page (`atlas_v4/site_facts_v4.json`).
Its explorer carries a banner that says it is archived and links to the explorer of version 5 (added on 1 Dec 2026 and recorded in its `KNOWN_DEFECTS.md`; its four tables did not change).
`repurposing_v4/README.md` is its index, with `CHANGES_FROM_V3.md` (what changed), `METHODS.md` (how it works, in plain English), `TABLES.md` (what each column means) and `KNOWN_DEFECTS.md` (the limits).
The libraries and benchmark scores of v4 keep every drug; the exclusion policy of the CDG drug table (oncology and immunosuppressant classes, withdrawn, non-human and skeleton-only entries) lives in `repurposing_v4/atlas_v4/build_atlas_v4.py` and is described in `repurposing_v4/METHODS.md` section 4.
`repurposing_v4/benchmark/harness/layer_hit_rates.py` reads only the development and block B labels; never point it at block C.
`standalone_reports/` holds what is served: the landing page (`index.html`, latest version only), the v5 explorer and its five CSV tables, the separate progression page (`CDG_progression.html`, `/progression`), the archived v4 explorer (`/v4`) and its four CSV tables, the archived v3 atlas, deck and CSVs (the progression page links them), and `robots.txt`.
`vercel.json` serves that folder: `/explorer`, `/drugs` and `/v5` open the v5 explorer, `/v4` opens the archived v4 explorer, and `/progression`, `/atlas` and `/deck` open the progression page and the archived v3 pages.
`site/` builds the two pages that belong to no single version, the landing page (`index.html`) and the progression page (`CDG_progression.html`), from its templates and one facts file per version (`repurposing_v4/atlas_v4/site_facts_v4.json` and `repurposing_v5/atlas_v5/site_facts_v5.json`).
Every figure of those pages is a placeholder that the builder fills from a facts file, so no number is typed into a template.
Edit the two pages in `site/templates/` or in the facts of a version and run `python3 -I site/build_site.py`; never edit them by hand in `standalone_reports/`, and a new version adds its facts file and does not edit an older package.
Everything in `standalone_reports/` is public once it is deployed, so `site/tests/test_site.py` lists the files that may be there; put nothing else in it.
Public pages are written in plain English for readers who are not data scientists: no file names, column names or score codes in visible text, and every number says what limits it.
The work is for non-commercial research use only: keep that statement on the landing page, in the footer of the atlas and in the README.

## Version 5: the rules

- Block D (`sealed_D`) is built once by `repurposing_v5/benchmark/truth_v5/build_block_D_v5.py` after the freeze and scored once by `repurposing_v5/benchmark/freeze_and_score_sealed_D.py --run`, which writes the marker `benchmark/results/BLOCK_D_SCORED_V5.json`; a second run is refused, so never rebuild or re-score it.
- Never read block C or block D from a module that the protocol does not name (`paths_v5.MAY_READ_BLOCK_C`; a test lists the modules that may name block D in code).
- Block C is a used, not blind, regression check for version 5; the version 4 verdicts on it stay as they are.
- No citation is written from memory: every identifier comes from a record that a script checked (`repurposing_v4/methods/curation_v4/checked_sources_v4.csv`, the harvest and the grading pipeline), and a class rule never deletes an evidence row.
- `python -I` ignores `PYTHONHASHSEED`, so the order of every set iteration in an engine or a builder is fixed by sorting; the tests of version 5 run the engines under two seeds without `-I`.
- The work folder (`CDG_V5_WORK`, default `~/.cache/cdg_v5_work`) stays outside the repository: downloads, caches, the Chrome check screenshots and large intermediate files go there, because the manifest lists every file of a package and every tracked file must stay under 5 MB.
- A file that `repurposing_v5/benchmark/PROTOCOL_FROZEN_V5.json` names changes only with an entry in `repurposing_v5/benchmark/POST_FREEZE_LOG_V5.md` that says what changed, why, and what it cannot affect; a test enforces the list of files that may change at all.
- Each engine fix has its own commit, a regression test and a before-and-after table in `repurposing_v5/methods/ENGINE_CHANGES_V5.md`; every deviation from the plan is an amendment of `repurposing_v5/benchmark/PROTOCOL_V5.md`.

## Frozen files: do not edit

A file named by a freeze record is hash-checked: `repurposing_v3/benchmark/B_FREEZE.json`, each `methods/*/PROTOCOL_FROZEN.json`, `shared/SEALED_HASHES.txt`, `repurposing_v4/benchmark/PROTOCOL_FROZEN_V4.json`, `repurposing_v4/shared/SEALED_C_HASHES.txt`, `repurposing_v5/benchmark/PROTOCOL_FROZEN_V5.json` and `repurposing_v5/shared/SEALED_D_HASHES.txt`.
From `repurposing_v3/`, `python -I benchmark/harness/verify_freeze.py methods/<method>` must keep reporting 0 mismatches.
Everything else under `repurposing_v3/` and `repurposing_v4/` may be edited when a correction needs it; run `python3 scripts/update_manifest.py` afterwards, because each package's `MANIFEST.sha256` lists every file.
Never re-score `sealed_C`: `repurposing_v4/benchmark/freeze_and_score_sealed_C.py` skips a block C result that exists, and the scorecard can be rewritten from the stored outputs with `--scorecard-only`.
No line-ending conversion is allowed (`.gitattributes`): 71 files have CRLF line endings and their hashes are frozen.

## Rebuild and check

For v5, from the repository root (`repurposing_v5/.venv` comes from `repurposing_v5/requirements.lock.txt`, see `repurposing_v5/README.md`):

```sh
repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
repurposing_v5/.venv/bin/python -I -m ruff check .
SOURCE_DATE_EPOCH=1795824000 repurposing_v5/.venv/bin/python -I repurposing_v5/atlas_v5/build_atlas_v5.py
bash scripts/copy_v5_pages.sh
python3 scripts/update_manifest.py --check --package repurposing_v5
```

`bash scripts/copy_v5_pages.sh` is the one command that writes the public pages of version 5: the facts file of the site (`atlas_v5/write_site_facts_v5.py`), the explorer and a byte-exact copy of the five tables in `standalone_reports/` (`atlas_v5/render_explorer_v5.py --site-links`), and the landing page and the progression page (`site/build_site.py`).
Run it after every rebuild of the tables, then `python3 scripts/update_manifest.py`, because the manifest of version 5 lists the facts file.
The pages are checked in Chrome (headless, nothing to install) by `node repurposing_v5/atlas_v5/qa/check_pages_v5.mjs --page standalone_reports/CDG_v5_treatment_hypothesis_explorer.html --no-sweep --no-variants` and by `node site/qa/check_site_pages.mjs`; both write their screenshots into the work folder, and both must report no failure.
Engines write their outputs into their own package folders.

For the site, from the repository root: `python3 -I site/build_site.py --check` says whether the two site pages equal their templates and facts, and `repurposing_v4/.venv/bin/python -I -m pytest -q site/tests` checks what is served.

From the repository root, for every package: `ruff check .`, `bash scripts/check_hygiene.sh` (it checks tracked files only, so run it again after `git add`) and `python3 scripts/update_manifest.py --check`.

For v4 (an archive; rebuild only to make a correction), from the repository root (`repurposing_v4/.venv` comes from `repurposing_v4/requirements.lock.txt`, see `repurposing_v4/README.md`):

```sh
repurposing_v4/.venv/bin/python -I -m pytest -q repurposing_v4/tests site/tests
PYTHONHASHSEED=0 SOURCE_DATE_EPOCH=1795824000 repurposing_v4/.venv/bin/python -I repurposing_v4/atlas_v4/build_atlas_v4.py
cp repurposing_v4/atlas_v4/CDG_v4_drug_repurposing_explorer.html repurposing_v4/atlas_v4/cdg_*.csv standalone_reports/
python3 -I site/build_site.py
```

After a v4 rebuild, check with `git status` that only what the correction touches changed (an unchanged rebuild gives identical bytes) and run `python3 scripts/update_manifest.py`; a test fails when a page, a table and the data disagree.
When a document of `repurposing_v4/` quotes a number, a test compares it with the scorecard; change the document and the scorecard together.

For v3, from `repurposing_v3/` (`atlas/.venv` comes from `atlas/requirements.lock.txt`: `uv venv atlas/.venv --python 3.12 && uv pip install --python atlas/.venv/bin/python --require-hashes -r atlas/requirements.lock.txt`):

```sh
PYTHONHASHSEED=0 SOURCE_DATE_EPOCH=1795132800 PY=atlas/.venv/bin/python bash atlas/run_atlas.sh
atlas/.venv/bin/python -I -m pytest -q atlas/tests
```

After a rebuild copy the two HTML pages and the five CSV tables of `atlas/dist/` to `standalone_reports/`; a test fails when a page, a table and the data disagree.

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
