# The archives

This file is the one place that describes the earlier versions of this work and the rules that keep them reproducible.
The documents of the latest version describe that version alone, so nothing a reader of the latest version needs is here.

Every archive stays frozen.
A change to an archive is only ever a documented correction, recorded in that package's `KNOWN_DEFECTS.md` under a dated heading, and it never changes a table, a rank, a score, a safety grade, a source check or a frozen file.

## What each archive is

| Package | Released | What it is |
| --- | --- | --- |
| `repurposing_v7/` | 7 Dec 2026 | Five methods that nominate and grade a candidate instead of dropping it, one benchmark scored once on four lists that had all been opened before, a registered test against a plain list of common treatments that did not pass on either track, and the four pages and seven tables that the site served. It reads nothing outside its own folder. |
| `repurposing_v6/` | 2 Dec 2026 | Two-track approved-drug and clean-nutrient lists across all 198 CDG genes, with verified CDG clinical and laboratory evidence, structured S1 to S4 safety grades, a 68-pair tried-or-avoid table, and bug-fixed metabolic, chaperone, suppressor, backup-isoenzyme and nutrient engines. |
| `repurposing_v5/` | 1 Dec 2026 | One conservative treatment list per gene and disease form, evidence first, a table of what was tried or must be avoided, and the one-shot blind test on Block D. |
| `repurposing_v4/` | 28 to 30 Nov 2026 | The earlier approved-human-drug and clean-nutrient package, with its frozen protocol and its Block C scorecard. |
| `repurposing_v3/` | Nov 2026 | The earlier nutrient, baseline and pathway-atlas package, with its frozen hashes and the shared inputs that later versions read. |

`repurposing_v7/public/` keeps the four pages and the seven tables of version 7 as they were published.
Each page is one file that needs no connection, so open `repurposing_v7/public/index.html` in a browser to read that site offline.
Nothing in that folder is served any more.

`site_v6/` keeps the public site as it stood for version 6: the builder, the templates, the Chrome check, the tests, and in `site_v6/served/` every page and table exactly as it was served.
Open `site_v6/served/index.html` in a browser to read that site offline; `site_v6/served/CDG_progression.html` beside it records how the project changed across versions 3, 4, 5 and 6.
Nothing in that folder is served any more.

## The folder `archive/`

The folder `archive/` holds the reports, the bundles and the model fits of the stages of the work that came before version 3, and it stays on the author's disk.
It is not part of the repository, and no package, page or table needs it.
Three small files of it are the exception, because the tests of version 8 hold what its README says about the graph model (TxGNN) to them:

- `archive/3_stage4_txgnn_and_model_extension_2026-11-17/cdg_txgnn_fresh_access_v2.json`, what that stage was answered when it asked for a trained model;
- `archive/3_stage4_txgnn_and_model_extension_2026-11-17/txgnn_cdg_complete_fit_v1/report_txgnn_cdg_complete_fit_v1.md`, the report of the fit that stage made itself;
- `archive/3_stage4_txgnn_and_model_extension_2026-11-17/txgnn_cdg_complete_fit_v1/evaluation/heldout_macro_metrics.csv`, the table of that fit's held-out metrics.

Together they are 18 KB, they hold no raw data and no path of any machine, and `.gitignore` lets them through by name.
To keep another file of that folder, add a line for it to `.gitignore` and say here why.
`repurposing_v8/tests/test_v8_txgnn_decision.py` holds these three to being tracked, and holds the repository to no others of the folder.

## Rules that protect the archives

- Files named by a freeze record are hash-checked and are never edited: `repurposing_v3/benchmark/B_FREEZE.json`, each `repurposing_v3/methods/*/PROTOCOL_FROZEN.json`, `repurposing_v3/shared/SEALED_HASHES.txt`, `repurposing_v4/benchmark/PROTOCOL_FROZEN_V4.json`, `repurposing_v4/shared/SEALED_C_HASHES.txt`, `repurposing_v5/benchmark/PROTOCOL_FROZEN_V5.json`, `repurposing_v5/shared/SEALED_D_HASHES.txt`, and `repurposing_v6/benchmark/PROTOCOL_FROZEN_V6.json`.
- In version 7, the files named by `repurposing_v7/outputs/benchmark/PROTOCOL_FROZEN.json` are verified by `python3 -I repurposing_v7/run.py verify`, and `repurposing_v7/outputs/benchmark/SCORED_MARKER.json` prevents the benchmark from being scored again.
  Its four lists of answers had all been opened before it was designed, so a result on one measures regression and not blind confirmation, and only the modules that `rp7/paths.py` permits may read them.
  The rates it first published counted at most five leads from any one disease, which made them too high; `repurposing_v7/KNOWN_DEFECTS.md` records that as a correction, and version 8 counts every lead.
- In version 6, the 52 artifacts named by `repurposing_v6/benchmark/PROTOCOL_FROZEN_V6.json` are verified by `repurposing_v6/benchmark/score_v6.py --verify`, and `repurposing_v6/benchmark/results/V6_SCORED_MARKER.json` prevents the benchmark suite from being run again.
- In version 5, Block D (`sealed_D`) was built once after the freeze and scored once by `repurposing_v5/benchmark/freeze_and_score_sealed_D.py --run`, which wrote `BLOCK_D_SCORED_V5.json`; a second run is refused, so it is never scored again, and you must never rebuild or re-score it.
- Blocks B, C and D are used, not blind: each had been opened before version 6 was designed, so a result on one of them measures regression and not blind confirmation, and only the modules named by `paths_v6.MAY_READ_USED_BLOCKS` (or `paths_v5.MAY_READ_BLOCK_C` in version 5) may read them.
- Any file named by `repurposing_v5/benchmark/PROTOCOL_FROZEN_V5.json` changes only with an entry in `repurposing_v5/benchmark/POST_FREEZE_LOG_V5.md`, and must still satisfy `repurposing_v5/tests/test_v5_freeze.py`.
- No citation is written from memory: every identifier shown in a public table comes from a checked record, verified by script.
- `python -I` ignores `PYTHONHASHSEED`, so every set iteration in an engine or builder is sorted deterministically; the tests run engines and builders under two hash seeds without `-I`.
- Work folders (`CDG_V7_WORK`, default `~/.cache/cdg_v7_work`, `CDG_V6_WORK`, default `~/.cache/cdg_v6_work`, and `CDG_V5_WORK`, default `~/.cache/cdg_v5_work`) stay outside the repository, so every tracked file stays under 5 MB.
- No line-ending conversion is allowed (`.gitattributes`).

## Rebuilding an archive

Rebuild an archive only for a documented correction, and record it in that package's `KNOWN_DEFECTS.md`.
From the repository root.

Version 7:

```sh
python3 -I scripts/vendor_v7_inputs.py --check
repurposing_v7/.venv/bin/python -I repurposing_v7/run.py all
repurposing_v7/.venv/bin/python -I repurposing_v7/run.py verify
CDG_REQUIRE_ARCHIVES=1 repurposing_v7/.venv/bin/python -m pytest -q repurposing_v7/tests
python3 scripts/update_manifest.py --check --package repurposing_v7
```

`run.py all` of version 7 never freezes and never scores, so it cannot change what was scored.

Version 6:

```sh
bash site_v6/scripts/copy_v6_pages.sh
repurposing_v6/.venv/bin/python -I -m pytest -q repurposing_v6/tests site_v6/tests
repurposing_v6/.venv/bin/python -I repurposing_v6/benchmark/score_v6.py --verify
node site_v6/qa/check_site_pages.mjs
python3 scripts/update_manifest.py --check --package repurposing_v6
```

Version 5 (`site_v6/scripts/copy_v5_pages.sh` rewrites the facts of version 5, its explorer and the two pages built from facts):

```sh
bash site_v6/scripts/copy_v5_pages.sh
repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
node repurposing_v5/atlas_v5/qa/check_pages_v5.mjs --page site_v6/served/CDG_v5_treatment_hypothesis_explorer.html --no-sweep --no-variants
python3 scripts/update_manifest.py --check --package repurposing_v5
```

Version 4:

```sh
repurposing_v4/.venv/bin/python -I -m pytest -q repurposing_v4/tests
PYTHONHASHSEED=0 SOURCE_DATE_EPOCH=1795824000 repurposing_v4/.venv/bin/python -I repurposing_v4/atlas_v4/build_atlas_v4.py
cp repurposing_v4/atlas_v4/CDG_v4_drug_repurposing_explorer.html repurposing_v4/atlas_v4/cdg_*.csv site_v6/served/
python3 -I site_v6/build_site.py
```

Version 3, from `repurposing_v3/`:

```sh
PYTHONHASHSEED=0 SOURCE_DATE_EPOCH=1795132800 PY=atlas/.venv/bin/python bash atlas/run_atlas.sh
atlas/.venv/bin/python -I -m pytest -q atlas/tests
python -I benchmark/harness/verify_freeze.py methods/<method>
```

After any of these, run `python3 scripts/update_manifest.py` so every `MANIFEST.sha256` stays exact.
