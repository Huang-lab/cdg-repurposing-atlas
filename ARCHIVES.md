# The archives

This file describes the one earlier version of this work that is kept in the working tree, says where the others went and how to get them back, and gives the rules that keep an archive reproducible.
The documents of the latest version describe that version alone, so nothing a reader of the latest version needs is here.
[`JOURNEY.md`](JOURNEY.md) tells what every version built, tested and found.

The archive that is kept stays frozen.
A change to it is only ever a documented correction, recorded in that package's `KNOWN_DEFECTS.md` under a dated heading, and it never changes a table, a rank, a score, a safety grade, a source check or a frozen file.

## What each earlier version is

| Package | Released | In the working tree | What it is |
| --- | --- | --- | --- |
| `repurposing_v7/` | 7 Dec 2026 | yes | Five methods that nominate and grade a candidate instead of dropping it, one benchmark scored once on four lists that had all been opened before, a registered test against a plain list of common treatments that did not pass on either track, and the four pages and seven tables that the site served. It reads nothing outside its own folder. |
| `repurposing_v6/` | 2 Dec 2026 | no | Two-track approved-drug and clean-nutrient lists across all 198 CDG genes, with verified CDG clinical and laboratory evidence, structured S1 to S4 safety grades, a 68-pair tried-or-avoid table, and bug-fixed metabolic, chaperone, suppressor, backup-isoenzyme and nutrient engines. |
| `repurposing_v5/` | 1 Dec 2026 | no | One conservative treatment list per gene and disease form, evidence first, a table of what was tried or must be avoided, and the one-shot blind test on Block D. |
| `repurposing_v4/` | 28 to 30 Nov 2026 | no | The earlier approved-human-drug and clean-nutrient package, with its frozen protocol and its Block C scorecard. |
| `repurposing_v3/` | Nov 2026 | no | The earlier nutrient, baseline and pathway-atlas package, with its frozen hashes, its truth sets and the shared inputs that later versions read. |
| `site_v6/` | 2 Dec 2026 | no | The public site as it stood for version 6: the builder, the templates, the Chrome check, the tests, and every page and table exactly as it was served. |

Version 7 is the one earlier version kept, because the inputs of version 8 were copied from its inputs, and `scripts/vendor_v8_inputs.py` and the provenance tests of version 8 check each copy against the file it came from.
Removing it would retire those checks.
`repurposing_v7/public/` keeps the four pages and the seven tables of version 7 as they were published.
Each page is one file that needs no connection, so open `repurposing_v7/public/index.html` in a browser to read that site offline.
Nothing in that folder is served any more.

## Where versions 3 to 6 went

Versions 3, 4, 5 and 6 and `site_v6/` were removed from the working tree on 10 Dec 2026.
That was 2,507 tracked files, about 250 MB, 405 Python files and 96,586 lines of Python, counted at commit `05c2acf`.
No page, table or running stage of version 7 or 8 reads them.
Only the check of how the inputs of version 7 were copied did, and that check now runs from the history, as described below.

Nothing was lost: every file is in the history of the repository, and commit `05c2acf` holds every one of them.
The history keeps its size, because removing files from the working tree does not remove them from earlier commits.
The folder `archive/` and the work folders under `~/.cache/` were not touched.

To get them back, open the whole repository as it stood then, in a folder beside this one:

```sh
git worktree add ../cdg-at-05c2acf 05c2acf
```

Every version is present in that folder, and `git worktree remove ../cdg-at-05c2acf` takes it away again.
The pinned environments are not in git, so install the one a package needs again with `python3.12 -m venv <package>/.venv` and `<package>/.venv/bin/python -m pip install --require-hashes -r <package>/requirements.lock.txt`.
For one file, `git show 05c2acf:repurposing_v5/README.md` prints it.
For one package without the rest, `git archive 05c2acf repurposing_v5 | tar -x -C <an empty folder>` writes it there.

The check of how the inputs of version 7 were copied needs versions 3 to 5, so it runs in that folder:

```sh
python3 -I scripts/vendor_v7_inputs.py --check
CDG_REQUIRE_ARCHIVES=1 repurposing_v7/.venv/bin/python -m pytest -q repurposing_v7/tests
```

The chain behind the inputs can also be checked from the history alone, without opening that folder.
For each input that version 7 copied, `repurposing_v7/inputs/INPUTS_MANIFEST.json` records the commit (`7e557bf`), the path and the sha256 of the file it came from, and `git show 7e557bf:<that path> | shasum -a 256` prints the same value.
On 10 Dec 2026 all 49 of those files did (4 from version 3, 22 from version 4 and 23 from version 5), and the fiftieth input, `cdg_catalog/gene_catalog.csv`, was made by a recipe that the manifest records.
`repurposing_v8/inputs/INPUTS_MANIFEST.json` carries the same record for each input that version 8 took from version 7, under `earlier_origin`.

In the working tree, two tests of version 7 skip and say so: the one that compares each copied input with the file it came from, and the one that makes the derived table again.
With `CDG_REQUIRE_ARCHIVES=1` in the working tree they fail, because the files are not present, so the flag is for the folder opened above.
`scripts/vendor_v7_inputs.py` says the same and exits with 2 where the files are not present.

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

- In version 7, the files named by `repurposing_v7/outputs/benchmark/PROTOCOL_FROZEN.json` are verified by `python3 -I repurposing_v7/run.py verify`, and `repurposing_v7/outputs/benchmark/SCORED_MARKER.json` prevents the benchmark from being scored again.
  Its four lists of answers had all been opened before it was designed, so a result on one measures regression and not blind confirmation, and only the modules that `rp7/paths.py` permits may read them.
  The rates it first published counted at most five leads from any one disease, which made them too high; `repurposing_v7/KNOWN_DEFECTS.md` records that as a correction, and version 8 counts every lead.
- The lists of answers of versions 3 to 6 (Blocks B, C and D) were opened before version 7 was designed, so they are used and not blind: a result on one of them measures regression and not blind confirmation.
  Block D was built once after the freeze of version 5 and scored once, and the marker that refused a second run is in the history with the rest of that version.
- A package that is removed from the working tree is removed whole: its folder, its line in `.gitignore`, its jobs in `.github/workflows/ci.yml` and its entry in `scripts/update_manifest.py` go together, and `JOURNEY.md` gets a dated entry that says what it was, which commit holds it and how to get it back.
- Every short address that an earlier version of the site served is listed in `site/earlier_addresses.json` and stays answered, so that a link somebody kept still opens a page.
- No citation is written from memory: every identifier shown in a public table comes from a checked record, verified by script.
- `python -I` ignores `PYTHONHASHSEED`, so every set iteration in an engine or builder is sorted deterministically; the tests run engines and builders under two hash seeds without `-I`.
- Work folders (`CDG_V7_WORK`, default `~/.cache/cdg_v7_work`, and `CDG_V8_WORK`, default `~/.cache/cdg_v8_work`) stay outside the repository, so every tracked file stays under 5 MB.
- No line-ending conversion is allowed (`.gitattributes`).

## Rebuilding the archive

Rebuild the archive only for a documented correction, and record it in that package's `KNOWN_DEFECTS.md`.
From the repository root, with the pinned environment of version 7:

```sh
repurposing_v7/.venv/bin/python -I repurposing_v7/run.py all
repurposing_v7/.venv/bin/python -I repurposing_v7/run.py verify
repurposing_v7/.venv/bin/python -m pytest -q repurposing_v7/tests
python3 scripts/update_manifest.py --check --package repurposing_v7
```

`run.py all` of version 7 never freezes and never scores, so it cannot change what was scored.
After any of these, run `python3 scripts/update_manifest.py` so every `MANIFEST.sha256` stays exact.
