# Agent instructions

For Claude Code, Copilot, Cursor and any other coding agent.
Edit this file when the repository changes.

## Authorship

A human is always the primary `Author:` of a commit; never commit as `Claude`, `Copilot` or a bot.
Check the commit and not the config: `git log -1 --format='%an <%ae> / committer %cn'`.
Add no agent as co-author unless the person who asked for the change says so.

## What is here

`repurposing_v6/` is an archive now (version 6, released on 2 Dec 2026): two-track approved-human-drug and clean-supplementable-nutrient lists across all 198 CDG genes, combining verified CDG clinical and laboratory evidence (Tier E), structured S1 to S4 safety grades, a 68-pair tried-or-avoid safeguard table, and bug-fixed metabolic, chaperone, suppressor, backup-isoenzyme and nutrient/donor-loading engines.
Read `repurposing_v6/README.md`, `repurposing_v6/METHODS.md` and `repurposing_v6/benchmark/PROTOCOL_V6.md` before changing anything in version 6.
`repurposing_v7/` is the latest version: it stands on its own, reading nothing outside its own folder, and `repurposing_v7/README.md` says what it is for and how to run it.
`repurposing_v7/PROTOCOL.md` says how it was tested and was written before it was tested; `repurposing_v7/KNOWN_DEFECTS.md` says what is wrong with the result.
Read all three before changing anything in version 7.
`repurposing_v8/` is in preparation on the branch `v8-round` and is not published: it stands on its own in the same way, `repurposing_v8/README.md` says what it is for, and the site keeps serving version 7 until `site/latest.json` names the pages of version 8.
Its inputs are copied from those of version 7 by `scripts/vendor_v8_inputs.py`, and `repurposing_v8/tests/test_v8_faithful_port.py` shows that the methods it carried over write what version 7 wrote.
What version 7 did not hold is fetched once by `scripts/fetch_v8_inputs.py`, which records the address, the release and the day of each file in `scripts/v8_fetched_inputs.json`; nothing is fetched while the package runs.
`scripts/check_txgnn_access.py` records, in `scripts/v8_txgnn_access.json`, whether a trained TxGNN model can be had, which is why that earlier method was not brought back (`repurposing_v8/README.md` says what was found).
`repurposing_v6/`, `repurposing_v5/`, `repurposing_v4/` and `repurposing_v3/` are archives, and so is `site_v6/`, which keeps the public site as it stood for version 6.
[`ARCHIVES.md`](ARCHIVES.md) is the one place that describes every archive and the rules that keep it reproducible, and it holds the command that rebuilds each one.
Read it before touching anything in an archive: an archive stays frozen, and any change to one is a documented correction recorded in that package's `KNOWN_DEFECTS.md`.
`standalone_reports/` is what is served, and everything in it is public once deployed.
Nothing is built or edited there: `site/latest.json` names one folder of finished pages, `python3 -I site/publish.py` copies that folder in, and `site/tests/test_site.py` checks what is served and how `vercel.json` serves it.
The pages of version 6 are built by `site_v6/build_site.py` into `site_v6/served/`, from `site_v6/templates/` and the per-version facts files (`repurposing_v4/atlas_v4/site_facts_v4.json`, `repurposing_v5/atlas_v5/site_facts_v5.json` and `repurposing_v6/atlas_v6/site_facts_v6.json`).
Every figure of those pages is a placeholder filled from a facts file, so no number is typed into a template.
Public pages are written in plain English for readers who are not data scientists: no file names, column names or score codes in visible text, and every headline number states what limits it.
The work is for non-commercial research use only: keep that statement on the landing page, in the footer of every explorer and in the README.

## The rules that protect a benchmark and an archive

[`ARCHIVES.md`](ARCHIVES.md) states them in full, and they bind every version, not only the archived ones:

- A benchmark is frozen before it is scored and scored once; a marker file in the package refuses a second run, and you never remove one.
- A file named by a freeze record is hash-checked and is never edited.
- A block that has been opened is used, not blind: say so wherever its result is shown, and read it only from the modules the package's paths module permits.
- No citation is written from memory: every identifier in a public table comes from a record verified by script.
- `python -I` ignores `PYTHONHASHSEED`, so every set iteration in an engine or builder is sorted deterministically; tests run engines and builders under two hash seeds without `-I`.
- A work folder (`CDG_V6_WORK`, default `~/.cache/cdg_v6_work`) stays outside the repository for caches and Chrome screenshots, keeping every tracked file under 5 MB.
- No record names the work folder, or any other place on the machine that built it, by its path: the writers of version 8 refuse to write one, because a freeze can name a file that holds one and then it cannot be corrected.
- Run `python3 scripts/update_manifest.py` whenever a non-frozen file in a package is updated, so every `MANIFEST.sha256` stays exact.
- No line-ending conversion is allowed (`.gitattributes`).

## Rebuild and check

Everything, from the repository root:

```sh
python3 -I scripts/vendor_v7_inputs.py --check
python3 -I scripts/vendor_v8_inputs.py --check
python3 -I scripts/fetch_v8_inputs.py structures --check
python3 -I scripts/fetch_v8_inputs.py rescue --check
python3 -I scripts/fetch_v8_inputs.py matrix --check
python3 -I scripts/fetch_v8_inputs.py block_e --check
python3 -I scripts/fetch_v8_inputs.py phenotype --check
python3 -I scripts/check_txgnn_access.py --check
CDG_REQUIRE_ARCHIVES=1 repurposing_v7/.venv/bin/python -m pytest -q repurposing_v7/tests site/tests
CDG_REQUIRE_ARCHIVES=1 repurposing_v8/.venv/bin/python -m pytest -q repurposing_v8/tests
repurposing_v6/.venv/bin/python -I -m pytest -q repurposing_v6/tests repurposing_v5/tests repurposing_v4/tests site_v6/tests
repurposing_v7/.venv/bin/python -I -m ruff check .
python3 -I site/publish.py --check
python3 scripts/update_manifest.py --check
bash scripts/check_hygiene.sh
```

`repurposing_v7/run.py all` rebuilds everything that may be rebuilt; it never freezes and never scores.
Those two stages are run by name, by a person, and refuse a second time, because a benchmark that can be scored again until it looks good measures the person running it.

`python3 -I site/publish.py` is the only thing that writes into `standalone_reports/`; it copies in the folder of finished pages that `site/latest.json` names, and `--check` writes nothing and reports any difference.
The layout of the pages is checked in Chrome by hand, because a browser result depends on the machine: `node site/qa/check_pages.mjs`.
The same check for the pages kept in `site_v6/` is `node site_v6/qa/check_site_pages.mjs`.
[`ARCHIVES.md`](ARCHIVES.md) holds the command that rebuilds each archived version; rebuild one only for a documented correction.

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
