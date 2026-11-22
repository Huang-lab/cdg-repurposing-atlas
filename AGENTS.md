# Agent instructions

For Claude Code, Copilot, Cursor and any other coding agent. Edit this file when the repository changes.

## Authorship

A human is always the primary `Author:` of a commit; never commit as `Claude`, `Copilot` or a bot.
Check the commit and not the config: `git log -1 --format='%an <%ae> / committer %cn'`.
Add no agent as co-author unless the person who asked for the change says so.

## What is here

`repurposing_v3/` is the package: the methods, their frozen protocols, the sealed-test results and the builder of the atlas and the deck (`atlas/`).
`standalone_reports/` holds the built pages and tables, and the page that Vercel serves (`vercel.json`, `index.html`).
Everything in `standalone_reports/` is public once it is deployed, so a test lists the files that may be there; put nothing else in it.
The work is for non-commercial research use only: keep that statement on the landing page, in the footer of the atlas and in the README.
`repurposing_v3/README.md` is the index of the package, `METHODS.md` says how every method works and `KNOWN_DEFECTS.md` lists the limits.

## Frozen files: do not edit

A file named by a freeze record is hash-checked: `repurposing_v3/benchmark/B_FREEZE.json`, each `methods/*/PROTOCOL_FROZEN.json` and `shared/SEALED_HASHES.txt`.
From `repurposing_v3/`, `python -I benchmark/harness/verify_freeze.py methods/<method>` must keep reporting 0 mismatches.
Everything else under `repurposing_v3/` may be edited; run `python3 scripts/update_manifest.py` afterwards, because `MANIFEST.sha256` lists every file.
No line-ending conversion is allowed (`.gitattributes`): 71 files have CRLF line endings and their hashes are frozen.

## Rebuild and check

From `repurposing_v3/`:

```sh
PYTHONHASHSEED=0 SOURCE_DATE_EPOCH=1795132800 PY=atlas/.venv/bin/python bash atlas/run_atlas.sh
atlas/.venv/bin/python -I -m pytest -q atlas/tests
```

From the repository root: `ruff check .`, `bash scripts/check_hygiene.sh` and `python3 scripts/update_manifest.py --check`.
`atlas/.venv` comes from `atlas/requirements.lock.txt` (`uv venv atlas/.venv --python 3.12 && uv pip install --python atlas/.venv/bin/python --require-hashes -r atlas/requirements.lock.txt`).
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
