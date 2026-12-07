# CDG repurposing, version 7 (`repurposing_v7`)

For non-commercial research use only.
Every row this package produces is a hypothesis for laboratory evaluation and never a clinical recommendation, dose, or treatment guideline.

**Status: in preparation.**
The scaffold and the inputs are in place; the methods, the benchmark, the tables and the pages are being built.
`python3 -I repurposing_v7/run.py status` says which stages exist and which do not.

## What version 7 is for

Three things, each a direct answer to a problem found in version 6.

1. **Nominate with several methods, and grade rather than drop.**
   In version 6, two of five methods proposed nothing for any CDG gene, and 93 of every 100 visible drug rows came from the one method with no measured track record.
   Each round of fixes had removed candidates instead of lowering them, so a defensible lead and a harmful one were treated the same way: both disappeared.
   Here a candidate is removed only for harm or for a proven artefact, and everything else is shown with a grade, a reason and the track record of the kind of reasoning behind it.
2. **Measure what is published, and say plainly what the measurement is worth.**
   One function builds the list for any gene, and the benchmark scores that same function, so what is tested is what is shown.
   No test set contains a CDG gene, and each had been opened before this version was designed, so every number is an upper limit and no number is blind; the pages say so in those words.
3. **Stand on its own.**
   This package reads nothing outside its own folder.
   Everything it needs was copied into `inputs/` once, and `inputs/INPUTS_MANIFEST.json` records for each file what it is for, where it came from and the hash of both the copy and the original.

## Running it

From the repository root, with the pinned environment of this package:

```sh
python3 -I repurposing_v7/run.py status
repurposing_v7/.venv/bin/python -I repurposing_v7/run.py all
repurposing_v7/.venv/bin/python -m pytest -q repurposing_v7/tests
python3 scripts/update_manifest.py --check --package repurposing_v7
```

`run.py all` never freezes and never scores.
Those two stages are run by name, by a person, and refuse a second time, because a benchmark that can be scored again until it looks good measures the person running it and not the method.

Build the environment with `uv venv repurposing_v7/.venv --python 3.12` and `uv pip install --python repurposing_v7/.venv/bin/python --require-hashes -r repurposing_v7/requirements.lock.txt`.
Use `python -I`: it ignores `PYTHONHASHSEED`, which is what keeps a set in a method from iterating in a different order from one run to the next.

## What is in this folder

```
run.py          the one entry point; run.py status lists every stage
release.json    the one place a release number or a date is typed
rp7/            the code: paths, writers, stages, methods, ranking, benchmark, safety, tables, pages
inputs/         everything this package reads, copied in once, with INPUTS_MANIFEST.json
outputs/        what each stage writes
public/         exactly what is served, once the pages are built
tests/          the checks
```

`scripts/vendor_v7_inputs.py`, at the root of the repository, is the one piece of code that touches both an archived package and this one; it is what put `inputs/` there, and `--check` proves each copy is still the file it came from.

## Earlier versions

`ARCHIVES.md` at the root of the repository describes every earlier version and the rules that keep it reproducible.
Nothing in this package depends on one, and no document here asks a reader to open one.
