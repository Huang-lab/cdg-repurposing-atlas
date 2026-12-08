# CDG repurposing, version 8 (`repurposing_v8`)

For non-commercial research use only.
Every row this package produces is a hypothesis for laboratory evaluation and never a clinical recommendation, dose, or treatment guideline.

**In preparation.**
The package is being built.
The inputs are in, the five methods carried over from the previous release write what that release wrote, five methods have been added (target matching, the interaction-based suppressor, network proximity, look-alikes of what an enzyme makes or acts on, and genetic rescue in yeast, flies, worms and cells), and nothing has been frozen or scored.
`python3 -I repurposing_v8/run.py status` says what each stage does and whether it has been built.

## What version 8 is for

Four things.

1. **Count every lead.**
   The figure the previous release published for how often a kind of lead turned out to be a known treatment counted at most five leads from any one disease and kept the right ones first, which flattered the kinds that show the most leads.
   Here every lead is counted, each figure has a range worked out by resampling whole diseases, and each is shown beside what a random pick would have found.
2. **Ask two questions of every method, and keep a method that answers neither well.**
   Is it better than guessing, and does it add something that simply knowing the common treatments does not.
   The list of common treatments is context and never a gate: the answer keys record what has been tried before, so a method that proposes something new is bound to find less in them.
3. **Open a new answer list only after the methods are frozen.**
   It is built by rules fixed beforehand, from sources no earlier version used, and it excludes every CDG gene and every gene already in an earlier list.
   Nothing that was frozen could have been chosen knowing what it holds.
4. **Stand on its own.**
   This package reads nothing outside its own folder.
   Everything it needs was copied into `inputs/` once, and `inputs/INPUTS_MANIFEST.json` records for each file what it is for, where it came from and the hash of both the copy and the original.
   What the previous release did not hold was fetched once by a script that is kept, and the manifest records for each such file the address asked, the release, the day, and how many of the entries asked for were answered.

## Running it

From the repository root, with the pinned environment of this package:

```sh
python3 -I repurposing_v8/run.py status
repurposing_v8/.venv/bin/python -I repurposing_v8/run.py all
repurposing_v8/.venv/bin/python -m pytest -q repurposing_v8/tests
python3 scripts/update_manifest.py --check --package repurposing_v8
```

`run.py all` never freezes, never builds the new answer list and never scores.
Those three stages are run by name, by a person, in that order, and refuse a second time, because a benchmark that can be scored again until it looks good measures the person running it and not the method.

Build the environment with `uv venv repurposing_v8/.venv --python 3.12` and `uv pip install --python repurposing_v8/.venv/bin/python --require-hashes -r repurposing_v8/requirements.lock.txt`.
Use `python -I`: it ignores `PYTHONHASHSEED`, which is what keeps a set in a method from iterating in a different order from one run to the next.

## What is in this folder

```
run.py          the one entry point; run.py status lists every stage
release.json    the one place a release number or a date is typed
rp8/            the code: paths, writers, stages, methods, ranking
inputs/         everything this package reads, copied in or fetched once, with INPUTS_MANIFEST.json
outputs/        what each stage writes
tests/          the checks
```

`scripts/vendor_v8_inputs.py`, at the root of the repository, is the one piece of code that touches both the previous release and this one; it is what put `inputs/` there, and `--check` proves each copy is still the file it came from.
`scripts/fetch_v8_inputs.py` is the script that fetched what version 7 did not hold: the structure keys of PubChem, which the look-alike method compares compounds by, and the table of which gene rescues which in yeast, flies, worms and cells, which the genetic-rescue method reads (made from two files of the Alliance of Genome Resources, whose addresses and hashes it records, since the two are too large to keep);
`--check` says whether the files are the ones recorded in `scripts/v8_fetched_inputs.json`.
`tests/test_v8_faithful_port.py` runs the carried methods again and shows that they write what the previous release wrote, byte for byte.

## Earlier versions

`ARCHIVES.md` at the root of the repository describes every earlier version and the rules that keep it reproducible.
Nothing in this package depends on one, and no document here asks a reader to open one.
