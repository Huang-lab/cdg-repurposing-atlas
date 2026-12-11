# CDG repurposing, version 7 (`repurposing_v7`)

For non-commercial research use only.
Every row this package produces is a hypothesis for laboratory evaluation and never a clinical recommendation, dose, or treatment guideline.

**Built, scored once, and published.**
Every stage has run, the benchmark was frozen and scored once, and `public/` holds the four pages and the seven tables that the site serves.
`python3 -I repurposing_v7/run.py status` says what each stage does and whether it has been built.

`release.json` still records the status as in preparation.
That file is named by the freeze record, so it is never edited: it says what was true when the benchmark was frozen, which was before the pages existed.
What the release actually contains is this document, and the pages themselves.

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

## What a reader sees

`public/` is the whole of what is served, and `python3 -I site/publish.py` copies it into `standalone_reports/` without changing a byte.
Four pages, each a single file that needs no connection, with the two fonts and all the data inside it.

| Page | What it is |
| --- | --- |
| `index.html` | where to start: a gene finder, what a lead is and is not, every headline figure with the sentence that limits it |
| `explorer.html` | the gene browser: a search and filter beside the list, then one page for each gene, with sections for what is never proposed, what the rules remove, and the methods |
| `benchmark.html` | one card for each method, in counts, with a dot and its range beside what guessing and what the common treatments would have done |
| `deck.html` | the slides, in six sections, on a fixed canvas scaled to the screen: arrows or space to move, `g` for the overview grid, `f` for full screen, and printing gives a PDF |

A gene has its own address, so `explorer.html#/gene/PMM2` can be linked to, bookmarked or cited, and the addresses earlier releases published land in the right place.
Both a light and a dark theme are built in, a reader can force either, and every colour pairing was checked against the usual contrast bar in a browser.

`rp7/pages/shell.py` holds the one stylesheet and the one page frame the three reading pages share; `rp7/pages/parts.py` holds the pieces more than one of them draws,
including the name every method is given in front of a reader.
`node site/qa/check_pages.mjs` opens the published pages in the installed Chrome at two widths and in both themes and checks contrast, tap targets, text that is cut off
and anything that escapes the card it is in, slide by slide for the deck.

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

`scripts/vendor_v7_inputs.py`, at the root of the repository, is the one piece of code that touches both an earlier package and this one; it is what put `inputs/` there, and its `--check` proves each copy is still the file it came from.
That check needs versions 3 to 5, which were removed from the working tree on 10 Dec 2026, so it runs where they are, and `ARCHIVES.md` at the root of the repository says how.

## Earlier versions

`ARCHIVES.md` at the root of the repository describes every earlier version and the rules that keep it reproducible.
Nothing in this package depends on one, and no document here asks a reader to open one.
