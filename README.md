# cdg-repurposing-atlas

Treatment hypotheses for the 198 genes behind congenital disorders of glycosylation, each with a measure of how often that kind of reasoning has turned out right on other genetic diseases.

- **Use:** non-commercial research use only.
  Every lead is a hypothesis for a laboratory bench and never a clinical recommendation, a dose, or medical advice; see [Terms of use](#terms-of-use).
- **Latest version:** [`repurposing_v8/`](repurposing_v8/README.md), with version 7 kept as the one archive in the working tree and described in [`ARCHIVES.md`](ARCHIVES.md).
- **The whole story:** [`JOURNEY.md`](JOURNEY.md) tells how the work was built and tested from its first stages to version 8, what each version found, and what went wrong on the way.
- **Contact:** Huang Lab ([github.com/Huang-lab](https://github.com/Huang-lab)), and please open an issue for anything wrong or unclear.
- **Data:** built from public databases and from published literature; no participant-level data.

## What is published

[`standalone_reports/`](standalone_reports/) is what the site serves, and it holds only the latest version.

| Page | What it is |
| --- | --- |
| [`index.html`](standalone_reports/index.html) | where to start, with a gene finder |
| [`explorer.html`](standalone_reports/explorer.html) | one page for each gene (`/explorer`) |
| [`benchmark.html`](standalone_reports/benchmark.html) | how well each method works, in counts (`/benchmark`) |
| [`deck.html`](standalone_reports/deck.html) | the whole thing in order, for reading through (`/deck`) |
| [`tables/`](standalone_reports/tables/) | the tables holding everything on those pages, uncapped; the one with the approved-medicine leads is in two parts |

Every address an earlier version published is redirected to the page that replaces it, so a link somebody kept still works.

## What came out

Every figure below is counted from the published tables.
Where a sentence is quoted word for word from [`repurposing_v8/RESULTS.md`](repurposing_v8/RESULTS.md), that document gives the ranges and the tables behind it, and [`repurposing_v8/KNOWN_DEFECTS.md`](repurposing_v8/KNOWN_DEFECTS.md) says what limits each figure.

1. **Every one of the 198 genes has a lead, and 77 have something already published for them.**
   6,770 of the 15,778 leads are shown first, and a cap governs what is seen first and never what exists.
2. **On the list of answers that was built after the methods were frozen, the methods together were better than guessing on approved medicines, and it is still a low rate.**
   On the list that was built after the methods were frozen, the methods together put a known treatment on 30 of 3,301 medicine leads (0.91%).
   Picking medicines at random would have found 0.11%, so that is 7.9 times as often as chance.
   The list covers 25 disease groups, and allowing for that the true figure could be anywhere from 4.2 times to 14 times.
   That is better than guessing, and it is still a low rate in plain terms: about 1 lead in 110.
   On the first look, most of the hits come from leads that only three methods proposed: the public drug-matching model, which may have been given some of its answers, and two that make no lead for any CDG gene.
   The leads of all the other methods together cannot be told apart from guessing.
   The "Use the scores of a public drug-matching model" method, on approved medicines: its inputs include the assessment reports of the European Medicines Agency, and 123 of the 123 known treatments on this list (100%) were taken from it or from sources that draw on it, so some of what it finds here it may have been given.
   On nutrients and supplements, the list built after the methods were frozen holds only 15 genes in 11 disease groups, below the 30 genes in 20 disease groups that were required before anything is called blind, so nothing on nutrients and supplements is called blind.
3. **The methods together did not clearly add to a plain list of the treatments that other diseases use.**
   When the last 3 of that list's first 10 places for each gene were given to the methods' best 3 leads, 5 genes gained a known treatment and 1 lost one, of 34: a net change of +11.8 points, which the counts allow to be anywhere from -3.7 to +31.7 points.
   A test on this many genes could only have seen a gap of about 27 points, so it neither shows a gain nor rules one out.
4. **The methods differ more than the headline does.**
   Taking the methods one by one, on the first look and on approved medicines.
   Of the 12 methods that can be tested, 2 were better than guessing, 3 could not be told from guessing and 7 had too few leads to tell.
   The "Act on the gene's own protein" method and the "Act on a protein linked to the gene's protein" method made no lead at all for any of the 198 genes behind these disorders, so whatever they scored on other diseases says nothing about CDG.
5. **Nothing measured here is about CDG, and only one list of answers is blind.**
   No list of answers contains a CDG gene, and every list but the one built after the freeze had been opened before, so every figure on those is an upper limit.
6. **A review after the score found mistakes, and they are recorded and not corrected.**
   A review after the score found mistakes that are listed in the known defects of the package and are not corrected here, because a list is scored once.
7. **55 gene and intervention pairs across 27 genes are never proposed**, because somebody has recorded them as tried without benefit, harmful, or to be avoided.
   Not being on that list does not mean a thing is safe.

## Rebuild and verify

From the repository root, with the pinned environment of the latest package:

```sh
python3 -I scripts/vendor_v8_inputs.py --check
repurposing_v8/.venv/bin/python -I repurposing_v8/run.py all
python3 -I site/publish.py
CDG_REQUIRE_ARCHIVES=1 repurposing_v8/.venv/bin/python -m pytest -q repurposing_v8/tests site/tests
repurposing_v8/.venv/bin/python -I -m ruff check .
python3 scripts/update_manifest.py --check
bash scripts/check_hygiene.sh
```

`run.py all` never freezes, never builds the unopened list of answers and never scores: those three stages are run by name, by a person, and refuse a second time.
`site/publish.py` is the only thing that writes into `standalone_reports/`, and `site/latest.json` names the folder it copies in.

Nothing in those commands deploys.
`vercel.json` serves `standalone_reports/` as it is, with no build, and `.vercelignore` keeps a deploy from the command line to that folder and `vercel.json`, because the rest of the repository is the packages that make the pages and their inputs, which no page needs.
From the repository root, once you are logged in to Vercel, `npx vercel deploy --prod` publishes what is in `standalone_reports/`.

## Rules that protect the benchmarks and the archives

[`AGENTS.md`](AGENTS.md) holds the full rules for people and coding agents, and [`ARCHIVES.md`](ARCHIVES.md) describes the archived version that is kept and the rules that keep it reproducible.

- A benchmark is frozen before it is scored and scored once; a marker in the package refuses a second run, and both stages refuse to run from inside a test.
- A file named by a freeze record is hash-checked and never edited, so a stage run again is a check and not a chance to change the answer.
- A block that has been opened is used, not blind: a result on one is regression and not confirmation, and only the scorer may read it.
- No citation is written from memory: every identifier in a public table comes from a checked record.
- `python -I` ignores `PYTHONHASHSEED`, so every set iteration is sorted deterministically, and the tests run under two hash seeds.
- A work folder (`CDG_V8_WORK`, under `~/.cache/`) stays outside the repository, so every tracked file stays under 5 MB.

## Layout

```
standalone_reports/   what is served: the pages and tables of the latest version only
site/                 what is published: latest.json names the folder, publish.py copies it in, tests check the live site
repurposing_v8/       the latest published version: reads nothing outside its own folder
repurposing_v7/       an archive, the one earlier version kept (see ARCHIVES.md)
scripts/, tests/      hygiene checks, secret-pattern tests, the manifest tool, the independent recount of every rate, and the scripts that copied the inputs of versions 7 and 8 in
JOURNEY.md            how the work was built and tested, version by version, including the versions that were removed from the working tree
```

Versions 3 to 6 and the site of version 6 are no longer in the working tree.
They are in the history of the repository, and [`JOURNEY.md`](JOURNEY.md) says what each one was and how to get it back.

## Terms of use

This work is for non-commercial research use only.
Code and documents in this repository are MIT licensed ([`LICENSE`](LICENSE)); built pages and tables are shared for non-commercial research use only because third-party resources require it, and they are never medical advice.
Tables derived from third-party databases keep the terms of those resources, which are recorded for each input in [`repurposing_v8/INPUTS.md`](repurposing_v8/INPUTS.md).

## Conventions

[`AGENTS.md`](AGENTS.md) holds the editing rules for people and coding agents.
`scripts/check_hygiene.sh` checks tracked files for machine paths, oversized files and forbidden patterns.
