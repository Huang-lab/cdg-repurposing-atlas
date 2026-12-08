# cdg-repurposing-atlas

Treatment hypotheses for the 198 genes behind congenital disorders of glycosylation, each with a measure of how often that kind of reasoning has turned out right on other genetic diseases.

- **Use:** non-commercial research use only.
  Every lead is a hypothesis for a laboratory bench and never a clinical recommendation, a dose, or medical advice; see [Terms of use](#terms-of-use).
- **Latest version:** [`repurposing_v7/`](repurposing_v7/README.md), with earlier versions kept as archives and described in [`ARCHIVES.md`](ARCHIVES.md).
- **In preparation:** [`repurposing_v8/`](repurposing_v8/README.md), on its own branch and not yet published; the site serves version 7 until it is.
- **Contact:** Huang Lab ([github.com/Huang-lab](https://github.com/Huang-lab)), and please open an issue for anything wrong or unclear.
- **Data:** built from public databases and from published literature; no participant-level data.

## What is published

[`standalone_reports/`](standalone_reports/) is what the site serves, and it holds only the latest version.

| Page | What it is |
| --- | --- |
| [`index.html`](standalone_reports/index.html) | where to start, with a gene finder |
| [`explorer.html`](standalone_reports/explorer.html) | one page for each of the 198 genes (`/explorer`) |
| [`benchmark.html`](standalone_reports/benchmark.html) | how well each method works, in counts (`/benchmark`) |
| [`deck.html`](standalone_reports/deck.html) | the whole thing in order, for reading through (`/deck`) |
| [`tables/`](standalone_reports/tables/) | seven tables holding everything on those pages, uncapped |

Every address an earlier version published is redirected to the page that replaces it, so a link somebody kept still works.

## What came out

Every figure below is counted from the published tables, and [`repurposing_v7/KNOWN_DEFECTS.md`](repurposing_v7/KNOWN_DEFECTS.md) says what is wrong with each of them.

1. **190 of the 198 genes have a published record or a lead**, and 77 have something already published for them.
   1,169 leads are shown first across all genes, out of 9,546 in all; a cap governs what is seen first and never what exists.
2. **The test registered before anything was scored did not pass on either track.**
   On the drug track the methods together put a known treatment in the first ten leads for 35 of 140 test genes, against 37 for a plain list of the treatments that other diseases use.
   On the nutrient track, 92 of 183 against 89.
   Neither gap is larger than the noise, and the protocol named that outcome in advance as one of three.
3. **The methods differ far more than the headline does.**
   Counting every lead, borrowing a treatment from a gene that shares a metabolite is right about 1 in 5; a nutrient feeding a route around the block, about 1 in 7; supplying what the broken step would have made, about 1 in 7.
   Raising a gene in cancer cell lines is right about 1 in 491 when it raises the gene itself, about three times as often as picking at random, and about 1 in 2,021 when it raises a gene that can stand in, which is no better than picking at random.
   That method proposes more than nine of every ten leads.
   Three of the five methods have a measured track record, one is weak, and one cannot be tested here at all.
   The figures first published counted at most five leads from any one disease and read 1 in 3, 1 in 4, 1 in 6 and 1 in 62; `repurposing_v7/KNOWN_DEFECTS.md` item 12 says what was wrong with that.
4. **Nothing measured here is about CDG, and none of it is blind.**
   No answer key contains a CDG gene, and every list had been opened before this version was designed, so every figure is an upper limit.
5. **55 gene and intervention pairs across 27 genes are never proposed**, because somebody has recorded them as tried without benefit, harmful, or to be avoided.
   Not being on that list does not mean a thing is safe.

## Rebuild and verify

From the repository root, with the pinned environment of the latest package:

```sh
python3 -I scripts/vendor_v7_inputs.py --check
repurposing_v7/.venv/bin/python -I repurposing_v7/run.py all
python3 -I site/publish.py
CDG_REQUIRE_ARCHIVES=1 repurposing_v7/.venv/bin/python -m pytest -q repurposing_v7/tests site/tests
repurposing_v7/.venv/bin/python -I -m ruff check .
python3 scripts/update_manifest.py --check
bash scripts/check_hygiene.sh
```

`run.py all` never freezes and never scores: those two stages are run by name, by a person, and refuse a second time.
`site/publish.py` is the only thing that writes into `standalone_reports/`, and `site/latest.json` names the folder it copies in.

## Rules that protect the benchmarks and the archives

[`AGENTS.md`](AGENTS.md) holds the full rules for people and coding agents, and [`ARCHIVES.md`](ARCHIVES.md) describes every archived version and the rules that keep it reproducible.

- A benchmark is frozen before it is scored and scored once; a marker in the package refuses a second run, and both stages refuse to run from inside a test.
- A file named by a freeze record is hash-checked and never edited, so a stage run again is a check and not a chance to change the answer.
- A block that has been opened is used, not blind: a result on one is regression and not confirmation, and only the scorer may read it.
- No citation is written from memory: every identifier in a public table comes from a checked record.
- `python -I` ignores `PYTHONHASHSEED`, so every set iteration is sorted deterministically, and the tests run under two hash seeds.
- A work folder (`CDG_V7_WORK`, under `~/.cache/`) stays outside the repository, so every tracked file stays under 5 MB.

## Layout

```
standalone_reports/   what is served: the pages and tables of the latest version only
site/                 what is published: latest.json names the folder, publish.py copies it in, tests check the live site
repurposing_v7/       the latest published version: reads nothing outside its own folder
repurposing_v8/       the version in preparation, built the same way and not yet published
repurposing_v6/       an archive, with v5, v4 and v3 beside it (see ARCHIVES.md)
site_v6/              the site as it stood for version 6, kept whole and no longer served
scripts/, tests/      hygiene checks, secret-pattern tests, the manifest tool, and the scripts that copied the inputs of versions 7 and 8 in
```

## Terms of use

This work is for non-commercial research use only.
Code and documents in this repository are MIT licensed ([`LICENSE`](LICENSE)); built pages and tables are shared for non-commercial research use only because third-party resources require it, and they are never medical advice.
Tables derived from third-party databases keep the terms of those resources, which are recorded for each input in [`repurposing_v7/INPUTS.md`](repurposing_v7/INPUTS.md).

## Conventions

[`AGENTS.md`](AGENTS.md) holds the editing rules for people and coding agents.
`scripts/check_hygiene.sh` checks tracked files for machine paths, oversized files and forbidden patterns.
