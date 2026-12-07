# cdg-repurposing-atlas

Two-track approved human drug and clean supplementable nutrient repurposing hypotheses for all 198 genes behind congenital disorders of glycosylation (CDG), combining verified CDG clinical and laboratory evidence, structured safety grades, tried-or-avoid safeguards, and bug-fixed computational ranking.

- **Latest version:** version 6 (`repurposing_v6/`, released 2 Dec 2026).
  Version 5 (`repurposing_v5/`, 1 Dec 2026) is deprecated and archived in favor of version 6, alongside archived version 4 (`repurposing_v4/`, 28 to 30 Nov 2026) and version 3 (`repurposing_v3/`); all three archives stay frozen and reproducible.
- **Use:** non-commercial research use only; every lead is a hypothesis for laboratory bench testing, never a recommendation or medical advice (see [Terms of use](#terms-of-use)).
- **Web explorer & slide deck:** [`standalone_reports/index.html`](standalone_reports/index.html) is the landing page served by `vercel.json`, pointing straight to the latest explorer ([`standalone_reports/CDG_v6_drug_repurposing_explorer.html`](standalone_reports/CDG_v6_drug_repurposing_explorer.html)) and the 26-slide plain-English-to-in-depth results deck ([`standalone_reports/CDG_v6_results_deck.html`](standalone_reports/CDG_v6_results_deck.html), `/deck`).
- **Progression & earlier versions:** [`standalone_reports/CDG_progression.html`](standalone_reports/CDG_progression.html) (`/progression`) records how the project evolved across versions 3, 4, 5 and 6, the version 5 blind test, every audit correction, and links to deprecated version 5 and the archived explorers, decks and CSV tables of versions 4 and 3.
- **Contact:** Huang Lab ([github.com/Huang-lab](https://github.com/Huang-lab)); please open an issue for anything wrong or unclear.
- **Data:** tables built from public databases and from published literature; no participant-level data.

## Key results in plain English (version 6)

Because proven CDG drug treatments are scarce, the computational methods were trained on a development split of non-CDG Mendelian diseases and evaluated on three external genetic-disease blocks.
Every figure below comes directly from the public tables in [`repurposing_v6/atlas_v6/`](repurposing_v6/atlas_v6/) and [`repurposing_v6/benchmark/results/`](repurposing_v6/benchmark/results/), and [`repurposing_v6/KNOWN_DEFECTS.md`](repurposing_v6/KNOWN_DEFECTS.md) lists all remaining limits.

1. **Two-track coverage across 198 CDG genes (209 disease forms):** version 6 provides at least one drug hypothesis, clean nutrient hypothesis or published CDG intervention for 178 of the 198 CDG genes, leaving 20 genes empty.
   Track A ranks up to 15 eligible approved human drugs per gene: 1,376 rows across 144 genes (43 genes with Tier E, Tier A or Tier B support and 101 genes with exploratory Tier C cell-line RNA or backup-isoenzyme support only).
   Track B ranks up to 12 clean supplementable nutrients, metabolic bypasses and sugar-donor precursors per gene: 235 rows across 123 genes.
   Published CDG patient and laboratory reports sit first in Tier E across 91 genes, with 344 of 345 cited PubMed and trial records passing automated verification.
2. **Known CDG sugar and nucleoside therapies rank first naturally:** separating organic cofactors and flux bypasses from generic divalent metal keywords places mannose first on `MPI`, D-galactose first on `PGM1` and `SLC35A2`, L-fucose first on `SLC35C1`, and uridine plus uridine triacetate first on `CAD`, without hand-coded score overrides.
3. **Tried-or-avoid safeguards and structured S1 to S4 safety grades:** 68 gene-intervention pairs across 32 genes are withheld on [`repurposing_v6/atlas_v6/cdg_198_tried_or_avoid_v6.csv`](repurposing_v6/atlas_v6/cdg_198_tried_or_avoid_v6.csv), uniting controlled-trial futility, reported harm, restricted dietary sugars, conflicting clinical reports and 29 quarantined pathway self-sabotage pairs.
   Every Track A and Track B row carries a structured S1 to S4 safety grade built from US FDA labels, boxed warnings, organ-involvement profiles and nutrient upper intake limits.
4. **Honest benchmark status (used regression checks, not blind):** in version 6, Blocks B, C and D had all been opened in earlier rounds, so all three are used, not blind, out-of-sample regression checks.
   On Block B, both combined rankers pass all validation checks: 27 of 99 known drug treatments (average position 0.14) and 40 of 90 known nutrient treatments (average position 0.10) land in the top 10.
   On Block C (all 44 of 44 cases now covered after restoring `SMN1`), the gene-specific drug ranker places 8 of 44 true drugs in the top 10 (average position 0.33), and the target and stabilizer method alone places 8 of 44 in the top 10 (11 of 44 in the top 25).
   On Block D (inborn errors of metabolism opened once in version 5), gene-specific drug top-10 hits rise from 1 of 21 to 2 of 21 (average position 0.41) and combined nutrient top-10 hits reach 2 of 16 (average position 0.09), though Block D remains low-power and unvalidated for blind discovery.
5. **What the lists do not do:** nothing here was tested at the bench by this project, no glycosylation biochemist has reviewed the lists, and evidence levels come from titles, abstracts and trial registries read by model graders rather than full-text clinical review.
   Every lead is a hypothesis for bench testing and never a clinical recommendation.

## Start here

| If you want to | Open |
| --- | --- |
| Look up a CDG gene | [`standalone_reports/index.html`](standalone_reports/index.html) or [`standalone_reports/CDG_v6_drug_repurposing_explorer.html`](standalone_reports/CDG_v6_drug_repurposing_explorer.html) |
| Walk through version 6 in slides | [`standalone_reports/CDG_v6_results_deck.html`](standalone_reports/CDG_v6_results_deck.html) (`/deck`, 26 offline slides from plain English to technical depth) |
| Read how version 6 works in plain English | [`repurposing_v6/METHODS.md`](repurposing_v6/METHODS.md) and [`repurposing_v6/methods/ENGINE_CHANGES_V6.md`](repurposing_v6/methods/ENGINE_CHANGES_V6.md) |
| See what changed from versions 4 and 5 | [`repurposing_v6/CHANGES_FROM_V4_AND_V5.md`](repurposing_v6/CHANGES_FROM_V4_AND_V5.md) or [`standalone_reports/CDG_progression.html`](standalone_reports/CDG_progression.html) |
| Look up what every CSV column means | [`repurposing_v6/TABLES.md`](repurposing_v6/TABLES.md) |
| Check every known defect and limit | [`repurposing_v6/KNOWN_DEFECTS.md`](repurposing_v6/KNOWN_DEFECTS.md) |
| Read the frozen benchmark protocol | [`repurposing_v6/benchmark/PROTOCOL_V6.md`](repurposing_v6/benchmark/PROTOCOL_V6.md) |
| Download the latest CSV tables | the six `cdg_*v6*.csv` files in [`standalone_reports/`](standalone_reports/) |
| Open deprecated & archived version 5 | [`standalone_reports/CDG_v5_treatment_hypothesis_explorer.html`](standalone_reports/CDG_v5_treatment_hypothesis_explorer.html) (`/v5`), [`repurposing_v5/README.md`](repurposing_v5/README.md) and [`repurposing_v5/KNOWN_DEFECTS.md`](repurposing_v5/KNOWN_DEFECTS.md) |
| Open the archived version 4 | [`standalone_reports/CDG_v4_drug_repurposing_explorer.html`](standalone_reports/CDG_v4_drug_repurposing_explorer.html) (`/v4`), [`repurposing_v4/README.md`](repurposing_v4/README.md) and [`repurposing_v4/KNOWN_DEFECTS.md`](repurposing_v4/KNOWN_DEFECTS.md) |
| Open the archived version 3 | the archive section of [`standalone_reports/CDG_progression.html`](standalone_reports/CDG_progression.html) and [`repurposing_v3/README.md`](repurposing_v3/README.md) |

## Layout

```
standalone_reports/   what is served: landing page, v6 explorer and tables, progression page, archived v5/v4/v3 pages and tables
site/                 what is published: site/latest.json names the folder of finished pages, site/publish.py copies it into standalone_reports/, and site/tests checks the live site
repurposing_v7/       the version being built: stands on its own, reads nothing outside its own folder (see repurposing_v7/README.md)
repurposing_v6/       latest released package: bug-fixed engines, two-track tables, explorer builder, frozen protocol and regression scorecard
repurposing_v5/       archived package: conservative per-form evidence lists, safety layer, frozen protocol and one-shot blind test
repurposing_v4/       archived package: earlier approved-drug and clean-nutrient engines, frozen protocol and Block C scorecard
repurposing_v3/       archived package: earlier nutrient and baseline methods, frozen hashes, shared inputs and pathway atlas
site_v6/              the site as it stood for version 6, kept whole and no longer served: builder, templates, Chrome check, tests, page-copy scripts and served/ with every page as it was served
scripts/, tests/      hygiene checks, secret-pattern tests, the manifest tool and the one script that copies the inputs of version 7 out of the archives
```

## Rebuild and verify

For the latest package (v6), from the repository root:

```sh
bash site_v6/scripts/copy_v6_pages.sh
python3 -I site/publish.py
repurposing_v6/.venv/bin/python -I -m pytest -q repurposing_v6/tests repurposing_v5/tests repurposing_v4/tests site_v6/tests site/tests
node site_v6/qa/check_site_pages.mjs
python3 scripts/update_manifest.py --check
```

`bash site_v6/scripts/copy_v6_pages.sh` rebuilds `repurposing_v6/atlas_v6/`, copies the explorer, the slide deck and the six CSV tables byte for byte into `site_v6/served/`, and rebuilds `index.html` and `CDG_progression.html` there.
`python3 -I site/publish.py` then copies that folder into `standalone_reports/`, which is what is served; `python3 -I site/publish.py --check` writes nothing and reports any difference.
[`ARCHIVES.md`](ARCHIVES.md) holds the rebuild commands of every archived version.
Also run `ruff check .`, `bash scripts/check_hygiene.sh`, and `bash tests/test_secret_patterns.sh`.

## Rules that protect the benchmarks and archives

[`AGENTS.md`](AGENTS.md) holds the full rules for people and coding agents, and [`ARCHIVES.md`](ARCHIVES.md) describes every archived version and the rules that keep it reproducible:

- In version 6, the 52 pre-benchmark inputs in `repurposing_v6/benchmark/PROTOCOL_FROZEN_V6.json` are hash-checked, and `repurposing_v6/benchmark/results/V6_SCORED_MARKER.json` prevents re-running the benchmark suite.
- In archived version 5, Block D was built once and scored once (`repurposing_v5/benchmark/results/BLOCK_D_SCORED_V5.json` makes a second run refuse, so it is never scored again), and files in `repurposing_v5/benchmark/PROTOCOL_FROZEN_V5.json` change only with an entry in `repurposing_v5/benchmark/POST_FREEZE_LOG_V5.md`.
- Blocks B, C and D are used, not blind, regression checks for version 6, and only modules explicitly named in `paths_v6.MAY_READ_USED_BLOCKS` (or `paths_v5.MAY_READ_BLOCK_C`) may read them.
- No citation is written without a checked record: every identifier shown in a public table comes from a verified source record.
- `python -I` ignores `PYTHONHASHSEED`, so every set iteration in an engine or builder is sorted deterministically and tested under two hash seeds.
- Work folders (`CDG_V6_WORK` and `CDG_V5_WORK`, under `~/.cache/`) stay outside the repository so every tracked file remains under 5 MB.

## Public review site

`vercel.json` serves `standalone_reports/` as a static site with no build step: `/` is `index.html` (latest version 6 only, with a gene finder), `/explorer`, `/drugs` and `/v6` open the version 6 explorer, `/deck` and `/deck-v6` open the version 6 slide deck, `/v5` opens the deprecated and archived version 5 explorer, `/v4` opens the archived version 4 explorer, and `/progression` opens the progression page (which links `/atlas` and `/deck-v3` from version 3).
Search engines are asked not to index the site (`X-Robots-Tag` in `vercel.json`, `standalone_reports/robots.txt`, and `noindex` meta tags).

## Terms of use

This work is for non-commercial research use only.
Code and documents in this repository are MIT licensed ([`LICENSE`](LICENSE)); built pages and tables are shared for non-commercial research use only because third-party resources require it, and they are never medical advice.
Tables derived from third-party databases keep the terms of those resources (see [`repurposing_v3/REFERENCES.md`](repurposing_v3/REFERENCES.md)).

## Conventions

[`AGENTS.md`](AGENTS.md) holds the editing rules for humans and coding agents.
`scripts/check_hygiene.sh` checks tracked files for machine paths, oversized files and forbidden patterns.
