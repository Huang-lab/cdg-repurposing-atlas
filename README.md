# cdg-repurposing-atlas

Treatment lists for the 198 genes behind congenital disorders of glycosylation (CDG): one list per gene and disease form, evidence first, a table of what was tried or must be avoided, and plain-English test results so that every reader can see how far to trust each lead.

- **Latest version:** version 5 (`repurposing_v5/`, released 1 Dec 2026).
  Version 4 (`repurposing_v4/`, 28 to 30 Nov 2026) and version 3 (`repurposing_v3/`) are archives that stay frozen and reproducible.
- **Use:** non-commercial research use only; every lead is a hypothesis for laboratory bench testing, never a recommendation or medical advice (see [Terms of use](#terms-of-use)).
- **Web explorer:** [`standalone_reports/index.html`](standalone_reports/index.html) is the landing page served by `vercel.json`, pointing straight to the latest explorer ([`standalone_reports/CDG_v5_treatment_hypothesis_explorer.html`](standalone_reports/CDG_v5_treatment_hypothesis_explorer.html)).
- **Progression & earlier versions:** [`standalone_reports/CDG_progression.html`](standalone_reports/CDG_progression.html) (`/progression`) records how the project evolved, what the check of version 4 found, what version 5 changed, the one blind test, every correction, and where to open the archived versions 4 and 3.
- **Contact:** Huang Lab ([github.com/Huang-lab](https://github.com/Huang-lab)); please open an issue for anything wrong or unclear.
- **Data:** tables built from public databases and from the published literature; no participant-level data.

## Key results in plain English (version 5)

Because no large set of proven CDG treatments exists, the rules that predict leads were tested on other genetic diseases whose treatments are known.
The numbers below are counted from the public tables in [`repurposing_v5/atlas_v5/`](repurposing_v5/atlas_v5/) and from the committed results of the tests in [`repurposing_v5/benchmark/results/`](repurposing_v5/benchmark/results/); the landing page builds its figures from the same files.
Every number says what limits it, and [`repurposing_v5/KNOWN_DEFECTS.md`](repurposing_v5/KNOWN_DEFECTS.md) lists the limits that remain.

1. **What the lists are:** there is one list per gene and disease form (209 forms of 198 genes), in an order that puts evidence first.
   Group 1 holds what was used in patients with the condition, aimed at its cause, with benefit reported: 44 rows for 29 genes.
   Group 2 holds what worked in a laboratory model of the condition: 97 rows for 61 genes.
   Group 3 holds predictions by a rule that has a past record above a bar, and the supply of a sugar to a nucleotide-sugar transporter: 15 rows for 8 genes.
   A separate block holds treatments aimed at a symptom, reported in genotyped patients: 88 rows for 44 genes.
   A separate table lists what was tried and did not help, what may harm, what must be restricted and the pairs on which the sources disagree: 39 pairs for 27 genes.
   For 103 of the 198 genes the lists have no row at all, which says that nothing meeting the rules is on record in these tables and not that nothing exists.
2. **The blind test did not pass:** block D holds metabolic diseases that the methods had never seen, was built once after everything was frozen, and was scored once.
   The primary model covered 21 known drug treatments in 12 groups of related diseases (a low-power test) and 16 known nutrient treatments in 6 groups (too few to judge).
   On the drug track the true treatments sat on average 0.43 of the way down the list (0.5 is chance), and 1 of the 21 was in the top 10.
   The registered test was not passed on either track, and the model did not beat a table of well-known drugs and nutrients.
   The ranker is therefore not shown to find treatments on diseases that it has not seen, and the strength of version 5 is its evidence layer.
3. **Block C is a used, not blind, regression check:** its answer list was written before the version 4 methods were finished, so it is not blind.
   The primary model put 9 of 44 known drug treatments in the top 10 and did better than the table of well-known drugs on the secondary measure.
   This shows that the model still does what it did before, not that it works on new diseases.
4. **The test on the CDG literature confirmed no family of rules:** it is a description and never a blind test.
   It asked whether the leads of a family of rules have more support in the graded literature on CDG genes than the same items have on other CDG genes, and the test has almost nothing to compare.
   Of the 22 items of the treatments that the project curated as positive, the ranker would have listed 10 as leads and the display rule would show 3 of them, and 2 of those 3 come from donor loading, a layer that was written from the same successes.
   None of the 3 is a predicted row in the final lists, because each has a treatment in patients in group 1.
   The search of the literature found no record for 8 of the 198 genes, so the lists of those genes can only hold predictions.
5. **What version 5 changed:** the check of version 4 on 30 Nov 2026 found known treatments below others, sources that had not been checked (5 of the 7 PubMed identifiers shown for hand-written leads pointed to other papers), most drug rows from a method without skill and no place for what failed.
   Version 5 puts evidence first, checks every cited record by script, drops the method without skill, scores a lead by the past record of its rule, and adds the tried-or-avoid table and a safety grade on every row.
   All 12 treatments that the project curated are in group 1 or group 2, and 345 of the 346 cited records pass the automatic check (that check does not show that a record says what a row claims).
6. **What the lists do not do:** nothing here was tested at the bench, no glycosylation biochemist has reviewed the lists, and the evidence levels come from titles and abstracts read by model graders under a fixed rubric.
   Every lead is a hypothesis for the bench, and no dose, route or schedule is given or implied.

## Start here

| If you want to | Open |
| --- | --- |
| Look up a CDG gene | [`standalone_reports/index.html`](standalone_reports/index.html) or [`standalone_reports/CDG_v5_treatment_hypothesis_explorer.html`](standalone_reports/CDG_v5_treatment_hypothesis_explorer.html) |
| Read how the lists are made and tested, in plain English | [`repurposing_v5/METHODS.md`](repurposing_v5/METHODS.md) |
| See what changed from version 4 and what that did to the results | [`repurposing_v5/CHANGES_FROM_V4.md`](repurposing_v5/CHANGES_FROM_V4.md) or the progression page [`standalone_reports/CDG_progression.html`](standalone_reports/CDG_progression.html) |
| Look up what every CSV column means | [`repurposing_v5/TABLES.md`](repurposing_v5/TABLES.md) |
| Check every known defect and limit | [`repurposing_v5/KNOWN_DEFECTS.md`](repurposing_v5/KNOWN_DEFECTS.md) |
| Verify the blind test and the side analyses | [`repurposing_v5/benchmark/results/`](repurposing_v5/benchmark/results/) and [`repurposing_v5/benchmark/results/SIDE_ANALYSES_V5.md`](repurposing_v5/benchmark/results/SIDE_ANALYSES_V5.md) |
| Read every decision that was fixed before a result existed | [`repurposing_v5/benchmark/PROTOCOL_V5.md`](repurposing_v5/benchmark/PROTOCOL_V5.md) and [`repurposing_v5/benchmark/POST_FREEZE_LOG_V5.md`](repurposing_v5/benchmark/POST_FREEZE_LOG_V5.md) |
| Download the latest CSV tables | the five `cdg_*v5*.csv` files in [`standalone_reports/`](standalone_reports/) |
| Open the archived version 4 | [`standalone_reports/CDG_v4_drug_repurposing_explorer.html`](standalone_reports/CDG_v4_drug_repurposing_explorer.html) (`/v4`), [`repurposing_v4/README.md`](repurposing_v4/README.md) and [`repurposing_v4/KNOWN_DEFECTS.md`](repurposing_v4/KNOWN_DEFECTS.md) |
| Open the archived version 3 | the archive section of [`standalone_reports/CDG_progression.html`](standalone_reports/CDG_progression.html) and [`repurposing_v3/README.md`](repurposing_v3/README.md) |

## Layout

```
standalone_reports/   what is served: landing page, v5 explorer and tables, progression page, archived v4 explorer and tables, archived v3 pages
site/                 builder, templates, tests and browser check of the pages that belong to no single version (landing page and progression page)
repurposing_v5/       latest package: tables, explorer builder, evidence layer, engines, safety layer, frozen protocol and the one-shot blind test
repurposing_v4/       archived package: approved-drug and clean-nutrient engines, frozen protocol, scorecard, explorer builder
repurposing_v3/       archived earlier package kept intact so all frozen hashes, shared inputs, and v3 verdicts remain reproducible
scripts/, tests/      hygiene checks, the one command that copies the pages of version 5, secret-pattern tests, and manifest verification tool
```

Earlier stages before version 3 are kept on the authors' disk outside git; nothing here depends on them.

## Rebuild and verify

For the latest package (v5), from the repository root with its hash-locked environment:

```sh
uv venv repurposing_v5/.venv --python 3.12
uv pip install --python repurposing_v5/.venv/bin/python --require-hashes -r repurposing_v5/requirements.lock.txt
SOURCE_DATE_EPOCH=1796083200 repurposing_v5/.venv/bin/python -I repurposing_v5/atlas_v5/build_atlas_v5.py
bash scripts/copy_v5_pages.sh
repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
python3 scripts/update_manifest.py --check
```

`bash scripts/copy_v5_pages.sh` writes the facts of the site, the explorer with a byte-exact copy of its five tables, and the landing page and the progression page into `standalone_reports/`.
The pages are also checked in Chrome: `node repurposing_v5/atlas_v5/qa/check_pages_v5.mjs --page standalone_reports/CDG_v5_treatment_hypothesis_explorer.html --no-sweep --no-variants` and `node site/qa/check_site_pages.mjs`.
The archived packages keep their own commands (`repurposing_v4/README.md` and `repurposing_v3/README.md`), and the tests of what is served run with `repurposing_v4/.venv/bin/python -I -m pytest -q repurposing_v4/tests site/tests`.
Also run `ruff check .`, `bash scripts/check_hygiene.sh`, and `bash tests/test_secret_patterns.sh`.

## Rules of version 5

[`AGENTS.md`](AGENTS.md) has the full rules for people and coding agents; these are the ones that protect the results.

- Block D is built once and scored once, and it is never scored again: the marker `repurposing_v5/benchmark/results/BLOCK_D_SCORED_V5.json` makes a second run refuse.
- Block C is a used, not blind, regression check, and no module that the protocol does not name may read block C or block D.
- No citation is written without a checked record: every identifier that a table shows comes from a record that a script checked.
- `python -I` ignores `PYTHONHASHSEED`, so the order of every set is fixed by sorting; the tests run the builders under two seeds.
- The work folder `CDG_V5_WORK` (default `~/.cache/cdg_v5_work`) stays outside the repository.
- A file that `repurposing_v5/benchmark/PROTOCOL_FROZEN_V5.json` names changes only with an entry in `repurposing_v5/benchmark/POST_FREEZE_LOG_V5.md`.

## Public review site

`vercel.json` serves `standalone_reports/` as a static site with no build step: `/` is `index.html` (latest version only, with a gene finder), `/explorer`, `/drugs` and `/v5` open the explorer of version 5, `/v4` opens the archived explorer of version 4, and `/progression` opens the separate progression page (which links the archived `/atlas` and `/deck` pages from version 3).
To deploy, import this repository in Vercel with the framework preset "Other".
Search engines are asked not to index the site (`X-Robots-Tag` in `vercel.json`, `standalone_reports/robots.txt`, and `noindex` meta tags) until the lab decides to publish widely.

## Terms of use

This work is for non-commercial research use only.
Code and documents in this repository are MIT licensed ([`LICENSE`](LICENSE)); built pages and tables are shared for non-commercial research use only because third-party resources require it, and they are never medical advice.
Tables derived from third-party databases keep the terms of those resources (see [`repurposing_v3/REFERENCES.md`](repurposing_v3/REFERENCES.md) for source licenses and versions).

## Known gaps

- No glycosylation biochemist has reviewed the lists.
- The blind test is small (21 known drug treatments and 16 known nutrient treatments were covered) and the primary model did not pass it ([`repurposing_v5/KNOWN_DEFECTS.md`](repurposing_v5/KNOWN_DEFECTS.md)).
- Block C was not blind and is a regression check, and the test labels that version 4 added (all of block C among them) were written by hand from public sources and have not been independently re-checked.
- The evidence levels come from titles, abstracts and trial records read by model graders, and full texts were not read; an automatic check shows that a cited record exists and names the gene or its disorder, not that it says what a row claims.
- Nothing in this repository has been tested at the bench, in cells or in patients.
- The limits of the archived versions stay in their own lists ([`repurposing_v4/KNOWN_DEFECTS.md`](repurposing_v4/KNOWN_DEFECTS.md), [`repurposing_v3/KNOWN_DEFECTS.md`](repurposing_v3/KNOWN_DEFECTS.md)), among them five frozen version 3 configs (`repurposing_v3/benchmark/stack_v2/config_*.json`) and one frozen script that still hold a historical build-machine scratch path because their hashes are frozen.

## Conventions

[`AGENTS.md`](AGENTS.md) holds the editing rules for humans and coding agents.
`scripts/check_hygiene.sh` runs in CI; run `scripts/scan_history.sh --full` before making the repository public.
