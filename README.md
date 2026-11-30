# cdg-repurposing-atlas

Approved human drugs and clean supplementable nutrients ranked by computer methods for 198 congenital disorders of glycosylation (CDG) genes, paired with plain-English test results on other genetic diseases so every reader can see how far to trust each lead.

- **Latest version:** version 4 (`repurposing_v4/`, built 28 Nov 2026; audited and cleaned 28 to 29 Nov 2026).
- **Use:** non-commercial research use only; every lead is a computational hypothesis for laboratory bench testing, never a recommendation or medical advice (see [Terms of use](#terms-of-use)).
- **Web explorer:** [`standalone_reports/index.html`](standalone_reports/index.html) is the landing page served by `vercel.json`, pointing straight to the latest explorer ([`standalone_reports/CDG_v4_drug_repurposing_explorer.html`](standalone_reports/CDG_v4_drug_repurposing_explorer.html)).
- **Progression & earlier versions:** [`standalone_reports/CDG_progression.html`](standalone_reports/CDG_progression.html) (`/progression`) and [`repurposing_v4/CHANGES_FROM_V3.md`](repurposing_v4/CHANGES_FROM_V3.md) document how the project evolved, what changed from version 3 to version 4, every audit correction, and where to open the archived earlier version.
- **Contact:** Huang Lab ([github.com/Huang-lab](https://github.com/Huang-lab)); please open an issue for anything wrong or unclear.
- **Data:** frozen scorer outputs and tables built from public databases; no participant-level data.

## Key results in plain English (version 4)

Because no large set of proven CDG treatments exists to test against, the methods were evaluated on other genetic diseases whose treatments are known.
All numbers come from [`repurposing_v4/benchmark/results/v4_confirmatory_scorecard.csv`](repurposing_v4/benchmark/results/v4_confirmatory_scorecard.csv), [`repurposing_v4/benchmark/results/layer_hit_rates_dev_and_B.csv`](repurposing_v4/benchmark/results/layer_hit_rates_dev_and_B.csv), and the rebuilt CDG tables in [`standalone_reports/`](standalone_reports/).

1. **What was ranked:** 4,355 items taken as approved human drugs (from 4,375 library rows) and 1,045 clean supplementable nutrients, scored by four drug methods (metabolic network, target and chaperone match, pathway suppressor, and paralog and transcript change) plus a sign-constrained combined ranker that cannot learn inverted harm penalties.
2. **One-shot test on Block C (partial pass, not blind):** Block C holds 24 non-CDG disease clusters and 44 known drug treatments.
   It was scored once after freezing 31 model and library files, but it was not blind because its answer list was written before the methods finished and comments in the frozen code name Block C genes (`STAT1`, `STAT3`, `KCNH2`).
   Without the fame boost, the combined drug score (`D_v4_approved_genespec`) placed the true drug in the top 10 of 4,355 candidates for 10 of 43 covered pairs (23.3%, about 100 times the 0.23% chance rate; 95% range 7.3% to 41.7%).
   It passed the secondary endpoint (mean reciprocal rank against a table of famous drugs, `p = 0.0002`) but did not beat that table on average position (mean percentile rank difference -0.056, 95% range -0.149 to +0.048).
   All 10 top-10 hits act directly on the disease gene's own protein or immediate partner (for example amiloride and triamterene for `SCNN1B` and `SCNN1G`, ezogabine for `KCNQ2`, alpelisib for `PIK3CA`, leniolisib for `PIK3CD` and `PIK3R1`, ruxolitinib for `STAT1`, everolimus for `TSC1`), while 27 of 43 pairs (63%) had no signal (tied with more than 1,000 drugs).
3. **Regression check on Block B (no single ranker passes both blocks):** Block B (51 clusters, 99 covered drug pairs, 90 covered nutrient pairs) had already been used in version 3, so it is a regression check rather than an unseen test.
   With the fame boost switched on, the combined drug stack (`D_v4_approved_devonly`) placed 28 of 99 true drugs in the top 10 (28.3%; chance 0.23%) and passed the same secondary endpoint (`p < 0.0001`), yet scored 0% in the top 10 on Block C.
   Because the gene-specific score (without the fame boost) performed better on Block C, it orders the CDG tables.
4. **Safety separation holds on both blocks:** Drugs known to harm patients with a disease ranked lower than its true treatments on Block C (`p = 0.000705`, 12 harmful pairs) and on Block B (`p = 9.2e-11` for drugs across 48 pairs; `p = 0.000457` for nutrients across 21 pairs).
   These are small sets of curated harmful pairs and do not prove clinical safety.
5. **Direct targets versus metabolic CDG leads:** The direct-target engine carries the Block C pass (25.0% in top 10 alone) yet fires on only 2 of the 198 CDG genes (`CAD` and `GALE`).
   Meanwhile, 135 of the 142 stronger (Tier A or B) CDG drug rows come from the metabolic engine, which Block C could not test because Block C holds no metabolic diseases.
   Inside the metabolic engine, 85 of those rows come from upstream-inhibitor or branch-shunt rules (M1 and M2) whose descriptive hit rate on development and Block B genetic diseases was 1.5% (15 of 997 scored pairs), compared with 17.6% (54 of 307) for product and cofactor rules (M3) and 46.2% (12 of 26) for direct-target matching (T1a).
6. **What the latest CDG-198 tables hold:** Across all 198 CDG genes, 180 have at least one drug or nutrient lead and 18 have none (`C18orf32` was absent from the frozen gene table and never scored).
   Track A holds 1,626 approved-drug rows across 166 genes: 142 stronger mechanistic rows (1 Tier A, 141 Tier B) across 66 genes, and 1,484 exploratory Tier C rows (91%) across 100 genes with no stronger drug lead.
   Tier C leads come from the paralog and transcript engine, which showed no measurable skill on either Block B (`p = 0.99`) or Block C (`p = 0.098`).
   In the CDG drug table, 641 unsuitable library entries are excluded (oncology, immunosuppressants, withdrawn drugs, veterinary drugs, pesticides, laboratory reagents, topical antiseptics and insecticides, and unapproved skeleton-only isomers) and 73 self-sabotaging or biochemically wrong rows are quarantined.
   Of the 1,626 drug rows, 1,251 are confirmed by ChEMBL 35 (`max_phase = 4`) and 375 (23%) rely on older catalogs; 319 carry an FDA boxed warning flag.
   Track B holds 218 clean supplementable nutrient rows across 110 genes (after removing non-supplementable endogenous intermediates, ammonia, and duplicate salt forms).
   The nutrient stack reached 43.3% top-10 recall on Block B (39 of 90) with safety separation (`p = 0.000457`) but is marked not validated because its gene-specific gain (+0.020) falls to +0.009 when two disease clusters are dropped and Block C contains no nutrient treatments.
7. **Notable hypotheses and open limits:** Notable mechanistic hypotheses include clodronic acid for `PMM2` and `PGM1` (PMM1 inhibition), rabeprazole and proton-pump inhibitors for `NGLY1` (ENGASE inhibition), N-acetyl-L-cysteine for `SLC26A2` (intracellular sulfate donor; mouse and cell evidence only), lonafarnib for `DHDDS` and `NUS1` (farnesyl-PP branch shunt), eliglustat/miglustat/migalastat for `A4GALT`, and nicotinamide/nicotinate for five NAD-dependent enzymes, alongside classic nutrient bypasses (`MPI` mannose, `PGM1`/`SLC35A2` galactose, `CAD` uridine, `SLC39A8`/`TMEM165` manganese, `SLC35C1` fucose).
   Questionable leads remain and are flagged openly (lithium carbonate for seven GPI-anchor genes, perampanel and topiramate for three trafficking genes, eliglustat outside glycosphingolipid genes, carglumic acid for `CAD`, metformin for `ALDOB`, `GFPT1`, and `MPI`; also magnesium for `MAGT1`, because a placebo-controlled trial found no benefit, galactose and lactose for `GALE` and `GALM`, where the diet removes them, and N-acetyl-L-cysteine for `PAPSS2`, for which no study is cited).
   Nothing has been tested prospectively in CDG cells or patients, and no glycosylation biochemist has yet reviewed the tables.

## Start here

| If you want to | Open |
| --- | --- |
| Look up a CDG gene | [`standalone_reports/index.html`](standalone_reports/index.html) or [`standalone_reports/CDG_v4_drug_repurposing_explorer.html`](standalone_reports/CDG_v4_drug_repurposing_explorer.html) |
| Read all key results in plain English | the Key results tab of [`standalone_reports/CDG_v4_drug_repurposing_explorer.html`](standalone_reports/CDG_v4_drug_repurposing_explorer.html) or [`repurposing_v4/README.md`](repurposing_v4/README.md) |
| See project progression, v3 comparisons, and audit fixes | the separate progression page [`standalone_reports/CDG_progression.html`](standalone_reports/CDG_progression.html) or [`repurposing_v4/CHANGES_FROM_V3.md`](repurposing_v4/CHANGES_FROM_V3.md) |
| Understand how every method works | [`repurposing_v4/METHODS.md`](repurposing_v4/METHODS.md) (plain English, with a glossary) |
| Look up what every CSV column means | [`repurposing_v4/TABLES.md`](repurposing_v4/TABLES.md) |
| Check every known defect and limit | [`repurposing_v4/KNOWN_DEFECTS.md`](repurposing_v4/KNOWN_DEFECTS.md) |
| Verify any benchmark number or verdict | [`repurposing_v4/benchmark/results/v4_confirmatory_scorecard.csv`](repurposing_v4/benchmark/results/v4_confirmatory_scorecard.csv) |
| Download the latest CSV tables | the four `cdg_*v4*.csv` files in [`standalone_reports/`](standalone_reports/) |

## Layout

```
standalone_reports/   what is served: landing page, v4 explorer, progression page, latest CSV tables, and archived v3 pages
site/                 builder and tests of the pages that belong to no single version (landing page and progression page)
repurposing_v4/       latest package: approved-drug and clean-nutrient engines, frozen protocol, scorecard, explorer builder
repurposing_v3/       archived earlier package kept intact so all frozen hashes, shared inputs, and v3 verdicts remain reproducible
scripts/, tests/      hygiene checks, secret-pattern tests, and manifest verification tool
```

Earlier stages before version 3 are kept on the authors' disk outside git; nothing here depends on them.

## Rebuild and verify

For the latest package (v4), from the repository root with its hash-locked environment:

```sh
uv venv repurposing_v4/.venv --python 3.12
uv pip install --python repurposing_v4/.venv/bin/python --require-hashes -r repurposing_v4/requirements.lock.txt
PYTHONHASHSEED=0 SOURCE_DATE_EPOCH=1795824000 repurposing_v4/.venv/bin/python -I repurposing_v4/atlas_v4/build_atlas_v4.py
cp repurposing_v4/atlas_v4/CDG_v4_drug_repurposing_explorer.html repurposing_v4/atlas_v4/cdg_*.csv standalone_reports/
python3 -I site/build_site.py
repurposing_v4/.venv/bin/python -I -m pytest -q repurposing_v4/tests site/tests
python3 scripts/update_manifest.py --check
```

The rebuild is byte-identical on repeat on the machine that built it.
Version 3 reproduction and verification commands remain in [`repurposing_v3/README.md`](repurposing_v3/README.md).
Also run `ruff check .`, `bash scripts/check_hygiene.sh`, and `bash tests/test_secret_patterns.sh`.

## Public review site

`vercel.json` serves `standalone_reports/` as a static site with no build step: `/` is `index.html` (latest version only, with a gene finder), `/explorer` and `/drugs` point to the latest explorer, and `/progression` points to the separate progression page (which links the archived `/atlas` and `/deck` pages from version 3).
To deploy, import this repository in Vercel with the framework preset "Other".
Search engines are asked not to index the site (`X-Robots-Tag` in `vercel.json`, `standalone_reports/robots.txt`, and `noindex` meta tags) until the lab decides to publish widely.

## Terms of use

This work is for non-commercial research use only.
Code and documents in this repository are MIT licensed ([`LICENSE`](LICENSE)); built pages and tables are shared for non-commercial research use only because third-party resources require it, and they are never medical advice.
Tables derived from third-party databases keep the terms of those resources (see [`repurposing_v3/REFERENCES.md`](repurposing_v3/REFERENCES.md) for source licenses and versions).

## Known gaps

- No glycosylation biochemist has reviewed the drug leads, nutrient leads, or suggested lab assays yet.
- The new v4 test labels (including all of Block C) were written by hand from public sources and have not been independently re-checked ([`repurposing_v4/KNOWN_DEFECTS.md`](repurposing_v4/KNOWN_DEFECTS.md)).
- Block C was not blind and contains no metabolic diseases or nutrient treatments, leaving the metabolic drug engine and nutrient stack without an unseen test.
- The sources of the hand-written CDG leads were not checked in the first release: five of the seven PubMed identifiers were wrong and were replaced on 30 Nov 2026, and two of the four distinct identifiers in the hand-written development labels are still wrong ([`repurposing_v4/KNOWN_DEFECTS.md`](repurposing_v4/KNOWN_DEFECTS.md)).
- Nothing in this repository has been tested prospectively in CDG cells or patients.
- Five frozen version 3 configs (`repurposing_v3/benchmark/stack_v2/config_*.json`) and one frozen script still hold a historical build-machine scratch path because their hashes are frozen.

## Conventions

[`AGENTS.md`](AGENTS.md) holds the editing rules for humans and coding agents.
`scripts/check_hygiene.sh` runs in CI; run `scripts/scan_history.sh --full` before making the repository public.
