# CDG drug repurposing program v4 (`repurposing_v4`)

This folder holds the v4 program: a second, separate attempt to rank approved human drugs and clean nutrients for the 198 congenital disorders of glycosylation (CDG) genes.
It sits next to `repurposing_v3/` so that every frozen protocol, hash and manifest of v3 stays as it was.
This work is for non-commercial research use only.
Every ranked drug or nutrient is a computational hypothesis for bench evaluation and never a clinical recommendation or medical advice.

## Read this first

- What changed from v3, and why: [`CHANGES_FROM_V3.md`](CHANGES_FROM_V3.md).
- How every part works, in plain English, with a glossary: [`METHODS.md`](METHODS.md).
- What is wrong, missing or limited: [`KNOWN_DEFECTS.md`](KNOWN_DEFECTS.md).
- What every column of the public tables means: [`TABLES.md`](TABLES.md).
- The explorer and the four latest tables built from this folder (`../standalone_reports/CDG_v4_drug_repurposing_explorer.html` and the four `cdg_*v4*.csv` tables next to it), and the separate progression page (`../standalone_reports/CDG_progression.html`), which `../site/build_site.py` builds from this folder's `atlas_v4/site_facts_v4.json`.

## The question

Which software ranks the true treatment of a genetic disease near the top of a list, when the disease was never shown to the software, and what does that software then suggest for the 198 CDG genes?
The test uses genetic diseases that are not CDG, because no set of true CDG treatments exists to test against.
A method counts as useful only when a test on diseases it has not seen says so.

## Result in plain English

The numbers below come from `benchmark/results/v4_confirmatory_scorecard.csv`, from `benchmark/results/layer_hit_rates_dev_and_B.csv` and from the CDG tables.
Each says what limits it.

1. **Block C was scored once, but it was not blind.**
   It holds 24 disease clusters and 44 true drug treatments, none of them CDG.
   Its labels were written at 17:10 UTC on 28 Nov 2026 (`benchmark/truth_v4/split_report_v4.json`), and the four engines were run afterwards (18:12, 18:12, 19:59 and 20:02 UTC, `run_summary.json` of each engine), as was the combined ranker (file time 20:53 UTC); the freeze is stamped 20:55 UTC.
   Comments in the frozen engine code name block C genes (`STAT1` and `STAT3`, "JAK1/2 --> STAT1/3").
   The files cannot show whether those edits used the labels; they show only that the authors could have.
   No engine score was computed against block C before the freeze.
   The zero-prior combined score (`D_v4_approved_genespec`, the combined score with its popularity and contraindication priors switched off) found 43 of the 44 treatments in its library.
   It placed the true drug in the top 10 of 4,355 approved drugs for 10 of those 43 pairs (23.3%; chance is 0.23%).
   It beat a "most popular drugs" table on the secondary endpoint (mean reciprocal rank, `p = 0.0002`) but not on the primary endpoint (mean percentile rank; difference -0.056, 95% interval -0.149 to +0.048).
   The registered gate therefore calls it "validated on the secondary endpoint", which is a partial pass.
2. **The pass on block C is carried by direct drug-target matching, which hardly fires on CDG genes.**
   All 10 top-10 hits are drugs that act on the protein of the disease gene or on the signalling partner it controls (for example amiloride and triamterene for the sodium channel genes `SCNN1B` and `SCNN1G`, alpelisib for `PIK3CA`, ruxolitinib for `STAT1`).
   The target-matching engine alone does as well (25.0% in the top 10), and it supplies 2 of the 142 mechanistic CDG leads.
   The metabolic engine supplies 135 of them and has no measurable skill on block C (gene-specific gain -0.002, `p = 0.72`), because block C holds no metabolic disease.
   For 27 of the 43 covered pairs (63%) the zero-prior score tied the true drug with more than 1,000 other drugs, which means it had no signal for that gene and drug.
3. **Block B is a regression check, not an unseen test.**
   v3 already scored block B once, and the v4 design was made after those results were known.
   On block B the stack that includes the popularity prior (`D_v4_approved_devonly`) put the true drug in the top 10 for 28 of 99 covered pairs (28.3%; chance is 0.23%) and passed the same secondary endpoint (`p < 0.0001`), again without beating popularity on the primary endpoint (difference -0.031, `p = 0.059`).
   No single ranker passed on both blocks: the stack with the popularity prior passed on block B and scored 0% in the top 10 on block C, and the zero-prior stack passed on block C and is only "partly validated" on block B.
4. **Safety separation holds on both blocks.**
   Drugs that are contraindicated for a disease rank lower than its true treatments (Mann-Whitney `p = 0.000705` on block C with 12 contraindicated pairs, `p = 9.2e-11` on block B with 48 pairs).
   These are small numbers of pairs, and the label "contraindicated" comes from curated sources, not from trials.
5. **Nutrients: safer than v3, not better.**
   The v4 nutrient stack (`N_v4_nutr_devonly`) separates contraindicated pairs on block B (`p = 0.000457` against `0.547` for v3 `N1`, 21 pairs), and its top-10 recall is 43.3% (39 of 90).
   Its verdict is still "not validated": it ties popularity on mean percentile rank (`p = 0.575`) and its gene-specific gain (+0.020) falls to +0.009 once the two most influential clusters are dropped.
   Block C contains no nutrient treatment, so the nutrient stack was not tested on unseen data at all.
6. **What the CDG tables hold.**
   Of the 198 CDG genes, 180 have at least one drug or nutrient lead, 166 have at least one approved-drug lead, and 66 have a mechanistic (Tier A or B) lead; v3 had a mechanistic drug lead for 10 genes.
   The 1,626 drug rows hold 142 mechanistic rows (1 Tier A, 141 Tier B) and 1,484 Tier C rows (91%).
   Tier C leads come from the paralog and transcript engine, which has no measurable skill on the two later tests (gene-shuffle `p = 0.098` on block C and `p = 0.99` on block B) and a gain of only +0.005 on development data, far below the 0.02 floor of the gate; 100 genes have nothing else.
   85 of the 142 mechanistic rows come from the M1 and M2 rules of the metabolic engine ("upstream inhibitor" and "branch shunt": they inhibit an enzyme next to the missing step).
   On the development and block B genes those rules hit a true treatment for 1.5% of the pairs they scored (15 of 997), against 17.6% (54 of 307) for the product and cofactor rules (42 rows).
   375 rows (23%) name a drug whose approval comes from the v3 library or the Drug Repurposing Hub and is not confirmed by a ChEMBL 35 record, and the column `approval_basis` says so.
   110 genes have a clean supplementable nutrient lead (218 rows, after removing non-supplementable endogenous intermediates, ammonia, and duplicate salt forms).
   Notable mechanistic hypotheses include clodronic acid for `PMM2` and `PGM1`, rabeprazole for `NGLY1`, N-acetyl-L-cysteine for `SLC26A2` (mouse and cell evidence only), lonafarnib for `DHDDS` and `NUS1`, eliglustat and miglustat for `A4GALT`, and nicotinamide or nicotinate for five NAD-dependent enzymes; questionable leads (such as lithium carbonate on seven GPI-anchor genes, perampanel on three trafficking genes, magnesium for `MAGT1` after a placebo-controlled trial found no benefit, and galactose and lactose for `GALE` and `GALM`, where the diet removes them) are flagged openly in the explorer's Key results tab and `KNOWN_DEFECTS.md`.
7. **What none of this shows.**
   A good score on other diseases does not show that a drug helps in CDG.
   Nothing has been tested at the bench or in patients.
   The treatment labels of the v4 test were written by hand by the authors from public sources and were not independently re-checked (see `KNOWN_DEFECTS.md`).

Where v3 and v4 numbers sit side by side, they are not like for like: the libraries differ (11,155 drugs in v3, 4,355 in v4) and so do the sets of covered pairs.
`CHANGES_FROM_V3.md` says what can and cannot be compared.

## Folder layout

- [`METHODS.md`](METHODS.md), [`CHANGES_FROM_V3.md`](CHANGES_FROM_V3.md), [`KNOWN_DEFECTS.md`](KNOWN_DEFECTS.md), [`TABLES.md`](TABLES.md): the documents.
- [`atlas_v4/`](atlas_v4/): the builder of the explorer and the tables (`build_atlas_v4.py`), the explorer template (`explorer_v4_template.html`), the checksum record (`ATLAS_V4_MANIFEST.json`), the facts for the progression page (`site_facts_v4.json`), the built explorer, and the four tables.
  Copies of the built explorer and all four tables are kept byte for byte in [`../standalone_reports/`](../standalone_reports/), and a test fails when they differ.
- [`benchmark/`](benchmark/): the freeze record written before block C was scored (`PROTOCOL_FROZEN_V4.json`), the one-shot runner (`freeze_and_score_sealed_C.py`), the scorer (`harness/score_v4.py`, a thin wrapper of the frozen v3 scorer), the hit rate of every engine rule on the development and block B labels (`harness/layer_hit_rates.py`, never reads block C), every scorer output and the scorecard (`results/`), the combined rankers and their fitted weights (`stack_v4/`) and the test labels (`truth_v4/`).
  Inside `stack_v4/`, the `*_devonly` folders are the rankers frozen before block C was scored, the `*_release` folders are refits on all non-CDG labels that were made after scoring and are used only for the CDG tables, and `N1_v4_devonly` and `N3_v4_devonly` are checks that the sign constraints of the new ranker remove a v3 defect.
- [`methods/`](methods/): one folder per engine (`metabolic_drug_v4/`, `target_chaperone_v4/`, `suppressor_drug_v4/`, `paralog_tx_v4/`), the nutrient inputs taken from v3 (`nutrients_v4/`), the allele and protein architecture of the 198 genes (`allele_strata_v4/`) and the hand-written biochemical rules (`curation_v4/biochemical_rules_v4.py`).
- [`shared/`](shared/): the hash of the sealed block (`SEALED_C_HASHES.txt`), the drug safety rules (`drug_safety_v4.py`), the library and graph builders and the frozen input tables and small offline caches (`library_v4/`).
- [`tests/`](tests/): the v4 tests (`test_v4_phase1.py` to `test_v4_phase4.py`).
- `MANIFEST.sha256`: the sha256 of every file of this folder, checked in CI.

## Frozen files: do not edit

The 31 files listed in [`benchmark/PROTOCOL_FROZEN_V4.json`](benchmark/PROTOCOL_FROZEN_V4.json) were hashed before block C was scored, and the sealed truth file named in [`shared/SEALED_C_HASHES.txt`](shared/SEALED_C_HASHES.txt) was hashed when it was written.
`tests/test_v4_phase4.py` checks all of them.
The freeze record covers the engines, the libraries, the scorer, the stack code and the dev-only stack outputs.
It does not cover the development and block B truth files, the release refits or the atlas builder.
`MANIFEST.sha256` covers every file, so any edit shows up there; after an allowed edit run `python3 scripts/update_manifest.py` from the repository root.

## Reproduce and test

From the repository root, using the hash-locked environment:

```sh
uv venv repurposing_v4/.venv --python 3.12
uv pip install --python repurposing_v4/.venv/bin/python --require-hashes -r repurposing_v4/requirements.lock.txt
repurposing_v4/.venv/bin/python -I -m pytest -q repurposing_v4/tests
repurposing_v4/.venv/bin/ruff check .
python3 scripts/update_manifest.py --check
```

To rebuild the explorer and the four tables, copy them to `standalone_reports/`, and rebuild the two pages of the site folder:

```sh
PYTHONHASHSEED=0 SOURCE_DATE_EPOCH=1795824000 repurposing_v4/.venv/bin/python -I repurposing_v4/atlas_v4/build_atlas_v4.py
cp repurposing_v4/atlas_v4/CDG_v4_drug_repurposing_explorer.html repurposing_v4/atlas_v4/cdg_*.csv standalone_reports/
python3 -I site/build_site.py
```

`SOURCE_DATE_EPOCH=1795824000` is 28 Nov 2026, the day v4 was built; the rebuild is byte-identical on repeat on the machine that built it.
The scorecard can be rewritten from the stored scorer outputs, without scoring anything, with `python -I repurposing_v4/benchmark/freeze_and_score_sealed_C.py --scorecard-only`.
Block C is scored once: the runner skips any block C result that already exists.
