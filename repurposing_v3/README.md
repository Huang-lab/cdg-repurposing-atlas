# CDG repurposing program v3 (20 Nov 2026)

This folder holds the validated-methods program that followed the alternative-methods program (`repurposing_v2`, deleted on 20 Nov 2026; the authors' archive keeps a record of it).
The question changed from "which software proposes hits" to "which software has been shown, on data it never saw, to find true treatments".
Every method was therefore scored once, per frozen protocol, on a sealed external test built from treatable disorders that are not CDG.
Every hit is a hypothesis, never a recommendation.

## Result in one paragraph

One ranker passes the sealed test in part.
It ranks 1,572 nutrients, cofactors and metals for a gene from public annotation (UniProt cofactors, Rhea reactions and products, transported substrates, Km-shifting variants, reaction adjacency) plus two base-rate priors.
On sealed block B it puts the true treatment in the top 10 for 36% of covered pairs (popularity table 19%, chance 0.6%), and its gene-specific gain survives dropping any one disorder cluster and the two most influential ones.
It fails the safety criterion: contraindicated pairs do not rank lower than treatments.
No flux, target, graph, docking or proteomic method was validated, and no drug-side ranker passes, so drug hits stay literature-based.
The top CDG results of those methods are still listed, each with its test numbers, in the Other methods tab of the atlas (`METHODS.md` section 10); they are menus and hypotheses, not findings.
How much to trust the top hits of each method, ours and the ones in its own paper, and which compound of a gene to weigh first, is in the Confidence tab of the atlas (`METHODS.md` section 12).
For CDG genes the ranker mostly repeats generic nutrients; 151 of 198 genes have at least one gene-specific lead (59 a mechanistic one), and the clearest are manganese for manganese-dependent glycosyltransferases and a few product or transport leads.

## Start here

| If you want to | Open |
| --- | --- |
| See the results | the atlas [`../standalone_reports/CDG_treatment_hypothesis_atlas.html`](../standalone_reports/CDG_treatment_hypothesis_atlas.html) and the deck [`../standalone_reports/CDG_results_review.html`](../standalone_reports/CDG_results_review.html) in a browser |
| Know how much to trust a top hit, or which compound of a gene to weigh first | the atlas tab Confidence and the "Which compound to weigh first" card of every gene page (`METHODS.md` section 12) |
| Know how each method works | [`METHODS.md`](METHODS.md) |
| Find the source of a method, a database or a paper, with its version | [`REFERENCES.md`](REFERENCES.md), the atlas tab Sources, or [`../standalone_reports/cdg_sources.csv`](../standalone_reports/cdg_sources.csv) |
| Check a number or a verdict | the scorer output of every method in [`benchmark/results/`](benchmark/results/) |
| Rebuild the atlas and the deck | [Reproduce](#reproduce) |
| See what is wrong or limited | [`KNOWN_DEFECTS.md`](KNOWN_DEFECTS.md) |

## Folder layout
The folders of this package, in the order that a reader needs them.

- [`benchmark/`](benchmark/): the sealed test: spec, harness, amendment record, frozen rankers, results on blocks A and B, ablations, release tables, sealed truth for audit, coordinator tools.
- [`shared/`](shared/): spec, common briefs, frozen libraries, development truth, the earlier 33-row CDG truth.
- [`truth_v2/`](truth_v2/): the builder of the external truth, its quality check and rules.
- [`methods/`](methods/): one folder per method with protocol, frozen hashes, results and tests.
- [`litcheck/`](litcheck/): briefs, retrieval, grades and results of the blinded literature check.
- [`validation_package/`](validation_package/) and [`reviews/slc35a2_review/`](reviews/slc35a2_review/): only the input tables that the atlas builder reads (the earlier shortlist with its prior-art grades, the source list of the bench-validation plan and the SLC35A2 review ledger).
  The plans, drafts, paper texts and scripts of those two folders were removed on 22 Nov 2026 because nothing reproduces from them; they are in the git history.
- [`atlas/`](atlas/): the builder of the atlas and the deck: code, pinned environment, inputs (compact copies of the first-program tables in `inputs/other_methods/`, the source tables in `inputs/sources/`, the published benchmarks in `inputs/benchmarks/`), route-quality checks, tests, deck sources, and the standalone HTML files and tables in `dist/`.
- [`METHODS.md`](METHODS.md) (how every method works), [`REFERENCES.md`](REFERENCES.md) (sources) and [`KNOWN_DEFECTS.md`](KNOWN_DEFECTS.md) (incidents and limits).
- Next to this folder: [`../standalone_reports/`](../standalone_reports/) holds the two HTML files and the tables for reading.
- The earlier stages of the work are kept in an archive on the authors' disk and are not part of this repository.
  Where a document names a file of that archive (a provenance note, a default path of a refresh script), the file is not here, and nothing in this folder needs it.

## Verdicts

Verdict labels follow `shared/SPEC_BENCHMARK_V2.md` sections 6 and 10 (gates G1 to G5 with three amendments written after block A and before block B, and Amendment 2 written before block B was opened).

| Method or ranker | Sealed block A | Sealed block B |
| --- | --- | --- |
| Cofactor and annotation sweep (`methods/cofactors_v2`) | partly validated (gain +0.17 over a gene-shuffle null) | inside the ranker |
| Nutrient ranker N1: sweep, priors, adjacency (`benchmark/stack_v2/N1_nutr_primary`) | partly validated (top-10 recall 0.43) | partly validated (top-10 recall 0.36, top-25 0.52, MRR 0.195 against 0.074 for popularity) |
| N2: N1 trained on dev plus A | not scored | partly validated |
| N3: N1 plus the metabolic model | not scored | partly validated, adds nothing |
| Metabolic bypass model on the extended Human-GEM (`methods/metabolic_v2`) | not validated (gain +0.015, +0.000 without two clusters) | not scored alone |
| Accumulation and substrate reduction (`methods/accumulation_v2`) | not validated on dev; no scored gene in block A | inside drug rankers |
| Drug target matcher (`methods/targets_v2`) | not validated | drug ranker D1 not validated |
| MATRIX scores (`methods/matrix_v2`) | not validated, possible train-test leakage | drug ranker D2 not validated (gene-specific gain +0.006) |
| PMM2 chaperone docking (`methods/pmm2_chaperone`) | not validated: benchmark too small, docking incomplete | not scored |
| GLM101 proteome (`methods/glm101_pass3`) | only the treated against untreated split is reconstructable; no validated protein-level rescue signal | not scored |

"Partly validated" means that skill, both baselines and enrichment pass and the safety criterion does not.
The full scorer output of every row is in `benchmark/results/`.

## How the test was built

- External truth: 1,276 labelled pairs (639 positive, 288 contraindicated; 96 positives and 85 contraindicated pairs belong to mitochondrial-genome genes and are excluded from the split) from GeneReviews treatment sections (NCBI LitArch FTP), Treatable-ID 2021 Table 3 and ChEMBL indications for non-CDG genes; a 192-row quality check agreed on 189 rows (`truth_v2/SELF_QA.md`).
- Split: genes sharing a disorder form one cluster, and a cluster is never split; 136 clusters, 218 genes; dev 43 clusters and 224 positives, sealed A 42 clusters and 162, sealed B 51 clusters and 157; 181 mitochondrial-genome rows and every CDG gene are excluded (`benchmark/sealed_truth_for_audit/split_report.json`).
- Libraries frozen before any label was collected: 1,613 nutrient and cofactor items (1,572 after merging stereo and salt forms) and 11,155 drugs; gene universe of 3,395 genes (`shared/library_v2/LIBRARY_FROZEN.json`).
- Sealed file hashes were written before the first method was scored (`shared/SEALED_HASHES.txt`); each method has a `PROTOCOL_FROZEN.json` with code, config and output hashes, verified with `benchmark/harness/verify_freeze.py` (27 to 63 hashes per method, no mismatch; a few hashed items live outside the method folder, such as shared lock files, and the checker lists them as not located).
- Metrics: within-gene mid-rank percentile, top-k recall with pessimistic ties, a gene-shuffle null, cluster bootstrap, a popularity baseline that leaves the evaluated disorder cluster out, a reaction-adjacency baseline, mean reciprocal rank, and a Mann-Whitney check on contraindicated pairs (`benchmark/harness/score.py`, 15 tests).
- Block B was opened once, for five pre-registered rankers frozen in `benchmark/B_FREEZE.json` (15:20:57 UTC, 20 Nov 2026), after Amendment 2 had been hashed into `benchmark/AMENDMENT1_RECORD.txt`.

## The CDG hit tables

- `benchmark/release/cdg_nutrient_hits_v3.csv`: 2,269 rows over 198 CDG genes: the top 10 of the release ranker, the top 5 gene-specific items per gene, and every flux-model bypass lead (10 genes), the last flagged as not validated on the sealed test.
  The release ranker has the features of N1 and was refit on every labelled block (dev, A, B and the 33-row CDG truth); it is not itself scored on any block, and its evidence is the block B verdict of N1.
- Column `evidence_class` separates "generic prior only" (the base-rate list of treatable metabolic disorders), "weak prior", "specific, mechanistic" (UniProt cofactor, reaction product, pathway end product, transported substrate, Km-shifting variant), "specific, annotation tier only", "specific, reaction adjacency", "specific, bypass model", and pairs that are already in the 33-row CDG truth; reaction participants that are not supplements (H+, H2O, O2, CO2, HCO3-) are kept out of the specific lists.
- Pairs already in the 33-row CDG truth are in-sample for the release ranker; do not read their ranks as evidence.
- `benchmark/cdg33_check/` is a descriptive check on the 33-row CDG truth with rankers trained on dev only (the methods themselves were built on these rows, so it is not a test).
  The four transporter-type nutrient rows are found at ranks 1 to 13 of 1,572 (TMEM165 and SLC39A8 with manganese, SLC35C1 with fucose, SLC35A2 with galactose); the enzyme-bypass rows (MPI mannose, PGM1 galactose, GFUS fucose, CAD uridine) are invisible to the annotation sweep and are found only by the flux model.
  Adding the flux model to a ranker trained on dev only moves those four rows to the bottom, because its features are sparse and the weight learned on non-CDG genes is slightly negative; the block B ranker N3 had a positive weight only because the 33 CDG rows were in its training set.
- `benchmark/coordinator_tools/shortlist_ranks.csv` places the 24 nutrient pairs of the earlier 45-pair shortlist in the new ranking.
  Sialic acid, glucosamine and nucleoside precursors are missing from the nutrient library, so some leads (for example GFPT1 and GNPNAT1 with sialic acid) cannot be ranked.

## Atlas, deck and pathway maps

Two standalone HTML files open from disk and offline (data, styles, fonts and script are inline): `atlas/dist/CDG_treatment_hypothesis_atlas.html` and `atlas/dist/CDG_results_review.html`.
- The atlas (CDG Treatment Hypothesis Atlas) opens on a tab Start here for first-time visitors: what the atlas is, a gene finder, how to read a lead, how the methods were tested, a glossary and a guide to the other tabs; a compact banner keeps the main limits in view, and on a phone the tabs scroll in one row.
  The landing page `../standalone_reports/index.html` has the same gene finder; a test compares its gene list with the atlas.
- The atlas explains every row of the CDG hit table: the role of the nutrient for the gene (cofactor, product, transported species, bypass, participant, curated record), a map of the route from a supplement to the place where it acts, caveats, safety limits where the EFSA overview has one, and the prior-art grade.
- Tiers A to E say how much weight a lead can bear: of 463 gene-specific leads, 42 are route-backed or have a direct mechanism and can be supplemented (30 genes), 99 have a weaker mechanism, 215 are participants of the gene's own reaction or are lowered by a rule (toxic or waste items, products of degradative enzymes, antiport partners, elements without a nutrient role), 107 rest on a toxicology record only; the rest of the 2,269 rows is the generic base-rate list.
- Routes are paths in the extended Human-GEM, found by shortest-path search and checked for stoichiometric consistency; they are not measured flux (`METHODS.md` section 7).
- The route finder reproduces 20 of 20 textbook routes it was tuned on and, on 12 routes written before it was run on them, 10 at first run and 11 after two fixes (`atlas/qa`).
- A language model read samples of the atlas records in four rounds (194 different records) and a scan of all displayed routes followed; its findings became rules and tests, and the last round of unseen records still shows what is left (`KNOWN_DEFECTS.md` item 31, `atlas/qa/review/`).
  It is a check that removes errors, not a review by a glycosylation biochemist, which is still needed before a lead is shown as more than a hypothesis.
- Every map and slide was checked for text that overflows its box in headless Chrome with the embedded fonts, and every page of the atlas (242 routes) was opened at 390 and 1280 px without sideways scrolling or script errors (`atlas/code/qa_overflow.py`, step 9 of `run_atlas.sh`).
- The deck has a new section, "How it works", with nine slides on the ranker, its layers, score, worked example, maps, the other methods, scoring and the literature check.
- The atlas has a tab "Other methods" with the top results of the methods that did not pass the sealed test (the two drug stacks, the target matcher, MATRIX, the accumulation module, the flux model, L1000 signatures, the OREVID rebuild and two expression-reversal contrasts): 8,589 rows, each method with its sealed-test numbers, the menu of drugs that tops most genes and the entries beyond it.
  Every gene page shows the top results of these methods, and the rows are in `atlas/dist/cdg_other_methods_top_results.csv`.
- The deck has a section "Other methods" with 8 slides (overview, drug stacks, target matcher, MATRIX, mechanism-based methods, L1000, OREVID and expression reversal, how to read them); the deck has 76 slides in all.
- The atlas has a tab "Sources" (every method, database, dataset and paper with its version and a checked link) and each method page ends with a Sources card; gene pages link to the records of the gene (HGNC, NCBI Gene, Ensembl, UniProt, CTD, OMIM, Mondo), lead cards link the papers and trials of the earlier prior-art check and the papers behind a truth-set row, and nutrient pages link ChEBI and PubChem.
  The deck has a contents slide (slide 2), a section "Sources" (11 slides) and, under the footer of 36 slides, a line "Papers and data" with links.
  The tables behind all of this are in `atlas/inputs/sources/`; `REFERENCES.md` and `../standalone_reports/cdg_sources.csv` hold the same list.
- The atlas has a tab "Confidence": the benchmark ladder of every method (rungs 0 to 5, set by the gates of the sealed test), the sealed test in charts (the share of true treatments in the top k with 95% intervals, and the list of the right gene against the list of another gene), what the papers of the methods report (17 results, each with its source) and a rule for which compound of a gene to weigh first.
  Every gene page shows that order under "Which compound to weigh first"; the tables are `atlas/dist/cdg_method_confidence.csv` and `atlas/dist/cdg_compound_weights.csv`, and the deck has a section "Confidence in hits" with 6 slides.
- `METHODS.md` describes every method in prose.

## Blinded literature check

321 pairs were merged, shuffled and given opaque ids: 116 hits of the release ranker (72 gene-specific leads in 24 genes, 45 generic leads in 15 genes, one in both), 189 controls of two kinds (the same compound with another CDG gene, and the same gene with a popularity-matched compound) and 16 calibration pairs.
An agent that never saw the key retrieved European PMC and ClinicalTrials.gov records, one rule built the grader packets, and three blind graders assigned the E0 to E5 grade of the first program's rubric from titles, abstracts and trial records (227 pairs had no record that mentions both sides and are E0 automatically).
The analysis plan and the key were hashed before any retrieval (`litcheck/COORDINATOR_NOTE.md`, `litcheck/key_and_plan/`); the result is `benchmark/results/litcheck_v3_summary.md`.

- Calibration passed: 8 of 8 textbook positives were graded E4 or higher and 8 of 8 nonsense pairs E1 or lower; a second grader on 24 pairs agreed on 23 (weighted kappa 0.99).
- Primary outcome, grade E3 or higher (a disease model or patients): 0 of 72 gene-specific hits, 0 of 72 same-compound controls and 0 of 72 same-gene controls; 0 of 45 generic hits and 0 of 45 controls.
  The pre-registered decision rule (comparison P1 on E3 or higher) is therefore not met, and the gene-specific hit list is reported as not enriched at that level: no novel pair has disease-level prior art.
- Secondary outcome, grade E2 or higher (mechanism-level prior art): 13 of 72 gene-specific hits against 0 of 72 for the same compounds paired with other genes (risk difference +0.18, 95% interval 0.11 to 0.26, one-sided Fisher p = 0.0001), and against 2 of 72 for the same gene with a popularity-matched compound (+0.15, 0.07 to 0.24, p = 0.002); generic hits 2 of 45 against 0 of 45 (not significant).
- The E2 hits are the protein's own substrate, cofactor, product or transported species, or an expression effect, for example PEP for NANS, CoA for GNPNAT1, UDP-galactose for COLGALT1, glucose-1,6-bisphosphate for PGM1, DHAP for ALDOB and sulfate for SLC26A2.
  By evidence class: mechanistic 5 of 15, reaction adjacency 5 of 13, annotation tier only 3 of 29, bulk species such as H+ 0 of 15.
- Reading: the hits are real biochemical partners of the proteins and not random compounds, but the check cannot show that supplementing them helps patients, and the E2 enrichment is partly expected because the ranker reads the same kind of annotation that the literature records.
- Graders marked several E2 calls as arguable (a strict reader would give E0 to UGGT1 with calcium, UGP2 with glucose-1-phosphate, GNPNAT1 with CoA and NANS with PEP); none of this changes the E3 or higher result.

## What the validated ranker cannot do

- It has no view of drugs, doses, tissues or safety; contraindicated pairs rank as high as treatments (p = 0.55 on block B).
- It is blind to substrate reduction (0 of 4 in the top 10 on block B) and detox (0 of 5).
- For CDG genes most products are nucleotide sugars or dolichol-linked glycans that cannot be supplemented, so product-replacement logic reaches only a few genes.
- The sealed test used non-CDG disorders; a CDG-specific benefit is a hypothesis that needs the bench tests.

## Incidents and corrections

The full list with causes and fixes is in `KNOWN_DEFECTS.md`.
The ones that matter for reading the results:

- Gate amendments 1, 1b and 1c were written after block A was scored (a popularity-like ranker passed with almost no gene-specific gain); they are in the spec with hashes, and block B was untouched until Amendment 2 fixed its use.
- A bug that wrote equivalence-group ids into the ranker output understated the first sealed-A result; it was fixed before block B and the rescored value is the one reported.
- A hang of the HiGHS solver (presolve off, tolerance 1e-9) stalled the last 30 supplement-screen tasks of the metabolic model; the coordinator finished them with a time-limited solver, verified against old results to 1e-11, and quarantined 12 wrong checkpoints from a first buggy patch (`methods/metabolic_v2/COORDINATOR_NOTE_screen_stall.md`).
- Coordinator scripts that read score tables as text sorted scores as strings; this was caught while checking ranks, before any result depended on it.
- A request to score an exploratory ranking on block B was refused by the environment's safety classifier and was in any case against Amendment 2; the analysis was run on the spent block A instead.

## Reproduce

- Environments are pinned per method (`requirements.lock.txt` in each method folder, `benchmark/harness/requirements.lock.txt`); run Python with `python -I`.
- Check the primary ranker from this folder alone: `bash benchmark/reproduce_N1.sh <python>` rebuilds N1 from the packaged inputs and compares it with the frozen hash (tested in a fresh environment: IDENTICAL).
- Rebuild the atlas, the Other methods tab, the route-quality tables and both HTML pages: `bash atlas/run_atlas.sh` (needs `atlas/.venv` from `atlas/requirements.lock.txt`: `uv venv atlas/.venv --python 3.12 && uv pip install --python atlas/.venv/bin/python --require-hashes -r atlas/requirements.lock.txt`); the outputs are byte-identical on repeat (`PYTHONHASHSEED=0`, `SOURCE_DATE_EPOCH`), tested in the build tree and from this folder; `python -I -m pytest -q atlas/tests` runs 88 tests.
- Rebuild all five rankers: `bash benchmark/stack_v2/run_stacks.sh` (about 2 minutes; configs hold absolute paths, see below).
- CI runs from `../.github/workflows/ci.yml` (file hygiene, scorer tests, every frozen hash, the file manifest, lint and tests of the atlas builder); the byte-identical rebuild of the atlas and the N1 rebuild are checked by hand with the two commands above, because floating-point results are only guaranteed on the machine that built them.
- After any edit under this folder run `python3 ../scripts/update_manifest.py` (or `--check` to verify); the freeze records are separate and are never rewritten.
- Score a ranker on a block, for example N1 on sealed block B, with the environment of `benchmark/harness/requirements.lock.txt`: `python -I benchmark/harness/score.py --scores benchmark/stack_v2/N1_nutr_primary/scores_long.csv.gz --scope benchmark/stack_v2/N1_nutr_primary/scope.json --truth benchmark/sealed_truth_for_audit/truth_v2_sealed_B.csv --pop-truth shared/truth_v2_dev.csv shared/library_v2/truth_cdg33_mapped.csv --library-dir shared/library_v2 --out <prefix>`; `<prefix>_pairs.csv` equals `benchmark/results/stack_v2_N1_nutr_primary_sealedB_pairs.csv` byte for byte (N2 adds `benchmark/sealed_truth_for_audit/truth_v2_sealed_A.csv` to `--pop-truth`).
- Rebuild a method: each method folder has `run_all.sh`; the metabolic screen needs the extended model in `methods/metabolic_v2/model/` (gzip) and `methods/metabolic_v2/code/coordinator_finish_screen3.py` if a solver stall recurs.
- The tests inside the method folders need the method's own pinned environment and the data that its `run_all.sh` downloads, which are not in this folder; CI runs the scorer tests and the atlas tests only.
- Code, configs and results are copied byte for byte, so every frozen hash verifies inside this folder: `python -I benchmark/harness/verify_freeze.py methods/<method>` reports 0 mismatches for the five frozen methods; hashes of files in the excluded `data/` and `build/` folders are listed as "not located".
- Scripts and configs keep the folder names of the build tree: `benchmark_v2` is `benchmark/`, `shared` is `shared/`, `cofactors_v2`, `metabolic_v2`, `accumulation_v2` and `glm101_pass3` are under `methods/`, `baselines_v2/targets` and `baselines_v2/matrix` are `methods/targets_v2` and `methods/matrix_v2`, `slc35a2_review` is `reviews/slc35a2_review`.
  Records in this folder name the build tree as `<build-tree>`, and the one-off scripts under `benchmark/` read it from the environment variable `BUILD_TREE`.
  Only the five frozen `benchmark/stack_v2/config_*.json` and `methods/metabolic_v2/code/coordinator_finish_screen3.py` still hold the original scratch path, because their hashes are frozen; point them at this folder before a rerun.
- Large downloads, caches and pickles are not in this folder; `MANIFEST.sha256` lists every file here, and `SKIPPED_LARGE_FILES.tsv` lists files over 25 MB with their hashes.

## Sources

Every method, database, dataset and paper behind the results is listed in [`REFERENCES.md`](REFERENCES.md), with the version that was used, what it was used for and the check of its link.
The same list is the tab Sources of the atlas and the file `../standalone_reports/cdg_sources.csv`.
It holds 99 sources (methods and models, databases, public omics datasets, the sources of the gene list and of known treatments) and 239 papers and trials behind the leads.
Links were checked on 2026-11-22 by an identifier lookup (Crossref, PubMed, Europe PMC, ClinicalTrials.gov) and by a request to each page; a few sites refuse scripted checks and open in a browser (`atlas/inputs/sources/README.md`).
A checked link means that the identifier resolves and that the title is the one in the table; it does not mean that the paper supports every sentence next to it, and the "used for" text is ours.
To refresh the check run `atlas/code/verify_references.py` and `atlas/code/fetch_literature.py` (they need a network) and then `bash atlas/run_atlas.sh`.

## Open decisions for the owner

- CTD terms require citation and notification before any publication of CTD-derived rows; the notification has not been sent.
- The earlier folders were organized on 20 Nov 2026 into an archive on the authors' disk (not part of this repository), and `repurposing_v2` (the raw results of the alternative-methods program) was deleted on the owner's request.
  The archive keeps its index, the hash of every deleted file and its scoreboard.

## Privacy

Only public gene symbols, compound names, identifiers and PMIDs were sent to public services (Europe PMC, ClinicalTrials.gov, UniProt, ChEBI, ChEMBL and similar), with a generic User-Agent; no credentials, logins, paid services or access-gate bypasses were used.
