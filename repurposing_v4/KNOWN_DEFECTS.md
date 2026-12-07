# Known defects, limits and corrections of v4 (28 Nov 2026)

Each item says what is wrong or missing, what it affects, and what was done.
Every figure comes from the files named in `README.md` and `METHODS.md`.
An item marked "audit" was found by an independent read of the code and data on 28 Nov 2026; it is marked "re-derived" when the number was reproduced from the repository for this document, and "not re-derived" otherwise.
This work is for non-commercial research use only, and every lead is a hypothesis for the bench and never a recommendation.

## Test design

1. Block B is spent.
   v3 scored it once as its sealed block B, and the v4 design (the sign limits of the ranker, the sparse encoding, the clean nutrient list) was made after those results were known.
   Every v4 number on block B is a regression check and not an unseen test.
   The scorecard marks these rows `spent_in_v3`, and the documents call them a regression check.
2. Block C was scored once, but it was not blind (audit, re-derived).
   Its labels were written and hashed at 17:10 UTC on 28 Nov 2026 (`split_report_v4.json`).
   The four engines were run afterwards (target and metabolic engines 18:12 UTC, paralog engine 19:59 UTC, suppressor engine 20:02 UTC, from `built_utc` in their `run_summary.json`), and the combined ranker was last edited at 20:53 UTC by its file time; the freeze is stamped 20:55 UTC, and block C was scored right after it.
   Comments in the frozen engine code name block C genes: `STAT1` and `STAT3` in the rule for genes of mixed direction, "JAK1/2 --> STAT1/3", and `KCNH2` in the metabolic engine.
   The ruxolitinib hit for `STAT1` in the block C top 10 comes from that rule.
   The files cannot show whether the edits used the labels; they show that the authors knew the labels while they finished the engines.
   What the freeze does guarantee is that no engine score was computed against block C before it.
3. Block C is small and carried by a few clusters.
   It has 24 clusters and 44 true drug pairs, of which 43 are covered (in 22 clusters).
   The 10 top-10 hits of the zero-prior stack come from 6 clusters and 8 genes, and the 95% interval of its top-10 recall is 7.3% to 41.7%.
   The gene-specific gain survives leaving out one cluster (+0.147) and dropping the two most influential (+0.129), so the skill signal does not rest on one cluster, but the recall figure is imprecise.
4. Block C holds no metabolic disease and no nutrient treatment.
   Its only metabolic enzyme gene is `G6PD`, which has contraindicated pairs but no true treatment.
   The metabolic engine, which supplies 135 of the 142 mechanistic CDG leads, therefore has no unseen test (gain -0.002, `p = 0.72` on block C), and the nutrient stacks cover 0 pairs on block C.
5. Block C is unseen for disease and gene, not for drug.
   12 of its 44 true drugs are a true drug for another disease in the development labels, and 5 of its 12 contraindicated pairs name a drug that is contraindicated for another disease there (carbamazepine, phenytoin, sotalol, dofetilide, sulfamethoxazole).
   A drug-level prior learned on development data can therefore carry over to block C; the zero-prior score does not use those priors.
   All 44 true drugs of block C are in the v3 library, against 74.3% of the library rows; the reason was not traced (see item 14).
6. The pass on block C is partial and rests on direct target matching.
   The zero-prior stack passes the secondary endpoint (reciprocal rank against a popularity table) but does not beat that table on the primary endpoint (mean percentile rank, difference -0.056, 95% interval -0.149 to +0.048).
   All 10 top-10 hits are drugs that act on the protein of the disease gene or on a direct partner; the target and chaperone engine alone gets 11 of 44, and it lists a drug for only 2 CDG genes (`CAD` and `GALE`).
   For 27 of 43 covered pairs the zero-prior score had no signal (a tie with more than 1,000 drugs).
   Six of the 11 top-10 hits of the target engine come from its branch for genes of mixed direction, which accepts both activators and blockers (audit, not re-derived).
7. No single ranker passes on both blocks.
   The stack with priors passes the secondary endpoint on block B and puts none of the true drugs in the top 10 on block C; the zero-prior stack does the reverse and is only "partly validated" on block B.
8. Many models were scored and no correction was made for that.
   Eight models were scored on each split; on block C two of them have a "validated on the secondary endpoint" verdict (the zero-prior stack and the target engine), and the zero-prior stack and the stack with priors are two versions of one fit.
9. The choice to order the CDG drug leads by the zero-prior score was made after block C was scored, because the stack with priors scored 0% in the top 10 there.
   Both versions were registered in the freeze before scoring, but which one to use for the CDG tables was not.
10. The freeze does not cover everything.
    `PROTOCOL_FROZEN_V4.json` hashes 31 files.
    It does not cover the development and block B truth files, the truth builder, the gene lists (`universe_genes.txt`) of the engines, the inputs of the nutrient engines, the release refits, the atlas builder, the scorecard or the documents; `MANIFEST.sha256` covers them, so an edit is visible, but the manifest is rewritten by whoever edits the file.
    The one-shot rule for block C is kept by the runner skipping an existing result; nothing prevents deleting a result file and scoring again, and only the git history would show it.
11. The development rows of the scorecard are in-sample.
    The stacks were fitted on the development labels and the engines were inspected on them, so their verdicts there are not a test.
    The scorecard column `split_role` says so.
12. The smallest p value of the scorer is 9.999e-05 because it uses 10,000 shuffles.
    A value printed as `9.999e-05` means "below 0.0001", not a measured size.
13. The gates were written for v3 and applied unchanged.
    The 0.02 effect floor, the cluster jackknife and the secondary endpoint were registered in v3 (Amendments 1 and 2), so they were not tuned for v4, but they were also not designed for a library in which a popularity table is strong.
14. A tie-break of the engines is correlated with the labels (audit, code and membership rates re-derived, effect size not re-derived).
    The metabolic and target engines multiply the score of drugs that are not in the v3 library by 0.999, and the suppressor and paralog engines list the v3 form of a drug first.
    The aim in the code comment is to prefer the free base over its salts, but 74.3% of the library rows are in the v3 library and 98.2%, 99.0% and 100% of the true drugs of the development, block B and block C labels are, so ties are more often broken in favour of true drugs.
    The audit estimated the effect by dividing the factor out: top-10 hits of the target engine 7 to 5 on block B and 11 to 9 on block C, of the metabolic engine 20 to 18 on block B.
    Block C was not re-scored in this review, and the effect on the combined stacks is not known.
15. The library was adjusted by hand in a way that raises coverage of the development and block B labels (audit, re-derived).
    Six drugs were added as approved on their regulatory status (sodium phenylbutyrate, levacetylleucine, arimoclomol, hemin, fludrocortisone, tauroursodeoxycholic acid).
    Four of them are true treatments in the development or block B labels, and fludrocortisone has a symptomatic label there; none is in block C.
16. The regularisation of the combined ranker sits at the edge of the grid that was searched.
    The best setting for the drug and the nutrient stack is the smallest value of both grids (`C = 0.1`, `lambda_safe = 1.0`; `cv_report.json`), so a smaller value was not tried.

## Labels

17. The labels that are new in v4 were written by hand by the authors in `benchmark/truth_v4/build_truth_v4.py` and are not independently re-checked.
    This includes every label of block C.
    The column `quote` is a one-line paraphrase and not a quotation, and the source names (FDA application numbers, GeneReviews chapters, PubMed identifiers) were not checked against the sources.
    One source name, the application number for hydroxyurea in `sealed_C`, was spot-checked on the web and is correct; no systematic check was done.
    The labels of v3 were extracted from GeneReviews, Treatable-ID and ChEMBL and checked on 192 rows (189 agreed).
18. The labels cannot be edited now.
    `sealed_C` is hash-locked, and the development and block B files feed frozen scores.
    A correction would need a new, dated version with a new test.
19. Three hand-written rows could not be matched to the library and are not scored: levacetylleucine for `NPC1` and `NPC2`, and icatibant for `SERPING1` (`benchmark/truth_v4/split_report_v4.json`).
    The audit also reported that the truth builder keeps the first of repeated gene and drug pairs and so drops 5 positives, and that it maps mannitol to D-glucitol (not re-derived).
20. "Contraindicated" means that a source says the drug should be avoided or can worsen the disease.
    It is not a trial result.
    Block C has only 12 such pairs and block B has 48 (drugs) and 21 (nutrients), so the safety separation rests on few pairs.

## Libraries and data

21. The approved-drug library does not rest on one kind of evidence (audit, re-derived).
    Of its 4,375 rows, 3,321 carry a ChEMBL 35 `max_phase = 4` record, 958 come from the v3 library or the Drug Repurposing Hub without a ChEMBL confirmation, and 96 are "approved" only because they share the chemical skeleton with an approved drug (lucerastat, dexsotalol, D-dopa, mannose and others; the stereochemistry check promised in the code comment is missing).
    The 958 include old human drugs, veterinary drugs (selamectin, lasalocid, enrofloxacin), pesticides (chlorpyrifos, dichlorvos) and research reagents (NECA, cerulenin, trolox).
    The 4,355 ranked items are 3,164 distinct drugs, so the fold over chance of every drug result is about 1.38 times higher than counting each drug once.
    The benchmark scores use the whole library; the CDG tables leave out the 96 skeleton-only rows, 27 clearly non-human entries, 7 topical antiseptics and insecticides, 138 ChEMBL-flagged withdrawn rows, and 373 cytotoxic, immunosuppressant, uncoded-oncology, or unflagged withdrawn rows (641 excluded in all), and mark the other rows without a ChEMBL record in the column `approval_basis` (375 rows).
    "Approved" still means approved somewhere, for something, at some time: 1,444 of 4,375 rows have no recorded first-approval year, 70 rows are flagged as withdrawn in the library, and a lead needs a check that the product exists for humans today.
22. The libraries and tables were built on 28 Nov 2026 from live services (ChEMBL, UniProt, Reactome, STRING, OmniPath, ComplexPortal, HGNC, SigCom LINCS, Enrichr) and stored as caches.
    Rebuilding from scratch needs the internet and can give different results, because those services change.
    The engines also read v3 files (the Human-GEM model, the v3 target results, the CDG gene list), so `repurposing_v3/` has to stay as it is.
    The audit reported that the breadth-first search of the metabolic engine iterates over `frozenset` objects, so its output may depend on the hash seed (not re-derived); the documented commands set `PYTHONHASHSEED=0`.
23. 32 CDG genes have no approved-drug lead: `ALG1`, `ALG11`, `ALG14`, `ARV1`, `B3GAT3`, `C18orf32`, `CHST8`, `COG1`, `COG3`, `COG8`, `CRPPA`, `FCSK`, `FKRP`, `GALNT12`, `GLS`, `GMPPA`, `GNPTG`, `GORAB`, `LYSET`, `MAN1B1`, `PIGS`, `PIGU`, `POMK`, `POMT2`, `RFT1`, `SLC35C1`, `TREX1`, `TRIP11`, `VMA12`, `VMA21`, `VMA22` and `VPS53`.
    18 of them have no nutrient lead either.
    `C18orf32` and `SMN1` are missing from the gene universes because the symbol filter of the graph builder keeps only capital letters, digits and hyphens: it drops 265 UniProt symbols, among them `C18orf32` and the two-gene entry `SMN1; SMN2` (re-derived).
24. The direction of disease is `LoF` for 19,152 of 20,012 genes (96%), `mixed` for 707, `GoF` for 146 and unresolved for 7, so the rules for gain of function apply to few genes.
25. A text test for activators in the metabolic and target engines also matches "ANTAGONIST" and "INVERSE AGONIST" (re-derived).
    262 of 15,697 activity rows (1.7%), 248 of them with pChEMBL 6 or higher, are treated as activators and left out of the inhibitor rules.
    The bug is in frozen code and affects the benchmark scores and the CDG tables alike.
26. ChEMBL mechanism rows are copied to every row of a parent drug (audit, not re-derived): the TREX1 lead "cytidine" inherited the DNA polymerase inhibition of cytarabine; the 55 parents and 155 rows concerned include the skeleton-only rows that the CDG table now leaves out.
27. A Reactome pathway rule makes perampanel (an AMPA receptor blocker) the first lead for three vesicle-trafficking genes (`GOSR2`, `SEC23A`, `STX5`); the audit traced it to the Reactome root `R-HSA-597592` being read as a metabolic pathway (not re-derived).

## Methods and CDG tables

28. 91% of the drug rows (1,484 of 1,626) are Tier C leads from the paralog and transcript engine, which has no measurable skill on block B (`p = 0.99`) or block C (`p = 0.098`) and a gain of +0.005 on development data.
    100 genes have only Tier C leads.
    The combined score of Tier C rows is almost constant (0.0256 to 0.0259), so their order inside a gene comes from the strongest raw engine score and then the name, and carries almost no information.
29. The mechanistic leads rest on one engine, and mostly on its weakest rules (re-derived).
    135 of the 142 Tier A and B rows have the metabolic engine as primary source; only one row is Tier A.
    85 of the 142 come from the M1 and M2 rules ("upstream inhibitor" and "branch shunt"), which hit a true treatment for 1.5% of the pairs they scored on the development and block B genes (15 of 997), against 17.6% (54 of 307) for the product, cofactor and pathway-metabolite rules (`layer_hit_rates_dev_and_B.csv`).
    Half of the 66 first leads of the mechanistic genes (33) come from M1 or M2.
    The M1 rules assume that a substrate that piles up is the problem; in a biosynthetic loss-of-function gene they can lower a precursor that the pathway needs.
    The rows carry a caveat with the hit rate, and `primary_layer_hit_rate` is a column of the table.
30. Questionable leads remain in the table (audit, the rows re-derived; the pharmacology needs a glycosylation biochemist):
    lithium carbonate is listed for seven GPI-anchor genes (`PIGA`, `PIGC`, `PIGH`, `PIGL`, `PIGP`, `PIGQ`, `PIGY`; first lead on six) through inositol monophosphatase, and inositol is needed for the GPI anchor;
    perampanel is the first lead of `GOSR2`, `SEC23A` and `STX5`;
    eliglustat, a glucosylceramide synthase inhibitor, is the first lead of nine genes of which several are not glycosphingolipid genes (`B3GLCT`, `B4GALT7`, `POMGNT1`, `ST3GAL3`);
    metformin is the first lead of `ALDOB`, `GFPT1` and `MPI`;
    abiraterone is still listed for `ALDOB` through `CYP17A1`;
    carglumic acid for `CAD` is the only Tier A row, and it rests on a rule that treats `CPS1` as a paralog of `CAD`, which does not make carglumic acid an activator of `CAD`.
    (Hexachlorophene, previously a Tier C lead on 14 genes, was removed on 29 Nov 2026 under the topical antiseptic and insecticide exclusion rule.)
31. The lists are cut: at most 15 drugs and 12 nutrients per gene.
    85 of the 166 genes with a drug lead reach the cap of 15, so lower-ranked hits are not in the table.
32. The hand-written CDG gap-fills (clodronic acid for `PMM2` and `PGM1`, rabeprazole and proton-pump inhibitors for `NGLY1`, N-acetyl-L-cysteine for `SLC26A2` and `PAPSS2`, magnesium sulfate for `MAGT1`) and the 73 quarantined rows were written after reading earlier CDG outputs.
    They affect only CDG genes and no benchmark tests them.
    The `MAGT1` record is a Tier B first lead with a combined score of 0, because it is added at a fixed value.
33. The tiers of the two tracks mean different things.
    In Track A a tier counts how many mechanistic sources found the lead; in Track B a tier is a cut-off of 0.45 on the zero-prior score.
34. Within a tier, ties of the zero-prior score are broken by the strongest raw engine score, preferring non-atom formulations, and then alphabetically, so equal leads can sit in an arbitrary order; the overall priority score (with priors) is shown but does not order the table.
35. A boxed warning is a flag and not a removal rule: 319 of the 1,626 drug rows carry `black_box_warning = True`.
36. Track B previously held 41 rows of non-supplementable endogenous intermediates (`NAD+`, `NADH`, `NADP+`, `NADPH`, `AMP`, `CoA`, `DHAP`, `PRPP`, sugar phosphates) plus `NH3`; on 29 Nov 2026 those were removed from the CDG nutrient table (leaving 218 clean supplementable rows across 110 genes, while keeping supplementable precursors such as nicotinamide, nicotinate, and pantothenate).
37. The bench assays are suggestions from a short list keyed by protein class and disease category.
    No glycosylation biochemist has read them.
38. No rank implies a dose, an exposure or a route.
    The brain-entry score (`cns_mpo_5`) is a computed property of the molecule and not a measurement.
39. The explorer works offline and therefore has no links to ChEMBL, UniProt or PubMed; identifiers are shown as text.
    The landing page and the README link to the lab's GitHub repository, which returned "not found" when the browser audit opened it without signing in (not re-derived; the repository may be private).

40. The sources of the hand-written CDG leads were wrong (found on 30 Nov 2026, re-derived against PubMed).
    Five of the seven PubMed identifiers that the public tables and the explorer showed pointed to unrelated papers: `NGLY1` (28530672 and 29066510), `SLC26A2` (22460903) and `MAGT1` (23887874 and 32040548).
    The two identifiers for `PMM2` (40169095 and 38458414) were right.
    The identifiers were written from memory and never looked up.
    They are replaced by sources that were read against their abstracts (`methods/curation_v4/checked_sources_v4.csv`), and a test requires every identifier on the public files to be on that list.
    The frozen metabolic engine script and its hits file still contain the retired identifiers; they are not edited, and the table builder shows a corrected sentence instead.
41. Two of the four distinct PubMed identifiers in the hand-written development labels are wrong (re-derived).
    The identifier given for dalfampridine in `CACNA1A` (21670281) and the one given for ruxolitinib in `STING1` (27580982) point to unrelated papers.
    The identifiers for `FBN1` (25405392) and for baricitinib in `STING1` (29649002) are right.
    Whether the drug and gene pairs themselves are right was not checked, and the labels cannot be edited (item 18).
    The labels of block B were not checked for this, and the block C file was not opened.
42. The magnesium lead for `MAGT1` rests on a trial that found no benefit (re-derived).
    A double-blind, placebo-controlled crossover trial found no change in EBV levels or in the NKG2D marker, and the trial was stopped (PMID 34655400, registry record NCT02496676).
    A second group found no rescue in engineered human cells or in a treated patient (PMID 35182234).
    The two rows are still the first lead of the gene in each track, because tests of version 4 require them; their text now says that the evidence argues against them.
43. The nutrient table has no hazard note, and some of its leads run against established dietary advice (re-derived).
    None of its 218 rows carries a warning about excess intake, although version 3 had written such notes (`repurposing_v3/atlas/code/leads.py`), and manganese is the first nutrient lead of 27 genes.
    Galactose is listed for `GALE` and `GALM` and lactose for `GALE`, where removing them from the diet is the usual management (PMID 21290786, 38762772); those three rows now carry a caveat, and no hazard note was added elsewhere.
    The lead of N-acetyl-L-cysteine for `PAPSS2` cites no study, and the enzyme itself makes the activated sulfate, so extra sulfate can only help if some enzyme works; its row now says so.
44. The exported scores of the combined ranker are cut at 120 items per side and gene (re-derived in the code, effect not measured).
    `benchmark/stack_v4/stack_v4.py` writes only the 120 highest positive and the 120 lowest negative scores per gene (lines 497 and 509 to 514; `max_listed_per_gene` in the four configs).
    A true treatment that the ranker places below that cut is scored as tied with the items that are not listed, while the popularity table is not cut, so the comparison with it is slightly unfavourable to the combined ranker.
    The scores of the frozen dev-only stacks were produced with this cut and are not re-scored.
45. `PYTHONHASHSEED=0` in the documented rebuild commands has no effect (re-derived).
    The commands run `python -I`, which ignores environment variables; on 30 Nov 2026 the hash of a string differed between two seeds under `-I`.
    The rebuild of the tables and pages was byte-identical on repeat the same day, so they do not depend on hash order.
    The frozen metabolic engine iterates over `frozenset` objects (item 22), and its output was not checked under different seeds.

## Corrections made on 28 Nov 2026

These are listed so a reader of an earlier copy knows what changed.

1. The root README, the v4 README, the landing page and the explorer said that the approved-drug ranker was "validated" on both held-out tests, that top-10 recall rose "from 16.4% to 28.3%", and that v4 improved approved-drug safety.
   They now say that two different rankers passed on the two blocks, that block B is a regression check and block C was not blind, that the 16.4% and 28.3% are not comparable (libraries of 11,155 and 4,355 drugs), and that v3 `D2` had already passed the drug safety gate.
2. An earlier copy said that v4 gives a mechanistic drug lead for 88 of the 198 genes (172 with any lead) in 1,746 rows.
   The CDG drug table now leaves out the drugs described in `METHODS.md` section 4: oncology and immunosuppressant classes (the text had always said so, the code removed only part of them), withdrawn drugs, veterinary and pesticide entries, and the 96 skeleton-only rows.
   The corrected table has 1,647 rows, 66 genes with a mechanistic lead and 166 with any drug lead.
3. Three biochemical rules were added (DHODH inhibitors for `CAD`, FDPS-inhibiting bisphosphonates for `DHDDS` and `NUS1`, and inhibition of `SRD5A3` for every gene) because the engines' own documentation already called these pairs self-sabotage.
   The count of quarantined rows rose from 47 to 73, and the text now says "rows" because the count was never a count of distinct pairs.
4. The table gained two columns: `approval_basis` and `primary_layer_hit_rate` (`TABLES.md`).
   The rows of the M1 and M2 rules and the rows without a ChEMBL approval record carry a caveat.
5. `repurposing_v3/KNOWN_DEFECTS.md` item 6 said that no ranker met the safety gate; the v3 drug stacks `D1` and `D2` met it on block B, and the item now says so.
6. The builder read a column that does not exist, so `n_known_missense` was 0 for all 198 genes; it now reads `n_disease_missense_known` (171 genes have at least one variant).
7. Six of the eight bench-assay keys of the builder named protein classes that do not exist, so 155 of 198 genes received the generic assay; the keys now match, and GPI anchor and dolichol disorders use their own assays.
8. The documented command that copies the built tables to `standalone_reports/` used a pattern that missed `cdg_v4_method_scorecard.csv`; the pattern is now `cdg_*.csv`.
9. The evidence ladder of the explorer was a hand-written list that put a v3 nutrient ranker that fails the safety gate on the "validated" rung and called spent block B results "sealed"; it is now computed from the verdicts.
10. The explorer compared top-10 recall of v4 and v3 on block B as if the libraries were the same; that tile now shows the v4 numbers with their counts and the chance level.
11. The explorer said that gate G2 needs +0.020 after dropping clusters (the scorer needs +0.010), labelled a ranker "Safe" when only the rank order of harmful pairs was tested, kept a hand-written note with numbers in the safety chart, printed one badge for "validated" and "validated on the secondary endpoint", and exported only 12 of 20 columns from a button that carried the name of the published table; all of these are fixed (the safety note is built from the data, the CSV button has the 22 published columns).
12. The explorer also gained: a gene search that keeps its filter when a gene is clicked and keeps the address bar on the shown gene, an explicit empty page for the 32 genes without a lead (and one for `C18orf32` that says it was not scored), disabled buttons for empty tracks, focusable named regions for scrollable tables, a keyboard focus ring that is not clipped, a tab bar that wraps instead of hiding behind an invisible scroll, two-column KPI tiles on tablets, a gap between the sticky tabs and the content, and a warning colour that passes the 4.5:1 contrast limit.
    The landing page finder has an input and two buttons of one height at every width, and accepts "PMM2-CDG".
13. The manifest of the explorer carried the build date 2026-11-20, eight days before v4 was built, because the v3 build date had been copied; v4 now builds with `SOURCE_DATE_EPOCH=1795824000` (28 Nov 2026).
14. CI did not run any v4 test; a v4 job now runs the tests (which check the 31 frozen hashes and the sealed file) and the v4 manifest.
15. The v3 repository test skipped its v4 checks when the v4 files were missing; they are now required.
16. The scorecard lacked the numbers behind the secondary endpoint and a marker of what each split is; the columns `split_role`, `G3b_mrr_vs_popularity`, `mrr_diff_vs_pop` and `p_mrr_vs_pop` were added from the stored scorer outputs, and nothing was re-scored.
17. `benchmark/harness/layer_hit_rates.py` and its output were added; the script reads only the development and block B labels.
18. `repurposing_v4/MANIFEST.sha256` was added, and `scripts/update_manifest.py` now covers both packages.
19. `repurposing_v4/CHANGES_FROM_V3.md`, `KNOWN_DEFECTS.md` and `TABLES.md` were added, `METHODS.md` and `README.md` were rewritten in plain English, and `tests/test_v4_review.py` checks that the documents, the scorecard and the tables agree.
20. One older test (`test_v4_phase4.py`) required "at least 75 genes with a mechanistic lead"; the corrected count is 66, so the floor was replaced by the exact documented number instead of being lowered.
21. The public pages were rewritten in plain English, because they are read by people who are not data scientists: the landing page, the v4 explorer, and the two version 3 pages (the atlas and the deck).
    The landing page and the explorer now say, before anything else, what to know before using a lead: nothing is tested in CDG, block C is not blind, the best test result covers only 2 of the 198 genes, most drug leads are the weakest kind and more than one in five has an approval that ChEMBL 35 does not confirm.
    They also say what changed from v3 to v4, what was corrected on 28 Nov 2026 and what is still wrong.
    The explorer explains every test and score in words (a list of the words used, five verdict labels with the scorer's original word in the tooltip, and the track record of the rule behind each lead), and the benchmark rows have plain names such as "v4 drugs, combined score".
    Four warning sentences of the `caveats` column used internal names ("contraindication prior", "overall_priority_score", "CNS MPO5", "LINCS/GEO", "substrate"); they now say the same in plain words, in the table and on the lead cards.
22. The landing page and the explorer said that "about one drug lead in four" has an approval that ChEMBL 35 does not confirm; the share is 371 of 1,647 rows (23%), so they now say "more than one in five".
23. The version 3 atlas and deck said that the safety criterion of the sealed test was not met, without saying for which ranker, and a reader could take it for the drug stacks.
    The nutrient ranker is the one that does not push harmful pairs down; the two drug stacks do, but neither knows the gene better than chance.
    The pages now say so, and both point to the version 4 explorer as later work.
    `tests/test_v4_public_pages.py` checks that the numbers of the explorer are recomputed from the tables, that the corrections are on the pages and that the landing page uses plain words.
24. The explorer showed a gene-specific gain of +0.020 in the colour of a failed check without saying why (the gain falls below +0.010 once one or two disease groups are left out), and printed a leave-out value of 0.009965 as "+0.010" under the words "does not know the gene".
    The overview table now carries a footnote for such a gain, and the explorer prints five decimals when a value would otherwise print as its own threshold (for example +0.00997 against a limit of +0.010).
25. An accessibility scan of the public pages found text below the contrast limit of 4.5:1 and some missing landmarks.
    In the explorer the "Level 3" and tier B badges in dark mode (3.95:1), the subtext of the selected gene on a phone (3.88:1) and a sidebar that was a landmark inside another landmark were fixed.
    In the version 3 pages the bold first words of the banner of the atlas (4.46:1) were darkened, and the deck now has a main region and a navigation region around its controls.
    The scan now finds nothing on the landing page, the explorer, the atlas start page and the two edited slides, in light and dark mode at 1440 and 390 px.

## Corrections made on 29 Nov 2026

These fixes cleaned remaining table-builder hygiene defects and streamlined the public site to show only the latest version (v4) with progression on its own page.
No frozen file or benchmark score changed.

1. **False unconfirmed-approval split fixed:** `build_atlas_drug_groups()` previously split identical-name RepurposingHub and ChEMBL 35 records of the same drug whenever their drawn stereocenters differed, falsely tagging `acarbose` (8 mechanistic rows) and `saxagliptin` (1 row) as unconfirmed and non-oral.
   It now splits a ChEMBL ID by stereo block only when rows also carry distinct stereochemical names, preserving every true epimer split (`cytarabine` versus `cytidine`, `levodopa` versus `D-dopa`, `glucose`/`galactose`/`mannose`) while confirming `acarbose` and `saxagliptin`.
2. **Salt and elemental duplicates removed:** added atlas-level deduplication for `carbonate`, `bicarbonate`, `atom`, and pure mineral salts so `LITHIUM CARBONATE` and `LITHIUM CITRATE ANHYDROUS` collapse to one row across seven GPI-anchor genes and `calcium atom` collapses with `calcium gluconate` or `calcium citrate` on `TMEM165`.
3. **Additional Track A exclusions:** removed 10 unflagged withdrawn drugs (`tolrestat`, `benziodarone`, `prenylamine`, `nitrefazole`, `rofecoxib`, `alpidem`, `bepridil`, `buflomedil`, `indoprofen`, `floctafenine`), 4 uncoded oncology drugs or fixed-dose oncology combination agents (`forodesine`, `gimeracil`, `tipiracil`, `cedazuridine`), and 7 topical antiseptics or pyrethroid insecticides (`hexachlorophene`, `permethrin`, `phenothrin`, `benzyl benzoate`, `triclosan`, `parachlorophenol`, `phenol`).
   Excluded library rows rose from 617 to 641, Track A rows fell from 1,647 to 1,626 (142 mechanistic rows across 66 genes, 1,484 Tier C rows across 100 Tier-C-only genes, 375 unconfirmed rows).
4. **Track B endogenous intermediates and ammonia removed:** filtered `NH3` and 41 non-supplementable endogenous phosphorylated or nucleotide intermediates (`NAD+`, `NADH`, `NADP+`, `NADPH`, `AMP`, `CoA`, `DHAP`, `PRPP`, sugar phosphates) from the CDG nutrient table, reducing Track B from 261 to 218 clean supplementable rows across the same 110 genes.
5. **Plain-English polish, Key Results tab, and separate Progression page:** fixed the broken caveat sentence split on `vs.` in the `NGLY1` rabeprazole card, rewrote `allele_stratum`, `recommended_bench_assay`, and Track B role labels in plain English, enabled nutrient CSV download from the explorer, added a dedicated Key Results tab documenting all headline findings and the questionable-lead watchlist, focused `index.html` and `CDG_v4_drug_repurposing_explorer.html` strictly on the latest version (v4), and moved all version history, v3-to-v4 comparison charts, audit logs, and archived v3 links to the separate page `CDG_progression.html` (`/progression`).

## Corrections made on 30 Nov 2026

These changes touch the text of the lead tables, the explorer and the documents only.
No row, rank, score, tier, count, frozen file or benchmark result changed.

1. The five wrong PubMed identifiers (item 40) were replaced by sources that were read against their abstracts, and the sentences were reworded to what those abstracts say: a partial rescue is called partial, the route through cysteine dioxygenase that the abstracts do not give was dropped, and the proton pump inhibitors other than rabeprazole say that the abstract does not name them.
2. The `MAGT1` magnesium rows now say that a placebo-controlled trial found no change and was stopped (item 42); the earlier caveat spoke of "limited biochemical normalization", which understated the result.
3. The galactose and lactose rows of `GALE` and `GALM`, and the `PAPSS2` row of N-acetyl-L-cysteine, carry caveats (item 43).
4. The explorer lists magnesium for `MAGT1` and the galactose and lactose rows on its watchlist of questionable leads, and no longer lists magnesium among its notable leads.
5. `methods/curation_v4/checked_sources_v4.csv` lists the 14 sources that were checked, and `tests/test_v4_review.py` gained three tests: every identifier on the public files is on that list, the corrected sentences replace the engine text in every row that carried a retired identifier, and the rows that a trial or dietary advice argues against say so.
6. The two READMEs no longer call the magnesium lead notable, and the root README lists the unchecked sources among its known gaps.
7. The landing page and the progression page are now built by `site/build_site.py` from templates and one facts file per version, so that a new version does not edit an older package; no served byte changed.
   Six tests moved with their assertions from `repurposing_v3/atlas/tests/test_repository.py` to `site/tests/test_site.py`, and the builder is checked by a seventh.

## Findings of the version 5 round (30 Nov 2026)

These items were measured while version 5 re-issued the three engines (`repurposing_v5/methods/ENGINE_CHANGES_V5.md` has the tables).
Nothing in version 4 was changed: the frozen engines, scores and labels stay as they are.

46. The frozen metabolic engine does not reproduce itself (re-derived).
    Under every hash seed tested, a rerun gave a different score for 35 pairs of one drug (ubenimex) than the stored file, and its hits file differed under some seeds.
    The cause is item 22: nine places iterate over sets.
    Sorting them gives the stored scores byte for byte, so the stored file is what a fixed order gives, and the documented commands (item 45) did not guarantee it.
47. The tie-break by membership of the version 3 library favoured true treatments (item 14, re-derived).
    74% of the library rows are version 3 forms, and so are 96% of the labelled forms of drugs that have several library forms (180 of 187).
    Breaking ties by identifier changes no top-10 count and lowers the reciprocal rank (metabolic engine 0.0749 to 0.0592 on the development labels and 0.1123 to 0.0987 on block B).
    The audit's estimate that the top-10 hits of the metabolic and target engines on block B would fall from 20 to 18 and from 7 to 5 was not confirmed.
48. The text test that read an antagonist as an activator (item 25) is nearly inert.
    169 of the 262 wrongly read bioactivity records lie above the engines' thresholds.
    The metabolic output does not change, and the target engine gains 35 pairs and loses 19, all in the rule for signed downstream cascades, which has 1 true treatment in 77 pairs on the labels.
49. Mechanisms were copied to library rows that carry another drug's identifier (item 26, re-derived).
    96 rows are approved only through the skeleton match, and 33 of them carry the ChEMBL identifier of a different approved drug: cytidine took the mechanisms of cytarabine and D-dopa those of levodopa.
    A rule on the stereo layer of the InChIKey would also remove the same drug written another way (acarbose, betaine, fluoxetine hydrochloride), so it was not used.
50. The Reactome root that item 27 names brings the vesicle trafficking of the N-glycosylation pathway into the metabolic set.
    The set has 460 pathways, 336 of them under Metabolism; restricting the pathway-inhibitor rule to Metabolism removes 2,668 pairs and 23 CDG rows, among them perampanel and topiramate for `GOSR2`, `SEC23A` and `STX5`.
    Version 4 stored the flag from Reactome release 98, which the pinned table of version 5 reproduces exactly.
51. By-products and the products of degradative genes were listed as leads.
    Acetate was a lead for 23 genes (the leaving group of every deacetylation), hydrogen peroxide and urea were listed for genes of the labels, and glucose for `G6PC3` and mannose for `MAN2B2` were rescues for genes whose enzyme degrades its substrate.
    The mapped cofactor inputs of the nutrient track carry the same faults (71 rows).
52. The paralog rule made carglumic acid a lead for `CAD` (the only Tier A row, item 30) because `CAD` and `CPS1` share an EC number; the drug mimics the activator of `CPS1` only.
    Version 5 no longer transfers an activator from a paralog (13 pairs on 8 genes).
53. The hand-written CDG gap-fills (item 32) are nine rows and thirteen ideas, written after reading earlier CDG outputs and tested by no benchmark.
    Version 5 turns them into proposals to the evidence layer (`repurposing_v5/evidence/proposals_v5.csv`).

## Changes made on 1 Dec 2026

Version 5 is now the latest version, and version 4 is an archive.
These changes touch the explorer page of version 4, the public pages of the site, the two tests named in item 4 and this file only.
No table, row, rank, score, tier, count, frozen file or benchmark result changed.

1. The explorer of version 4 shows a banner at the top of every view that says that it is archived and that version 5 is the latest, with a link to the explorer of version 5.
   Its title says "archived", and the words that called version 4 the latest (the header, the footer, the lead of the key results, the label of a gene card, the legend and the heading of the performance charts, the heading of the methods and of the downloads) now say "version 4".
   The banner and the words are in `atlas_v4/explorer_v4_template.html`, and the page was rebuilt with the documented command.
2. The four tables of version 4 are byte for byte what they were.
   A rebuild before the edit gave identical bytes for every file of `atlas_v4/`, and after the edit only the template, the explorer and the line of the explorer in `atlas_v4/ATLAS_V4_MANIFEST.json` differ.
3. The landing page of the site and the addresses `/explorer` and `/drugs` show version 5.
   The explorer of version 4 opens at `/v4`, and its links moved from the landing page to the archive section of the progression page.
4. Two tests that required version 4 to be the latest now check its archived form, and each keeps its purpose.
   In `tests/test_v4_public_pages.py` the landing page used to link the key results and the methods of the explorer of version 4; the assertion now requires that the landing page does not link it, that the progression page does, that the explorer still opens on those two views, and that it carries the banner and the word "Archived".
   In `tests/test_v4_review.py` the sentence that block C is not blind and that its answers were written before the methods were finished was checked on the landing page; it is now checked in the archived explorer, which carries the same sentence.
5. The text of the documents of this package still calls version 4 the latest where it was written (`README.md`, `TABLES.md` and `CHANGES_FROM_V3.md`), because those documents record version 4 as it was released; the banner of the explorer and the progression page say what is current.

## Changes made on 2 Dec 2026

Version 6 is now the latest version, and version 5 is also an archive alongside version 4.
These changes touch the archive banner and footer note of `atlas_v4/explorer_v4_template.html`, the rebuilt explorer HTML, `tests/test_v4_public_pages.py` and this file only.
No table, row, rank, score, tier, count, frozen file or benchmark result changed.

1. The archive banner and footer note of `CDG_v4_drug_repurposing_explorer.html` now name version 6 as the latest version and link to `CDG_v6_drug_repurposing_explorer.html`.
2. All four CSV tables of version 4 remain byte for byte unchanged.

## Changes made on 7 Dec 2026: the public site serves only the latest version

On 7 Dec 2026 the owner of the repository decided that the public site serves only the latest version, and that the pages and tables of earlier versions stay in the repository and are no longer served.
This is a change of a requirement and not the repair of a failing check: every check named here passed before the change and passes after it, and none was loosened to make another pass.
These changes touch `tests/test_v4_public_pages.py`, `tests/test_v4_review.py`, `tests/test_v4_phase4.py`, `MANIFEST.sha256` and this file only.
No table, row, rank, score, safety grade, source check or frozen file changed.

1. The explorer and the four tables of version 4 that were served from `standalone_reports/` are now in `site_v6/served/`, byte for byte, together with the progression page that carries the version 4 history; the template of that page is in `site_v6/templates/`, and nothing in that folder is served.
2. The addresses `/v4` and `CDG_v4_drug_repurposing_explorer.html` will send a reader to the explorer of the latest version, and the names of the four tables to the landing page, which lists the tables of the latest version.
3. Every check that read a served copy or the template of the progression page now reads the same file in `site_v6/`, and requires of it exactly what it required before.
   This covers the progression headings, the archive banner, the link checks and the byte-for-byte copies in `test_v4_public_pages.py`, the served files of `test_v4_phase4.py`, and the pages read by `test_v4_review.py`.
4. One requirement about the live site was withdrawn from this package, and it has a successor in `site/tests/test_site.py`.
   `test_documents_and_pages_say_that_block_c_was_not_blind_and_where_the_library_is_weak` required the sentence "not blind" in the `README.md` at the root of the repository, which describes the site that is served and not this package; the successor requires that sentence of the same file, where the live site is known.
   Every other assertion of that test, including the same sentence in the four documents of this package, is unchanged.
5. The explorer of version 4 still says in its banner that version 6 is the latest, because the page is kept exactly as it was served and was not rebuilt; the address in that banner is one of the addresses that is sent on.

The redirects described above went live on 7 Dec 2026, when version 7 was published and `standalone_reports/` came to hold the pages of the latest version only.
Every file this package once served is answered by one of them, which `site/tests/test_site.py` checks.
