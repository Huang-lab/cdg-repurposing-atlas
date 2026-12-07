# Known defects, limits and corrections (20 Nov 2026)

Each item says what was wrong or missing, what it affects, and what was done.

## Test design

1. Gate flaw found on sealed block A.
   A popularity-like ranker passed the first gate with a tiny shuffle-null p value and almost no gene-specific gain.
   Amendments 1, 1b and 1c (effect-size floor 0.02, cluster jackknife, gain after dropping the two most influential clusters, a secondary reciprocal-rank endpoint) were written after block A was scored and before block B was opened.
   Block A is therefore a spent, exploratory block; block B is the clean test.
2. Block B was used once, for five rankers pre-registered in Amendment 2 and frozen in `benchmark/B_FREEZE.json`.
   An additional exploratory scoring of block B was attempted, was refused by the environment's safety classifier and was against Amendment 2; the analysis was run on block A instead.
3. The test covers non-CDG treatable metabolic disorders only.
   A pass shows that the method finds true treatments there; it does not show that a CDG hit works.
4. Mechanism classes are unevenly covered: substrate reduction and detox are nearly invisible to the nutrient ranker (0 of 4 and 0 of 5 in the top 10 on block B).
5. The ubiquinone items (seven CoQ-pathway genes) contribute 7 of the 32 top-10 recoveries on block B.
   The gene-specific gain survives dropping the two most influential clusters (+0.036), so the result does not rest on them, but the recall figure is higher than it would be without them.
6. On block B, G5 (safety) is not met by any of the three nutrient rankers (N1, N2, N3: Mann-Whitney p = 0.55, 0.15 and 0.48): contraindicated pairs rank as high as treatments.
   The two drug stacks D1 and D2 do meet it (p = 2.4e-05 and 0.000286, 41 contraindicated pairs), although neither passes the skill gate (`stack_v2_D*_sealedB_summary.md`).
   This item said "not met by any ranker" until 28 Nov 2026; the result files above are the evidence for the correction.

7a. The stacked ranker standardises very sparse method features (the flux model lists items for a few genes only), so a tiny learned weight can become a large penalty: trained on dev only, the flux features have a slightly negative weight and push the known CDG enzyme bypasses (MPI mannose, PGM1 galactose, GFUS fucose, CAD uridine) to the bottom of 1,572 items.
    Block B's N3 avoided this only because the 33 CDG rows were in its training set.
    The release ranker has the features of N1 and does not use the flux model; a future version should use a sparse-aware encoding (a listed flag with bounded scale) and be re-validated.

## Libraries and truth

7. L_nutr lacks sialic acid, glucosamine and several nucleoside precursors; L_drug lacks sodium phenylbutyrate.
   Leads that need them cannot be ranked (the first program's shortlist has such leads).
8. The equivalence table merges stereo, anomer and salt forms of 1,613 items into 1,572; an over-merge (agrocinopine D, methyl beta-D-glucuronoside) was corrected with a normalised-name filter.
9. Truth: the Bookshelf captcha was not bypassed (the open NCBI LitArch FTP was used); labels come from text read by agents with a 192-row check that agreed on 189 rows.
   The 33-row CDG truth set is used for training the release ranker and is in-sample there.

## Scorer and ranker code

10. Top-1 recall penalised equivalence groups (members tied); fixed by collapsing members to one item in the scorer (`Canon`).
11. The ranker wrote equivalence-group ids that the scorer dropped, which understated the first sealed-A result; fixed in `stack.py` before block B, and the stack was rerun and rescored.
12. Coordinator analysis scripts that read score tables as text sorted scores as strings; found when a rank looked wrong and fixed before any reported number depended on it.

## Methods

13. Metabolic model: the supplement screen hung on four tasks (NDUFA1, UCP2, UGP2, SLC39A4) because HiGHS with presolve off and tolerance 1e-9 stalls on single LPs; the coordinator finished the last 30 tasks with a per-LP time limit and fallback solvers (identical to the old results to 1e-11) and quarantined 12 wrong checkpoints written by a first, buggy version of the patch.
    The cofactor-coupled model variant was rebuilt but its quality checks were stopped before finishing; it is not used in any score.
14. Metabolic model: the gene set was cut to 723 genes (inherited-metabolic-disorder and CDG genes that map to the model) for machine-load reasons, by a rule that used no truth row.
    Duplicate gene-rule patch rows (56) were merged and the 19 affected genes rescanned.
15. Accumulation module: Human-GEM has exchange reactions for intermediates and gene-free outlets that hide accumulations, so disposal was restricted and orphan reactions closed; lysosomal glycosphingolipid storage, kinetically forced accumulation (sorbitol, galactitol, oxalate) and cholesterol are not visible; a preliminary dev score was read before a residual-state fallback was added (no dev row changed).
16. MATRIX scores are a strong generic drug prior with possible train-test leakage; its 90.6 MB score table is not in this folder (hash in `SKIPPED_LARGE_FILES.tsv`).
17. PMM2 chaperone docking: 7 of 8 published enhancer papers could not be obtained (publisher 403, not bypassed) and the docking run was not completed; the triage is not validated.
18. GLM101 proteome: the channel layout was reconstructed under a pre-registration; only the treated against untreated split is identifiable, and the known-rescue correlation is not specific.
    The draft email to the authors was never sent.

## Literature check

19. Grades come from AI graders reading abstracts and trial records that a script retrieved, not from curators; evidence that lives only in full text is not seen.
20. Compound-level literature prominence could not be fetched at scale (Europe PMC was slow), so controls are of two kinds, each fixing one confounder: same compound with another CDG gene (matched on a weak proxy for gene literature volume, the number of citations in the earlier rescue map), and the same gene with a popularity-matched compound.
    The primary comparison and the decision rule were fixed before any retrieval (`litcheck/ANALYSIS_PLAN.md` hash in `litcheck/README.md`).

## Reproducibility

21. Large downloads (GeneReviews dump, ChEBI structures, MONDO, docking tools) and HTTP caches are not in this folder; the data manifests in each method folder list the sources, sizes and hashes.
22. The flux models solve linear programs whose optimal values are unique, so scores do not depend on worker scheduling beyond solver tolerance (1e-8); scores are rounded to 1e-4, and the accumulation module additionally solves every gene from a cleared basis so that its outputs are byte-identical across runs.
23. `benchmark/harness/score.py` (sha256 ffe5868f227de28c...) emits a numpy RuntimeWarning ("Mean of empty slice") in one test and whenever a method has no scored covered pair; the value is NaN as intended and no verdict is affected.
    It was left unchanged on purpose: the file's hash is recorded in the amendment record, in the freeze files of five methods and in the block B freeze, and a behaviour-neutral edit would break that audit trail.
    A later version may guard the call and be re-hashed everywhere in one step.
24. Literature check: the pre-registered primary outcome (grade E3 or higher) cannot discriminate for novel leads, because none of them has disease-level prior art; the informative result is the secondary E2 outcome.
    E2 grading is fuzzy (the rubric's "acts on the same protein or pathway step"), the graders flagged several calls as arguable, only 24 pairs were graded twice, and the grader packets show a record only if it mentions both sides in title or abstract.
    Controls match either the compound or the gene but not both; the gene-literature proxy for the swap controls (citations in the earlier rescue map) is weak.

## Hit table, atlas and pathway maps

25. Hit table: the first version of `cdg_nutrient_hits_v3.csv` (2,266 rows) dropped three flux-model leads whose library item is an equivalence group, because their ids are stored joined by ";": PGM1 and GALE with galactose and GFUS with fucose, the rank 1 flux lead of each gene.
    The defect was found while the atlas was built, when PGM1 with galactose, a textbook lead, was missing.
    `benchmark/harness/make_cdg_hits.py` now keeps such rows through their first library member; the regenerated table has 2,269 rows, the other 2,266 rows are unchanged, and the literature check is unaffected because the three rows are known or contradicted pairs, not novel hits.
26. Routes are paths in a model, found by shortest-path search and checked for mass balance.
    The check shows that the route's reactions can run together with the source consumed and the target made; it does not trace atoms, so a route can use a step that exists in the model but is not the physiological one.
    The finder bars the cases met during development (the list is in `atlas/code/modelgraph.py` and in `METHODS.md` section 7.1): leaving groups and co-substrates read as products, a phosphate exchange between nucleotides of different bases, tRNA, RNA, DNA and thioredoxin pools, conversions that Human-GEM lists only in the direction opposite to the physiological one, promiscuous side activities, and gene symbols that the model lists beside the real catalyst.
    The list is hand-written and may be incomplete; a rule is added when a reviewer or a scan of all displayed routes finds a new case.
27. Route quality was measured on 20 textbook routes that the finder was tuned on (20 of 20) and on 12 routes written before the first run (10 at first run, 11 after two fixes of defects in the test spec and in the balance check; the held-out set is small and was not re-sealed after the fixes).
    The Leloir cycle with UDP-glucose as target cannot be verified, because UDP-glucose is also the catalytic carrier of the cycle.
28. Uptake and some steps are the model's annotations: UNC93A for N-acetylglucosamine uptake and SLC17A5 (a lysosomal exporter) for sialic acid uptake, both marked with a question mark in the maps, a gap-filled uptake for lactose, and no known enzyme for ribitol phosphorylation (a gap-fill of confidence C).
    Human uracil phosphoribosyltransferase and HPRT1 acting on xanthine are barred from routes.
    The atlas states such caveats on the lead; routes that use a paralog of the deficient gene (PGM2 for PGM1) say so.
29. Roles, item classes and tiers are rules applied to the evidence records of each pair; the primary role follows a fixed priority and a pair can have several roles.
    Tiers A to E are a reading aid; the sealed test validated the ranking, not the tiers, the routes or the explanations.
    Item classes come from name rules and library labels, so edge cases follow the rules (NAD+ and UMP are classed as participants although both can be given).
    Caps lower a tier and never raise it: contradicted pairs, items that humans do not absorb intact and shared-pool cofactors without variant enrichment go to B at most; toxic or waste items, products of degradative enzymes and antiport partners go to C.
    The lists behind the caps (degradative genes, toxic items, items not absorbed, hazard notes per mineral, gene and item notes) are hand-written in `atlas/code/leads.py` and may be incomplete.
30. The standalone pages embed two fonts (EB Garamond, Public Sans, latin subsets under the SIL Open Font License, fetched from Google Fonts on 20 Nov 2026); symbols outside the subset use the system font.
31. Model review.
    A language model, not a human expert, read sampled records in four rounds (`atlas/qa/review/`: brief, packets and reports).
    Round 1 read 68 records of the first build: routes 9 wrong, 24 questionable, 12 ok and 23 without route; explanations 17 wrong, 20 overclaiming and 31 ok.
    It found steps through leaving groups and co-substrates read as products, reversed steps, wrong enzyme names, bypass endpoints that are not the limiting species, NAD+ and NADPH confusion, template caveats that misfired, and toxic items listed as leads; each class was handled by a rule (`METHODS.md` section 7).
    Round 2 read the same 68 records after the fixes plus 28 new ones: of the 68, routes 0 wrong, 14 questionable, 24 ok and 30 without route, explanations 3 wrong, 8 overclaiming and 57 ok; of the 28 new records, 1 route and 5 explanations were wrong and 2 explanations overclaimed.
    Round 3 read 38 re-check records and 49 new records after a second set of fixes: of the 38 re-check records, routes 0 wrong, 4 questionable, 17 ok and 17 without route, explanations 1 wrong and 4 overclaiming; of the 49 new records, routes 0 wrong, 3 questionable, 10 ok and 36 without route, explanations 1 wrong, 8 overclaiming and 40 ok, and 13 (27 percent) had a route, explanation or tier problem, mostly tier inflation (cobalt and iodide in tier A, family-only vitamin links and a mutarotase product in tier B) that rules now address.
    Round 4 read 22 re-check records and 49 new records after a third set of fixes: of the 22 re-check records, 13 were fixed, 8 improved, 1 unchanged and none worse (routes 0 wrong; explanations 16 ok and 6 overclaiming, four of them because a new "cannot be traced" caveat contradicted the record's own evidence); of the 49 new records, routes 1 wrong, 2 questionable, 10 ok and 36 without route, explanations 1 wrong, 5 overclaiming and 43 ok, and 12 (24 percent) had a route, explanation or tier problem (none of 5 in tier A, 4 of 14 in tier B, 6 of 16 in tier C).
    The wrong route and explanation was CAD with UDP-glucose (a sugar route through UGP2, which consumes the UTP that CAD makes); the other problems were product leads of enzymes that do not lack their product, flux-only model species, and wording.
    Over the 98 unseen records of rounds 3 and 4, 1 route was wrong, 2 explanations were wrong, 13 overclaimed and 25 records (26 percent) had some problem; the rate did not fall from round 3 to round 4 because each round found a different tail of rare cases.
    After round 4 the builder was changed once more (a depleted-pool check for CAD, a narrower untraced-adjacency caveat, a list of non-nutrient items, notes for GALE with UDP-galactose, B4GALT1 with lactose and PGAP1, the wording of the NAD pool sentence, uptake notes for every route shown, capital letters), and the reviewer has not read those changes.
    The fixes were tuned on the records that the reviewer saw, so only the new records of the last round measure what remains.
    A model reviewer shares blind spots with the builder, could not check the primary literature for some calls (it marked them unsure), and does not replace a review by a glycosylation biochemist, which is still needed before any lead is shown as more than a hypothesis.
32. A scan of every displayed route, run after round 2, found defects that the samples had not covered: supply routes of nucleotide participants (ADP, ATP, CMP) that passed through thioredoxin and RNA pools and turned a pyrimidine into a purine, a route from NAD+ to NAD+ through ADP-ribose and a ribokinase run backwards, and routes to CDP-ribitol through an aldehyde dehydrogenase assigned to a reduction.
    They are barred by rules and by tests (`atlas/tests`): pool species never link steps, a nucleotide is reached only from a nucleoside or base of its own family, AMP, ADP and ATP are energy currency without a supply route, and an item that is already the precursor of the annotated ligand has no route to search.
33. The first standalone deck referred to one figure (the PMM2, ALG6 and DPM1 volcano plots) through an address that exists only on a Claude page, so the image was missing offline.
    It was found when both pages were scanned for outside references, the figure is now a file of `atlas/deck/assets/` embedded as a data URI, and a test checks that both pages need nothing outside themselves.
34. The atlas showed the word "nan" for a gene without a function text (GNPNAT1) and an invented pathway label for a gene without a pathway category (GORAB).
    Both were found on screenshots; missing cells are now empty, the page says "not recorded", and a test checks the built data.
35. The text-overflow check of the maps and slides and the layout check of the atlas page need Chrome (`atlas/code/qa_overflow.py`, step 9 of `run_atlas.sh`; skipped when no browser is found) and are not part of the byte-identical build; the result is `atlas/qa/overflow_result.json`.
    The layout check opens the atlas at 390 and 1280 px, visits every tab, every gene page and every Other methods page (242 routes) and requires that the page does not scroll sideways and raises no script error.
    A negative control (a forced wide element) was flagged on every route.
    The look of the cards and tables was checked by eye on screenshots of the build in the light and the dark theme at 1400 px and in a frame of 390 px (the Other methods tab and a gene page), not by a test.
36. Transport and cofactor annotations are quoted from UniProt as given.
    Examples that a reviewer doubted and that were not checked against the primary papers: UDP-GlcNAc as a substrate of SLC35A2, iodide as a substrate of SLC26A2, and the experimental tag of some cofactor records.
37. The lists of the Other methods tab are the top rows of each method in its own order and nothing more.
    For the two drug stacks they are the frozen models' scores for the 198 CDG genes; the stacks were trained on development data and the 33-row CDG truth set, so pairs of that set are in-sample, and the sealed numbers beside the lists come from other genes.
    Ties share a rank and a list is cut at ten rows, so the order inside a tie is arbitrary (by library identifier); it also decides which of several tied drugs fills the last place of the D1 menu (allopurinol, which does not enter the D2 menu).
    MATRIX lists are the 20 best drugs per gene and disorder label of the v3 rescoring; 11 genes have more than one label with their own list, and the disease that MATRIX scores is often not a CDG, which the page shows.
38. The first-program results of L1000, OREVID, the two expression-reversal arms and the per-gene coverage of the target matcher were kept only in the deleted folder `repurposing_v2`.
    Compact copies with the hash of every original are in `atlas/inputs/other_methods/` (`SOURCES.tsv`): the L1000 hit table without its two text columns (3,722 rows), the 85 class results of arm A that pass the frozen filter, the OREVID rebuild and panel and the two reversal tables; the full L1000 class table, the dropped text columns and the MATRIX score table (90.6 MB, listed in `SKIPPED_LARGE_FILES.tsv`) are not in this folder.
39. The descriptions of the methods on the tab (what each does, how to read it, limits) are written by hand from the method folders and the scorer summaries; the numbers are read from the summaries by the builder and a test compares them.
    A model read the descriptions once against their sources (`atlas/qa/review_other_methods/`): it reported 1 wrong, 6 unsupported, 7 overstated and 7 ambiguous statements; each was checked against the sources and corrected or given the citation of its source file, and the corrected text was not read again.
40. Display rules of the tab are choices of the page and not of the methods: the menu threshold (half of the genes for the stacks, a quarter for MATRIX), the cut-offs of the lists (top 10 of a stack, top 20 of MATRIX, top 5 per gene of the OREVID rebuild, the supported tiers of L1000) and the sentence case of drug names that the libraries write in capitals (a name without a digit and with at least six letters; a few acronyms may look odd).
41. Headless Chrome never gives a viewport narrower than 500 px, so a window of 390 px is not a phone.
    The first version of the page check used such a window and could not see a layout defect that exists only below 500 px: long file names in the "Files in the package" lines of three Other methods pages ran out of their cards.
    The check now renders the page in a frame of the exact width, records the width that the page saw and fails when it differs, and the cards wrap long names; a negative control that restores the defect is flagged on the same three pages.
    Earlier statements that the atlas had been looked at in a 390 px window refer to a 500 px viewport.
42. The lead cards of the atlas showed the PMID of the blinded literature check as "(PMID nan)" for the 87 leads of grade E0 and as "(PMID 38063077.0)" for 9 of the 15 leads that have a PMID.
    The value came from a table cell that the builder copied as text.
    It was found on 21 Nov 2026 while the PMIDs were being linked; the earlier checks looked at layout and routes and not at the text of the cards.
    The builder now reads the cell as a PMID, a PMC identifier or nothing and stops on any other text, and a test checks the built data.
43. The links to sources (tab Sources, the Sources slides, the line "Papers and data" under the footer of 36 slides, and the chips on gene, lead and nutrient pages) were checked on 2026-11-22.
    The 99 curated sources (methods, databases, datasets, gene-list sources) and the 239 papers and trials were resolved through Crossref, PubMed, Europe PMC, ClinicalTrials.gov, GEO and PRIDE; the 266 checks of the curated sources gave 263 ok and 3 blocked (CTD, Europe PMC and OMIM refuse scripted requests and open in a browser).
    A checked link means that the identifier resolves and that the title is the one in the table; it does not show that the paper supports the sentence next to it.
    For the nine established or partly explored shortlist pairs and the 16 records of the blinded literature check the claim was read against the title, and for the flux model rows and the target matcher rows against the abstract; for the other shortlist links only the titles of the weaker links were read (`atlas/inputs/sources/LITERATURE_CHECK.md`).
    The texts "used for" and "version used" of the curated sources are ours, tied to files of the package by hand, and the owners of the sources have not seen them.
    Links can die after the check date; the commands that repeat it are in `atlas/inputs/sources/README.md`.
44. Some papers that the shortlist names do not support the pair that names them, and its own text says so.
    Examples are the class-level PMM2 papers in the caveats of P44 (PGM1 with glucose-1,6-bisphosphate), the papers judged off target for P21 to P24 and P17, and the docking study that is contrary evidence for P33.
    The Sources tab tags every paper with how the shortlist names it for the pair (cited in the summary, listed but not cited in the summary, named in the notes only, contrary evidence) and shows the pair's own summary above its papers; the lead cards show that summary with its links.
    Two papers that the signed-regulator rows of the target matcher cite do not support the kinase that the row names: PMID 10806197 is about protein kinase A and not protein kinase C (the GFPT1 rows), and PMID 15378030 is about PAK1 and not PKN1 (the PGM1 rows).
    The databases carry the mismatch: OmniPath lists PRKCA as the kinase of GFPT1 serine 205 under the first PMID (PhosphoSite lists PRKACA for the same residue), and HGNC gives PAK1 as an alias symbol of PKN1, the second kinase that OmniPath lists for PGM1 under the second PMID.
    One of the nine papers that rows of the extended Human-GEM patch cite is weaker than its abstract suggests: PMID 41075780 calls UNC93A a candidate transporter of N-acetylglucosamine in its published abstract, while its author manuscript shows the uptake by isotope tracing in cells that overexpress UNC93A, and UniProt cites it as experimental evidence.
    A preprint that the atlas cites for GNPNAT1 (PPR107934) is the fungal Gna1 work of Aspergillus fumigatus, and its published version is PMID 32341126.
    The notes on single papers are in `atlas/inputs/sources/literature_cautions.csv` and are shown under the paper.
45. The identifier chips on gene pages have limits.
    The OMIM numbers are read by pattern (six digits) from the free text of the phenotype column of the gene universe; 137 of 198 genes have at least one.
    They are the phenotype records that the gene-list sources give for the gene, including phenotypes that are not CDG (POGLUT1, for example: limb-girdle muscular dystrophy and Dowling-Degos disease), and OMIM refuses scripted requests, so these links were not fetched.
    The CTD gene-page links follow the pattern of CTD (the NCBI Gene id) and could not be fetched either, because CTD answers scripts with a redirect that has no target.
    The HGNC, NCBI Gene, Ensembl and UniProt identifiers of all 198 genes agree with their HGNC records, and the 47 Mondo identifiers are current terms of the OLS4 service (`atlas/inputs/sources/gene_id_check.csv`).
46. The numbers `[@N]` of `shared/cdg_benchmarks.csv` and `shared/cdg_candidates_ranked.csv` index the reference ledger of the portable release (320 entries, `reference_ledger.json` in the portable release of the first program, `cdg_portable_software_v1.zip`, which stays in the authors' archive and is not part of this repository), not the list at the end of the integrated assessment, which has 107 entries with other numbers; a reader who looks `[@52]` up in the assessment finds the wrong paper.
    The papers behind the truth-set rows in the atlas come from the ledger; `atlas/inputs/sources/reference_ledger_subset.csv` keeps the 65 entries that the tables cite, so that the list can be rebuilt without the archive.
    Of the 76 reference links of the truth-set tables, 16 are web pages without a DOI (12 drug labels, the EMA page of Zavesca, a conference abstract book and two EU trial register pages); they are not in the Sources tab, and candidate C08 (ibuprofen for MAN1B1) has only such references.
47. The source tables were given to an independent model reviewer (`atlas/qa/review_sources/`) to check the versions and uses against the text of the package, the bibliographic data against Crossref, PubMed and the other services, and the papers that the slides, the shortlist and the cautions rely on against their abstracts.
    The reviewer returned 41 items; 38 were confirmed and 3 were confirmed in part, and each was acted on in the tables, the pages or the documents.
    Of the eight hand-written notes on single papers, two were wrong (PMID 41075780 and PMID 18216183, both judged from the abstract alone) and one claimed more than the registries show (PPR789668); they were corrected or dropped.
    The report as it came back is `atlas/qa/review_sources/report.txt`, and what was checked and changed for each item is `atlas/qa/review_sources/RESPONSE.md`.
    The reviewer is a model: it is not an expert in the fields behind the papers and read abstracts, not full texts, in most places; no author of a source has seen the tables.
48. Small inconsistencies in documents that the package keeps as a record; they were left as they are.
    `truth_v2/LIBRARY_RULES.md` says that the library rules read the gene column of Table 1 of Hoytema van Konijnenburg et al. 2021, while `truth_v2/README.md` and `truth_v2/scripts/build_universe.py` use the gene column of Table 2; the code is the record.
    Five statements of the earlier shortlist (`validation_package/inputs/shortlist.csv`) cite papers that do not show what the statement says: two in P34, one in P38 and one in P44, and the line "none found in the screened records" of P36, which omits two reports of patients who did not respond.
    The atlas shows a note under each of these pairs (`atlas/inputs/sources/pair_notes.csv`) and a sixth note under P15 (PMM2 and ADP-mannose), whose level E5 is the level of the mannose-1-phosphate replacement concept and not of ADP-mannose, as the caveats of the shortlist itself say; the shortlist file was not changed.
49. The Confidence tab (`METHODS.md` section 12) is a reading aid built on benchmarks that have limits.
    The published numbers were read from single papers on 22 Nov 2026: the full text for TxGNN, abstracts and a README for the others, and the documentation for MATRIX, whose platform paper could not be read and for which no performance number was found.
    The OREVID numbers and the re-run of TxGNN come from one single-author preprint that is not peer reviewed and that was written by the author of a competing method.
    The TxGNN result of this programme is for a refit of the architecture, because the official weights could not be downloaded, and it says nothing against the authors' model.
    A rung says what a test has shown on non-CDG disorders; for CDG itself there are only the blinded literature check and the descriptive 33-row truth set, and no method was tested at the bench or in patients.
    The weighing rule was not tested: it uses tiers, roles and evidence levels that were written by rules or taken from the earlier shortlist, and no expert has read them.
    The other five flagged statements of item 48 do not change the weighing, because the truth set already gives the pairs P34 and P36 their evidence and the grades of P38 and P44 are E2.
    The gene-level shares are computed from the pair files of the sealed blocks, and the scorer itself reports recall per true treatment.

## Changes made on 7 Dec 2026: the public site serves only the latest version

On 7 Dec 2026 the owner of the repository decided that the public site serves only the latest version, and that the pages and tables of earlier versions stay in the repository and are no longer served.
This is a change of a requirement and not the repair of a failing check: every check named here passed before the change and passes after it, and none was loosened to make another pass.
These changes touch `atlas/tests/test_repository.py`, `MANIFEST.sha256` and this file only.
No table, row, rank, score, source check or frozen file changed.

1. The atlas, the deck and the five tables of version 3 that were served from `standalone_reports/` are now in `site_v6/served/`, byte for byte, and nothing in that folder is served.
2. The addresses `/atlas` and `/deck-v3` and the names of those seven files will send a reader to the latest version.
3. `test_standalone_reports_equal_the_atlas_dist` reads the same seven files in `site_v6/served/` and requires of each exactly what it required before, that it is byte for byte the file of `atlas/dist/`.

The redirects described above went live on 7 Dec 2026, when version 7 was published and `standalone_reports/` came to hold the pages of the latest version only.
Every file this package once served is answered by one of them, which `site/tests/test_site.py` checks.
