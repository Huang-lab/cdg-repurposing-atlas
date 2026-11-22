# Standalone reports (22 Nov 2026)

Each HTML file is self-contained: data, styles, fonts and script are inline, so it opens from disk in any current browser, with no network.
The links to sources (papers, databases, trials) open in a new tab and need a network; nothing else does.

| File | What it is |
| --- | --- |
| `index.html` | The landing page of the review page that Vercel serves at `/` (`../vercel.json`): what the pages are, how to review them and what to check |
| `CDG_nutrient_atlas.html` | The nutrient atlas for 198 CDG genes, with pathway maps, the top results of the other methods and the sources |
| `CDG_results_review.html` | The results deck, 76 slides |
| `cdg_nutrient_atlas_leads.csv` | The atlas table (2,269 rows), the file behind the button "Download table (CSV)" |
| `cdg_other_methods_top_results.csv` | The 8,589 rows of the tab Other methods |
| `cdg_sources.csv` | The 99 methods, databases and datasets and the 239 papers and trials behind the leads, with version, use and link check |
| `cdg_method_confidence.csv` | The 13 methods with their rung of the benchmark ladder, the numbers of their sealed test and what a top hit means, the file behind the button of the tab Confidence |
| `cdg_compound_weights.csv` | Every compound of every gene with its group of the weighing (weigh most, next, least, evidence against), its evidence and the methods that name it (5,498 rows) |

## The atlas

Eight tabs, in this order.
- Findings: what the evidence supports, grouped by mechanism, and a guide to the tabs.
- Genes: every lead of one gene with its pathway map, the papers behind it, the top results of the other methods for that gene and links to the gene's records (HGNC, NCBI Gene, Ensembl, UniProt, CTD, OMIM, MONDO).
- Nutrients: one nutrient across genes, with its safety limit.
- Routes to precursors: how the main glycosylation donors are reached from supplements.
- Other methods: the top results of the drug stacks, the target matcher, MATRIX, the accumulation module, the flux model, L1000, OREVID and expression reversal, each with its sealed-test verdict and a Sources card.
- Confidence: how much to trust a top hit. The benchmark ladder of every method, the sealed test in charts (the share of true treatments in the top k with 95% intervals, the right gene's list against another gene's list, the gates), one card per method with what a top hit means, what the papers of the methods report (17 results with their sources) and the rule that orders the compounds of a gene. Every gene page opens with that order under "Which compound to weigh first".
- How it works: the ranker, the test, the maps and their limits, with the grades of the prior-art check explained.
- Sources: every method, database, dataset and paper with the version used, what it was used for and where it is used; searchable.

The button at the top right saves the table of the open tab: the leads, the rows of the open method, the sources or the methods of the Confidence tab; the weights of every compound of every gene are saved by the button of the weighing card.

## The deck

Contents are on slide 2; the sections are Overview, Evidence, SLC35A2 review, Computation and TxGNN, Alternative methods, How it works (9 slides), Sealed validation, Other methods (8 slides), Confidence in hits (6 slides), Keep, discard, fix, Build next, Appendix and Sources (11 slides).
Under the footer of 36 slides a line "Papers and data" links the sources of the slide; the footer itself names the files of the package.
Keys: arrows or space to move, g for the overview grid, f for full screen; print or save as PDF gives one slide per page.

## How to read it

Every lead is a hypothesis for the bench, never a recommendation.
Pathway maps are routes in a model (Human-GEM v2.1.1 with the CDG extension), not measured flux.
Roles, routes, tiers and explanations were written by rules from public annotation.
A language model read samples of them in four rounds (194 records) and its findings became rules, but no expert has read them; what remains is listed in `../repurposing_v3/KNOWN_DEFECTS.md` item 31.

None of the methods on the Other methods tab passed the sealed test as a gene-specific ranker.
Several of them rank the true treatments of other disorders far above chance, but mostly through a menu of drugs that tops nearly every gene, so read their lists as menus and hypotheses (`../repurposing_v3/KNOWN_DEFECTS.md` items 37 to 41, `../repurposing_v3/METHODS.md` section 10).

The Confidence tab and the weights are a reading order built on the benchmarks, not a score that was tested (`../repurposing_v3/METHODS.md` section 12, `../repurposing_v3/KNOWN_DEFECTS.md` item 49).
No method was tested prospectively, at the bench or in patients; one method, the nutrient ranker, showed gene-specific skill on sealed data of other disorders, and for CDG itself there are only a literature check and a descriptive truth set.

A link was checked on 2026-11-22 by an identifier lookup and a request to the page; that shows that the identifier resolves and that the title matches, not that the paper supports every sentence next to it.

## Rebuild

The builder, the pinned environment, the tests, the inputs and the source tables are in `../repurposing_v3/atlas/`; `bash atlas/run_atlas.sh` rebuilds the HTML files and the tables byte for byte.
`../repurposing_v3/METHODS.md` describes every method in prose and `../repurposing_v3/REFERENCES.md` lists the sources as text.
