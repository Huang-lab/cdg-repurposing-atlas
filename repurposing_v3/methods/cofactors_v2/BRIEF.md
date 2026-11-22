# Brief: cofactor, vitamin, metal and transport sweep v2 across the gene universe

Read `shared/COMMON_BRIEF_V2.md` and `shared/SPEC_BENCHMARK_V2.md` first.
The first-program method is in `cofactors/` (read `README.md`, `PROTOCOL.md`, `SCOPE_DECLARATION.md`, `code/`, `results/`; do not modify it).
Copy what you need into `cofactors_v2/` (code and cached data, not virtual environments).

## Goal

Turn the annotation sweep into a scored, general method: for any gene in the universe, rank every cofactor, vitamin, metal and transported nutrient in `L_nutr` by how likely supplying it helps a loss-of-function disorder of that gene.
You may use the CDG truth (`shared/truth_set.csv`) and, once it exists, `shared/truth_v2_dev.csv` freely to design and tune, but you must log every rule that was motivated by a particular truth row (`MOTIVATED_BY_TRUTH.csv`) and prefer general rules.

## Stage 1: improve the evidence layers (does not need the library or the external truth)

1. Extend the UniProt, ChEBI and CTD extraction from the 198 CDG accessions to every gene in the universe (`shared/library_v2/gene_universe.csv` once it exists; before that use the union of Human-GEM genes in `metabolic/data/` and the CDG genes).
   Batch the UniProt REST calls, cache every response, record release numbers.
2. Direction: for loss-of-function genes the compatible action is to supply or enhance.
   Apply one documented rule to the direction-unresolved rows of the first program (DHDDS, NUS1 and the others listed in its KNOWN_DEFECTS) and report how many hits change.
3. New evidence layers that make "limiting" more than "listed":
   a. Km-mutant likelihood: for each cofactor-binding site annotated in UniProt, the fraction of the gene's disease-associated missense variants (UniProt natural variants with a disease annotation; ClinVar pathogenic missense via the NCBI public FTP or Europe PMC annotations if open) that lie within or next to the binding residues (sequence window, and 3-D distance from AlphaFold or PDB models when available; cache structures).
      The idea: variants that weaken cofactor binding are the ones that high-dose cofactor can rescue.
   b. Cofactor-pathway genes: genes whose reaction produces, transports, recycles or activates a cofactor (for example biotinidase, holocarboxylase synthetase, riboflavin and thiamine transporters, FAD synthase, thiamine pyrophosphokinase, B12 processing, folate transport and metabolism, CoQ biosynthesis, NAD salvage, pyridoxal phosphate metabolism, metal transporters and chaperones).
      Link them to the cofactor, its precursor vitamin and its salvage precursors through Rhea or UniProt catalytic-activity annotations and ChEBI relations.
   c. Product-side evidence: nutrient-like products of the gene's reaction (for example serine for PHGDH, creatine for GAMT) as `product_replacement` candidates, using Rhea reaction participants and the ChEBI families of `L_nutr`.
   d. Safety flags (narrow therapeutic index metals, known toxic doses): curated list with sources, not used for ranking.
4. Write `PROTOCOL_V2.md` (rules and score formula) and the unit tests for the new rules.

## Stage 2: scoring (needs the frozen library; use dev truth for tuning)

1. Score every (gene, `L_nutr` member) pair with a transparent additive score: evidence tier of the first program, plus the new layers, with weights chosen on dev by leave-one-gene-out (report the weights and the dev numbers with and without tuning).
   Pairs with no evidence are not listed (tied at the minimum).
2. Deliver `results/scores_long.csv.gz`, `results/scope.json`, `results/hits.csv` (CDG genes, first-program schema, now with a `limiting_evidence` note), run `shared/harness/score.py` on dev for `results/benchmark_dev.csv`, and report the contribution of each new layer to dev recall.
3. Freeze (`PROTOCOL_FROZEN.json`, `FREEZE_STATEMENT.md`) and `SendMessage` to `main`.
   You may not change anything after the freeze.

When Stage 1 is done and the library is not yet frozen, send `main` a short message and stop; the coordinator will resume you.

## Notes

- CTD terms: citation, hyperlink, notifying CTD and periodic access to publications apply to any publication; note them in the README and do not contact CTD.
- Expression-only CTD records are noise for this purpose (the first program found 329 of 433); keep them as the lowest tier and say so.
- Reproducibility: `run_all.sh`, pinned environment, caches, tests from a clean copy.
- Time-box Stage 1 to about 3 hours and Stage 2 to about 2 hours of wall time; report what you did not reach.
