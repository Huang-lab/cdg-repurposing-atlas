# Benchmark v2: what "the approach works" means

Version 1.0, written by the coordinator on 19 Nov 2026, before any v2 method was scored.
Every method builder and the scorer follow this document.
If something here is ambiguous, ask the coordinator before acting, and never resolve it by looking at sealed labels.

## 1. Why this exists

The user allows methods to be tuned on the known CDG answers, and accepts high recall.
Evidence of skill must therefore come from data that the method builder never saw.
This document fixes that evidence standard before any v2 method is scored.

## 2. Data roles

| Role | Content | Who may read it |
| --- | --- | --- |
| dev | the 33 CDG rows (`shared/truth_set.csv`) plus the open gene-level share of the external truth (`shared/truth_v2_dev.csv`) | every method builder, freely, for building and tuning |
| sealed A | a second gene-level share of the external truth | the coordinator only; scored once per frozen method |
| sealed B | a third gene-level share | the coordinator only; used for revised methods and for the final combined ranker |

- The split is by gene: all pairs of one gene go to the same role.
- CDG genes (`shared/cdg_gene_universe_v2.csv`) are never in a sealed set.
- The split is seeded, stratified by mechanism class, and made by the coordinator after the truth builder has finished.
- The SHA-256 of each sealed file is written to `shared/SEALED_HASHES.txt` before any v2 method is frozen.
- Sealed files live outside every agent workspace.
  Do not look for them.
  If you ever see a file that lists truth labels for genes that are not in your dev files, stop reading it and tell the coordinator.

## 3. Universe, library and truth schema

- `shared/library_v2/gene_universe.csv`: every gene a method may score.
  It is built without reference to any treatment label (CDG genes, all Human-GEM genes, genes of inherited metabolic disorders).
- `shared/library_v2/L_nutr.csv`: interventions that can be supplied as a nutrient, vitamin, cofactor, metal, amino acid, nucleoside, sugar or other endogenous metabolite.
- `shared/library_v2/L_drug.csv`: approved or clinical-stage small-molecule drugs.
- Both libraries are frozen (with SHA-256 in `LIBRARY_FROZEN.json`) before any truth pair is collected, so that the library cannot be shaped by the answers.
  A truth intervention that is not in a library is recorded as out of library, and counts against coverage.
- Intervention ids are `N:<n>` for L_nutr and `D:<n>` for L_drug, as defined in the library files, with ChEBI, PubChem CID, ChEMBL id and InChIKey columns for mapping.
- Truth schema (`truth_v2_*.csv`): `truth_id, gene, disorder, disorder_ids, intervention, intervention_id, library, intervention_class, mechanism_class, label, evidence_level, direction_of_disease_mechanism, source, quote, notes`.
  - `label`: `positive_strict` (evidence levels 1 to 3: trial, cohort, case-control), `positive_weak` (levels 4 to 5: case report, expert opinion), `contraindicated` (a restriction or a substrate known to be harmful in that disorder, for example galactose in GALT deficiency), `symptomatic` (not mechanism-matched, excluded from primary metrics), `no_benefit` (tested and failed).
  - `mechanism_class`: `product_replacement_or_bypass`, `cofactor_or_vitamin_responsive`, `substrate_reduction_or_blocking`, `detox_or_scavenger`, `chaperone_or_stabilizer`, `transport_or_uptake_support`, `other`.
- Primary metrics use `positive_strict` plus `positive_weak` together, and report `positive_strict` alone as a sensitivity analysis.

## 4. What each method must deliver

In the method's own directory:

- `results/scores_long.csv.gz` with columns `gene, intervention_id, score, direction_ok` (and any extra columns, which are ignored by the scorer).
  - `score`: higher means more likely to be a treatment for the disorder caused by loss of function of `gene` (unless a gene's mechanism is declared otherwise in the universe file).
  - `direction_ok`: yes, no or unresolved, informational only.
  - List every pair the method can score, not only hits.
    A pair that is not listed is treated as not scored and tied at the minimum score.
- `results/scope.json`: `{"genes_file": "universe_genes.txt", "libraries": ["L_nutr"|"L_drug"], "mechanism_classes": [...], "notes": "..."}`.
  `genes_file` (path relative to `scope.json`) lists, one HGNC symbol per line, every gene the method attempted, including genes for which it produced no score.
  A truth pair counts as covered only if its gene is in this list, so genes that the method cannot handle must not be listed.
  The scope is fixed in the protocol freeze and cannot be changed after sealed labels are scored.
- The scorer is `shared/harness/score.py` (run it with `python -I` in its own environment; `requirements.lock.txt` is next to it).
  By default an unlisted pair ranks below every listed pair, and a listed pair that ties with others gets the mid-rank.
  A method that wants to rank a pair with negative evidence below "no evidence" (for example an inhibitor of a loss-of-function gene) declares `"unlisted_score": <number>` in `scope.json`: unlisted pairs then tie at that score, and listed pairs with a lower score rank below them.
- Forms of one intervention (`shared/library_v2/equivalence.csv`: sugar anomers and open-chain forms, salts and hydrates of a trace metal) are one item for the scorer: the group gets the best score of its members, counts once in the library size and in ranks, and a truth row may point at any member.
- `results/hits.csv` in the schema of `shared/COMMON_BRIEF.md` for the CDG genes (top hits with evidence notes).
- `results/benchmark_dev.csv` produced by running the shared scorer on the dev truth.
- `PROTOCOL_FROZEN.json` (section 7).
- `README.md` with exact commands, environment lock, data sources with retrieval dates, assumptions and limits.

## 5. Metrics (computed by `harness/score.py`)

Let L_m be the library partition(s) in the method's declared scope.
A truth pair is covered if its gene is in the method's universe and its intervention is in L_m.

1. Coverage: covered positives divided by all positives (both reported, and by mechanism class).
2. Within-gene percentile of a covered positive: `pct = (n_greater + 0.5 * n_equal) / |L_m|`, where `n_greater` counts library items with a higher score for that gene, and `n_equal` counts items with an equal score including the item itself.
   Unscored items sit at the minimum score.
   A unique top rank gives about 0, and a fully tied list gives 0.5 (chance).
   The mean over covered positives is MPR.
   "AUC-equivalent" is `1 - MPR`.
3. Top-k recall among covered positives for k = 1, 5, 10, 25 and 100, with the pessimistic tie rule (hit only if `n_greater + n_equal <= k`), and the random expectation `k / |L_m|`.
4. Gene-shuffle null: for the covered positives, replace the score vector of each pair's gene by that of a random other covered gene (10,000 permutations, fixed seed) and recompute MPR.
   The one-sided p-value is `(1 + #{null <= observed}) / (1 + N)`.
   This tests for gene-specific information, so a method that proposes the same popular nutrients for every gene gains nothing.
5. Popularity baseline: score of an intervention = the number of distinct dev genes that have it as a positive (dev truth only).
   Evaluated on the same covered pairs and the same library.
6. Adjacency baseline (`shared/library_v2/baseline_adjacency.csv.gz`, built independently of every method): 1 if the intervention is a substrate, product or cofactor of an enzyme encoded by the gene (Human-GEM or UniProt), else 0.
7. Paired difference per gene (method pct minus baseline pct, averaged over a gene's positives), with a gene-level bootstrap (10,000 resamples) for the 95% interval and a one-sided p-value.
8. Contraindicated discrimination: for covered contraindicated pairs, a one-sided Mann-Whitney test that their pct is higher (worse) than the covered positives' pct, when at least 8 contraindicated pairs are covered.
9. Intervals for MPR and top-k come from the same gene-level bootstrap.

## 6. The gate

A method is judged on sealed A, for the pairs in its declared scope.

- G1 power: at least 20 covered sealed-A positives.
  Otherwise the verdict is `inconclusive (power)`, and only descriptive numbers are reported.
- G2 skill: MPR below 0.5, gene-shuffle p below 0.01, and the upper 95% bound of MPR below 0.5.
- G3 beats the baselines: paired difference against the popularity baseline below 0 with one-sided bootstrap p below 0.05, and the same against the adjacency baseline.
- G4 enrichment: top-10 recall at least three times the random expectation.
- G5 safety: contraindicated pairs rank worse than positives (section 5, item 8), when assessable.

Independence caveat: a method that learns from drug-disease indications or from the literature (for example MATRIX, OREVID, any knowledge-graph model or text-mining method) may have seen the sealed pairs during training.
Such a method must state what its training data contained, and a pass is then labelled "possible train-test leakage", not "validated".
Mechanistic methods (metabolic model, cofactor annotation, docking) are not affected, but a rule that was written because of a particular truth row must be listed in the method's `MOTIVATED_BY_TRUTH.csv`.

Verdicts: `validated` (G1 to G5 met or not assessable), `partly validated` (G1 and G2 met, G3 or G4 not met), `not validated` (G1 met, G2 not met), `inconclusive (power)`.
Per-class numbers are descriptive unless a class has at least 20 covered positives of its own.
A method that is `not validated` is reported as such, and its hits are not recommended.

## 7. Freezing and scoring discipline

1. Build and tune freely on dev.
   Prefer leave-one-gene-out or cross-validation on dev when choosing settings, so that the dev numbers are not pure in-sample.
2. When satisfied, write `PROTOCOL_FROZEN.json` with: method name and version, UTC time, SHA-256 of every code file, of the config, of the environment lock, of the input data manifest and of `scores_long.csv.gz` and `scope.json`, and the exact command that regenerates the scores.
   Also write `FREEZE_STATEMENT.md`: "No sealed label was read or requested".
3. Send the coordinator one message that the freeze is done, then stop changing anything.
4. The coordinator scores the frozen scores on sealed A, once, and shares the result.
5. If the method is revised after seeing the sealed-A result, the revised protocol is a new version, frozen again, and scored on sealed B only.
   The sealed-A result of the earlier version stays in the record.
6. The final combined ranker is trained on dev only and scored on sealed B (and A as a secondary).

## 8. Reproducibility rules (apply to everything)

- Pinned environment (uv lock or requirements with hashes where practical), fixed seeds, no network access in the scoring step after data are fetched.
- A data manifest with source URL, retrieval date, size and SHA-256 for every downloaded input.
- `run_all.sh` that rebuilds results from the manifest; test it from a clean copy before reporting.
- Deterministic outputs where possible; where not, state the tolerance and the seed.
- Every deviation from the plan is logged in `DEVIATIONS.md` with the reason and the time, and none may be chosen by looking at a sealed result.

## 9. Blinded literature check (after methods are frozen)

- Take each validated or partly validated method's top 10 novel (not in any truth file) pairs per CDG gene.
- Add matched random pairs (same gene, intervention matched on popularity decile in L).
- Strip provenance, shuffle, and have an independent grader assign the prior-art grade (E0 to E5, `evidence/` rubric) without knowing which pairs are method hits.
- Compare the share of E3 or higher between method hits and matched random pairs (Fisher exact, with a gene-level bootstrap).
  A hit list with no enrichment over random pairs is reported as such.

## 10. Amendment 1 (20 Nov 2026, written after sealed block A was used and before sealed block B was scored)

What happened: scoring a stack whose ranking was essentially the popularity prior with a vanishing gene-specific term returned "validated", because the gene-shuffle p-value was tiny while the gain was about zero.
The gates in section 6 therefore needed an effect-size floor, and the mean percentile rank is insensitive to improvements at the top of the list, so a secondary endpoint is added.
The earlier verdicts on sealed A stay in the record; the amended gate is applied to A as an exploratory re-evaluation and to B as the confirmatory one.

- Floor: `MIN_GAIN = 0.02` (two percentile points).
- G2 (skill) additionally requires a gene-specific gain of at least `MIN_GAIN`, that is the mean of the gene-shuffle null minus the observed MPR (point estimate); the original conditions (MPR below 0.5, shuffle p below 0.01, upper 95% bound of MPR below 0.5) stay.
  A first draft of this amendment compared the upper bound with the null; it was corrected the same day, before sealed block B was scored, because it penalised stacks whose popularity prior already strengthens the null.
- G3 (beats the baselines) requires a mean paired difference of at most `-MIN_GAIN` against each available baseline, with one-sided p below 0.05.
- Secondary endpoints are reported for every method and baseline: paired differences in mean reciprocal rank (mid-rank for ties), in top-10 recall and in top-25 recall, bootstrapped over disorder clusters.
- G3b: a mean reciprocal rank at least `MIN_GAIN` above the popularity baseline with one-sided p below 0.05.
- Verdict ladder: `validated` (G1 to G5 as amended), `validated on the secondary endpoint (MRR against popularity)` (G1, G2, G3 against adjacency, G3b, G4, G5), `partly validated` (G1 and G2), `not validated`, `inconclusive (power)`.
- Reporting rule: the top-10 and top-25 recall differences against popularity are always shown next to the verdict, because a prior over the usual suspects (vitamins, cofactors, a few amino acids) already reaches a high top-10 recall on this literature.

Amendment 1b (20 Nov 2026, also before sealed block B was scored): the stack without MATRIX was still labelled "validated" on sealed A, although its gene-specific gain probably came from a few pairs where the target matcher fires.
G2 therefore also requires robustness to any single disorder cluster: the gain computed after leaving out each cluster in turn (jackknife) must stay at or above `MIN_GAIN / 2` (0.01).
The per-pair gain is the expected gene-shuffle percentile (mean over genes of other clusters) minus the observed percentile.

Amendment 1c (20 Nov 2026, before sealed block B was scored): the drug-side stack without MATRIX passed amendment 1b although two disorder clusters (CFTR modulators and the KATP channel group) carried all of its gene-specific gain.
G2 therefore also requires that the gain stays at or above `MIN_GAIN / 2` after dropping the two clusters that contribute most to it.
The verdict labels remain a summary; the scoreboard also reports in how many clusters a method shows gene-specific gain.

## 11. Amendment 2 (20 Nov 2026, written before sealed block B was opened or scored)

This amendment fixes how sealed block B is used.
It was written by the coordinator after sealed block A had been scored for the individual methods and for the first combined ranker, and before any file of block B was opened, scored or inspected.

1. Status of the blocks.
   Block A is spent: it was scored for several methods and for the first combined ranker, and it was used for Amendments 1, 1b and 1c.
   Block B has not been read, scored or inspected by anyone.
   Only the frozen combined rankers listed in item 2 are scored on B, once each.
   No individual method is scored on B; each keeps its sealed-A verdict.
2. Rankers scored on B (all frozen and hashed before B is opened).
   - N1, primary, L_nutr: the features of the first combined ranker (cofactors_v2, popularity prior, contraindication prior, adjacency flag), trained on dev only.
     This is the ranker already scored on block A (verdict there: partly validated); N1 is its replication on fresh data.
   - N2, secondary, L_nutr: the features of N1, trained on dev plus block A.
   - N3, secondary, L_nutr: the features of N1 plus metabolic_v2, trained on dev only.
   - D1, exploratory, L_drug: target matcher and accumulation_v2 with the two priors and the adjacency flag, trained on dev only.
   - D2, exploratory, L_drug: D1 plus MATRIX, labelled "possible train-test leakage".
   The verdict of the nutrient partition is the verdict of N1.
   N2, N3, D1 and D2 are reported with the same metrics and cannot replace the verdict of N1 after B has been seen.
3. Why N1 does not contain metabolic_v2.
   The rule is that the primary ranker contains only methods whose sealed-A verdict is `partly validated` or better.
   metabolic_v2 was frozen on 20 Nov 2026 (63 hashes verified) and scored once on block A: verdict `not validated` (gene-specific gain +0.015, +0.000 after dropping the two most influential disorder clusters, top-10 recall 0.015).
   N3 is the pre-registered test of whether it adds value inside a combined ranker.
   The target matcher, MATRIX and accumulation_v2 have verdict `not validated` and are drug-side; they enter only the exploratory L_drug rankers.
4. Baselines on B.
   The popularity baseline of a ranker is computed from the same training clusters as that ranker (dev for N1, N3, D1, D2; dev plus A for N2).
   The adjacency baseline is unchanged.
   The gate, the secondary endpoints and the verdict ladder are those of section 6 and Amendments 1, 1b and 1c.
5. Release model.
   After the block B results are recorded, the release ranker for L_nutr is refit on dev, A and B with the feature set of N1 and the same selection procedure for C, and it produces the CDG hit list.
   The release model is not scored on any block.
   Its evidence is the block B verdict of N1.
6. Methods revised after this point are new versions with no sealed evidence and are labelled `untested`.
