# What changed from v3 to v4, and what that means

This file lists the changes between `repurposing_v3/` and `repurposing_v4/` in plain English.
For each change it says why it was made, what it did to the results and what it cost.
Every figure comes from the scorer outputs in `repurposing_v3/benchmark/results/` and `repurposing_v4/benchmark/results/`.
This work is for non-commercial research use only, and every lead is a hypothesis for the bench and never a recommendation.

## In one minute

- v4 is a separate package.
  No frozen file of v3 was edited to make it, so every v3 hash and verdict still stands.
  After the review of 28 Nov 2026 the wording of the v3 atlas and deck and one item of `repurposing_v3/KNOWN_DEFECTS.md` were corrected (`KNOWN_DEFECTS.md` of v4, corrections 5 and 23).
- v4 narrows the drug side to approved human drugs, cleans the nutrient list, adds four new engines for the drug side, replaces the combined ranker with one that cannot learn the sign errors that v3 learned, and adds a second sealed test (block C).
- It widens mechanistic drug coverage of the 198 CDG genes from 10 genes to 66.
- It does not clearly beat v3 on every test.
  The popularity table is a stronger rival in the approved-drug library, the nutrient ranker lost gene-specific skill while gaining safety, and block C (scored once, but not blind) holds no metabolic disease, so it says little about the engine that produces almost all mechanistic CDG leads.
- Most mechanistic CDG leads come from rules that hit a true treatment for 1.5% of the pairs they scored on other diseases (`KNOWN_DEFECTS.md` item 29).

## Side-by-side

| Topic | v3 | v4 | Why it changed |
| --- | --- | --- | --- |
| Drug library | 11,155 drugs of every development stage | 4,355 items taken as approved human drugs (4,375 catalog rows after merging 20 duplicate forms; 3,321 rows have a ChEMBL 35 `max_phase = 4` record, 958 come from the v3 library or the Drug Repurposing Hub, 96 are approved only through a skeleton match) | A lead for the bench should be a drug that already has a human safety record. |
| Nutrient library | 1,572 nutrients, cofactors and metals | 1,045 items (1,078 catalog rows) after removing 544 endogenous lipid and nucleotide conjugates that cannot be given as a supplement | The v3 list held items nobody can supplement. |
| Drug engines | The v3 drug-side engines (flux, target, graph, docking, MATRIX); none was validated; mechanistic drug leads for 10 CDG genes | Four new engines: metabolic network, target and chaperone match, pathway suppressor, paralog and transcript change | v3 found no drug-side method that passed. |
| Combined ranker | An unconstrained logistic regression. It could learn that "was contraindicated elsewhere" helps a drug, and it could turn a tiny negative weight on a sparse engine into a large penalty | A ranker that must put true treatments above unlabelled items above contraindicated items, with sign limits: engine weights cannot be negative, contraindication penalties cannot be positive, the popularity weight is capped at 0.8 | v3 buried textbook CDG bypasses (mannose for `MPI`, galactose for `PGM1`, fucose for `GFUS`, uridine for `CAD`) when trained on development data only. |
| Safety | The v3 nutrient rankers failed the safety gate on block B (`p` from 0.15 to 0.55); the v3 drug stacks `D1` and `D2` passed it (`p = 2.4e-05` and `0.000286`) | The CDG tables leave out oncology (`L01`) and immunosuppressant (`L04A`) classes, uncoded oncology agents, poisons, withdrawn drugs, veterinary and pesticide entries, topical antiseptics and insecticides, and skeleton-only matches (641 library rows excluded), plus non-supplementable endogenous intermediates in Track B, and boxed warnings are flagged | A hypothesis list should not lead with a drug nobody would give, and the nutrient ranker had to stop ranking contraindicated items high. |
| Gene universe | 3,395 genes | 7,206 genes scored for the approved-drug stacks, from a table of 20,012 human genes | More engines need more genes to score against. |
| Test labels | 1,276 pairs from GeneReviews, Treatable-ID and ChEMBL, read by agents with a 192-row check (189 agreed) | Development and block B labels re-used from v3 plus rows written by hand by the authors from public sources; block C is entirely hand-written | Block C needed new diseases that v3 had not used. |
| Tests | Development, sealed A (spent), sealed B (one scoring) | Development, block B kept as a regression set, sealed block C scored once | A new unseen test was needed after v3 spent its blocks. |
| CDG output | Atlas with pathway maps and literature | Latest-version explorer (`CDG_v4_drug_repurposing_explorer.html`) with four CSV tables and a separate progression page (`CDG_progression.html`) that holds v3 comparisons and archived v3 links | Keeps the main site focused on the latest version while keeping version history and earlier work accessible. |

## What got better, with the numbers

| Item | v3 | v4 | Limit |
| --- | --- | --- | --- |
| CDG genes with a mechanistic drug lead | 10 | 66 | Tier A and B rows are 142; 135 of them come from one engine that was not validated on block C, and 85 from rules that hit 1.5% of pairs on other diseases. |
| Drug stack, block B, gene-specific gain | +0.006 (`D2`, fails the 0.02 floor) | +0.042 (`D_v4_approved_devonly`, passes) | Block B is spent. |
| Drug stack, block B, true drug in top 10 | 16.4% of 61 covered pairs | 28.3% of 99 covered pairs | Not comparable: chance is 0.09% in v3 and 0.23% in v4, and the covered pairs differ. In fold over chance v3 is 183x and v4 is 123x. |
| Nutrient stack, block B, safety | `p = 0.547` (fails; 21 contraindicated pairs) | `p = 0.000457` (passes; 21 contraindicated pairs) | One block, spent, and a small number of pairs. |
| Drug stack, sealed test | none | 23.3% in the top 10 on block C (10 of 43), zero-prior stack | Scored once but not blind; carried by direct drug-target matches; the metabolic engine has no skill on it. |

## What got worse or was lost

| Item | v3 | v4 |
| --- | --- | --- |
| Drug stack against the popularity table on mean percentile rank (block B) | `D2` beat popularity (0.062 against 0.338, `p < 0.0001`) | `D_v4_approved_devonly` did not (0.144 against 0.175, `p = 0.059`) |
| Nutrient stack, block B, gene-specific gain | +0.088 (`N1`) | +0.020, and +0.009 after dropping two clusters, so the skill gate fails |
| Nutrient stack against popularity on mean percentile rank (block B) | beat it (0.115 against 0.235) | tied (0.126 against 0.123, `p = 0.575`) |
| Verdict of the nutrient stack | partly validated | not validated |

The drug safety gate was already passed by v3 `D2` (`p = 0.000286`), so v4 did not fix drug safety; it fixed nutrient safety.
The popularity table is a stronger rival in v4: on block B its mean percentile rank is 0.175 for drugs and 0.123 for nutrients, against 0.338 and 0.235 in v3.
The most likely reason is that the smaller, cleaner libraries keep the items that are most often a treatment and drop the long tail that made popularity easy to beat; this was not tested.

## What can and cannot be compared

- Top-10 recall across the two packages cannot be compared directly, because the libraries and the covered pairs differ.
  Compare the fold over chance and the gene-specific gain instead, and read both with the block-B caveat.
- Block B was scored once in v3 and again in v4.
  v4 design choices were made after the v3 block B results were known, so v4 results on block B are a regression check and not an unseen test.
- Block C was scored once after the freeze, but it was not blind: its labels were written before the last edits of the engines, and comments in the frozen engine code name block C genes (`KNOWN_DEFECTS.md` item 2).
  It holds channelopathies and signalling, growth, neuromuscular, renal, vascular, blood and immune disorders.
  Its only metabolic enzyme gene is `G6PD`, which contributes contraindicated pairs but no true treatment.
  Also, 12 of its 44 true drugs (27%) are a true drug for another disease in the development labels, so block C is unseen at the disease and gene level but not at the drug level.

## Decisions made after seeing results

These are listed so a reader can judge how much each one could have inflated a number.

1. The v4 ranker design (sign limits, sparse encoding, the 0.8 cap on the popularity weight) follows from the v3 block B failures.
2. Both the full stack and the zero-prior stack were hashed and scored on block C.
   The choice to order the CDG drug leads by the zero-prior score was made after block C showed 0% top-10 recall for the full stack.
3. The release refits (`*_release`) were fitted after block C was scored, on all non-CDG labels, and are used only for the CDG tables.
4. The quarantined rows (73 in the current build) and the curated CDG additions (for example clodronic acid for `PMM2`, rabeprazole for `NGLY1`, magnesium sulfate for `MAGT1`) were written by hand after reading earlier CDG outputs.
   They apply only to CDG genes and are not tested by any benchmark.
5. The labels of block C were written before the engines were run (17:10 UTC against 18:12 to 20:02 UTC on 28 Nov 2026), and the frozen engine code names block C genes.
6. Six drugs were added to the library by hand on their regulatory status; four of them are true treatments in the development or block B labels.
7. The exclusion policy of the CDG tables, the three self-sabotage rules and the columns `approval_basis` and `primary_layer_hit_rate` were added after an independent review of the finished tables.
   They change the CDG tables only; no benchmark number changed.

## Where each change lives

- Libraries: `shared/library_v4/` and `shared/build_library_v4.py`.
- Engines: `methods/*_v4/`.
- Combined ranker: `benchmark/stack_v4/stack_v4.py` and the `config_*.json` files next to it.
- Test labels and the split: `benchmark/truth_v4/build_truth_v4.py` and `split_report_v4.json`.
- Freeze and one-shot scoring: `benchmark/freeze_and_score_sealed_C.py` and `benchmark/PROTOCOL_FROZEN_V4.json`.
- CDG tables and explorer: `atlas_v4/build_atlas_v4.py`, with the template `atlas_v4/explorer_v4_template.html`; the progression page: `site/build_site.py`, with `site/templates/progression_template.html` and the facts file `atlas_v4/site_facts_v4.json`.
- Public pages: `standalone_reports/index.html` (latest version), `standalone_reports/CDG_v4_drug_repurposing_explorer.html`, and `standalone_reports/CDG_progression.html`; the archived v3 atlas and deck are built from `repurposing_v3/atlas/assets/atlas_template.html` and `repurposing_v3/atlas/deck/slides/` (`repurposing_v3/atlas/run_atlas.sh` rebuilds them).
- Tests of the public pages: `tests/test_v4_public_pages.py`.
