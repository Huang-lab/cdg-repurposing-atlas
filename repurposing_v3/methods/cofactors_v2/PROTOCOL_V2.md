# Protocol v2: cofactor, vitamin, metal and transport sweep (method `cofactor_sweep_v2`)

Status: Stage 1 rules (evidence layers) written on 2026-11-19 before any truth file was read by this program.
Stage 2 (scoring formula and weights) is a draft below and is fixed only when `PROTOCOL_FROZEN.json` is written.
No truth row motivated any Stage 1 rule; `MOTIVATED_BY_TRUTH.csv` lists every rule that later is.

## 1. Universe and inputs

- Gene universe: `shared/library_v2/gene_universe.csv` when it exists; until then the interim universe is Human-GEM 2.1.1 genes plus the CDG genes (2,934 genes, `build/universe.csv`).
- Every gene is treated as loss of function (supply or enhance is the compatible action), unless the frozen universe declares another mechanism.
- UniProtKB release 2026_04 (JSON, batched REST), ChEBI chebi/257 (copied from the first program), CTD report of 2026-10-29 (copied), Rhea release of 2026-11-04 (`rhea-reactions.txt.gz`, `rhea-directions.tsv`), UniProt humsavar 2026_04, ClinVar `variant_summary.txt.gz` of 2026-11-16, AlphaFold DB models, EFSA UL overview v11 (August 2025).

## 2. First-program layer, extended to the universe (rule V2-0)

- The first-program extraction (`code_v1/`, copied verbatim; `code/extract.py`, `code/resolver.py` changed only to accept a family list) runs on every universe entry.
- Evidence kinds and tiers are unchanged: tier 1 experimental cofactor comment or transported substance, 2 non-experimental, 3 activity regulation, 4 binding ligand or co-substrate, 5 salvage precursor of a transported nucleotide sugar, 6 CTD activity record.
- New: CTD records whose object is expression only get tier 7 (lowest), because the first program found them to be mostly toxicology noise.

## 3. Family vocabulary additions (rules V2-1 and V2-2)

- New families: tetrahydrobiopterin, L-carnitine, glutathione.
- Cofactor forms the first program missed are added to existing families: Fe cation and the Fe-S clusters to iron, Cu cation to copper, heme b, c and o to heme, adenosyl- and methylcobalamin to B12, Mo-molybdopterin to molybdopterin.
- Name patterns (folate and tetrahydrofolate forms, cobalamins, hemes, molybdopterins, tetrahydrobiopterin, ChEBI Fe-S cluster names) are applied only to ChEBI ids that occur in the universe's UniProt data; every addition is logged in `results/stage1/family_expansion.csv`.
- Secondary links: heme to iron, molybdopterin to molybdenum, cobalamin to cobalt (pathway layer only).

## 4. Direction (rule D1)

- An unresolved first-program row becomes `restore` because every gene is loss of function, except a row with the qualifier `blocked_identity_conflict` (GLS), which stays unresolved.
- Measured on the first-program hits by rerunning the first-program code with and without D1 (`code/direction_rerun.py`).

## 5. Layer (a): Km-mutant likelihood

- Sites: UniProt `Binding site` features whose ligand resolves to a family of the groups vitamin, trace metal or other cofactor; residues of one family are pooled.
- Variants: UniProt humsavar missense with category LP/P, and ClinVar single nucleotide variants with ClinicalSignificance Pathogenic, Likely pathogenic or Pathogenic/Likely pathogenic whose `(p.Xxx123Yyy)` change is missense; a variant is kept only if its reference residue equals the UniProt canonical residue (780 ClinVar variants dropped by this check; 0 humsavar).
- Window measure: a variant within 3 residues of a binding residue.
- 3-D measure: a variant residue whose minimum heavy-atom distance to a binding residue is at most 6.0 angstrom in the AlphaFold DB model, used only if the model sequence equals the UniProt sequence at every position.
- Expected fraction: the share of the protein's residues that meet the same criterion (uniform-position null); one-sided binomial p-value of the observed count.
- Output per (gene, family): counts, fractions, expected fractions, p-values, mean pLDDT of the site, and the near variants.

## 6. Layer (b): cofactor pathway (rule V2-3)

A gene is a cofactor-pathway gene for a family through any of these routes, each kept as its own route label:

1. `pathway_comment`: a UniProt PATHWAY comment starting with a cofactor-type prefix (Cofactor biosynthesis or metabolism, One-carbon metabolism, Hormone biosynthesis, Amine and polyamine biosynthesis, Sulfur metabolism, Protein modification, Porphyrin-containing compound metabolism), not a degradation pathway, matched to a family by `vocab_v2.PATHWAY_PATTERNS`.
2. `pathway_keyword`: UniProt keywords that name cofactor biosynthesis or metal transport (`vocab_v2.KEYWORD_PATHWAY`).
3. `reaction_synthesis_or_release`: in the physiological direction a family member is a product and no member of the family is a substrate; a product whose name occurs inside a substrate name (CoA from an acyl-CoA) is carrier release and is skipped.
4. `reaction_activation`: a family member on both sides, different ids on the product side, and a nucleoside triphosphate as substrate.
5. `reaction_attachment`: a family member is consumed, the product side is a macromolecule (Rhea polymer or a ChEBI residue), and a product name shows the attached cofactor (biotin, lipoyl or octanoyl, heme or cytochrome c, pantetheine).
6. `transport`: a UniProt transport reaction with a family member of a cofactor group.
7. `function_text`: a FUNCTION sentence with an action word (uptake, transport, delivery, receptor for, processing, chaperone, recycling, salvage) and a cofactor name; the weakest route.

Reaction sides come from the Rhea master equation (UniProt lists ChEBI ids sorted by number, which was checked: positional mapping agreed with name mapping in 33 of 1,022 fully named reactions, so it was abandoned).
The physiological direction comes from UniProt `physiologicalReactions` (consistent with the Rhea directional ids in 7,196 of 7,196 cases); without it the written orientation is kept and the route gets the suffix `_as_written`.

## 7. Layer (c): product side and substrate side

- Every participant of every non-transport catalytic reaction, with side (substrate, product, both), direction basis (left-to-right, right-to-left, both, as_written), Rhea ids and evidence.
- Excluded: first-program ubiquitous chemicals, currency metabolites (`vocab_v2.PRODUCT_EXCLUDED_IDS`) and generic class names (`vocab_v2.GENERIC_NAME`).
- Products are candidates for `product_replacement`; substrates are kept for the safety and contraindication side (supplying a substrate of a blocked step can be harmful).
- Mapping to `L_nutr` members is done in Stage 2 through ChEBI closure (conjugate acid or base, tautomer, enantiomer, alternative ids).

## 8. Layer (d): safety flags

- Adult Tolerable Upper Intake Level or safe level from the EFSA overview (quoted line per family), flag `dose_limited_ul`, `dose_limited_safe_level`, `no_ul_defined` or `not_in_source`.
- Not used for ranking.

## 9. Stage 2 score (default, untuned; implemented in `code/score_v2.py`)

Status: the default weights below are implemented and scored on the CDG-33 smoke test only; tuning by leave-one-gene-out on the external dev truth and the freeze are still to come.

Library mapping: each `L_nutr` item maps to its ChEBI closure (conjugate acid or base, tautomer, enantiomer, alternative ids) and to a family through the resolver.
Rule V2-5 (motivated by a truth row, see `MOTIVATED_BY_TRUTH.csv`): an item named as an element atom or a metal salt maps to the ion forms of that element (sodium and potassium only as atoms).

For gene g and item n:

`score(g, n) = w_tier * T + w_km * K + w_path * P + w_kw * W + w_prod * Pr - w_sub * S`

- T: best first-program tier for the item's family (or ChEBI id) mapped to 7, 6, 5, 4, 3, 2, 1 for tiers 1 to 7; negative when the best-tier records are all inhibitory; ubiquitous chemicals count only as transported substances.
- K: `min(4, -log10 p)` of the Km layer, the 3-D p when a model gives at least one near variant, else the window p.
- P: best route points: 3 for pathway comment, keyword, physiological reaction routes and transport; 2 for `_as_written` reaction routes; 1 for function text; half for a secondary link.
- W: 1 for a cofactor keyword.
- Pr: 2 when the item is a product in the physiological direction, 1 when only `as_written` or `both` (PMM2 shows that `as_written` can be the reverse of physiology).
- S: 1 when the item is a substrate; weight 0 by default (informational).
- Default weights: all 1, substrate 0.
- Only pairs with a positive score are listed; inhibitory evidence is not listed, so it ties with no evidence at the minimum (the scorer ranks every listed pair above unlisted ones).
- Attempted genes (`results/universe_genes.txt`): every universe gene with a UniProt entry (3,378 of 3,395).
- `direction_ok`: yes for LoF genes, no for GoF, unresolved for mixed or unresolved (informational).
- Weights will be chosen by leave-one-gene-out on the external dev truth and reported with and without tuning.

## 10. Stage 2b: rules added on dev and tuned weights (frozen)

Rules written after reading dev truth rows (all in `MOTIVATED_BY_TRUTH.csv`):

- V2-2b: the cofactor-form name patterns also assign a family to library items by their ChEBI name.
- V2-6a `pathway_product`: chemicals named as end products in UniProt PATHWAY comments ('P from S: step', 'X biosynthesis'), matched to ChEBI by exact name (also with or without an L- prefix).
- V2-6b `transported`: every non-ubiquitous ChEBI participant of a UniProt transport reaction.
- V2-6c `pathway_substrate`: 'S' in 'P from S' and 'X' in 'X degradation' (not when also an end product); `substrate` is now only a physiological-direction substrate.
- Negative components (`substrate`, `pathway_substrate`) are subtracted; every pair with a non-zero score is listed and `scope.json` sets `unlisted_score` to 0, so negative evidence ranks below no evidence.

Tuning (`code/tune.py`): grid of 46,656 weight vectors; objective fixed before tuning, J = MPR(positives) - 0.5 * (MPR(contraindicated) - 0.5); dev = `truth_v2_dev.csv` plus `truth_cdg33_mapped.csv`, L_nutr rows; leave-one-cluster-out over the `cluster_id` column (CDG rows: one cluster per gene); ties go to the smallest total weight.
Frozen weights (`config/weights_tuned.json`): tier 0.5, km 0.5, pathway 0.5, keyword 1, product 1, substrate 0, pathway_product 4, transported 1, pathway_substrate 1.
No popularity or frequency-of-use feature is part of the score.
