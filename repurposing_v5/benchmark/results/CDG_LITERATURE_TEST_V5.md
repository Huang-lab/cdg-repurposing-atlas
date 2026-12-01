# The CDG literature test and the retrodiction of the curated treatments

This file is written by `benchmark/cdg_literature_test_v5.py` from the tables of `benchmark/results/cdg_literature/`; no number in it is typed by hand.
It follows section 8.3 of `benchmark/PROTOCOL_V5.md` and adds two descriptive analyses.
It is a description and never a blind test, and every lead named here is a hypothesis for the bench and never a recommendation.
This work is for non-commercial research use only.

## What was tested

1. The literature test (A): for each family of rules, do its leads on the harvested CDG genes have more evidence in the graded literature than the same items have on the other CDG genes?
2. The retrodiction (B): would the frozen ranker have listed the curated treatments, and what happens when a whole class of treatments is taken out of its training labels?
3. Leads per known success (C, descriptive): how many leads a family lists for each curated success.
4. The stability of the shown leads (D, descriptive): how often the rule behind a shown lead stays above the bar when the training disease clusters are resampled.

The frozen ranker was fitted on the development and block B labels only, and none of the 198 CDG genes appears in the development or block B label files, so the frozen model has seen no CDG label.
No sealed or held-out label file was read by the code that wrote this file.

## The definitions, fixed before any result

- Unit: a pair (gene, item); any disease form of the gene counts for evidence.
- A lead of a family on a gene is a pair of the table of leads (`benchmark/stack_v5/cdg_predictions_v5.csv`) where at least one rule that fires belongs to the family; the families tested are supply, reduce, direct, indirect.
- The family `negative` is not a treatment lead and is not tested (not applicable); the donor-loading layer is no family of the rule table and is described only.
- Both tracks are pooled in the test, and each track alone is a sensitivity row.
- Only the 190 genes that were harvested count, for the leads and for the controls.
- Evidence: at least one graded row for the pair with a level in E3, E4, E5 and a direction in benefit, mixed, where the pair is not a curated pair.
- Every pair that matches one of the 33 curated rows is dropped from the leads and from the controls, and a graded row that is flagged as curated is never evidence.
- Controls of a family: the pairs (g', i) where i is an item that the family lists as a lead on a harvested gene, g' is a harvested gene where the family does not list i, and the pair is not curated.
- The items of the controls are those of the leads that remain after the curated pairs are dropped, and a gene where the family lists the item, on or below the bar, is never a control for it.
- Statistic: the risk difference (share of leads with evidence minus share of controls with evidence), a one-sided Fisher exact test that the leads have more evidence, and a bootstrap of the risk difference over genes (2,000 resamples, seed 20261130, the default generator of numpy), where the leads and the controls of a gene follow the gene.
- Verdict: confirmed when the risk difference is at least 0.10 and the Fisher p is below 0.05, otherwise not confirmed; the 4 families are judged one by one and no correction is made for judging several.
- Identity of an item: the key of the evidence table (equivalence group, else library identifier), taken from the library item that the table of leads shows.
- The ranker scores a ChEMBL parent and gives every library form of a parent the same score; a sensitivity row lets every form of the parent count as the item.
- Analysis B leaves these treatment families out in turn, each defined once before any computation: sugar_donors_and_precursors, metals_and_vitamins, sglt2_inhibitors, chaperones_and_glycosphingolipid_lowering, statins, aldose_reductase_inhibitors, downstream_modifier_drugs.
- A family is made of library items by exact name, by library tag, by the metal flag of the cofactor evidence, or by ATC class (drug classes only, never an item that is also a supplement); the lists are in the findings file.

## A. The literature test

| Family | Leads | With evidence | Share | Controls | With evidence | Share | Risk difference | 95 percent interval | Fisher p | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| supply | 140 | 1 | 0.7 percent | 8595 | 6 | 0.1 percent | 0.0064 | -0.0012 to 0.0243 | 0.11 | not confirmed |
| reduce | 202 | 0 | 0.0 percent | 13286 | 5 | 0.0 percent | -0.0004 | -0.0008 to -0.0001 | 1 | not confirmed |
| direct | 35 | 0 | 0.0 percent | 2053 | 1 | 0.1 percent | -0.0005 | -0.0015 to 0.0000 | 1 | not confirmed |
| indirect | 156 | 1 | 0.6 percent | 3642 | 2 | 0.1 percent | 0.0059 | -0.0011 to 0.0211 | 0.12 | not confirmed |

- supply: leads with evidence 1 of 140 (0.7 percent), control pairs with evidence 6 of 8595 (0.1 percent); risk difference 0.0064; verdict not confirmed.
- reduce: leads with evidence 0 of 202 (0.0 percent), control pairs with evidence 5 of 13286 (0.0 percent); risk difference -0.0004; verdict not confirmed.
- direct: leads with evidence 0 of 35 (0.0 percent), control pairs with evidence 1 of 2053 (0.1 percent); risk difference -0.0005; verdict not confirmed.
- indirect: leads with evidence 1 of 156 (0.6 percent), control pairs with evidence 2 of 3642 (0.1 percent); risk difference 0.0059; verdict not confirmed.
No family is confirmed.
The donor-loading layer lists 6 pairs on harvested genes, 4 of them not curated, and 0 of those have evidence; it is far too small to test and carries no verdict.

### Why the test has so little to compare

The graded literature holds 282 pairs of a gene and an item that qualify as evidence and are not curated, on 99 genes.
Only 85 of those pairs carry a library identifier, and a pair without one can never match a lead; 55 of the others name a drug or a nutrient that the exact-name mapping did not find in a library (for example a salt, a short name or a class).
2 of the matchable pairs are a lead of some family, and 10 are an item that some family lists, on another gene.
A share of leads with evidence near zero is therefore expected, and so is a risk difference far below 0.10; "not confirmed" here says that the table cannot show a difference and not that a family has none.
The genes that carry a lead more often have evidence on some item: 73 of 129 of them do, against 26 of 61 of the other harvested genes.

### Sensitivity rows (no verdict)

Each row changes one reading of the test; the cells read leads with evidence over leads, controls with evidence over controls, the risk difference (RD) and the Fisher p.

| Variant | supply | reduce | direct | indirect |
| --- | --- | --- | --- | --- |
| evidence at E4 or higher only | 1/140 vs 2/8595, RD 0.0069, p 0.047 | 0/202 vs 1/13286, RD -0.0001, p 1 | 0/35 vs 0/2053, RD 0.0000, p 1 | 0/156 vs 1/3642, RD -0.0003, p 1 |
| evidence in any direction at E3 or higher | 2/140 vs 8/8595, RD 0.0134, p 0.011 | 0/202 vs 7/13286, RD -0.0005, p 1 | 0/35 vs 1/2053, RD -0.0005, p 1 | 1/156 vs 5/3642, RD 0.0050, p 0.22 |
| leads above the bar only | 1/77 vs 2/5433, RD 0.0126, p 0.041 | no leads | 0/19 vs 0/1311, RD 0.0000, p 1 | 0/26 vs 1/1684, RD -0.0006, p 1 |
| drug track alone | 0/26 vs 0/1494, RD 0.0000, p 1 | 0/202 vs 5/13286, RD -0.0004, p 1 | 0/1 vs 0/189, RD 0.0000, p 1 | 0/6 vs 0/754, RD 0.0000, p 1 |
| nutrient track alone | 1/127 vs 6/8038, RD 0.0071, p 0.1 | no leads | 0/34 vs 1/1864, RD -0.0005, p 1 | 1/150 vs 2/2888, RD 0.0060, p 0.14 |
| leads that are not generic metabolites | 1/89 vs 6/6936, RD 0.0104, p 0.085 | 0/202 vs 5/13286, RD -0.0004, p 1 | 0/17 vs 1/931, RD -0.0011, p 1 | 1/136 vs 2/3092, RD 0.0067, p 0.12 |
| evidence about the cause only (scope cause) | 1/140 vs 5/8595, RD 0.0066, p 0.092 | 0/202 vs 4/13286, RD -0.0003, p 1 | 0/35 vs 1/2053, RD -0.0005, p 1 | 1/156 vs 1/3642, RD 0.0061, p 0.08 |
| every form of the ChEMBL parent counts as the item | 1/136 vs 12/8594, RD 0.0060, p 0.18 | 0/202 vs 5/13286, RD -0.0004, p 1 | 0/35 vs 1/2053, RD -0.0005, p 1 | 1/156 vs 8/3637, RD 0.0042, p 0.32 |
| without the rules named in MOTIVATED_BY_TRUTH.csv | 1/140 vs 6/8595, RD 0.0064, p 0.11 | 0/173 vs 5/11225, RD -0.0004, p 1 | 0/35 vs 1/2053, RD -0.0005, p 1 | 1/156 vs 2/3642, RD 0.0059, p 0.12 |

No sensitivity row has a risk difference of at least 0.10 (34 rows have leads); the largest risk difference of any row is 0.0134.
3 sensitivity rows have a Fisher p below 0.05, each resting on at most 2 leads with evidence; the loss of one lead with evidence would put the p value of each of them above 0.05.

## B. The retrodiction of the curated treatments

The curated set has 33 rows, and 21 of them are positive treatments (labels positive_strict, positive_weak); they are the rows below, one for each item and each track whose library holds the item.
A treatment is a lead when a rule of the frozen ranker lists its item for the gene; the ranker scores a ChEMBL parent, so every form of one parent is one lead (the table says when the lead is listed under another name).
The K1 rank is the place of the score among the gene's leads of the same track (1 is the best, and tied scores share the best place).
A treatment is shown when its lead is above the bar, has no negative rule and is not a generic metabolite (the display rule of the table builder), or when it comes from donor loading.
A rule is flagged when it appears in `methods/MOTIVATED_BY_TRUTH.csv`, the list of rules that were written after a known CDG answer was seen.

| Curated | Label | Gene | Item | Track | Lead | K1 score | K1 rank | Above the bar | Shown | Rules that fire | Families | Rule written after a known answer |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| T01 | strict | MPI | D-mannose | drug | yes | 0.2104 | 1 of 5 | yes | no | M3_reactome | supply | - |
| T01 | strict | MPI | D-mannose | nutrient | yes | 0.1384 | 1 of 3 | yes | no | FB_full | supply | - |
| T02 | strict | PGM1 | D-galactose | drug | yes | 0.2104 | 1 of 7 | yes | no | M3_reactome | supply | - |
| T02 | strict | PGM1 | D-galactose | nutrient | yes | 0.1384 | 1 of 7 | yes | no | FB_full | supply | - |
| T03 | strict | SLC35A2 | D-galactose | drug | yes | - | - | no | yes | DONOR_LOADING_TRANSPORTER | donor_loading | DONOR_LOADING_TRANSPORTER (for this treatment) |
| T03 | strict | SLC35A2 | D-galactose | nutrient | yes | 0.1098 | 1 of 3 | no | yes | CFK_precursor_of_transported_organic, DONOR_LOADING_TRANSPORTER | donor_loading, supply | DONOR_LOADING_TRANSPORTER (for this treatment) |
| T04 | strict | SLC35C1 | L-fucose | nutrient | yes | 0.1098 | 1 of 1 | no | yes | CFK_precursor_of_transported_organic, DONOR_LOADING_TRANSPORTER | donor_loading, supply | DONOR_LOADING_TRANSPORTER (for this treatment) |
| T05 | strict | GFUS | L-fucose | nutrient | yes | 0.1384 | 1 of 10 | yes | yes | FB_full | supply | - |
| T06 | strict | SLC39A8 | manganese | nutrient | yes | 0.1098 | 2 of 18 | no | no | CFC_pathway_metal, CFC_transported_metal, CFK_transported_substance_metal | indirect, supply | - |
| T07 | strict | TMEM165 | manganese | nutrient | yes | 0.1098 | 1 of 13 | no | no | CFC_pathway_metal, CFC_transported_metal, CFK_transported_substance_metal | indirect, supply | - |
| T07 | strict | TMEM165 | D-galactose | drug | no | - | - | - | - | - | - | - |
| T07 | strict | TMEM165 | D-galactose | nutrient | no | - | - | - | - | - | - | - |
| T08 | strict | CAD | uridine | nutrient | yes | 0.1098 | 3 of 25 | no | no | FB_partial | supply | - |
| T09 | strict | G6PC3 | empagliflozin | drug | yes | 0.0187 | 1 of 8 | no | no | FA_lever | reduce | FA_lever (for this treatment) |
| T10 | strict | SLC37A4 | empagliflozin | drug | yes | 0.0187 | 2 of 9 | no | no | FA_lever | reduce | FA_lever (for this treatment) |
| T11 | strict | PIGM | sodium phenylbutyrate | drug | no | - | - | - | - | - | - | - |
| T12 | strict | DHDDS | miglustat | drug | no | - | - | - | - | - | - | - |
| T13 | weak | FKRP | ribitol | nutrient | no | - | - | - | - | - | - | - |
| T14 | weak | SRD5A3 | atorvastatin | drug | no | - | - | - | - | - | - | - |
| T15 | weak | DPAGT1 | prochlorperazine | drug | no | - | - | - | - | - | - | - |
| T16 | weak | NGLY1 | lithium | none | not in a library | - | - | - | - | - | - | - |
| T17 | weak | NGLY1 | trimipramine | drug | no | - | - | - | - | - | - | - |
| T18 | weak | MAN1B1 | ibuprofen | drug | no | - | - | - | - | - | - | - |
| T19 | weak | PIGA | quetiapine | drug | no | - | - | - | - | - | - | - |
| T20 | weak | NUS1 | hydroxypropyl-beta-cyclodextrin | none | not in a library | - | - | - | - | - | - | - |
| T21 | weak | PMM2 | govorestat | none | not in a library | - | - | - | - | - | - | - |

Of the 22 items of the curated positive treatments, 19 are in a library of a track, 10 are leads, 3 are above the bar and 3 are shown.
3 items are in no library of the scored tracks (T16 lithium, T20 hydroxypropyl-beta-cyclodextrin, T21 govorestat), so no ranker of these libraries can list them.
2 of the 10 leads are listed only by rules that were written after a known answer, and 8 have at least one firing rule that is not named in that file.
3 of the 3 items above the bar are above it through a rule that is not named in that file.
2 of the leads are listed under the name of another form of the same ChEMBL parent and not under their own name (for example the lead for D-mannose on MPI is listed as glucose).
2 of the 3 items that are shown are shown only through donor loading, the layer that was drawn from the curated successes.
The other 12 curated rows (symptomatic treatments and treatments that failed) are in `retrodiction_v5.csv` with the same columns; of their 12 items that a library holds, 1 is a lead.
- T33 PMM2 D-mannose (curated label negative_knowledge) is a lead in the drug track, K1 rank 1 of 4, listed as glucose.

### Leaving a family of treatments out of the training labels

For each family, the labels of the development and block B files whose item has a ChEMBL parent in the family are removed, the rule records are fitted again by the functions of the ranker, and the curated pairs of the family are scored again.
Whether a rule fires does not depend on any label, so a lead stays a lead; what can move is the record, the K1 score, the bar and the display rule.

| Family left out | Labels removed (drug and nutrient) | Curated items of the family that a library holds | Leads | Above the bar | Shown | Items whose status or rank changed |
| --- | --- | --- | --- | --- | --- | --- |
| sugar_donors_and_precursors | 29 and 29 | 8 | 6 | 3 | 3 to 5 | 2 |
| metals_and_vitamins | 172 and 207 | 2 | 2 | 0 | 0 | 0 |
| sglt2_inhibitors | 2 and 0 | 2 | 2 | 0 | 0 | 0 |
| chaperones_and_glycosphingolipid_lowering | 24 and 0 | 2 | 0 | 0 | 0 | 0 |
| statins | 6 and 0 | 1 | 0 | 0 | 0 | 0 |
| aldose_reductase_inhibitors | 0 and 0 | 0 | 0 | 0 | 0 | 0 |
| downstream_modifier_drugs | 37 and 0 | 4 | 0 | 0 | 0 | 0 |

A cell with two numbers reads: the frozen model, then the model after the refit.
These curated pairs change their bar, their display status or their rank when their family is left out:
- T01 MPI D-mannose (nutrient), sugar_donors_and_precursors left out: above the bar yes; shown no to yes; generic metabolite yes to no; K1 rank 1; K1 score 0.1384 to 0.1391.
- T02 PGM1 D-galactose (nutrient), sugar_donors_and_precursors left out: above the bar yes; shown no to yes; generic metabolite yes to no; K1 rank 1; K1 score 0.1384 to 0.1391.

The labels that were taken out, by the names of their items:
- sugar_donors_and_precursors, drug track: 29 labels, positive pairs removed 15, training genes lost 1; items: dextrose, galactose, glucose.
- sugar_donors_and_precursors, nutrient track: 29 labels, positive pairs removed 15, training genes lost 16; items: dextrose, galactose, glucose.
- metals_and_vitamins, drug track: 172 labels, positive pairs removed 108, training genes lost 27; items: 25 different items.
- metals_and_vitamins, nutrient track: 207 labels, positive pairs removed 134, training genes lost 30; items: 36 different items.
- sglt2_inhibitors, drug track: 2 labels, positive pairs removed 2, training genes lost 0; items: dapagliflozin.
- chaperones_and_glycosphingolipid_lowering, drug track: 24 labels, positive pairs removed 23, training genes lost 1; items: ambroxol, arimoclomol, eliglustat, glycerol phenylbutyrate, lucerastat, migalastat, miglustat, sodium phenylbutyrate.
- statins, drug track: 6 labels, positive pairs removed 6, training genes lost 0; items: atorvastatin, pravastatin, rosuvastatin, simvastatin.
- aldose_reductase_inhibitors, drug track: 0 labels, positive pairs removed 0, training genes lost 0; items: none.
- downstream_modifier_drugs, drug track: 37 labels, positive pairs removed 3, training genes lost 0; items: 15 different items.
A ChEMBL parent holds every form of an item, so a family also takes out the labels of other forms of the parents of its members; the list above shows them.

## C. Leads per known success, by family

| Family | Leads on harvested genes | Curated pairs among them | With evidence (curated pairs not counted) | With evidence (curated pairs counted) | Curated positives | Leads per curated success | Curated positives (by parent) | Leads per success (by parent) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| supply | 145 | 5 | 1 | 6 | 5 | 29.0 | 8 | 18.12 |
| reduce | 204 | 2 | 0 | 2 | 2 | 102.0 | 2 | 102.0 |
| direct | 35 | 0 | 0 | 0 | 0 | - | 0 | - |
| indirect | 158 | 2 | 1 | 3 | 2 | 79.0 | 2 | 79.0 |
| donor_loading | 6 | 2 | 0 | 2 | 2 | 3.0 | 2 | 3.0 |

A curated positive among the leads is a curated positive treatment pair that the family lists; the two columns by parent let every library form of a ChEMBL parent count as the item.
A pair can be a lead of several families, so the families overlap and the rows do not add up.

## D. The stability of the shown leads

The display rule shows 44 leads before the exclusion policy of the table builder, and 8 of them come from donor loading, which has no rule record to resample.
Each of the other 36 leads was scored again in 1,000 resamples of the training disease clusters (drawn with replacement, seed 20261130, from the 132 clusters of the drug track and the 116 of the nutrient track), and every resample was refitted by the functions of the ranker.
The share is the fraction of resamples in which the record of the lead's best rule is tested and at least 1 in 20.

| Track | Best rule | Shown leads | Share of resamples above the bar | Share of resamples where the rule is tested | 95 percent range of the record |
| --- | --- | --- | --- | --- | --- |
| drug | M3_approved | 2 | 100.0 percent | 100.0 percent | 0.176 to 0.317 |
| drug | M3_reactome | 3 | 100.0 percent | 100.0 percent | 0.140 to 0.301 |
| drug | T1c | 1 | 83.3 percent | 87.9 percent | 0.030 to 0.362 |
| nutrient | CFC_pathway_product_organic | 1 | 87.6 percent | 87.6 percent | 0.092 to 0.464 |
| nutrient | CFC_product_organic | 5 | 98.8 percent | 100.0 percent | 0.056 to 0.178 |
| nutrient | CFC_substrate_organic | 6 | 84.8 percent | 100.0 percent | 0.030 to 0.162 |
| nutrient | CFC_transported_organic | 2 | 99.9 percent | 99.9 percent | 0.116 to 0.363 |
| nutrient | FB_full | 16 | 90.6 percent | 94.2 percent | 0.046 to 0.289 |

12 of the 36 leads have a best rule above the bar in at least 95 percent of the resamples.
The least steady lead is HALOPROGIN on GALE (drug track, rule T1c), above the bar in 83.3 percent of the resamples.

## What this cannot show

- It is a description and never a blind test: some rules were written after a known CDG answer was seen (the flagged rules above), and the others were frozen by people who know the textbook treatments.
- The graded literature is made of titles, abstracts and trial records read by model graders, not of full texts.
- Many items are well studied in general, so evidence for an item on a gene is not evidence that a rule found it; the controls keep the item and change the gene, which does not remove the difference in how well the genes are studied.
- The harvest searched by gene, protein and disease names with generic treatment words, so an item has evidence on a gene only when the harvest happened to retrieve a record about it.
- The counts are small and the intervals are wide, and 4 families were judged with no correction for judging several.
- 5 genes of the table of leads (ALG5, B4GAT1, OSTC, TGDS, VPS51) were not harvested and are left out of every count above.
- Leaving a family out removes labels from the training of the rule records only; it cannot change which rules fire, and the rules themselves were written by people who knew the family.
- The exclusion policy of the table builder (hormones, by-products and other classes) is applied after the display rule and is not applied here.

## Files

- `benchmark/results/cdg_literature/family_test_v5.csv`
- `benchmark/results/cdg_literature/family_test_sensitivity_v5.csv`
- `benchmark/results/cdg_literature/retrodiction_v5.csv`
- `benchmark/results/cdg_literature/retrodiction_leave_family_out_v5.csv`
- `benchmark/results/cdg_literature/leads_per_success_v5.csv`
- `benchmark/results/cdg_literature/lead_stability_v5.csv`
- `benchmark/results/cdg_literature/findings_cdg_v5.json`

