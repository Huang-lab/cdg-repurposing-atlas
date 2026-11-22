# Protocol: accumulation, substrate-reduction and by-product-blocking module (version 1.0)

Written on 20 Nov 2026 after prototype runs on example genes (HGD, FAH, G6PC3, SLC37A4) and a first screen of the universe.
A preliminary dev score of the knockout-only scores was read before the residual-state fallback of section 2 was added (`DEVIATIONS.md`); the rule below is the one that is frozen.
Every number that shapes a score is declared here or in `code/acc_ref.py`, `code/acc_screen.py` and `code/assemble.py`.
The rule below is the final one; sensitivity analyses vary single parameters and are reported separately, they never replace the primary rule.

## 1. Question

For a gene g that is lost, which metabolite is forced to pile up, which reaction or transporter lowers that pile-up, and which drug in `L_drug` inhibits that reaction or transporter?
Flux balance analysis cannot find suppressors directly, because an inhibition never raises a maximised flux.
This module therefore asks a different question: the minimum accumulation that a declared, forced input makes unavoidable, and how much a lever reduces it.

## 2. State

- The model is the frozen extended Human-GEM `metabolic_v2/build/Human-GEM_cdgx.xml` (primary variant, gap-filled routes on; SHA-256 in `data/model/EXTENSION_FROZEN.json`).
- Loss of function of gene g is the strict knockout of the first program: every reaction annotated to g is closed.
- When the knockout allows no growth (116 genes), the 10 % residual state replaces it: every reaction of g is capped at 10 % of its flux in the parsimonious wild-type reference.
  All 116 of these genes grow in the residual state, so all 723 genes have an evaluable state.
- The universe is the 723 genes of `metabolic_v2/build/stage2_genes_symbols.txt` (inherited-metabolic-disorder and CDG genes that map to the extended model).
- Orphan enzymatic reactions (no gene-protein rule, not a transport, exchange, pool or extension reaction) are closed in every state, except the 24 that the wild type needs.
  The kept set is the support of the solution that minimises the summed orphan flux at 99 % of the wild-type maximum growth (`code/wt_reference.py`).
  Reason: a gene-free enzymatic reaction is a gap-filler; without this rule it hides accumulations (for example an orphan route from homogentisate).
- The growth floor of a state is 30 % of the smaller of the wild-type and the state's own maximum growth (the essential objective that must stay).
- Every gene is solved from a cleared simplex basis, so that the result does not depend on the order in which genes are processed.

## 3. Forced production

The LP minimises  sink(m) + 2 * sum(slack)  where sink(m) is a temporary sink on the candidate metabolite m and the slacks are the refused parts of the forced inputs.
Because refusing an input costs more than piling m up, the optimum is the smallest accumulation that the forced inputs make unavoidable.

Forced inputs (declared once, `code/acc_ref.py`):

| class | members | level |
| --- | --- | --- |
| amino acids | the 20 medium amino acids | 0.5 x medium cap (0.05, glutamine 0.25 mmol/gDW/h) |
| sugar | glucose | 0.5 x cap = 0.5 |
| dietary monosaccharides | galactose, fructose, mannose (not in the medium, opened at the amino-acid cap) | 0.05 |
| fatty acids, polyol | linoleate, linolenate, inositol | 0.005 |
| obligatory side reaction | hexokinase side activity on 1,5-anhydroglucitol (extension, group d) | 0.005 |

Disposal: only the physiological end products (CO2, H2O, H+, HCO3-, urea, NH4+, NH3, L-lactate, urate, creatinine, sulfate, Pi and the medium ions) may leave the cell.
Every other exchange is closed for secretion, so that a metabolite without a physiological outlet cannot be exported through a generic exchange reaction (Human-GEM has exchanges for homogentisate, galactitol, oxalate and many other intermediates).
The wild type is feasible under these rules with zero refusal (checked in `tests/`).

Not implemented (lean version): coupling to a product that must still be made (c), and obligatory fluxes of promiscuous enzymes other than the 1,5-anhydroglucitol side reaction (b).

## 4. Accumulation candidates and the test

- Candidates of gene g: the non-hub (fewer than 100 reactions) intracellular reactants of the closed reactions (both sides of a reversible reaction).
- For a gene with more than six candidates, a group test (all candidate sinks open at once, 48 at most per chunk) skips the candidates of a state that needs no sink; otherwise every candidate is tested alone.
- Metabolite m accumulates when `A_state(m) - A_wt(m) > 1e-5`, where A is the optimum of the LP above and A_wt is the same LP without the knockout.

## 5. Levers

- Candidate levers are the flux-carrying reactions of the optimal state solution on the carbon path to m, up to 6 reaction steps upstream (hubs are not crossed, and among the consumed species only those with the most carbon atoms are followed).
  The recorded step count allows a depth-2 variant without new LPs.
- A lever is an isozyme group: a minimal set U of at most 4 genes whose joint deletion disables the reaction (gene-protein rule evaluated with `code/gpr.py`).
  Only groups that some drug can reach are evaluated.
- Inhibition: 100 % (all reactions disabled by U are closed) and 50 % (their flux is capped at half of the flux in the optimal state solution).
- Benefit = `(A_state - max(A_lever, A_wt)) / (A_state - A_wt)`, clipped to [0, 1].
- Tolerability (stage B, `code/run_tolerance.py`): the wild type keeps at least 90 % of its maximum growth when the same reactions are closed (100 %) or capped at 50 % of their parsimonious wild-type flux.
  The level used for the score is 100 % if tolerated, else 50 % if tolerated, else the 50 % benefit of an intolerable lever.
- The gene-free 1,5-anhydroglucitol uptake route is attributed by analogy to the sodium-glucose cotransporter family (SLC5A1, A2, A4, A9, A10, A11), as a family-level lever.
  This is a truth-motivated item (`MOTIVATED_BY_TRUTH.csv`).

## 6. From lever to drug

- Source: ChEMBL drug-mechanism records (public REST API, 7,561 records, retrieved 20 Nov 2026) with inhibitor-like actions (inhibitor, blocker, negative allosteric modulator, negative modulator, degrader, disrupting agent), target proteins resolved to genes through UniProt accessions, drugs restricted to `L_drug` through the ChEMBL id.
- Primary rule (strict): a drug is eligible for a lever when it hits every gene of the isozyme group, which assumes that all paralogs are expressed.
  Sensitivity only: the relaxed rule (any gene of the group).
- Score of (gene, drug) = `1000 * benefit + 100 * tolerated + 10 / steps + 4 * max_phase / 4 + 1 / n_model_targets`, maximised over the gene's accumulating metabolites and levers.
  Only pairs with benefit above 0.001 are listed; all other pairs are unscored and tie at the minimum.

## 7. Benchmark

- Scope: `libraries: ["L_drug"]`, `mechanism_classes: ["substrate_reduction_or_blocking"]`, `genes_file` = all 723 genes attempted.
  The scorer does not filter by mechanism class, so its default run counts every covered L_drug positive; a second run filters the dev truth to the declared class and is reported next to it.
- Dev truth: `shared/truth_v2_dev.csv` and `shared/library_v2/truth_cdg33_mapped.csv`, scored with `harness/score.py` (amendment 1 gates).
- Report: recovered rows and the lever that recovered them, gain by disorder cluster, false leads, the number of universe genes with a metabolite that accumulates and with a lever, and sensitivity to the forced-input level (x0.5, x2; run for the dev genes and the genes that accumulate in the primary run, the other genes keep their primary scores, `DEVIATIONS.md`), the tolerability threshold (0.8, 0.9, 0.95), the lever depth (2, 4, 6) and the isozyme rule.
