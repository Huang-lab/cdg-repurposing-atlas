# Brief: accumulation, substrate-reduction and by-product-blocking module

Read `shared/COMMON_BRIEF_V2.md` and `shared/SPEC_BENCHMARK_V2.md` first.
Your directory: `accumulation_v2/`.
The extended model and the first-program method are read-only inputs: `metabolic_v2/` (the frozen extension, see `metabolic_v2/extension/EXTENSION_FROZEN.json` and `EXTENSION_REPORT.md`, and the extended model under `metabolic_v2/build/`) and `metabolic/` (the first program, including its `suppressor_proxy.py`, which was a weak topological stand-in).
Copy what you need into `accumulation_v2/`.

## Why this exists

Flux balance analysis can find bypass supplements, but it cannot find suppressors: an inhibition never raises a maximised flux, so the first program labelled its inhibitor rows "unresolved".
Yet a whole class of known treatments works by lowering something that piles up behind a block: substrate reduction (miglustat, eliglustat), blocking a toxic branch (nitisinone, aldose reductase inhibitors), or cutting the supply of a toxic precursor (SGLT2 inhibitors lower 1,5-anhydroglucitol in G6PC3 and SLC37A4 deficiency).
No method reaches these 12 drug and modifier rows of the CDG truth set yet.
The user allows methods to be built around known answers, as long as a sealed external test shows that the approach works.
Aim for a general, mechanistic rule; every patch that was written because of a particular truth row goes into `MOTIVATED_BY_TRUTH.csv`.

## The idea to build and test (you may improve it, but write the final rule down before scoring the sealed-style evaluation)

1. State of disease: loss of function of gene g (knockout and 10% residual activity) in the extended model.
2. Accumulation candidates: metabolites whose disposal is impaired in the state.
   For a metabolite m add a temporary sink and compare the maximal sink flux in the disease state with the wild type; a large loss means that m has lost its outlet.
   Also include dead-end metabolites created by the loss (no remaining consuming reaction).
3. Forced production: steady-state flux balance forbids net accumulation, so declare what keeps production going: (a) uptake of the precursor from the medium or plasma at wild-type levels (a fixed lower bound on an exchange or transport reaction, for the classes of metabolite that are supplied from outside: sugars, amino acids, fatty acids, polyols, anhydro-sugars), (b) obligatory fluxes of enzymes that cannot discriminate between substrates (promiscuous side reactions), (c) coupling to a product that must still be made.
   The minimum forced accumulation is the smallest sink flux that satisfies the declared forced inputs and keeps the essential objectives of the state above a fixed fraction.
4. Levers: partially inhibit one reaction or transporter (50%, 90%, 100% of its wild-type flux) and recompute the minimum forced accumulation.
   Benefit = relative reduction of the accumulation.
   Cost = loss of the state's essential objectives, and loss of wild-type growth and key tasks when the same inhibition is applied to the wild-type model (tolerability, for example at least 90% retained).
   Isozymes: an inhibition counts only if the drug target covers every active isozyme in the gene-protein rule, or the paralogs are not expressed (state the rule you use).
5. From lever to drug: map the lever's gene products to inhibitors, blockers, antagonists and negative modulators of the right protein in `L_drug` (ChEMBL mechanisms and activity, Open Targets, DGIdb; reuse the first program's `agents.py` and ChEMBL mapping code), with the clinical stage.
   A transporter lever maps to transporter blockers (for example SGLT inhibitors for an anhydro-sugar uptake route).
6. Score for a (gene, drug) pair: the best benefit-weighted lever whose target the drug inhibits, with tolerability, evidence class of the drug-target link and maximum clinical stage as documented tie-breaks.
   List every pair you can score, not only the top ones.

## Benchmark and freezing

- Dev truth: `shared/library_v2/truth_cdg33_mapped.csv` (the rows of class `substrate_reduction_or_blocking` and the drug rows) and, once it exists, `shared/truth_v2_dev.csv`; the coordinator announces it.
- Scope for the scorer: `libraries: ["L_drug"]`, `mechanism_classes: ["substrate_reduction_or_blocking"]` (also list any other class you can justify), `genes_file` with every gene you attempted (genes that map to the extended model).
- Deliver `results/scores_long.csv.gz`, `results/scope.json`, `results/universe_genes.txt`, `results/hits.csv` for the CDG genes (first-program schema, with `evidence_note` naming the accumulating metabolite, the lever and the tolerability), `results/benchmark_dev.csv`, `README.md`, `PROTOCOL.md`, `DEVIATIONS.md`, `MOTIVATED_BY_TRUTH.csv`, `run_all.sh`, `tests/`.
- Report separately: which truth rows were recovered and by which lever; false leads; how many universe genes have any lever; and a sensitivity analysis to the forced-input assumptions (halve and double the forced uptake) and to the tolerability threshold.
- Do not freeze until the coordinator tells you that the external dev truth exists and asks you to freeze; then follow SPEC section 7.

Limits: at most 3 cores and 8 GB of memory, about 5 hours of wall time; report what you did not reach.
Final report at most 500 words.

## Additions (20 Nov 2026, after the extension freeze and the gate amendments)

- The frozen extended model is `metabolic_v2/build/Human-GEM_cdgx.xml` (primary; the cofactor-coupled variant is `Human-GEM_cdgx_cofactor.xml`), with hashes in `metabolic_v2/extension/EXTENSION_FROZEN.json`, the report in `metabolic_v2/extension/EXTENSION_REPORT.md`, and the 1,5-anhydroglucitol module as group d of the patch (`metabolic_v2/extension/patch.tsv`).
  The cached pickles and helper code (`metabolic_v2/code/hgem_core.py`, `cdgx_core.py`) may be read and copied.
- Restrict the universe to the genes that the metabolic agent screens (`metabolic_v2/build/stage2_genes_symbols.txt`, about 630 genes: the inherited-metabolic-disorder genes and CDG genes that map to the extended model), plus any gene you can justify without using a truth row; `results/universe_genes.txt` must list exactly the genes you attempted.
- Keep it lean.
  Build the smallest version of the rule that can work: accumulation candidates from the sink test, levers limited to reactions and transporters within two steps of an accumulating metabolite, 50% and 100% inhibition, tolerability from a single wild-type check, drug mapping through the first program's ChEMBL code.
  Use `CDG_WORKERS=3` and `OMP_NUM_THREADS=1`; the machine is shared with other sessions and may be loaded.
- Scorer and gates (copy `shared/harness/score.py` again, read `shared/SPEC_BENCHMARK_V2.md` section 10): G2 needs a gene-specific gain of at least 0.02 over the gene-shuffle null that survives leaving out any one disorder cluster and the two most influential clusters, so a rule that works only for one or two disorders (for example just the 1,5-anhydroglucitol pair) will be reported as not validated, and that is an acceptable, informative outcome.
  Dev truth: `shared/truth_v2_dev.csv` (with `cluster_id`) plus `shared/library_v2/truth_cdg33_mapped.csv`.
  Report the gain by cluster, so that the reader can see which disorders carry it.
- Freeze when satisfied (PROTOCOL_FROZEN.json, FREEZE_STATEMENT.md) and send `main` one short message.
  Final report at most 500 words, saying plainly whether the approach is validated on dev and what it cannot see.
