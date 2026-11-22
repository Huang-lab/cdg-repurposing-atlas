# Common brief for all CDG repurposing method agents

## Why this work exists

The project studies drug repurposing for congenital disorders of glycosylation (CDG): 198 genes, 209 gene-mechanism rows.
An earlier graph-model route (TxGNN) was judged unusable: its held-out indication AUROC was 0.384 (below chance), a trivial "how many diseases does this drug already treat" table beat it in 92% of diseases, and it ranked 0 of 12 curated CDG treatments in its top 500 of 7,957 drugs.
Unsigned network proximity (random walk with restart) also failed, because it ignores the direction of effect and produces ties.
The strongest human evidence in this field is nutrient, substrate and cofactor bypass (mannose for MPI, galactose for PGM1 and SLC35A2, fucose, uridine for CAD, manganese, ribitol, pyridoxine) plus a few mechanism-specific drugs (empagliflozin for G6PC3/SLC37A4, phenylbutyrate for PIGM promoter variants).
Target-based and knowledge-graph methods cannot see the nutrient class at all.

So every new method must be:

1. Direction-aware. Inhibiting a deficient enzyme is not rescue. A restore-function row needs activators, stabilisers, chaperones, cofactors, bypass substrates or compensating routes.
2. Metabolite-aware where the biology is metabolic.
3. Benchmarked against the curated truth set in `truth_set.csv` (33 rows) BEFORE its hits are trusted. Report recall of the positives that are in scope, flagged hits on the clinical negatives (epalrestat, acetazolamide, palovarotene) and on the PMM2 mannose knowledge row, and every miss.
4. Reproducible: code, pinned environment, README, outputs that can be regenerated.
5. Honest about limits. A hit is a hypothesis, never a recommendation. Say what the method cannot see.

## Read-only inputs (copies are in this shared folder)

- `cdg_gene_rescue_map.csv`: 209 rows. Key columns: `gene`, `mechanism_label`, `inheritance`, `pathway_category`, `compartment`, `uniprot_accession`, `normal_protein_function`, `desired_therapeutic_direction`, `rescue_route_assessment`, `assessment_outcome`, `direct_hub_target_agents`.
- `cdg_gene_universe_v2.csv`: 198 genes (reconciled catalog).
- `cdg_candidates_ranked.csv` (16 curated candidate contexts), `cdg_benchmarks.csv` (11 nutrient/cofactor benchmarks), `cdg_direction_rejections.csv` and `cdg_direct_target_matches.csv` (16 direct-target agents that were rejected for wrong direction or no demonstrated rescue).
- `truth_set.csv`: the benchmark. Labels: `positive_strict`, `positive_weak`, `symptomatic`, `negative`, `negative_knowledge`. Do not use it to tune a method. Fix your protocol first, then evaluate, then report everything including misses.

## Hard constraints

- Work only inside your assigned directory under `<build-tree>/`. Never read from or write to `<cdg-root>` (the shared copies above are all you need).
- Privacy: send nothing about this project to any outside service. Public gene symbols, UniProt accessions and compound names in queries are fine. Use a generic User-Agent such as `generic-client`. Never put a name, email address or project description into a request.
- No credentials. Do not authenticate any connector. Do not use paid APIs.
- No sudo, no `brew install`, no global pip. Use `uv` (at `~/.local/bin/uv`) with a per-method venv inside your directory, and pin versions in a lock or requirements file.
- Hardware: Apple M4, 10 cores, 24 GB RAM, about 200 GB free disk. CPU only.
- Python that reads downloaded data should run with `-I` where practical. Keep downloaded data in its own folder, separate from your scripts.
- Time-box each sub-task to about 20 minutes. If something is blocked, record the root cause and move on.
- Writing style in any file you create: plain hyphen, never the em dash. In Markdown, put each full sentence on its own line.

## Required outputs (in your directory)

- `README.md`: what the method does, exact commands to reproduce, assumptions, limitations, versions and dates of every data source.
- Code and an environment lock file.
- `results/hits.csv` with this schema (one row per gene-intervention pair, all hits, not only the top):
  `method, gene, mechanism_label, intervention, intervention_id, intervention_class, max_clinical_stage, mechanism_class, direction_compatible, score_name, score_value, rank_within_gene, evidence_note, caveats, source`
  - `intervention_class`: nutrient, cofactor, approved_drug, clinical_candidate, preclinical, other.
  - `max_clinical_stage`: approved, phase3, phase2, phase1, preclinical, nutrient_supplement, unknown.
  - `mechanism_class`: bypass_supplementation, enzyme_inhibition_substrate_redirect, activator_or_chaperone, transcriptional_upregulation, cofactor_replacement, metabolite_lowering, other.
  - `direction_compatible`: yes, no, unresolved, judged against `desired_therapeutic_direction` for that row.
- `results/benchmark.csv`: one row per truth-set row that is relevant to your method: `truth_id, in_scope (true/false), reason_if_out_of_scope, recovered (true/false), rank_within_gene, top1, top3, top5, top10, notes`. Also list every hit that matches a `negative` or `negative_knowledge` row.
- `results/summary.md`: at most one page of findings.

## Final report to the coordinator (your last message)

At most 600 words: what you ran, key numbers (in-scope genes, recall on the positives, false positives on the negatives), the 10 most credible hits with one-line mechanisms, what the method cannot see, defects or surprises, and the paths of the files above.
Distinguish what you verified from what you only inferred.
