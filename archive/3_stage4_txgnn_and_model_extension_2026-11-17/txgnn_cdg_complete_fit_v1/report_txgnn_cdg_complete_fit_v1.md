# Complete seed-1 TxGNN fit and CDG score export

## Main finding

**The requested fitting protocol completed and the reusable model and all supported CDG scores were saved. However, the held-out results do not support using this model to nominate CDG therapies.** Indication disease-macro average precision (AP) was **0.001524**, below both the seeded-random baseline (**0.001787**) and training-only drug popularity (**0.085226**). Contraindication AP was **0.010926**, above seeded random but below popularity (**0.095811**). These are ranking metrics, not accuracy percentages or response probabilities.

One genuine pretraining epoch processed **8,073,696 directed training edges** in **7,885 batches**. Prespecified early stopping ended fine-tuning at **epoch 180**, selecting **epoch 80**. This was a completed early-stopping schedule, **not a resource-capped partial fit** and not proof of convergence or predictive validity. There was one model seed and no deployment refit.

All **7,957 native graph drugs** were scored for **69 mapped native disease contexts**: 52 gene-associated contexts and 17 separately handled umbrella/unresolved contexts. The exports contain **1,670,970 annotated rows**, including auxiliary off-label use. The 147 catalog genes without an unambiguous mapped context did not receive proxy predictions. All 198 genes and 209 recorded mechanism entries have explicit coverage records.

## Inputs and leakage controls

- Frozen PrimeKG graph: 129,375 nodes, 10 node types, 17,080 disease nodes, 7,957 drug nodes, 30 base relations and 50 directed relation types. The cache contains 4,050,064 relation-specific canonical edges before quarantine.
- Raw graph SHA-256: `0a5a010fcd88dcec572a573d98c26c1c244a11567092b6161d3ded611cfb5c69`.
- Existing reviewed mappings were retained. Full-dictionary literal review added the unique catalog phenotype **Baratela–Scott syndrome** for XYLT1 as a distinct native context. The explicitly named **CDG syndrome type 4** node remained gene-unassigned. Generic peeling-skin and portal-vein-thrombosis terms were not promoted to gene-specific mappings.
- Native-ID/exact-normalized-label groups and the existing seed-42 assignments were frozen before considering treatment availability. This is not exhaustive clinical synonym resolution. Compound native IDs remain whole graph identities.
- Disease-node assignments: **11,907 train; 1,701 validation; 3,360 test; 69 CDG-reserved; 43 exploratory-excluded**. The 43 previously pilot-exposed test nodes are excluded from final test reporting and remain treatment-quarantined.
- All held-out, exploratory-excluded and CDG indication, contraindication and off-label edges **and their reverses** were removed before pretraining, encoding and prototype construction. Treatment-negative disease domains were training-only, with known positives rejected.
- Molecular/context edges and the nodes themselves remain. This is **transductive zero-treatment-label prediction**, not unseen-node generalization.

## Model and fitting methods

The model retains the pinned official TxGNN HeteroRGCN/DistMult-prototype architecture. The leakage-aware grouping, deterministic complete-edge iterator, negative filtering, validation schedule, persistence and evaluation wrapper are the task-specific implementation; this is not claimed to reproduce the published benchmark exactly. [1, 2]

| Setting | Value |
| --- | --- |
| Upstream revision | `0e0203c3939f7d12da27aaf10e55daaff5424023` |
| Model / order / negative seeds | 1 / 1001 / 2001 |
| Input / hidden / output dimensions | 100 / 100 / 100 |
| Prototypes / attention | 3 / off |
| Similarity / aggregation / coefficient | all-nodes profile / rarity / 0.7 |
| Neighborhood path | Exact two-layer full-neighbor blocks; no fanout reduction |
| Optimizer | AdamW, betas 0.9/0.999, epsilon 1e-8, weight decay 0.01 |
| Pretraining | One shuffled exactly-once edge pass, batch 1,024, LR 0.001 |
| Final pretraining batch | 480 edges |
| Decoder reset | One, before fine-tuning |
| Fine-tuning | At most 500 epochs, LR 0.0005 |
| Validation / selection | Every 10 epochs; equal mean of relation-specific disease-macro AP for indication and contraindication |
| Improvement / patience | At least 0.0001 / 10 validation checks |
| Actual stop / selected epoch | 180 / 80 |
| Selected validation macro AP | 0.008238906529 |

Validation trajectories diverged: at epoch 80 indication AP was approximately 0.002014 and contraindication AP 0.014464; at epoch 180 they were approximately 0.007887 and 0.006421. The prespecified combined criterion selected epoch 80 despite later indication improvement. **No post-test checkpoint switch or retraining was performed.** This selection trade-off is important for an indication-focused application.

Weights were frozen before the final test. The selected checkpoint SHA-256 is:

`c1401769d96e2290a6c92163e8d7cea448211e41f6ea66ff3a3cee17514e38c7`

## Held-out evaluation

Every evaluable disease was ranked over **all 7,957 drugs**, without treatment-label-based candidate restriction. Evaluation includes only disease–relation strata with at least one known positive; unlabeled candidates are not experimentally verified negatives. Macro averaging gives each evaluable disease equal weight within a relation. Relations are reported separately. Rank ties use ascending type-local drug ID. Filtered ranks remove other positives of the same relation; unfiltered recall retains the full universe.

| Relation | Diseases | Known positives |
| --- | --- | --- |
| contraindication | 228 | 5334 |
| indication | 265 | 1554 |

| Relation | Method | Macro AP | Macro AUROC | Recall@20 |
| --- | --- | --- | --- | --- |
| contraindication | TxGNN_seed1 | 0.010926 | 0.543304 | 0.006552 |
| contraindication | seeded_random | 0.003488 | 0.492641 | 0.001645 |
| contraindication | train_popularity | 0.095811 | 0.954415 | 0.071443 |
| indication | TxGNN_seed1 | 0.001524 | 0.384421 | 0.000000 |
| indication | seeded_random | 0.001787 | 0.514725 | 0.002278 |
| indication | train_popularity | 0.085226 | 0.880266 | 0.159723 |

Full per-disease AP/AUROC, filtered MRR and hits@10/20, unfiltered recall@10/20, prevalence and supplementary sampled-1:1 AP are in `heldout_disease_metrics.csv` and `heldout_macro_metrics.csv`.

**Interpretation:** the model failed the training-popularity baseline for both relations. For indication it also fell below the single seeded-random AP baseline, and recovered no known indication positives within the top 20 (macro recall@20 = 0). Contraindication ranking exceeded seeded random but remained much worse than popularity. One seed and one random realization do not provide between-seed stability estimates or a statistical test of these differences. Sampled 1:1 AP is supplementary and must not replace the full-candidate result or be read as efficacy/accuracy.

## CDG prediction scope and files

| Export | Annotated rows | Scope |
| --- | ---: | --- |
| `cdg_gene_disease_scores_v1.parquet` and `.csv.gz` | 843,442 | Indication and contraindication; 53 gene–native-context pairs across 52 distinct native contexts |
| `cdg_gene_offlabel_scores_v1.parquet` and `.csv.gz` | 421,721 | Auxiliary off-label scores for the same gene-context pairs |
| `cdg_umbrella_unresolved_scores_v1.parquet` and `.csv.gz` | 270,538 | Primary relations for 17 gene-unassigned native contexts |
| `cdg_umbrella_unresolved_offlabel_scores_v1.parquet` and `.csv.gz` | 135,269 | Auxiliary off-label scores for those 17 contexts |

There are **1,647,099 distinct native drug–disease–relation scores** (69 × 7,957 × 3). Gene annotation duplicates one native context shared by two catalog genes, producing the larger annotated row count; those are the same graph prediction, not independent gene-specific evidence.

`cdg_top20_review_v1.csv` contains **2,800 exploratory review rows**, not clinically promoted leads. `slc35a2_predictions_v1.csv` contains **23,871 rows**: all drugs in all three relations for the mapped SLC35A2-CDG context. There is no separately verified brain-mosaic/MOGHE node, and no transfer of this score to that unsupported context.

The tables preserve native IDs/names, gene/context mapping status, model ID and checkpoint hash, raw relation-specific score, within-relation rank, candidate count, known-graph-label flags, protocol-completion status and top-20 indication/contraindication overlap. Off-label scores remain explicitly auxiliary. A high contraindication rank is not a validated safety prediction; a score difference is not net benefit. Neither raw score nor sigmoid-transformed score is a calibrated efficacy probability.

All **207 native context–relation strata** had finite, nonconstant scores. Constant-score diagnostics and exact-tie handling are nevertheless included in the exports. No allele, inheritance, mechanism or tissue-mosaic context was silently inferred from a gene name. `cdg_coverage_v1.csv` records all **198 genes / 209 mechanisms**, with mechanism-specific mapping explicitly unverified rather than inferred from generic gene-context availability.

The reserved CDG nodes have **zero known indication labels** and 49 known contraindication labels in one node. Consequently this dataset cannot estimate CDG-specific indication accuracy; the broad held-out benchmark does not validate CDG efficacy.

## Saved model, reproducibility and verification

`txgnn_cdg_seed1_model_v1.zip` is the standalone model bundle (170,593,388 bytes). It includes selected weights, exact training graph and fixed random graph input features, native node dictionary, configuration, hashes, final optimizer/RNG/progress resume state, pinned source/license, environment instructions, loader/scorer, code and real-data qualification fixture. Fixed graph inputs are restored explicitly; weights alone are not the complete inference state.

- **28 tests passed** in the freshly extracted archive, including complete iteration, split/negative filtering, block/full score and gradient agreement, persistence, optimizer resume, metric ties/undefined strata and all three decoder paths.
- **60 packaged-file hashes and ZIP CRC checks passed.**
- A fresh standalone process reproduced all **7,957 × 3 SLC35A2 scores and ranks** exactly at the saved float precision. All CDG tables were generated through the portable loader from the same selected checkpoint.
- Complete prediction tables passed native-key uniqueness, expected row counts, finite-score, rank/order and compressed-CSV/Parquet round-trip checks. There are no flat-score strata.
- The final resume state is separate from the selected inference state: epoch 180 is the stopping state, while epoch 80 supplies predictions.

Archive SHA-256:

`ba8668f7e0c76ea693f7569a9b0f4af2694e022fdbf30fdb46fa176e09c1a864`

After extraction, install the pinned environment and vendored source as described in the bundled `README.md`. Then score a native disease ID, for example:

```bash
PYTHONPATH=code .venv/bin/python code/portable.py --bundle model --disease-id 10478 --out slc35a2_rescored.csv.gz
```

Only load trusted pickle-compatible model/graph files. The archive does not require author model weights, previous saved score lookups or the original raw graph for inference. Training/re-fitting requires the original frozen inputs and a separately authorized run.

## Resources and remaining limitations

- One temporary 32-GB CPU worker, two training threads, one model seed; no GPU/API training, second seed or deployment refit.
- Conservatively accounted execution: **9.03 hours**, including qualification, fitting, evaluation, export, archive tests and final-verification allowances, below the 10-hour cap. This is not a billing quote or CPU-hours.
- Maximum monitored training RSS: **14.47 GB**, below the 28-GB approved ceiling; the monitor used a 27.5-GB safety stop.
- A model-manifest publication attempt failed before test evaluation because the result store does not support filesystem rename; a one-shot JSON publication repair was applied. It changed no model, sampling, selection or scores; recovery time is included in the resource accounting.

The key limitation is predictive performance, not missing score files. Scores should be used for software/methodological exploration only. They do not establish functional rescue, treatment effect, safety, clinical eligibility or mechanism-specific applicability. The graph is incomplete, negative examples are unlabeled, grouping is not exhaustive clinical equivalence, 147 genes lack a supported graph context, and one seed does not establish stability. No experimental validation or clinical drug recuration was performed. Existing accepted CDG manuscript, deck, software, pilot and benchmark artifacts were left unchanged.

Generated: 2026-11-19T01:58:47.307181+00:00. Detailed code, test outputs, training/validation histories, resource receipts, mappings, explicit type-local dictionary and checksum manifests accompany the deliverables.

## References

1. txgnn/TxGNN.py. [cited 2026 Nov 18]. Available from: https://github.com/mims-harvard/TxGNN/blob/0e0203c3939f7d12da27aaf10e55daaff5424023/txgnn/TxGNN.py
2. reproduce/train.py. [cited 2026 Nov 18]. Available from: https://github.com/mims-harvard/TxGNN/blob/main/reproduce/train.py
