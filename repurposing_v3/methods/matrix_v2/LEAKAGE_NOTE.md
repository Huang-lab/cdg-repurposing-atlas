# Leakage note: Every Cure MATRIX scores (SPEC section 6, independence caveat)

MATRIX is a trained model that learns from drug-disease knowledge.
It may have seen the sealed test pairs, directly or through the knowledge graph.
A pass of this method on a sealed block must therefore be labelled "possible train-test leakage", never "validated".
A fail is not affected by leakage.

## What the MATRIX training data contained, according to its documentation

Each statement below quotes a file of the first program's copy of the public documentation (`kg_controls/data/matrix_repo_docs/`, from the repository `everycure-org/matrix`, commit 233511014e57e440f3e955a415971475b4fbda84, Apache-2.0) or the Hugging Face dataset card of the score table (`kg_controls/data/matrix_cards/matrix-scores.README.md`, commit 4a53314d0d354844464abd98409a406c42930691).

1. The pipeline trains on curated drug-disease treatment pairs.
   File `docs_src_pipeline_data_ground_truth_lists.md` (https://github.com/everycure-org/matrix, `docs/src/pipeline/data/ground_truth_lists.md`):
   "The MATRIX pipeline integrates several ground truth datasets to train ML models as well as validate and evaluate our drug repurposing predictions."
2. One training set is built from regulatory indications.
   Same file, section "EC Ground Truth Dataset":
   "It's a curated datasets that was developed collaboratively with medical experts to ensure good quality training pairs can be provided for the model. It should be KG-agnostic as it's directly extracted from regulatory authorities bodies."
   Approved indications of approved drugs are therefore probably in the training set.
3. A second training set is a published collection of validated treatment associations.
   Same file, section "KGML-xDTD Ground Truth Dataset":
   "providing a comprehensive set of validated drug-disease treatment associations ... is used for model training and validation."
4. The knowledge graph that supplies the embeddings contains drug-disease relations of its own.
   Same file: "Many of those relationships are directly mappable to edges in the our Knowledge Graph, some of them however are independently extracted from the KG (making them valuable for evaluation)."
   The score table is built on Every Cure KG v0.15.0 plus 151 proteomics gene-disease edges (dataset card, header: "Version: Every Cure KG v0.15.0 + ARPA 5.5 proteomics edges").
5. Held-out evaluation sets exist, but they are not training data and are not independent of the literature either.
   Same file: clinical trials (version 20230309, March to September 2023) and an off-label list (v0.1, derived from PrimeKG).
6. The public score table omits the pairs that were used in training.
   File `docs_src_pipeline_data_science_evaluation_deep_dive.md`:
   "In addition, we remove from the matrix any known positive or known negative pairs that were used by the model during training, so that these are not used in the computation of the metrics."
   Dataset card, column `y`: "Training label: `1` = known positive (treats), `0` = known negative (does not treat), `2` = unknown".

## What this means for the sealed test

- A drug that is an approved or published treatment of a disease node is probably a training positive for that node.
  If the public table dropped that pair (item 6), MATRIX has no score for it here, and the pair is treated as unscored (it ties at the minimum).
  This understates what MATRIX knows, so the dev and sealed numbers are not an upper bound for MATRIX.
  Of the 2,841 disease nodes that this baseline uses, 174 have fewer than 1,748 drug rows (`work/gene_mapping_summary.json`); the first program inferred, without a statement in the table, that the missing rows are removed training pairs.
- A truth pair whose drug-disease relation is a documented treatment (evidence levels 1 to 3 especially) can sit in the training data, in the knowledge graph, or in both.
  The truth builder collects treatments from the same literature that feeds the knowledge graph (guidelines, GeneReviews, trials).
  The overlap is not measurable from the public tables: no EC drug row carries a training flag.
  The first program verified this: `kg_controls/results/protocol_deviations.md` D2 says "all 63,454 rows that carry `is_known_positive`, `is_known_negative` or `y` have no Every Cure drug id, so none of the 39,444,648 EC-drug rows has a training flag".
- The gene-shuffle test (SPEC section 5, item 4) and the popularity baseline separate gene-specific information from a fixed menu of popular drugs.
  They do not remove leakage: a leaked gene-disease-drug triple is gene-specific information.
- The mapping from gene to disease uses Orphadata, the Monarch bulk file and MONDO only; it contains no treatment information and no truth label.

## Status of this baseline

- Method: Every Cure MATRIX scores as published, `transformed_treat_score`, no retraining, no tuning, no change of the first-program logic (README, DEVIATIONS.md).
- Training data of the method: as listed above; the exact composition of the private training sets is not public ("private datasets are only accessible to internal MATRIX developers", same documentation file).
- Gate label if it passes on a sealed block: "possible train-test leakage".
