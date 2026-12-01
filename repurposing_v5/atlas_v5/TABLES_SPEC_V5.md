# The public tables of version 5: what each column means

This file is the contract between the builder of the tables (`build_atlas_v5.py`) and the explorer page (`explorer_v5_template.html`).
Both are written against it, and the final `TABLES.md` of the package is made from it once the results exist.
This work is for non-commercial research use only.
Every row is a hypothesis for bench evaluation and never a recommendation or medical advice.
Every number on a page says what limits it.

## The unit and the lists

The unit is a gene and a disease form (recessive, dominant, somatic, X-linked or not resolved), because evidence does not transfer between forms.
For each gene and form there are three groups in this order and a separate block.

1. Group 1: used in patients with this condition, aimed at its cause, with benefit reported and no typed negative evidence.
2. Group 2: worked in a laboratory model of this condition.
3. Group 3: predicted, by a rule above the bar or by donor loading of transporters.
4. Block 4: treatments aimed at a symptom, reported in genotyped patients (kept apart, never mixed into the groups).

Inside groups 1, 2 and 4 the order is the evidence level, the study design, the K1 score and the name.
Inside group 3 the order is the safety grade (S1 and S2 before S3), the K1 score and the name.
A gene and form with no row in a group shows the sentence "none found" for that group, and a gene with no predicted lead that meets the bar says so.

## `cdg_198_treatment_hypotheses_v5.csv`

One row per gene, disease form and intervention.
An evidence row that the second reading found not to bear out (its record is about another disease, reports no gene test, is not a model of the condition, does not show the effect, or the item names no drug) is set aside and is in no row.

| Column | Meaning |
| --- | --- |
| `gene` | HGNC symbol of one of the 198 CDG genes. |
| `disease_form` | Name of the form, for example `PMM2-CDG`. |
| `inheritance` | `recessive`, `dominant`, `somatic`, `X-linked` or `not resolved`. |
| `cdg_status_of_gene` | Whether the gene is an established CDG gene or a candidate, from the CDG gene catalog of version 3. |
| `group` | 1, 2, 3 or 4 as above. |
| `group_label` | The words of the group in plain English. |
| `rank_in_group` | Position inside the group, starting at 1. |
| `intervention` | The name a reader knows (L-fucose, not 6-deoxy-L-galactose). |
| `intervention_kind` | `approved drug`, `investigational`, `nutrient`, `diet`, `biologic`, `gene or cell therapy` or `combination`. |
| `library_id` | Identifier in the version 4 libraries, or the item's own identifier if it is not in them. |
| `approval_status` | `approved for humans (ChEMBL phase 4)`, `approved somewhere, not confirmed`, `dietary supplement`, `investigational` or `not a medicine`. A combination of medicines of the drug library that all have phase 4 has phase 4. The status approved somewhere, not confirmed says that this project has no ChEMBL phase for the item, and the caveat says why: the item or a part of it is not in the drug library and was not looked up, or ChEMBL does not show phase 4. |
| `evidence_level` | `E0` to `E5` of the rubric of the literature check; empty for group 3. |
| `study_design` | `guideline or consensus`, `trial with results`, `cohort of 5 or more`, `case report or small series`, `trial without results` (a registered interventional trial with no reported results, E4 in the rubric), `patient cells or disease model`, `mechanism only`, `review or hypothesis` or `none`. |
| `direction` | `benefit`, `no benefit`, `harm`, `mixed` or `not stated`. |
| `outcome_kind` | `clinical`, `biochemical`, `cellular` or `none`. |
| `number_treated` | Number of patients treated, where a record states it. |
| `variants_concerned` | Variants or alleles the evidence applies to, where a record states them. |
| `scope` | `aimed at the cause`, `aimed at a symptom in genotyped patients` or `general care` (general care is never scored). |
| `evidence_records` | Cited identifiers, `PMID:` and `NCT:` joined by `;`. Every record stays in each row that cites it, and the sources table gives the result of its check. A row that carries a sentence of the second reading also lists the records of that sentence; a predicted row has no record of its own and lists only the records of such a sentence. |
| `evidence_quote` | A quote of at most 25 words that a script found in the record. |
| `evidence_basis` | `graded literature`, `curated record of version 3`, `curated record of version 3, records not confirmed` (a curated row whose cited records all fail the script check, which keeps its place and says so) or `both`. |
| `rule` | For group 3, the rule that produced the lead (an engine rule, a cofactor evidence kind, or `donor loading of a transporter`). |
| `rule_family` | `supply`, `reduce`, `direct`, `indirect` or `donor loading`. |
| `rule_track_record` | A sentence: "for other genetic diseases with a known treatment, n of N leads found by this rule were a known treatment (x percent, 95 percent interval a to b); this is the rule's past record, not the chance that this lead works in CDG". Empty for donor loading, which has no record. |
| `rule_tested` | `tested` or `untested`. |
| `k1_score` | The score of the frozen model that block D tested. |
| `donor_loading_note` | For donor loading only: "needs some working protein, and no test on other diseases supports it". |
| `safety_grade` | `S1`, `S2`, `S3` or `S4`. |
| `safety_reasons` | Codes of the reasons joined by `;`. |
| `safety_sentences` | The fixed plain-English sentences of the reasons; no sentence is written by a model. |
| `organ_flags` | Organs that the condition involves and that a label warning matches. |
| `label_ids` | Identifiers of the single-substance US labels that the grade rests on, or `no US label found`. |
| `negative_note` | Typed notes that do not move the pair to the avoid table: non-response in some patients, no effect on one organ, and mixed results (a source whose direction is mixed counts as benefit for the group that it earns, with this note). |
| `conflicting_evidence` | `True` when sources disagree. |
| `caveats` | Plain-English limits of this row. A sentence of the second reading, written after a reader opened the records, states one fact of them in at most 45 words and ends with the identifiers of its records in brackets. A row of group 2 whose outcome kind is clinical says that the clinical outcome was measured in an animal model, not in people, because a culture of cells has no clinical outcome. |
| `hypothesis_statement` | The constant sentence "A hypothesis for laboratory testing, not a recommendation." |

## `cdg_198_tried_or_avoid_v5.csv`

One row per gene, disease form and intervention that was tried and did not help, may harm, or must be restricted.
Only harm, futility in a controlled trial and a documented mechanistic reason put a pair here; conflicting evidence is its own state, which a source of the negative type conflicting puts a pair in by itself and which typed negative evidence puts a pair in when the pair also has a benefit.

| Column | Meaning |
| --- | --- |
| `gene`, `disease_form`, `intervention`, `library_id` | As above. |
| `reason_type` | `harm`, `futility in a controlled trial`, `documented mechanistic reason`, `does not transfer between forms` or `conflicting evidence`. |
| `evidence_records`, `evidence_quote` | As above. |
| `note` | The reason in plain English, for example "galactose is restricted in this deficiency"; a record that a script flagged adds the one fixed sentence that says so. A sentence of the second reading is added as for the caveats. A row that rests on a rule of this project and cites no record (the donor module, or the rule that hides a supply lead for a gain-of-function form) says that it is a rule of this project and not a published report. |

## `cdg_198_per_gene_summary_v5.csv`

One row per gene (198 rows).

| Column | Meaning |
| --- | --- |
| `gene`, `disease_forms`, `cdg_status_of_gene` | As above. |
| `n_group1`, `n_group2`, `n_group3`, `n_symptom`, `n_avoid` | Row counts. |
| `first_group1`, `first_group2`, `first_group3` | The first intervention of each group, or empty. |
| `status_statement` | For example "a treatment used in patients is on record", "laboratory rescue only", "no lead meets the bar yet". |

## `cdg_v5_method_scorecard.csv`

Every model on every test block with the role of the block, from the scorer outputs only.
Before a scoring run of block D exists the file holds its header and no row, and the explorer then says that block D has not been scored.
A model that was not scored has no row.

| Column | Meaning |
| --- | --- |
| `track`, `model`, `block` | `drug` or `nutrient`; the registered model; the block. |
| `block_role` | `training`, `used before` or `blind`. |
| `covered`, `top10_hits`, `mean_percentile_rank`, `reciprocal_rank`, `verdict` | The numbers of the scorer. |
| `gene_shuffle_p`, `power_class` | The shuffle p value and `confirmatory`, `low power` or `inconclusive (power)`. |
| `registered_test_passed` | For the primary model only. |

## `cdg_v5_evidence_sources.csv`

Every paper and trial cited anywhere, with the result of the automatic check.

| Column | Meaning |
| --- | --- |
| `record_id`, `record_type` | `PMID` or `NCT`. |
| `title`, `year` | As the script found them, else as the lists of records checked by hand store them. |
| `check_result` | `checked`, `title mismatch`, `not found`, `retracted` or `not yet checked`. A record is `checked` when a script found it and its title or abstract names the gene or a name of its disorder for at least one row that cites it, or when it is on a list of records checked by hand; this does not show that the record says what a row claims. A record that no script has checked yet is `not yet checked` and is never shown as `checked`. |
| `rows_citing` | How many rows of the tables cite it. |

## Rules for every page and table

- Plain English throughout; no word a non-specialist cannot read without a gloss.
- Every number carries what limits it.
- No external script, font or image is loaded; links go out to PubMed, a DOI or a trial registry from a fixed allowlist, and downloads are plain links to the served tables.
- The non-commercial research statement is on the first page and in the footer.
