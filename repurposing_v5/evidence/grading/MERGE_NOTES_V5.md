# Merge of the graded rows into the graded harvest (version 5)

This work is for non-commercial research use only.
Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.

This note belongs to `merge_graded_v5.py` and its table `evidence_graded_v5.csv.gz`.
The step turns the validated rows of the three blind grading passes into one evidence table.
The table has the 43 columns of `evidence_v3_consolidated_v5.csv.gz`, in the same order, and `atlas_v5/build_atlas_v5.py` reads it as the graded harvest when the file exists.
The step grades nothing, calls no model and no outside service, and reads no lead, no prediction and no packet.
`GRADING_NOTES_V5.md` leaves the combination of the passes to the owner, and the rules below fix it.

## 1 What goes in

- `grading/validated/rows_pass<N>.jsonl.gz` of the work folder: every validated row of a pass, with its status (`ok` or `demoted`), its reasons and its final level.
- `grading/validated/records_pass<N>.csv`: one line per record of the packets of a pass, with the flag `reviewed` and the claims of the grader.
- `consolidate_v3_records_v5.py`, imported for its list of columns, its reading of the rescue map, the version 4 libraries and equivalence groups, `map_item` and `add_curated_flag`.
- `make_assignments_v5.py`, imported for the rule that sends a record to a second grader and for the test that two sets of rows disagree, so that this step cannot read them differently from the step that made the packets of pass 3.

`validate_grades_v5.py --pass N` writes the files of `validated/`, and it must be run again after the grades of that pass change.
The script says so when a file of grades is newer than the validated rows of its pass.

## 2 Which rows count

1. Only validated rows that are not dropped count, because a dropped line never reaches `rows_pass<N>.jsonl.gz`.
2. The level is `e_level_final` and never the claimed `e_level`.
3. A demoted row is a mention at most and carries no negative evidence.
   In the table it has the design `review or hypothesis` (or `none` when its final level is E0), the direction `not stated`, the outcome `none`, the negative type `none`, the contra evidence `none`, no number treated and no variants.
   The builder therefore cannot place it in a group or in the tried-or-avoid table.
   Its design basis is `capped_to_mention`, and `mapping_basis` says which check failed and what the grader wrote.
4. A quote is carried only when the validator found it in the record and did not refuse it (`quote_missing`, `quote_too_long`, `quote_not_found` and `quote_does_not_name_intervention` are the refusals).
5. A no-intervention line never becomes a row, and a record with no line at all is not a record without an intervention.
6. An em dash in a quote, a name or a list of variants becomes a plain hyphen.

## 3 How the passes are combined

A record that pass 1 read, and that no E3-or-higher claim and no negative claim sent to a second grader, is taken as pass 1 wrote it.
Every other record is settled by intervention.
The rows of the three passes are grouped by `schema_v5.same_intervention`, which is the test of the validator and of the assignments, so a combination is its own group.
Each group is settled alone, with the strongest row of each pass.

| provenance (`source_subset` and the start of `mapping_basis`) | when |
| --- | --- |
| `graded pass 1 only` | the record was not sent to a second grader |
| `graded pass 1+2 agree` | pass 1 and pass 2 have the intervention with the same direction and negative type and the same level; the row of pass 1 is taken |
| `graded pass 1+2 agree, the lower level taken` | as above, with levels that differ by 1; the row with the lower level is taken, with its own design and outcome |
| `graded pass 3 supported by pass 1` | the groups disagree, and pass 3 has a row with the direction and negative type of pass 1; the row of pass 3 is taken |
| `graded pass 3 supported by pass 2` | the same, with the direction and negative type of pass 2 |
| `graded pass 3 supported by pass 1+2` | the same, with the direction and negative type of both |
| `graded pass 3 not supported by pass 1 or 2, mention` | pass 3 has a row that no other pass supports |
| `graded pass 1 alone, not confirmed, mention` | pass 1 has the intervention, and pass 2 and pass 3 do not confirm it |
| `graded pass 2 alone, not confirmed, mention` | pass 2 has the intervention, and pass 1 and pass 3 do not confirm it |
| `graded pass 1+2 differ and pass 3 did not settle it, mention` | the two passes differ and pass 3 wrote no row for the intervention or was not asked |

Pass 1 and pass 2 disagree for a group when one of them lacks the intervention, when the direction differs, when the type of negative evidence differs, or when the levels are 2 or more apart.
Levels are compared after the hard checks, and a demoted row counts as a mention: level E1, no direction and no negative evidence.
A mention in this table is a row with the design `review or hypothesis` and the level E1, as in section 2.
A record that is still waiting for a grader gives no row and is counted.
The record waits when pass 1 has not read it, when it was sent to a second grader who has not read it, or when the two sets disagree and no third grader has read it.

## 4 The columns

- `consolidated_row_id` is `graded:<batch>:<gene>:<form>:<record>:<n>`, with `n` the position among the rows of that batch, gene, form and record in the order of the table.
- `source_file` is `graded harvest`, `source_row_id` is `<batch>:<line>` of the row that was taken, and `mapping_basis` lists every row that the decision looked at.
- `record_ids` is the canonical identifier, `PMID:` and digits or `NCT` and digits, and `ledger_indices` is empty.
- `quote` is the verified quote.
- `e_level_derived` is the final level, and `e_level_source` is empty.
- `direction`, `outcome_kind`, `design`, `scope`, `kind`, `n_treated`, `variants_concerned` and `negative_evidence_type` are the values that the grader wrote, which the validator has checked, except for a mention (section 2).
- `contra_as_written` is the contra evidence of the grader.
- `needs_regrade` is False and `regrade_reasons` and `conflict_partners` are empty, because a grader has read every row.
- `from_curated_truth_set` is False, and `matches_curated_truth_pair` is the flag of the consolidation (`add_curated_flag`) against the 33 curated rows.
- `record_marks` is empty, so the builder shows a graded record as `not yet checked` until the verification script of the cited records has looked at it.
- `design_basis` is `stated_in_row` or `capped_to_mention`, and `form_basis` is `named_in_graded_unit`.

## 5 Genes, forms and items

The gene and the disease form come from the unit of the packet.
The class of the form, the list of the forms of the gene and the status of the gene come from the rescue map and the gene universe, read by the functions of the consolidation.
A form label that is not a form of the gene in the rescue map stops the step.
An item maps to the version 4 libraries with `map_item` of the consolidation, which matches exact names and the aliases that the curated truth set lists for the same name.
Those aliases serve the mapping of names only, as in the consolidation, and no curated row is read as evidence here.
The step tries each name that the grader listed, in this order: the name as written, the text outside its brackets, the words inside them, then the next name after a semicolon.
After those names it tries each of them without the words of a dose form or of a way of giving at its start and its end (supplementation, therapy, treatment, oral, high-dose, extended-release, tablets and a few more), so that "oral mannose" and "high-dose pyridoxine" reach mannose and pyridoxine.
A name that still reaches no library is looked up in `evidence/graded_name_aliases_v5.csv`, a short table of exact synonyms that the builder curated and the owner has still to read (an abbreviation, a chemical name, a salt or an ion of the same compound), and the target of an alias must itself reach a library item, which a test checks.
A class (corticosteroids, bisphosphonates, cholinesterase inhibitors), a diet, a gene or cell therapy and a biologic that no library holds are not aliased.
The names of one such measure are pooled by the table of concepts that follows, and a name that is in neither table stays unmapped.
The first name that reaches a library identifier or an equivalence group wins, and `mapping_basis` says which one when it is not the first name.
An item that reaches none keeps `name:` and its first name in lower case as `unmapped_id`, and it is never dropped.

### The names of one measure

A name that `evidence/graded_concepts_v5.csv` lists stands for its concept, and a concept is tried before the libraries, name by name, in the order of the names that the grader listed.
The table holds the measures that records name in several ways and that no library holds as one item.
They are the diet of galactosemia (galactose-restricted, lactose-restricted, dairy-free and some thirty more names), the diet of hereditary fructose intolerance, the lactose-rich diet of `PGM1-CDG`, a hematopoietic stem cell transplantation (HSCT, bone marrow transplantation, allogeneic stem cell transplantation), G-CSF, the classes of drugs that records name in the singular and in the plural (corticosteroids, bisphosphonates, cholinesterase inhibitors, SGLT2 inhibitors), the immunoglobulin that is given into a vein, growth hormone, three rescues of a laboratory model by the wild-type gene (`LARGE`, `EXTL3`, `SEC23A`) and the ion of magnesium.
A concept has the key `name:` and its own name in lower case, its `library_name` is the name that readers see, and its `library_basis` is `concept`.
A class and one member of the class are different items: pamidronate is not in bisphosphonates, prednisolone is not in corticosteroids and pegfilgrastim is not in G-CSF.
Lactose-free milk is not in the diet of galactosemia, because the lactose of lactase-treated milk is split into glucose and galactose and the galactose is still there.
The salts of magnesium are the one concept whose names reach library items, on purpose: a controlled trial of one salt and a rescue in cells with another salt are about the same ion, and the libraries hold the salts apart.
A test keeps every other name of the table away from the libraries, so that a compound that a library holds goes to the alias table and keeps the key of its library item, which the curated rows use too (hydroxypropyl-beta-cyclodextrin is such a compound).
A name that says no measure ("dietary measures", "supportive care", "treatment") is general care, whatever the grader wrote, and `mapping_basis` says so.
No group counts a row of general care, and the row stays in the table.
`intervention_as_written` is the first name that the grader listed.
A `combination` of the grader is split at `plus`, `and`, `+` and `&`, each part is mapped alone, and the row has the key `combo:` and the sorted keys of the parts, as the combinations of the consolidation have.
When a part reaches no library, `combination_components` stays empty, so that the builder names the combination by its text and does not grade it.

### The two forms of a gene

The five genes that have two forms in the rescue map and graded rows (`COG4`, `DHDDS`, `GNE`, `NUS1`, `SLC37A4`) have the same names for both forms, so the packets of the two forms held the same records and the graders wrote the same rows twice.
`evidence/graded_form_assignments_v5.csv` is a table that the builder curated and the owner has still to read: for a gene and a record it gives the form that the record is about (recessive or dominant) and the words of the record that say so (for example "biallelic", "de novo", "Saul-Wilson", "GNE myopathy", "glycogen storage disease type Ib").
A test checks that every phrase is in the text of its record.
A record in the table keeps the rows of its form only; a record that is not in the table says nothing about the form, so it is kept once, with no form, and the builder shows it under every form of the gene with the warning that the source does not say which form it means.
A gene with one form is not touched.

## 6 Choices where the notes of the grading were silent or disagree

1. The grading notes send a record to pass 3 when the levels of an intervention differ by 1 or more, and the owner's rule takes the lower of two levels that differ by 1.
   The two overlap for a difference of exactly 1, and this step settles that difference with the lower level of pass 1 and pass 2, so a gap of 1 never needs the third grader.
   A gap of 2 or more is a disagreement.
   The constant `AGREE_MAX_LEVEL_GAP` holds this choice.
2. The row with the lower level is taken whole, so that the design, the outcome and the level stay together and the builder never shows a guideline at level E4.
3. Scope is not part of the test of agreement.
   When pass 1 and pass 2 agree and give different scopes, the lower scope is taken (general care, then symptom, then cause), because a cause earns a place in groups 1 and 2 and a symptom earns the separate block.
4. Support is judged after the hard checks, so a demoted row supports nothing beyond a mention.
5. Support needs the same intervention, the same direction and the same type of negative evidence, and does not need the same level.
   A row of pass 3 that is supported is taken at its own level, whether that is higher or lower than the levels of the passes that support it.
6. When pass 3 read the record and wrote no row for a group, a row of pass 1 or 2 that nobody confirms is a mention, and it is kept so that the mention stays on record.
7. When two rows of one pass fall in one group, the stronger row is used, and the count of the rows left behind is printed.
8. A record that waits for a grader gives no row, and `--write` refuses to write while any record waits or a file of grades is newer than its validated rows, unless `--allow-incomplete` says so.
9. The graded records have no check mark, because the protocol makes `verify_cited_records_v5.py` the check of a cited record and that script reads only the consolidated table and the curated additions.
10. The first name of the grader is the name of an unmapped item that is in neither table, so two names of one compound that no library holds stay two items unless a line of the alias table or of the table of concepts joins them.
    Pooling rows by the synonyms that the graders list was tried on the rows of pass 1, and it chains classes and different drugs together (prednisone, prednisolone and corticosteroids; a drug and its class), so it was not done.
    The alias table and the table of concepts of section 5 are the way to pool synonyms, each line curated and each with its note, and a row that is not pooled keeps all of its own evidence.
11. A grader that lists several salts of one compound (magnesium L-threonate and magnesium sulfate for one record) maps to the first listed name that reaches a library, which can be a salt that the record did not study.
    For magnesium the table of concepts makes every salt one item, so a controlled trial of one salt counts against a rescue in cells with another salt (magnesium for `MAGT1`).
    For the salts of other compounds the first listed name still decides, and the table keeps the name as written in `intervention_as_written`.

## 7 What the table cannot say

- Levels come from titles, abstracts and trial records read by model graders, and not from full texts.
- A record that was not harvested or not graded is not in the table, and a gene with no row may simply be unstudied here.
- The agreement of two graders does not make a row true, and the third grader sees the two earlier sets by design.
- A name that no library holds exactly (a class, a diet, a gene therapy, a salt that the libraries spell differently) stays unmapped, so the builder gives it no safety grade and cannot pool it with a library item of the same compound.
- A concept has no library item either, so it has no safety grade, and its row says that no grade could be built.
- The two tables of names hold what the builder could see in the rows of this version, and a name of a later round that they do not hold stays a separate item until a line is added.
- Every row is evidence about a treatment idea and never a recommendation.

## 8 How to run it

From the repository root, after `validate_grades_v5.py --pass N` for every pass that exists:

```
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/merge_graded_v5.py
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/merge_graded_v5.py --preview
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/merge_graded_v5.py --write
```

The first command is a dry run that prints the counts and writes nothing: the records of each pass and those that still wait, the rows by design, level and provenance, the items that reach a library, the units with no row and the rows capped to a mention.
`--preview` adds how many pairs of the graded rows alone the builder would place in each group.
`--write` writes `evidence/evidence_graded_v5.csv.gz`, or the file that `--out` names, with sorted rows and the same bytes on every run.
The tests are in `repurposing_v5/tests/test_v5_merge_graded.py`.
