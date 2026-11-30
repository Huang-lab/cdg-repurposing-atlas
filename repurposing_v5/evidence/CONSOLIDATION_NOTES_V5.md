# Consolidation of the version 3 treatment records (version 5)

This note belongs to `consolidate_v3_records_v5.py` and its table `evidence_v3_consolidated_v5.csv.gz`.
It describes the first half of the evidence layer of version 5 (protocol section 8.1): what the earlier rounds already know about treatments for each CDG gene and disease form, in one table.
The harvest of new literature is a separate step and is not read here.
This work is for non-commercial research use only.
Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.

## 1 What the step does

The script reads five tables of version 3 and writes one row for every gene of every source row.
It keeps what each source says, in the same words, and adds a small set of typed columns: study design, direction, kind of outcome, scope, number treated, variants, type of negative evidence and the level of `repurposing_v3/litcheck/RUBRIC.md` that follows from them.
Nothing is guessed: where a source is silent the cell stays empty or says `not stated`, and where its words allow several readings the lowest one is taken.
Every mapped value names the phrase of the source cell that it rests on (column `mapping_basis`, written `field<-row.column: phrase`), the build stops when a phrase is not in its cell, and a test checks all of them again.
The step reads no model output: no score, rank, lead, prediction table, harvest file or label block, and the columns of the sources that say how a pair was proposed or ranked are never read.
The curated truth set of 33 rows is used for DESCRIPTION only.
Its rows stay in the table flagged `from_curated_truth_set=True`, so that later code can leave them out of any test.
The table is deterministic: two runs give the same bytes, and a test compares the committed file with a fresh build.

## 2 What each source holds

| Source | What its rows are |
| --- | --- |
| `repurposing_v3/shared/truth_set.csv` | 33 curated treatments `T01` to `T33`, each with a gene, an item, a class, a label (`positive_strict`, `positive_weak`, `symptomatic`, `negative`, `negative_knowledge`), a tier and short notes. |
| `repurposing_v3/shared/cdg_benchmarks.csv` | 11 benchmark routes `B01` to `B11`, with an evidence phrase, a mechanism, a category, limitations and the numbers of the references of the first program. |
| `repurposing_v3/shared/cdg_candidates_ranked.csv` | 16 curated candidate contexts `C01` to `C16` with a tier, a rescue statement, a scope, functional and clinical evidence, a status and reference numbers; only these evidence columns are read. |
| `repurposing_v3/validation_package/inputs/shortlist.csv` | 45 pairs `P01` to `P45` that were graded with the rubric, with an evidence level, a one-line summary, a statement of contra-evidence, PubMed identifiers and trial identifiers. |
| `repurposing_v3/benchmark/results/litcheck_v3_pairs.csv` | 321 blinded pairs `Q0001` to `Q0321`, graded with the rubric from title, abstract and trial records. |

The 321 pairs of the blinded check are 305 ordinary pairs, 8 textbook positives and 8 nonsense pairs, and all 16 are kept.
How a pair was proposed (hit or control) is not carried, because it describes a model; the two kinds are written `pair` in `source_subset`.
Side inputs are used only for lookups and flags, never as rows: the rescue map and the gene universe of version 3, the three version 4 libraries and `equivalence_v4.csv`, `checked_sources_v4.csv`, the retired identifiers of `biochemical_rules_v4.py`, the graders' files `litcheck/grading/grades_*.csv` and `atlas/inputs/sources/pair_notes.csv`.
The hand-written leads of version 4 and `proposals_v5.csv` are hypotheses and not records, so they are not rows of this table.

## 3 From source column to new column

| Source | Source column | New column | How |
| --- | --- | --- | --- |
| all | `truth_id`, `benchmark_id`, `id`, `pair_id` | `source_row_id`, `consolidated_row_id` | copied; the second adds the source and the gene |
| all | the gene cell (`gene`, `genes`) | `gene_as_written`, `gene` | one row per gene; a cell that is not a gene symbol leaves `gene` empty |
| all | rescue map `mechanism_label`, `inheritance` | `form`, `form_label`, `forms_of_gene`, `form_basis` | section 6 |
| all | gene universe `evidence_tier`, `scope_boundary` | `cdg_status_of_gene`, `cdg_scope_of_gene` | copied |
| all | the item cell (`intervention`, `drug`, `intervention_name`) | `intervention_as_written` | copied |
| litcheck | `intervention_id` | `library_id`, `library_name`, `library_track` | the `v3_ids` link of `L_therapeutics_v4.csv` |
| truth set, benchmarks, candidates, shortlist | the item cell and the aliases of the truth set | `library_id`, `equivalence_group`, `unmapped_id`, `item_key` | section 7 |
| truth set | `intervention_class` | `kind` | nutrient and cofactor give nutrient; repurposed drug gives approved drug; the two investigational classes give investigational |
| candidates | `status` | `kind` | the first words (approved, labeled, investigational), else the flags of the library |
| benchmarks, shortlist | the library flags | `kind` | nutrient, else approved drug, else investigational; a combination is named by the row (`T07`, `B06`, `B07`) |
| truth set | `label`, `mechanism_class` | `direction`, `scope` | `symptomatic` gives scope symptom; a bypass, supply, cofactor, transcription or toxin-clearance class gives scope cause |
| truth set | `notes` | `design`, `n_treated`, `negative_evidence_type`, `variants_concerned` | the phrase of the notes (see `mapping_basis`) |
| truth set | `source_table_id` | `matches_curated_truth_pair`; the form, the design or the number where the row itself is silent | the linked row of benchmarks or candidates, marked as linked |
| benchmarks | `evidence`, `category`, `mechanism`, `limitations` | `design`, `direction`, `outcome_kind`, `scope`, `negative_evidence_type`, `form`, `variants_concerned` | section 4 |
| benchmarks | `source_indices` | `ledger_indices` | copied; these are numbers of a reference list, not PubMed identifiers |
| candidates | `tier`, `functional`, `clinical`, `rescue`, `scope`, `group`, `direction` | `design`, `direction`, `outcome_kind`, `n_treated`, `scope`, `form`, `variants_concerned`, `negative_evidence_type` | section 4 |
| candidates | `refs` | `ledger_indices` | copied; these are numbers of a reference list, not PubMed identifiers |
| shortlist | `evidence_level` | `e_level_source`; `design`, `direction`, `outcome_kind` for E0 to E2 | the level read backwards (section 4) |
| shortlist | `one_line_summary`, `caveats` | `design`, `direction`, `outcome_kind`, `n_treated` for E3 to E5 | the phrase of the cell; two caps (`P02`, `P15`) |
| shortlist | `contra_evidence` | `contra_as_written`, `negative_evidence_type` | the grade word (strong, weak, none); a type only where the text states a finding about the disorder |
| shortlist | `pmids`, `nct_ids` | `record_ids`, `record_marks` | copied in order; marks from `checked_sources_v4.csv` and the retired list |
| litcheck | `level` | `e_level_source`; `design`, `direction`, `outcome_kind` for E0 to E2 | the level read backwards |
| litcheck | `contra` | `contra_as_written` | copied |
| litcheck | `justification` | `design`, `direction`, `outcome_kind`, `n_treated`, `negative_evidence_type` for the 8 pairs at E4 or E5; `variants_concerned` | the phrase of the sentence |
| litcheck | `best_pmid`, `best_nct` | `record_ids`, `record_marks` | copied; a trailing `.0` that the export added is removed |
| litcheck | `kind` | `source_subset` | calibration positive, calibration negative, or pair |
| litcheck | `quote` of `grades_*.csv` | `quote` | the grader whose level and justification are the final ones |

The other new columns are made from these: `item_key`, `combination_components`, `design_basis`, `e_level_derived`, `needs_regrade`, `regrade_reasons`, `conflict_partners` and `mapping_basis`.

## 4 How the scales were mapped

### 4.1 Study design

The litcheck file and the shortlist carry a level of the rubric, so the level is read backwards: E0 means design `none`, E1 `review or hypothesis`, E2 `mechanism only` and E3 `patient cells or disease model`.
E4 and E5 name several designs, so every row at those levels is curated from its own sentence (8 pairs of the litcheck file and 10 of the shortlist), and so are the 4 shortlist rows at E3, because a level does not give their direction; a row at E3, E4 or E5 without a curated entry stops the build.
The rubric also counts a registered trial in the disorder without reported results as E4, which none of the eight designs of the brief can say, so the table has a ninth value, `trial without results`.
The truth set, the benchmarks and the candidates carry no level, so each row is mapped from its own wording, as in the tables below.

| Benchmark | Phrase | Design | Direction | Scope |
| --- | --- | --- | --- | --- |
| B01 | `guideline-supported` | guideline or consensus | benefit | cause |
| B02 | `case evidence` (of "prospective and case evidence") | case report or small series | benefit | cause |
| B03 | `Human intervention evidence` | case report or small series | benefit | cause |
| B04 | `Human case evidence` | case report or small series | benefit | cause |
| B05 | `Human case-based evidence` | case report or small series | benefit | cause |
| B06 | `Human case-based evidence` | case report or small series | benefit | cause |
| B07 | `Patient report` | case report or small series | benefit | cause |
| B08 | `Human small-series evidence` | case report or small series | benefit | cause |
| B09 | `Mouse efficacy` | patient cells or disease model | benefit | cause |
| B10 | `Selected patient reports` | case report or small series | benefit | symptom |
| B11 | `Recruiting registry` | trial without results | not stated | none given |

| Candidate tier | Design | Direction |
| --- | --- | --- |
| `single_patient_plus_molecular_rescue` (C02) | case report or small series | benefit |
| `partial_patient_cell_rescue` (C03) | patient cells or disease model | benefit |
| `weak_partial_patient_cell_and_animal_signal` (C04) | patient cells or disease model | benefit |
| `fly_genetic_and_pharmacological_support`, `fly_and_genetic_modifier_support`, `fly_rescue_only`, `conference_abstract_fly_signal` (C05 to C08) | patient cells or disease model | benefit |
| `limited_fly_eye_rescue_with_conflicting_endpoints` (C09) | patient cells or disease model | mixed |
| `zebrafish_rescue_plus_patient_cell_pathology` (C10) | patient cells or disease model | benefit |
| `single_patient_uncontrolled` (C11) | case report or small series | benefit |
| `clinical_futility` (C12) | trial without results (the clinical cell says "no posted results") | no benefit |
| `conflicting_clinical_evidence` (C13) | trial with results | mixed |
| `negative_randomized_clinical` (C14) | trial with results | no benefit |
| `known_phenotype_restricted_management`, `selected_CMS_adjunct` (C15, C16) | none given | benefit |

C01 has one row per gene: G6PC3 is read as `case report or small series` ("G6PC3 case evidence") and SLC37A4 as `cohort of 5 or more` ("112-patient questionnaire", with GSD-Ib named as SLC37A4 in the scope cell).
The truth-set rows follow the same wording of their notes: "guideline-supported" gives a guideline, "case", "series" and "single patient" give a case report or small series, "fly", "mouse", "zebrafish" and "patient-cell" give a disease model, and a randomized trial gives a trial with results.
Where a truth row is silent its linked row speaks (`T09`, `T10`, `T29`), and the design is then marked `stated_in_linked_row`.
Where the wording of a source fits several designs and gives no size, the lowest fitting design is taken and marked `lowest_consistent` (`T02`, `T03`, `B02`, `B03`).
Where a source caps its own level the cap is taken and marked `override_by_caveat`: the caveat of `P02` says its E3 "is generous" and reads it as E2 to E3, and the caveat of `P15` says that its E5 belongs to liposomal mannose-1-phosphate and that ADP-mannose itself is E1.
Ten rows have no design in their sources: `T22` to `T28`, `C15` and `C16` (symptomatic drugs of the congenital myasthenic syndrome, whose cells say "CMS phenotype only", "phenotype-specific" or "selected CMS use"), and `T33`, which cites only "general literature".
The rubric does not score phenotype-level evidence, so these rows keep the design empty and go to regrade; they are 18 table rows because `C15` and `C16` name five genes each.

### 4.2 Direction

`benefit` follows the rubric: the authors report a clinical or biochemical improvement, even partial, so a variable or partial response is still `benefit`.
`no benefit` is a tested intervention without improvement, and `harm` is a worsening; no row has the direction `harm`.
`mixed` is used only where a source calls its evidence conflicting (`C09` "conflicting endpoints", `C13` "conflicting clinical evidence"), and such a row also carries the negative type `conflicting`.
A row of design `none`, `review or hypothesis` or `mechanism only` states no direction, because nothing was tried in the disorder.
For the truth set the label gives the direction (`positive_strict` and `positive_weak` give benefit, `symptomatic` gives benefit, `negative` gives no benefit), and for the benchmark rows `B03` to `B08` the phrase "Benchmark / contextual route" of the interpretation column says that the route is a known benefit, while `B01`, `B02`, `B09` and `B10` use a phrase of their own and `B11` says "efficacy not established", which gives `not stated`.

### 4.3 Kind of outcome, scope, kind, number treated and variants

`outcome_kind` is `clinical` for a sign or symptom of patients, `biochemical` for a laboratory marker, `cellular` for an outcome in cells, tissues or a model animal (fly, mouse, zebrafish, worm), and `none` where nothing was found or reported.
It is filled only where the cell says it in words; 82 rows stay empty because their sources do not say what was measured.
`scope` is `cause` where the source says that the item acts on the defect or its toxic product, `symptom` where the source says that it treats a symptom, and empty otherwise; "downstream" modifiers are left empty on purpose, and no source row names general care.
`n_treated` is filled only where a cell states a number of treated patients; the 42 enrolled in the epalrestat trial and the 25 of the acetazolamide trial are enrolments and are not written, and the 193 treated in the palovarotene trial cover two genes, so they are not written per gene.
`variants_concerned` takes protein-level variants (`p.` followed by an amino acid change) from the text of the row, and two promoter statements that the sources make (`T11`, `C02`).
`kind` is never `diet` or `biologic`, because no source row names a diet or a biologic as its intervention.

### 4.4 Negative evidence

The types are those of section 10 of the protocol.
A type is written only where the row states a finding about the disorder: harm (`P04`, `P05`: infants with generalized GALE deficiency become ill on a lactose-containing diet), futility in a controlled trial (the epalrestat and palovarotene trials and the acetazolamide comparison), a documented mechanistic reason (`T33`), non-response in some patients (`T04`, `B04`, `B10`, `P14`, `P37`, `Q0043`), no effect on one organ (`B01`, `P13`, `Q0273`) and conflicting.
A weak grade of a source (general safety concerns) is kept in `contra_as_written` and is not typed.
The rows of the epalrestat trial (`T29`, `C12`) say "phase 3" and "terminated for futility" and do not say "controlled", and the type is still written as futility in a controlled trial, which is a reading of the words phase 3 and is listed again in section 11.
The rows of the other trials say "randomized".

## 5 The derived E level

`e_level_derived` uses only the design, the direction and the kind of outcome of the row.

- R0: a row with no design has no derived level and goes to regrade.
- R1: design `none` gives E0.
- R2: design `review or hypothesis` gives E1.
- R3: design `mechanism only` gives E2.
- R4: design `patient cells or disease model` gives E3, whatever the direction, because the rubric asks only that the model was tested with the intervention.
- R5: design `trial without results` gives E4, because the rubric counts a registered interventional trial without reported results as E4.
- R6: design `case report or small series` gives E4, whatever the direction, because the rubric says any outcome.
- R7: the designs `guideline or consensus`, `trial with results` and `cohort of 5 or more` give E5 only when the direction is `benefit` and the outcome is clinical, biochemical or not stated; any other direction, or a cellular outcome, gives E4.

A trial with results that found no benefit is therefore E4: it is evidence in patients with an outcome, and the rubric keeps E5 for reported benefit.
The number treated and the type of negative evidence are not inputs, because the design already says whether a series has five patients or more and the negative evidence is typed in its own column.
The source's own level is kept in `e_level_source` for the two sources that have one, so that nothing is lost where the two differ.
A test writes the rule again from the wording of the rubric and compares it with every row and with every combination of design, direction and outcome.

## 6 Genes and forms

`gene` is the symbol of the source cell; all of them are among the 198 genes except the group "GPI-anchor disorders" of `B10`, which stays one row with an empty gene.
A source row that names several genes gives one row per gene (`C01`, `C14`, `C15`, `C16`).
`cdg_status_of_gene` is the `evidence_tier` of the gene table (`cdg_gene_universe_v2.csv`) and `cdg_scope_of_gene` is its `scope_boundary`.
The form comes from the rescue map, which has one row for most genes and two rows (an autosomal recessive and an autosomal dominant form) for 11 genes.
A form is `recessive` for "BIALLELIC" and "ar", `dominant` for "MONOALLELIC" and "ad", `X-linked` for "X-LINKED", and `not_resolved` when the text names none of them ("Not individually resolved in this catalog", "Unknown", "Other") or names two different classes; "Unknown" next to another class is ignored.
No form of the map is somatic, so `somatic` is a legal value that no row takes.
If a gene has one row in the map, its row is the form (`only_form_in_rescue_map`, or `not_resolved_in_rescue_map` when the map does not resolve it).
If a gene has two forms, the form is named only where the source row says it: "recessive SLC37A4 only", "Eligibility requires heterozygous DHDDS", "dominant neurological DHDDS", "NUS1 haploinsufficiency" and "Dominant multiple hereditary exostoses".
Six rows name a form in their own words (`T10`, `B11`, `C01` for SLC37A4, `C03`, `C10`, `C14` for EXT2), and three truth-set rows take it from the linked row (`T12`, `T20`, `T32`).
In every other row of a gene with two forms the form is `not_resolved`, `form_label` is empty and `forms_of_gene` lists both forms.
`form_label` is the mechanism label of the map and is the same unit as the forms of the harvest.

## 7 Items and the library

An item is mapped to the version 4 identifier (`T4:xxxxx`) of `L_therapeutics_v4.csv`, the master table that holds both scored libraries.
Litcheck rows use the `v3_ids` link of their `intervention_id`, and all 122 identifiers of the file are found.
Other rows use the exact name (lower case, HTML tags removed, nothing else), then an exact alias that the truth set lists for the same written name (`D-galactose` gives galactose, `D-mannose` gives mannose and `salbutamol` gives albuterol).
There is no fuzzy matching and no stripping of stereo prefixes, so names that a person would map stay unmapped: `D-glucosamine` (the library has glucosamine), `N-acetyl-D-glucosamine` (N-acetylglucosamine), `zinc` (zinc atom), and `pyridoxine / pyridoxal phosphate`, which names two items.
A name that equals an equivalence group of `equivalence_v4.csv` (`manganese`, `L-fucose`) gets `equivalence_group` but no single identifier, because the group has several members.
An item that does not map keeps its own identifier in `unmapped_id` (`name:` and the lower-case name, or `combo:` for a combination) and the row is kept.
`item_key` is the equivalence group if there is one, else the library identifier, else the unmapped identifier, and a combination has the sorted keys of its components; it lets rows of different sources meet on the same item.
`library_track` says whether the item is in the drug library, the nutrient library, both or neither: many items of the master table (for example alpha-L-fucose and UDP-galactose) are in neither scored library.
A combination (`T07`, `B06`, `B07`) is one row of kind `combination` with its components in `combination_components`.

## 8 Records, marks and quotes

`record_ids` holds the identifiers of the source, in its order: `pmids` and `nct_ids` of the shortlist, and `best_pmid` and `best_nct` of the litcheck file.
Two trial numbers are named in the text of a row and are taken from there: `NCT07572825` (`B11`) and `NCT04925960` (`C12`).
No other identifier is taken from free text, because a text may name a record only to say that it is not evidence (the cell of `C14` says that `NCT05027802` is a trial of another disease).
The benchmark and candidate rows carry numbers of a reference list of the first program, which are kept as written in `ledger_indices` (the cell of `B11` holds the word REGISTRY) and are not resolved, because such a number is not a PubMed identifier and some cited items are drug labels or trials of other diseases.
An identifier marked on `checked_sources_v4.csv` gets the mark `checked` in `record_marks`, and a retired PubMed identifier gets `retired_do_not_cite`.
The retired identifiers (23887874, 32040548, 22460903, 28530672 and 29066510) are read from `biochemical_rules_v4.py` and must be those five; all cells of every source row are searched for them.
The `quote` is the verbatim quote of the grader of `litcheck/grading/grades_*.csv` whose level and justification are the final ones of the pairs file, at most 25 words; the other sources hold no quote.

## 9 Flags for regrading

`needs_regrade` is `True` when at least one reason in `regrade_reasons` applies.
The reasons are the four of the brief and two more that follow the same idea.

- `direction_conflict`: two rows of different sources, with the same gene, the same item key and a compatible form, state different directions (`not stated` never conflicts).
- `e_level_conflict`: two such rows have derived levels two or more apart.
- `retired_record`: a record is a retired PubMed identifier.
- `no_design`: the source gives no design.
- `source_level_mismatch`: the level that a source wrote differs from the derived level by two or more (only `P15`).
- `v3_audit_note`: a hand-written audit note of version 3 (`pair_notes.csv`) says that a shortlist row is incomplete or that its level belongs to a concept (`P15`, `P34`, `P36`, `P38`, `P44`).

Two pairs of rows conflict, both on direction: `truth_set:T19:PIGA` with `cdg_candidates_ranked:C09:PIGA` (quetiapine for PIGA: a benefit in the truth set, conflicting endpoints in the candidate table) and `truth_set:T30:PMM2` with `cdg_candidates_ranked:C13:PMM2` (acetazolamide for PMM2: no benefit in the truth set, conflicting evidence in the candidate table).
No two sources are two levels apart.
The column `conflict_partners` names the other row of each conflict.

## 10 Counts re-derived from the saved table

The counts below are read back from `evidence_v3_consolidated_v5.csv.gz`, and a test compares each of them with the file.
The table has 436 rows.

| Source | Source rows | Rows in the table |
| --- | --- | --- |
| `truth_set.csv` | 33 | 33 |
| `cdg_benchmarks.csv` | 11 | 11 |
| `cdg_candidates_ranked.csv` | 16 | 26 |
| `shortlist.csv` | 45 | 45 |
| `litcheck_v3_pairs.csv` | 321 | 321 |
| Total | 426 | 436 |

The 16 rows of `cdg_candidates_ranked.csv` give 26 rows because 4 of them name several genes.
The 321 rows of `litcheck_v3_pairs.csv` are 305 ordinary pairs, 8 calibration positives and 8 calibration negatives.
33 rows are flagged `from_curated_truth_set=True` and 81 rows are flagged `matches_curated_truth_pair`.
The second flag adds the parent rows of the truth set and every row of the same gene and item (or of a component of a curated combination), so that curated pairs can be left out of a test even when another source describes them.
The table covers 115 of the 198 genes and 113 of the 209 forms of the rescue map.
1 row names a group of genes and no single gene (`B10`).
The 209 forms of the rescue map are 133 recessive, 13 dominant, 9 X-linked and 54 not resolved, and 11 genes have two forms.

| Column | Value | Rows |
| --- | --- | --- |
| form | X-linked | 14 |
| form | dominant | 10 |
| form | not_resolved | 149 |
| form | recessive | 263 |
| form basis | named_in_linked_source_row | 3 |
| form basis | named_in_source_row | 6 |
| form basis | no_single_gene | 1 |
| form basis | not_resolved_in_rescue_map | 143 |
| form basis | only_form_in_rescue_map | 278 |
| form basis | several_forms_none_named | 5 |

Library mapping:

401 of 436 rows (91.97 percent) carry a version 4 identifier.
The rows carry 148 distinct version 4 identifiers and 10 equivalence groups.
35 rows have no version 4 identifier and keep their own identifier in `unmapped_id`; 14 of them name an equivalence group.

| Column | Value | Rows |
| --- | --- | --- |
| library basis | combination | 3 |
| library basis | exact_alias | 19 |
| library basis | exact_name | 61 |
| library basis | no_exact_name | 32 |
| library basis | v3_id_link | 321 |
| library track | (empty) | 35 |
| library track | both | 96 |
| library track | drug | 51 |
| library track | none | 82 |
| library track | nutrient | 172 |

The 32 rows without an exact name are the class names (`HDAC inhibitors` 4 rows, `mTOR inhibitors` 5, `GSK3 inhibitor` 1), the near misses of section 7 (`D-glucosamine` 1, `N-acetyl-D-glucosamine` 2, `zinc` 1, `pyridoxine / pyridoxal phosphate` 1), `N-acetylneuraminic acid (sialic acid)` 2, `nicotinamide mononucleotide-related intervention` 1, `L-fucose` 6 and `manganese` 8, the last two through their equivalence group.

Design, level and kind of the rows:

| Column | Value | Rows |
| --- | --- | --- |
| design | (empty) | 18 |
| design | case report or small series | 30 |
| design | cohort of 5 or more | 8 |
| design | guideline or consensus | 4 |
| design | mechanism only | 28 |
| design | none | 316 |
| design | patient cells or disease model | 21 |
| design | review or hypothesis | 2 |
| design | trial with results | 6 |
| design | trial without results | 3 |
| design basis | lowest_consistent | 4 |
| design basis | not_stated | 18 |
| design basis | override_by_caveat | 2 |
| design basis | source_level_map | 344 |
| design basis | stated_in_linked_row | 3 |
| design basis | stated_in_row | 65 |
| direction | benefit | 79 |
| direction | mixed | 2 |
| direction | no benefit | 8 |
| direction | not stated | 347 |
| kind of outcome | (empty) | 82 |
| kind of outcome | biochemical | 3 |
| kind of outcome | cellular | 21 |
| kind of outcome | clinical | 12 |
| kind of outcome | none | 318 |
| scope | (empty) | 387 |
| scope | cause | 29 |
| scope | symptom | 20 |
| kind | (empty) | 18 |
| kind | approved drug | 54 |
| kind | combination | 3 |
| kind | investigational | 5 |
| kind | nutrient | 356 |
| negative evidence | conflicting | 2 |
| negative evidence | documented mechanistic reason | 1 |
| negative evidence | futility in a controlled trial | 7 |
| negative evidence | harm | 2 |
| negative evidence | no effect on one organ | 3 |
| negative evidence | non-response in some patients | 6 |
| negative evidence | none | 415 |
| derived level | (empty) | 18 |
| derived level | E0 | 316 |
| derived level | E1 | 2 |
| derived level | E2 | 28 |
| derived level | E3 | 21 |
| derived level | E4 | 39 |
| derived level | E5 | 12 |
| source level | (empty) | 70 |
| source level | E0 | 316 |
| source level | E1 | 1 |
| source level | E2 | 27 |
| source level | E3 | 4 |
| source level | E4 | 9 |
| source level | E5 | 9 |

Regrade and conflicts:

27 rows need regrade.

| Column | Value | Rows |
| --- | --- | --- |
| regrade reason | direction_conflict | 4 |
| regrade reason | e_level_conflict | 0 |
| regrade reason | retired_record | 0 |
| regrade reason | no_design | 18 |
| regrade reason | source_level_mismatch | 1 |
| regrade reason | v3_audit_note | 5 |

4 rows are in a conflict between two sources, in 2 pairs.
The rows without a design are `T22`, `T23`, `T24`, `T25`, `T26`, `T27`, `T28`, `T33`, `C15` and `C16`.
The five rows with an audit note are `P15`, `P34`, `P36`, `P38` and `P44`.

Records, marks and quotes:

55 rows carry a record identifier.
3 rows carry the mark `checked` and 0 rows carry the mark `retired_do_not_cite`.
The three marked rows are `P04`, `P05` and `P45`, which cite the GeneReviews chapter on epimerase deficiency galactosemia (PMID 21290786).
17 identifiers of `litcheck_v3_pairs.csv` had a trailing `.0`, which was removed.
25 rows carry a quote.

## 11 Choices where the sources were silent

1. A source row with several genes gives one row per gene and keeps the written list in `gene_as_written`; a group of genes (`B10`) stays one row with no gene.
2. A gene with one form in the rescue map takes it; a gene with two forms is `not_resolved` unless the row says the form; two classes in one map row are `not_resolved`.
3. Design is empty, not guessed, where the source gives none (18 rows); the lowest fitting design is taken where the wording fits several (`T02`, `T03`, `B02`, `B03`); two sources' own caps are taken (`P02`, `P15`).
4. The ninth design value `trial without results` was added because the rubric puts a registered trial without results at E4.
5. A trial that found no benefit, a guideline that does not report benefit and a mixed result are E4 and never E5 (rule R7).
6. `mixed` is kept for evidence that the source calls conflicting; partial or variable response is `benefit` with the type `non-response in some patients`.
7. The epalrestat trial (`T29`, `C12`) is typed as futility in a controlled trial although its rows say only "phase 3" and "terminated for futility"; the owner may want to re-read these two rows.
8. A weak grade of a source is not typed; a type is written only for a finding about the disorder.
9. `outcome_kind` is empty where the cell does not say what was measured, and `cellular` covers cells and model animals.
10. `scope` is filled only where the source says it; downstream modifiers stay empty, and the drugs of the congenital myasthenic syndrome are scope `symptom` with no design.
11. `n_treated` is never an enrolment and never a trial total that covers several genes.
12. Records come only from the identifier columns, plus the two trial numbers of `B11` and `C12`; the numbers of the reference list are not resolved.
13. The libraries: the master table is used, so an item can have an identifier and still be in neither scored library (`library_track`).
14. Aliases of the truth set serve every row that writes the same item name (19 rows), and an equivalence group is a name match to the group, not an identifier.
15. `source_subset` merges hit and control into `pair`, because how a pair was proposed describes a model.
16. The graders' quotes are taken from the grading files of version 3 (25 rows), because the pairs file holds none.
17. Two flags beyond the brief were added (`source_level_mismatch`, `v3_audit_note`), and `matches_curated_truth_pair` was added so that curated pairs can be left out of a test even in rows of other sources.
18. The 112-patient questionnaire of `C01` (and so `T10`) is read as a cohort of 5 or more, which gives E5 for SLC37A4 and empagliflozin; a stricter reader could call a questionnaire descriptive and give E4.
19. A GeneReviews chapter that names a therapy as recommended (`P34`) is read as a guideline or consensus recommendation, which gives E5.
20. `B10` is not flagged for regrade although it has no single gene, because its source gives a design; code that needs one row per gene must leave it out.

## 12 Things in the sources that look wrong

- `litcheck_v3_pairs.csv`: 17 of the 25 identifiers in `best_pmid` end in `.0` (an export artefact), and one is a PubMed Central number (`PMC6898207`) in a column of PubMed identifiers.
- `shortlist.csv` `P15`: the E5 belongs to liposomal mannose-1-phosphate, not to ADP-mannose (its own caveat says so and its audit note says so); the derived level of the pair is E1.
- `shortlist.csv` `P02`: its E3 is called generous by its own caveat (viral host cells are no disease model); the derived level is E2.
- `shortlist.csv` `P36`: the contra-evidence cell says "none found", but the audit note and the litcheck pair `Q0043` (same gene and item) report patients who did not respond.
- `shortlist.csv` `P34`: the audit note says that PMID 34246313 does not show a benefit of manganese and that PMID 43036732 does not show toxicity in excess.
- The curated tables disagree with each other on two pairs: `T19` and `C09` (quetiapine for PIGA) and `T30` and `C13` (acetazolamide for PMM2).
- Hydroxypropyl-beta-cyclodextrin is a repurposed drug in the truth set (`T20`) and an investigational formulation in the candidate table (`C10`); lithium is an approved drug in both curated tables, but `L_therapeutics_v4.csv` flags the item `LITHIUM` as not approved and investigational.
- The truth set and the candidates call the evidence for pyridostigmine and salbutamol in the congenital myasthenic syndrome phenotype-level, which the rubric does not score; the rows have no design.
- `T33` is a statement of "general literature" with no record, and its own notes say "NOT from project tables".
- `B10` names a group of genes, not a gene, and `B11` is a registry entry whose intervention string is "Nicotinamide Mononucleotide (NMN) Nucleosidase"; the row says that the registry naming is kept exactly and is not evidence of efficacy, and its kind is left empty.
- `C14` cites a trial of fibrodysplasia ossificans progressiva as a caveat, and `C10` cites trials of Niemann-Pick disease (`atlas/inputs/sources/reference_ledger_subset.csv` shows what each number is); the numbers of the reference list are therefore citations and not evidence for the pair.
- The five retired PubMed identifiers occur in none of the five sources (only in files of version 4 and in tests), so no row carries the mark `retired_do_not_cite`.

## 13 How to run it and what it cannot say

From the repository root:

```sh
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/consolidate_v3_records_v5.py
repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_consolidated.py
```

The levels are read from sentences of version 3 and not from full texts, and no record was re-read for this table.
A row that needs regrade is a row that a grader of the harvest step should read against its record, and every row here is a row of evidence about a treatment idea and never a recommendation.
Nothing in this table has been tested at the bench.
