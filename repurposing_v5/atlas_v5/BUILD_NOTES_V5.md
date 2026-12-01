# Build notes of the public tables of version 5

This work is for non-commercial research use only.
Every row is a hypothesis for laboratory testing and never a recommendation or medical advice.
This file is written by `build_atlas_v5.py` and lists the choices of the build and the counts of the tables that it wrote.

## What was built

The lists table has 244 rows for 96 of the 209 disease forms and 95 of the 198 genes.
Group 1 has 44 rows, group 2 has 97, group 3 has 15 and the symptom block has 88.
The tried-or-avoid table has 39 rows (14 conflicting evidence; 14 documented mechanistic reason; 4 futility in a controlled trial; 7 harm).
103 genes have no row in any group and 190 genes have no predicted lead that meets the bar.
The sources table lists 346 records: 345 checked, 1 flagged because the title or abstract names neither the gene nor its disorder, 0 not found or retracted and 0 not yet checked.
Block D is scored and the scorecard holds the scorer output.
The graded harvest is used.

## Choices where the spec or an input is silent

Each choice is the more conservative reading.

1. The sources table is named `cdg_v5_evidence_sources.csv`, as the spec and the explorer say.
2. Evidence attaches to the form that its row names.
   A row that names no form of a gene with several forms goes to every form of the gene, with a caveat.
   A row whose class fits no form goes to every form, with a caveat.
   A gene with one form takes its row without a caveat.
3. The groups come from `groups_v5.assign`, which needs a scope.
   A row whose scope the source leaves open takes the one scope that the other rows of its pair state.
   A laboratory-model row of a pair that states none is read as aimed at the cause, because group 2 of the spec has no scope condition, and the row carries a caveat.
   A patient row with no scope, in a pair that states none, is not placed in a group.
4. The symptom block is empty from the curated records.
   The rows of the congenital myasthenic syndrome have no study design, because the rubric does not score phenotype-level evidence.
   The row of the seizure benchmark names a group of genes and no gene.
5. A pair is one row.
   A pair with typed negative evidence and benefit is a conflict and goes to the tried-or-avoid table.
   The negative type `conflicting` is a conflict by itself: the pair goes to the tried-or-avoid table with the reason "conflicting evidence" and to no group.
   The direction `mixed` counts as benefit for the group that it earns, and the row carries the note "mixed results"; the direction of the row is `mixed` only when every record that it rests on says so.
   An avoid row also cites the records of the other rows of its pair that found no benefit or harm.
   The disqualified pairs of the donor module are avoid rows with the reason "documented mechanistic reason".
   When the evidence also makes the pair an avoid pair, one row is kept, and the reason that comes first in the order harm, documented mechanistic reason, futility, conflict wins.
6. The reason "does not transfer between forms" is in the spec, but no rule defines when it applies, so no row has it.
7. A predicted lead is not shown when its pair is an avoid pair, or has evidence in any group of the same gene and form.
   An item predicted in both tracks is one row.
8. The exclusion policy of version 4, the dictionaries of `rules_v5.py` (phosphate esters for nutrient leads only), by-products and the supply leads of genes whose enzyme degrades its substrate remove predicted leads.
   The grade S4, and the rule "boxed warning with a matching organ", take a predicted lead out of the main list.
   Leads that left are counted in the facts file and are not rows of the table.
9. Each row is graded for the track of its item: a nutrient as a nutrient, a drug as a drug, and a combination of nutrients as nutrients.
   The members of an equivalence group and the components of a combination are graded, and the worst grade with the union of the reasons is kept.
   A metal graded as a drug still carries the hazard sentence that the layer gives it as a nutrient.
   An item outside the libraries is S3 with a fixed sentence, the reason `NOT_GRADED` and the state "not graded" in the column of the label identifiers.
   The notes of the safety layer (pregnancy, children, liver ranking) are not carried, because the spec has no column for them.
   No row states an amount of a nutrient, so no row is marked as far above the intake limit.
10. Names are those of the version 4 libraries.
    An equivalence group has its group name (L-fucose, D-galactose, manganese), a name written in capitals is set in lower case, and `<element> atom` is the element.
    Two different items with one name in one gene and form get their library identifier added to the name, so that the explorer finds one row per name.
    The kind of an item is the least approved kind that its records name; an item that no record and no library describes is shown as investigational, with a caveat.
    The number of patients treated is read from the strongest records only.
11. A gene is established when the gene panels of the version 3 catalog rate it high evidence, and a candidate otherwise.
12. A record identifier that is neither a PubMed nor a trial number, or is retired, is never cited.
    The result of the check of every cited record is described in choice 16.
    A record that no script, no mark of the evidence table and no checked list has checked is listed as `not yet checked`, the fifth word of the spec for the result of a check, and is never shown as `checked`.
13. Block D is not scored, so the scorecard holds its header and no row, and the explorer says that block D has not been scored.
    The file gets rows when a scoring run of block D exists, and not before.
14. The rows of the curated truth set are shown like other evidence.
    They are flagged in the facts file (`pairs_resting_only_on_flagged_curated_rows`), so that no test of a model can use them.
15. Hormones are not supplements (decision of 30 Nov 2026).
    A predicted lead is excluded from group 3, in both tracks, when an ATC code of its library row starts with G03, H01, H02 or H03, or when its name matches a steroid hormone pattern.
    The reason is "hormone: not a supplement, and its effects reach far beyond the gene"; 6 predicted leads left under it, and the facts file lists them.
    An evidence row of a hormone is never touched.
16. Every cited record was looked up by `verify_cited_records_v5.py`, which sends the identifier only, and every record stays in each row that cites it, with the result of its check.
    A record is `checked` when the script found it and its title or abstract names the gene or a name of its disorder for at least one table row that cites it, or when a checked list has it.
    A record that nothing has checked is `not yet checked`, a record whose title and abstract name neither is `title mismatch`, and the title and year come from the script first and from the lists second.
    A row with a record that fails the check carries a fixed sentence that says so, followed by the identifiers of the records that failed for that row, in its caveats or, for a tried-or-avoid row, in its note.
    A row of group 1 or 2 whose records all fail keeps its place, because it is a curated row of version 3, and says so in its caveats and in its basis.
    The check does not show that a record says what a row claims.
17. The second reading of 1 Dec 2026 added three things after reading the cited records, and corrected no graded row.
    Four curated additions cite the phase 3 trial of aceneuramic acid, the registered palovarotene trial and the registered acetazolamide trial.
    The audit notes (`evidence/audit_notes_v5.csv`) are sentences of at most 45 words, each with its records in brackets and a quote that the citation check found in one of them.
    A note is added to the caveats of one row of the lists or to the note of one row of the tried-or-avoid table, and its records are added to the records of the row.
    A predicted row has no record of its own, so a predicted row that carries a note lists only the records of the note.
    A note that matches no row, or whose sentence the row already carries, stops the build, and so does a record that is on no checked list.
    The audit exclusions (`evidence/audit_exclusions_v5.csv`) name an evidence row that its record does not bear out.
    Each has one of five reasons: the record is about another disease, no gene test is reported, it is not a model of this condition, it does not show the effect that the row claims, or the item names no drug.
    Each also has a sentence in plain words and a quote that the citation check found in the record.
    The builder sets such a row aside and counts it, and it stops when an exclusion names no row.
    A row that cites several records is set aside only when an exclusion names each of them.
    A set-aside row reaches no group, and a predicted lead for its item, which an evidence row in a group would have hidden, can then be shown in group 3.
    A note or an exclusion changes no group, level, order or score of the rows that stay.
18. The second reading withdrew one disqualified pair of the donor module, N-acetylglucosamine for `GNPNAT1`, after reading the entries of UniProt.
    The module puts a gene on the route of a sugar when a phosphate of the sugar is among the participants of one of its reactions, and `GNPNAT1` only makes that phosphate.
    The sugar is phosphorylated by N-acetylglucosamine kinase to the product of `GNPNAT1`, so it enters below the step of the gene.
    The pair is in no table and is not promoted to a lead, the builder counts it, and the donor module is not edited.
    Every other pair that the module disqualifies for lying on a route or for regulating one was checked against UniProt and kept.
19. The approval status `approved somewhere, not confirmed` has two causes, and each has its own sentence.
    An item that no drug library holds (the library has small molecules only: no antibody, no heparin, no class of drugs, no combination with such a part) cannot have a ChEMBL phase.
    Its caveat says that this project did not look the approval up because the item is not in its library, and that the reader should check that a human product exists.
    A library drug whose ChEMBL record does not show phase 4 keeps the older sentence that ChEMBL does not confirm the approval.
    A combination of library medicines that all have phase 4 has the status `approved for humans (ChEMBL phase 4)`, because each medicine is approved.
    Denosumab was looked up by hand in ChEMBL (CHEMBL1237023, phase 4) and has that status, and the list `APPROVALS_LOOKED_UP` names it.
20. A predicted lead of the family `supply` is not shown in group 3 for a form that the rescue map calls a gain of function.
    Giving the product of a gene restores a missing activity, which is the wrong idea for an enzyme that is already overactive, and the donor module holds the same for donor loading.
    Only `GNE-CDG(ad)` (sialuria, which lacks feedback inhibition and makes too much sialic acid) is such a form in the catalog, so the rule names that form and no other dominant form.
    The hidden lead is a tried-or-avoid row with the reason "documented mechanistic reason", no record, and the sentence that this is a rule of this project and not a published report.
    The rule is a display rule of 1 Dec 2026: it changes no model, score, label, engine output or evidence row.
21. A row of group 2 whose outcome kind is clinical says that the clinical outcome was measured in an animal model, not in people.
    The design of a laboratory model is one word for patient cells and for an animal, so the builder cannot tell them apart from the design.
    The grader defines a clinical outcome as a change in the signs, symptoms, function, growth, survival or events of patients, which cells do not have, so such a row is an outcome of a whole animal.
    The sentence is added to the caveats of the row and changes no group, level, order or score.
22. Six predicted leads that the owner withdrew on 1 Dec 2026 are in no table: haloprogin for `GALE`, iodide for `SLC26A2`, N-acetylglucosamine for `B4GALT1`, azelaic acid for `SRD5A3`, and calcium and calcium gluconate for `TMEM165`.
    A reader judged them biochemically wrong or misleading, and the builder re-checked them against the entries of UniProt and ChEMBL that `PREDICTIONS_WITHDRAWN` names.
    They are not tried-or-avoid rows, because the finding is a reading of this project and not a published report, and the other predicted rows that the reader doubted stay in group 3.
    The rule is a display rule: it changes no model, score, label, engine output or evidence row.
