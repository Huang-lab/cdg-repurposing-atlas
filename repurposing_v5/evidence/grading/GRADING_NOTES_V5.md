# Notes of the grading step (version 5, protocol sections 8.1 and 8.2)

This work is for non-commercial research use only.
Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.

This step builds the pipeline that lets separate model agents grade the harvested CDG literature blind to every lead, with quotes that a script checks.
It builds the packets, the brief of the graders, the validator, the assignments of the second and third pass and the calibration gate, and it tests them.
It grades nothing and calls no model and no outside service.
The graders are started later, after the freeze of section 11 of the protocol, by the project lead, with these files.

## Files

- `GRADER_BRIEF_V5.md`: the exact text that a grader receives (rubric, schema, two invented examples).
- `schema_v5.py`: the allowed values of the row, `e_level_from(design, direction, outcome_kind)`, the text checks and the reading and rendering of a packet (standard library only).
- `build_packets_v5.py`: reads the harvest offline, applies the selection rule and writes the first-pass batches (`.jsonl.gz` and `.txt`) to the work folder.
- `validate_grades_v5.py`: the hard checks of section 8.2 on the rows of a grader (standard library and `schema_v5.py` only).
- `make_assignments_v5.py`: who grades what in the three passes, built from the outputs of the passes before.
- `calibration_gate_v5.py`: the 16 calibration pairs of version 3 and the gate (at least 6 of 8 positives at E4 or higher, at least 7 of 8 nonsense pairs at E1 or lower).
- `packets_summary_v5.csv`: one row per batch with its counts, approximate tokens and the sha256 of its two files.
- `selection_summary_v5.csv`: what each selection rule keeps, and the sha256 of the selection table of the work folder.
- `repurposing_v5/tests/test_v5_grading.py`: the tests.

Abstracts, packets and every grade stay in the work folder outside the repository (`CDG_V5_WORK`, default `~/.cache/cdg_v5_work`, folder `grading/`).
The committed files hold identifiers, counts and hashes only.
The work folder also holds `grading/selection_v5.csv.gz`, one row for each row of the harvest index, with the flag of every rule, the decision, and the reason why a record is not graded.

## What a grader sees and writes

A grader sees the gene, the disease form with the names of its term table, a batch of records, and the brief with the rubric.
It sees no lead, no prediction, no curated treatment, no ranker output, no list of the libraries and no other grader's work (except the two earlier sets of rows in a pass 3 packet, which the design asks for).
The records are what the harvest retrieved by the names of the gene, its protein and its disease, so the grader extracts the interventions from the records.
For each record and intervention it writes one row with fifteen fields: gene, form, record identifier, intervention as written, kind, scope, design, direction, kind of outcome, number treated, variants concerned, type of negative evidence, evidence level, contra evidence and a quote of at most 25 words.
For a record with no intervention it writes one line that says so, so that a record that was skipped can be told from a record without an intervention.
The brief gives the schema as JSON lines and two worked examples.
Both examples are invented: the genes, the disorders, the compounds and the identifiers do not exist, and a test checks that they are in no catalog, library or index of the project.

## Which records are graded

The harvest holds 6,244 index rows (4,774 distinct records) for 201 of the 209 units.
Eight units have no record at all, and 17 units had more PubMed hits than the 150 that were fetched, so the packets cannot hold what the harvest did not retrieve.
One fixed rule decides which (unit, record) pairs are graded, with no look at any lead.

1. The record must name the gene or its disorder: one of the used terms of the term table of the unit occurs as whole words in the title, the abstract or the fields of the trial.
   A record that does not cannot give a row that passes the hard check of section 8.2, so it is left ungraded.
2. And at least one of these holds.
   - The record is a ClinicalTrials.gov trial.
   - The record is a PubMed record of a treatment-study type: Case Reports, Clinical Trial and its narrower types (phases I to IV, controlled, pragmatic, adaptive, equivalence), Randomized Controlled Trial, Practice Guideline, Consensus Statement, Clinical Trial Protocol or Observational Study.
   - The record mentions a name of the version 4 libraries (`harvest_mentions_v5.csv.gz`).
   - The record is among the first 10 of its unit by PubMed relevance.
3. A record that carried the version 3 grade of a calibration pair is always included when the harvest holds it and it passes rule 1.
   That rule added no record, because every such record that the harvest holds is selected by rule 2.

The counts below are those of `selection_summary_v5.csv`, which `build_packets_v5.py --dry-run` derives again from the stored records of the work folder and the committed tables of the harvest, and a test compares them.
A row is one record in one unit, so a record that the harvest returned for two genes, or for the two forms of a gene, is one row for each.
The approximate tokens are the characters of the rendered record divided by 3.5, because no tokenizer is run.

| step | what it counts | rows | records | units | genes | approximate tokens |
| --- | --- | --- | --- | --- | --- | --- |
| `index_all` | every row (gene, form, record) of the harvest index | 6244 | 4774 | 201 | 190 | 3138173 |
| `names_fail` | ungraded: the record does not name the gene or its disorder | 801 | 528 | 127 | 120 | 356609 |
| `names_ok` | the record names the gene or its disorder | 5443 | 4269 | 201 | 190 | 2781564 |
| `rule_trial` | of these, ClinicalTrials.gov trials | 158 | 127 | 40 | 37 | 77471 |
| `rule_type` | of these, PubMed records of a treatment-study type | 910 | 670 | 138 | 131 | 401692 |
| `rule_library_name` | of these, records with a library name in the text | 2609 | 2102 | 196 | 185 | 1366652 |
| `rule_top10` | of these, PubMed records among the first 10 of the unit | 1718 | 1371 | 201 | 190 | 891441 |
| `selected` | graded in the first pass | 3976 | 3147 | 201 | 190 | 2032768 |
| `ungraded_no_rule` | ungraded: names the gene or its disorder, but no rule applies | 1467 | 1192 | 150 | 139 | 748796 |
| `forced_for_calibration` | added only because it carried a version 3 grade | 0 | 0 | 0 | 0 | 0 |

How the rows are left out, and why.

- 801 rows (528 records) do not name the gene or its disorder: 431 trial rows (231 trials) and 370 PubMed rows (297 records).
  The trials come from ClinicalTrials.gov, which matches its own synonyms of a condition, and the PubMed records match a phrase that the abstract does not contain in the form of the term table (an abstract of paroxysmal nocturnal hemoglobinuria for `PIGA`, for example).
  Class-level evidence does not raise a level (the rubric), so these rows could only be mentions.
- 1,467 rows (1,192 records, all of PubMed) name the gene or its disorder and are ranked below 10, are not of a treatment-study type and mention no library name.
  Any intervention in them that is not a library name, such as a gene therapy or a diet, is not found in this table.
- Of the 3,976 selected rows, 1,345 are selected by the library-name rule alone, 831 by the rank alone, 351 by the type alone and 95 by being a trial alone.
- The 201 units have a median of 15 selected records (1 to 83).

The work is 3989 (unit, record) pairs, about 2.07 million approximate tokens, which is about 345,000 approximate tokens for each of 6 graders in pass 1 (11 or 12 batches each).
The tokens of the second and third pass depend on the grades and are not known before pass 1 is validated.
The size can be cut without any other change of the pipeline by dropping a rule of the list: without the library-name rule 1,345 rows less are graded.
That change would be a dated amendment, because the rule is fixed here before any grade exists.

## Batches

The selected rows are cut into 70 batches, in a fixed pseudo-random order of units and of records (a hash, with no rank, no gene order and no hint of a rule).
The batches have about equal size, because the cuts are made at the record boundaries nearest to equal shares of the whole.
A unit that is cut keeps its header in the next batch, so a gene can be read by two graders.
The numbers are in `packets_summary_v5.csv`: 70 batches with 268 unit chunks, median 56 records and median 29774 tokens per batch.
The 69 regular batches have 47 to 83 records and 29,286 to 30,347 approximate tokens each (about 104,000 characters), and one separate batch has 24 records and 13,418 approximate tokens (see the calibration).
A batch is a size that a model agent reads and grades in one session; the tokens of the brief (about 6,000) and of the rows are added.

Each batch has two files with the same content: `P1-NNNN.jsonl.gz` (the packet that the validator reads, with the stored fields of every record) and `P1-NNNN.txt` (the plain text that a grader reads).
Both are written byte for byte the same on every run, and the sha256 of both are in `packets_summary_v5.csv`.
A grader needs the `.txt` file only.

## The calibration

The 16 pairs of version 3 are in `calibration_gate_v5.py`: 8 positives (a gene with a treatment that version 3 graded E4 or E5 from the records of the pair) and 8 nonsense pairs.
They sit inside the packets with no mark, as records of their genes.
The gate reads the validated first-pass rows and takes, for each pair, the strongest row of that gene and form whose intervention names the compound or a synonym of the table of the pair.
If the gate fails, the table of the graded harvest is reported as unreliable.

What the harvest holds.

- For 6 of the 8 positive pairs the harvest holds, and the rule selects, the record that carried the version 3 grade: the pairs of SLC35C1, MPI, GFUS, SLC39A8 and TMEM165 (two pairs).
- For the pair of SLC35A2 (PMID 42927181) and the pair of PGM1 (PMID 38968673) the harvest does not hold that record (the reason was not examined).
  A text search of the stored records finds other records of the same two genes that name galactose, among them a registered trial for each gene, so the pairs may still be gradable from the harvest, but the record of version 3 is not in it.
- As the rule of the design says, a separate batch is built from the records that version 3 stored for those two pairs: the 24 records with a PubMed identifier that name the gene (10 for SLC35A2-CDG and 14 for PGM1-CDG), with the publication types in the style of PubMed.
  11 of the 24 are also in the harvest selection, and each is graded once, in the separate batch.
  The batch has the same format as every other batch and its identifier is in the same sequence; the builder prints which one it is.
- Seven of the 8 nonsense genes have records in the packets (COG2, GNPTG, SLC35A3, MAN1B1, B4GALT7, PGAP1, PIGT).
  `OSTC` has no record in the harvest and none in version 3, so that pair cannot be tested and is E0 by default, as all 8 were in version 3.

What the gate can and cannot show.

- A nonsense pair fails only if a grader writes a row that names its compound with a level of E2 or higher, so that half of the gate catches an invented row and a record read too generously, and nothing else.
- COG2 with manganese(II) chloride is the one nonsense pair whose compound is a common nutrient, so it is the one that a real record could link; the gate tolerates one failure of 8.
- A positive pair passes if any graded record shows it at E4 or higher, as in the rubric (the strongest evidence of the pair).
- `calibration_gate_v5.py` also prints, for each pair, whether the record that carried the version 3 grade was graded, and how many records of the gene were graded.

## The hard checks (section 8.2)

`validate_grades_v5.py` checks every line of a grader against the packet of its batch.

A line is dropped, which means that it leaves the table and is counted by reason, when:

- it is not valid JSON or not an object, or has neither the fields of a row nor those of a no-intervention line;
- a field of the row is missing;
- the gene and form are not in the batch, or the record identifier is not a record of that unit in the batch;
- a field has a value that is not allowed (kind, scope, design, direction, kind of outcome, type of negative evidence, level, contra evidence);
- the intervention is empty or longer than 200 characters;
- another row of the same record names the same intervention (the row with the highest level is kept).

A row is demoted to a mention at most when a check of its content fails: its level becomes E1 or lower, and it carries no negative evidence.
These are the checks:

- the quote is empty or has more than 25 words;
- the quote is not found verbatim in one field of the record after whitespace and case are normalised (a quote that is found only after dashes, quote marks, invisible characters and Unicode compatibility forms are folded is not verbatim: it is demoted too, and counted by the warning `quote_needed_folding`, which tells how many rows `--fold-quotes` would accept);
- the quote does not name the intervention or a listed synonym;
- the record names neither the gene nor its disorder (the used terms of the term table, as the packet lists them);
- the level is not `e_level_from(design, direction, outcome_kind)`;
- the design is a cohort of 5 or more and fewer than 5 treated patients are given.

Warnings change nothing: an unknown extra field, a number treated that is not a whole number, a typed negative that is not marked strong, a trial without results that gives a direction or an outcome, and a record with rows and a no-intervention line.
The report counts rows by reason, and a row that fails two checks is counted under both.

The registered check that the identifier resolves and the title matches (similarity of at least 0.85) is met by construction: a row has no title, and the record is taken from the packet by its identifier, which carries the stored title.
A later step that cites a record by its identifier can compare the stored title with `harvest_index_v5.csv.gz`.
No citation is written from memory, because every quote has to be found in the packet.

## The level rule

`e_level_from(design, direction, outcome_kind)` follows `repurposing_v3/litcheck/RUBRIC.md`, and the table of the brief is checked against it for every combination.

- A guideline or consensus is E5 when the direction is benefit or mixed, E4 for no benefit or harm, and E1 when no direction is stated.
- A trial with results and a cohort of 5 or more are E5 when the direction is benefit or mixed and the outcome is clinical or biochemical, and E4 in every other case.
- A case report or small series is E4 for any direction and outcome.
- A trial without results (a registered interventional trial with no reported result, such as a registry entry or a trial protocol) is E4 whatever the direction, like a case report, because no outcome is reported.
  The direction stays not stated and the outcome none, and the validator warns when a row of this design gives another value.
- Patient cells or a disease model is E3, mechanism only is E2, review or hypothesis is E1, and none is E0.

The design has nine words, in this order of strength: guideline or consensus, trial with results, cohort of 5 or more, case report or small series, trial without results, patient cells or disease model, mechanism only, review or hypothesis, none.
They are the words of `atlas_v5/ordering_v5.py`, and a test compares the two lists.
`trial without results` was added to the vocabulary at the request of the coordinator after the first version of this step; most ClinicalTrials.gov records of the harvest need it.

## The three passes

Pass 1: every batch goes to one grader, G1 to G6 by default.
`make_assignments_v5.py --pass 1` deals the batches to the graders in a fixed pseudo-random order, so the numbers of batches differ by at most one.

Pass 2: every record whose first-pass rows include a row of level E3 or higher or a negative row is graded again by a second grader who is not the first grader of that record and who does not see the first grader's rows.
The trigger reads what the first grader claimed, before the hard checks, so a row that a failed check demoted still sends its record on.
A negative row has the direction harm, no benefit or mixed, or any typed negative evidence.
The batches of pass 2 are made for each first grader apart, and each goes to the grader outside that group with the least work so far.

Pass 3: every record of pass 2 with a disagreement between the two sets of rows is read by a third grader who is neither the first nor the second.
A disagreement is any of these.

- A different set of interventions: an intervention that one set names and the other does not, where two names are the same intervention when they share a name after salts, a leading L-, D- or DL- and a charge are removed, and a combination is its own intervention.
- A different direction.
- A different type of negative evidence.
- Levels that differ by 1 or more, with the strongest row of the intervention and the level after the hard checks.

The third grader sees only these records, with the two sets of rows called SET A and SET B in an order that a hash of the record fixes, with no grader, no batch and no verdict of the checks, and it writes rows of its own.
How the three passes are combined into one table is not decided here and is for the owner to fix before the table is built.
A rule that follows the rubric and is conservative: where the two graders agree, take the agreed rows; where they do not, take the rows of the third grader that one of the other two sets supports, and mark a row that no other set supports as a mention.

## How to run each step

Everything is run from the repository root with `repurposing_v5/.venv/bin/python -I`.
No step uses the network.

```
# 0  once, and again before the graders start: build the packets and check that nothing has changed (counts, files and hashes)
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/build_packets_v5.py
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/build_packets_v5.py --check

# 1  after the freeze: the grader of every batch
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/make_assignments_v5.py --pass 1 --graders 6

# 2  start the graders (see below); then validate pass 1, look at the report, and run the gate
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/validate_grades_v5.py --pass 1
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/calibration_gate_v5.py

# 3  the second pass, then validate it
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/make_assignments_v5.py --pass 2
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/validate_grades_v5.py --pass 2

# 4  the third pass, then validate it
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/make_assignments_v5.py --pass 3
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/grading/validate_grades_v5.py --pass 3
```

To start a grader, give it only these things: the text of `GRADER_BRIEF_V5.md`, one batch file `grading/packets/pass<N>/<batch>.txt`, and the path of its output file `grading/grades/pass<N>/grades_<batch>.jsonl`.
Give it no other file of the repository and no access to the repository, because the notes, the tests and `calibration_gate_v5.py` name the calibration pairs.
For the self-check that the brief mentions, put `schema_v5.py`, `validate_grades_v5.py` and the `.jsonl.gz` of the batch in the folder of the grader, and give the command `python3 -I validate_grades_v5.py --batch <batch>.jsonl.gz --grades <output file>`.
A batch that a grader did not finish is given again with the same output file, and the brief tells the grader to add the records that are missing.
Once the graders of a pass have started, `build_packets_v5.py` and `make_assignments_v5.py` refuse to write packets with other content than the packets that they graded, unless `--force` says that those grades are to be thrown away.
A run that gives the same bytes is always allowed, so a rebuild from the same harvest is safe.
`validate_grades_v5.py --pass N` exits with 0 only when no line was dropped or demoted and every record of every batch has a line, so a batch with records that were not read shows up in its `records_pass<N>.csv`.
Look at the count of the warning `quote_needed_folding` in `report_pass<N>.csv` before deciding whether to run the validator again with `--fold-quotes`.

The files of `grading/validated/` are `rows_pass<N>.jsonl.gz` (every row that passed or was demoted, with its status, reasons, warnings and final level), `rejected_pass<N>.jsonl.gz`, `records_pass<N>.csv` (one line per record of a packet), `report_pass<N>.csv` (counts by reason) and `summary_pass<N>.json`.
A later step must read the column `e_level_final` and not the claimed `e_level`, and must ignore the negative evidence of a row that is demoted.

## Choices where the protocol is silent

The most conservative reading was taken each time.

1. A record is graded in the context of each unit that it is in, because the brief says the grader sees the gene and form, so 21 percent of the graded pairs (3,976 rows, 3,147 records) repeat a record.
2. The three treatment-study types named in the design are extended by Practice Guideline, Consensus Statement, Clinical Trial Protocol and Observational Study, and the narrower types of Clinical Trial that the harvest also keeps, because E5 includes guidelines and consensus statements.
3. A record that does not name the gene or its disorder is left ungraded, because a row on it could only be a mention.
4. The rank of the rule of the first 10 is the PubMed relevance rank, and every trial is selected whatever its rank.
5. Units and records are in a hash order, no rank is shown, and the publication types that say nothing about the design (Journal Article, Research Support, English Abstract) are not shown.
6. A trial is shown with its title, official title, registry status (including whether results are posted), why stopped, conditions, interventions and summary, and a quote may come from any one of these fields.
7. The batch size is 30,000 approximate tokens, which is about 56 records.
8. The quote check is verbatim up to whitespace and case, as registered, and a quote that matches only when dashes, quote marks and compatibility forms are folded is demoted, but counted by a warning, and `--fold-quotes` accepts it.
    The brief tells the graders to copy dashes and Greek letters as they are, although they are told never to write a long dash in their own text; the owner can look at the count of the warning before choosing the option.
9. A listed synonym is a name that the grader lists in the intervention field (after a semicolon, in brackets, or as the parts of a combination), or the form of a name without a salt, a leading L-, D- or DL- or a charge, as in the harvest.
   The check has no list of treatments, because a list of known treatments would favour them.
10. The level follows the rubric where it is explicit, and otherwise is the lower reading: a trial or cohort without benefit is E4, a guideline that states no direction is E1, and a registered trial without a reported result has its own design, `trial without results`, which is E4.
    A registry entry is a trial without results unless its summary itself reports a result, because the flag that results are posted is not a result.
11. The direction mixed counts as benefit for E5, because the rubric says benefit is an improvement even a partial one; the type of negative evidence carries the non-response.
12. The design none and the level E0 are allowed but the brief tells the graders not to use them.
13. The checks that drop a line are those that stop a row from being placed or read, and the checks that demote are those about its content; a demoted row is E1 at most and carries no negative evidence.
14. The check that a cohort has 5 or more treated patients was added, because E5 and group 1 of the lists would otherwise rest on a number that is not there.
15. A second row for the same intervention of a record is a duplicate (the strongest is kept), and a combination is not a duplicate of its parts.
16. A record with no line is unreviewed and is never read as a record without an intervention.
17. A negative row is a direction of harm, no benefit or mixed, or any typed negative evidence, which is the wider reading.
18. The text normaliser of this step spells Greek letters out (alpha, beta), which the normaliser of the harvest drops, so that a name with alpha in the term table is found in a text that writes the letter; 15 PubMed rows were saved by this.
19. The calibration pairs are in a module and not in a table of the committed tables, and their compounds are matched by a short list of names that the module holds.
20. The gate reads the first pass only, as the protocol says, and takes the strongest of the pooled rows of the gene and form that name the compound.
21. The separate calibration batch is made only for a pair whose needed record the harvest lacks, and holds only records of version 3 with a PubMed identifier.

## Risks to blindness that were noticed

- The repository names the calibration pairs (`calibration_gate_v5.py`, these notes, the tests).
  A grader must work in a folder that holds only the brief, its batch and, for the self-check, two scripts.
- The separate calibration batch has 2 units, is smaller than the others, and every record in it names galactose, because version 3 retrieved them by gene and compound.
  A grader that knows the field may see that it is special.
- The abstracts of the records of version 3 come from Europe PMC, which writes the section labels without a colon (`Background SLC35A2-CDG is ...`), whereas the harvest writes `BACKGROUND: ...`.
  The text was not changed, because a quote has to be found in the stored text.
- The unit header lists the names of the gene as the term table has them, and some are names of enzymes of a substrate, for example `GDP-L-fucose synthase`.
  That is a name and not a lead, and it cannot be removed without making the gene unreadable.
- A record is chosen because it names a library drug or nutrient, and the libraries are lists of what could be a lead.
  Nothing in a packet says which rule chose a record, but the selection shifts the share of records that name a drug or nutrient.
- The graders are models that know the field.
  The brief tells them to use the record only, and the check that the quote is found in the record limits a row that comes from memory only partly, because a record that names the intervention can still be read in the light of what the model knows.
  The second grader and the third grader limit this for rows at E3 or higher.
- The packets of pass 3 show two other graders' rows by design.
- The second grader does not see the first grader's rows, but a pass 2 packet holds only the records that the first grader marked at E3 or higher or as negative, so the choice of the records itself tells the second grader that they were noticed.
  A way to hide this is to add records that were not marked, and to ignore their grades; that costs more grading and is not done here.
- A record that is shared by many genes (up to 26) is read in each unit, and the graders can give it different readings in different units.
- The `.jsonl.gz` files hold the same text as the `.txt` files, so a grader should be given the `.txt` only.

## Limits

Evidence levels come from titles, abstracts and trial records read by model graders and not from full texts (protocol section 12).
Only the records that the harvest retrieved are graded, and the harvest holds at most 150 PubMed hits for a unit.
The calibration gate cannot show that the graded table is complete, only that the graders read the pairs that it holds at the levels that version 3 gave.
Nothing here has been tested with a real grader.

## Tests and lint

```
repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_grading.py
repurposing_v5/.venv/bin/python -I -m ruff check repurposing_v5/evidence/grading repurposing_v5/tests/test_v5_grading.py
```

The tests use synthetic harvests, the examples of the brief and, when the stored records of the harvest are in the work folder, the real tables: a fresh build must give the committed tables and the files of the work folder must have the committed hashes.
Four tests are skipped when the work folder holds no stored harvest or no built packets, and say so.
