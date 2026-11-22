# Brief: blinded grading of prior art for gene and intervention pairs

Your directory: `litcheck/` (this folder).
Do not read or write anything outside it, and never open any path that contains `benchmark_v2`, `private`, `sealed`, `truth` or `key`.
Do not use the web; everything you need is in the files named below.

## Task

Your id is given in your instructions (for example R1). Grade the pairs listed in `grading/assignment_<id>.csv` and, separately, in `grading/assignment_<id>b.csv` (column `pair_id` in both); write `grading/grades_<id>.csv` for the first file and `grading/grades_<id>b.csv` for the second, and run the checker on each. The pairs of the second file were or will be graded independently by someone else; you never see their grades.
For each pair the records to read are in `packets/<pair_id>.txt` (Europe PMC records with titles and abstracts that mention both the intervention and the gene or disorder, and any registered ClinicalTrials.gov studies; the packet states how many further retrieved records were left out because they mention only one side).
Apply `RUBRIC.md` exactly.
You are not told where the pairs come from.
Some may come from a ranking method, some are random, some are textbook examples, some are nonsense; grade every pair strictly on the records, in the same way, without guessing the origin.
Do not use what you remember about the field to raise a level; if the provided records do not show it, the level is lower.
Read every record's title and abstract (and every trial record) before deciding; do not skim.
Pairs without any shown record or trial are E0 and are already graded; they are not in your assignment.

## Output

Each output file has one row per assigned pair and these columns:

`pair_id, level, contra, best_pmid, best_nct, n_relevant_records, justification, quote`

- `level`: E0 to E5 as in the rubric.
- `contra`: none, weak or strong.
- `best_pmid` and `best_nct`: the record that carries the level (empty if none).
- `n_relevant_records`: how many provided records are relevant in the sense of the rubric.
- `justification`: at most 40 words, plain language, saying what the best record shows and why the level follows.
- `quote`: at most 25 words copied verbatim from the best record's abstract or title (empty for E0); it must appear in the provided file.

Work in batches of about 10 pairs; write the CSV incrementally so that nothing is lost.
When finished, run `python3 -I grading/check_grades.py grading/grades_<id>.csv` and the same for `grades_<id>b.csv` (provided): it checks the columns, that every assigned pair is graded, and that every quote occurs in the packet; fix every failure it reports.

## Rules

- Use a plain hyphen, never an em dash.
- Do not edit any file other than your own output.
- Final report: at most 150 words, with the count of pairs per level and any pair you found ambiguous (the pair id and why).
