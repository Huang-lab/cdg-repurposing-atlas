# Model review of the Other methods descriptions

A language model, not a human expert, read the hand-written descriptions of the nine methods on the Other methods tab (what each does, its short summary, the facts shown, how to read it, its limits) against copies of the source files.
It is a check that removes errors; it shares blind spots with the model that wrote the descriptions and is not a review by a person who knows the methods.

## What the reviewer got

- `CLAIMS_as_read.md`: the statements, exactly as the reviewer saw them (the data file of that moment; the page has changed since).
- Copies of the scorer summaries of sealed blocks A and B, the README and leakage notes of the target matcher and MATRIX, the READMEs of the accumulation and flux methods, the first-program scoreboard, the L1000 summary numbers and calibration, the OREVID summary and the head of the two reversal tables.
  These files are all in the package under their own names; the reviewer did not get the package README, the stack configurations or Amendment 2 (`benchmark/coordinator_tools/amendment2.md`), which is why some statements were reported as unsupported.
- No web access and no other folder.

## Result

`report.txt` is the reviewer's report as written: 1 wrong statement, 6 unsupported, 7 overstated and 7 ambiguous statements, one table that added up to 199 genes for 198, and a list of what was not checked.
Each finding was checked against the sources by the coordinator and led to a correction or to the citation of the file that supports the statement (the stack configurations, Amendment 2, the package README, the first-program README in the archive, the TxGNN slides of the deck).
The main corrections: "the same menu" became "nearly the same menu (9 of 10 drugs)", "beats" and "finds" became "better mean percentile than" and "reproduces", T1c is a complex, family or multi-target record and not a family member, the OREVID and reversal statements follow the sources (no "organoid", no "four series"), the comparison table shows sealed numbers for accumulation, and "none passed" now says that six methods were scored on the sealed test and three were not.
The corrected text was not read by the reviewer again.
