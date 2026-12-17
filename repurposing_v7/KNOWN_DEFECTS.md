# What is wrong with version 7, and what it cannot tell you

For non-commercial research use only.
Every lead in this package is an untested laboratory hypothesis and never medical advice.

Read this before taking any number here as support for anything.
The numbers that follow were measured, not estimated, and the limits are stated in the same words as the results.

## 1. The test that was registered in advance did not pass

Before any score was taken, `PROTOCOL.md` registered one test for each track: that the methods together put a known treatment in the first ten leads for more genes than a list
of the treatments other diseases use, judged by a sign-flip test over disease groups at p below 0.025.

| Track | The methods together | The common treatments | Difference | p |
| --- | --- | --- | --- | --- |
| drugs | 35 of 140 genes | 37 of 140 genes | -0.3 in every 100 | 0.59 |
| nutrients | 92 of 183 genes | 89 of 183 genes | +5.8 in every 100 | 0.23 |

**Neither track shows a clear difference.**
On the drug track the methods are marginally behind; on the nutrient track marginally ahead; neither gap is larger than the noise.

The protocol named this outcome in advance as one of three, and nothing was changed after the result was seen.
What it means is that on these lists, knowing which treatments are commonly used is about as good as everything the methods do between them.
What it does not mean is that the individual methods are worthless: three of the five have a measured track record, and section 3 gives them.

## 2. The protocol describes an order that the score did not use

Section 7 of `PROTOCOL.md` says that leads are ordered by the low end of each kind's range.
The score was taken on a different order: the one a reader actually sees, by how direct each method's reasoning is, then by the method's own number, then by name.

That sentence in the protocol is wrong, and it is left standing exactly as it was frozen.
A protocol that can be edited after a result is no protocol, so the frozen text is not touched and the correction is recorded here, which is what this document is for.

What governs is the order that was scored, here and in the tables, so that what is measured stays the same thing as what is shown.
The figure for each kind of lead is shown beside the lead and is not used to re-order anything.
The registered test in section 5 of the protocol is unaffected: it was computed on the scored order either way.

This is the one place where the package did not do what its own protocol said.

## 3. A lead with a better record can sit below one with a worse record

Within a gene, leads are in the order that was scored: by how direct each method's reasoning is, and then, where two are equally direct, by that method's own number.

Those numbers are on different scales and mean different things, which is exactly the reason given elsewhere in this package for not comparing them.
The consequence is visible on the gene pages.
For MPI, a nutrient proposed because MPI needs it as a cofactor, a kind of lead that is right about 1 in 12, sits above galactose borrowed from a gene sharing a metabolite,
a kind that is right about 1 in 3.
Those are the figures as first published; counting every lead they are about 1 in 19 and about 1 in 5, which is defect 12 below, and the order is the same.

This was found after the score was taken.
Re-ordering the leads and scoring again is exactly what the one-score rule exists to prevent, because the new order would have been chosen knowing how the first came out.
So the order stands, and the figure for each kind of lead is printed on every row, where a reader can see that the row below has the better record.

The next release scores the list already ordered by those figures, which is what section 7 of this release's protocol described and what it should have done.

## 4. A committed file holds the path of the machine it was built on, and cannot be corrected without re-scoring

`outputs/engines/coverage.json` records where the sweep over every gene was written, and it records it as an absolute path beginning with the home folder of whoever ran the build.
That breaks this repository's rule against machine-local paths, which exists because such a path is unrunnable anywhere else and tells a reader something about the person who ran it.
`scripts/check_hygiene.sh` reports it.

It cannot be corrected in this release.
The file is named by the freeze record, so the writers refuse to change it, which is the guard working as intended.
Correcting it means taking the freeze again and scoring again, and a score taken a second time is exactly what the one-score rule forbids, whatever the reason.

What is known about the consequence: the file is a count of the sweep and is read by nothing.
It is not an input to the score, and the one line that writes it formats a string.
No figure anywhere in this package depends on it.

The next release writes the work folder by name instead of by path, and this file goes with it.

On 7 December 2026 the repository's hygiene check was given an exemption for this one file, in `.hygieneignore`, with the reason written beside it, so that the check passes for every other file and fails on any new one.
The file itself is unchanged and still hashes the same.

## 5. Most of what is proposed comes from the weakest method

Of the leads for the 198 CDG genes, more than nine in ten come from the method that raises the amount of a gene in cancer cell lines.

| Kind of lead | Judged | Were known treatments | About | Counting every lead (defect 12) |
| --- | --- | --- | --- | --- |
| raises the gene, one source | 433 | 7 | 1 in 62 | 7 of 3,437, about 1 in 491 |
| raises a gene that can stand in | 246 | 4 | 1 in 62 | 4 of 8,084, about 1 in 2,021 |
| raises the gene, two sources agree | 6 | 0 | too few to tell | 0 of 6 |
| raises a gene that partly covers | 21 | 0 | too few to tell | 0 of 65 |

The first three columns of figures are as first published.
Compare the best kinds: as first published, a treatment borrowed from a gene sharing a metabolite was right about 1 in 3, and a nutrient feeding a route around the block about 1 in 4.
Counting every lead, those are about 1 in 5 and about 1 in 7, and of the two kinds above the first is right about three times as often as picking at random would be and the second no more often.

A change in messenger RNA in a cancer cell line is several steps from more working protein in a patient: more message is not always more protein,
protein made is not always folded, and folded protein is not always where it is needed.
That sentence is on every one of those leads.
They are shown because deleting them is what version 6 did to defensible leads as well, and because the number beside them says what they are worth.

## 6. One method cannot be tested at all

The method that raises a sugar donor reads a table built for the 198 CDG genes and for no others, so there is no other disease to test it on.
It speaks for 28 genes and it found a treatment that is already known, the fucose for SLC35C1.
Both facts are shown together on every lead it produces: it found something real, and it has no measured record.

## 7. Nothing measured here is about CDG, and none of it is blind

No answer key contains a CDG gene.
Every figure in this package comes from other genetic diseases, and transfers to CDG only as far as the reasoning transfers.

All four lists of answers had been opened before this version was designed: two were used to build the methods, one was opened in version 4 and one in version 5.
Every figure is therefore an upper limit, and no figure is blind.

Adding a list of answers that nobody has opened was considered for this release and not done.
Until one exists, no number here can say how these methods do on something new.

## 8. The answer keys are incomplete, and mostly weak

An answer key lists what somebody has written down.
A lead that is not in a key is not known to be wrong, which is why every share of leads that turned out right is stated as "at least".

Most entries are of the weaker kind, recorded on expert opinion rather than on a trial.
Of the drug answers 59% (153 of 259) are treatments that some other disease also uses, and of the nutrient answers 88% (310 of 352),
which is why the bar is the common-treatments list and not chance, and why the same measures are also computed on only the answers particular to their own disease.
On that harder measure the numbers are small: 1 of 71 genes on the drug track and 9 of 40 on the nutrient track.

An earlier version of this section, `PROTOCOL.md` and the docstrings of `score.py` and `truth.py` say that three quarters of the drug answers are shared.
That was the share in version 6 and it is not the share in this answer key, which was counted on 7 December 2026 from the key itself.
The frozen files are left exactly as they were frozen, and this is the correction; the pages now work the share out from the key instead of stating it.

## 9. Eight of the nineteen rules were written after seeing a known answer

The register records for every rule whether it was written after seeing a treatment that is already known.
Eight of nineteen were.
A rule of that kind cannot also be evidence that a method found the answer, and the methods are not credited for what those rules produce.

## 10. Two ideas from version 6 are not in this release

Version 6 had a method that matched a drug to its recorded target, and one that worked through measured interactions between proteins.
Neither is here.

Both were examined and both are nearly blind to CDG: exactly one of the 198 genes has an approved drug with a recorded mechanism against it, two have measured binding,
and none has a partner in a complex with an eligible activator.
In version 6 the two produced no row at all for any CDG gene.

They are left out rather than carried over as empty, and they are not added now because the benchmark for this release is already frozen and scored,
and a method added after a score has no score.
They belong to the next release, with the benchmark run again around them.

## 11. What has not been checked by anyone

No lead in this package has been tested at a bench by this project.
No clinical specialist in CDG and no glycosylation biochemist has read these lists.
Evidence levels on the published CDG records were graded from titles, abstracts and trial registries rather than from full texts, and that grading was done in an earlier version.

## 12. The figure first published for each kind of lead flatters the kinds that show many leads

The scorer counted how often a lead of each kind turned out to be a known treatment under a limit: no disease could contribute more than five leads to a kind, and where a disease had more, the ones that turned out right were kept and the others dropped.
The limit was meant to stop one well-studied disease from setting a kind's number.
What it does is count each disease on its best five leads, so a kind that shows dozens of leads for each of a few diseases is measured on its luckiest handful.
The more leads a kind shows, the more that flatters it.

This was found on 7 December 2026, after the score was taken, by recounting from the same leads and the same answer key.
`rp7/benchmark/rate_audit.py` does the recount, and it refuses to go on unless counting the published way reproduces every published count exactly, which it does for all 13 kinds that have a lead.
Counting every lead gives these figures for the kinds that can be judged, beside what picking the same number of leads at random would have found:

| Kind of lead | As first published | Counting every lead | A random pick |
| --- | --- | --- | --- |
| supply, what the gene's own reaction makes, or something it carries | 15 of 86, 1 in 6 | 15 of 101, 1 in 7 | 1 in 511 |
| supply, a cofactor the gene needs in order to work at all | 31 of 372, 1 in 12 | 31 of 598, 1 in 19 | 1 in 506 |
| supply, something that takes part in a small pathway the gene is in | 6 of 112, 1 in 18 | 6 of 238, 1 in 40 | 1 in 507 |
| bypass, feeds a route that reaches the whole of what the blocked step would have made | 9 of 36, 1 in 4 | 9 of 63, 1 in 7 | 1 in 747 |
| borrowed, established for a gene in the same complex, or one that runs the same reaction | 17 of 66, 1 in 4 | 18 of 81, 1 in 4 | 1 in 705 |
| borrowed, established for a gene that shares a specific metabolite | 108 of 300, 1 in 3 | 119 of 579, 1 in 5 | 1 in 604 |
| borrowed, established for a gene on the same short pathway | 34 of 149, 1 in 4 | 39 of 213, 1 in 5 | 1 in 548 |
| transcription, raises the gene itself, on one source of cell-line measurements | 7 of 433, 1 in 62 | 7 of 3,437, 1 in 491 | 1 in 1,448 |
| transcription, raises a gene that can stand in for the broken one | 4 of 246, 1 in 62 | 4 of 8,084, 1 in 2,021 | 1 in 1,495 |

Reading it:

- The two kinds that raise the amount of a gene in cells show by far the most leads and were flattered the most: 1 in 62 became 1 in 491 and 1 in 2,021.
- Of those two, the first found 7 known treatments where picking at random would have found about 2.4, which is about three times as many, and the second found 4 where about 5.4 would be found by chance, which is no better than guessing.
  The method that proposes more than nine in ten of the leads for the CDG genes is therefore at, or not far above, the level of guessing.
- Every other kind is between 13 and 157 times as good as a random pick.
  A random pick is the weakest bar there is, and the bar that was registered was the common-treatments list, so this says only that those kinds are doing something real, not that they beat what is commonly used.

What is not affected:

- The registered test never used the limit.
  The share of genes with a known treatment in the first ten leads is counted with nothing dropped, so section 1 stands as it was.
- Each method's own record in the first ten leads, on the report card and in its plot, is counted without the limit too.
- No method's track-record label changes when every lead is counted.
  The three that had a track record still have one, the transcription method still has a weak one, and the donor method still cannot be tested.
  The build stops with a message if that ever stops being true, because the correction on the pages says it.

What was done, and what was not:

- The figure for each kind of lead on the pages, on the slides, in the report card and in `RESULTS.md` now counts every lead, with the figure first published printed beside it and marked as such.
- The report card table gained four columns at its end, and no existing column or row of it changed.
- The two tables of leads hold the figure as first published beside every lead and are not changed.
  A published row is not rewritten, and the figure for every kind is in the report card, one lookup by method and kind away.
  `TABLES.md` says so beside the column, and the gene pages show the corrected figure on each lead.
- The rule that keeps at most three leads of a weak kind on the first page of a gene used the figure as first published.
  With the corrected figure one more kind, a nutrient on a small pathway the gene is in, would count as weak, and four leads, one each on four genes, would move off the first page.
  That was worked out by applying the rule's own constants to the published tables.
  The tables are not changed for it, and all four leads are in them either way.
- Nothing in the scorer or its result was changed, because both are named by the freeze record and a second score is exactly what the one-score rule forbids.
  The recount sits beside the scorer and does not replace it, and both are published.

The next release counts every lead, and recomputes every figure a reader is shown with a second implementation that shares no code with the first, which is the check that would have caught this.

## Changes made on 7 December 2026: the pages and the slides were rebuilt in the format the earlier site used

On 7 December 2026 the owner of the repository asked for everything in this release to be presented in the format the previous public site used: a portal with a
sticky section bar, cards and counters, a gene browser with a search and a filter beside the list, and a slide deck on a fixed canvas rather than a page to scroll.
This is a change of presentation, decided by the owner, and not the repair of a failing check.

No score, no rank, no figure, no row of any table and no file named by the freeze record changed.
Every check that passed before the change passes after it, none was loosened to make another pass, and the one check that was already failing, defect 4 above, still fails
for the same reason and no other.

1. The four pages are built from one stylesheet and one page frame, in `rp7/pages/shell.py`, with the pieces more than one page draws in `rp7/pages/parts.py`.
   The two fonts that were already copied into `inputs/` are now actually used; before this change the pages named a font that was never embedded, so they were drawn in
   whatever the machine had.
2. The slides are slides again, on a canvas of a fixed size scaled to the screen, with the keyboard, an overview grid, full screen and printing to a PDF, in place of a
   page of headings to scroll through.
3. Two published tables changed in one column and in no other way.
   The reason printed beside a published record used to end with the grade of the evidence in a code, after the kind of study it came from had already been named in words.
   The code said nothing the words did not, and a code is not allowed in text a reader sees, so it is gone; 55 rows across the two tables are affected and nothing else is.
4. A reason written by a method may name a reaction by the identifier it carries in the model of the cell's chemistry.
   That identifier stays in the published tables, where somebody may want to look the reaction up, and is turned back into words on the pages.
5. The check that opens the published pages in a browser now also measures the contrast of every piece of text in both themes, finds text that is cut off, and finds anything
   that escapes the card it is in; it reads the slides one slide at a time.
   It found a fault in the new pages while they were being built, where the labels under a plot escaped their card on a narrow screen, and that was fixed before anything was published.

## Corrections made on 7 December 2026: the figure for each kind of lead, and four smaller faults

These are corrections of what was published, found after the score was taken, and not changes of presentation.
Each is listed with what it touched.

1. The figure for each kind of lead is recounted with nothing dropped, and shown first, with the figure as first published beside it (defect 12).
   It touched the start page, the page on how well this works, the slides, the gene browser, `RESULTS.md`, `TABLES.md` and the report card table, which gained four columns at its end.
2. The share of drug answers that some other disease also uses was typed as three quarters on the page on how well this works and in section 8 above.
   The page now works it out from the answer key (59% for drugs and 88% for nutrients), and section 8 says so.
3. The slide on the method that borrows a treatment said that a kind of lead borrowed from a gene sharing a metabolite had the best record of anything.
   Counting every lead, the best record belongs to the kind borrowed from a gene in the same complex or running the same reaction, so the slide now names its best kind from the figures and says it is the best only where it is.
4. Ten links to clinical trials were built from an identifier that the tables write with its prefix repeated, so they led nowhere.
   They now lead to the trial.
5. The reason the donor method cannot be tested began with a lower-case letter and had no full stop, on the page on how well this works, in the slides and in the gene browser.
   It is now a sentence.
6. The cards stacked inside one section on the page on how well this works touched one another; they now keep the distance the rest of the page keeps.

No score, no rank, no row of either table of leads, no figure in the registered test and no file named by the freeze record changed.
The report card table changed only by four columns appended to it.
The new tests are in `tests/test_v7_audit.py`.

## Notes added on 8 December 2026, while building version 8: two faults that were found after the score was taken

These are notes, and not changes.
No score, no rank, no figure, no table and no file named by the freeze record of this release changed, and nothing here was scored again.
Version 8 differs from this release in these two places and says so in its own protocol, and the differences are listed here so that a reader of this release can see what they are.

1. One row of block D has the word "and" where a gene should be.
   The row is `T5D_0007`, leucine for Diamond-Blackfan anaemia, and the ten genes of that disorder have rows of their own.
   How the word came to be in the gene cell was not looked into.
   Version 7 read it as a gene, so the nutrient track of the score tested 183 genes, and one of them was that word.
   No method and no list could have found a treatment for it: no method proposes anything for a word, and leucine is used by three disease groups in the keys while the twelfth most used treatment is used by six.
   So no count of genes with a known treatment in the first ten is changed by it, and every share of genes taken over the 183 is lower than it would have been over the 182, by about half of one percent of itself.
   The file of block D is left as it was, because the inputs manifest that the freeze record names holds its hash.
   Version 8 leaves the row out when it reads the list, by its identifier, and says so in its protocol, so that block D has 24 genes there and not 25.

2. Version 7 matched a drug that can also be eaten to a nutrient by the name that is left once its salt words are taken off, and took the last of the nutrient items that share one such name, in the order of their keys.
   That is an accident of how the keys are written, and it matched the wrong item for eighteen drug items.
   Ten sodium salts became the one nutrient `sodium succinate hexahydrate`, which is right for sodium succinate and wrong for the other nine, sodium benzoate among them.
   Five items of calcium became `calcium citrate`, ascorbate became `sodium ascorbate`, sapropterin dihydrochloride became `sapropterin`, and testosterone and dehydroepiandrosterone became `testosterone sulfate` and `dehydroepiandrosterone sulfate`.
   A drug that is matched to a nutrient is moved to the nutrient track, so 19 of the 351 nutrient answers of the four lists, 16 of the 240 in the development list and 3 of the 94 in block B, were answers for a sodium salt that were counted as answers for that one nutrient, 18 of them for sodium benzoate and 1 for sodium chloride.
   That item was used by twelve disease groups, which made it tied with glucose for the most used nutrient of the four lists, and the list of the treatments that other diseases use is the bar of the registered test on nutrients.
   Nothing was measured of how that test would have come out without it, because the score is not taken again.
   Version 8 matches the eighteen drug items differently, and its protocol lists them.
   The other 131 matches are the same, and no drug is matched that was not.

## Note added on 10 December 2026: the files that the check of the copies reads are no longer in the working tree

This is a note, and not a change.
No score, no rank, no figure, no table and no file named by the freeze record of this release changed, and nothing was scored again.
Versions 3, 4, 5 and 6 and the site of version 6 were removed from the working tree of the repository on 10 December 2026, and every file of them is in the history of the repository.
The check that each input of this release is still the file it was copied from (`python3 -I scripts/vendor_v7_inputs.py --check`, and the two tests of the inputs that read the same files) needs versions 3 to 5, so it cannot run in the working tree any more.
Those two tests skip there, and say why, unless `CDG_REQUIRE_ARCHIVES=1` asks for them, which is what the whole repository did until this day and what it no longer does for this package.
The check runs where the files are: `ARCHIVES.md` at the root of the repository says how to open the repository as it stood before the removal, and how to check from the history alone that each of the 49 inputs that this release copied still has the hash it recorded.

## Correction made on 16 December 2026: `run.py verify` checks the inputs and the freeze record without writing anything

`run.py` documented `python3 -I repurposing_v7/run.py verify` as running every check that writes nothing, and `ARCHIVES.md` named it as the command that verifies `outputs/benchmark/PROTOCOL_FROZEN.json`.
In `run.py`, `verify` was routed through the same loop as `all`, so running it executed every repeatable build stage, never called `rp7.benchmark.freeze.verify`, and failed with `rp7.io.FrozenFileChanged` on `outputs/engines/coverage.json` whenever the work folder differed from the one recorded at the freeze (defect 4).

`run.py` is not named by `outputs/benchmark/PROTOCOL_FROZEN.json`.
`verify` now checks `rp7.inputs.differences` and `rp7.benchmark.freeze.verify` and writes nothing, matching version 8, with regression tests in `tests/test_v7_scaffold.py` and a step in `.github/workflows/ci.yml`.
No score, no rank, no figure, no table and no file named by the freeze record changed.
