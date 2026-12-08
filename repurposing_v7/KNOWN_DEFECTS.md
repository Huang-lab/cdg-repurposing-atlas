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

## 5. Most of what is proposed comes from the weakest method

Of the leads for the 198 CDG genes, more than nine in ten come from the method that raises the amount of a gene in cancer cell lines.

| Kind of lead | Judged | Were known treatments | About |
| --- | --- | --- | --- |
| raises the gene, one source | 433 | 7 | 1 in 62 |
| raises a gene that can stand in | 246 | 4 | 1 in 62 |
| raises the gene, two sources agree | 6 | 0 | too few to tell |
| raises a gene that partly covers | 21 | 0 | too few to tell |

Compare the best kinds: a treatment borrowed from a gene sharing a metabolite is right about 1 in 3, and a nutrient feeding a route around the block about 1 in 4.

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
Three quarters of the drug answers are treatments that some other disease also uses, which is why the bar is the common-treatments list and not chance,
and why the same measures are also computed on only the answers particular to their own disease.
On that harder measure the numbers are small: 1 of 71 genes on the drug track and 9 of 40 on the nutrient track.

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
2. The slides are nineteen slides on a canvas of a fixed size, scaled to the screen, with the keyboard, an overview grid, full screen and printing to a PDF, in place of a
   page of headings to scroll through.
3. Two published tables changed in one column and in no other way.
   The reason printed beside a published record used to end with the grade of the evidence in a code, after the kind of study it came from had already been named in words.
   The code said nothing the words did not, and a code is not allowed in text a reader sees, so it is gone; 55 rows across the two tables are affected and nothing else is.
4. A reason written by a method may name a reaction by the identifier it carries in the model of the cell's chemistry.
   That identifier stays in the published tables, where somebody may want to look the reaction up, and is turned back into words on the pages.
5. The check that opens the published pages in a browser now also measures the contrast of every piece of text in both themes, finds text that is cut off, and finds anything
   that escapes the card it is in; it reads the slides one slide at a time.
   It found a fault in the new pages while they were being built, where the labels under a plot escaped their card on a narrow screen, and that was fixed before anything was published.
