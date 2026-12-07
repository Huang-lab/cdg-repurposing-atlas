# How version 7 is tested, written before it was tested

For non-commercial research use only.
Every lead this package produces is a hypothesis for laboratory evaluation and never a clinical recommendation.

This document was written and committed before any score was taken, and the freeze record was written before any score was taken.
That order is the only thing that makes a benchmark result mean anything: a test whose rules are settled after the result is known is not a test.

## 1. What is being tested

The same function that builds a gene page.

`nominate(gene)` returns every lead for a gene, with its method, its grade and the reason for it.
The public tables are built from it and the benchmark scores it, so a figure on a page and a figure in the scorecard describe the same thing.

In version 6 they did not.
The tables were built from files the methods wrote under rules that applied only to the 198 CDG genes, while the benchmark scored a ranking that never decided what appeared on a page.
No figure on the pages had been tested, and no figure from the benchmark described what was shown.

Two things are switched off when the benchmark calls it.

The published-evidence overlay, so that nothing is handed back the answer it was given.

The gene's own disease group, for the one method that reads the answer keys.
That method borrows a treatment established for a gene close by, and without this it would return the answer for the very gene being asked about.

## 2. What is being tested against

Four lists of what is used for a genetic disease, put into one shape by `rp7/benchmark/truth.py`.
No row is added, no row is removed, and nothing is decided by looking at what a method said.

| List | How it was used before | What it can show now |
| --- | --- | --- |
| development | used to build the methods | nothing about how they do on anything new |
| block B | used to judge the fixes between versions | nothing about how they do on anything new |
| block C | opened in version 4 | regression, not confirmation |
| block D | opened in version 5 | regression, not confirmation |

**No list contains a CDG gene.**
Everything measured here is measured on other genetic diseases.

**Every list had been opened before this version was designed.**
Every figure is therefore an upper limit, and none of it is blind.
Both of those sentences appear on the public page beside the numbers.

Three repairs are made on the label side, and only there.

Every row is read through the same item key the methods use, so that the method and the answer key are counting the same things.
A thing that can be eaten belongs to the nutrient track only, which ends the double counting that had 154 of 328 drug-track answers also counted as nutrient answers.
One definition of a disease group is used throughout, and two genes that share a complex are one group, because a treatment for one subunit is not independent evidence for another.

Every answer is marked as shared with another disease group or particular to its own.
Three quarters of the drug answers are shared, which is why a list that merely knows which treatments are common does well, and why that list is the bar.

## 3. What is measured

Four questions, four measures.
A single score would hide which question it answers.

| The question a reader has | The measure |
| --- | --- |
| Does the method say anything for this gene? | the share of test genes it offers a lead for |
| Is a known treatment near the top? | the share of genes with a known treatment in the first ten leads |
| How often is a lead it shows right? | known treatments among the leads shown, stated as "at least" |
| Does it put forward things known to be harmful? | the share of harmful-or-failed pairs it shows in the first ten |

Precision is stated as "at least" because an answer key is a list of what somebody has written down, not a list of everything that works.
A lead that is not in the key is not known to be wrong.

A gene the method says nothing about counts as a miss, not as an absence.
Every method is measured against the same genes, or a method could look good by speaking only where it is confident.

The same four are also computed on the answers that are particular to their own disease.
That is where a method has to show it knows something about the disease in front of it rather than which treatments are common.

## 4. What it is compared with

**Picking ten at random**, worked out rather than simulated, from the size of the catalogue and the number of answers for each gene.

**The treatments other diseases use**: the items used by the most other disease groups, with the gene's own group left out.
This list knows nothing about the disease in front of it and it is strong.
Beating it is the test; beating chance is not.

## 5. The registered test

One for each track, fixed here before any score was taken.

> The share of genes for which every method together puts a known treatment in the first ten leads, minus the same share for the treatments other diseases use, is greater than zero.

Decided by a sign-flip test over disease groups, 10,000 draws, seed 20261207, at p below 0.025, which is 0.05 shared between the two tracks.

Three outcomes are possible and all three will be published as they come: **better than the treatments other diseases use**, **no clear difference**, **worse**.

A result of "no clear difference" on lists that were used to build the methods would not be a surprise and is not a failure of the package.
It is what the data can support.
Nothing in this protocol is changed after the result is seen.

## 6. How a result is given a range

Resampling whole disease groups, 10,000 draws, seed 20261207.
Two genes causing one disorder are not two independent facts, so a range taken over genes would be too narrow.

A mean over genes is taken within a disease group first and then across groups, so that a disorder with many genes does not count more than one with few.

## 7. How a lead is ordered, and what the number beside it means

Each pair of a method and a grade is a bin, and each bin gets a figure: of the leads of this kind shown for a test gene, how many were known treatments.

The gene's own disease group is always left out.
No disease group contributes more than five leads to a bin, so one well-studied disease cannot set a bin's figure.
The figure is pulled towards the method's own overall rate, by ten pseudo-leads, so a bin with few leads does not swing to an extreme.

A bin with fewer than 20 leads across fewer than 8 disease groups shows its counts and the words "too few to tell", and never a rate.
Leads are ordered by the low end of the bin's range, so a bin cannot rank high on luck.

A method that cannot be tested at all shows its counts and says so.
The method that raises a sugar donor is in that position: the table it reads was built for the 198 CDG genes and for no others.

## 8. What is frozen, and when

`rp7/benchmark/freeze.py` writes the hash of this document, the release, the record of what the package reads, every module of the package, what the methods proposed, and what was nominated.
From then on the writers refuse to write different bytes to any file the record names, so running a stage again is a check and not a chance to change the answer.

The record also carries when the freeze was taken, which commit the tree was at, and whether anything was uncommitted.
Version 6's record had none of those, so there was no way to tell afterwards whether the thing scored was the thing frozen.

The score is then taken once.
A marker records when, and a second run is refused.
Both the freeze and the score refuse to run from inside a test, so no test can take a score by accident.

## 9. What this cannot tell anyone

It cannot say anything about CDG.
No CDG gene is in any answer key.
What it can say is how often each kind of reasoning matched a known treatment in other genetic diseases, with the answers for the disease being asked about held out.

It cannot say anything about new diseases.
Every list had been opened before this version was designed.

It cannot say that a lead that is not in an answer key is wrong.
The keys are lists of what somebody has written down.

It cannot speak for the method that raises a sugar donor, or for any rule written by hand after seeing a known answer.
Eight of the nineteen rules in the register are of that kind and each says so.
