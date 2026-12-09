# How version 8 is tested, written before it was tested

For non-commercial research use only.
Every lead this package produces is a hypothesis for laboratory evaluation and never a clinical recommendation.

This document was written and committed before any score was taken, and the scorer refuses to take one until the freeze record, which holds the hash of this document, has been written.
That order is the only thing that makes a benchmark result mean anything: a test whose rules are settled after the result is known is not a test.

## 0. What is different from version 7, and why

Version 7 registered one test for each track: that all its methods together put a known treatment in the first ten leads for more genes than the treatments other diseases use.
It was scored once, and neither registered test passed.
On drugs the methods together were 0.3 points behind the common list.
On nutrients they were 5.8 points ahead, which was not clear either.

The owner of the project judged that test too strict, and the reason is a fact about the answer keys.
A key records what has been tried.
A treatment that many diseases use has been tried many times, so a list that merely knows which treatments are common does well on it, and a method that proposes something new has little chance of matching the key.
A comparison with that list as the bar is therefore harder on a new idea than on an old one, for a reason that has nothing to do with whether the idea is any good.

So version 8 asks two different questions of every method, and it says so here before anything is scored.

**This standard was written after version 7's result was known.**
It was not set before version 7 was scored, and it is not a prediction that version 8 will do better.
It was registered, in this document, before anything in version 8 was scored.
That is the only claim made for it.

Two more things changed, and both are corrections.
Version 7 published "about 1 in N" rates for each kind of lead from a count that kept at most five leads from each disease group and kept the right ones first.
Those rates were too good, and version 7 cannot be corrected in place because it was frozen.
Version 8 counts every lead and drops none, and a test builds a case where the old count and the new one disagree.

Version 7 also said that about three quarters of the drug answers are shared with another disease group.
That figure was version 6's.
Version 8 does not state a share in this document.
It states each answer's popularity, and the pages show the measured shares.

One defect of an answer key that version 7 carried is also corrected, and it is a deviation from version 7 that is said here.
One row of block D, `T5D_0007` (leucine for Diamond-Blackfan anaemia), has the word "and" in its gene cell, which is not a gene.
It is left out when the list is read, by its identifier, and the file is as version 7 had it.
Block D then has 24 genes and not 25, and no method is counted as missing a gene that was never one.
Version 7's published figures carry the row, and its known defects now say so.

A second defect of an answer key that version 7 carried is also corrected, and it is a deviation from version 7 that is said here.
A drug that can also be eaten belongs to the nutrient track, and version 7 matched a drug to a nutrient by the name that is left once its salt words are taken off.
Several nutrient items can share one such name, and version 7 took the last of them in the order of the keys, which is an accident of how the keys are written.
It made ten sodium salts into the one nutrient `sodium succinate hexahydrate`, which is right for sodium succinate and wrong for the other nine, sodium benzoate among them.
It made five items of calcium into `calcium citrate`, ascorbate into `sodium ascorbate`, sapropterin dihydrochloride into `sapropterin`, and testosterone and dehydroepiandrosterone into their sulfates.
Version 8 matches a drug to the nutrient that is the same compound, which is the item spelled like it apart from the water it holds.
When there is none it matches the nutrient that is its parent compound, which is the name itself: the free form, the element or the ion, and when there is neither it matches nothing.
Eighteen drug items are matched differently: nine sodium salts that are matched to nothing and stay drugs, three salts of calcium that are matched to the element, and six items that are matched to themselves and not to another compound that shares their base name, which are the element calcium, calcium gluconate, ascorbate, sapropterin dihydrochloride, testosterone and dehydroepiandrosterone.
The tenth sodium salt is sodium succinate, which is the compound that `sodium succinate hexahydrate` names, and it keeps its match.
The two spellings of sodium ascorbate were matched to the nutrient `sodium ascorbate` by version 7 and are matched to it now.
The other 131 matches are as version 7 had them, and no drug is matched that was not.
Nineteen of the 351 nutrient answers of the four older lists were answers for a sodium salt, eighteen for sodium benzoate and one for sodium chloride, and they are drug answers now.
Version 7's published figures carry the old matching, and its known defects now say so.

## 1. What is being tested

The same function that builds a gene page.

`nominate(gene)` returns every lead for a gene, with its method, its grade and the reason for it.
The public tables are built from it and the benchmark scores it, so a figure on a page and a figure in the scorecard describe the same thing.

Two things are switched off when the benchmark calls it.

The published-evidence overlay, so that nothing is handed back the answer it was given.

The gene's own disease group, for the methods that read the answer keys.
Those methods borrow a treatment established for a gene close by (close by a shared reaction, complex or pathway, or by the clinical features recorded for its disease), and without this they would return the answer for the very gene being asked about.

**The order of the kinds of lead is the order that is scored.**
In version 7 the leads were scored in one order and the figure beside each kind was ordered by another rule, so the score measured a list that was not the one on the page.
Here the order is a file, written from the development list alone, named by the freeze record, and read by the scorer and by the table builder alike (section 6).

## 2. What is being tested against

Five lists of what is used for a genetic disease.
Four were opened in earlier versions and one has not been opened by anyone.

| List | How it was used before | What it can show now |
| --- | --- | --- |
| development | used to build the methods | nothing about how they do on anything new |
| block B | used to judge the fixes between versions | nothing about how they do on anything new |
| block C | opened in version 4 | regression, not confirmation |
| block D | opened in version 5 | regression, not confirmation |
| block E | built after the methods were frozen, from sources chosen without looking at an answer | the only place a figure can be called blind |

**No list contains a CDG gene.**
Everything measured here is measured on other genetic diseases.

**The first four lists had been opened before this version was designed.**
Every figure on them is therefore an upper limit, and none of it is blind.
Both of those sentences appear on the public page beside the numbers.

Every row of a scorecard says which lists it rests on: used to build (development), seen before (blocks B, C and D), or first look (block E).
It also says whether a figure on it can be called blind.
That is never so on the first four lists, and it is so on block E only on a track where the list is large enough, as set out below under "How large it must be to be read".
A track where it is not large enough is marked **too few to tell** on every row, with the counts and what the floor needs.
The words are made once, in the report of the score, and copied to every row of the scorecard and of the table of kinds of lead.

The three repairs of version 7 are kept, and made on the label side only.
Every row is read through the same item key the methods use.
A thing that can be eaten belongs to the nutrient track only.
One definition of a disease group is used throughout, and two genes that share a complex are one group.

**Every answer carries how popular it is.**
Popularity is the number of disease groups that use the answer as a known treatment, its own included, counted over every list that has been built when the score is taken.
An answer that only its own disease group uses is **particular** to its disease, and any other is **shared**.
The shared answers are split once more, so there are three tiers: used by **one** group, by **two or three**, and by **four or more**.
Every method is shown by tier, beside the common list, so that a method is judged where the common list cannot reach.

## 3. What is measured

Two questions for every method, and for every kind of lead a method makes (a method and the grade it gave, such as `supply/S2`).
A single score would hide which question it answers.

A kind of lead is the grade the method itself gave.
The register of rules can lower a lead it has something against, and the lowered grade is shown beside the lead, but the lead is counted under the kind the method claimed, because that is what the track record is a record of.
When two methods propose the same lead the page shows one lead and credits the more direct method.
A method is measured on everything it proposed, credited or not, and a kind of lead on the leads credited to it, because that is the lead the reader sees.

**Question one: is it better than guessing?**
The base rate of a kind of lead is the known treatments among every lead it showed for the test genes, the gene's own disease group held out, with nothing dropped.
The chance rate is what picking the same number of catalogue items at random for the same genes would have found, worked out and not simulated.
The lift is the base rate divided by the chance rate.
The label comes from the range of the lift (section 5): the whole range above 1 is **better than guessing**, the whole range below 1 is **worse than guessing**, and a range that includes 1 is **not distinguishable from guessing**.
A kind with fewer than 20 leads, or from fewer than 8 disease groups, is **too few to tell**: it shows its counts and never a rate, a range or a lift.
A method that cannot be tested at all is **cannot be tested** and shows its counts.
The method that raises a sugar donor is in that position: the table it reads was built for the 198 CDG genes and for no others.

**Question two: does it add something the common list lacks?**
Two measures, both answered with a range over disease groups.

The slot swap.
For each test gene, the common list's first ten is compared with the common list's first seven plus the method's first three leads that the seven do not already hold.
If the method has fewer than three, the remaining slots keep the common list's own items, so a method that says little can never take a place from the common list for nothing.
The gain is counted in genes: those that have a known treatment in the swapped ten and not in the common ten, less those that have it the other way round.

The answers particular to one disease.
Of the test genes that have a particular answer, how many have one in the method's first ten.
The common list scores zero on this by construction.

**Neither question is a gate.**
A method that answers neither well is still shown, with its figures, and so is every other.
The label sets which section of a page a kind of lead sits in, and the tag it carries.
It never removes a lead and it never removes a method.

**What is printed beside every comparison.**
The smallest gap that these data could have detected, with 80% power at the 5% level, worked out from how much the gap moves when disease groups are resampled.
A result of "no clear difference" from a comparison that could not have seen a gap of the size that matters says nothing about the method, and the page says so.
A sign-flip p value over disease groups is printed for the slot swap, as context.
It decides nothing.

The four measures of version 7 are kept and computed as before.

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

## 4. What it is compared with

**Picking at random**, worked out rather than simulated, from the size of the catalogue and the number of answers for each gene.

**The common list**: the items used by the most other disease groups, with the gene's own group left out.
It knows nothing about the disease in front of it and it is strong.
It is the context for question two, and it is not a bar that a method has to clear.

The version 7 comparison (all methods together against the common list, the share of genes with a known treatment in the first ten, decided by a sign-flip test over groups) is still computed and printed, as context, and it is called what it is.

## 5. How a result is given a range

Resampling whole disease groups with replacement, 10,000 draws, seed 20261208.
Two genes causing one disorder are not two independent facts, so a range taken over genes would be too narrow.
The range is the 2.5th and 97.5th of the draws, taken as order statistics, so that it never depends on how a library interpolates.

The pooled rate is printed with its range, and the mean taken within each disease group first and then across groups is printed beside it, so that a disorder with many genes does not count more than one with few.

Where no lead of a kind was right, resampling cannot move, so the top of the range is set to the rule of three: 3 divided by the number of leads, and for the lift 3 divided by the number of hits chance would have found.

## 6. How a lead is ordered, and what the number beside it means

**The order of the kinds of lead is fixed from the development list alone.**
A kind is **main** when, on the development list, its range of the lift is wholly above 1.
Every other kind is **exploratory**: the range includes chance or is below it, there are too few leads to say, or its method cannot be tested.
On each track the main kinds come first, the one with the highest low end of its base rate range first, and the exploratory kinds follow in the order of how direct their reasoning is.
A kind that the file does not name, because its method did not exist when the file was written, is exploratory and goes last.

The order is written to `outputs/benchmark/kinds_order.json` before the freeze, and the freeze record names it, with the measurement of the development list it was made from.
The scorer and the pages read that one file.

Until that file exists the scorer can read the development list and no other, so that no method can be tuned on a list that is meant to confirm it.
A test asserts it.

## 7. The unopened list

**Why it exists.**
Every list of known treatments that exists was made by looking for what had been tried in the diseases people had already studied.
The methods were built, tuned and judged on those lists, so none of the lists can say whether a method finds anything it was not shown.
Block E is built after the freeze, from sources that were chosen and recorded before it, by the rules below, for genes that no earlier list and no catalogue of CDG genes names.
Nothing that was frozen could have been chosen knowing what is in it.

**What it is made of.**
Two sources record, for a drug, the diseases it is approved for.
DrugCentral is what its curators read from drug labels (database dump of 2026-09-25, database version 56, made 2026-09-02).
MeDIC is what a model extracted from the labels of four regulators (release 2.0.0 of 2026-11-01).
Two resources say which gene causes which disease: Orphanet (Orphadata products 1, 6 and 3_150, made 2026-06-23) and MONDO (the release of 2026-12-01).
One resource names the genes: HGNC (the monthly archive of 2026-12-01).
The tables the builder reads were copied into `inputs/block_e_sources/`, they are held to the manifest of the inputs, and the freeze names that manifest.
A disease is joined to its genes by the identifiers that the sources and the two resources give it, and never by its name.
A drug is joined to an entry of the catalogues by an identifier that the two share (ChEMBL, PubChem, ChEBI or InChIKey), and never by its name.
An entry that borrows the ChEMBL identifier of another structure is not reached by that identifier.

**The rules.**
Each rule is a constant of `rp8/benchmark/block_e.py`, and a test holds this section to those constants.

1. A treatment is, in DrugCentral, a row that says `indication` of a drug with an approval of the FDA, the EMA or the PMDA.
   In MeDIC it is an edge that says `treats` of a disease coded in MONDO or UMLS, with the reliability of the pair HIGH and no flag on the assertion.
   These are fields that the sources already have, and they are used as the sources give them.
2. A drug that treats a symptom and not a disease is not a treatment.
   It is a drug with an ATC class among N01, N02, N03, N04, N05, N06, M01, M03, R05, R06, A02, A03, A04, A06 and A07.
   Those are the classes of anaesthetics, analgesics, antiepileptics, drugs for Parkinson's disease, psycholeptics, psychoanaleptics, anti-inflammatory and antirheumatic drugs, muscle relaxants, cough and cold drugs, antihistamines, and drugs for acid-related disorders, for functional gut disorders, for nausea, for constipation and for diarrhoea.
   A salt has the classes of the structure it is a salt of, and a structure does not have the classes of its salts, because an ion is the parent of salts that are used for different things.
   MeDIC has no classes of its own, so a drug of MeDIC is held to the classes of DrugCentral: it treats a symptom when it shares a ChEMBL, a PubChem or a ChEBI identifier with a structure that does.
   A drug that DrugCentral has no class for is kept, because nothing says that it treats a symptom.
3. A disease record is the concept of DrugCentral, or the disease of MeDIC, with the treatments recorded for it.
   It is joined to its causal genes by Orphanet and by MONDO.
   From Orphanet, the associations that say "Disease-causing germline mutation(s) in", with or without "(loss of function)" or "(gain of function)", through the identifiers that Orphanet and MONDO map to each other exactly.
   From MONDO, the genes of the relation `has_material_basis_in_germline_mutation_in`.
   MONDO's own cross-references to UMLS, SNOMED CT and Orphanet are read only where MONDO says that they are the same concept, and not where it says that they are broader, narrower or related.
   An association of any other kind, such as a candidate gene, a susceptibility factor, a modifier or a somatic mutation, does not make a gene causal.
4. A disease with more than five causal genes is left out, whatever those genes are, counted before anything else is taken away.
   A disease with fifty causal genes is a family of diseases, and a treatment recorded for the family says nothing about any one gene.
5. A gene is left out when a catalogue of CDG genes or an earlier answer list names it, when it sits in a complex with a gene that they name, or when it is in the same disease group as one of them in an older list.
   Genes are matched by their HGNC identifier, so a gene that was renamed is still the gene.
   A symbol that HGNC does not know cannot be matched by identifier, and the report lists every such symbol.
6. A disease record is left out when it holds any gene that is left out, because the same disease is already in a list and what is recorded for it is not independent of that list.
   A disease record that holds a gene that neither HGNC nor Orphanet names is left out too, because that gene cannot be checked against the lists.
7. A drug is an entry of the catalogues when it shares an exact identifier with it.
   A drug that no entry shares one with is counted and left out, because a method could not have proposed it.
   A drug that entries of two different items share one with is an answer for each of them.
   Each entry is read through the one item key that the methods use, so an answer names the same item that a method names.
8. A disease group is a set of genes that share a disease record or a complex.
   Its name is `block_e:` and the first of its symbols, so that the same genes are always the same group.
   Every answer carries the label `positive_strict`.

**How large it must be to be read.**
The list is read on each track separately.
A track needs at least 30 genes in at least 20 disease groups to be read as blind, and a track with fewer is **too few to tell**.
Its counts are shown, and nothing about it is called blind.
The plan of this release proposed 60 genes in 40 disease groups, before anything was counted.
The rehearsal then showed 34 genes in 25 disease groups on the drug track and 15 genes in 11 on the nutrient track, so that neither track would have reached it.
The rehearsal was run again after the matching of drug items to nutrient items was corrected (section 0), and the sizes are the same.
The owner then set the floor at 30 genes in 20 disease groups, on 8 December 2026.
That is a choice made after the size was known and before any method was scored, and it is said here.
On the sizes of the rehearsal the drug track clears the floor and the nutrient track does not, so that if the list comes out the same size nothing on the nutrient track is called blind, and its counts are shown.
A test holds the floor to the constant that the scorer uses.

**What was done before the freeze.**
The builder was written against small made-up tables whose lists were worked out by hand.
It was then rehearsed on a throwaway copy of the real tables, to find out whether it runs on them and how large the list is.
Only counts were read: the rows left at each step, and the genes, the disease groups and the answers of each track.
One printout of the last rehearsal went further, and that is said here: it listed how many answers came from each record of a source, which names the drug by its number in DrugCentral and the disease by its number in MeDIC.
No such number was looked up, no name of a gene, a drug or a disease was shown, and nothing in a rule or a method was chosen because of it.
No pair of a gene and a drug was printed, opened or read, by a person or by an agent.
The rules above were written while the counts were being read.
That is a limit, and it is said here: the sizes were known when the rules were fixed, and the answers were not.

**When it is built, and what it writes.**
`rp8/benchmark/block_e.py` builds it once, after the freeze.
It refuses before the freeze record exists, when anything that the record names has changed, when what the package reads is not what the manifest records, when the list exists already, and from inside a test.
It writes the answers, in the shape of the other lists, and a report named `block_e_report.json`.
The report holds the count at every step, how many genes were left out and why, how large the list is on each track against the floor, and the hash of every source.
It prints no pair of a gene and a drug.
The scorer is the first thing that reads the answers.

## 8. What is frozen, and when

`rp8/benchmark/freeze.py` writes the hash of this document, the release, the record of what the package reads, the libraries it runs on, every module of the package that exists at that time (which holds the methods, the register, the arithmetic of the standard and the builder of the unopened list), what the methods proposed, what was nominated, and the order of the kinds of lead with the development measurement it was made from.
From then on the writers refuse to write different bytes to any file the record names, so running a stage again is a check and not a chance to change the answer.
The scorer asks the freeze record before it takes a score, and refuses if anything the record names has changed.

The code that only shows what was scored (the report card, the tables, the pages and the documents) is written after the score and cannot change it, so it is not in the record.
That is a limit and it is said here.

The record carries when the freeze was taken, which commit the tree was at, which Python it ran on, and that nothing in the package was uncommitted, because the freeze refuses to be taken otherwise.

The order of events is fixed.

1. The methods are built against the development list, and the order of the kinds of lead is written from it.
2. This document and everything above are committed, and the freeze is taken.
3. The unopened list is built, from rules the freeze has already fixed.
4. The score is taken, once.

A marker records when, and a second run is refused.
The freeze, the building of the unopened list and the score each refuse to run from inside a test, so no test can take one by accident.

## 9. The published records of CDG

For each CDG gene that has a published benefit or rescue record, each method card says whether the method lists that item in its first ten, with the overlay off and the gene's own group held out.
It is shown as counts.
**It is not blind.**
Some rules of the register were written after reading those records, and each of those rules says so.

## 10. What a learned model, or a shared source, can leak

Each method declares what it was learned on and which resources its inputs come from, and each answer list declares where its answers come from.
Where the two overlap, the row of that method in the scorecard carries a flag that says **possible leakage**, and the card prints it.

The graph model that earlier versions tried (TxGNN) is not restored: its predictions cannot be had without the training environment, its held-out score in the earlier test was below chance, and it found none of the twelve curated CDG treatments in its top 500.
A method that reads a score learned on drug approvals is shown on the old lists and on the new one side by side, and the figure on the old lists is labelled possible leakage.

## 11. Amendments

Before the freeze, this document is changed by a commit, and the commit says what changed and why.
After the freeze it is not changed.
A mistake found afterwards is written in `KNOWN_DEFECTS.md` and in the documents that carry the numbers, as version 7's was, and a rule is changed only by a new release.

## 12. What this cannot tell anyone

It cannot say anything about CDG.
No CDG gene is in any answer key.
What it can say is how often each kind of reasoning matched a known treatment in other genetic diseases, with the answers for the disease being asked about held out.

It cannot say that the old lists show anything about new diseases.
Every figure on them is an upper limit.

It cannot say that a lead that is not in an answer key is wrong.
The keys are lists of what somebody has written down.

It cannot remove the bias of the keys.
The tiers and the unopened list bound it, and nothing here can show that a method finds treatments a key has no way of recording.

It cannot speak for the method that raises a sugar donor, or for any rule written by hand after seeing a known answer.
Each such rule of the register says so.
