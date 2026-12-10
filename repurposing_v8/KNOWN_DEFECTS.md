# What is limited or wrong with version 8

For non-commercial research use only.
Every row this package produces is a hypothesis for laboratory evaluation and never a clinical recommendation.

This file says what limits every figure of this release, and is where a defect found later is recorded.
`PROTOCOL.md` section 11 says why: after the freeze the protocol is not changed, and a mistake found afterwards is written here and in the documents that carry the numbers.
The figures themselves are in `RESULTS.md`, which is made from the facts, so none is repeated here.

## Defects

No defect of the result is known as this is written.
A defect found later is added below, with the day it was found, what it affects, and what to read instead.
The score is not taken again: it was taken once, and the stages that froze, built and scored refuse a second time.

Four defects of the publication, and none of the result, are known.

**The old address of the table of approved medicines gives a page and not a table.**
Found on 9 December 2026, while the pages were being checked.
In version 7 that table was one file, `tables/approved_drug_leads.csv`.
Here it is in two parts, because one file would be larger than a file kept in the repository may be.
The old address is redirected to the start page, where both parts are linked, so that a link somebody kept leads to a page that says what changed.
A script that follows the redirect ends on that page with a success status, and a script that does not check what it was given may read the page as if it were the table.
Read the two parts instead: `TABLES.md` names them and says what each column is.
Three tables kept their names and have other columns here: the gene summary, the report card of the methods and the nutrient leads.
The lead tables no longer have the two columns that gave the rate of version 7, because that rate was counted in a way that favoured the leads that were right, as `repurposing_v7/KNOWN_DEFECTS.md` says.
A script that asks for those columns by name stops on the missing ones.

**`release.json` is out of date, and nothing that is shown depends on it.**
Its status still says "in preparation", and its date is the day the package this one began from was made.
The file is named by the freeze, so it cannot be changed afterwards without scoring again.
`python3 -I repurposing_v8/run.py status` prints the status as the heading of its list.
No page and no table shows either: the dates on the pages are those of the freeze and of the score, which are read from the records that say so.

**Some possible links of the knowledge graph read the wrong way round, and two go nowhere.**
Found on 10 December 2026, in the review of the trails.
The short links shown beside the leads of MATRIX come from the Every Cure knowledge graph, which was read once by `scripts/fetch_v8_trail.py` and is not in the repository.
Of the 3,120 links kept for a protein that sits between the drug and a gene, 1,036 record the gene as regulating the protein, and not the protein as regulating the gene.
The heading of that kind of link says that the protein is linked to the gene by binding or by regulation in whichever direction the graph writes it, and each arrow is drawn the way the graph writes it.
Fifteen of the 502 links that go through a clinical feature record the feature as having the disease, which is the opposite order to the one the others use.
Two links have the same protein as the one in the middle and the one at the end (COG4 and GLS), so the step reads as the protein binding itself.
Each link is a possible connection and never the reasoning of the model, and none of them is a figure of the result.
The table was not made again, because that needs the whole graph (2.8 GB); when it is, the two kinds of fault above should be left out as it is derived.

**A trail says where a sentence comes from, and not that the sentence is true.**
A step that says a treatment "is established for" another gene follows the sentence of the lead, which uses the word for a published record of a benefit in patients or of a rescue in a laboratory model.
The note beside the step says which of the two it is, and a rescue in a laboratory model is weaker than a benefit in patients.
A few of those records have no source that could be opened, and the page says so on the step; the step is then a record with no address, and not the method's own step.
The steps that are the method's own are marked as such, and no source holds them.

## What limits every figure

**Nothing measured here is about CDG.**
No list of answers holds a gene behind one of these disorders.
Every figure says how often a kind of reasoning matched a known treatment in other genetic diseases, with the disease being asked about held out.
It does not say that a lead for a CDG gene will work.

**Only the first look can be blind, and on nutrients it is too small to be.**
The first look is the list of answers built after the methods were frozen, from sources that no earlier version used.
A track needs the number of genes and of disease groups that `PROTOCOL.md` section 7 sets before anything on it is called blind, and the first look on nutrients and supplements holds fewer.
Its counts are shown and nothing about it is called blind.
Every figure counted on any other list is an upper limit, because the methods were written while looking at one of those lists and the rest were opened in earlier versions.

**The size of the first look was set after its size was known.**
The plan proposed a larger floor, and a rehearsal on a throwaway copy of the real tables showed that neither track would reach it.
The owner then set the floor that is used, before any method was scored.
That was a choice made after the size was known, and `PROTOCOL.md` says so.

**One printout of a rehearsal went further than counts.**
It listed how many answers came from each record of a source.
No such number was looked up, no name of a gene, a drug or a disease was shown, and nothing in a rule or a method was chosen because of it.
`PROTOCOL.md` section 7 says exactly what was printed.
The rules of the first look were written while its counts were being read, so the sizes were known when the rules were fixed, and the answers were not.

**A list of answers holds only what somebody wrote down.**
A lead that is not on it is not known to be wrong, so every share of leads that turned out right is a lower bound of what the leads are worth, and an upper limit of what a method found without having been shaped to the list.

**The answers record what has been tried before.**
Most known treatments are used by more than one disease, so a list that simply knows which treatments are common does well, and a method that finds something new has fewer chances to be counted right.
The standard answers this with two questions and a split by how many disease groups use an answer, and the first look bounds it.
Nothing here can show that a method finds treatments that no list has a way of recording.

**The standard was written after the result of version 7 was known.**
It was registered, and every method and rule was frozen, before anything in this release was scored.
Neither question is a gate: a method that answers neither well is still shown, with what it did.
The comparison that version 7 registered is kept as context and is called what it is.

**A test that could not have seen a gap says nothing about the method.**
The smallest gap a comparison could have detected is printed beside it.
A result of no clear difference, from a test that could not have seen the gap that matters, neither shows a gain nor rules one out.

**Some methods read what some of the answers also come from.**
A method that reads a score learned on drug approvals, or that copies treatments from the genes nearest the one asked about, may have been given some of what it finds.
Each such overlap is flagged on the card of the method and on the report, with the counts, and the figure of that method on the old lists is labelled as a possible leak.

**Some methods have nothing to say about the CDG genes.**
A method that made no lead for any of the genes behind these disorders is shown with what it scored on other diseases, and that says nothing about CDG.
A figure that rests on few disease groups is shown with how few.

**The published records of the CDG genes are not a blind test.**
Some of the rules were written after those records were read, so a method's match with them is counted and shown, and is not evidence.
A method is not credited for what a rule produced that was written after somebody had seen the known treatment, and each such rule says so in the register.

**The lists were not read by a specialist.**
The catalogue of genes was assembled and reconciled by this project, and nobody outside it has reviewed it.
The lists of answers were built from published sources, and no clinician and no glycosylation biochemist has read them.
The older ones are mostly classic treatable inborn errors of metabolism, so they say more about those than about other diseases.
The first look is the opposite: most of its diseases are not classed as inborn errors of metabolism, so even a blind figure on it is about diseases unlike CDG in kind.
How far any of these figures carries over to CDG is a judgement and not a measurement.
Nothing was tested at a bench by this project.

**Some of what is read cannot be made again here.**
`INPUTS.md` lists the files that an earlier version computed from other resources: this package reads them and cannot rebuild or extend them.

**One earlier method was not brought back.**
The graph model of the first program could not be had with a stated origin, and `README.md` says why.
A method without a base rate has no place in a release whose point is that every method has one.
