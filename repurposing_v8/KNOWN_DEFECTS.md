# What is limited or wrong with version 8

For non-commercial research use only.
Every row this package produces is a hypothesis for laboratory evaluation and never a clinical recommendation.

This file says what limits every figure of this release, and is where a defect found later is recorded.
`PROTOCOL.md` section 11 says why: after the freeze the protocol is not changed, and a mistake found afterwards is written here and in the documents that carry the numbers.
The figures themselves are in `RESULTS.md`, which is made from the facts, so none is repeated here.

## Defects

Defects of the result were found after the score, in a review, and they are listed under "Found after the score" below.
A defect found later is added, with the day it was found, what it affects, and what to read instead.
The score is not taken again: it was taken once, and the stages that froze, built and scored refuse a second time.

Four defects of the publication were known before that review, and they come first.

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

## Found after the score (17 December 2026)

A review of the scored benchmark, filed on 16 December 2026, was checked again on 17 December.
Every claim was counted again from the published tables, from the frozen code and, for the first look, from the dump of DrugCentral that its sources were made from.
Each item below says what was found, what it touches and what to read instead.
The counts are in the journey of the whole work, the file JOURNEY.md at the top of the repository, and a test recounts from the published tables each one that can be recounted from them (`tests/test_v8_review_after_the_score.py`).
The counts that need a list built again or a computation that the package does not make were made in a scratch copy outside the repository, and the journey says which they are and how they were made.
Some claims of the review did not hold when they were counted, and the journey says which.
Nothing below was put right in what was scored, because it was scored once.
Where something outside the frozen files could be mended, it was, and the item says so.

**The links from a salt to its parent medicine were wrong in the sources of the first look.**
The table of DrugCentral that the first look reads, `drugcentral_drugs.csv.gz` in the folder of the sources of the first look, says for each structure which structures it is a form of: a salt, an ester or a hydrate of a parent.
The script that wrote it read the number of a parent molecule as the number of a structure, and the two numberings are unrelated: the dump says that the number is a row of its table `parentmol`.
So a salt was given a parent that had only a number in common with it, and tetrabenazine, for one, was made a form of anileridine.
The builder of the list uses those links twice: a drug that is a salt of one with a symptomatic class is left out, and the identifiers of the parent are used to find the drug in the catalogues.
About one answer in ten that the first look lists should not be there, because the right links do not give it, and about one in fifteen of the answers that the right links give is missing, among them every answer of two genes, so that those two genes are not on the list.
Counted again in a scratch copy with the links put right, the figure of every method together on the first look hardly moves, and the label of two kinds of lead moves by one step.
The list was not built again and was not scored again, and the table keeps the first reading, because what was scored has to stay what it was.
The script is mended: it now finds a parent through `parentmol`, by the InChIKey that the molecule and the structure share, and it stops if the dump breaks its own foreign key.
A new release that builds the list again gets the right links.
The committed table is not what the mended script would write, and the check of the script says so beside that table.
The script also refuses to write any of its tables in a package that has been scored, because the freeze pins every one of them and a changed input is a release of its own.

**About a third of the known medicines of the first look are ones that the register never offers.**
The register removes chemotherapy, and a few other kinds of medicine, for every gene, and the first look holds known treatments of cancers, so about a third of its answers on medicines, nearly all of them chemotherapy, cannot be found by any method.
The older lists hold almost none of them, and for five genes of the first look none of the known medicines can be reached.
The figure for chance is worked out over the whole catalogue and counts these answers as if a method could find them.
Counted over what can be offered, the figure of the first look on medicines would be somewhat higher, and counted over the drug track alone, with no rule applied, a little lower, so what is printed lies between the two.
The catalogue that chance is counted over also holds items that the register moves to the nutrient track, which can never be offered as medicines.
The nutrients of the first look are not touched by this, because none of their answers is on an item that the register removes whatever the gene.
The limits of the report carry this sentence.

**Genes whose proteins work together were sometimes put in different disease groups.**
`PROTOCOL.md` section 2 puts the genes of one small complex in one group, so that the gene asked about is held out together with its partners.
The code that merges the groups, `known.group_of_gene`, merges the genes of a complex only when none of them is in a group already, so a complex that touches a gene placed elsewhere stays split.
A method that borrows from the genes next to the gene asked about could then borrow from a partner that was not held out.
Of the scored hits, a few on the lists seen before rest on it, none on the list the methods were built on and none on the first look, so a figure on those older lists is a little higher than it should be, and every figure on them was an upper limit already.
The grouping is frozen and is not changed.

**Two genes are in two lists under two symbols.**
One gene is named GBA1 in one list and GBA in another, and one is named PTS in one list and PTPS in another, and each list gives it a group of its own.
A method that reads the answers of the earlier list could therefore read the answers of the gene it is asked about, under its other symbol.
Only these two genes are affected, and the lists are frozen.

**The register removes the leads of two real medicines as if they borrowed another medicine's record.**
The rule `artefact.borrowed_record` fires for an item when any one of its catalogue rows is known only by its skeleton and carries another approved drug's identifier.
For ketorolac and pindolol one row is a single mirror-image form that carries the identifier of the whole drug, and the other rows are the drug's own records, so every lead of either was removed, and no gene was offered them.
The rule and the catalogue are frozen.

**The method that raises a gene in cells cannot match about a fifth of the rows of its own signatures.**
The transcription method names a drug in its signatures by a key, and finds the item of the catalogue only where the key is a bare ChEMBL identifier.
A key with a suffix that tells apart forms that share an identifier, or an entry number of the catalogue, is not found, and its rows are dropped without a word.
For ninety of those keys a lookup by the key of the item would have found it.
And some identifiers are held by more than one item, of which the lookup keeps the last.
So the method has fewer leads than its source allows, and its figures say what it found with the part that it could read.
The method is frozen.

**Four molecules are on both tracks under two names.**
Sodium oxybate and 4-hydroxybutyrate, mesna and coenzyme M, estropipate and estrone 3-sulfate, and L-arabinose are each one molecule that stands in the catalogue once as a medicine and once as a nutrient.
The register moves a medicine to the nutrient track when it is spelled like a nutrient, and these names differ, so for four genes the ranked table lists sodium oxybate and 4-hydroxybutyrate side by side as two leads, and none of the four is one of the genes of the pages.
No list of answers names any of the four molecules, so none of the leads on them that were scored is a hit, and for one gene the same molecule was scored on both tracks.

**Two rules of the register have never been applied.**
`RULES.md` says so beside each.
The rule about lowering a supply for a gene that builds something rather than breaks it down is never told which genes those are.
The note that a medicine is also a nutrient is never reached, because such an item is moved to the nutrient track before the register looks at it.
Neither changed a lead, and a test holds each statement to the code.

**The register does not know every compound that a disease piles up.**
For ALDH5A1, the ranked table holds sodium oxybate and 4-hydroxybutyrate as leads, one on each track, and 4-hydroxybutyrate is the compound that this deficiency is known to pile up, so giving it would deepen the pile.
The register has a rule for a lead that deepens a block, and its list of genes does not hold this one.
No rule of the register and no list of harmful medicines in the package names this compound for this gene, so this comes from the known biochemistry of the disease, and a biochemist should confirm it.
ALDH5A1 is not one of the genes of the pages and none of its leads was scored, so no page, no published table and no figure of the result holds these two leads, and no caution was written beside them for that reason.
A test holds that, and a release that publishes the gene is to write the caution before it does.
The gap was found in a gene outside the pages, and nobody has looked for the same gap among the leads of the genes on them.
It is not corrected in the register, and like every lead it is a hypothesis for a bench and never a recommendation.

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
The check is arithmetic on the names of the resources that the package records, so it sees only the overlaps that are written down, and "none found" means that this check found nothing, not that nothing overlaps.
The matching model is the case to bear in mind on the lists seen before: it learned from a graph that holds approved treatments, and answers taken from reviews of a disease may repeat them.

**The public table of the matching model leaves out the pairs it was trained on.**
Where a gene causes more than one disease of that table, the list of one disease may be cut short while the list of a related disease is whole, so a drug that the model was trained on for one can still be proposed from the other.
The hits of the method on the first look are somewhat more often of that kind than its leads are, which is not enough to show a leak.
The method stays flagged, and its figure stays an upper limit.

**Some methods have nothing to say about the CDG genes.**
A method that made no lead for any of the genes behind these disorders is shown with what it scored on other diseases, and that says nothing about CDG.
A figure that rests on few disease groups is shown with how few.

**Most of the hits of the first look come from leads that only three methods proposed.**
The figure for every method together is a pooled figure, and the three methods that carry it are the matching model, which may have been given some of its answers, and the two that make no lead for any CDG gene.
The leads that any of the other ten methods proposed, taken together, cannot be told apart from guessing on the first look.
The card of each method gives its own figure, and the cards are the place to read a method that speaks for the CDG genes.

**A range that rests on hits in a few disease groups can be too narrow.**
Every range comes from drawing the disease groups again, and with hits in only a few groups the draws cannot show how much the result depends on those groups, so the true range is wider than the one printed.
The figure of the method that acts on the gene's own protein rests on hits in three groups of eight and is the one to read with most care.
In a simulation of data shaped like that method's, a range printed as covering the truth ninety-five times in a hundred covered it between about three times in four and about seven times in eight, depending on the size of the true effect, and for an effect of modest size its lower end very often fell to zero.
No allowance was made for the number of figures that were looked at, a multiplicity that the protocol does not address.
A strict allowance for it, tried on a scratch copy, leaves the figure of every method together on the first look above chance, and takes the single methods that carry it, the matching model and the method that acts on the gene's own protein, back to chance on medicines.
The p-values printed beside some comparisons decide nothing, and a range and a p-value can disagree, because the range pools the genes and the p-value counts each disease group once.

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
