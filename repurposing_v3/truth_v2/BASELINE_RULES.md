# Adjacency baseline rules (Stage C)

Written on 19 Nov 2026.
No truth label, truth file or method output was used to build the baseline.

## Output

`shared/library_v2/baseline_adjacency.csv.gz` with columns `gene, intervention_id, score`.
Only pairs with score 1 are listed; every other pair in the universe and libraries is 0.

## Rule

A (gene, intervention) pair scores 1 when at least one of these holds:

1. Human-GEM v2.1.1: the gene is in the gene-protein rule of a reaction (any gene of an "or" or "and" rule, `fbc:geneProductAssociation`), and the intervention is a substrate or product of that reaction.
   Species are collapsed over compartments through `metabolites.tsv` (`metChEBIID`), so the compartment does not matter.
2. UniProt (reviewed human entries, `rest.uniprot.org` stream of `cc_cofactor` and `cc_catalytic_activity`): the intervention is a listed cofactor of the gene's protein, or a ChEBI participant of one of its catalytic-activity reactions.

Mapping of a metabolite to a library item:

- ChEBI id to an L_nutr item when the ChEBI id is any merged member of that item (`truth_v2/build/L_nutr_members.csv`); secondary ChEBI ids are resolved to their primary id.
- Otherwise ChEBI id to its standard InChIKey (ChEBI `structures.tsv`), matched to an L_drug item on the first 25 characters.
- Genes are mapped from Ensembl ids (Human-GEM) or UniProt accessions (UniProt) to the universe symbols; the UniProt primary gene name is the fallback.

## Known properties and limits

- Currency metabolites are not removed (H+, water, ATP, NADPH and similar get many genes), as the rule asks for any substrate, product or cofactor.
- UniProt "transported substance" is not a structured field in the UniProt REST output, so transporters are covered only through their Human-GEM transport reactions and any catalytic-activity annotation.
- Phosphorylated or activated intermediates (for example mannose 6-phosphate) are usually not in L_nutr, so many glycosylation enzymes have few or no adjacent items.

## Command

`python3 -I truth_v2/scripts/build_adjacency.py <repurposing root> <out.csv.gz>`
