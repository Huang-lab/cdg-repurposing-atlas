#!/usr/bin/env python3
"""The names of the resources this package draws on, in one place.

A method that says where its inputs come from, and an answer list that says where its answers came from, have to say it in the same words, or nobody can tell when they are the same place.
That is the whole job of this module, and it matters because of what it is used for: a method whose inputs and an answer list both draw on one resource has, in some form, seen the answer,
so a good score on that list proves less than it seems to, and the benchmark prints a flag beside it (`benchmark/ancestry.py`).

Two vocabularies live here. `IN_THE_INPUTS` names the resources that were copied into `inputs/`, with the name the manifest of the inputs gives each one, and a test holds the two together.
The rest name where the answers of a list came from, which the lists record row by row in a free-text `source` column; `of_source` reads that column and no more.
The list built after the freeze records its sources by name instead, and says what each of them draws on (`DRAWS_ON`), because a method can share a resource with a source without ever naming it.
"""
from __future__ import annotations

# The resources of the inputs, by the name this package uses for them and the name the manifest of the inputs records. A test holds the two together.
CHEMBL = "ChEMBL"
REACTOME = "Reactome"
STRING = "STRING"
OMNIPATH = "OmniPath"
HUMAN_GEM = "Human-GEM"
HGNC = "HGNC"
COMPLEX_PORTAL = "Complex Portal"
UNIPROT = "UniProt"
LINCS = "Enrichr and LINCS L1000"
PUBCHEM = "PubChem"
ALLIANCE = "Alliance of Genome Resources"
MATRIX = "Every Cure MATRIX"
MONARCH = "Monarch"
HPO = "Human Phenotype Ontology"

IN_THE_INPUTS = {
    CHEMBL: "ChEMBL",
    REACTOME: "Reactome",
    STRING: "STRING",
    OMNIPATH: "OmniPath, directed human interactions",
    HUMAN_GEM: "Human-GEM, with the CDG patch of version 3",
    HGNC: "HGNC complete set",
    COMPLEX_PORTAL: "Complex Portal, human complexes",
    UNIPROT: "UniProt, reviewed human proteins",
    LINCS: "Enrichr, LINCS L1000 consensus signatures and GEO drug perturbations",
    PUBCHEM: "PubChem, 2D structure keys",
    ALLIANCE: "Alliance of Genome Resources, genetic interactions and orthology",
    MATRIX: "Every Cure MATRIX scores, drug list and disease list",
    MONARCH: "Monarch Initiative knowledge graph, causal gene-disease associations",
    HPO: "Human Phenotype Ontology, genes to phenotype annotations and the ontology",
}

# Where the entries of the two candidate catalogues came from. These are not inputs of any one method, because every method chooses its leads from the same two catalogues,
# so they are said once beside the catalogue (`benchmark/ancestry.py`) and not beside each method. The catalogues record the source of each entry in a `sources` column.
REPURPOSING_HUB = "the Drug Repurposing Hub"
CHEBI = "ChEBI"
FEW_ADDED_ONE_BY_ONE = "a few entries added one at a time in an earlier version"
CATALOGUE_SOURCE_STARTS = (
    ("chembl", CHEMBL),
    ("RepurposingHub", REPURPOSING_HUB),
    ("ChEBI", CHEBI),
    ("HumanGEM", HUMAN_GEM),
)

# A table that an earlier version of this work wrote down by hand. No answer list was built from it, so it can never be what an answer list and a method have in common.
CURATED_DONOR_TABLE = "a table of sugar donors written by hand in an earlier version"

# Where the answers of a list came from.
GENEREVIEWS = "GeneReviews"
TREATABLE_ID = "Treatable-ID 2021"
FDA = "FDA labels and approvals"
EMA = "EMA assessment reports"
CPIC = "CPIC guidelines"
DDIEM = "DDIEM"
PAPERS = "other published papers"
UNKNOWN = "a source that is not recognised"

# What a model that someone else trained says it was trained on, in the names the answers of a list use for their sources: a model trained on indications that regulatory authorities approved shares a resource
# with every list of regulatory approvals, which is what `benchmark/ancestry.py` counts. A method that reads such a model names these among its inputs.
REGULATORY_INDICATIONS = (FDA, EMA)

# The two sources the list that no earlier version opened is made of (`benchmark/block_e.py`). Each records, for a drug, the diseases it is approved for. The list names the source of an answer by these names,
# and an answer that both support by both, in the order of `ANSWER_SOURCES` and joined by `JOINED`, so that the list can say which source an answer came from and the flags still find what each source draws on.
DRUGCENTRAL = "DrugCentral"
MEDIC = "MeDIC"
ANSWER_SOURCES = (DRUGCENTRAL, MEDIC)
JOINED = " + "

# What each of them draws on, in the names that the methods use for their inputs. A method does not have to name DrugCentral or MeDIC to share a resource with the list: the indications of DrugCentral count only
# where the drug has an approval of the FDA, the EMA or the PMDA, and MeDIC was extracted from the labels of the FDA, the EMA, the PMDA and the CDSCO, with the drug and disease lists of Every Cure as an input.
# The Monarch knowledge graph republishes the edges of MeDIC, but what a method of this package reads of Monarch is the table of which gene causes which disease, which is not that.
DRAWS_ON = {
    DRUGCENTRAL: (FDA, EMA),
    MEDIC: (FDA, EMA, MATRIX),
}

# The lists that a method may read, as resources in their own right: a method that reads the answers of a list shares everything with it.
THE_DEVELOPMENT_LIST = "the development list"
BLOCK_B = "block B"

# How a free-text source begins, in the order it is looked for. The Treatable-ID paper is named by its PubMed number before papers in general are.
SOURCE_STARTS = (
    ("GeneReviews", GENEREVIEWS),
    ("PMID:33845862", TREATABLE_ID),
    ("PMID", PAPERS),
    ("doi", PAPERS),
    ("ChEMBL", CHEMBL),
    ("FDA", FDA),
    ("EMA", EMA),
    ("CPIC", CPIC),
    ("DDIEM", DDIEM),
)


def of_catalogue_source(token: str) -> str:
    """Which resource a catalogue entry came from, read from one token of the `sources` column it recorded. An entry that names none of them was added one at a time, and says so."""
    text = (token or "").strip().lower()
    for start, name in CATALOGUE_SOURCE_STARTS:
        if text.startswith(start.lower()):
            return name
    return FEW_ADDED_ONE_BY_ONE


def of_source(source: str) -> str:
    """Which resource an answer came from, read from the `source` the list recorded for it. Anything not recognised is said to be not recognised, and never guessed."""
    text = (source or "").strip()
    for start, name in SOURCE_STARTS:
        if text.startswith(start):
            return name
    return UNKNOWN


def joined(sources: set[str] | frozenset[str]) -> str:
    """The name for an answer that these of the two sources of the new list support: always in the same order, and nothing where none does."""
    return JOINED.join(name for name in ANSWER_SOURCES if name in sources)


def parts_of(resource: str) -> tuple[str, ...]:
    """The resources a recorded name stands for: itself, or each of the sources an answer was taken from when it was taken from both."""
    return tuple(resource.split(JOINED))
