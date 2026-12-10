#!/usr/bin/env python3
"""Where each step of a trail comes from, in plain words, and the address of the record where the source has a page for it.

A trail (`trail.py`) is the list of records that lead from a gene to the thing a method proposes for it. Every step that is a record names its source, the identifier the source gives the record,
and an address a reader can open to see the record in the source itself. This module is the one place that knows those names and addresses, so that a page, a table and a test all say the same thing
and a source that changes its addresses is changed once.

**An address is built only from an identifier that matches what the source writes.** A malformed identifier is an error and never a link that goes nowhere: `chembl("25")` raises, and so does a gene
symbol with a space in it. Every address pattern here was opened and answered when it was written; none of them is a guess at what a source might serve.

**A source that has no page for one record says so.** A graph edge, a score in a screen of cells and a row of a table of a model have no page of their own, and the address is then the page of the
resource or of the file the record is in (`has_a_page_for_each_record` is false). A trail never invents a deeper address than the source has.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from urllib.parse import quote


@dataclass(frozen=True)
class Source:
    key: str
    name: str                       # what a reader sees
    what: str                       # one plain sentence on what the resource is and who makes it
    has_a_page_for_each_record: bool = True


SOURCES: dict[str, Source] = {s.key: s for s in (
    Source("chembl", "ChEMBL", "a public database of drugs and the proteins they act on, kept by the European Bioinformatics Institute"),
    Source("string", "STRING", "a public database of proteins that are seen to work together or to bind one another, from experiments and from the literature"),
    Source("omnipath", "OmniPath", "a collection of curated signalling pathways, in which one protein is recorded as switching another on or off"),
    Source("complex_portal", "Complex Portal", "a curated list of the complexes that human proteins form, kept by the European Bioinformatics Institute"),
    Source("hgnc_group", "HGNC gene groups", "the families that the committee that names human genes puts genes in"),
    Source("hgnc", "HGNC", "the committee that names human genes"),
    Source("reactome", "Reactome", "a curated database of pathways in human cells"),
    Source("human_gem", "Human-GEM", "a model of every chemical reaction that human cells are known to run, built from the literature", has_a_page_for_each_record=False),
    Source("pubchem", "PubChem", "a public database of chemical compounds, kept by the US National Library of Medicine"),
    Source("chebi", "ChEBI", "a public dictionary of small molecules of biological interest, kept by the European Bioinformatics Institute"),
    Source("hpo", "Human Phenotype Ontology", "the standard list of the clinical features of genetic diseases, which each disease is described with"),
    Source("pubmed", "PubMed", "the index of the biomedical literature, kept by the US National Library of Medicine"),
    Source("monarch", "Monarch Initiative", "a database that links genes, diseases and clinical features across many sources"),
    Source("uniprot", "UniProt", "the reference database of protein sequences and what is known of them"),
    Source("matrix", "MATRIX", "a model of Every Cure that scores every drug of its list against every disease", has_a_page_for_each_record=False),
    Source("every_cure_graph", "Every Cure knowledge graph", "the graph of drugs, genes, diseases and clinical features that MATRIX was trained on, joined from many public databases", has_a_page_for_each_record=False),
    Source("lincs", "LINCS", "a public resource that measured how thousands of drugs change the messenger RNA of cancer cell lines", has_a_page_for_each_record=False),
    Source("geo", "Gene Expression Omnibus", "a public archive of measurements of messenger RNA, kept by the US National Center for Biotechnology Information", has_a_page_for_each_record=False),
    Source("genereviews", "GeneReviews", "expert-written reviews of genetic diseases, published by the University of Washington and kept on the US National Library of Medicine's bookshelf"),
    Source("alliance", "Alliance of Genome Resources", "a joint database of genetic findings in yeast, flies, worms, fish, mice and people", has_a_page_for_each_record=False),
    Source("ctd", "CTD", "the Comparative Toxicogenomics Database, a curated database of how chemicals affect genes and diseases", has_a_page_for_each_record=False),
)}


# The primary sources that the Every Cure graph names for its edges, as the graph writes them (the part of `infores:...` after the colon), each with the name a reader reads and one plain sentence on what it is.
# A record of the graph is cited as "<source>, through the Every Cure graph": who recorded it, and where it was read. A source that the graph names and this table does not know stops a build (`graph_source`).
THE_GRAPH_NAMES: dict[str, tuple[str, str]] = {
    "bindingdb": ("BindingDB", "a public database of measured bindings between drugs and proteins"),
    "chembl": ("ChEMBL", "a public database of drugs and the proteins they act on, kept by the European Bioinformatics Institute"),
    "ctd": ("CTD", "the Comparative Toxicogenomics Database, a curated database of how chemicals affect genes and diseases"),
    "dgidb": ("DGIdb", "the Drug Gene Interaction Database, which joins records of drug and gene interactions from many sources"),
    "disease-ontology": ("Disease Ontology", "a standard classification of human diseases"),
    "disgenet": ("DisGeNET", "a database of genes linked to diseases, joined from curated databases and from the literature"),
    "drugbank": ("DrugBank", "a curated database of drugs and what they act on"),
    "drugcentral": ("DrugCentral", "a database of approved drugs with their indications and contraindications, read from labels by curators"),
    "drugmechdb": ("DrugMechDB", "a hand-built database of the paths by which a drug acts on a disease"),
    "efo": ("EFO", "the Experimental Factor Ontology, a vocabulary of diseases and traits"),
    "eram": ("eRAM", "a database of rare diseases with their genes and clinical features, joined from public sources"),
    "gtopdb": ("Guide to Pharmacology", "an expert-curated database of drug targets and the drugs that act on them"),
    "hetionet": ("Hetionet", "a network of drugs, genes and diseases joined from many public databases"),
    "hmdb": ("HMDB", "the Human Metabolome Database, a database of the small molecules found in the human body"),
    "intact": ("IntAct", "a curated database of molecular interactions that experiments measured"),
    "lincs": ("LINCS", "a public resource that measured how drugs change the messenger RNA of cell lines"),
    "monarchinitiative": ("Monarch Initiative", "a database that links genes, diseases and clinical features across many sources"),
    "mondo": ("Mondo", "a standard classification that joins the disease lists of many databases"),
    "ncit": ("NCI Thesaurus", "the vocabulary of the US National Cancer Institute"),
    "omim": ("OMIM", "a catalogue of human genes and genetic diseases that curators write"),
    "orphanet": ("Orphanet", "the reference database of rare diseases and their genes"),
    "pdsp": ("PDSP Ki Database", "measured strengths of the binding of drugs to receptors, kept by the Psychoactive Drug Screening Program of the US National Institute of Mental Health"),
    "pharos": ("Pharos", "a database of drug targets and what is known of them, from the US National Institutes of Health"),
    "primekg": ("PrimeKG", "a knowledge graph of diseases, drugs and genes, joined from many public databases"),
    "signor": ("SIGNOR", "a curated database of signalling relations between proteins"),
    "string": ("STRING", "a database of proteins that are seen to work together, from experiments and from the literature"),
    "umls-metathesaurus": ("UMLS Metathesaurus", "a vocabulary of the US National Library of Medicine that joins the names of medical concepts"),
    "uniprot": ("UniProt", "the reference database of protein sequences and what is known of them"),
}
THROUGH_THE_GRAPH = ", through the Every Cure graph"
SOURCES.update({f"graph:{key}": Source(f"graph:{key}", f"{name}{THROUGH_THE_GRAPH}", what, has_a_page_for_each_record=False) for key, (name, what) in THE_GRAPH_NAMES.items()})


def graph_source(infores: str) -> str:
    """The key of a primary source that the Every Cure graph names (`infores:dgidb` or `dgidb`), or a `KeyError` that says which one this table does not know."""
    key = infores.removeprefix("infores:")
    if key not in THE_GRAPH_NAMES:
        raise KeyError(f"the Every Cure graph names a source that the trails do not know: {infores!r}")
    return f"graph:{key}"


def _clean(pattern: str, value: str, what: str) -> str:
    if not re.fullmatch(pattern, value):
        raise ValueError(f"{value!r} is not {what}")
    return value


def _symbol(value: str) -> str:
    """A gene symbol as the committee writes one: letters, digits and a few signs, and never a space."""
    return _clean(r"[A-Za-z0-9][A-Za-z0-9._@-]*", value, "a gene symbol")


def chembl(molecule: str) -> str:
    return f"https://www.ebi.ac.uk/chembl/explore/compound/{_clean(r'CHEMBL[0-9]+', molecule, 'an identifier of a ChEMBL compound')}"


def string_pair(one: str, other: str) -> str:
    return f"https://string-db.org/cgi/network?identifiers={_symbol(one)}%0D{_symbol(other)}&species=9606"


def omnipath(source: str, target: str) -> str:
    return f"https://omnipathdb.org/interactions?genesymbols=1&source={_symbol(source)}&target={_symbol(target)}"


def complex_portal(identifier: str) -> str:
    return f"https://www.ebi.ac.uk/complexportal/complex/{_clean(r'CPX-[0-9]+', identifier, 'an identifier of a Complex Portal complex')}"


def hgnc_group(identifier: str) -> str:
    return f"https://www.genenames.org/data/genegroup/#!/group/{_clean(r'[0-9]+', identifier, 'the number of an HGNC gene group')}"


def hgnc_symbol(symbol: str) -> str:
    return f"https://www.genenames.org/data/gene-symbol-report/#!/symbol/{quote(_symbol(symbol))}"


def reactome(pathway: str) -> str:
    return f"https://reactome.org/content/detail/{_clean(r'R-HSA-[0-9]+', pathway, 'an identifier of a human Reactome pathway')}"


def pubchem(compound: str) -> str:
    return f"https://pubchem.ncbi.nlm.nih.gov/compound/{_clean(r'[0-9]+', compound, 'a PubChem compound number')}"


def chebi(identifier: str) -> str:
    return f"https://www.ebi.ac.uk/chebi/{_clean(r'CHEBI:[0-9]+', identifier, 'an identifier of ChEBI')}"


def hpo(term: str) -> str:
    """A clinical feature, through the Monarch Initiative, which serves a page for every term of the ontology; the address is for the link and the code is never written in front of a reader."""
    return f"https://monarchinitiative.org/{_clean(r'HP:[0-9]{7}', term, 'a term of the Human Phenotype Ontology')}"


def pubmed(pmid: str) -> str:
    return f"https://pubmed.ncbi.nlm.nih.gov/{_clean(r'[0-9]+', pmid, 'a PubMed number')}/"


def monarch(identifier: str) -> str:
    return f"https://monarchinitiative.org/{_clean(r'(?:MONDO|HP):[0-9]+', identifier, 'an identifier of a Monarch disease or feature')}"


def uniprot(accession: str) -> str:
    return f"https://www.uniprot.org/uniprotkb/{_clean(r'[A-Z][A-Z0-9]{5}(?:[A-Z0-9]{4})?', accession, 'an accession of UniProt')}/entry"


def genereviews(book: str) -> str:
    return f"https://www.ncbi.nlm.nih.gov/books/{_clean(r'NBK[0-9]+', book, 'a GeneReviews book number')}/"


# Resources that have no page for one record: the address is the page of the resource, or of the file that the record is in.
EVERY_CURE_GRAPH = "https://huggingface.co/datasets/everycure/kg-edges"
MATRIX_SCORES = "https://huggingface.co/datasets/everycure/matrix-scores"
HUMAN_GEM = "https://github.com/SysBioChalmers/Human-GEM"
LINCS = "https://lincsproject.org/"
GEO = "https://www.ncbi.nlm.nih.gov/geo/"
ALLIANCE = "https://www.alliancegenome.org/"
CTD_HOME = "https://ctdbase.org/"     # it asks a visitor to pass a short check before it opens, which stops a script and not a reader
