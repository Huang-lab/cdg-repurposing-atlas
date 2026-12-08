#!/usr/bin/env python3
"""The human metabolic model, read once.

Two things need this model, and in version 6 each parsed it separately and read the gene rules in a different and incompatible way.
Here it is read once, into one shape, and the gene rule of a reaction is read properly.

**What a gene rule says.** A reaction carries a rule over gene products, built from `or` and `and`.
`A or B` means either protein can run the reaction on its own: they are alternatives, and one can stand in for the other.
`A and B` means both are needed at once: they are parts of one machine, and neither can stand in for the other.
Real rules nest the two, and the nesting is where the meaning is: `(A and B) or (A and C)` says that B and C are alternatives, inside a complex that always needs A.

**What version 6 did instead.** It kept only rules whose outermost operator was `or`, and inside those it treated every gene named anywhere in the rule as an alternative to every other.
Both halves of that are wrong, and they fail in opposite directions.
Skipping every rule that begins with `and` hides every alternative nested inside a complex, which is where most of them are in a glycosylation pathway;
`ATP6V0A2`, `ATP6V1E1` and `SLC9A7` lost every backup they have this way.
Flattening an `or` of complexes turns co-workers into stand-ins: the subunits of the oligosaccharyltransferase complex came out as each other's isoenzymes, which they are not.

**What is done here.** The rule is turned into a sum of products: a list of the ways the reaction can be run, each way a set of genes that must all be present.
Two genes are then substitutable in a reaction when two of those ways differ by exactly one gene, and that gene is one of them in one way and the other in the other way.
That is the plain reading of "either of these can do this job", it finds the nested cases, and it does not mistake a co-worker for a stand-in.
"""
from __future__ import annotations

import csv
import gzip
import xml.etree.ElementTree as ET
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import product

from . import paths

SBML = "{http://www.sbml.org/sbml/level3/version1/core}"
FBC = "{http://www.sbml.org/sbml/level3/version1/fbc/version2}"

# A rule like the 23-gene V-ATPase one can be written in a way that multiplies out into very many ways of running the reaction.
# Beyond this many, the rule says "a large machine with many interchangeable parts", which is not a statement about one gene standing in for another, so it is recorded and left alone.
MAX_WAYS = 256


@dataclass(frozen=True)
class Reaction:
    rid: str
    name: str
    substrates: frozenset[str]
    products: frozenset[str]
    genes: frozenset[str]
    ways: tuple[frozenset[str], ...]      # each way is a set of genes that together can run the reaction
    reversible: bool
    too_many_ways: bool


@dataclass(frozen=True)
class Model:
    reactions: dict[str, Reaction]
    gene_reactions: dict[str, frozenset[str]]
    metabolite_name: dict[str, str]
    metabolite_inchi: dict[str, str]
    metabolite_chebi: dict[str, str]
    metabolite_pubchem: dict[str, str]
    producers: dict[str, frozenset[str]]
    consumers: dict[str, frozenset[str]]
    rules_too_large: tuple[str, ...]

    def substitutable(self, one: str, other: str) -> frozenset[str]:
        """The reactions in which either gene can stand in for the other."""
        shared = self.gene_reactions.get(one, frozenset()) | self.gene_reactions.get(other, frozenset())
        return frozenset(rid for rid in shared if _swaps(self.reactions[rid], one, other))

    def both_present(self, one: str, other: str) -> bool:
        """Whether the model has something to say about both genes, so that finding no shared reaction means something."""
        return bool(self.gene_reactions.get(one)) and bool(self.gene_reactions.get(other))


def _swaps(reaction: Reaction, one: str, other: str) -> bool:
    if one not in reaction.genes or other not in reaction.genes:
        return False
    with_one = [way for way in reaction.ways if one in way and other not in way]
    with_other = [way for way in reaction.ways if other in way and one not in way]
    for a, b in product(with_one, with_other):
        if (a - {one}) == (b - {other}):
            return True
    return False


def _ways(node, gene_of: dict[str, str]) -> list[frozenset[str]]:
    """Read a gene rule as the list of ways the reaction can be run, each way a set of genes that must all be present."""
    tag = node.tag.split("}")[-1]
    if tag == "geneProductRef":
        gene = gene_of.get(node.get(FBC + "geneProduct") or "")
        return [frozenset({gene})] if gene else []
    children = [child for child in node if child.tag.split("}")[-1] in ("and", "or", "geneProductRef")]
    if tag == "or":
        out: list[frozenset[str]] = []
        for child in children:
            out.extend(_ways(child, gene_of))
        return out
    if tag == "and":
        combined: list[frozenset[str]] = [frozenset()]
        for child in children:
            child_ways = _ways(child, gene_of)
            if not child_ways:
                continue
            if len(combined) * len(child_ways) > MAX_WAYS:
                raise _TooManyWays
            combined = [a | b for a in combined for b in child_ways]
        return combined
    # a geneProductAssociation wrapping a single operator or reference
    out = []
    for child in children:
        out.extend(_ways(child, gene_of))
    return out


class _TooManyWays(Exception):
    pass


def _ensembl_to_symbol() -> dict[str, str]:
    """The model labels a gene product with an Ensembl identifier; the rest of this package speaks in gene symbols."""
    out: dict[str, str] = {}
    with open(paths.LIBRARY / "gene_universe_ensembl.csv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("ensembl_gene_id") and row.get("hgnc_symbol"):
                out[row["ensembl_gene_id"]] = row["hgnc_symbol"]
    return out


@lru_cache(maxsize=1)
def read() -> Model:
    """Read the model once; every caller gets the same object."""
    ensembl = _ensembl_to_symbol()
    with gzip.open(paths.MODEL / "human_gem.xml.gz", "rb") as handle:
        root = ET.parse(handle).getroot()

    gene_of: dict[str, str] = {}
    for product_node in root.iter(FBC + "geneProduct"):
        identifier = product_node.get(FBC + "id") or ""
        label = (product_node.get(FBC + "label") or product_node.get(FBC + "name") or "").strip()
        label = label[2:] if label.startswith("G_") else label
        symbol = ensembl.get(label, label)
        if identifier and symbol:
            gene_of[identifier] = symbol

    name_of: dict[str, str] = {}
    inchi_of: dict[str, str] = {}
    chebi_of: dict[str, str] = {}
    pubchem_of: dict[str, str] = {}
    for species in root.iter(SBML + "species"):
        identifier = species.get("id") or ""
        if not identifier:
            continue
        name_of[identifier] = (species.get("name") or "").strip()
        notes = "".join(species.itertext())
        if "InChI=" in notes:
            inchi = notes.split("InChI=", 1)[1].split("<", 1)[0].strip()
            if inchi:
                inchi_of[identifier] = "InChI=" + inchi
        for ref in species.iter():
            resource = ref.get("{http://www.w3.org/1999/02/22-rdf-syntax-ns#}resource") or ""
            if "chebi/CHEBI:" in resource:
                chebi_of.setdefault(identifier, "CHEBI:" + resource.rsplit("CHEBI:", 1)[1])
            if "pubchem.compound/" in resource:
                pubchem_of.setdefault(identifier, resource.rsplit("/", 1)[1])

    reactions: dict[str, Reaction] = {}
    gene_reactions: dict[str, set[str]] = defaultdict(set)
    producers: dict[str, set[str]] = defaultdict(set)
    consumers: dict[str, set[str]] = defaultdict(set)
    too_large: list[str] = []

    for node in root.iter(SBML + "reaction"):
        rid = node.get("id") or ""
        substrates = frozenset(ref.get("species") or "" for group in node.iter(SBML + "listOfReactants") for ref in group.iter(SBML + "speciesReference"))
        products = frozenset(ref.get("species") or "" for group in node.iter(SBML + "listOfProducts") for ref in group.iter(SBML + "speciesReference"))
        genes = frozenset(gene_of[ref.get(FBC + "geneProduct")] for ref in node.iter(FBC + "geneProductRef") if ref.get(FBC + "geneProduct") in gene_of)
        if not genes:
            continue
        association = node.find(FBC + "geneProductAssociation")
        try:
            ways = tuple(dict.fromkeys(_ways(association, gene_of))) if association is not None else ()
        except _TooManyWays:
            ways, overflow = (), True
            too_large.append(rid)
        else:
            overflow = False
        reactions[rid] = Reaction(
            rid=rid,
            name=(node.get("name") or "").strip(),
            substrates=substrates,
            products=products,
            genes=genes,
            ways=ways,
            reversible=node.get("reversible") == "true",
            too_many_ways=overflow,
        )
        for gene in genes:
            gene_reactions[gene].add(rid)
        for species in products:
            producers[species].add(rid)
        for species in substrates:
            consumers[species].add(rid)

    return Model(
        reactions=reactions,
        gene_reactions={gene: frozenset(rids) for gene, rids in sorted(gene_reactions.items())},
        metabolite_name=name_of,
        metabolite_inchi=inchi_of,
        metabolite_chebi=chebi_of,
        metabolite_pubchem=pubchem_of,
        producers={species: frozenset(rids) for species, rids in sorted(producers.items())},
        consumers={species: frozenset(rids) for species, rids in sorted(consumers.items())},
        rules_too_large=tuple(sorted(too_large)),
    )
