#!/usr/bin/env python3
"""The trail behind a lead of the method `phenotype`: a treatment that is established for genes whose recorded clinical features look like this gene's.

The sentence of a lead says "X is established for A, B and C, genes of two other diseases, among the five genes with a treatment established whose recorded clinical features are closest to those of GENE (the closest of them, A, is
alike by 0.21 on a scale of 0 to 1, by the Human Phenotype Ontology; in common: ...)". A trail takes it apart into what it rests on, in the order a reader would check it.

**How alike the gene is to the closest gene that lends the treatment.** One step of the method's own, because nobody recorded the number: the method worked it out from the features that the Human Phenotype Ontology records for each gene
(`phenotype.py`: the weight of what both genes show over the weight of what either shows). It gives the number as the sentence does, to two places, and says that the gene is one of the five that the method asked, which are the five closest of the genes
that something is established for and that belong to other diseases; where more than one gene lends the treatment, it says that this one is the closest of them.

**What the two genes have in common.** The sentence names up to three features, the ones that weigh most among those that both show (the rarest, so the ones that say most). Each is a record of the Human Phenotype Ontology and so a step of its own:
the record is the name of the feature, because a code is not a word a reader reads, and the address opens the term (the code is only in the address). The names are the ones the sentence names, in the same order, and the step says how many genes show the feature,
which is what tells a reader whether it says much about two genes that share it. A feature that most genes show is in the sentence only when the two genes share nothing rarer.

**That the treatment is established for each gene that lends it.** One step for each gene, in the order of how alike it is, cited from the answer keys or the published CDG records as `trails/borrowed.py` cites them (`established_for`), so that
a reader can open the source of each. Where more than one gene lends it, a last step of the method's own says how many diseases they are the genes of, which is what grades the lead: genes of one disease are one witness, and so are genes of one complex.

**Held to the sentence.** The trail is rebuilt from the functions the method uses (`alike_genes`, `known.established`, `known.group`) and the sentence that comes of them is compared with the sentence of the lead, which the lead must equal;
the names of the features are compared with what `phenotype.in_common` says. A lead that they do not agree on has no trail.
"""
from __future__ import annotations

from functools import lru_cache

from ... import known, library, phenotype as reader
from ...candidates import Candidate
from ...engines import phenotype as engine
from .. import trail_sources as sources
from ..trail import CannotTrace, Link
from .borrowed import established_for


@lru_cache(maxsize=None)
def _asked_about(gene: str) -> tuple[tuple[str, float], ...]:
    """The genes that the method asks about this one, the most alike first, with how alike each is."""
    return tuple(engine.alike_genes(gene))


def _shared_features(gene: str, other: str) -> list[reader.Term]:
    """The features that two genes both show and that weigh most, as the sentence names them, from the table of terms that says what each is."""
    held = reader.held()
    shared = held.features.get(gene, frozenset()) & held.features.get(other, frozenset())
    terms = [held.terms[term] for term in sorted(shared, key=lambda term: (-held.terms[term].weight, held.terms[term].name, term))[:engine.FEATURES_NAMED]]
    if [term.name for term in terms] != held.in_common(gene, other, engine.FEATURES_NAMED):
        raise CannotTrace(f"the features that {gene} and {other} share are not the ones the method names")
    return terms


def trace(candidate: Candidate) -> list[Link]:
    """The steps behind a lead of the method: how alike the gene is to the closest gene that lends the treatment, what the two have in common, and that the treatment is established for each gene that lends it."""
    gene, item = candidate.gene, (candidate.track, candidate.item)
    lenders = [(other, similarity) for other, similarity in _asked_about(gene) if item in known.established(other)]
    if not lenders:
        raise CannotTrace(f"none of the genes that the method asks about {gene} has {candidate.item} established")
    groups = len({known.group(other) for other, _similarity in lenders})
    closest, similarity = lenders[0]
    sentence = engine._because(gene, library.items(candidate.track)[candidate.item].name, lenders, groups)
    if (candidate.because, candidate.via, candidate.grade) != (sentence, closest, "F1" if groups >= 2 else "F2"):
        raise CannotTrace(f"the sentence of the lead is not the one that the genes asked about {gene} come to: {candidate.because!r} against {sentence!r}")

    many = len(lenders) > 1
    among = f"among the {engine.NEIGHBOURS_IN_WORDS} genes with a treatment established whose recorded clinical features are closest"
    links = [Link(
        start=f"The clinical features that the Human Phenotype Ontology records for {gene}", says=f"are alike by {similarity:.2f}, on a scale of 0 to 1, to those it records for", end=closest,
        note=f"It is the closest of the genes that lend it, and {among}" if many else f"It is {among}",
    )]
    for term in _shared_features(gene, closest):
        links.append(Link(
            start=f"{gene} and {closest}", says="both show the clinical feature", end=term.name,
            source="hpo", record=term.name, url=sources.hpo(term.id), note=f"Shown by {term.genes:,} of the {len(reader.genes()):,} genes with clinical features recorded",
        ))
    links += [established_for(candidate.track, candidate.item, other) for other, _similarity in lenders]
    if many:
        links.append(Link(
            start=engine._joined([other for other, _similarity in lenders]), says="are genes of", end="one other disease" if groups == 1 else f"{engine.IN_WORDS[groups]} other diseases",
            note="Genes of one disease count as one, and so do genes of one complex",
        ))
    return links
