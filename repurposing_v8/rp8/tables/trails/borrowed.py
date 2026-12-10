#!/usr/bin/env python3
"""The trail behind a lead of the method `borrowed`: a treatment that is established for a gene that is close to this one in the biology.

The sentence of a lead says "X is established for OTHER, which is in the same complex as GENE, or runs the same reaction" (or "shares a specific metabolite with GENE", or "is on the same short pathway as GENE").
A trail takes it apart into the two things it rests on, and each is a step: how the two genes are related, and that the treatment is established for the other one.

**How the two genes are related.** The method tells three kinds of closeness apart and the sentence says which. The trail names the record that it was, found in the same tables the method read and under the same limits
(a complex of no more proteins than `relations.MAX_COMPLEX_MEMBERS`, a metabolite that no more genes act on than `MAX_GENES_PER_METABOLITE`, a pathway of no more genes than `MAX_PATHWAY_GENES`):

- a partner in a complex, or a gene that runs the same reaction (grade `R1`): the Complex Portal complex, or else the Human-GEM reaction. The complex comes first because the method counts a partner in a complex first, and because a complex
  has a page where a reaction of the model has none (the address of the reaction is the page of the model);
- a gene that shares a specific metabolite (`R2`): the metabolite that the reactions of both genes make or use, cited by its ChEBI identifier. A metabolite that has no identifier in ChEBI (a glycan that is still on its protein is no
  small molecule that ChEBI describes) is cited as Human-GEM writes it, and one that has an identifier is cited before one that has none. The step says how many genes act on the metabolite, which is what makes it specific, and which reactions of
  the two genes it is in, because ChEBI says what the metabolite is and not who uses it;
- a gene on the same short pathway (`R3`): the Reactome pathway.

Where more than one record would do, the most specific is cited: the complex with the fewest members, the reaction that the fewest genes run, the metabolite that the fewest genes act on, the pathway with the fewest genes, and where two are as
specific, the identifier that sorts first. Both genes are named in the step, with the name of the complex, reaction, metabolite or pathway as its end, so that the step reads as the sentence does.

**That the treatment is established for the other gene.** The method takes what is established from the answer keys and the published CDG records (`known.established`), and the trail goes back to the row that says it: where it comes from, as the
identifier the source gives it (a GeneReviews chapter, a paper in PubMed, a compound in ChEMBL), and the disease the row is about. The words of the row (its `quote`) are not repeated, and only what a step needs of a row is kept.
Where the answer keys hold two rows for one gene and one treatment, the stronger is cited (a strict positive before a weak one), and a gene that is in both lists is cited from the answer keys first.
A published CDG record is cited by the first of the papers it lists that the project checked (the table of cited records says whether a record exists and says what is claimed), and the step says what was seen in it (used in patients, or worked in a
laboratory model of the disease), because that is how strong "established" is for that gene. A source that the registry of trail sources has no key for (the label of the US Food and Drug Administration, the record of a drug indication in ChEMBL
where the catalogue has no compound to open), or a record that cites no paper that was checked, is not made into a record that opens: its words are in the note and the step is marked as a record with no address, which it is, and not as the method's own step, which it is not.

**Held to the sentence.** The trail is rebuilt from the functions the method uses (`engines.borrowed._neighbours`, `known.established`), and the sentence that comes of them has to be the sentence of the lead, or the lead has no trail.

`established_for` is shared with `trails/phenotype.py`, which borrows the same treatments by another kind of closeness and says in the same words, from the same rows, that they are established.
"""
from __future__ import annotations

import csv
import re
from collections import defaultdict
from dataclasses import asdict, dataclass
from functools import lru_cache

import pandas as pd

from ... import humangem, known, library, paths, relations
from ...candidates import Candidate
from ...engines import borrowed as engine
from .. import trail_sources as sources
from ..trail import CannotTrace, Link
from ..trail_map import LINK, Arrow, Map, run_by_either
from .common import UNNAMED_REACTION, in_the_model, name_of_reaction, plain

ESTABLISHED = "is established for"
# What a reader is told where a published CDG record cites nothing (the words of the table of leads for the same case), and where what it cites is not a paper that the project checked.
NO_SOURCE_KEPT = "no source was kept for this record"
NO_CHECKED_PAPER = "none of the records it cites is a paper that was checked"
# A strict positive of the answer keys is cited before a weak one.
STRICT = "positive_strict"

GENEREVIEWS = re.compile(r"GeneReviews[ :]\s*(NBK[0-9]+)")
PUBMED = re.compile(r"PMID:\s*([0-9]+)")
PAPERS_LISTED = re.compile(r"PMID:([0-9]+)")
CHEMBL_INDICATION = re.compile(r"ChEMBL drug_indication ([0-9]+)")
FDA_LABEL = re.compile(r"FDA_NDA_([0-9]+)_([A-Za-z-]+)(?:_([0-9]{4}))?")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# How two genes are related
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Complex:
    """One complex of Complex Portal, as the method reads it."""

    identifier: str
    name: str
    size: int           # how many proteins it has


@lru_cache(maxsize=1)
def _complexes_of() -> dict[str, frozenset[Complex]]:
    """The complexes of Complex Portal that each gene is in, as the method reads them: those that have no more proteins than `relations.MAX_COMPLEX_MEMBERS`."""
    frame = pd.read_csv(paths.NETWORKS / "complexportal_human.csv.gz", dtype=str, keep_default_na=False)
    out: dict[str, set[Complex]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        size = int(row.n_uniprot) if str(row.n_uniprot).isdigit() else 99
        if size > relations.MAX_COMPLEX_MEMBERS:
            continue
        found = Complex(row.complex_id, row.complex_name.strip(), size)
        for gene in {g.strip() for g in row.genes.split(";") if g.strip()}:
            out[gene].add(found)
    return {gene: frozenset(found) for gene, found in sorted(out.items())}


@lru_cache(maxsize=1)
def _short_pathways() -> tuple[dict[str, tuple[str, int]], dict[str, frozenset[str]]]:
    """The metabolic or transport pathways of Reactome that have no more genes than the method allows, as (name, how many genes) by identifier, and the pathways each gene is on."""
    frame = pd.read_csv(paths.NETWORKS / "reactome_gene_pathways.csv.gz", dtype=str, keep_default_na=False)
    frame = frame[frame["is_metabolic_or_transport"] == "1"]
    members: dict[str, set[str]] = defaultdict(set)
    names: dict[str, str] = {}
    for row in frame.itertuples(index=False):
        members[row.pathway_id].add(row.gene)
        names.setdefault(row.pathway_id, row.pathway_name.strip())
    info = {pathway: (names[pathway], len(genes)) for pathway, genes in sorted(members.items()) if len(genes) <= engine.MAX_PATHWAY_GENES}
    on: dict[str, set[str]] = defaultdict(set)
    for pathway in info:
        for gene in members[pathway]:
            on[gene].add(pathway)
    return info, {gene: frozenset(found) for gene, found in sorted(on.items())}


@lru_cache(maxsize=1)
def _metabolites_of() -> tuple[dict[str, int], dict[str, frozenset[str]]]:
    """The metabolites of Human-GEM that no more genes act on than the method allows, as how many genes act on each, and the ones each gene acts on. A gene acts on a metabolite where a reaction it runs makes or uses it."""
    model = humangem.read()
    genes_of: dict[str, set[str]] = defaultdict(set)
    for reaction in model.reactions.values():
        for species in reaction.substrates | reaction.products:
            genes_of[species] |= set(reaction.genes)
    how_many = {species: len(genes) for species, genes in sorted(genes_of.items()) if len(genes) <= engine.MAX_GENES_PER_METABOLITE}
    of: dict[str, set[str]] = defaultdict(set)
    for species in how_many:
        for gene in genes_of[species]:
            of[gene].add(species)
    return how_many, {gene: frozenset(found) for gene, found in sorted(of.items())}


@lru_cache(maxsize=None)
def _asked_about(gene: str) -> dict[str, tuple[str, str]]:
    """What the method asks about a gene: for each gene close to it, the grade the closeness earns and how the sentence says it."""
    return {other: (grade, how) for other, grade, how in engine._neighbours(gene)}


def _in_a_complex(gene: str, other: str) -> Link | None:
    shared = sorted(_complexes_of().get(gene, frozenset()) & _complexes_of().get(other, frozenset()), key=lambda found: (found.size, found.identifier))
    if not shared:
        return None
    found = shared[0]
    return Link(
        start=f"{gene} and {other}", says="are both members of the same complex,", end=found.name,
        source="complex_portal", record=found.identifier, url=sources.complex_portal(found.identifier), note=f"A complex of {found.size} proteins",
    )


def _in_a_reaction(gene: str, other: str) -> Link | None:
    """The reaction that both genes run and that the fewest genes run. The method counts a pair as running the same reaction only where the reaction has at most ten genes, and the one with the fewest genes is such a reaction whenever there is one."""
    model = humangem.read()
    shared = model.gene_reactions.get(gene, frozenset()) & model.gene_reactions.get(other, frozenset())
    if not shared:
        return None
    reaction = min((model.reactions[rid] for rid in shared), key=lambda found: (len(found.genes), found.rid))
    return Link(
        start=f"{gene} and {other}", says="both run the same reaction,", end=name_of_reaction(reaction.rid) or UNNAMED_REACTION,
        source="human_gem", record=in_the_model(reaction.rid), url=sources.HUMAN_GEM, note=f"A reaction that only {len(reaction.genes)} genes of the model run",
    )


def _on_a_metabolite(gene: str, other: str) -> Link | None:
    """The metabolite that the reactions of both genes make or use, and that the fewest genes act on; one that has an identifier in ChEBI is cited before one that has none."""
    model = humangem.read()
    how_many, of = _metabolites_of()
    shared = of.get(gene, frozenset()) & of.get(other, frozenset())
    if not shared:
        return None
    species = min(shared, key=lambda found: (found not in model.metabolite_chebi, how_many[found], plain(model.metabolite_name[found]).lower(), found))

    chebi = model.metabolite_chebi.get(species)
    cited = {"source": "chebi", "record": chebi, "url": sources.chebi(chebi)} if chebi else {"source": "human_gem", "record": in_the_model(species), "url": sources.HUMAN_GEM}
    return Link(
        start=f"{gene} and {other}", says="both take part in reactions that make or use the same specific metabolite,", end=plain(model.metabolite_name[species]),
        note=f"Only {how_many[species]} genes of the Human-GEM model act on it", **cited,
    )


def _on_a_pathway(gene: str, other: str) -> Link | None:
    info, on = _short_pathways()
    shared = sorted(on.get(gene, frozenset()) & on.get(other, frozenset()), key=lambda pathway: (info[pathway][1], pathway))
    if not shared:
        return None
    name, size = info[shared[0]]
    return Link(
        start=f"{gene} and {other}", says="are both on the same short pathway,", end=name,
        source="reactome", record=shared[0], url=sources.reactome(shared[0]), note=f"A short pathway, with only {size} genes",
    )


def related(gene: str, other: str, grade: str) -> Link:
    """The step that says how two genes are related, for the grade that the method gave their closeness."""
    ways = {"R1": (_in_a_complex, _in_a_reaction), "R2": (_on_a_metabolite,), "R3": (_on_a_pathway,)}[grade]
    for way in ways:
        found = way(gene, other)
        if found is not None:
            return found
    raise CannotTrace(f"{gene} and {other} are close, as grade {grade}, and no record in the tables of the method says how")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# That a treatment is established for a gene
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Answer:
    """What a row of the answer keys says that a step needs: the disease, where it comes from, and whether the key counts it as strict."""

    disorder: str
    source: str
    strict: bool
    truth_id: str       # which row, so that two as strong as each other are put in an order that does not change


@dataclass(frozen=True)
class Published:
    """What a published CDG record says that a step needs: the form of the disease, what was seen, how many records and papers it cites, and the first paper of them that the project checked."""

    form: str
    group: str
    seen: str
    records: int
    papers: int
    paper: str


@dataclass(frozen=True)
class Citation:
    """What a step cites: a source of the registry and the record in it, or, where the registry has no key for the source, only the words that say what it is."""

    source: str = ""
    record: str = ""
    url: str = ""
    note: str = ""


def _item_of(entry: str) -> tuple[str, str] | None:
    """Which item of the catalogues a row names, by the identifier of its catalogue entry, as `known` reads it."""
    for track in (library.NUTRIENT, library.DRUG):
        key = library.key_of_entry(track).get(entry)
        if key is not None:
            return library.one_track(track, key)
    return None


@lru_cache(maxsize=1)
def _answers() -> dict[tuple[str, str, str], tuple[Answer, ...]]:
    """What the answer keys say is established, by gene and item, the strict ones first. Only what a step needs is kept, and never the words of the row."""
    found: dict[tuple[str, str, str], list[Answer]] = defaultdict(list)
    for row in known._answer_keys():
        item = _item_of(row["intervention_id"]) if row["label"] in known.ESTABLISHED_LABELS else None
        if item is not None:
            found[(row["gene"], *item)].append(Answer(row["disorder"].strip(), row["source"].strip(), row["label"] == STRICT, row["truth_id"]))
    return {key: tuple(sorted(rows, key=lambda answer: (not answer.strict, answer.truth_id))) for key, rows in sorted(found.items())}


@lru_cache(maxsize=1)
def _published() -> dict[tuple[str, str, str], tuple[Published, ...]]:
    """What the published CDG records say is established, by gene and item, the records of patients before those of a laboratory model, and those that cite a checked paper before those that cite none."""
    with open(paths.CDG_EVIDENCE / "sources.csv", newline="", encoding="utf-8") as handle:
        checked = {row["record_id"] for row in csv.DictReader(handle) if row["record_type"] == "PMID" and row["check_result"] == "checked"}
    found: dict[tuple[str, str, str], list[Published]] = defaultdict(list)
    with open(paths.CDG_EVIDENCE / "treatments.csv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            item = _item_of(row["library_id"]) if row["group"] in known.ESTABLISHED_CDG_GROUPS else None
            if item is not None:
                papers = PAPERS_LISTED.findall(row["evidence_records"])
                records = [record for record in row["evidence_records"].split(";") if record.strip()]
                found[(row["gene"], *item)].append(Published(
                    row["disease_form"].strip(), row["group"], row["group_label"].strip(), len(records), len(papers), next((paper for paper in papers if paper in checked), ""),
                ))
    return {key: tuple(sorted(rows, key=lambda record: (record.group, not record.paper, record.form))) for key, rows in sorted(found.items())}


def _cited(source: str, chembl: str) -> Citation:
    """The source of a row of the answer keys, as a record where the registry can open it. `chembl` is the identifier of the compound in ChEMBL, where the catalogue has one."""
    if found := GENEREVIEWS.match(source):
        return Citation("genereviews", found.group(1), sources.genereviews(found.group(1)))
    if found := PUBMED.match(source):
        return Citation("pubmed", f"PMID:{found.group(1)}", sources.pubmed(found.group(1)))
    if found := CHEMBL_INDICATION.match(source):
        said = f"ChEMBL lists it as approved for this disease (drug indication {found.group(1)})"
        return Citation("chembl", chembl, sources.chembl(chembl), said) if chembl else Citation(note=said)
    if found := FDA_LABEL.fullmatch(source):
        number, brand, year = found.groups()
        return Citation(note=f"Source: approval by the US Food and Drug Administration, application NDA {number} ({brand}" + (f", {year})" if year else ")"))
    raise CannotTrace(f"a source of the answer keys that a trail does not know how to cite: {source!r}")


def established_for(track: str, item: str, other: str) -> Link:
    """The step that says a treatment is established for a gene, from the row of the answer keys or the published CDG record that says it."""
    if (track, item) not in known.established(other):
        raise CannotTrace(f"{item} is not established for {other} in the answer keys or the published records")
    treatment = library.items(track)[item]
    if answers := _answers().get((other, track, item)):
        answer = answers[0]
        cited = _cited(answer.source, treatment.chembl_id)
        return Link(start=treatment.name, says=ESTABLISHED, end=f"{other}, a gene of {answer.disorder}", **asdict(cited), unlinked=not cited.source)
    if records := _published().get((other, track, item)):
        record = records[0]
        end = f"{other}, a gene of {record.form}"
        if not record.paper:
            return Link(start=treatment.name, says=ESTABLISHED, end=end, note=f"{record.seen}; {NO_SOURCE_KEPT if not record.records else NO_CHECKED_PAPER}", unlinked=True)
        more = f"; one of {record.papers} papers it cites" if record.papers > 1 else ""
        return Link(start=treatment.name, says=ESTABLISHED, end=end, source="pubmed", record=f"PMID:{record.paper}", url=sources.pubmed(record.paper), note=record.seen + more)
    raise CannotTrace(f"no row of the answer keys or the published records says that {item} is established for {other}")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The trail
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def trace(candidate: Candidate) -> list[Link]:
    """The two steps behind a borrowed lead: how the gene is related to the one the treatment is established for, and that it is established for that one."""
    gene, other = candidate.gene, candidate.via
    if other not in _asked_about(gene):
        raise CannotTrace(f"{other} is not close to {gene} for the method")
    grade, how = _asked_about(gene)[other]
    sentence = f"{library.items(candidate.track)[candidate.item].name} is established for {other}, which {how.format(gene)}"
    if (candidate.grade, candidate.because) != (grade, sentence):
        raise CannotTrace(f"the sentence of the lead is not the one that {other} and {gene} come to: {candidate.because!r} against {sentence!r}")
    return [related(gene, other, grade), established_for(candidate.track, candidate.item, other)]


def picture(candidate: Candidate, links: tuple[Link, ...]) -> Map | None:
    """The map of two genes that run the same reaction: the treatment, established for the other gene, which runs the reaction beside the lead's gene. None where the two are related some other way (a complex, a metabolite, a pathway)."""
    if links[0].source != "human_gem" or links[0].says != "both run the same reaction,":
        return None
    return run_by_either(candidate.gene, candidate.via, links[0].record, Arrow(LINK, "is established for"), "a treatment is established for it")
