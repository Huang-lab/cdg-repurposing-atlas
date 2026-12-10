#!/usr/bin/env python3
"""The trail behind a lead of the method `supply`: what the gene makes, needs or carries, and the records that say the item is it.

A lead of this method (`engines/supply.py`) says one thing in few words: the item is what a reaction of the gene makes, or something it carries, or a cofactor it needs, or something that would help a weakened enzyme
bind its substrate, or something that takes part in a small pathway of the gene. Three tables stand behind those few words, and a trail goes back to the records in them.

**Where the sentence comes from.** The method reads a table of signed relations between a gene and a metabolite (built from the metabolic model and from pathway annotation, and keeping a flag and no record), a table of
parts (for each gene and nutrient, the records of UniProt and CTD that make the nutrient a product, something carried, a cofactor or a binder, and this work's own count of disease-causing changes near a binding site) and
the pathways of Reactome. The words of the sentence say which claim it is, and a trail is made for that claim, held to the sentence word for word:

- *what a reaction of the gene makes* is the reaction of the gene in the metabolic model that makes the item (a record of Human-GEM, found by the ChEBI number that the model and the catalogue both give the compound),
  and the reaction that UniProt records for the protein, where the table of parts has one;
- *something the gene carries* is the substance that UniProt records the protein as carrying;
- *a cofactor the gene needs, or carries* is the records of the table of parts, strongest first and at most three: what UniProt records of the protein and the compound (a cofactor comment, a cosubstrate in a reaction,
  a ligand that binds it, a substance it carries, an activator or an inhibitor, a keyword that names the compound) and what CTD records of the compound and the gene (that it raises or lowers the gene's expression, or the
  activity of the protein);
- *something that would help a weakened enzyme bind* is this work's own count, kept in the table of parts, of the disease-causing changes of the protein that lie near the binding site of the compound (the method's own step:
  nobody recorded it);
- *takes part in a pathway of N genes that the gene is in* is the pathway of Reactome, cited by its identifier: the gene is one of the pathway's N genes, and the pathway includes the compound, which Reactome gives by the
  ChEBI number that the lead carries (`via`, which is cited as the record of the compound and not written for a reader, so `VIA_IS_NAMED` is false).

**The item is a compound, and the records name it in their own words.** A record names the compound as its source writes it (`Mn(2+)`, `coenzyme A(4-)`, `nickel (Ni2+)`), and the catalogue names the item, so a step says
which item it is offered as where the two names differ: the item is how this release supplies the compound, and it can be a precursor of it (nicotinamide for NAD). The last record of every trail is the ChEBI entry
of the item, so that a reader can open the compound. A catalogue entry that groups several (the salts of a metal) has several ChEBI numbers, and the lowest is cited unless a record gave a particular one.

**What a record does not say.** Many leads of the grade of cofactors rest on a record that does not say that the protein needs the compound. The table of parts keeps any recorded link between a gene and a compound, and the
method reads each as a cofactor. A trail does not hide it: it cites the record as it is, and a last step of the method's own (`is taken to be a cofactor that the gene needs`) says in its note what the record is about
and that it does not say that the protein needs the compound. A trail whose records include a cofactor comment or a cosubstrate of the reaction has no such step, because a record says what the sentence says.
Of the 385 leads of that grade for the 198 CDG genes, 361 rest on CTD records and on nothing else: the compound raises or lowers the expression of the gene, or the activity of the protein.

**Where no record is kept.** Where the table lists a lead and keeps no record of its own that says what it is (the relation is a flag in the table of signed relations, and the table of parts has nothing for the pair), the
trail says so: the tables list the item and hold no record for the pair, and the ChEBI entry of the item is the one record. The sentence says no more than that, and none of the CDG leads is one.

**What the records are.** UniProt is cited by the accession of the gene's protein, which the table of genes of this release gives, and the address opens the entry. CTD is cited as CTD, with the gene as the record and the home page of
CTD as the address, because CTD has no page for one record and this work read it from CTD's own files and not through the Every Cure graph.
"""
from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass, field
from functools import lru_cache

import pandas as pd

from ... import humangem, library, paths
from ...candidates import Candidate
from ...engines import supply as engine
from .. import trail_sources as sources
from ..trail import CannotTrace, Link
from ..trail_map import COMPOUND, LINK, REACTION_ARROW, RIGHT, THE_GENES_PROTEIN, Arrow, Box, Map, compounds_of, genes_on
from .common import in_the_model, plain, the_reaction
from .upstream import genes_listed, reaction_step

# What the method writes as `via` is a ChEBI number, which is not something a reader reads: it is cited as the record of the compound instead.
VIA_IS_NAMED = False
# CTD is cited as CTD, because this work read it from CTD's own files, and not through the Every Cure graph, which carries it too.
CTD = "ctd"
# The most records of one claim that a trail shows, strongest first.
MOST_RECORDS = 3
# A record that is not a tier of the table of parts (a keyword, a reaction, a pathway) is weaker than every tier.
WEAKER_THAN_EVERY_TIER = 8
# Tier 7 of the table is a record of CTD about the expression of the gene, and tier 6 one about the activity of the protein.
EXPRESSION_TIER = 7
# The table of parts keeps no more than this many characters of the pathway that UniProt gives, so a pathway of that length is cut where the table cut it, and a trail ends it at the last whole part.
THE_TABLE_CUTS_A_PATHWAY_AT = 120

# What each kind of record of UniProt says of the protein and the compound, and what a reader is told where the record does not say that the protein needs the compound.
UNIPROT_SAYS = {
    "cofactor_comment": ("is recorded in UniProt as needing the cofactor", ""),
    "cosubstrate_cofactor": ("has a reaction, recorded in UniProt, in which a cosubstrate or cofactor is", ""),
    "binding_ligand": ("is recorded in UniProt as binding", "the record is that the protein binds it, which does not say that it needs it"),
    "transported_substance": ("is recorded in UniProt as carrying", ""),
    "precursor_of_transported": ("is recorded in UniProt as carrying something that is made from", "the record is that it is a precursor of what the protein carries"),
    "activity_activator": ("is recorded in UniProt as having its activity raised by", "the record is that it raises the activity of the protein, which does not say that it needs it"),
    "activity_inhibitor": ("is recorded in UniProt as having its activity lowered by", "the record is that it lowers the activity of the protein, which does not say that it needs it"),
}
# The kinds of record of CTD: that the compound raises or lowers the expression of the gene, or the activity of the protein.
CTD_SAYS = {
    ("ctd_increase", "expression"): "is recorded in CTD as having its expression raised by",
    ("ctd_decrease", "expression"): "is recorded in CTD as having its expression lowered by",
    ("ctd_increase", "activity"): "is recorded in CTD as having its activity raised by",
    ("ctd_decrease", "activity"): "is recorded in CTD as having its activity lowered by",
}
CTD_ABOUT = {"expression": "the expression of the gene", "activity": "the activity of the protein"}
THE_KEYWORD_SAYS = "the keyword says that the protein binds it, which does not say that it needs it"
THE_RECORDS_CONFLICT = "the records disagree on whether it raises or lowers it, which does not say that the protein needs it"
WHAT_THE_CLAIM_IS = {
    "makes": "what a reaction of {gene} makes",
    "carries": "something that {gene} carries",
    "needs": "a cofactor that {gene} needs",
    "needs_or_carries": "something that {gene} needs as a cofactor, or carries",
    "both": "what a reaction of {gene} makes, and something that {gene} needs or carries",
    "binds": "something that would raise a substrate that a weakened {gene} is struggling to bind",
    "pathway": "made by a pathway that {gene} is in",
}
# The kinds of record that say what a claim says: a cofactor comment or a cosubstrate for a claim of a cofactor, a carried substance for a claim of carrying. A claim that is not here is said by every record it rests on.
SAYS_A_COFACTOR = frozenset({"cofactor_comment", "cosubstrate_cofactor"})
SAYS_A_CARRIED_SUBSTANCE = frozenset({"transported_substance", "transported"})
WHAT_SAYS_THE_CLAIM = {
    "needs": SAYS_A_COFACTOR,
    "carries": SAYS_A_CARRIED_SUBSTANCE,
    "needs_or_carries": SAYS_A_COFACTOR | SAYS_A_CARRIED_SUBSTANCE,
    "both": SAYS_A_COFACTOR | SAYS_A_CARRIED_SUBSTANCE,
}
# The families of record that each claim rests on, as `Piece.family` names them.
WHAT_EACH_CLAIM_RESTS_ON = {
    "makes": ("product", "pathway"),
    "carries": ("transported", "tier"),
    "needs": ("tier", "keyword"),
    "needs_or_carries": ("tier", "transported", "keyword"),
    "both": ("product", "pathway", "tier", "transported", "keyword"),
    "pathway": ("pathway",),
}
NO_RECORD_OF_ITS_OWN = "built from the metabolic model, protein databases and pathway annotation; no record of its own is kept for this pair"

TIER = re.compile(r"tier (?P<tier>\d+) (?P<kind>[a-z_]+) \((?P<compound>.*); (?P<how>experimental|non_experimental)\)(?P<conflict>; conflicting signs)?")
KEYWORD = re.compile(r"keyword (?P<keyword>.+)")
REACTION = re.compile(r"(?P<role>product|substrate|both) of (?P<equation>.+) \[(?P<direction>[a-z_-]+)\]")
TRANSPORTED = re.compile(r"transported: (?P<equation>.+)")
PATHWAY_END = re.compile(r"pathway end product: (?P<pathway>.+)")
KM = re.compile(r"Km: (?P<some>\d+)/(?P<every>\d+) disease missense (?P<where>.+) of the (?P<site>.+) site \(p=(?P<p>[^)]+)\)")
# Where a change lies, as the table writes it, and how a reader reads it: in the structure of the protein, or in its sequence.
KM_WHERE = (
    (re.compile(r"3-D within (?P<far>[\d.]+) A"), "lie within {far} angstroms of", "the binding site of {site}, in the three-dimensional structure of the protein"),
    (re.compile(r"within (?P<far>\d+) residues"), "lie within {far} residues of", "the binding site of {site}, in the sequence of the protein"),
)


@dataclass(frozen=True)
class Piece:
    """One record of the table of parts, as its notes write it."""

    family: str                 # `tier`, `keyword`, `product`, `transported`, `pathway` or `km`
    rank: int                   # how strong it is: the tier of the table (1 is the strongest), and a larger number for a record that is not a tier
    kind: str                   # for a tier, what the record is (`cofactor_comment`); for the others, the family or the role
    text: str                   # the compound, the keyword or the pathway as the source writes it
    by_experiment: bool = False
    conflicting: bool = False
    counts: tuple[int, int] = (0, 0)
    where: str = ""
    p: str = ""


@dataclass
class Found:
    """The steps found for a claim, the ChEBI numbers a record gave the compound, and what a reader is told beside the claim where the records do not say what it says."""

    links: list[Link] = field(default_factory=list)
    chebi: frozenset[str] = frozenset()
    reading: str = ""


def _piece(text: str) -> Piece | None:
    """One piece of the notes of a row, or nothing for a piece that no claim of the method rests on."""
    if found := TIER.fullmatch(text):
        return Piece("tier", int(found["tier"]), found["kind"], plain(found["compound"]), found["how"] == "experimental", bool(found["conflict"]))
    if found := KEYWORD.fullmatch(text):
        return Piece("keyword", WEAKER_THAN_EVERY_TIER, "keyword", plain(found["keyword"]))
    if found := REACTION.fullmatch(text):
        return None if found["role"] == "substrate" else Piece("product", WEAKER_THAN_EVERY_TIER, found["role"], "")
    if TRANSPORTED.fullmatch(text):
        return Piece("transported", WEAKER_THAN_EVERY_TIER, "transported", "")
    if found := PATHWAY_END.fullmatch(text):
        pathway = found["pathway"]
        return Piece("pathway", WEAKER_THAN_EVERY_TIER, "end product", plain(f"{pathway.rsplit(';', 1)[0]}; ..." if len(pathway) >= THE_TABLE_CUTS_A_PATHWAY_AT else pathway))
    if found := KM.fullmatch(text):
        return Piece("km", WEAKER_THAN_EVERY_TIER, "km", plain(found["site"]), counts=(int(found["some"]), int(found["every"])), where=found["where"], p=found["p"])
    return None


def pieces_of(note: str) -> list[Piece]:
    """The records that a row of the table of parts holds, from its notes, which join them with ` | `."""
    return [piece for piece in (_piece(text) for text in note.split(" | ")) if piece is not None]


@lru_cache(maxsize=1)
def _parts_of_item() -> dict[tuple[str, str], tuple[Piece, ...]]:
    """The records of the table of parts for each gene and item of the nutrient track, as the engine reads the table, strongest first, each once."""
    keys = library.key_of_entry(library.NUTRIENT)
    found: dict[tuple[str, str], set[Piece]] = defaultdict(set)
    for gene, rows in engine._parts().items():
        for row in rows:
            key = keys.get(row["entry"])
            if key is not None:
                found[(gene, key)].update(pieces_of(row["notes"]))
    return {key: tuple(sorted(pieces, key=lambda piece: (piece.rank, piece.family, piece.kind, piece.text, piece.where, piece.p, piece.by_experiment, piece.conflicting, piece.counts))) for key, pieces in sorted(found.items())}


@lru_cache(maxsize=1)
def _accession_of() -> dict[str, str]:
    """The UniProt accession of each gene, from the table of genes of this release."""
    frame = pd.read_csv(paths.LIBRARY / "gene_universe.csv", dtype=str, keep_default_na=False, usecols=["hgnc_symbol", "uniprot_acc"])
    return {symbol: accession for symbol, accession in zip(frame["hgnc_symbol"], frame["uniprot_acc"]) if accession}


def _in_uniprot(gene: str, says: str, end: str, note: str = "") -> Link | None:
    accession = _accession_of().get(gene)
    if accession is None:
        return None
    return Link(start=gene, says=says, end=end, source="uniprot", record=accession, url=sources.uniprot(accession), note=note)


def chebi_of(item: str, among: frozenset[str] = frozenset()) -> str:
    """The ChEBI number to cite for an item: the lowest of those the catalogue gives it, or of those among them that a record gave, and nothing where the catalogue gives none."""
    given = engine._chebi_of_item().get(item, frozenset())
    ids = (given & among) or given
    return min(ids, key=lambda identifier: int(identifier.split(":")[1])) if ids else ""


def chebi_entry(name: str, chebi: str) -> Link:
    """The step that cites a compound in the dictionary of small molecules: a record of ChEBI, whose address opens the compound."""
    return Link(start=name, says="is described in", end="ChEBI, the dictionary of small molecules", source="chebi", record=chebi, url=sources.chebi(chebi))


def in_chebi(item: str, name: str, among: frozenset[str] = frozenset()) -> list[Link]:
    """The step that cites the item itself in ChEBI. There is none for an item that has no ChEBI number."""
    chebi = chebi_of(item, among)
    return [chebi_entry(name, chebi)] if chebi else []


def _same_name(one: str, other: str) -> bool:
    return re.sub(r"[^a-z0-9]", "", one.lower()) == re.sub(r"[^a-z0-9]", "", other.lower())


def _offered_as(compound: str, name: str) -> str:
    """A compound as a source writes it, and the item that this release offers for it where the two names differ."""
    return name if not compound or _same_name(compound, name) else f"{compound}, for which this release offers {name}"


def _what_the_sentence_claims(candidate: Candidate, name: str) -> str:
    gene = candidate.gene
    sentences = {
        "both": f"{name} is both what a reaction of {gene} makes and something {gene} needs or carries",
        "needs_or_carries": f"{gene} needs {name} as a cofactor, or carries it",
        "makes": f"{name} is what a reaction of {gene} makes",
        "carries": f"{name} is something {gene} carries",
        "needs": f"{name} is a cofactor {gene} needs",
        "binds": f"{name} is something that would raise a substrate a weakened {gene} is struggling to bind",
        "pathway": f"{name} is made by a pathway {gene} is in",
    }
    for claim, sentence in sentences.items():
        if candidate.because == sentence:
            return claim
    raise CannotTrace(f"supply {candidate.grade}: {candidate.gene} / {candidate.item}: the sentence is not one of the method's: {candidate.because!r}")


def _made_by(candidate: Candidate) -> tuple[str, str] | None:
    """The reaction of the gene, in the model, that makes the item, and the compound it makes: the first reaction by the number of genes that can run it and then by identifier, among those that make a compound with a ChEBI number of the item."""
    model = humangem.read()
    for rid in sorted(model.gene_reactions.get(candidate.gene, ()), key=lambda found: (len(model.reactions[found].genes), found)):
        for species in sorted(model.reactions[rid].products):
            if model.metabolite_chebi.get(species) in candidate.chebi_ids:
                return rid, species
    return None


def _made_in_the_model(candidate: Candidate, name: str) -> Found:
    """The steps for a claim that a reaction of the gene, in the model, makes the item: the reaction that `_made_by` finds."""
    made = _made_by(candidate)
    if made is None:
        return Found()
    rid, species = made
    model = humangem.read()
    called = plain(model.metabolite_name.get(species) or "")
    said = name if not called or _same_name(called, name) else f"{name} (which the model calls {called})"
    return Found([reaction_step(candidate.gene, "makes", f"{said}, in {the_reaction(rid)}", rid, "the model and this release give the compound the same ChEBI number", genes_listed(rid))], frozenset({model.metabolite_chebi[species]}))


def _step_of(piece: Piece, gene: str, name: str) -> Link | None:
    """The step that a record of the table of parts makes: what UniProt or CTD records of the protein and the compound."""
    named = _offered_as(piece.text, name)
    if piece.family == "tier" and piece.kind in UNIPROT_SAYS:
        return _in_uniprot(gene, UNIPROT_SAYS[piece.kind][0], named, "shown by experiment" if piece.by_experiment else "not shown by experiment")
    if piece.family == "tier":
        about = "expression" if piece.rank == EXPRESSION_TIER else "activity"
        says = f"has records in CTD that disagree on whether its {about} is raised or lowered by" if piece.conflicting else CTD_SAYS.get((piece.kind, about))
        if says is None:
            return None
        return Link(start=gene, says=says, end=named, source=CTD, record=gene, url=sources.CTD_HOME, note="curated from the literature, for humans")
    if piece.family == "keyword":
        return _in_uniprot(gene, "has the UniProt keyword", named)
    if piece.family == "product":
        return _in_uniprot(gene, "has a reaction, recorded in UniProt, that makes", name)
    if piece.family == "transported":
        return _in_uniprot(gene, "is recorded in UniProt as carrying", name)
    if piece.family == "pathway":
        return _in_uniprot(gene, "is recorded in UniProt as a step of the pathway", f"'{piece.text}', which ends in {name}")
    return None


def _what_the_record_does_not_say(piece: Piece) -> str:
    """What a reader is told beside a claim of a cofactor where the strongest record does not say it: what the record is about instead."""
    if piece.conflicting:
        return THE_RECORDS_CONFLICT
    if piece.family == "tier" and piece.kind in UNIPROT_SAYS:
        return UNIPROT_SAYS[piece.kind][1]
    if piece.family == "tier":
        return f"the record is about {CTD_ABOUT['expression' if piece.rank == EXPRESSION_TIER else 'activity']}, which does not say that the protein needs it"
    return THE_KEYWORD_SAYS


def _records(candidate: Candidate, name: str, claim: str) -> Found:
    """The records behind a claim: the reaction of the model that makes the item where the claim is that it is made, then the records of the table of parts, those that say what the claim says first and the rest by strength."""
    found = _made_in_the_model(candidate, name) if claim in ("makes", "both") else Found()
    held = [piece for piece in _parts_of_item().get((candidate.gene, candidate.item), ()) if piece.family in WHAT_EACH_CLAIM_RESTS_ON[claim]]
    says = WHAT_SAYS_THE_CLAIM.get(claim)
    if claim == "carries":
        held = [piece for piece in held if piece.kind in says | {"precursor_of_transported"}]
    held.sort(key=lambda piece: (says is not None and piece.kind not in says, piece.rank))
    seen = {(link.says, link.end) for link in found.links}
    shown: list[Piece] = []
    for piece in held:
        step = _step_of(piece, candidate.gene, name)
        if len(found.links) >= MOST_RECORDS:
            break
        if step is not None and (step.says, step.end) not in seen:
            seen.add((step.says, step.end))
            found.links.append(step)
            shown.append(piece)
    if says is not None and shown and not any(piece.kind in says for piece in held):
        found.reading = _what_the_record_does_not_say(shown[0])
    return found


@lru_cache(maxsize=1)
def _pathways() -> tuple[dict[str, frozenset[str]], dict[str, frozenset[str]], dict[str, int], dict[str, str]]:
    """The pathways of Reactome that the method reads, as it reads them (only those about metabolism or transport): the pathways of each gene, those of each metabolite, the number of genes of each and its name."""
    genes = pd.read_csv(paths.NETWORKS / "reactome_gene_pathways.csv.gz", dtype=str, keep_default_na=False)
    metabolites = pd.read_csv(paths.NETWORKS / "reactome_metabolite_pathways.csv.gz", dtype=str, keep_default_na=False)
    genes = genes[genes["is_metabolic_or_transport"] == "1"]
    metabolites = metabolites[metabolites["pathway_id"].isin(set(genes["pathway_id"]))]
    of_gene = {gene: frozenset(found["pathway_id"]) for gene, found in genes.groupby("gene")}
    of_metabolite = {chebi: frozenset(found["pathway_id"]) for chebi, found in metabolites.groupby("chebi_id")}
    size = {pathway: int(count) for pathway, count in genes.groupby("pathway_id")["gene"].nunique().items()}
    return of_gene, of_metabolite, size, dict(zip(genes["pathway_id"], genes["pathway_name"]))


def _in_a_pathway(candidate: Candidate, name: str) -> list[Link]:
    """The pathways of Reactome that the gene is in and that include the compound, and have the number of genes the sentence gives: one is enough for the lead, and the lead stands on all of them."""
    said = re.fullmatch(re.escape(f"{name} takes part in a pathway of ") + r"(\d+)" + re.escape(f" genes that {candidate.gene} is in"), candidate.because)
    if said is None:
        raise CannotTrace(f"supply {candidate.grade}: {candidate.gene} / {candidate.item}: the sentence is not that of a pathway: {candidate.because!r}")
    n, chebi = int(said.group(1)), candidate.via
    if candidate.chebi_ids != {chebi} or chebi not in engine._chebi_of_item().get(candidate.item, frozenset()):
        raise CannotTrace(f"{candidate.item} is not the compound {chebi}")
    of_gene, of_metabolite, size, names = _pathways()
    reads_the_compound = len(of_metabolite.get(chebi, ())) <= engine.MAX_PATHWAYS_PER_METABOLITE and n <= engine.MAX_PATHWAY_GENES
    found = sorted(pathway for pathway in of_gene.get(candidate.gene, frozenset()) & of_metabolite.get(chebi, frozenset()) if size[pathway] == n and reads_the_compound)
    if not found:
        raise CannotTrace(f"{candidate.gene} is in no pathway of {n} genes that includes {chebi}")
    links: list[Link] = []
    for pathway in found:
        links.append(Link(
            start=candidate.gene, says="is a gene of the pathway", end=f"'{names[pathway]}', which has {n} {'gene' if n == 1 else 'genes'}", source="reactome", record=pathway, url=sources.reactome(pathway),
            note="the number of genes is as this release's table counts them, and the page of the pathway may count more",
        ))
        links.append(Link(
            start=f"The pathway '{names[pathway]}'", says="includes the compound", end=name, source="reactome", record=pathway, url=sources.reactome(pathway), note="Reactome lists the compound by its entry in ChEBI, which is cited below",
        ))
    return links + in_chebi(candidate.item, name, candidate.chebi_ids)


def _next_to_a_binding_site(candidate: Candidate, name: str) -> Found:
    """The method's own count, kept in the table of parts, of the disease-causing changes of the protein that lie near the binding site of the compound."""
    found = Found()
    for piece in _parts_of_item().get((candidate.gene, candidate.item), ()):
        if piece.family != "km" or len(found.links) >= MOST_RECORDS:
            continue
        for place, says, end in KM_WHERE:
            if where := place.search(piece.where):
                some, every = piece.counts
                found.links.append(Link(
                    start=f"{some} of the {every} disease-causing missense changes of {candidate.gene}", says=says.format(**where.groupdict()), end=end.format(site=_offered_as(piece.text, name)),
                    note=f"p = {piece.p}, by this work's test of whether they lie there more often than chance would give",
                ))
                break
    return found


def trace(candidate: Candidate) -> list[Link]:
    """The steps from the gene to the item: the records of the claim the sentence makes, the ChEBI entry of the item, and where the records do not say what the claim says, the method's own reading of them."""
    name = library.items(candidate.track)[candidate.item].name
    if candidate.via:
        return _in_a_pathway(candidate, name)
    claim = _what_the_sentence_claims(candidate, name)
    found = _next_to_a_binding_site(candidate, name) if claim == "binds" else _records(candidate, name, claim)
    if not found.links:
        listed = Link(
            start="The tables of what each gene makes, needs or carries", says="list", end=f"{name} as {WHAT_THE_CLAIM_IS[claim].format(gene=candidate.gene)}", note=NO_RECORD_OF_ITS_OWN,
        )
        return [listed, *in_chebi(candidate.item, name, candidate.chebi_ids)]
    links = [*found.links, *in_chebi(candidate.item, name, found.chebi)]
    if found.reading:
        links.append(Link(start=name, says="is taken to be", end=WHAT_THE_CLAIM_IS[claim].format(gene=candidate.gene), note=found.reading))
    return links


def picture(candidate: Candidate, links: tuple[Link, ...]) -> Map | None:
    """The map of a reaction of the gene that makes the item: what it takes, the gene's protein, and the compound it makes, which the nutrient is. None where the reason is not that a reaction of the model makes the item.

    The nutrient and the compound are one and the same thing, so the link between them says that the nutrient can be given in its place.
    """
    made = _made_by(candidate) if links[0].source == "human_gem" else None
    if made is None:
        return None
    rid, species = made
    takes = compounds_of(rid, "substrates")
    boxes = ((Box(COMPOUND, takes),) if takes else ()) + (Box(THE_GENES_PROTEIN, candidate.gene, "this gene's enzyme"), Box(COMPOUND, plain(humangem.read().metabolite_name[species]), "what the reaction makes"))
    arrows = ((Arrow(REACTION_ARROW, genes_on(rid, {candidate.gene}), RIGHT, in_the_model(rid)),) if takes else ()) + (Arrow(REACTION_ARROW, "", RIGHT, in_the_model(rid)),)
    return Map(RIGHT, Arrow(LINK, "can be given in its place"), boxes, arrows)
