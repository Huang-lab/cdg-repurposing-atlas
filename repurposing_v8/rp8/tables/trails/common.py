#!/usr/bin/env python3
"""What the builders of trails share: a drug's recorded action on a protein with its identifiers, and the direction a disease needs.

Five methods end in the same step: a drug is recorded as acting on a protein (`target`, `suppressor`, `proximity`, `upstream`, `rescue`). The sentence of each says it the same way, from `pharmacology.Record`,
which keeps what ChEMBL wrote about the action and nothing that identifies the record. The identifiers are in the table that `pharmacology` read, and this module reads that table again to find them, with the same
filters, so that the record a trail cites is the record the lead was made from.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from functools import lru_cache

import pandas as pd

from ... import humangem, library, paths, pharmacology as pharm, relations
from ...candidates import Candidate
from .. import trail_sources as sources
from ..trail import CannotTrace, Link
from ..trail_map import plain

DIRECTION_NOTE = "from this release's table of genes"
UNNAMED_REACTION = "a reaction that the model gives no name"
# The reactions that this project added to Human-GEM, which the public model does not have, are the ones whose code starts with this.
THIS_PROJECTS_OWN_REACTIONS = "MCX_"
ADDED_BY_THIS_PROJECT = "this reaction is not in the public Human-GEM; this project added it"
THE_DISEASE_IS = {
    "LoF": "a loss of the protein's function",
    "GoF": "a gain of the protein's function",
    "mixed": "a change that goes one way or the other, depending on the variant",
}


def in_the_model(identifier: str) -> str:
    """The identifier of a reaction or a compound as Human-GEM writes it, without the `R_` or `M_` that the file format puts in front of it. It is the one form that every step of the model is cited by."""
    return identifier.removeprefix("R_").removeprefix("M_")


def notes(*pieces: str) -> str:
    """The pieces of a note that there is something to say in, one after the other."""
    return "; ".join(piece for piece in pieces if piece)


def added_by_this_project(rid: str) -> str:
    """What a note says of a reaction that this project added to the model, and nothing of any other."""
    return ADDED_BY_THIS_PROJECT if in_the_model(rid).startswith(THIS_PROJECTS_OWN_REACTIONS) else ""


def name_of_reaction(rid: str) -> str:
    """The name the model gives a reaction, or nothing where it gives none or gives its own code, which is not a name that any reader reads (139 of its 7,965 reactions are named by their code)."""
    name = plain(humangem.read().reactions[rid].name)
    return "" if name == in_the_model(rid) else name


def the_reaction(rid: str) -> str:
    """The reaction in words, as the model names it: `the reaction 'name'`, or `a reaction that the model gives no name`. The code of the reaction is the record of the step, in the table that can be downloaded."""
    name = name_of_reaction(rid)
    return f"the reaction '{name}'" if name else UNNAMED_REACTION


@dataclass(frozen=True)
class Mechanism:
    """One mechanism ChEMBL records for a drug on a protein."""

    molecule: str      # the ChEMBL identifier of the compound
    target: str        # the ChEMBL identifier of what it acts on
    action: str        # the recorded action, as ChEMBL writes it
    note: str          # the mechanism in ChEMBL's words


def mechanism_note(mechanism: "Mechanism") -> str:
    """What a reader is told beside a drug's recorded action: ChEMBL's own words for the mechanism. The identifier of the target is the record's, and the address of the record opens it."""
    return f"ChEMBL writes the mechanism as: {mechanism.note}"


@lru_cache(maxsize=1)
def mechanisms() -> dict[tuple[str, str], tuple[Mechanism, ...]]:
    """Every mechanism of a drug of the catalogue, by (gene, item), in the order of the table, read with the filters `pharmacology` reads it with."""
    frame = pd.read_csv(paths.NETWORKS / "chembl_mechanisms.csv.gz", dtype=str, keep_default_na=False)
    keys = library.key_of_entry(library.DRUG)
    borrowing = library.entries_that_borrow()
    out: dict[tuple[str, str], list[Mechanism]] = {}
    for row in frame.itertuples(index=False):
        key = keys.get(row.therapeutic_id)
        if key is None or row.therapeutic_id in borrowing:
            continue
        out.setdefault((row.gene, key), []).append(Mechanism(row.molecule_chembl_id, row.target_chembl_id, row.action_type.strip().upper(), row.mechanism_of_action))
    return {key: tuple(found) for key, found in out.items()}


def the_record_of(candidate: Candidate, protein: str) -> tuple[pharm.Record, Mechanism]:
    """The record of the lead's drug on a protein that its sentence names: the one whose mechanism the sentence quotes, and the identifiers of that mechanism in ChEMBL.

    A lead whose item is on both catalogues is kept on the nutrient track (`library.one_track`), so the drug's key is compared as the key of that one track.
    """
    for record in pharm.records().get(protein, ()):
        if library.one_track(library.DRUG, record.item) != (candidate.track, candidate.item) or f"({record.note})" not in candidate.because:
            continue
        for mechanism in mechanisms().get((protein, record.item), ()):
            if mechanism.action == record.action and mechanism.note == record.note:
                return record, mechanism
    raise CannotTrace(f"no record of ChEMBL on {protein} matches the sentence of {candidate.gene} / {candidate.item}")


def drug_acts_on(candidate: Candidate, protein: str, said_as: str | None = None) -> Link:
    """The step that says the drug is recorded as acting on a protein, from the record the sentence of the lead quotes. `said_as` is for the one lead whose sentence says it otherwise."""
    record, mechanism = the_record_of(candidate, protein)
    return Link(
        start=pharm.name(record.item), says=said_as or f"is recorded as {pharm.acting(record)}", end=protein,
        source="chembl", record=mechanism.molecule, url=sources.chembl(mechanism.molecule),
        note=mechanism_note(mechanism),
    )


def the_disease_needs(gene: str) -> Link:
    """The step that is the method's own: what the disease of the gene is taken to be, which is what decides the way round a drug has to act."""
    direction = pharm.directions().get(gene)
    if direction not in THE_DISEASE_IS:
        raise CannotTrace(f"{gene} has no direction recorded that a trail can name")
    return Link(start=f"The disease of {gene}", says="is taken to be", end=THE_DISEASE_IS[direction], note=DIRECTION_NOTE)


def direction_not_judged() -> Link:
    """The step that is the method's own and says what the sentence says of a lead whose direction was not judged: it may help or harm."""
    return Link(start="The direction the drug works in", says="is not judged for this kind of lead", end="so it may help or harm")


@dataclass(frozen=True)
class PathwayEdge:
    """One edge of the curated pathway: the first protein switches the second on (`sign` 1) or off (-1), and who recorded it."""

    sign: int
    effort: int                    # how many sources and references together curate it
    references: int
    resources: tuple[str, ...]


@lru_cache(maxsize=1)
def pathway_edges() -> dict[tuple[str, str], tuple[PathwayEdge, ...]]:
    """The edges `pharmacology.signed_edges` reads, with the resources and references of each, read from the same table with the same filters."""
    frame = pd.read_csv(paths.NETWORKS / "omnipath_directed_human.csv.gz", dtype=str, keep_default_na=False)
    out: dict[tuple[str, str], list[PathwayEdge]] = {}
    for row in frame.itertuples(index=False):
        if row.is_curated_core != "1" or int(row.curation_effort) < pharm.MIN_CURATION or row.sign not in ("1", "-1") or row.source_gene == row.target_gene:
            continue
        out.setdefault((row.source_gene, row.target_gene), []).append(PathwayEdge(int(row.sign), int(row.curation_effort), int(row.n_refs), tuple(r for r in row.sources.split(";") if r)))
    return {pair: tuple(found) for pair, found in out.items()}


def _resources(names: tuple[str, ...]) -> str:
    shown = ", ".join(names[:4]) + (f" and {len(names) - 4} more" if len(names) > 4 else "")
    return shown


def switches(source: str, target: str, sign: int) -> Link:
    """The step that says one protein switches another on or off in the curated pathway, from the edge that has that sign (the best curated one where the table holds two)."""
    found = [edge for edge in pathway_edges().get((source, target), ()) if edge.sign == sign]
    if not found:
        raise CannotTrace(f"the curated pathway has no edge from {source} to {target} with the sign {sign}")
    edge = max(found, key=lambda e: (e.effort, e.references))
    return Link(
        start=source, says="switches on" if sign > 0 else "switches off", end=target, source="omnipath", record=f"{source} to {target}", url=sources.omnipath(source, target),
        note=f"recorded in the curated pathway by {_resources(edge.resources)}, with {edge.references} reference{'' if edge.references == 1 else 's'}",
    )


def binds(one: str, other: str) -> tuple[Link, int]:
    """The step that says two proteins are seen to bind in experiments, and the experimental score of the interaction network that the method read (out of 1000)."""
    score = dict(pharm.bound().get(one, ())).get(other)
    if score is None:
        raise CannotTrace(f"{one} and {other} are not bound at the score the methods read")
    link = Link(
        start=one, says="binds", end=other, source="string", record=f"{one} and {other}", url=sources.string_pair(one, other),
        note=f"the experimental score of the interaction network is {score / 1000:.2f} of 1",
    )
    return link, score


@lru_cache(maxsize=1)
def _mechanisms_on_each_protein() -> dict[str, tuple[tuple[str, Mechanism], ...]]:
    out: dict[str, list[tuple[str, Mechanism]]] = {}
    for (gene, key), found in mechanisms().items():
        out.setdefault(gene, []).extend((key, mechanism) for mechanism in found)
    return {gene: tuple(found) for gene, found in out.items()}


def drug_acts_in_any_way(candidate: Candidate, protein: str) -> Link:
    """The step that says a drug is recorded as acting on a protein, whatever it does to it, from the first mechanism ChEMBL records: for the leads whose direction is not judged.

    The drug is found as the lead's item is, through the one track it is kept on (`library.one_track`), so an item that is on both catalogues is the same drug here as in the sentence.
    """
    for key, mechanism in _mechanisms_on_each_protein().get(protein, ()):
        if library.one_track(library.DRUG, key) == (candidate.track, candidate.item):
            return Link(
                start=pharm.name(key), says="is recorded as acting on", end=protein, source="chembl", record=mechanism.molecule, url=sources.chembl(mechanism.molecule),
                note=mechanism_note(mechanism),
            )
    raise CannotTrace(f"no mechanism of ChEMBL puts {candidate.item} on {protein}")


@lru_cache(maxsize=1)
def _complexes() -> tuple[tuple[str, str, int, frozenset[str]], ...]:
    """The complexes of the Complex Portal of a size where co-membership says something (`relations.MAX_COMPLEX_MEMBERS`), as (identifier, name, members, genes)."""
    frame = pd.read_csv(paths.NETWORKS / "complexportal_human.csv.gz", dtype=str, keep_default_na=False)
    out = []
    for row in frame.itertuples(index=False):
        size = int(row.n_uniprot) if str(row.n_uniprot).isdigit() else 99
        if size <= relations.MAX_COMPLEX_MEMBERS:
            out.append((row.complex_id, row.complex_name, size, frozenset(g.strip() for g in row.genes.split(";") if g.strip())))
    return tuple(out)


def same_complex(gene: str, partner: str) -> Link:
    """The step that says two genes' proteins are in one complex, from the smallest complex of the Complex Portal that has both (the first by identifier where two are as small)."""
    found = sorted(((size, identifier, name) for identifier, name, size, genes in _complexes() if gene in genes and partner in genes))
    if not found:
        raise CannotTrace(f"no small complex of the Complex Portal has both {gene} and {partner}")
    size, identifier, name = found[0]
    return Link(start=gene, says="is in the same complex as", end=partner, source="complex_portal", record=identifier, url=sources.complex_portal(identifier), note=f"{name}, which has {size} members")


@lru_cache(maxsize=1)
def _family_of_each_pair() -> dict[tuple[str, str], tuple[str, str]]:
    frame = pd.read_csv(paths.NETWORKS / "hgnc_paralog_pairs.csv.gz", dtype=str, keep_default_na=False)
    out: dict[tuple[str, str], tuple[str, str]] = {}
    for row in frame.itertuples(index=False):
        if row.gene_a and row.gene_b and row.gene_a != row.gene_b:
            for pair in ((row.gene_a, row.gene_b), (row.gene_b, row.gene_a)):
                out.setdefault(pair, (row.group_id, row.group_name))
    return out


def _in_names(reason: str, gene: str, partner: str) -> str:
    """The reason `relations` gives for a pair, said with the two genes' names instead of 'the backup' and 'the gene'."""
    return reason.replace("the backup", partner).replace("of the gene's", f"of {gene}'s").replace("of the gene", f"of {gene}")


def close_relative(gene: str, partner: str) -> Link:
    """The step that says one gene is a close relative of another, which is how `relations` grades a backup that stands in or partly covers (`P1`, `P2`), with the reason it gives.

    The record is the one that carries the relation: the reaction that either gene can run in the metabolic model, the family that HGNC puts both in, or the protein entry that lists both.
    """
    backup = relations.grade(gene, partner)
    if backup is None or backup.grade not in ("P1", "P2"):
        raise CannotTrace(f"{partner} is not graded as a close relative of {gene}")
    reaction = re.search(r"for example (\S+)\)", backup.because)
    if "metabolic model" in backup.because and reaction:
        code = reaction.group(1)
        return Link(start=gene, says="is a close relative of", end=partner, source="human_gem", record=in_the_model(code), url=sources.HUMAN_GEM, note=backup.because.replace(code, in_the_model(code)))
    family = _family_of_each_pair().get((gene, partner))
    if family:
        return Link(start=gene, says="is a close relative of", end=partner, source="hgnc_group", record=family[0], url=sources.hgnc_group(family[0]), note=f"both are in the family {family[1]}; {_in_names(backup.because, gene, partner)}")
    frame = pd.read_csv(paths.NETWORKS / "uniprot_human_reviewed.csv.gz", dtype=str, keep_default_na=False)
    entries = [row.uniprot_acc for row in frame.itertuples(index=False) if gene in row.gene_primary.split(";") and partner in row.gene_primary.split(";")]
    if entries:
        return Link(start=gene, says="is a close relative of", end=partner, source="uniprot", record=entries[0], url=sources.uniprot(entries[0]), note=_in_names(backup.because, gene, partner))
    raise CannotTrace(f"no record carries the relation of {gene} and {partner}: {backup.because}")
