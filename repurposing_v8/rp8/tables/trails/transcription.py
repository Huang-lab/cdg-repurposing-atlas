#!/usr/bin/env python3
"""The trail behind a lead that raises a gene: how the gene that is raised is related to the broken one, where it is another gene, and the measurement that the drug raises it.

A lead of this method (`engines/transcription.py`) says that a drug raises the amount of a gene in cells, in so many studies, and that the gene is either the broken gene itself or one that can cover for it.
The steps are the two things the sentence rests on, in the order that leads from the gene to the drug:

1. **How the stand-in is related to the broken gene** (only where the drug raises another gene). The sentence gives the reason, which the package's record of backups (`relations.grade`) writes, and the step cites
   the record that the reason is made of, where the reason names one or one can be found from it: the reaction of Human-GEM that either protein can run on its own, the entry of UniProt that lists the two as one
   protein or that holds the enzyme numbers, the gene group of HGNC that the two belong to. Where no such record can be found (a gene symbol that two reviewed entries share, a family that only UniProt names and
   whose entry cannot be told apart), the step is the method's own and carries the reason as the note, which is what it is: the method compared two records and nobody recorded the result.
2. **The measurement** (a record of LINCS, of the Gene Expression Omnibus, or of both): the drug raises the messenger RNA of the gene. The sentence says in how many studies and from which sources, and the table that
   the method read keeps, for each drug and gene, a count of studies and the source of each count, and no identifier of any one study. So the step cannot cite a study. It cites the source, the identifier of the drug
   that the table gives (which is the drug's identifier in ChEMBL, and is how the table names the group of studies of that drug), and the address of the resource, because neither source has a page for one record.
   The note says so: the studies are counted, not listed. Where both sources count studies there is one step for each, with its own count and the total of the sentence beside it.

**What is not repeated.** The sentence ends with what the measurement is not (a change in messenger RNA in cancer cell lines, several steps from more working protein), and the explorer shows that once
beside the whole lead, so no step carries it. A step says where the study was made as little as the source says it: LINCS measured cell lines, and the studies of the Gene Expression Omnibus are said to be in cells,
because the table does not say more than that. The note names the source in words, as the sentence does (the table writes it `LINCS_consensus` or `GEO_drug`, which a reader is never shown).

**The trail is found again from the lead, and checked against its sentence.** The drug is the one whose identifier, in the order the method looks at them, gives the lead's strength and says what the sentence says:
the gene that is raised, the number of studies and, where the lead is for the gene itself, the sources. The counts of the two sources are read again from the table and must add up to the method's own total,
and a lead for the gene itself is T1 where two sources count studies of the drug and T2 where one does, or no trail is made. The stand-in is the gene the lead names as `via`, its grade must be the one the record
of backups gives it (P1 for T3, P2 for T4), and the reason is the record of backups' own, which the sentence must contain as it was written.
"""
from __future__ import annotations

import re
from collections import defaultdict
from collections.abc import Callable
from functools import lru_cache

import pandas as pd

from ... import humangem, library, paths, relations
from ...candidates import Candidate
from ...engines import transcription as engine
from .. import trail_sources as sources
from ..trail import CannotTrace, Link
from ..trail_map import LINK, Arrow, Map, run_by_either
from .common import added_by_this_project, in_the_model, notes, the_reaction

# What the table of signatures calls each source of its counts, and how a step names it: the key of `trail_sources`, the address of the resource, where the measurements were made, and the source in words.
THE_SOURCES = {
    "GEO_drug": ("geo", sources.GEO, "in cells", "the drug studies of the Gene Expression Omnibus"),
    "LINCS_consensus": ("lincs", sources.LINCS, "in cell lines", "the LINCS consensus signatures"),
}
# The grade of a backup that each grade of this method stands on, for the grades that raise another gene.
THE_BACKUP_OF = {"T3": "P1", "T4": "P2"}


@lru_cache(maxsize=1)
def _studies_by_source() -> dict[tuple[str, str], dict[str, int]]:
    """For each gene and drug that the table says the drug raises, how many studies each source counts, read as the method reads the table: the rows that say `up`, with at least the studies a lead needs."""
    frame = pd.read_csv(paths.ENGINE_CACHES / "perturbation_signatures.csv.gz", dtype=str, keep_default_na=False, usecols=["source", "group_key", "direction", "gene", "n_studies"])
    frame = frame[(frame["direction"] == "up") & (frame["n_studies"].astype(int) >= engine.MIN_STUDIES)]
    out: dict[tuple[str, str], dict[str, int]] = defaultdict(dict)
    for row in frame.itertuples(index=False):
        counts = out[(row.gene, row.group_key)]
        counts[row.source] = counts.get(row.source, 0) + int(row.n_studies)
    return dict(out)


@lru_cache(maxsize=None)
def _drugs_that_raise(gene: str) -> dict[tuple[str, str], tuple[str, ...]]:
    """The identifiers of the drugs that the table says raise a gene, by the item of the catalogue each is, in the order the method looks at them."""
    raises, _lowers = engine._signatures()
    of_group = engine._item_of_drug_group()
    out: dict[tuple[str, str], list[str]] = defaultdict(list)
    for group in sorted(raises.get(gene, {})):
        key = of_group.get(group)
        if key is not None:
            out[library.one_track(library.DRUG, key)].append(group)
    return {item: tuple(groups) for item, groups in out.items()}


def _how_many(this: int, of: int) -> str:
    """The studies of one source, said as the sentence says them where the source counts them all, and as a part of the sentence's total where the other source counts some."""
    return engine._studies(of) if this == of else f"{this} of the {engine._studies(of)}"


def _sentence(name: str, gene: str, target: str, studies: int, found: frozenset[str], reason: str) -> str:
    """The sentence of a lead as the method writes it: the drug, the gene that is raised, the studies and, for the gene itself, the sources, or for a stand-in the reason it stands in, and what the measurement is not."""
    head = f"{name} raises the amount of {target} in cells"
    if target == gene:
        return f"{head}, in {engine._studies(studies)} ({' and '.join(sorted(found))}); {engine.CAVEAT}"
    return f"{head} in {engine._studies(studies)}, and {target} can cover for {gene} because {reason}; {engine.CAVEAT}"


def _the_drug(candidate: Candidate, target: str, name: str, reason: str) -> tuple[str, int, frozenset[str]]:
    """The identifier of the drug that the lead is made from, with the studies and the sources the table gives for it: the first, in the order the method looks at them, that gives the lead's strength and whose
    sentence is the lead's."""
    raises, lowers = engine._signatures()
    for group in _drugs_that_raise(target).get((candidate.track, candidate.item), ()):
        found, studies, human = raises[target][group]
        if group not in lowers.get(candidate.gene, set()) and engine._weight(studies, human) == candidate.strength and candidate.because == _sentence(name, candidate.gene, target, studies, found, reason):
            return group, studies, found
    raise CannotTrace(f"transcription {candidate.grade}: {candidate.gene} / {candidate.item}: no drug that raises {target} gives the lead's strength and the sentence it has")


def _measurement(candidate: Candidate, target: str, reason: str) -> list[Link]:
    """The step of each source that counts studies of the drug raising the gene `target`, with the studies of that source and where the sentence's total is more, the total."""
    name = library.items(candidate.track)[candidate.item].name
    group, studies, found = _the_drug(candidate, target, name, reason)
    counts = _studies_by_source()[(target, group)]
    if set(counts) != set(found) or sum(counts.values()) != studies or not set(counts) <= set(THE_SOURCES) or not re.fullmatch(r"CHEMBL[0-9]+", group):
        raise CannotTrace(f"transcription {candidate.grade}: {candidate.gene} / {candidate.item}: the counts of the sources of {group} do not add up to the lead's {studies}")
    return [
        Link(start=name, says="raises the messenger RNA of", end=f"{target} {THE_SOURCES[source][2]}", source=THE_SOURCES[source][0], record=group, url=THE_SOURCES[source][1],
             note=f"{_how_many(counts[source], studies)}, in {THE_SOURCES[source][3]}; the studies are counted, not listed")
        for source in sorted(counts)
    ]


@lru_cache(maxsize=1)
def _entries_of_proteins() -> dict[str, tuple[str, ...]]:
    """The accessions of the reviewed protein entries of UniProt that name a gene, by gene symbol: an entry that lists two or three genes (the copies of one) is the entry of each of them."""
    frame = pd.read_csv(paths.NETWORKS / "uniprot_human_reviewed.csv.gz", dtype=str, keep_default_na=False, usecols=["uniprot_acc", "gene_primary"])
    out: dict[str, set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        for symbol in (part.strip() for part in row.gene_primary.split(";")):
            if symbol:
                out[symbol].add(row.uniprot_acc)
    return {symbol: tuple(sorted(accessions)) for symbol, accessions in out.items()}


def _entry_of(symbol: str) -> str:
    """The accession of the one reviewed entry of UniProt that names the gene, or nothing where it names none or where two entries do and the symbol cannot say which is meant."""
    found = _entries_of_proteins().get(symbol, ())
    return found[0] if len(found) == 1 else ""


@lru_cache(maxsize=1)
def _gene_groups_of_pairs() -> dict[frozenset[str], tuple[str, str]]:
    """The gene group of HGNC that each pair of genes in one family is in, as (the number of the group, its name), from the table of pairs that `relations` reads. A pair is in one group."""
    frame = pd.read_csv(paths.NETWORKS / "hgnc_paralog_pairs.csv.gz", dtype=str, keep_default_na=False, usecols=["gene_a", "gene_b", "group_id", "group_name"])
    return {frozenset((row.gene_a, row.gene_b)): (row.group_id, row.group_name) for row in frame.itertuples(index=False)}


def _by_a_reaction(gene: str, backup: str, found: re.Match) -> Link:
    """Either protein can run a reaction of the model on its own: the reaction the reason gives as its example, which the model must give as it says."""
    model = humangem.read()
    shared = model.substitutable(gene, backup)
    rid = sorted(shared)[0] if shared else ""
    if (len(shared), rid) != (int(found[1]), found[2]):
        raise CannotTrace(f"{gene} / {backup}: the reactions that either protein can run on its own in the model are not those of the reason")
    often = f"{len(shared)} such {'reaction' if len(shared) == 1 else 'reactions'} in the metabolic model, for example this one"
    return Link(start=f"Either {gene} or {backup}", says="can run", end=f"{the_reaction(rid)}, on its own", source="human_gem", record=in_the_model(rid), url=sources.HUMAN_GEM, note=notes(often, added_by_this_project(rid)))


def _by_one_entry(gene: str, backup: str, found: re.Match) -> Link | None:
    """The two genes are listed under one reviewed entry of UniProt."""
    entries = sorted(set(_entries_of_proteins().get(gene, ())) & set(_entries_of_proteins().get(backup, ())))
    if not entries:
        return None
    return Link(start=f"{gene} and {backup}", says="are listed together as", end="one protein entry", source="uniprot", record=entries[0], url=sources.uniprot(entries[0]), note="UniProt lists both gene names under one reviewed entry")


def _by_every_activity(gene: str, backup: str, found: re.Match) -> Link | None:
    """The backup's entry of UniProt records every enzyme number that the gene's does."""
    if not _entry_of(backup):
        return None
    return Link(start=backup, says="has every enzyme activity recorded for", end=gene, source="uniprot", record=_entry_of(backup), url=sources.uniprot(_entry_of(backup)),
                note=f"enzyme numbers {found[1]}, as UniProt records them for the two proteins")


def _by_some_activities(gene: str, backup: str, found: re.Match) -> Link | None:
    """The backup's entry of UniProt records some of the enzyme numbers that the gene's does."""
    if not _entry_of(backup):
        return None
    return Link(start=backup, says=f"has {found[1]} of the {found[2]} enzyme activities recorded for", end=gene, source="uniprot", record=_entry_of(backup), url=sources.uniprot(_entry_of(backup)),
                note=f"the enzyme numbers they share: {found[3]}")


def _by_a_family(gene: str, backup: str, found: re.Match) -> Link | None:
    """The two are close relatives of one family: the gene group of HGNC that the pair is in, or else the family that UniProt names for both."""
    alike = f"their sequences are alike in {found[1]} of every 100 amino acids"
    group = _gene_groups_of_pairs().get(frozenset((gene, backup)))
    if group and backup in relations.family_of(gene):
        return Link(start=f"{gene} and {backup}", says="are close relatives, in the same gene group", end=f"'{group[1]}'", source="hgnc_group", record=group[0], url=sources.hgnc_group(group[0]), note=alike)
    families = relations._enzyme_activities()[2]
    if families.get(gene) and families.get(gene) == families.get(backup) and _entry_of(backup):
        return Link(start=f"{gene} and {backup}", says="are close relatives, in the same protein family", end=f"'{families[gene]}'", source="uniprot", record=_entry_of(backup), url=sources.uniprot(_entry_of(backup)), note=alike)
    return None


# What `relations.grade` writes as the reason, for each kind of reason that a grade of this method stands on, and the step that cites the record it is made of.
THE_REASONS: tuple[tuple[re.Pattern, Callable[[str, str, re.Match], Link | None]], ...] = (
    (re.compile(r"either protein can run the same reaction on its own \((\d+) in the metabolic model, for example (\S+)\)"), _by_a_reaction),
    (re.compile(re.escape("the two are listed as one protein entry")), _by_one_entry),
    (re.compile(r"the backup has every enzyme activity of the gene \((.+)\)"), _by_every_activity),
    (re.compile(r"the backup has (\d+) of the gene's (\d+) enzyme activities \((.+)\)"), _by_some_activities),
    (re.compile(r"close relatives of the same family, alike in (\d+) of every 100 amino acids"), _by_a_family),
)


@lru_cache(maxsize=None)
def _grade(gene: str, backup: str) -> relations.Backup | None:
    return relations.grade(gene, backup)


@lru_cache(maxsize=None)
def _related(gene: str, backup: str, reason: str) -> Link:
    """The step that says how the stand-in is related to the broken gene, from the reason that the record of backups gives for the pair: the record the reason is made of, or the method's own step where none is found."""
    for pattern, cite in THE_REASONS:
        if found := pattern.fullmatch(reason):
            return cite(gene, backup, found) or Link(start=backup, says="can cover for", end=gene, note=reason)
    raise CannotTrace(f"{gene} / {backup}: the reason {reason!r} is not one that a grade of this method stands on")


def trace(candidate: Candidate) -> list[Link]:
    """The steps from the gene to the drug: how the stand-in is related to it, where the drug raises another gene, and the measurement that the drug raises the gene that is raised."""
    if candidate.grade in ("T1", "T2"):
        if candidate.via:
            raise CannotTrace(f"transcription {candidate.grade}: {candidate.gene} / {candidate.item}: a lead for the gene itself went through {candidate.via}")
        steps = _measurement(candidate, candidate.gene, "")
        if (candidate.grade == "T1") != (len(steps) == 2):
            raise CannotTrace(f"transcription {candidate.grade}: {candidate.gene} / {candidate.item}: a lead is T1 where two sources count studies of the drug and T2 where one does, and {len(steps)} do")
        return steps
    if candidate.grade not in THE_BACKUP_OF:
        raise CannotTrace(f"transcription {candidate.grade}: a grade of this method is one of T1, T2, T3 and T4")
    backup = candidate.via
    relation = _grade(candidate.gene, backup)
    if relation is None or relation.grade != THE_BACKUP_OF[candidate.grade]:
        raise CannotTrace(f"transcription {candidate.grade}: {candidate.gene} / {candidate.item}: {backup} is not a backup of the grade the lead says")
    return [_related(candidate.gene, backup, relation.because), *_measurement(candidate, backup, relation.because)]


def picture(candidate: Candidate, links: tuple[Link, ...]) -> Map | None:
    """The map of a stand-in that runs the reaction: the drug raising the stand-in, the reaction both can run, and the gene. None where the stand-in is not related to the gene by a reaction of the model, or the drug raises the gene itself."""
    if candidate.grade in ("T1", "T2") or links[0].source != "human_gem":
        return None
    return run_by_either(candidate.gene, candidate.via, links[0].record, Arrow(LINK, "raises"), "may stand in for it")
