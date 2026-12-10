#!/usr/bin/env python3
"""The trail behind a lead: the records, one after the other, that lead from the gene to the thing a method proposes for it.

A lead already carries a sentence that says why it was proposed (`Candidate.because`). The sentence is true, but it is one run-on line, it names no record, and a reader who wants to check it has nowhere
to go. A trail is the same reasoning taken apart: one **step** for each thing the reasoning rests on, and for each step that is a record, the source it comes from, the identifier the source gives it and an
address that opens it. A step that is the method's own (the direction a disease needs, say) is marked as such and carries no record, because nobody recorded it: the method worked it out.

**One trail for each reason.** Two methods that propose the same thing for the same gene make one lead with two reasons (`candidates.merge`), and each reason has its own trail, in the order the sentence of the lead
gives them. A reason that a rule removed while the lead stood on another is not in the lead and has no trail in it.

**A trail is made from the same data as the sentence, and checked against it.** The methods are frozen, so a trail is not written by the method. It is worked out again from the lead (the gene, the item,
and where the reasoning went through, `via`) and the tables the method read, by one small builder for each method (`trails/`). `check` then holds every trail to its lead: the gene, the item and every
place the reasoning went through are named in the steps, and at least one step is a record. The tests of each builder hold it to its sentence further, method by method (the numbers, the records that the sentence
quotes). A lead whose trail cannot be built, or does not agree with its lead, is a fault of the build and not a gap in a table: `CannotTrace` is raised, and a test asks for every lead of every CDG gene.

**A trail can have branches.** The steps of most reasons are one chain, each resting on the one before. A reason that rests on several separate possible connections (the links that the Every Cure knowledge graph
holds between a drug and a disease) is the steps of the reasoning, `branch` 0, and then each connection as a branch of its own, numbered from 1, whose steps are in order. A branch is a possible connection and never a
step that the reasoning took.

**What a trail is not.** It is not a stronger reason than the sentence: it says where the sentence comes from. A step that is a record says that somebody recorded it, not that it is true for this patient.
"""
from __future__ import annotations

import importlib
import re
from dataclasses import dataclass

from .. import library, nominate
from ..candidates import Candidate, Nomination
from . import trail_map
from . import trail_sources as sources

COLUMNS = ("gene", "track", "name", "item", "method", "kind_of_lead", "reason", "map", "branch", "step", "is_a", "from", "says", "to", "source", "record", "address", "note")
A_RECORD, AN_UNLINKED_RECORD, THE_METHODS_OWN = "record", "a record with no address", "the method's own step"


class CannotTrace(ValueError):
    """Raised when a lead has no trail, or has one that does not agree with its sentence. A build stops on it."""


@dataclass(frozen=True)
class Link:
    """One step of a trail: `start` `says` `end`, and where somebody recorded it."""

    start: str                      # what the step starts from, as a reader would name it
    says: str                       # what the record says of the two, in plain words
    end: str
    source: str = ""                # a key of `trail_sources.SOURCES`, or nothing for a step the method took itself
    record: str = ""                # the identifier the source gives the record, as the source writes it
    url: str = ""                   # where the record can be opened, or the page of the resource where there is no page for one record
    note: str = ""                  # what a reader needs beside it: a score, a number of papers, how the record was made
    unlinked: bool = False          # a record that somebody made, whose source the project kept no address for: it is not the method's own step, and no page can be opened for it
    branch: int = 0                 # 0 for the steps of the reasoning; 1, 2, ... for each possible connection that goes beside them

    def __post_init__(self) -> None:
        if self.branch < 0:
            raise ValueError("a branch is numbered from 0")
        for name in ("start", "says", "end"):
            if not getattr(self, name).strip():
                raise ValueError(f"a step has no {name}")
        if self.source:
            if self.source not in sources.SOURCES:
                raise ValueError(f"{self.source!r} is not a source of the trails")
            if not self.record:
                raise ValueError("a step that is a record names the record")
            if not self.url.startswith("https://"):
                raise ValueError(f"the record {self.record!r} of {self.source} has no address that opens it")
        elif self.record or self.url:
            raise ValueError("a step the method took itself is not a record and has no identifier or address")
        if self.unlinked and (self.source or self.record or self.url or not self.note.strip()):
            raise ValueError("a record with no address names no source, identifier or address, and says in its note what it is")

    @property
    def is_a_record(self) -> bool:
        """Whether the step names a source that can be opened. A record that was kept with no address is not this, and it is not the method's own step either (see `kind`)."""
        return bool(self.source)

    @property
    def kind(self) -> str:
        """What the step is, for the table and for the page: a record with its source, a record with no address to open, or a step the method took itself."""
        return A_RECORD if self.source else AN_UNLINKED_RECORD if self.unlinked else THE_METHODS_OWN

    @property
    def text(self) -> str:
        return f"{self.start} {self.says} {self.end}"


@dataclass(frozen=True)
class Reason:
    """One method's reason for a lead, taken apart, and the map of the chemistry that it walks through where it walks through the metabolic model."""

    method: str
    grade: str
    links: tuple[Link, ...]
    picture: trail_map.Map | None = None


def builder(method: str):
    """The module that builds the trails of one method: `trails/<method>.py`, with a function `trace(candidate)` that returns the steps."""
    try:
        return importlib.import_module(f"{__package__}.trails.{method}")
    except ModuleNotFoundError as missing:
        if missing.name == f"{__package__}.trails.{method}":
            raise CannotTrace(f"the method {method!r} has no builder of trails") from None
        raise


def _named(text: str, words: str) -> bool:
    """Whether `words` is named in `text` as a whole name, and not as the start or the end of a longer one: the gene ALG1 is not named by ALG12."""
    return re.search(rf"(?<![A-Za-z0-9]){re.escape(words)}(?![A-Za-z0-9])", text, re.I) is not None


def check(candidate: Candidate, links: tuple[Link, ...], via_is_named: bool = True) -> list[str]:
    """What is wrong with a trail, held against the lead it is the trail of. An empty list is a trail that agrees with its lead.

    The gene and the item are named in the steps, so that a trail is the trail of this lead and not of another. Every place the reasoning went through (`via`, which a method writes as a gene, a
    protein or a disease, one or two of them) is named too, unless the method's builder says that its `via` is not something a reader reads (`via_is_named`). And a trail ends in something: a trail that
    is only the method's own steps says nothing that anybody recorded.
    """
    problems: list[str] = []
    if not links:
        return ["a trail with no step"]
    text = " | ".join(f"{link.start} {link.says} {link.end} {link.note}" for link in links)
    name = library.items(candidate.track)[candidate.item].name
    if not _named(text, candidate.gene):
        problems.append(f"the gene {candidate.gene} is not named in any step")
    if not _named(text, name):
        problems.append(f"the item {name} is not named in any step")
    if via_is_named:
        for place in (piece.strip() for piece in candidate.via.split(",") if piece.strip()):
            if not _named(text, place):
                problems.append(f"the reasoning went through {place}, which no step names")
    if not any(link.is_a_record or link.unlinked for link in links):
        problems.append("no step is a record")
    branches = sorted({link.branch for link in links})
    if branches != list(range(len(branches))):
        problems.append(f"the branches are {branches}, and they are numbered from 0 without a gap")
    if [link.branch for link in links] != sorted(link.branch for link in links):
        problems.append("the steps of a branch are not together, in the order of the branches")
    return problems


def trace(candidate: Candidate) -> tuple[Link, ...]:
    """The steps behind one reason, or `CannotTrace` where they cannot be built or do not agree with the reason."""
    module = builder(candidate.method)
    try:
        links = tuple(module.trace(candidate))
    except CannotTrace:
        raise
    except (KeyError, ValueError, IndexError) as error:
        raise CannotTrace(f"{candidate.method} {candidate.grade}: {candidate.gene} / {candidate.item}: {type(error).__name__}: {error}") from error
    problems = check(candidate, links, via_is_named=getattr(module, "VIA_IS_NAMED", True))
    if problems:
        raise CannotTrace(f"{candidate.method} {candidate.grade}: {candidate.gene} / {candidate.item}: " + "; ".join(problems))
    return links


def picture(candidate: Candidate, links: tuple[Link, ...]) -> trail_map.Map | None:
    """The map of the chemistry behind one reason, or nothing where the reason does not walk through the metabolic model, or `CannotTrace` where the map shows what no step of the reason cites.

    A builder that draws a map has a function `picture(candidate, links)` beside its `trace`, which is given the steps it made so that the map is made from the walk that they are, and a map is held to them by
    `trail_map.check`: every reaction on one of its arrows is a record of Human-GEM that a step cites, and its enzyme of the gene is the lead's gene.
    """
    draw = getattr(builder(candidate.method), "picture", None)
    if draw is None:
        return None
    try:
        found = draw(candidate, links)
    except CannotTrace:
        raise
    except (KeyError, ValueError, IndexError) as error:
        raise CannotTrace(f"{candidate.method} {candidate.grade}: {candidate.gene} / {candidate.item}: the map: {type(error).__name__}: {error}") from error
    if found is None:
        return None
    problems = trail_map.check(candidate.gene, {link.record for link in links if link.source == "human_gem"}, found)
    if problems:
        raise CannotTrace(f"{candidate.method} {candidate.grade}: {candidate.gene} / {candidate.item}: the map: " + "; ".join(problems))
    return found


def reasons_of(gene: str, nominations: list[Nomination]) -> dict[tuple[str, str, str], tuple[Reason, ...]]:
    """The reasons behind every shown lead of a gene, in the order the sentence of the lead gives them.

    A lead stands on the reasons that no rule removed, and its candidate says which: its own method and grade, and the others in `also_by`.
    The sentence of a lead puts the reasons in the order that `candidates.merge` folds them in, which is not the order of a plain sort when there are three or more, so the trail takes its order from where
    each reason stands in the sentence. A method that proposed the very same reason twice (two routes that give one sentence) is one reason in the trail, as it is one thing a reader checks.
    """
    single = nominate.reasons_for(gene)
    out: dict[tuple[str, str, str], tuple[Reason, ...]] = {}
    for nomination in nominations:
        if not nomination.shown:
            continue
        lead = nomination.candidate
        key = (lead.gene, lead.track, lead.item)
        standing = {lead.bin, *lead.also_by}
        once: dict[tuple[str, str], Candidate] = {}
        for reason in single[key]:
            if reason.bin in standing:
                once.setdefault((reason.bin, reason.because), reason)
        if {bin_ for bin_, _ in once} != standing:
            raise CannotTrace(f"{key}: the lead stands on {sorted(standing)} and the reasons found are {sorted({bin_ for bin_, _ in once})}")
        places = [lead.because.find(because) for _, because in once]
        if min(places) < 0 or len(set(places)) != len(places):
            raise CannotTrace(f"{key}: the reasons found are not each in the sentence of the lead, or two stand in the same place of it")
        mine = [reason for _, reason in sorted(zip(places, once.values()), key=lambda pair: pair[0])]
        out[key] = tuple(Reason(reason.method, reason.grade, links, picture(reason, links)) for reason in mine for links in [trace(reason)])
    return out


def rows_of(lead: Nomination, reasons: tuple[Reason, ...]) -> list[dict]:
    """The steps of one lead, as the rows of the table: one row for each step, numbered within each branch of each reason."""
    candidate = lead.candidate
    name = library.items(candidate.track)[candidate.item].name
    rows = []
    for number, reason in enumerate(reasons, 1):
        place: dict[int, int] = {}
        for link in reason.links:
            place[link.branch] = place.get(link.branch, 0) + 1
            rows.append({
                "gene": candidate.gene, "track": candidate.track, "name": name, "item": candidate.item, "method": reason.method, "kind_of_lead": reason.grade,
                "reason": number, "map": reason.picture.name if reason.picture else "", "branch": link.branch, "step": place[link.branch], "is_a": link.kind, "from": link.start, "says": link.says, "to": link.end,
                "source": sources.SOURCES[link.source].name if link.source else "", "record": link.record, "address": link.url, "note": link.note,
            })
    return rows
