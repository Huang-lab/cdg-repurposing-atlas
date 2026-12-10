"""The trails behind the leads of the look-alike method and of the transcription method, held to the sentence of each lead and to the tables that each step cites.

A trail takes the sentence of a lead apart into the steps it rests on (`rp8/tables/trail.py`), and each of these two methods has a builder that works the steps out again from the lead and the data the method read
(`rp8/tables/trails/lookalike.py` and `transcription.py`). What a reader would hold a builder to is what is held here:

* Every lead has a trail. All the leads of the 198 CDG genes, and of a hundred other genes that each method reaches, are traced and none may fail: a lead without a trail is a fault of the build, not a gap in a table.
* A trail says what the sentence says and no more. Every name and every number the sentence gives (the gene, the item, the compound, the reaction, how alike, the studies, the sources, the stand-in and the reason it stands in)
  is in the steps. And a sentence that is changed in any of them is no longer traced, because the builder finds each thing again in the data and compares.
* Every identifier a step cites is in the table it came from, which is read here by code of its own, and every address is the one that `trail_sources` builds, over https.
* A reader meets plain words: the rules that hold the pages to plain words (copied from the tests of the pages) hold every step too.
* A trail is the same when it is built again from nothing, and whatever the hash seed.
* A few real leads are checked by hand. Each was worked out from the raw model, the tables of keys and of signatures, and the records of PubChem, UniProt and HGNC, and the exact steps are written here.
"""
from __future__ import annotations

import dataclasses
import functools
import os
import re
import subprocess
import sys
import textwrap
from collections import defaultdict

import pandas as pd
import pytest

from rp8 import humangem, library, paths, relations, structures, universe
from rp8.candidates import Candidate
from rp8.engines import lookalike, transcription
from rp8.tables import trail, trail_sources as sources
from rp8.tables.trails import lookalike as lookalike_builder, transcription as transcription_builder

DRUG, NUTRIENT = library.DRUG, library.NUTRIENT
THE_METHODS = {"lookalike": lookalike, "transcription": transcription}
THE_OTHER_GENES = 100                   # how many genes beyond the CDG genes each method is tried on
A_NOTE_IS_SHORTER_THAN = 160            # characters: a note is read at a glance beside its step

# The resources that have no page for one record, by the address that a step gives instead. They are written out here and not read from `trail_sources`, so that a changed address is noticed.
THE_PAGE_OF_HUMAN_GEM = "https://github.com/SysBioChalmers/Human-GEM"
THE_PAGE_OF_LINCS = "https://lincsproject.org/"
THE_PAGE_OF_GEO = "https://www.ncbi.nlm.nih.gov/geo/"

# What the table of signatures calls each source, and what a step says of it: the key of the trails, the source in words, and where the measurements were made.
THE_TABLE_SOURCES = {"GEO_drug": ("geo", "the drug studies of the Gene Expression Omnibus", "in cells"), "LINCS_consensus": ("lincs", "the LINCS consensus signatures", "in cell lines")}
THE_NAME_OF_A_SOURCE_IN_THE_TABLE = {key: name for name, (key, _words, _place) in THE_TABLE_SOURCES.items()}

# What a reader must never have to translate. Copied from `tests/test_v8_pages.py` (`NOT_IN_FRONT_OF_A_READER`), which holds every page to these rules, so that a step is held to the same ones as the page it is shown on.
# Names are put together there, and not written out, so that this file does not itself name what the rest of the package must not.
NOT_IN_FRONT_OF_A_READER = {
    "the name of a file": r"\b[\w-]+\.(?:csv|json|py|md|html|txt|yaml|toml)\b",
    "a code of the Human Phenotype Ontology": r"\bHP:\d+",
    "a score code": r"\b[A-Z]\d\b",
    "a kind of lead by its key": r"\b[a-z]+/[A-Z]\d\b",
    "a block of answers": r"\bBlock [A-E]\b|" + "used" + r"[_ ]blocks|block[_ ][a-e]\b(?!\w)",
    "a name from the package": r"\b[a-z]+_[a-z_]+\b|\brp\d\b|\bstage \d\b|PROTOCOL|\bMANIFEST\b",
    "a machine path": r"/(?:Users|home|tmp|private|var)/\w|\b[A-Z]:\\",
    "a dash that is not a hyphen": "\u2014",
    "a value the code forgot to fill": r"\bnan\b|\bNaN\b|\bundefined\b|\{\{|\}\}|\bNone\b(?! of\b)|\[object|%s|\{[a-z_]+\}",
}
# The names of compounds, in the first and the last words of a step, are the sources' own words, and some of them look like a score code (leukotriene C4, 15-deoxy-prostaglandin J2).
THE_RULE_THAT_A_NAME_MAY_BREAK = "a score code"


def broken_rules_in(text: str, leave_out: tuple[str, ...] = ()) -> list[str]:
    return [f"{what}: {match.group(0)!r} in {text[:100]!r}" for what, pattern in NOT_IN_FRONT_OF_A_READER.items() if what not in leave_out and (match := re.search(pattern, text))]


Steps = tuple[trail.Link, ...]
Traced = list[tuple[Candidate, Steps]]


def trace_all(leads: list[Candidate]) -> tuple[Traced, list[str]]:
    """The trail of each lead, and the leads that have none, with what stopped them. A fault of any kind is a lead without a trail."""
    traced, failed = [], []
    for lead in leads:
        try:
            traced.append((lead, trail.trace(lead)))
        except Exception as error:
            failed.append(f"{lead.method} {lead.grade} {lead.gene} / {lead.item}: {type(error).__name__}: {error}")
    return traced, failed


@pytest.fixture(scope="module")
def cdg():
    """The leads of the 198 CDG genes of each method, each with its trail, and the ones that have none."""
    return {name: trace_all([lead for gene in universe.cdg_genes() for lead in engine.for_gene(gene)]) for name, engine in THE_METHODS.items()}


@pytest.fixture(scope="module")
def others():
    """The leads of a hundred genes that are not CDG genes and that each method reaches, spread over the whole list of the genes it reaches (every n-th of them, in order), each with its trail."""
    beyond = {name: sorted(engine.reachable_genes() - set(universe.cdg_genes())) for name, engine in THE_METHODS.items()}
    return {name: trace_all([lead for gene in genes[:: max(1, len(genes) // THE_OTHER_GENES)][:THE_OTHER_GENES] for lead in THE_METHODS[name].for_gene(gene)]) for name, genes in beyond.items()}


@pytest.fixture(scope="module")
def everything(cdg, others):
    """Every lead that is traced here, by method: the CDG genes and the others."""
    return {name: cdg[name][0] + others[name][0] for name in THE_METHODS}


def lead_of(engine, gene: str, item: str, grade: str, via: str = "") -> Candidate:
    """The one lead of a gene that has this item (by its name), this grade and this place the reasoning went through."""
    found = [lead for lead in engine.for_gene(gene) if library.items(lead.track)[lead.item].name == item and lead.grade == grade and lead.via == via]
    assert len(found) == 1, f"{len(found)} leads of {gene} are {item} at {grade} via {via!r}"
    return found[0]


def as_tuple(link: trail.Link) -> tuple[str, ...]:
    return (link.start, link.says, link.end, link.source, link.record, link.url, link.note)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the tables say, read here by code of its own
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@functools.lru_cache(maxsize=1)
def the_pubchem_numbers_of_entries() -> dict[str, str]:
    """The PubChem compound number of each catalogue entry that has structure keys, by InChIKey, as the table of keys writes it."""
    frame = pd.read_csv(paths.LIBRARY / "catalogue_structure_keys.csv.gz", dtype=str, keep_default_na=False, usecols=["inchikey", "cid"])
    return dict(zip(frame["inchikey"], frame["cid"]))


@functools.lru_cache(maxsize=1)
def the_entries_of_items() -> dict[tuple[str, str], frozenset[str]]:
    """The InChIKeys of the catalogue entries of each item that a lead can name, by the track and the key a lead has: an item that is on both catalogues has the entries of both."""
    out: dict[tuple[str, str], set[str]] = defaultdict(set)
    for track in (DRUG, NUTRIENT):
        for key, inchikeys in library.inchikeys_of_items(track).items():
            out[library.one_track(track, key)].update(inchikeys)
    return {item: frozenset(inchikeys) for item, inchikeys in out.items()}


@functools.lru_cache(maxsize=1)
def the_chembl_ids_of_items() -> dict[tuple[str, str], frozenset[str]]:
    """The ChEMBL identifier of each item a lead can name, from the catalogue of drugs: it is the name that the table of signatures gives a drug."""
    out: dict[tuple[str, str], set[str]] = defaultdict(set)
    for key, item in library.items(DRUG).items():
        if item.chembl_id:
            out[library.one_track(DRUG, key)].add(item.chembl_id)
    return {item: frozenset(ids) for item, ids in out.items()}


@functools.lru_cache(maxsize=1)
def the_studies_of_the_signatures() -> dict[tuple[str, str, str], int]:
    """How many studies the table of signatures counts for each source, drug and gene where the drug raises the gene."""
    frame = pd.read_csv(paths.ENGINE_CACHES / "perturbation_signatures.csv.gz", dtype=str, keep_default_na=False, usecols=["source", "group_key", "direction", "gene", "n_studies"])
    out: dict[tuple[str, str, str], int] = defaultdict(int)
    for source, drug, direction, gene, studies in zip(frame["source"], frame["group_key"], frame["direction"], frame["gene"], frame["n_studies"]):
        if direction == "up":
            out[(source, drug, gene)] += int(studies)
    return dict(out)


@functools.lru_cache(maxsize=1)
def the_names_of_the_genes_of_each_entry_of_uniprot() -> dict[str, frozenset[str]]:
    """The gene symbols that each reviewed entry of UniProt names, by accession. An entry that is the entry of copies of one gene names each of them, separated by a semicolon."""
    frame = pd.read_csv(paths.NETWORKS / "uniprot_human_reviewed.csv.gz", dtype=str, keep_default_na=False, usecols=["uniprot_acc", "gene_primary"])
    return {accession: frozenset(part.strip() for part in names.split(";") if part.strip()) for accession, names in zip(frame["uniprot_acc"], frame["gene_primary"])}


@functools.lru_cache(maxsize=1)
def the_gene_groups_of_pairs() -> dict[frozenset[str], frozenset[tuple[str, str]]]:
    """The gene group of HGNC, as (its number, its name), that each pair of genes of one family is in."""
    frame = pd.read_csv(paths.NETWORKS / "hgnc_paralog_pairs.csv.gz", dtype=str, keep_default_na=False, usecols=["gene_a", "gene_b", "group_id", "group_name"])
    out: dict[frozenset[str], set[tuple[str, str]]] = defaultdict(set)
    for one, other, number, name in zip(frame["gene_a"], frame["gene_b"], frame["group_id"], frame["group_name"]):
        out[frozenset((one, other))].add((number, name))
    return {pair: frozenset(groups) for pair, groups in out.items()}


@functools.lru_cache(maxsize=1)
def the_protein_families() -> dict[str, str]:
    """The family that UniProt names for each gene, as the table of paralogs gives it (the first it gives)."""
    frame = pd.read_csv(paths.ENGINE_CACHES / "paralog_candidates.csv", dtype=str, keep_default_na=False, usecols=["gene", "paralog", "gene_family", "paralog_family"])
    out: dict[str, str] = {}
    for gene, paralog, gene_family, paralog_family in zip(frame["gene"], frame["paralog"], frame["gene_family"], frame["paralog_family"]):
        if gene_family:
            out.setdefault(gene, gene_family)
        if paralog_family:
            out.setdefault(paralog, paralog_family)
    return out


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The sentences of the two methods, taken apart by code of its own
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

THE_SENTENCE_OF_A_LOOK_ALIKE = re.compile(
    r"(?P<item>.+?) is (?P<how>a close|a) look-alike of (?P<compound>.+?) \(alike by (?P<alike>[01]\.\d\d) on a scale of 0 to 1, by PubChem's structure keys\), "
    r"which the enzyme of (?P<gene>\S+) (?P<role>makes|acts on) in the reaction '(?P<reaction>.+)': (?P<reading>it may .+)"
)
THE_SENTENCE_OF_THE_GENE_ITSELF = re.compile(r"(?P<drug>.+?) raises the amount of (?P<gene>\S+) in cells, in (?P<studies>\d+) stud(?:y|ies) \((?P<sources>\w+(?: and \w+)?)\)")
THE_SENTENCE_OF_A_STAND_IN = re.compile(r"(?P<drug>.+?) raises the amount of (?P<backup>\S+) in cells in (?P<studies>\d+) stud(?:y|ies), and (?P=backup) can cover for (?P<gene>\S+) because (?P<reason>.+)")
# What the step of one source says of its studies: all of them, or some of the sentence's total.
THE_STUDIES_OF_A_STEP = re.compile(r"(?:(?P<part>\d+) of the )?(?P<total>\d+) (?P<study>stud(?:y|ies)), in (?P<words>.+); the studies are counted, not listed")
THE_KINDS_OF_REASON = (
    ("a reaction", re.compile(r"either protein can run the same reaction on its own \((?P<n>\d+) in the metabolic model, for example (?P<rid>\S+)\)")),
    ("one entry", re.compile(r"the two are listed as one protein entry")),
    ("every activity", re.compile(r"the backup has every enzyme activity of the gene \((?P<numbers>.+)\)")),
    ("some activities", re.compile(r"the backup has (?P<k>\d+) of the gene's (?P<m>\d+) enzyme activities \((?P<numbers>.+)\)")),
    ("a family", re.compile(r"close relatives of the same family, alike in (?P<percent>\d+) of every 100 amino acids")),
)
THE_READING_OF_A_STAND_IN = "it may stand in for what is missing, which has not been shown"


def the_reading_of_a_binder(compound: str) -> str:
    return f"it may bind where {compound} binds, which can steady the enzyme or block it, so the direction is not judged and this may help or harm"


def the_sentence_of_a_transcription_lead_taken_apart(lead: Candidate) -> re.Match | None:
    """The sentence of the lead taken apart, without what the measurement is not (which the explorer shows once beside the whole lead, and no step repeats). Nothing where it is not the sentence of its grade."""
    ending = f"; {transcription.CAVEAT}"
    sentence = lead.because.removesuffix(ending) if lead.because.endswith(ending) else ""
    return (THE_SENTENCE_OF_THE_GENE_ITSELF if lead.grade in ("T1", "T2") else THE_SENTENCE_OF_A_STAND_IN).fullmatch(sentence)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Every lead has a trail
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("method", sorted(THE_METHODS))
def test_every_lead_of_every_cdg_gene_has_a_trail_and_every_grade_of_the_method_is_among_them(cdg, method):
    """A lead with no trail is a fault of the build and not a gap in a table, so none may fail. The leads must be many and of every grade, or this would pass on an empty list."""
    traced, failed = cdg[method]
    assert failed == [], failed[:5]
    assert len(traced) >= 1000, "the CDG genes have many leads of each of these methods"
    assert {lead.grade for lead, _ in traced} == set(THE_METHODS[method].GRADES), "a grade of the method that no CDG lead has would go untried"
    assert {lead.gene for lead, _ in traced} <= set(universe.cdg_genes())


@pytest.mark.parametrize("method", sorted(THE_METHODS))
def test_every_lead_of_a_hundred_other_genes_that_the_method_reaches_has_a_trail_too(others, method):
    """The CDG genes are the ones the trails are shown for, but a builder that works only on the genes it was tried on has learnt those genes: it must work on genes it was not written for."""
    traced, failed = others[method]
    assert failed == [], failed[:5]
    assert len({lead.gene for lead, _ in traced}) >= THE_OTHER_GENES // 2 and len(traced) >= 500
    assert not {lead.gene for lead, _ in traced} & set(universe.cdg_genes())


def test_the_framework_finds_each_builder_by_the_name_of_its_method():
    """`trail.trace` imports `trails/<method>.py` by the method's name, so a builder that is named differently from its method is never reached."""
    assert trail.builder("lookalike") is lookalike_builder and trail.builder("transcription") is transcription_builder
    assert lookalike.METHOD == "lookalike" and transcription.METHOD == "transcription"


def test_the_trail_of_a_look_alike_is_the_reaction_then_the_likeness_then_the_methods_own_reading(everything):
    """The reasoning has three things in it, in the order that leads from the gene to the item: a reaction of the model that the enzyme runs, the likeness of the item to its compound,
    and what the method makes of that, which nobody recorded."""
    wrong = [f"{lead.gene} / {lead.item}: {[link.source for link in links]}" for lead, links in everything["lookalike"] if [link.source for link in links] != ["human_gem", "pubchem", ""]]
    assert wrong == [], wrong[:5]


def test_the_trail_of_a_transcription_lead_is_the_relation_of_the_stand_in_where_there_is_one_then_one_measurement_for_each_source(everything):
    """The stand-in is related to the broken gene first (only for the grades that raise another gene), and then the measurement: one step for each source that counts studies, never two for one source,
    and the lead for the gene itself has the measurement alone, with a step for each of its sources."""
    wrong = []
    for lead, links in everything["transcription"]:
        measured = [link for link in links if link.source in ("lincs", "geo")]
        related = [link for link in links if link not in measured]
        if links[len(related):] != tuple(measured) or len({link.source for link in measured}) != len(measured) or not 1 <= len(measured) <= 2:
            wrong.append(f"{lead.grade} {lead.gene} / {lead.item}: {[link.source for link in links]}")
        if len(related) != (0 if lead.grade in ("T1", "T2") else 1):
            wrong.append(f"{lead.grade} {lead.gene} / {lead.item}: {len(related)} steps relate the stand-in")
        sources_of_the_grade = {"T1": 2, "T2": 1}.get(lead.grade)
        if sources_of_the_grade and len(measured) != sources_of_the_grade:
            wrong.append(f"{lead.grade} {lead.gene} / {lead.item}: a lead on {sources_of_the_grade} sources has {len(measured)} measurements")
    assert wrong == [], wrong[:5]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The steps say what the sentence says
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def where_a_look_alike_trail_departs_from_its_sentence(lead: Candidate, links: Steps) -> list[str]:
    said = THE_SENTENCE_OF_A_LOOK_ALIKE.fullmatch(lead.because)
    if not said:
        return ["its sentence is not one of this method's"]
    if len(links) != 3:
        return [f"{len(links)} steps, and not three"]
    reaction, likeness, reading = links
    item, compound = library.items(lead.track)[lead.item].name, said["compound"]
    called = said["reaction"].replace("_", " ").strip()
    in_words = "a reaction that the model gives no name" if called == reaction.record else f"the reaction '{called}'"       # a name that is the model's own code is not one, and the code is the record
    held = {
        "the sentence is about this gene, this item and the compound the lead went through": (said["gene"], said["item"], compound) == (lead.gene, item, lead.via),
        "the first step is the enzyme of the gene, making or acting on what the sentence says": (reaction.start, reaction.says) == (f"The enzyme of {lead.gene}", said["role"]),
        "the first step has the compound and the reaction of the sentence": reaction.end == f"{compound}, in {in_words}",
        "the second step is the item, a look-alike of the compound, close as the sentence says": (likeness.start, likeness.says, likeness.end) == (item, f"is {said['how']} look-alike of", compound),
        "the second step gives how alike, as the sentence does": likeness.note == f"alike by {said['alike']} on a scale of 0 to 1, by PubChem's structure keys",
        "the third step starts from the item": reading.start == item,
    }
    if lead.grade == "L1":
        held["a lead that stands in for what is missing is said to be the method's own reading, which has not been shown"] = (
            said["reading"] == THE_READING_OF_A_STAND_IN and (reading.says, reading.end) == ("may stand in for", f"what is missing, {compound}") and "has not been shown" in reading.note)
    else:
        held["a lead that may bind where the compound binds is said to have no judged direction, so that it may help or harm"] = (
            said["reading"] == the_reading_of_a_binder(compound) and (reading.says, reading.end) == ("may bind where", f"{compound} binds, which can steady the enzyme or block it")
            and "not judged" in reading.note and "help or harm" in reading.note)
    return [what for what, holds in held.items() if not holds]


def test_the_steps_of_a_look_alike_trail_hold_every_name_and_number_of_its_sentence(everything):
    """The sentence of the lead is the reference: the gene, the item, the compound, the reaction, whether the item is a close look-alike, how alike, whether the enzyme makes the compound or acts on it,
    and what the method makes of it (that it may stand in, or may bind where the compound binds and help or harm) are all in the steps, in the words the sentence uses."""
    problems = [f"{lead.gene} / {lead.item}: {what}" for lead, links in everything["lookalike"] for what in where_a_look_alike_trail_departs_from_its_sentence(lead, links)]
    assert problems == [], problems[:5]


def where_a_transcription_trail_departs_from_its_sentence(lead: Candidate, links: Steps) -> list[str]:
    said = the_sentence_of_a_transcription_lead_taken_apart(lead)
    if not said:
        return ["its sentence is not one of this method's for its grade, or does not end with what the measurement is not"]
    itself = lead.grade in ("T1", "T2")
    target = said["gene"] if itself else said["backup"]
    name = library.items(lead.track)[lead.item].name
    measured = [link for link in links if link.source in ("lincs", "geo")]
    related = [link for link in links if link not in measured]
    wrong = []
    if said["drug"] != name:
        wrong.append("the drug of the sentence is not the item")
    if not itself and (said["gene"], said["backup"]) != (lead.gene, lead.via):
        wrong.append("the sentence is not about this gene and the gene that stands in for it")
    parts, totals = [], []
    for link in measured:
        count = THE_STUDIES_OF_A_STEP.fullmatch(link.note)
        _key, words, place = next(entry for entry in THE_TABLE_SOURCES.values() if entry[0] == link.source)
        if not count or count["words"] != words or (count["study"] == "study") != (count["total"] == "1"):
            wrong.append(f"the {link.source} step does not say its studies and its source as the sentence does: {link.note!r}")
            continue
        parts.append(int(count["part"] or count["total"]))
        totals.append(int(count["total"]))
        if (link.start, link.says, link.end) != (name, "raises the messenger RNA of", f"{target} {place}"):
            wrong.append(f"the {link.source} step is not the drug raising the gene that the sentence says: {as_tuple(link)[:3]}")
    if set(totals) != {int(said["studies"])} or sum(parts) != int(said["studies"]):
        wrong.append(f"the studies of the steps ({parts} of {totals}) are not the {said['studies']} of the sentence")
    if itself and {THE_NAME_OF_A_SOURCE_IN_THE_TABLE[link.source] for link in measured} != set(said["sources"].split(" and ")):
        wrong.append("the sources of the steps are not the sources of the sentence")
    if not itself:
        wrong += where_the_relation_departs_from_the_reason(lead, said, related)
    return wrong


def where_the_relation_departs_from_the_reason(lead: Candidate, said: re.Match, related: list[trail.Link]) -> list[str]:
    """The step that relates the stand-in to the broken gene, held to the reason the sentence gives: the gene and the stand-in are named, and the number or the record of the reason is in the step."""
    kind, reason = next(((kind, found) for kind, pattern in THE_KINDS_OF_REASON if (found := pattern.fullmatch(said["reason"]))), (None, None))
    if kind is None:
        return [f"the reason {said['reason']!r} is not one that this test knows"]
    if len(related) != 1:
        return [f"{len(related)} steps relate the stand-in"]
    step = related[0]
    if not {lead.gene, said["backup"]} <= set(re.findall(r"[A-Za-z0-9@.-]+", f"{step.start} {step.says} {step.end} {step.note}")):
        return [f"the relation does not name {lead.gene} and {said['backup']}: {step.text}"]
    if not step.source:
        return [] if step.note == said["reason"] else [f"a step of the method's own carries {step.note!r} and not the reason {said['reason']!r}"]
    holds = {
        "a reaction": lambda: (step.source, step.record) == ("human_gem", reason["rid"].removeprefix("R_")) and step.note.startswith(f"{reason['n']} such reaction"),
        "one entry": lambda: step.source == "uniprot" and (step.says, step.end) == ("are listed together as", "one protein entry"),
        "every activity": lambda: step.source == "uniprot" and step.says == "has every enzyme activity recorded for" and step.note.startswith(f"enzyme numbers {reason['numbers']}, "),
        "some activities": lambda: step.source == "uniprot" and step.says == f"has {reason['k']} of the {reason['m']} enzyme activities recorded for" and step.note == f"the enzyme numbers they share: {reason['numbers']}",
        "a family": lambda: step.source in ("hgnc_group", "uniprot") and step.note == f"their sequences are alike in {reason['percent']} of every 100 amino acids",
    }[kind]()
    return [] if holds else [f"the step for {kind} does not say what the reason says: {as_tuple(step)}"]


def test_the_steps_of_a_transcription_trail_hold_every_name_and_number_of_its_sentence(everything):
    """The sentence of the lead is the reference: the drug, the gene that is raised, the studies (in all, and for each source where there are two), the sources and, where another gene stands in,
    the stand-in and the reason it stands in (the number of reactions and the one that is the example, the enzyme numbers, how many of them, how alike the sequences are)."""
    problems = [f"{lead.grade} {lead.gene} / {lead.item}: {what}" for lead, links in everything["transcription"] for what in where_a_transcription_trail_departs_from_its_sentence(lead, links)]
    assert problems == [], problems[:5]


def test_every_kind_of_reason_a_stand_in_can_have_is_met_among_the_real_leads_traced_here(everything):
    """Each kind of reason is a path of its own in the builder, and a path that no lead takes is a path that nothing tests. The CDG leads and the other genes take most of them, and the lead of ABCB1
    that is checked by hand takes the one with some of the enzyme activities. Genes that share one protein entry are raised by no drug, so no lead has that reason, and its step is tried on its own below."""
    leads = [lead for lead, _links in everything["transcription"] if lead.grade in ("T3", "T4")] + [lead_of(transcription, "ABCB1", "OXCARBAZEPINE", "T4", "ABCB4")]
    met = {kind for lead in leads for kind, pattern in THE_KINDS_OF_REASON if pattern.fullmatch(the_sentence_of_a_transcription_lead_taken_apart(lead)["reason"])}
    assert met == {kind for kind, _ in THE_KINDS_OF_REASON} - {"one entry"}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Every identifier a step cites is in the table it came from
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def where_a_look_alike_cites_what_the_tables_lack(lead: Candidate, links: Steps) -> list[str]:
    model = humangem.read()
    reaction, likeness, _reading = links
    said = THE_SENTENCE_OF_A_LOOK_ALIKE.fullmatch(lead.because)
    ran = model.reactions.get(f"R_{reaction.record}")                # a step cites a reaction by the code the model gives it, without the R_ of the file format
    if ran is None:
        return [f"{reaction.record} is not a reaction of the model"]
    wrong = []
    if lead.gene not in ran.genes:
        wrong.append(f"{lead.gene} is not a gene of {reaction.record}")
    if (ran.name or ran.rid) != said["reaction"]:
        wrong.append(f"{reaction.record} is called {ran.name!r} in the model and not {said['reaction']!r}")
    patched = reaction.record.startswith("MCX_")
    if reaction.note != ("this reaction is not in the public Human-GEM; this project added it" if patched else ""):
        return wrong + [f"the first step says what it should not, or leaves out what it should: {reaction.note!r}"]
    # the compound is the one that the reaction has under the name of the sentence and that the table of keys has a PubChem number for; the step names it, and the number is worked out here and not read back from a note
    cids = sorted({cid for species in ran.substrates | ran.products if (cid := model.metabolite_pubchem.get(species)) and (model.metabolite_name.get(species) or species) == said["compound"] and cid in structures.metabolite_keys()})
    if len(cids) != 1:
        return wrong + [f"{reaction.record} has {len(cids)} compounds under the name {said['compound']!r} that the table of keys has, and not one"]
    cid = cids[0]
    first = next((rid for rid in sorted(model.gene_reactions[lead.gene]) if (model.reactions[rid].name or rid) == said["reaction"]
                  and any(model.metabolite_pubchem.get(species) == cid and (model.metabolite_name.get(species) or species) == said["compound"] for species in model.reactions[rid].substrates | model.reactions[rid].products)), "")
    if first != f"R_{reaction.record}":
        wrong.append(f"{reaction.record} is cited, and {first} is the first reaction of {lead.gene} that has the compound under that name")
    keys, numbers = structures.catalogue_keys(), the_pubchem_numbers_of_entries()
    alike = {inchikey: round(structures.similarity(keys[inchikey], structures.metabolite_keys()[cid]), 6) for inchikey in the_entries_of_items()[(lead.track, lead.item)] if inchikey in keys and inchikey in numbers}
    cited = {inchikey for inchikey in alike if numbers[inchikey] == likeness.record}
    if not cited:
        wrong.append(f"{likeness.record} is not the PubChem number of an entry of {lead.item}")
    else:
        as_alike = {alike[inchikey] for inchikey in cited}
        if {f"{value:.2f}" for value in as_alike} != {said["alike"]}:
            wrong.append(f"the entry {likeness.record} of {lead.item} is alike to the compound by {sorted(as_alike)} and the sentence says {said['alike']}")
        as_close = sorted((numbers[inchikey] for inchikey, value in alike.items() if value in as_alike), key=int)
        if likeness.record != as_close[0]:
            wrong.append(f"{likeness.record} is cited, and {as_close[0]} is as alike to the compound and has the lower number")
    if likeness.note != f"alike by {said['alike']} on a scale of 0 to 1, by PubChem's structure keys":
        wrong.append(f"the second step does not say the likeness and the compound as the sentence and the model do: {likeness.note!r}")
    return wrong


def test_every_identifier_that_a_look_alike_trail_cites_is_in_the_table_it_came_from(everything):
    """The reaction is in the model and is run by the gene, under the name the sentence gives it, and is the first of the gene's by its identifier that has the compound, which the model identifies by the numbers the note gives;
    the PubChem record is a structure of the item and the closest one to the compound, the lower number where two are as close; and a reaction that this project added to the model is said to be so, and no other is."""
    problems = [f"{lead.gene} / {lead.item}: {what}" for lead, links in everything["lookalike"] for what in where_a_look_alike_cites_what_the_tables_lack(lead, links)]
    assert problems == [], problems[:5]


def where_a_transcription_cites_what_the_tables_lack(lead: Candidate, links: Steps) -> list[str]:
    model = humangem.read()
    said = the_sentence_of_a_transcription_lead_taken_apart(lead)
    itself = lead.grade in ("T1", "T2")
    target = said["gene"] if itself else said["backup"]
    wrong = []
    for link in links:
        if link.source in ("lincs", "geo"):
            studies = the_studies_of_the_signatures().get((THE_NAME_OF_A_SOURCE_IN_THE_TABLE[link.source], link.record, target))
            count = THE_STUDIES_OF_A_STEP.fullmatch(link.note)
            if studies is None or not count or studies != int(count["part"] or count["total"]):
                wrong.append(f"the table of signatures does not say that {link.record} raises {target} in {studies} studies of {link.source}")
            if link.record not in the_chembl_ids_of_items().get((lead.track, lead.item), frozenset()):
                wrong.append(f"{link.record} is not the ChEMBL identifier of {lead.item}")
        elif link.source == "human_gem":
            ran = model.reactions.get(f"R_{link.record}")
            if ran is None or not {lead.gene, lead.via} <= ran.genes or f"R_{link.record}" not in model.substitutable(lead.gene, lead.via):
                wrong.append(f"{link.record} is not a reaction that {lead.gene} and {lead.via} can each run on its own")
            elif link.end != (f"the reaction '{ran.name}', on its own" if ran.name != link.record else "a reaction that the model gives no name, on its own") or ("this project added it" in link.note) != link.record.startswith("MCX_"):
                wrong.append(f"the step of {link.record} does not say its reaction, or its patch of the model, as the model has them: {as_tuple(link)}")
        elif link.source == "uniprot":
            genes = the_names_of_the_genes_of_each_entry_of_uniprot().get(link.record)
            wanted = {lead.gene, lead.via} if link.says == "are listed together as" else {lead.via}
            if genes is None or not wanted <= genes:
                wrong.append(f"{link.record} is not a reviewed entry of UniProt that names {sorted(wanted)}")
            if link.says == "are close relatives, in the same protein family":
                families = the_protein_families()
                if not (families.get(lead.gene) == families.get(lead.via) == link.end.strip("'")):
                    wrong.append(f"UniProt does not name {link.end} as the family of {lead.gene} and {lead.via}")
        elif link.source == "hgnc_group":
            groups = the_gene_groups_of_pairs().get(frozenset((lead.gene, lead.via)), frozenset())
            if (link.record, link.end.strip("'")) not in groups:
                wrong.append(f"HGNC does not put {lead.gene} and {lead.via} in the group {link.record} called {link.end}")
        else:
            wrong.append(f"a source of the trails that this test has no table for: {link.source}")
    return wrong


def test_every_identifier_that_a_transcription_trail_cites_is_in_the_table_it_came_from(everything):
    """The drug is the one the table of signatures says raises the gene, in the studies the step counts for that source; the reaction is one that both genes can run on its own, in the model;
    the UniProt entry names the stand-in (and both genes where it is their one entry), and the family is the one UniProt names for both; the HGNC group is the one that holds the pair."""
    problems = [f"{lead.grade} {lead.gene} / {lead.item}: {what}" for lead, links in everything["transcription"] for what in where_a_transcription_cites_what_the_tables_lack(lead, links)]
    assert problems == [], problems[:5]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Addresses
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

THE_ADDRESS_OF_A_RECORD = {"pubchem": sources.pubchem, "uniprot": sources.uniprot, "hgnc_group": sources.hgnc_group}
THE_ADDRESS_OF_A_RESOURCE = {"human_gem": THE_PAGE_OF_HUMAN_GEM, "lincs": THE_PAGE_OF_LINCS, "geo": THE_PAGE_OF_GEO}


@pytest.mark.parametrize("method", sorted(THE_METHODS))
def test_every_address_is_https_and_is_the_page_of_the_record_where_the_source_has_one_and_the_page_of_the_resource_where_it_has_not(everything, method):
    """A trail never invents a deeper address than a source has: a compound of PubChem, a protein of UniProt and a group of HGNC have a page each, and a reaction of Human-GEM
    and a screen of LINCS or of the Gene Expression Omnibus have none, so they cite the page of the resource. A step of the method's own is no record and has no address."""
    wrong = []
    for lead, links in everything[method]:
        for link in links:
            if not link.source:
                if link.record or link.url or not link.note:
                    wrong.append(f"{lead.gene} / {lead.item}: a step of the method's own with a record or an address, or with no note: {as_tuple(link)}")
            elif link.source in THE_ADDRESS_OF_A_RESOURCE:
                if link.url != THE_ADDRESS_OF_A_RESOURCE[link.source] or sources.SOURCES[link.source].has_a_page_for_each_record:
                    wrong.append(f"{lead.gene} / {lead.item}: {link.source} has no page for one record and the step gives {link.url}")
            elif link.source in THE_ADDRESS_OF_A_RECORD:
                if link.url != THE_ADDRESS_OF_A_RECORD[link.source](link.record) or not sources.SOURCES[link.source].has_a_page_for_each_record:
                    wrong.append(f"{lead.gene} / {lead.item}: {link.source} has a page for each record and the step gives {link.url} for {link.record}")
            else:
                wrong.append(f"{lead.gene} / {lead.item}: a source that this test has no address for: {link.source}")
            if link.url and not link.url.startswith("https://"):
                wrong.append(f"{lead.gene} / {lead.item}: {link.url} is not https")
    assert wrong == [], wrong[:5]


def test_a_measurement_cites_the_drug_and_the_page_of_the_resource_and_says_that_the_studies_are_counted_and_not_listed(everything):
    """The table of signatures keeps a count of studies for each drug and gene, and the source of the count, and not one study. So a measurement cannot cite a study, and says so,
    and the record it cites is the identifier of the drug in ChEMBL, which is how the table names the group of studies of that drug."""
    wrong = []
    for lead, links in everything["transcription"]:
        for link in links:
            if link.source in ("lincs", "geo") and (not re.fullmatch(r"CHEMBL[0-9]+", link.record) or not link.note.endswith("; the studies are counted, not listed")):
                wrong.append(f"{lead.gene} / {lead.item}: {as_tuple(link)}")
    assert wrong == [], wrong[:5]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Plain words
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("method", sorted(THE_METHODS))
def test_every_word_a_reader_meets_in_a_step_passes_the_rules_that_hold_the_pages_to_plain_words(everything, method):
    """A step is read as `<start> <says> <end>`, with the note beside it. Nothing in it may be a file name, a code of the benchmark, a name from the package, a machine path, a dash that is not a hyphen
    or a value the code forgot to fill. The names of compounds in the first and last words are the sources' own, and some of them look like a score code, so that one rule is not held to them."""
    broken = []
    for _lead, links in everything[method]:
        for link in links:
            for field in ("start", "says", "end", "note"):
                broken += broken_rules_in(getattr(link, field), (THE_RULE_THAT_A_NAME_MAY_BREAK,) if field in ("start", "end") else ())
    assert broken == [], broken[:5]


@pytest.mark.parametrize("method", sorted(THE_METHODS))
def test_a_note_is_short_and_no_part_of_a_step_is_left_with_a_stray_space_or_punctuation_at_its_ends(everything, method):
    """A note sits beside a step in a table and a page, and is read at a glance. A part of a step that begins or ends with a space, or ends with a stop, a comma or a semicolon, would break the sentence it is read in."""
    wrong = []
    for lead, links in everything[method]:
        for link in links:
            if len(link.note) >= A_NOTE_IS_SHORTER_THAN:
                wrong.append(f"{lead.gene} / {lead.item}: a note of {len(link.note)} characters: {link.note!r}")
            if any(text != text.strip() or text.endswith((".", ";", ",")) for text in (link.start, link.says, link.end, link.note)):
                wrong.append(f"{lead.gene} / {lead.item}: a step is not clean at its ends: {as_tuple(link)}")
    assert wrong == [], wrong[:5]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A trail is the same whenever it is built
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_trail_is_the_same_when_it_is_built_again_from_nothing(cdg):
    """The builders keep what they read (the table of signatures, the entries of UniProt, the pairs of HGNC). A trail that came out differently with the caches empty would depend on what had been built before it."""
    for module in (lookalike_builder, transcription_builder):
        for function in vars(module).values():
            if hasattr(function, "cache_clear"):
                function.cache_clear()
    for method in sorted(THE_METHODS):
        again, failed = trace_all([lead for lead, _links in cdg[method][0]])
        assert failed == [] and again == cdg[method][0], f"a trail of {method} changed when it was built again"


THE_PROGRAM = textwrap.dedent('''
    import hashlib, sys
    sys.path.insert(0, {package!r})
    from rp8 import universe
    from rp8.engines import lookalike, transcription
    from rp8.tables import trail

    digest, steps = hashlib.sha256(), 0
    for engine in (lookalike, transcription):
        for gene in universe.cdg_genes():
            for lead in engine.for_gene(gene):
                links = trail.trace(lead)
                steps += len(links)
                digest.update(repr((lead.method, lead.grade, lead.gene, lead.track, lead.item, links)).encode())
    print(steps, digest.hexdigest())
''')


def test_a_trail_does_not_depend_on_the_hash_seed_of_the_process_that_builds_it():
    """Every set that a builder walks is sorted, and a table of two things that tie is read in an order that is fixed. The proof is the one that cannot be argued with: the trails of all the CDG leads of both methods
    are built in two processes that hash their strings differently (and are not started with `-I`, which would ignore the seed), and the steps must come out the same, down to the last character."""
    seen = {}
    for seed in ("0", "1"):
        done = subprocess.run([sys.executable, "-c", THE_PROGRAM.format(package=str(paths.PACKAGE))], capture_output=True, text=True, env={**os.environ, "PYTHONHASHSEED": seed}, cwd=paths.PACKAGE.parent)
        assert done.returncode == 0, done.stdout + done.stderr
        seen[seed] = done.stdout.strip().split("\n")[-1]
    assert seen["0"] == seen["1"], "a trail depends on the hash seed"
    assert int(seen["0"].split()[0]) > 10000, "the process built the trails of the CDG leads of both methods"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Real leads, checked by hand
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

# Each lead below was worked out by hand from the raw files and from the sources themselves before its steps were written here:
# the reaction from the model's own XML (its identifier, its name, the side of the reaction the compound is on, whether it runs one way, its genes), the structures from the table of keys (the likeness is the share of
# the 881 keys that two compounds have in common, worked out here again), and the numbers of PubChem, UniProt and HGNC against the sources' own pages (PubChem's names for the compounds, UniProt's enzyme numbers and
# families, HGNC's group). The step of the method's own is the same words in every lead of its grade.
THE_LOOK_ALIKES_CHECKED_BY_HAND = [
    pytest.param(
        "ALDOB", "fructose-1,6-bisphosphate", "L1", "sedoheptulose-1,7-bisphosphate",
        [("The enzyme of ALDOB", "makes", "sedoheptulose-1,7-bisphosphate, in the reaction 'sedoheptulose 1,7-bisphosphate D-glyceraldehyde-3-phosphate-lyase'", "human_gem", "MAR04355", THE_PAGE_OF_HUMAN_GEM,
          ""),
         ("fructose-1,6-bisphosphate", "is a close look-alike of", "sedoheptulose-1,7-bisphosphate", "pubchem", "84951", "https://pubchem.ncbi.nlm.nih.gov/compound/84951",
          "alike by 0.91 on a scale of 0 to 1, by PubChem's structure keys"),
         ("fructose-1,6-bisphosphate", "may stand in for", "what is missing, sedoheptulose-1,7-bisphosphate", "", "", "", "the method's own reading, which has not been shown")],
        id="ALDOB-L1-the model's reaction makes sedoheptulose bisphosphate, which fructose bisphosphate resembles at 0.91 (0.912281 worked out again from the keys)",
    ),
    pytest.param(
        "ALDOB", "PRPP", "L2", "fructose-1,6-bisphosphate",
        [("The enzyme of ALDOB", "acts on", "fructose-1,6-bisphosphate, in the reaction 'fructose-bisphosphate aldolase (DHAP)'", "human_gem", "MAR04375", THE_PAGE_OF_HUMAN_GEM,
          ""),
         ("PRPP", "is a close look-alike of", "fructose-1,6-bisphosphate", "pubchem", "7339", "https://pubchem.ncbi.nlm.nih.gov/compound/7339",
          "alike by 0.90 on a scale of 0 to 1, by PubChem's structure keys"),
         ("PRPP", "may bind where", "fructose-1,6-bisphosphate binds, which can steady the enzyme or block it", "", "", "", "the direction is not judged, so this may help or harm")],
        id="ALDOB-L2-the reaction is written as reversible, so the enzyme acts on the compound and does not make it",
    ),
    pytest.param(
        "A4GALT", "DIQUAFOSOL", "L3", "UDP-galactose",
        [("The enzyme of A4GALT", "acts on", "UDP-galactose, in the reaction 'alpha 1,4-galactosyltransferase (P blood group) (LacCer pool)'", "human_gem", "MAR00801", THE_PAGE_OF_HUMAN_GEM,
          ""),
         ("DIQUAFOSOL", "is a look-alike of", "UDP-galactose", "pubchem", "148197", "https://pubchem.ncbi.nlm.nih.gov/compound/148197",
          "alike by 0.87 on a scale of 0 to 1, by PubChem's structure keys"),
         ("DIQUAFOSOL", "may bind where", "UDP-galactose binds, which can steady the enzyme or block it", "", "", "", "the direction is not judged, so this may help or harm")],
        id="A4GALT-L3-the item has two entries, diquafosol (148197, 0.87037) and its tetrasodium salt (148196, 0.854545), and the closer is cited",
    ),
    pytest.param(
        "B3GLCT", "3-UMP", "L3", "UDP-glucose",
        [("The enzyme of B3GLCT", "acts on", "UDP-glucose, in the reaction 'B3GLCT'", "human_gem", "MCX_B3GLCT", THE_PAGE_OF_HUMAN_GEM,
          "this reaction is not in the public Human-GEM; this project added it"),
         ("3-UMP", "is a look-alike of", "UDP-glucose", "pubchem", "101543", "https://pubchem.ncbi.nlm.nih.gov/compound/101543",
          "alike by 0.87 on a scale of 0 to 1, by PubChem's structure keys"),
         ("3-UMP", "may bind where", "UDP-glucose binds, which can steady the enzyme or block it", "", "", "", "the direction is not judged, so this may help or harm")],
        id="B3GLCT-L3-the reaction is one that this project added to the model, which the public Human-GEM does not have, and the step says so",
    ),
    pytest.param(
        "PAPSS2", "CLADRIBINE", "L2", "adenylylselenate",
        [("The enzyme of PAPSS2", "acts on", "adenylylselenate, in the reaction 'ATP:adenylylsulfate 3'-phosphotransferase'", "human_gem", "MAR07129", THE_PAGE_OF_HUMAN_GEM,
          ""),
         ("CLADRIBINE", "is a close look-alike of", "adenylylselenate", "pubchem", "20279", "https://pubchem.ncbi.nlm.nih.gov/compound/20279",
          "alike by 0.90 on a scale of 0 to 1, by PubChem's structure keys"),
         ("CLADRIBINE", "may bind where", "adenylylselenate binds, which can steady the enzyme or block it", "", "", "", "the direction is not judged, so this may help or harm")],
        id="PAPSS2-L2-the model gives adenylylselenate no ChEBI identifier, and the step does not make one up",
    ),
    pytest.param(
        "B4GALT1", "glucose", "L3", "lactose",
        [("The enzyme of B4GALT1", "makes", "lactose, in the reaction 'UDP-alpha-D-galactose:D-glucose 4-beta-D-galactosyltransferase'", "human_gem", "MAR07674", THE_PAGE_OF_HUMAN_GEM,
          ""),
         ("glucose", "is a look-alike of", "lactose", "pubchem", "5793", "https://pubchem.ncbi.nlm.nih.gov/compound/5793",
          "alike by 0.86 on a scale of 0 to 1, by PubChem's structure keys"),
         ("glucose", "may bind where", "lactose binds, which can steady the enzyme or block it", "", "", "", "the direction is not judged, so this may help or harm")],
        id="B4GALT1-L3-glucose is on both catalogues and is one lead, and the enzyme makes lactose",
    ),
]


@pytest.mark.parametrize(("gene", "item", "grade", "via", "steps"), THE_LOOK_ALIKES_CHECKED_BY_HAND)
def test_the_trail_of_a_look_alike_checked_by_hand_is_exactly_these_steps(gene, item, grade, via, steps):
    """The exact steps of a real lead: what each says, the record it cites and the address that opens it, and the note beside it."""
    lead = lead_of(lookalike, gene, item, grade, via)
    assert [as_tuple(link) for link in trail.trace(lead)] == steps


THE_TRANSCRIPTIONS_CHECKED_BY_HAND = [
    pytest.param(
        "ALDOB", "CETIRIZINE", "T2", "",
        [("CETIRIZINE", "raises the messenger RNA of", "ALDOB in cell lines", "lincs", "CHEMBL1000", THE_PAGE_OF_LINCS, "1 study, in the LINCS consensus signatures; the studies are counted, not listed")],
        id="ALDOB-T2-one source, one study: the table says LINCS counts 1 study of CHEMBL1000 raising ALDOB",
    ),
    pytest.param(
        "GALNT12", "5-aminolevulinate", "T1", "",
        [("5-aminolevulinate", "raises the messenger RNA of", "GALNT12 in cells", "geo", "CHEMBL601", THE_PAGE_OF_GEO,
          "1 of the 2 studies, in the drug studies of the Gene Expression Omnibus; the studies are counted, not listed"),
         ("5-aminolevulinate", "raises the messenger RNA of", "GALNT12 in cell lines", "lincs", "CHEMBL601", THE_PAGE_OF_LINCS,
          "1 of the 2 studies, in the LINCS consensus signatures; the studies are counted, not listed")],
        id="GALNT12-T1-both sources count one study each, and each step says its part of the sentence's two; the item is on both catalogues",
    ),
    pytest.param(
        "ALDOB", "BEXAROTENE", "T3", "ALDOA",
        [("Either ALDOB or ALDOA", "can run", "the reaction 'fructose-bisphosphate aldolase (DHAP)', on its own", "human_gem", "MAR04375", THE_PAGE_OF_HUMAN_GEM,
          "3 such reactions in the metabolic model, for example this one"),
         ("BEXAROTENE", "raises the messenger RNA of", "ALDOA in cells", "geo", "CHEMBL1023", THE_PAGE_OF_GEO, "2 studies, in the drug studies of the Gene Expression Omnibus; the studies are counted, not listed")],
        id="ALDOB-T3-ALDOA stands in: three reactions of the model have a gene rule that lets either run them, and the first by identifier is R_MAR04375",
    ),
    pytest.param(
        "ALDOB", "DEFERASIROX", "T3", "ALDOA",
        [("Either ALDOB or ALDOA", "can run", "the reaction 'fructose-bisphosphate aldolase (DHAP)', on its own", "human_gem", "MAR04375", THE_PAGE_OF_HUMAN_GEM,
          "3 such reactions in the metabolic model, for example this one"),
         ("DEFERASIROX", "raises the messenger RNA of", "ALDOA in cells", "geo", "CHEMBL550348", THE_PAGE_OF_GEO, "2 of the 3 studies, in the drug studies of the Gene Expression Omnibus; the studies are counted, not listed"),
         ("DEFERASIROX", "raises the messenger RNA of", "ALDOA in cell lines", "lincs", "CHEMBL550348", THE_PAGE_OF_LINCS, "1 of the 3 studies, in the LINCS consensus signatures; the studies are counted, not listed")],
        id="ALDOB-T3-three steps: the relation and two sources, which count 2 and 1 of the sentence's 3 studies",
    ),
    pytest.param(
        "CHST6", "PHENYLBUTAZONE", "T3", "CHST1",
        [("CHST1", "has every enzyme activity recorded for", "CHST6", "uniprot", "O43916", "https://www.uniprot.org/uniprotkb/O43916/entry", "enzyme numbers 2.8.2.21, as UniProt records them for the two proteins"),
         ("PHENYLBUTAZONE", "raises the messenger RNA of", "CHST1 in cell lines", "lincs", "CHEMBL101", THE_PAGE_OF_LINCS, "1 study, in the LINCS consensus signatures; the studies are counted, not listed")],
        id="CHST6-T3-CHST1 is the UniProt entry O43916, with the one enzyme number (2.8.2.21) that CHST6's entry has",
    ),
    pytest.param(
        "ABCB1", "OXCARBAZEPINE", "T4", "ABCB4",
        [("ABCB4", "has 1 of the 2 enzyme activities recorded for", "ABCB1", "uniprot", "P21439", "https://www.uniprot.org/uniprotkb/P21439/entry", "the enzyme numbers they share: 7.6.2.1"),
         ("OXCARBAZEPINE", "raises the messenger RNA of", "ABCB4 in cell lines", "lincs", "CHEMBL1068", THE_PAGE_OF_LINCS, "1 study, in the LINCS consensus signatures; the studies are counted, not listed")],
        id="ABCB1-T4-ABCB4 (P21439) has 7.6.2.1, one of the two numbers (7.6.2.1 and 7.6.2.2) that ABCB1 (P08183) has",
    ),
    pytest.param(
        "PGM1", "AMOXICILLIN", "T4", "PGM5",
        [("PGM1 and PGM5", "are close relatives, in the same protein family", "'Phosphohexose mutase family'", "uniprot", "Q15124", "https://www.uniprot.org/uniprotkb/Q15124/entry",
          "their sequences are alike in 65 of every 100 amino acids"),
         ("AMOXICILLIN", "raises the messenger RNA of", "PGM5 in cells", "geo", "CHEMBL1082", THE_PAGE_OF_GEO, "3 studies, in the drug studies of the Gene Expression Omnibus; the studies are counted, not listed")],
        id="PGM1-T4-PGM5 (Q15124) is in the same UniProt family and 64.73 of every 100 amino acids are the same, which is 65",
    ),
    pytest.param(
        "SEC23A", "PREDNICARBATE", "T4", "SEC23B",
        [("SEC23A and SEC23B", "are close relatives, in the same gene group", "'Coat protein complex II'", "hgnc_group", "1960", "https://www.genenames.org/data/genegroup/#!/group/1960",
          "their sequences are alike in 85 of every 100 amino acids"),
         ("PREDNICARBATE", "raises the messenger RNA of", "SEC23B in cell lines", "lincs", "CHEMBL1200386", THE_PAGE_OF_LINCS, "1 study, in the LINCS consensus signatures; the studies are counted, not listed")],
        id="SEC23A-T4-HGNC puts both in group 1960, Coat protein complex II, and 84.75 of every 100 amino acids are the same, which is 85",
    ),
    pytest.param(
        "TMEM165", "CANDESARTAN", "T3", "ATP2C1",
        [("Either TMEM165 or ATP2C1", "can run", "the reaction 'Mn2+ import into the Golgi', on its own", "human_gem", "MCX_MN_GOLGI", THE_PAGE_OF_HUMAN_GEM,
          "1 such reaction in the metabolic model, for example this one; this reaction is not in the public Human-GEM; this project added it"),
         ("CANDESARTAN", "raises the messenger RNA of", "ATP2C1 in cells", "geo", "CHEMBL1016", THE_PAGE_OF_GEO, "1 study, in the drug studies of the Gene Expression Omnibus; the studies are counted, not listed")],
        id="TMEM165-T3-the one reaction both can run is one that this project added to the model (gene rule TMEM165 or ATP2C1 or ATP2C2), and the step says so",
    ),
]


@pytest.mark.parametrize(("gene", "item", "grade", "via", "steps"), THE_TRANSCRIPTIONS_CHECKED_BY_HAND)
def test_the_trail_of_a_transcription_lead_checked_by_hand_is_exactly_these_steps(gene, item, grade, via, steps):
    """The exact steps of a real lead: how the stand-in is related, the record it cites, the drug's measurement with the studies each source counts, and the address that opens each."""
    lead = lead_of(transcription, gene, item, grade, via)
    assert [as_tuple(link) for link in trail.trace(lead)] == steps


def test_two_genes_that_are_listed_as_one_protein_entry_are_related_by_that_entry():
    """No drug raises a gene of this kind, so no lead has this reason and the CDG leads cannot try it. The step is tried on its own, on the real pair that UniProt lists under one entry (O14599 names
    BPY2, BPY2B and BPY2C, which is what UniProt's page for it says too), with the reason that the record of backups gives for the pair."""
    reason = relations.grade("BPY2", "BPY2B").because
    assert reason == "the two are listed as one protein entry"
    link = transcription_builder._related("BPY2", "BPY2B", reason)
    assert as_tuple(link) == ("BPY2 and BPY2B", "are listed together as", "one protein entry", "uniprot", "O14599", "https://www.uniprot.org/uniprotkb/O14599/entry", "UniProt lists both gene names under one reviewed entry")
    assert {"BPY2", "BPY2B", "BPY2C"} == the_names_of_the_genes_of_each_entry_of_uniprot()["O14599"]


def test_a_stand_in_that_cannot_be_found_in_a_record_gets_a_step_of_the_methods_own_that_carries_the_reason(monkeypatch):
    """Where a gene symbol is named by two reviewed entries of UniProt, nothing says which entry is meant, and a step that guessed would cite a record that may be the wrong protein. So the step is the method's own
    and carries the reason as its note, which is what it is: the method compared two records and nobody recorded the result."""
    reason = "the backup has every enzyme activity of the gene (2.8.2.21)"
    monkeypatch.setattr(transcription_builder, "_entries_of_proteins", lambda: {"CHST1": ("A0A000", "B0B000"), "CHST6": ("C0C000",)})
    transcription_builder._related.cache_clear()
    try:
        link = transcription_builder._related("CHST6", "CHST1", reason)
    finally:
        transcription_builder._related.cache_clear()
    assert as_tuple(link) == ("CHST1", "can cover for", "CHST6", "", "", "", reason)


def test_a_reason_that_no_grade_of_the_method_stands_on_is_not_guessed_at():
    """A reason that the record of backups writes in words the builder does not know is a change that nobody has looked at, and it stops the build."""
    with pytest.raises(trail.CannotTrace, match="not one that a grade of this method stands on"):
        transcription_builder._related("CHST6", "CHST1", "they sound alike")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A sentence that says more than the data does has no trail
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_look_alike_sentence_that_is_changed_in_any_of_its_facts_has_no_trail():
    """The sentence is the reference, and the builder finds each fact again in the data. A sentence that gives another likeness, another role, another reaction, another reading, another compound or another item,
    or a lead that has another strength, grade or gene, is not the lead the data make, so it is not traced."""
    lead = lead_of(lookalike, "A4GALT", "DIQUAFOSOL", "L3", "UDP-galactose")
    assert trail.trace(lead)
    another = next(other for other in lookalike.for_gene("A4GALT") if other.item != lead.item)
    changes = [
        dataclasses.replace(lead, because=lead.because.replace("alike by 0.87", "alike by 0.88", 1)),
        dataclasses.replace(lead, because=lead.because.replace("acts on", "makes", 1)),
        dataclasses.replace(lead, because=lead.because.replace("(LacCer pool)", "(a pool)", 1)),
        dataclasses.replace(lead, because=lead.because.replace("so the direction is not judged and this may help or harm", "so it will help", 1)),
        dataclasses.replace(lead, because=lead.because.replace("is a look-alike", "is a close look-alike", 1)),
        dataclasses.replace(lead, because=lead.because.replace("DIQUAFOSOL is", "diquafosol is", 1)),
        dataclasses.replace(lead, because=lead.because + " (and more)"),
        dataclasses.replace(lead, via="UDP-glucose"),
        dataclasses.replace(lead, strength=lead.strength + 0.01),
        dataclasses.replace(lead, grade="L1"),
        dataclasses.replace(lead, grade="L2"),
        dataclasses.replace(lead, grade="L9"),
        dataclasses.replace(lead, gene="B3GLCT"),
        dataclasses.replace(lead, track=another.track, item=another.item),
    ]
    for changed in changes:
        assert changed != lead
        with pytest.raises(trail.CannotTrace):
            trail.trace(changed)


def test_a_transcription_sentence_that_is_changed_in_any_of_its_facts_has_no_trail():
    """The studies, the stand-in, the reason, the grade and the drug are each found again in the tables, so a sentence that says another number, another gene, another reason or a lead of another grade is not traced."""
    lead = lead_of(transcription, "ALDOB", "BEXAROTENE", "T3", "ALDOA")
    assert trail.trace(lead)
    changes = [
        dataclasses.replace(lead, because=lead.because.replace("in 2 studies", "in 3 studies", 1)),
        dataclasses.replace(lead, because=lead.because.replace("(3 in the metabolic model", "(4 in the metabolic model", 1)),
        dataclasses.replace(lead, because=lead.because.replace("for example R_MAR04375", "for example R_MAR08762", 1)),
        dataclasses.replace(lead, because=lead.because.replace("BEXAROTENE raises", "CETIRIZINE raises", 1)),
        dataclasses.replace(lead, because=lead.because.replace("ALDOA can cover for ALDOB", "ALDOC can cover for ALDOB", 1)),
        dataclasses.replace(lead, via="ALDOC"),
        dataclasses.replace(lead, strength=lead.strength + 0.01),
        dataclasses.replace(lead, grade="T4"),
        dataclasses.replace(lead, grade="T2"),
        dataclasses.replace(lead, grade="T9"),
        dataclasses.replace(lead, because=lead.because.removesuffix(f"; {transcription.CAVEAT}")),
    ]
    for changed in changes:
        assert changed != lead
        with pytest.raises(trail.CannotTrace):
            trail.trace(changed)
    itself = lead_of(transcription, "ALDOB", "CETIRIZINE", "T2")
    assert trail.trace(itself)
    for changed in (dataclasses.replace(itself, via="ALDOA"), dataclasses.replace(itself, grade="T1"), dataclasses.replace(itself, grade="T3"),
                    dataclasses.replace(itself, because=itself.because.replace("(LINCS_consensus)", "(GEO_drug)", 1)), dataclasses.replace(itself, because=itself.because.replace("in 1 study", "in 2 studies", 1))):
        with pytest.raises(trail.CannotTrace):
            trail.trace(changed)
