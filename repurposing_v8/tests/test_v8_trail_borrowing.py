"""The trails behind the leads of the two methods that borrow a treatment: `borrowed`, from a gene that is close in the biology, and `phenotype`, from genes whose recorded clinical features look alike.

A trail takes the sentence of a lead apart into the steps it rests on (`rp8.tables.trail`), and a step that somebody recorded names the record and gives an address that opens it.
Each method has a builder (`rp8.tables.trails.borrowed`, `rp8.tables.trails.phenotype`) that works the steps out again from the tables the method read and holds them to the sentence of the lead.
What a reader of a trail relies on is tested here, and each promise is held to the tables themselves, read again by the test with nothing but the standard library, and not to the builder's own reading of them:

- every lead that the two methods have for a CDG gene has a trail, and so have the leads for about a hundred genes that are not CDG genes;
- the names and the numbers of the sentence are in the steps, in the sentence's own words;
- every record that a step cites is in the table it came from, says what the step says of it and is the most specific that would do, and every address is an `https` address that the registry of sources makes;
- no step says anything that a reader would have to translate, which is the rule of the public pages;
- a trail is the same on every run, whatever order Python happens to hold its sets in;
- and a few leads, whose records were opened by hand, are held to their exact steps.

Run from the repository root: repurposing_v8/.venv/bin/python -m pytest -q repurposing_v8/tests/test_v8_trail_borrowing.py
"""
from __future__ import annotations

import csv
import dataclasses
import gzip
import os
import re
import subprocess
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import pytest

from rp8 import humangem, known, library, nominate, paths, phenotype as reader, relations, universe
from rp8.candidates import Candidate
from rp8.engines import borrowed as borrowed_engine, phenotype as phenotype_engine
from rp8.tables import trail, trail_sources as sources
from rp8.tables.trail import CannotTrace, Link
from rp8.tables.trails import borrowed as borrowed_trails

THE_METHODS = ("borrowed", "phenotype")
METHODS = {"borrowed": borrowed_engine, "phenotype": phenotype_engine}
# The genes that each method can be asked about, from which the genes that are not CDG genes are taken.
POOLS = {"borrowed": borrowed_engine.reachable_genes, "phenotype": reader.genes}
# The largest reaction that `borrowed` counts as one that two genes run together. The method writes the limit into its code and gives it no name.
THE_LARGEST_REACTION_OF_TWO_GENES = 10
WORDS = {word: number for number, word in phenotype_engine.IN_WORDS.items()}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The leads, and the tables that the steps are held to
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def read_rows(path: Path) -> list[dict]:
    """The rows of a table of the package, read with the standard library alone, so that a step is held to the file and not to the package's own reading of it."""
    with (gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else open(path, encoding="utf-8", newline="")) as handle:
        return list(csv.DictReader(handle))


@lru_cache(maxsize=None)
def leads_of(method: str, genes: tuple[str, ...]) -> tuple[Candidate, ...]:
    """The leads of one method for some genes, as `nominate` hands them to the table of trails."""
    return tuple(lead for gene in genes for found in nominate.reasons_for(gene, methods=(METHODS[method],)).values() for lead in found)


def cdg_leads(method: str) -> tuple[Candidate, ...]:
    return leads_of(method, universe.cdg_genes())


@lru_cache(maxsize=None)
def other_genes(method: str) -> tuple[str, ...]:
    """About a hundred genes that are not CDG genes and that the method has leads for, taken evenly from the sorted list of the genes it can be asked about, so that every machine takes the same ones."""
    pool = sorted(set(POOLS[method]()) - set(universe.cdg_genes()))
    return tuple(gene for gene in pool[::max(1, len(pool) // 100)] if METHODS[method].for_gene(gene))


def other_leads(method: str) -> tuple[Candidate, ...]:
    return leads_of(method, other_genes(method))


def all_leads(method: str) -> tuple[Candidate, ...]:
    return cdg_leads(method) + other_leads(method)


@lru_cache(maxsize=None)
def steps_of(lead: Candidate) -> tuple[Link, ...]:
    return trail.trace(lead)


def traces_that_fail(leads: tuple[Candidate, ...]) -> list[str]:
    failed = []
    for lead in leads:
        try:
            steps_of(lead)
        except CannotTrace as error:
            failed.append(str(error)[:300])
    return failed


def the_lead(method: str, gene: str, name: str, via: str) -> Candidate:
    """The one lead of a method for a gene that proposes a treatment of this name and went through this gene."""
    found = [lead for lead in leads_of(method, (gene,)) if library.items(lead.track)[lead.item].name == name and lead.via == via]
    assert len(found) == 1, f"{len(found)} leads of {method} for {gene} propose {name} through {via}"
    return found[0]


def joined(names: list[str]) -> str:
    """Names as the sentences of the methods join them: `A`, `A and B`, `A, B and C`."""
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def plain(name: str) -> str:
    """A name of the model as a reader sees it: the model writes a few of its abbreviations with an underscore, which is a way to write a name in a program and not a word."""
    return name.replace("_", " ").strip()


@lru_cache(maxsize=1)
def complexes() -> dict[str, tuple[frozenset[str], int, str]]:
    """Complex Portal as its file holds it: for each complex its genes, how many proteins it has and its name."""
    return {row["complex_id"]: (frozenset(gene.strip() for gene in row["genes"].split(";") if gene.strip()), int(row["n_uniprot"]), row["complex_name"].strip())
            for row in read_rows(paths.NETWORKS / "complexportal_human.csv.gz")}


@lru_cache(maxsize=1)
def pathways() -> dict[str, tuple[str, frozenset[str]]]:
    """The pathways of metabolism and transport of Reactome as its file holds them: for each its name and its genes."""
    genes: dict[str, set[str]] = defaultdict(set)
    names: dict[str, str] = {}
    for row in read_rows(paths.NETWORKS / "reactome_gene_pathways.csv.gz"):
        if row["is_metabolic_or_transport"] == "1":
            genes[row["pathway_id"]].add(row["gene"])
            names.setdefault(row["pathway_id"], row["pathway_name"].strip())
    return {pathway: (names[pathway], frozenset(found)) for pathway, found in sorted(genes.items())}


@lru_cache(maxsize=1)
def the_metabolites() -> tuple[dict[str, frozenset[str]], dict[str, frozenset[str]]]:
    """For each metabolite of the model the genes that run a reaction that makes or uses it, and for each gene the metabolites of the reactions it runs."""
    acting: dict[str, set[str]] = defaultdict(set)
    for reaction in humangem.read().reactions.values():
        for species in reaction.substrates | reaction.products:
            acting[species].update(reaction.genes)
    of_gene: dict[str, set[str]] = defaultdict(set)
    for species, genes in acting.items():
        for gene in genes:
            of_gene[gene].add(species)
    return {species: frozenset(genes) for species, genes in acting.items()}, {gene: frozenset(found) for gene, found in of_gene.items()}


def the_complexes_of(both: set[str]) -> list[tuple[int, str]]:
    """The complexes that both genes are in and that have no more proteins than the method allows, as (proteins, identifier), the smallest first."""
    return sorted((size, identifier) for identifier, (genes, size, _name) in complexes().items() if both <= genes and size <= relations.MAX_COMPLEX_MEMBERS)


def the_reactions_of(both: set[str]) -> list[tuple[int, str]]:
    """The reactions that both genes run, as (genes, identifier), the one that the fewest genes run first."""
    model = humangem.read()
    return sorted((len(model.reactions[rid].genes), rid) for rid in model.gene_reactions.get(min(both), frozenset()) & model.gene_reactions.get(max(both), frozenset()))


def the_pathways_of(both: set[str]) -> list[tuple[int, str]]:
    """The short pathways that both genes are on, as (genes, identifier), the one with the fewest genes first."""
    return sorted((len(genes), identifier) for identifier, (_name, genes) in pathways().items() if both <= genes and len(genes) <= borrowed_engine.MAX_PATHWAY_GENES)


def what_an_entry_names(entry: str) -> tuple[str, str] | None:
    """The item of the catalogues that an entry of an answer key or of a CDG record names, looked up as `rp8.known` looks it up: among the nutrients first, and then among the drugs."""
    for track in (library.NUTRIENT, library.DRUG):
        key = library.key_of_entry(track).get(entry)
        if key is not None:
            return library.one_track(track, key)
    return None


@lru_cache(maxsize=1)
def answer_rows() -> dict[tuple[str, str, str], list[dict]]:
    """The rows of the answer keys that say a treatment is established for a gene, by gene and item."""
    found: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for row in known._answer_keys():
        item = what_an_entry_names(row["intervention_id"]) if row["label"] in known.ESTABLISHED_LABELS else None
        if item is not None:
            found[(row["gene"], *item)].append(row)
    return found


@lru_cache(maxsize=1)
def published_rows() -> dict[tuple[str, str, str], list[dict]]:
    """The published CDG records that report a benefit in patients or a rescue in the laboratory, by gene and item."""
    found: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for row in read_rows(paths.CDG_EVIDENCE / "treatments.csv"):
        item = what_an_entry_names(row["library_id"]) if row["group"] in known.ESTABLISHED_CDG_GROUPS else None
        if item is not None:
            found[(row["gene"], *item)].append(row)
    return found


@lru_cache(maxsize=1)
def papers_that_were_checked() -> frozenset[str]:
    return frozenset(row["record_id"] for row in read_rows(paths.CDG_EVIDENCE / "sources.csv") if row["record_type"] == "PMID" and row["check_result"] == "checked")


@lru_cache(maxsize=1)
def the_ontology() -> tuple[dict[str, dict], dict[str, frozenset[str]]]:
    """The Human Phenotype Ontology as its two files hold it: the terms, and for each gene every feature it shows, which is the features recorded for it and every feature that each of them is a kind of."""
    terms = {row["term"]: row for row in read_rows(paths.NETWORKS / "phenotype_terms.csv.gz")}
    recorded: dict[str, set[str]] = defaultdict(set)
    for row in read_rows(paths.NETWORKS / "phenotype_gene_terms.csv.gz"):
        recorded[row["gene"]].add(row["term"])

    @lru_cache(maxsize=None)
    def with_everything_above(term: str) -> frozenset[str]:
        found: set[str] = set()
        waiting = [term]
        while waiting:
            current = waiting.pop()
            if current not in found:
                found.add(current)
                waiting.extend(parent for parent in terms[current]["parents"].split(";") if parent)
        return frozenset(found)

    return terms, {gene: frozenset().union(*(with_everything_above(term) for term in given)) for gene, given in sorted(recorded.items())}


def how_alike(one: str, other: str) -> float:
    """How alike two genes are by the features the tables hold: the weight of what both show over the weight of what either shows."""
    terms, shown = the_ontology()

    def weight(codes: frozenset[str]) -> int:
        return sum(int(terms[code]["weight"]) for code in codes)

    together = weight(shown[one] & shown[other])
    return together / (weight(shown[one]) + weight(shown[other]) - together)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Every lead has a trail
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("method", THE_METHODS)
def test_every_lead_of_every_cdg_gene_has_a_trail(method):
    """The table of trails is built for every lead of every CDG gene and stops on the first that cannot be traced, so a lead without a trail is a fault of the build and not a gap in a table."""
    leads = cdg_leads(method)
    assert len(leads) > {"borrowed": 200, "phenotype": 1000}[method], "the leads of the 198 CDG genes are what this is about, and these are far too few of them"
    assert {lead.gene for lead in leads} <= set(universe.cdg_genes())
    assert traces_that_fail(leads) == []


@pytest.mark.parametrize("method", THE_METHODS)
def test_every_lead_of_about_a_hundred_genes_that_are_not_cdg_genes_has_a_trail_too(method):
    """The methods say something about genes of every disease that the tables reach, and a trail that held for the CDG genes alone would hold for the genes it was looked at on."""
    genes = other_genes(method)
    assert 80 <= len(genes) <= 130
    assert not set(genes) & set(universe.cdg_genes())
    assert len(other_leads(method)) > 200
    assert traces_that_fail(other_leads(method)) == []


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The sentence of a lead is in its steps
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

THE_SENTENCE_OF_A_NEIGHBOUR = re.compile(r"(?P<item>.+?) is established for (?P<other>[^\s,]+), which (?P<how>.+)")
# What the sentence says of how the two genes are close, by grade, and what the first step says of the record that shows it, by grade and by the source it cites.
HOW_THE_SENTENCE_SAYS_IT = {"R1": "is in the same complex as {0}, or runs the same reaction", "R2": "shares a specific metabolite with {0}", "R3": "is on the same short pathway as {0}"}
HOW_THE_FIRST_STEP_SAYS_IT = {
    ("R1", "complex_portal"): "the same complex", ("R1", "human_gem"): "the same reaction", ("R2", "chebi"): "the same specific metabolite", ("R2", "human_gem"): "the same specific metabolite", ("R3", "reactome"): "the same short pathway",
}
THE_SENTENCE_OF_A_LIKENESS = re.compile(
    r"(?P<item>.+?) is established for (?P<lenders>.+?), (?P<kind>a gene of another disease|genes of (?P<count>[a-z]+) other diseases?), "
    r"among the (?P<five>[a-z]+) genes with a treatment established whose recorded clinical features are closest to those of (?P<gene>[^\s,]+) "
    r"\((?:the closest of them, (?P<closest>[^\s,]+), is )?alike by (?P<alike>[0-9.]+) on a scale of 0 to 1, by the Human Phenotype Ontology; in common: (?P<shared>.+)\): "
    r"a treatment of one may help the other, which has not been shown"
)


def what_is_wrong_with_a_borrowed_trail(lead: Candidate, steps: tuple[Link, ...]) -> list[str]:
    """What a borrowed trail gets wrong about its sentence: the two genes and the treatment it names, the kind of closeness it says, and that it is two steps."""
    gene, other = lead.gene, lead.via
    name = library.items(lead.track)[lead.item].name
    said = THE_SENTENCE_OF_A_NEIGHBOUR.fullmatch(lead.because)
    if not said or len(steps) != 2:
        return [f"{len(steps)} steps for the sentence {lead.because!r}"]
    first, second = steps
    wrong = []
    if (said["item"], said["other"]) != (name, other) or HOW_THE_SENTENCE_SAYS_IT[lead.grade].format(gene) != said["how"]:
        wrong.append("the sentence is not the one that the lead's treatment, gene and grade make")
    if first.start != f"{gene} and {other}":
        wrong.append(f"the first step starts from {first.start!r} and not from both genes")
    if (second.start, second.says) != (name, "is established for") or not second.end.startswith(f"{other}, a gene of "):
        wrong.append(f"the second step says {second.text!r} and not that {name} is established for {other}")
    how = HOW_THE_FIRST_STEP_SAYS_IT.get((lead.grade, first.source))
    if how is None or how not in first.says or not first.is_a_record:
        wrong.append(f"a lead of grade {lead.grade} has a first step that cites {first.source!r} and says {first.says!r}")
    return wrong


def test_a_borrowed_trail_is_the_two_steps_of_its_sentence_the_closeness_and_the_treatment_that_is_established():
    """The sentence says that a treatment is established for a gene that is close to this one, in one of three ways, and the trail is that and nothing else: the record of the closeness, then the record of the treatment."""
    problems = [f"{lead.gene} / {lead.item}: {wrong}" for lead in all_leads("borrowed") for wrong in what_is_wrong_with_a_borrowed_trail(lead, steps_of(lead))]
    assert problems == []
    assert {lead.grade for lead in all_leads("borrowed")} == {"R1", "R2", "R3"}


def what_is_wrong_with_a_phenotype_trail(lead: Candidate, steps: tuple[Link, ...]) -> list[str]:
    """What a phenotype trail gets wrong about its sentence: the closest gene, the number, the names of the features, the genes that lend the treatment, and how many diseases they are the genes of."""
    said = THE_SENTENCE_OF_A_LIKENESS.fullmatch(lead.because)
    if not said:
        return [f"the sentence is not one that the test can read: {lead.because!r}"]
    gene, name = lead.gene, library.items(lead.track)[lead.item].name
    lenders = re.split(r", | and ", said["lenders"])
    closest, many = lenders[0], len(lenders) > 1
    wrong = []
    if (said["item"], said["gene"], said["closest"] or closest, lead.via) != (name, gene, closest, closest):
        wrong.append("the sentence and the lead do not name the same treatment, gene and closest gene")
    groups = len({known.group(lender) for lender in lenders})
    if many != (said["count"] is not None) or (said["count"] is not None and WORDS.get(said["count"]) != groups) or lead.grade != ("F1" if groups >= 2 else "F2"):
        wrong.append(f"the sentence says {said['kind']!r} of {len(lenders)} genes in {groups} groups, and the grade is {lead.grade}")
    likeness, rest = steps[0], list(steps[1:])
    features = [step for step in rest if step.source == "hpo"]
    if rest[:len(features)] != features or not 1 <= len(features) <= phenotype_engine.FEATURES_NAMED:
        wrong.append("the steps that name features are not the ones straight after the first, or are not between one and the number that the sentence names")
    if len(steps) != 1 + len(features) + len(lenders) + (1 if many else 0):
        wrong.append(f"{len(steps)} steps for {len(features)} features and {len(lenders)} lending genes")
        return wrong
    if (likeness.says, likeness.end, likeness.source) != (f"are alike by {said['alike']}, on a scale of 0 to 1, to those it records for", closest, "") or not likeness.start.endswith(f" for {gene}"):
        wrong.append(f"the first step says {likeness.text!r}, and the sentence says {gene} is alike {closest} by {said['alike']}")
    if said["alike"] != f"{how_alike(gene, closest):.2f}":
        wrong.append(f"the sentence says {said['alike']} and the features that the tables hold say {how_alike(gene, closest):.2f}")
    if f"among the {said['five']} genes with a treatment established" not in likeness.note or ("the closest of the genes that lend it" in likeness.note) != many:
        wrong.append(f"the first step says {likeness.note!r} where the sentence says how many genes were asked and that {closest} is the closest")
    if joined([step.end for step in features]) != said["shared"] or any(step.start != f"{gene} and {closest}" for step in features):
        wrong.append("the features of the steps are not the ones the sentence names, in its order, for the same two genes")
    for lender, step in zip(lenders, rest[len(features):]):
        if not step.end.startswith(f"{lender}, a gene of "):
            wrong.append(f"the step for {lender} says {step.end!r}")
    if many and (steps[-1].start, steps[-1].says, steps[-1].end) != (joined(lenders), "are genes of", said["kind"].removeprefix("genes of ")):
        wrong.append(f"the last step says {steps[-1].text!r}, and the sentence says {said['kind']!r}")
    return wrong


def test_a_phenotype_trail_carries_every_number_and_name_of_its_sentence_in_the_words_the_sentence_uses():
    """The sentence names the closest gene and how alike it is, up to three features that the two share, every gene that lends the treatment and how many diseases they are the genes of. All of it is in the steps."""
    problems = [f"{lead.gene} / {lead.item}: {wrong}" for lead in all_leads("phenotype") for wrong in what_is_wrong_with_a_phenotype_trail(lead, steps_of(lead))]
    assert problems == []
    assert {lead.grade for lead in all_leads("phenotype")} == {"F1", "F2"}
    lengths = {len(steps_of(lead)) for lead in all_leads("phenotype")}
    assert min(lengths) >= 3 and max(lengths) <= 1 + phenotype_engine.FEATURES_NAMED + phenotype_engine.NEIGHBOURS + 1, lengths


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Every record that a step cites is in the table it came from
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def what_is_wrong_with_the_record_of_the_closeness(lead: Candidate, link: Link) -> list[str]:
    """What the step that says how two genes are close gets wrong when it is held to the tables: the record is not there, does not hold both genes, is not what the step says of it, or is not the most specific that would do."""
    gene, other = lead.gene, lead.via
    both = {gene, other}
    model = humangem.read()
    wrong: list[str] = []
    if lead.grade == "R1" and link.source == "complex_portal":
        genes, size, name = complexes().get(link.record, (frozenset(), 0, ""))
        if not both <= genes or size > relations.MAX_COMPLEX_MEMBERS:
            wrong.append(f"{link.record} is not a complex of {gene} and {other} that has at most {relations.MAX_COMPLEX_MEMBERS} proteins")
        elif (link.end, link.note) != (name, f"A complex of {size} proteins") or the_complexes_of(both)[:1] != [(size, link.record)]:
            wrong.append(f"{link.record} is {name!r}, with {size} proteins, and it is not the smallest complex of the two or the step does not say so: {link.end!r}, {link.note!r}")
    elif lead.grade == "R1" and link.source == "human_gem":
        reaction = model.reactions.get("R_" + link.record)
        if reaction is None or not both <= reaction.genes or len(reaction.genes) > THE_LARGEST_REACTION_OF_TWO_GENES:
            wrong.append(f"{link.record} is not a reaction of at most {THE_LARGEST_REACTION_OF_TWO_GENES} genes that both {gene} and {other} run")
        elif (link.end, link.note) != (plain(reaction.name), f"A reaction that only {len(reaction.genes)} genes of the model run") or the_reactions_of(both)[0] != (len(reaction.genes), reaction.rid):
            wrong.append(f"{link.record} is {reaction.name!r}, run by {len(reaction.genes)} genes, and it is not the reaction that the fewest run or the step does not say so: {link.end!r}, {link.note!r}")
        if the_complexes_of(both):
            wrong.append(f"{gene} and {other} are in a complex together, and a complex comes before a reaction")
    elif lead.grade == "R2" and link.source in ("chebi", "human_gem"):
        wrong += what_is_wrong_with_the_record_of_a_metabolite(gene, other, link)
    elif lead.grade == "R3" and link.source == "reactome":
        name, genes = pathways().get(link.record, ("", frozenset()))
        if not both <= genes or len(genes) > borrowed_engine.MAX_PATHWAY_GENES:
            wrong.append(f"{link.record} is not a pathway of at most {borrowed_engine.MAX_PATHWAY_GENES} genes that both {gene} and {other} are on")
        elif (link.end, link.note) != (name, f"A short pathway, with only {len(genes)} genes") or the_pathways_of(both)[0] != (len(genes), link.record):
            wrong.append(f"{link.record} is {name!r}, with {len(genes)} genes, and it is not the shortest pathway of the two or the step does not say so: {link.end!r}, {link.note!r}")
    else:
        wrong.append(f"a lead of grade {lead.grade} cites {link.source!r} to say how two genes are close")
    return wrong


def what_is_wrong_with_the_record_of_a_metabolite(gene: str, other: str, link: Link) -> list[str]:
    """The metabolite that a step names, held to the model: both genes run a reaction that makes or uses it, no more genes than the method allows act on it, it is the one that the fewest act on among those that ChEBI describes,
    and the two reactions that the note names are reactions of these genes that make or use it."""
    model = humangem.read()
    acting, of_gene = the_metabolites()
    pool = sorted(species for species in of_gene.get(gene, frozenset()) & of_gene.get(other, frozenset()) if len(acting[species]) <= borrowed_engine.MAX_GENES_PER_METABOLITE)
    named = [species for species in pool if (model.metabolite_chebi.get(species) if link.source == "chebi" else species.removeprefix("M_")) == link.record]
    found = [species for species in named if link.end == plain(model.metabolite_name[species]) and link.note == f"Only {len(acting[species])} genes of the Human-GEM model act on it"]
    if not found:
        return [f"{link.record} is not a metabolite that {gene} and {other} both act on, with at most {borrowed_engine.MAX_GENES_PER_METABOLITE} genes, called {link.end!r} with the count in {link.note!r}"]
    wrong = []
    described = [species for species in pool if species in model.metabolite_chebi]
    if link.source == "human_gem" and described:
        wrong.append(f"{link.record} has no identifier in ChEBI, and a metabolite that has one would do")
    if min(len(acting[species]) for species in found) != min(len(acting[species]) for species in (described or pool)):
        wrong.append(f"{link.record} is not the metabolite that the fewest genes act on")
    return wrong


def is_how_a_row_of_the_answer_keys_reads(link: Link, lender: str, chembl_id: str, row: dict) -> bool:
    """Whether a step is what a row of the answer keys says: the disease the row is about, and the one source it names, cited as a record where the registry has a page that opens it and in the step's own words where it has none."""
    if link.end != f"{lender}, a gene of {row['disorder'].strip()}":
        return False
    source = row["source"]
    if link.source in ("genereviews", "pubmed"):
        return re.search(re.escape(link.record) + r"(?![0-9])", source) is not None
    if link.source == "chembl":
        return link.record == chembl_id and "ChEMBL drug_indication" in source
    if link.source:
        return False
    approval = re.fullmatch(r"Source: approval by the US Food and Drug Administration, application NDA ([0-9]+) \(([A-Za-z-]+)(?:, ([0-9]{4}))?\)", link.note)
    if approval:
        return "_".join(["FDA_NDA", *(part for part in approval.groups() if part)]) == source.strip()
    listed = re.fullmatch(r"ChEMBL lists it as approved for this disease \(drug indication ([0-9]+)\)", link.note)
    return bool(listed) and not chembl_id and f"ChEMBL drug_indication {listed.group(1)}" in source


def is_how_a_published_record_reads(link: Link, lender: str, row: dict) -> bool:
    """Whether a step is what a published CDG record says: the form of the disease, what was seen, and the first of the papers it lists that the project checked, or in the step's own words that there is none."""
    seen = row["group_label"].strip()
    if link.end != f"{lender}, a gene of {row['disease_form'].strip()}" or not link.note.startswith(seen):
        return False
    listed = re.findall(r"PMID:([0-9]+)", row["evidence_records"])
    checked = [paper for paper in listed if paper in papers_that_were_checked()]
    if link.source == "pubmed":
        return bool(checked) and link.record == f"PMID:{checked[0]}" and link.note == seen + (f"; one of {len(listed)} papers it cites" if len(listed) > 1 else "")
    if link.source:
        return False
    nothing = "none of the records it cites is a paper that was checked" if any(part.strip() for part in row["evidence_records"].split(";")) else "no source was kept for this record"
    return not checked and link.note == f"{seen}; {nothing}"


def what_is_wrong_with_the_step_that_says_it_is_established(lender: str, track: str, item: str, link: Link) -> list[str]:
    """What the step that says a treatment is established for a gene gets wrong when it is held to the rows that say so: a strict row of the answer keys comes before a weak one, and a record of patients before one of a laboratory model."""
    treatment = library.items(track)[item]
    wrong = []
    if (link.start, link.says) != (treatment.name, "is established for"):
        wrong.append(f"the step says {link.start!r} {link.says!r} and not that {treatment.name} is established")
    if (track, item) not in known.established(lender):
        wrong.append(f"{item} is not established for {lender} in the answer keys or the published records")
    answers = answer_rows().get((lender, track, item), [])
    strict = [row for row in answers if row["label"] == "positive_strict"]
    published = published_rows().get((lender, track, item), [])
    patients_first = [row for row in published if row["group"] == min(found["group"] for found in published)]
    if not (any(is_how_a_row_of_the_answer_keys_reads(link, lender, treatment.chembl_id, row) for row in strict or answers) or any(is_how_a_published_record_reads(link, lender, row) for row in patients_first)):
        wrong.append(f"no row of the answer keys or the published records says what the step says of {lender}: {link.end!r}, {link.record or link.note!r}")
    return wrong


def test_the_record_that_says_how_two_genes_are_close_is_in_its_table_holds_both_genes_and_is_the_most_specific():
    """Complex Portal, Human-GEM and Reactome are read again from their files. A complex comes before a reaction, and where more than one record would do the smallest is the one that is cited."""
    problems = [f"{lead.gene} / {lead.via}: {wrong}" for lead in all_leads("borrowed") for wrong in what_is_wrong_with_the_record_of_the_closeness(lead, steps_of(lead)[0])]
    assert problems == []
    cited = {steps_of(lead)[0].source for lead in all_leads("borrowed")}
    assert cited == {"complex_portal", "human_gem", "chebi", "reactome"}, "every kind of record that the method can cite is cited by some lead, and so is held to its table here"


@pytest.mark.parametrize("method", THE_METHODS)
def test_the_step_that_says_a_treatment_is_established_is_what_a_row_of_the_answer_keys_or_the_published_records_says(method):
    """Every gene that lends a treatment is cited from the row that says it: the disease, the paper, the chapter, the compound, or in words where the registry has nothing that opens the source."""
    problems = []
    for lead in all_leads(method):
        steps = steps_of(lead)
        lenders = [steps[-1]] if method == "borrowed" else [step for step in steps if step.says == "is established for"]
        names = [lead.via] if method == "borrowed" else [step.end.split(",")[0] for step in lenders]
        for lender, step in zip(names, lenders):
            problems += [f"{lead.gene} / {lender}: {wrong}" for wrong in what_is_wrong_with_the_step_that_says_it_is_established(lender, lead.track, lead.item, step)]
    assert problems == []
    cited = {step.source for lead in all_leads(method) for step in steps_of(lead) if step.says == "is established for"}
    assert {"genereviews", "pubmed", ""} <= cited, "a chapter, a paper and a source that is said in words are all among the leads, and so are all held to their rows"


def what_is_wrong_with_the_record_of_a_feature(gene: str, closest: str, link: Link) -> list[str]:
    """The feature that a step names, held to the tables of the ontology: its code is in the address and names the same feature, both genes show it, and the note counts the genes that show it."""
    terms, shown = the_ontology()
    found = re.search(r"HP:[0-9]+", link.url)
    code = found.group(0) if found else ""
    term = terms.get(code)
    if term is None:
        return [f"the address {link.url!r} holds no code of a feature that the table of terms knows"]
    wrong = []
    if link.end != term["name"] or link.record != term["name"]:
        wrong.append(f"{code} is {term['name']!r}, and the step says {link.end!r} and records {link.record!r}")
    if code not in shown[gene] or code not in shown[closest]:
        wrong.append(f"{gene} and {closest} do not both show {term['name']!r}")
    if link.note != f"Shown by {int(term['genes']):,} of the {len(shown):,} genes with clinical features recorded":
        wrong.append(f"{term['name']!r} is shown by {term['genes']} of {len(shown)} genes, and the step says {link.note!r}")
    return wrong


def test_every_feature_a_phenotype_trail_names_is_in_the_ontology_shown_by_both_genes_and_one_of_the_ones_that_weigh_most():
    """The sentence names the features that both genes show and that weigh most, a tie going to the name. The ontology is read again from its two files, and the features of a gene are what is recorded for it and what each is a kind of."""
    terms, shown = the_ontology()
    problems = []
    for lead in all_leads("phenotype"):
        steps = steps_of(lead)
        closest = steps[0].end
        features = [step for step in steps if step.source == "hpo"]
        problems += [f"{lead.gene} / {closest}: {wrong}" for step in features for wrong in what_is_wrong_with_the_record_of_a_feature(lead.gene, closest, step)]
        heaviest = sorted(shown[lead.gene] & shown[closest], key=lambda code: (-int(terms[code]["weight"]), terms[code]["name"], code))[:phenotype_engine.FEATURES_NAMED]
        if [terms[code]["name"] for code in heaviest] != [step.end for step in features]:
            problems.append(f"{lead.gene} / {closest}: the features of the steps are not the ones that weigh most among those that both show")
    assert problems == []


def test_how_alike_the_first_step_says_two_genes_are_is_what_the_features_in_the_tables_say_and_the_closest_gene_is_the_first_to_lend():
    """The number is worked out again, from the two files of the ontology, as the weight of what both genes show over the weight of what either shows. The lenders follow in the order of how alike they are."""
    for lead in all_leads("phenotype")[::7]:
        steps = steps_of(lead)
        lenders = [step.end.split(",")[0] for step in steps if step.says == "is established for"]
        likeness = [how_alike(lead.gene, lender) for lender in lenders]
        assert likeness == sorted(likeness, reverse=True), f"{lead.gene}: the genes that lend {lead.item} are not in the order of how alike they are"
        assert steps[0].end == lenders[0] == lead.via
        assert steps[0].says == f"are alike by {likeness[0]:.2f}, on a scale of 0 to 1, to those it records for"


THE_ADDRESS_OF = {
    "complex_portal": lambda link: sources.complex_portal(link.record),
    "reactome": lambda link: sources.reactome(link.record),
    "pubmed": lambda link: sources.pubmed(link.record.removeprefix("PMID:")),
    "genereviews": lambda link: sources.genereviews(link.record),
    "chebi": lambda link: sources.chebi(link.record),
    "chembl": lambda link: sources.chembl(link.record),
    "hpo": lambda link: sources.hpo(re.search(r"HP:[0-9]+", link.url).group(0)),
    "human_gem": lambda link: sources.HUMAN_GEM,
}


@pytest.mark.parametrize("method", THE_METHODS)
def test_every_address_is_an_https_address_that_the_registry_makes_for_the_record_and_a_step_without_a_record_has_none(method):
    """A step that cites a record names the source from the registry, the identifier as the source writes it and an address that the registry made from it. A step that is the method's own cites nothing."""
    used: set[str] = set()
    for lead in all_leads(method):
        for link in steps_of(lead):
            if link.source:
                used.add(link.source)
                assert link.source in sources.SOURCES, link
                assert link.record == link.record.strip() and link.record, link
                assert link.url.startswith("https://") and " " not in link.url, link
                assert link.url == THE_ADDRESS_OF[link.source](link), link
            else:
                assert (link.record, link.url) == ("", ""), link
    assert used >= {"borrowed": {"complex_portal", "human_gem", "chebi", "reactome", "genereviews", "pubmed"}, "phenotype": {"hpo", "genereviews", "pubmed"}}[method]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What a reader reads
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

# What a reader must never have to translate: the name of a file, a code from the benchmark, a code of the ontology, a name from the package, a machine path, a dash that is not a hyphen.
# These are the rules of `NOT_IN_FRONT_OF_A_READER` in `tests/test_v8_pages.py`, copied here so that a trail is held to what the public pages are held to.
# Names are put together there, and here, and not written out, so that this file does not itself name what the rest of the package must not.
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
THE_LONGEST_NOTE = 160


def broken_rules_in(texts: list[str], leave_out: tuple[str, ...] = ()) -> list[str]:
    found = []
    for text in texts:
        for what, pattern in NOT_IN_FRONT_OF_A_READER.items():
            if what not in leave_out and (match := re.search(pattern, text)):
                found.append(f"{what}: {match.group(0)!r} in {text[:100]!r}")
    return found


@pytest.mark.parametrize("method", THE_METHODS)
def test_no_step_says_anything_a_reader_would_have_to_translate(method):
    """The words of a step are read as `start says end`, with a note beside them. The names of things are the sources' own words, and a gene symbol or a vitamin can look like a score code, so the two ends are not held to that rule; the words between them and the note are."""
    said: dict[str, set[str]] = {"start": set(), "says": set(), "end": set(), "note": set()}
    for lead in all_leads(method):
        for link in steps_of(lead):
            for part, texts in said.items():
                texts.add(getattr(link, part))
    assert broken_rules_in(sorted(said["start"] | said["end"]), leave_out=("a score code",)) == []
    assert broken_rules_in(sorted(said["says"] | said["note"])) == []
    assert [text for texts in said.values() for text in texts if text != text.strip() or "  " in text] == [], "a text with a space at either end, or two spaces in a row"
    assert max(map(len, said["note"])) <= THE_LONGEST_NOTE, "a note is for what a reader needs and is no longer than a line"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The same on every run
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_trail_is_the_same_whatever_order_python_holds_its_sets_in():
    """Python orders a set of strings by a hash that changes from run to run, so a builder that took the first of a set would write a different trail on every machine.
    The steps of every lead of the 198 CDG genes are made in two fresh runs with two seeds and must come out the same. They are compared lead by lead and not in the order the method proposes the leads in,
    which is the method's own and which `borrowed` takes from a set."""
    program = (
        f"import hashlib, sys; sys.path.insert(0, {str(paths.PACKAGE)!r});"
        "from rp8 import nominate, universe; from rp8.engines import borrowed, phenotype; from rp8.tables import trail;"
        "records = sorted(repr((lead.gene, lead.track, lead.item, lead.method, trail.trace(lead))) for engine in (borrowed, phenotype) for gene in universe.cdg_genes() for found in nominate.reasons_for(gene, methods=(engine,)).values() for lead in found);"
        "print(hash('x'), len(records), hashlib.sha256('\\n'.join(records).encode()).hexdigest())"
    )
    seen = {}
    for seed in ("0", "1"):
        done = subprocess.run([sys.executable, "-c", program], capture_output=True, text=True, env={**os.environ, "PYTHONHASHSEED": seed}, cwd=paths.PACKAGE.parent)
        assert done.returncode == 0, done.stdout + done.stderr
        seen[seed] = done.stdout.split()
    assert seen["0"][0] != seen["1"][0], "the two runs ordered their sets in the same way, so they say nothing"
    assert int(seen["0"][1]) == len(cdg_leads("borrowed")) + len(cdg_leads("phenotype")), "the runs did not make a trail for every lead"
    assert seen["0"][1:] == seen["1"][1:], "a trail depends on the hash seed"


@pytest.mark.parametrize("method", THE_METHODS)
def test_a_trail_is_the_same_when_it_is_made_again(method):
    """Nothing about a trail depends on what was traced before it."""
    for lead in cdg_leads(method)[::11]:
        assert trail.trace(lead) == steps_of(lead)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A lead that does not agree with its sentence has no trail
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_borrowed_lead_that_is_not_the_one_the_method_writes_has_no_trail():
    """The trail is rebuilt from the tables and its sentence is compared with the lead's, so a lead that was changed, or that is about another gene, is a fault and not a trail of something else."""
    lead = the_lead("borrowed", "A4GALT", "MIGALASTAT", "GLA")
    assert len(trail.trace(lead)) == 2
    for changed in (
        dataclasses.replace(lead, because=lead.because.replace("shares a specific metabolite with", "runs the same reaction as")),
        dataclasses.replace(lead, because=lead.because.replace("is established", "is approved")),
        dataclasses.replace(lead, grade="R1"),
        dataclasses.replace(lead, via="NOGENE"),
    ):
        with pytest.raises(CannotTrace):
            trail.trace(changed)


def test_a_phenotype_lead_that_is_not_the_one_the_method_writes_has_no_trail():
    lead = the_lead("phenotype", "PMM2", "mannose", "MPI")
    assert len(trail.trace(lead)) == 7
    for changed in (
        dataclasses.replace(lead, because=lead.because.replace("alike by 0.18", "alike by 0.19")),
        dataclasses.replace(lead, because=lead.because.replace("Reduced factor XI activity", "Hyperuricemia")),
        dataclasses.replace(lead, grade="F2"),
        dataclasses.replace(lead, via="ALG1"),
        dataclasses.replace(lead, item="NOT:AN:ITEM"),
    ):
        with pytest.raises(CannotTrace):
            trail.trace(changed)


def test_two_genes_that_are_not_close_have_no_step_and_a_treatment_that_is_not_established_has_none_either():
    with pytest.raises(CannotTrace):
        borrowed_trails.related("A4GALT", "NOGENE", "R1")
    with pytest.raises(CannotTrace):
        borrowed_trails.established_for(library.NUTRIENT, next(iter(library.items(library.NUTRIENT))), "NOGENE")


@pytest.mark.parametrize("source, cited", [
    ("GeneReviews NBK1292; https://www.ncbi.nlm.nih.gov/books/NBK1292/", ("genereviews", "NBK1292", "https://www.ncbi.nlm.nih.gov/books/NBK1292/")),
    ("GeneReviews:NBK1292", ("genereviews", "NBK1292", "https://www.ncbi.nlm.nih.gov/books/NBK1292/")),
    ("PMID:25778940; doi:10.1000/example; https://pmc.ncbi.nlm.nih.gov/articles/PMC1/", ("pubmed", "PMID:25778940", "https://pubmed.ncbi.nlm.nih.gov/25778940/")),
    ("PMID:25778940", ("pubmed", "PMID:25778940", "https://pubmed.ncbi.nlm.nih.gov/25778940/")),
])
def test_a_source_of_the_answer_keys_that_the_registry_can_open_is_cited_as_the_record_it_names(source, cited):
    found = borrowed_trails._cited(source, "")
    assert (found.source, found.record, found.url, found.note) == (*cited, "")


def test_a_drug_indication_of_chembl_is_cited_as_the_compound_where_the_catalogue_has_one_and_in_words_where_it_has_none():
    """The registry opens a compound of ChEMBL and has no page for the record of an indication, so a compound that the catalogue does not hold leaves the step the method's own."""
    source = "ChEMBL drug_indication 145700; https://www.ebi.ac.uk/chembl/api/data/drug_indication/145700"
    said = "ChEMBL lists it as approved for this disease (drug indication 145700)"
    with_a_compound = borrowed_trails._cited(source, "CHEMBL1201288")
    assert (with_a_compound.source, with_a_compound.record, with_a_compound.url, with_a_compound.note) == ("chembl", "CHEMBL1201288", sources.chembl("CHEMBL1201288"), said)
    without = borrowed_trails._cited(source, "")
    assert (without.source, without.record, without.url, without.note) == ("", "", "", said)


@pytest.mark.parametrize("source, said", [
    ("FDA_NDA_123456_Example", "Source: approval by the US Food and Drug Administration, application NDA 123456 (Example)"),
    ("FDA_NDA_123456_Example_2020", "Source: approval by the US Food and Drug Administration, application NDA 123456 (Example, 2020)"),
])
def test_an_approval_of_the_us_regulator_is_said_in_words_because_the_registry_has_no_page_for_it(source, said):
    found = borrowed_trails._cited(source, "CHEMBL1201288")
    assert (found.source, found.record, found.url, found.note) == ("", "", "", said)


def test_a_source_that_the_builder_does_not_know_how_to_cite_stops_the_build():
    with pytest.raises(CannotTrace):
        borrowed_trails._cited("a note that names no record at all", "")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Leads whose records were opened by hand
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

THE_USED_IN_PATIENTS = "Used in patients with this condition, aimed at its cause, with benefit reported and no report of harm or failure"
THE_LABORATORY_MODEL = "Worked in a laboratory model of this condition"


def test_galactose_for_slc35a3_goes_through_the_reaction_that_it_and_slc35a2_run_and_the_paper_on_slc35a2_cdg():
    """Opened by hand: PubMed 25778940 is "A new case of UDP-galactose transporter deficiency (SLC35A2-CDG): molecular basis, clinical phenotype, and therapeutic approach", and the project lists six papers for the record.
    The reaction is read from the model, which gives it six genes, SLC35A3 and SLC35A2 among them, and no complex of Complex Portal holds both genes, which is why a reaction is cited and not a complex."""
    lead = the_lead("borrowed", "SLC35A3", "galactose", "SLC35A2")
    assert lead.grade == "R1"
    assert steps_of(lead) == (
        Link(start="SLC35A3 and SLC35A2", says="both run the same reaction,", end="transport of UDP-N-acetylglucosamine (cytosol to Golgi apparatus)",
             source="human_gem", record="MAR07435", url=sources.HUMAN_GEM, note="A reaction that only 6 genes of the model run"),
        Link(start="galactose", says="is established for", end="SLC35A2, a gene of SLC35A2-CDG",
             source="pubmed", record="PMID:25778940", url="https://pubmed.ncbi.nlm.nih.gov/25778940/", note=f"{THE_USED_IN_PATIENTS}; one of 6 papers it cites"),
    )


def test_betaine_for_ogt_goes_through_the_complex_that_it_and_hcfc1_are_in_and_the_chapter_on_the_cobalamin_disorders():
    """Opened by hand: CPX-809 is a complex of nine proteins that holds both OGT and HCFC1, and NBK1328 is the GeneReviews chapter "Disorders of Intracellular Cobalamin Metabolism"."""
    lead = the_lead("borrowed", "OGT", "betaine", "HCFC1")
    assert lead.grade == "R1"
    assert steps_of(lead) == (
        Link(start="OGT and HCFC1", says="are both members of the same complex,", end="NSL histone acetyltransferase complex",
             source="complex_portal", record="CPX-809", url="https://www.ebi.ac.uk/complexportal/complex/CPX-809", note="A complex of 9 proteins"),
        Link(start="betaine", says="is established for", end="HCFC1, a gene of Disorders of Intracellular Cobalamin Metabolism",
             source="genereviews", record="NBK1328", url="https://www.ncbi.nlm.nih.gov/books/NBK1328/"),
    )


def test_migalastat_for_a4galt_goes_through_the_metabolite_that_both_genes_act_on_and_the_chapter_on_fabry_disease():
    """Opened by hand: ChEBI 18313 is globotriaosylceramide, and NBK1292 is the GeneReviews chapter "Fabry Disease"."""
    lead = the_lead("borrowed", "A4GALT", "MIGALASTAT", "GLA")
    assert lead.grade == "R2"
    assert steps_of(lead) == (
        Link(start="A4GALT and GLA", says="both take part in reactions that make or use the same specific metabolite,", end="globotriaosylceramide",
             source="chebi", record="CHEBI:18313", url="https://www.ebi.ac.uk/chebi/CHEBI:18313", note="Only 5 genes of the Human-GEM model act on it"),
        Link(start="MIGALASTAT", says="is established for", end="GLA, a gene of Fabry Disease", source="genereviews", record="NBK1292", url="https://www.ncbi.nlm.nih.gov/books/NBK1292/"),
    )


def test_6_deoxy_l_galactose_for_slc35a3_goes_through_the_pathway_of_nucleotide_sugar_transporters_and_the_paper_on_slc35c1_cdg():
    """Opened by hand: Reactome R-HSA-727802 is "Transport of nucleotide sugars", and PubMed 32992000 is "Incidental diagnosis of leukocyte adhesion deficiency type II following ABO typing"."""
    lead = the_lead("borrowed", "SLC35A3", "6-deoxy-L-galactose", "SLC35C1")
    assert lead.grade == "R3"
    assert steps_of(lead) == (
        Link(start="SLC35A3 and SLC35C1", says="are both on the same short pathway,", end="Transport of nucleotide sugars",
             source="reactome", record="R-HSA-727802", url="https://reactome.org/content/detail/R-HSA-727802", note="A short pathway, with only 9 genes"),
        Link(start="6-deoxy-L-galactose", says="is established for", end="SLC35C1, a gene of SLC35C1-CDG",
             source="pubmed", record="PMID:32992000", url="https://pubmed.ncbi.nlm.nih.gov/32992000/", note=f"{THE_USED_IN_PATIENTS}; one of 5 papers it cites"),
    )


def test_prochlorperazine_for_alg1_ends_in_a_record_with_no_address_where_the_published_record_cites_no_source():
    """Opened by hand: Reactome R-HSA-446193 is "Biosynthesis of the N-glycan precursor (dolichol lipid-linked oligosaccharide, LLO) and transfer to a nascent protein". The published record for DPAGT1 reports a rescue in a laboratory model
    and lists no source, so it is said in words and no paper is made up for it."""
    lead = the_lead("borrowed", "ALG1", "PROCHLORPERAZINE", "DPAGT1")
    assert lead.grade == "R3"
    assert steps_of(lead) == (
        Link(start="ALG1 and DPAGT1", says="are both on the same short pathway,", end="Biosynthesis of the N-glycan precursor (dolichol lipid-linked oligosaccharide, LLO) and transfer to a nascent protein",
             source="reactome", record="R-HSA-446193", url="https://reactome.org/content/detail/R-HSA-446193", note="A short pathway, with only 15 genes"),
        Link(start="PROCHLORPERAZINE", says="is established for", end="DPAGT1, a gene of DPAGT1-CDG", note=f"{THE_LABORATORY_MODEL}; no source was kept for this record", unlinked=True),
    )


def test_mannose_for_pmm2_is_alike_by_three_features_of_mpi_and_established_for_mpi_and_alg1_which_are_two_diseases():
    """Opened by hand: HP:0001929, HP:0001976 and HP:0010988 are "Reduced factor XI activity", "Reduced antithrombin III activity" and "Abnormality of the extrinsic pathway" in the ontology.
    PubMed 10484808 is "Hyperinsulinemic hypoglycemia as a presenting sign in phosphomannose isomerase deficiency", and PubMed 26430078 is "A Novel N-Tetrasaccharide in Patients with Congenital Disorders of Glycosylation",
    which names the ALG1, PMM2 and MPI deficiencies."""
    lead = the_lead("phenotype", "PMM2", "mannose", "MPI")
    assert lead.grade == "F1"
    assert steps_of(lead) == (
        Link(start="The clinical features that the Human Phenotype Ontology records for PMM2", says="are alike by 0.18, on a scale of 0 to 1, to those it records for", end="MPI",
             note="It is the closest of the genes that lend it, and among the five genes with a treatment established whose recorded clinical features are closest"),
        Link(start="PMM2 and MPI", says="both show the clinical feature", end="Reduced factor XI activity", source="hpo", record="Reduced factor XI activity", url=sources.hpo("HP:0001929"),
             note="Shown by 13 of the 5,225 genes with clinical features recorded"),
        Link(start="PMM2 and MPI", says="both show the clinical feature", end="Reduced antithrombin III activity", source="hpo", record="Reduced antithrombin III activity", url=sources.hpo("HP:0001976"),
             note="Shown by 16 of the 5,225 genes with clinical features recorded"),
        Link(start="PMM2 and MPI", says="both show the clinical feature", end="Abnormality of the extrinsic pathway", source="hpo", record="Abnormality of the extrinsic pathway", url=sources.hpo("HP:0010988"),
             note="Shown by 19 of the 5,225 genes with clinical features recorded"),
        Link(start="mannose", says="is established for", end="MPI, a gene of MPI-CDG", source="pubmed", record="PMID:10484808", url="https://pubmed.ncbi.nlm.nih.gov/10484808/", note=f"{THE_USED_IN_PATIENTS}; one of 24 papers it cites"),
        Link(start="mannose", says="is established for", end="ALG1, a gene of ALG1-CDG", source="pubmed", record="PMID:26430078", url="https://pubmed.ncbi.nlm.nih.gov/26430078/", note=THE_LABORATORY_MODEL),
        Link(start="MPI and ALG1", says="are genes of", end="two other diseases", note="Genes of one disease count as one, and so do genes of one complex"),
    )


def test_galactose_for_pmm2_is_alike_by_three_features_of_slc35a2_which_alone_lends_it():
    """Opened by hand: HP:0002925, HP:0003160 and HP:0012347 are "Elevated circulating thyroid-stimulating hormone concentration", "Abnormal isoelectric focusing of serum transferrin" and "Abnormal protein N-linked glycosylation"
    in the ontology, and PubMed 25778940 is the paper on SLC35A2-CDG. One gene lends it, so there is no last step that counts diseases."""
    lead = the_lead("phenotype", "PMM2", "galactose", "SLC35A2")
    assert lead.grade == "F2"
    assert steps_of(lead) == (
        Link(start="The clinical features that the Human Phenotype Ontology records for PMM2", says="are alike by 0.18, on a scale of 0 to 1, to those it records for", end="SLC35A2",
             note="It is among the five genes with a treatment established whose recorded clinical features are closest"),
        Link(start="PMM2 and SLC35A2", says="both show the clinical feature", end="Elevated circulating thyroid-stimulating hormone concentration", source="hpo", record="Elevated circulating thyroid-stimulating hormone concentration",
             url=sources.hpo("HP:0002925"), note="Shown by 32 of the 5,225 genes with clinical features recorded"),
        Link(start="PMM2 and SLC35A2", says="both show the clinical feature", end="Abnormal isoelectric focusing of serum transferrin", source="hpo", record="Abnormal isoelectric focusing of serum transferrin",
             url=sources.hpo("HP:0003160"), note="Shown by 49 of the 5,225 genes with clinical features recorded"),
        Link(start="PMM2 and SLC35A2", says="both show the clinical feature", end="Abnormal protein N-linked glycosylation", source="hpo", record="Abnormal protein N-linked glycosylation",
             url=sources.hpo("HP:0012347"), note="Shown by 50 of the 5,225 genes with clinical features recorded"),
        Link(start="galactose", says="is established for", end="SLC35A2, a gene of SLC35A2-CDG", source="pubmed", record="PMID:25778940", url="https://pubmed.ncbi.nlm.nih.gov/25778940/", note=f"{THE_USED_IN_PATIENTS}; one of 6 papers it cites"),
    )


def test_glucose_for_aldob_is_alike_by_three_features_of_fbp1_and_established_for_fbp1_and_cpt1a_from_two_chapters():
    """Opened by hand: HP:0002149, HP:0010932 and HP:6000231 are "Hyperuricemia", "Abnormal circulating nucleobase concentration" and "Abnormal tissue enzyme concentration or activity" in the ontology,
    and the GeneReviews books NBK550349 and NBK1527 are the chapters on fructose-1,6-bisphosphatase 1 deficiency and on CPT1A deficiency."""
    lead = the_lead("phenotype", "ALDOB", "glucose", "FBP1")
    assert lead.grade == "F1"
    assert steps_of(lead) == (
        Link(start="The clinical features that the Human Phenotype Ontology records for ALDOB", says="are alike by 0.23, on a scale of 0 to 1, to those it records for", end="FBP1",
             note="It is the closest of the genes that lend it, and among the five genes with a treatment established whose recorded clinical features are closest"),
        Link(start="ALDOB and FBP1", says="both show the clinical feature", end="Hyperuricemia", source="hpo", record="Hyperuricemia", url=sources.hpo("HP:0002149"),
             note="Shown by 33 of the 5,225 genes with clinical features recorded"),
        Link(start="ALDOB and FBP1", says="both show the clinical feature", end="Abnormal circulating nucleobase concentration", source="hpo", record="Abnormal circulating nucleobase concentration",
             url=sources.hpo("HP:0010932"), note="Shown by 53 of the 5,225 genes with clinical features recorded"),
        Link(start="ALDOB and FBP1", says="both show the clinical feature", end="Abnormal tissue enzyme concentration or activity", source="hpo", record="Abnormal tissue enzyme concentration or activity",
             url=sources.hpo("HP:6000231"), note="Shown by 92 of the 5,225 genes with clinical features recorded"),
        Link(start="glucose", says="is established for", end="FBP1, a gene of Fructose-1,6-Bisphosphatase 1 Deficiency", source="genereviews", record="NBK550349", url="https://www.ncbi.nlm.nih.gov/books/NBK550349/"),
        Link(start="glucose", says="is established for", end="CPT1A, a gene of Carnitine palmitoyltransferase 1A deficiency", source="genereviews", record="NBK1527", url="https://www.ncbi.nlm.nih.gov/books/NBK1527/"),
        Link(start="FBP1 and CPT1A", says="are genes of", end="two other diseases", note="Genes of one disease count as one, and so do genes of one complex"),
    )


def test_dantrolene_for_alg14_ends_in_a_record_with_no_address_because_the_registry_has_no_page_for_an_approval():
    """Opened by hand: the application 017443 is Dantrium on the list of the US Food and Drug Administration, and HP:0011807, HP:0003403 and HP:0100285 are the three features that the steps name, as the ontology writes them."""
    lead = the_lead("phenotype", "ALG14", "DANTROLENE", "RYR1")
    assert lead.grade == "F2"
    assert steps_of(lead) == (
        Link(start="The clinical features that the Human Phenotype Ontology records for ALG14", says="are alike by 0.19, on a scale of 0 to 1, to those it records for", end="RYR1",
             note="It is among the five genes with a treatment established whose recorded clinical features are closest"),
        Link(start="ALG14 and RYR1", says="both show the clinical feature", end="Type 1 muscle fiber atrophy", source="hpo", record="Type 1 muscle fiber atrophy", url=sources.hpo("HP:0011807"),
             note="Shown by 18 of the 5,225 genes with clinical features recorded"),
        Link(start="ALG14 and RYR1", says="both show the clinical feature", end="EMG: decremental response of compound muscle action potential to repetitive nerve stimulation", source="hpo",
             record="EMG: decremental response of compound muscle action potential to repetitive nerve stimulation", url=sources.hpo("HP:0003403"), note="Shown by 29 of the 5,225 genes with clinical features recorded"),
        Link(start="ALG14 and RYR1", says="both show the clinical feature", end="EMG: impaired neuromuscular transmission", source="hpo", record="EMG: impaired neuromuscular transmission", url=sources.hpo("HP:0100285"),
             note="Shown by 31 of the 5,225 genes with clinical features recorded"),
        Link(start="DANTROLENE", says="is established for", end="RYR1, a gene of Malignant hyperthermia susceptibility",
             note="Source: approval by the US Food and Drug Administration, application NDA 017443 (Dantrium)", unlinked=True),
    )
