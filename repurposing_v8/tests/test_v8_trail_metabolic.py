"""The trails of the four methods that reason on the metabolic model: upstream, supply, bypass and donor, held to the sentence of every lead they have for the 198 genes.

These four methods are proposed only for the genes of the project (they read tables that were made for those genes), so the pass is over the 198, and every reason of every lead is traced and held to what its sentence says:
the reactions are reactions of the model that the gene named runs, the compounds are compounds of ChEBI, the numbers of the sentence are the numbers of the steps, and a claim that no record says in so many words says so.
`test_v8_trail_builders.py` does the same for the methods that read one table each, and the two other test modules of this family for borrowing and for look-alikes.
"""
from __future__ import annotations

import re
import warnings
from collections import Counter, defaultdict
from dataclasses import dataclass, field

import pytest

from rp8 import humangem, library, nominate
from rp8.candidates import Candidate
from rp8.engines import bypass, donor, supply, upstream
from rp8.tables import trail, trail_sources as sources
from rp8.tables.trails import bypass as bypass_trail, donor as donor_trail, supply as supply_trail, upstream as upstream_trail
from rp8.universe import cdg_genes

THE_METHODS = (upstream, supply, bypass, donor)
GRADES = {"upstream": ("U1", "U2", "U3"), "supply": ("S1", "S2", "S3", "S4"), "bypass": ("B1", "B2"), "donor": ("D1", "D2")}
MOST_EXAMPLES = 4


@dataclass
class Walk:
    reasons: Counter = field(default_factory=Counter)
    broken: dict[str, list[str]] = field(default_factory=lambda: defaultdict(list))
    howmany: Counter = field(default_factory=Counter)
    saw: Counter = field(default_factory=Counter)

    def keep(self, rule: str, holds: bool, candidate: Candidate, detail: str = "") -> None:
        self.saw[rule] += 1
        if not holds:
            self.howmany[rule] += 1
            if len(self.broken[rule]) < MOST_EXAMPLES:
                self.broken[rule].append(f"{candidate.bin} {candidate.gene} / {candidate.item} {detail}".strip())


def the_model_steps(candidate: Candidate, links: list, walk: Walk) -> None:
    """Every reaction a step cites is a reaction of the model, with its identifier, and every step of ChEBI is a compound with an address that opens it."""
    model = humangem.read()
    for link in links:
        if link.source == "human_gem":
            reaction = model.reactions.get(f"R_{link.record}")
            walk.keep("a reaction that a step cites is a reaction of the model", reaction is not None and link.url == sources.HUMAN_GEM, candidate, link.record)
            called = reaction.name.replace("_", " ").strip() if reaction is not None else ""
            unnamed = called in ("", link.record)                  # a reaction that the model names by its own code has no name that a reader reads
            walk.keep("a reaction that a step cites is named in the step, or the step says that the model gives it no name", reaction is not None and (("a reaction that the model gives no name" in link.end + link.start) if unnamed else f"the reaction '{called}'" in link.end + link.start), candidate, link.text)
        if link.source == "chebi":
            walk.keep("a compound of ChEBI is cited by its number, with an address that opens it", bool(re.fullmatch(r"CHEBI:\d+", link.record)) and link.url == sources.chebi(link.record) and link.says == "is described in", candidate, link.record)


def check_bypass(candidate: Candidate, links: list, walk: Walk) -> None:
    gene, model = candidate.gene, humangem.read()
    reactions = [link for link in links if link.source == "human_gem"]
    last = links[-1]
    walk.keep("bypass: one to three reactions of the gene, the nutrient as a compound and the screen's answer, which is the method's own", 1 <= len(reactions) <= bypass_trail.MOST_REACTIONS and links[len(reactions)].source == "chebi" and not last.is_a_record and len(links) == len(reactions) + 2, candidate, str([link.source for link in links]))
    walk.keep("bypass: each reaction is one the model lists against the gene", all(link.start == gene and gene in model.reactions[f"R_{link.record}"].genes for link in reactions), candidate)
    for link in reactions:
        if "cannot run without the gene" in link.note:
            ways = model.reactions[f"R_{link.record}"].ways
            walk.keep("bypass: a reaction said to stop without the gene stops without it, in every way the model lists to run it", bool(ways) and all(gene in way for way in ways), candidate, link.record)
    name = library.items(candidate.track)[candidate.item].name
    walk.keep("bypass: the last step is the sentence of the lead and says what the route reaches", last.says == "feeds a route that still reaches" and last.start == f"With {gene} switched off in the metabolic model, {name}" and f"still reaches {last.end}" in candidate.because, candidate, last.text)
    walk.keep("bypass: the whole of it is grade B1 and part of it grade B2", last.end.startswith("the whole") == (candidate.grade == "B1") and last.end.startswith("part") == (candidate.grade == "B2"), candidate, last.end)
    walk.keep("bypass: the score of the note is the score of the lead", f"score {candidate.strength:.2f} of 1" in last.note and "kept no route" in last.note, candidate, last.note[:60])


def check_donor(candidate: Candidate, links: list, walk: Walk) -> None:
    gene, via = candidate.gene, candidate.via
    carrier = candidate.grade == "D1"
    name = library.items(candidate.track)[candidate.item].name
    first, last_but_one = links[0], links[-2]
    walk.keep("donor: the first step is the table's, says carrying for D1 and using for D2, and says the table was written by hand", not first.is_a_record and first.start == gene and first.end == f"the sugar donor {via}" and first.says.endswith("carrying" if carrier else "using") and donor_trail.THE_TABLE_WAS_WRITTEN_BY_HAND in first.note, candidate, first.text)
    walk.keep("donor: the sentence says what the first step says", f"{gene} {'carries' if carrier else 'uses'} the sugar donor {via}, and {name} raises it" in candidate.because, candidate)
    walk.keep("donor: the nutrient is listed as raising the donor, in a step that is the table's, and then is a compound of ChEBI", links[-1].source == "chebi" and not last_but_one.is_a_record and last_but_one.start == name and last_but_one.end == f"the sugar donor {via}" and donor_trail.WHAT_THE_NUTRIENT_CANNOT_DO in last_but_one.note, candidate, last_but_one.text)
    model = humangem.read()
    for link in links:
        if link.source == "human_gem":
            reaction = model.reactions[f"R_{link.record}"]
            walk.keep("donor: the reaction cited is one the model lists against the gene and says what it does with the donor", link.start == gene and gene in reaction.genes and link.says in ("carries", "uses") and via in link.end, candidate, link.text)
    walk.keep("donor: the model's reaction is cited once at most and the donor is a compound once at most", sum(link.source == "human_gem" for link in links) <= 1 and sum(link.source == "chebi" for link in links) <= 2, candidate)


def check_upstream(candidate: Candidate, links: list, walk: Walk) -> None:
    gene, via = candidate.gene, candidate.via
    chembl = [link for link in links if link.source == "chembl"]
    mechanism = re.search(r"mechanism as: (.*)", chembl[0].note) if len(chembl) == 1 else None
    walk.keep(
        "upstream: the drug is recorded as acting on the protein the sentence names, in the mechanism the sentence quotes",
        mechanism is not None and chembl[0].end == via and chembl[0].start in candidate.because and f"({mechanism.group(1)})" in candidate.because, candidate, str([c.text for c in chembl]),
    )
    reactions = [link for link in links if link.source == "human_gem"]
    steps = upstream_trail._levers(gene)[via].steps if candidate.grade in ("U1", "U2") else 1
    walk.keep("upstream: the reasoning is the reaction the gene takes the compound up in, a reaction for each step back to the enzyme the drug blocks, and a step of the method's own", len(reactions) == steps + 1 and sum(not link.is_a_record for link in links) == 1, candidate, f"{len(reactions)} reactions for {steps} steps")
    own = next(link for link in links if not link.is_a_record)
    walk.keep("upstream: the own step says what lowering or raising does to the supply, and says when it helps and when it harms", own.says.startswith("should") and ("helps" in own.note and "would deepen" in own.note), candidate, own.text)
    walk.keep("upstream: the sentence says the same of the supply", f"{own.start[0].lower()}{own.start[1:]} {own.says} " in candidate.because, candidate, own.text)
    model = humangem.read()
    for link in reactions:
        thing = re.split(r", in (?:the reaction|a reaction that)", link.end)[0]
        walk.keep("upstream: each compound a reaction step names is in the sentence", thing in candidate.because, candidate, thing)
        reaction = model.reactions[f"R_{link.record}"]
        if link.start in model.gene_reactions:
            walk.keep("upstream: a gene that a reaction step names runs the reaction in the model", link.start in reaction.genes, candidate, link.text)
    walk.keep("upstream: the gene and the protein of the lead are in the steps", gene in " ".join(link.text for link in links) and via in " ".join(link.text for link in links), candidate)


def check_supply(candidate: Candidate, links: list, walk: Walk) -> None:
    gene = candidate.gene
    records = [link for link in links if link.is_a_record and link.source != "chebi"]
    walk.keep("supply: every lead rests on at least one record that is not the compound's own entry", bool(records), candidate, str([link.source for link in links]))
    model = humangem.read()
    for link in records:
        if link.source == "human_gem":
            walk.keep("supply: a reaction of the gene is one the model lists against it", link.start == gene and gene in model.reactions[f"R_{link.record}"].genes, candidate, link.text)
        elif link.source == "uniprot":
            walk.keep("supply: a record of UniProt is the entry of the gene's protein, with an address that opens it", link.start == gene and link.url == sources.uniprot(link.record) and bool(re.fullmatch(r"[A-Z][A-Z0-9]{5}(?:[A-Z0-9]{4})?", link.record)), candidate, link.text)
        elif link.source == supply_trail.CTD:
            walk.keep("supply: a record of CTD is of the gene, in the words of what CTD records", link.start == gene and link.record == gene and link.url == sources.CTD_HOME and (link.says.startswith("is recorded in CTD as having its") or link.says.startswith("has records in CTD")), candidate, link.text)
        elif link.source == "reactome":
            walk.keep("supply: a pathway is cited by its Reactome number, with an address that opens it", bool(re.fullmatch(r"R-HSA-\d+", link.record)) and link.url == sources.reactome(link.record), candidate, link.record)
    if candidate.grade == "S4":
        said = re.search(r"a pathway of (\d+) genes", candidate.because)
        pathway = next((link for link in records if link.source == "reactome"), None)
        walk.keep("supply: S4 names the pathway and the number of its genes as the sentence does", bool(said) and pathway is not None and f"which has {said.group(1)} {'gene' if said.group(1) == '1' else 'genes'}" in pathway.end, candidate, candidate.because[:80])
    own = [link for link in links if not link.is_a_record]
    only_expression_or_activity = records and all(link.source == supply_trail.CTD for link in records)
    if candidate.grade in ("S2", "S3") and only_expression_or_activity:
        walk.keep("supply: a claim of a cofactor that rests only on records of CTD says that the record does not say it", any("does not say that the protein needs it" in link.note or "does not say" in link.note for link in own), candidate, str([link.text for link in own]))


CHECKS = {"upstream": check_upstream, "supply": check_supply, "bypass": check_bypass, "donor": check_donor}


@pytest.fixture(scope="module")
def walk() -> Walk:
    found = Walk()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for gene in sorted(cdg_genes()):
            for reasons in nominate.reasons_for(gene, methods=THE_METHODS).values():
                for candidate in reasons:
                    links = list(trail.trace(candidate))
                    found.reasons[candidate.bin] += 1
                    the_model_steps(candidate, links, found)
                    CHECKS[candidate.method](candidate, links, found)
    return found


def rule(walk: Walk, text: str) -> None:
    assert walk.saw[text] > 0, f"nothing was held to the rule {text!r}, so it holds for nothing"
    assert not walk.broken[text], f"{walk.howmany[text]} of {walk.saw[text]} reasons break {text!r}: {walk.broken[text]}"


RULES = [
    "a reaction that a step cites is a reaction of the model", "a reaction that a step cites is named in the step, or the step says that the model gives it no name", "a compound of ChEBI is cited by its number, with an address that opens it",
    "bypass: one to three reactions of the gene, the nutrient as a compound and the screen's answer, which is the method's own", "bypass: each reaction is one the model lists against the gene",
    "bypass: a reaction said to stop without the gene stops without it, in every way the model lists to run it", "bypass: the last step is the sentence of the lead and says what the route reaches",
    "bypass: the whole of it is grade B1 and part of it grade B2", "bypass: the score of the note is the score of the lead",
    "donor: the first step is the table's, says carrying for D1 and using for D2, and says the table was written by hand", "donor: the sentence says what the first step says",
    "donor: the nutrient is listed as raising the donor, in a step that is the table's, and then is a compound of ChEBI",
    "donor: the reaction cited is one the model lists against the gene and says what it does with the donor", "donor: the model's reaction is cited once at most and the donor is a compound once at most",
    "upstream: the drug is recorded as acting on the protein the sentence names, in the mechanism the sentence quotes", "upstream: the reasoning is the reaction the gene takes the compound up in, a reaction for each step back to the enzyme the drug blocks, and a step of the method's own",
    "upstream: the own step says what lowering or raising does to the supply, and says when it helps and when it harms", "upstream: the sentence says the same of the supply",
    "upstream: each compound a reaction step names is in the sentence", "upstream: a gene that a reaction step names runs the reaction in the model", "upstream: the gene and the protein of the lead are in the steps",
    "supply: every lead rests on at least one record that is not the compound's own entry", "supply: a reaction of the gene is one the model lists against it",
    "supply: a record of UniProt is the entry of the gene's protein, with an address that opens it", "supply: a record of CTD is of the gene, in the words of what CTD records",
    "supply: a pathway is cited by its Reactome number, with an address that opens it", "supply: S4 names the pathway and the number of its genes as the sentence does",
    "supply: a claim of a cofactor that rests only on records of CTD says that the record does not say it",
]


# The grade of something that would raise a substrate a weakened enzyme is struggling to bind is given to one gene in the whole table of parts, and that gene is not one of the 198.
NO_LEAD_FOR_A_CDG_GENE = {"supply/S3"}


def test_every_grade_of_the_four_methods_has_leads_for_the_cdg_genes_so_that_every_builder_was_tried_on_every_grade(walk):
    for method, grades in GRADES.items():
        for grade in grades:
            if f"{method}/{grade}" in NO_LEAD_FOR_A_CDG_GENE:
                assert walk.reasons[f"{method}/{grade}"] == 0, f"{method}/{grade} has a lead for a CDG gene now, so it is tried below and does not belong to the grades that have none"
            else:
                assert walk.reasons[f"{method}/{grade}"] > 0, f"no lead of {method}/{grade} was found for a CDG gene, so its builder was never tried"


def test_the_one_lead_of_a_binding_site_is_traced_to_the_count_of_changes_near_the_site_that_its_sentence_rests_on():
    """The builder of the grade S3 is tried on the one lead of the grade that the table of parts gives, which is for a gene outside the 198 (the builder takes any gene that the tables have)."""
    found = [candidate for gene in sorted(supply.reachable_genes()) for candidate in supply.for_gene(gene) if candidate.grade == "S3"]
    assert [candidate.gene for candidate in found] == ["TTPA"], "the table of parts gives more than one lead of the grade now, so each is held to the sentence below"
    candidate = found[0]
    links = trail.trace(candidate)
    name = library.items(candidate.track)[candidate.item].name
    site, entry = links[0], links[-1]
    assert not site.is_a_record and entry.source == "chebi" and entry.says == "is described in" and len(links) == 2
    assert re.fullmatch(r"\d+ of the \d+ disease-causing missense changes of TTPA", site.start), site.start
    assert site.says == "lie within 6 angstroms of" and site.end.startswith(f"the binding site of {name}")
    assert re.fullmatch(r"p = [0-9.e-]+, by this work's test of whether they lie there more often than chance would give", site.note), site.note
    some, every = (int(number) for number in re.findall(r"\d+", site.start)[:2])
    assert 0 < some <= every
    assert f"is something that would raise a substrate a weakened {candidate.gene} is struggling to bind" in candidate.because
    with pytest.raises(trail.CannotTrace):
        trail.trace(Candidate(**{**candidate.__dict__, "because": candidate.because + " (changed)"}))


@pytest.mark.parametrize("text", RULES)
def test_a_trail_keeps_the_rule(walk, text):
    rule(walk, text)


def test_no_rule_that_is_checked_is_missing_from_the_list_of_rules_that_are_tested(walk):
    assert set(walk.saw) == set(RULES), sorted(set(walk.saw) ^ set(RULES))


def test_a_bypass_or_a_donor_lead_that_is_not_the_one_the_method_writes_cannot_be_traced():
    """Both builders find the lead again in the table the method reads, and hold its grade and its sentence to it."""
    for method in (bypass, donor):
        found = next(c for gene in sorted(cdg_genes()) for reasons in nominate.reasons_for(gene, methods=(method,)).values() for c in reasons)
        with pytest.raises(trail.CannotTrace):
            trail.trace(Candidate(**{**found.__dict__, "because": found.because + " (changed)"}))
        with pytest.raises(trail.CannotTrace):
            trail.trace(Candidate(**{**found.__dict__, "grade": next(g for g in method.GRADES if g != found.grade)}))
    one = next(c for gene in sorted(cdg_genes()) for reasons in nominate.reasons_for(gene, methods=(donor,)).values() for c in reasons)
    with pytest.raises(trail.CannotTrace):
        trail.trace(Candidate(**{**one.__dict__, "item": next(key for key in library.items(library.NUTRIENT) if key != one.item)}))


def test_a_bypass_trail_cites_at_most_three_reactions_of_the_gene_and_says_how_many_there_are(monkeypatch):
    """No CDG gene has more than three reactions that the model cannot run without it, so the cap is tried by giving the builder a gene that has five."""
    candidate = next(c for gene in sorted(cdg_genes()) for reasons in nominate.reasons_for(gene, methods=(bypass,)).values() for c in reasons)
    monkeypatch.setattr(bypass_trail, "_reactions_of", lambda gene: (tuple(f"R_MAR0000{number}" for number in range(1, 6)), True))
    links = trail.trace(candidate)
    cited = [link for link in links if link.source == "human_gem"]
    assert len(cited) == bypass_trail.MOST_REACTIONS == 3
    assert all("one of the 5 reactions" in link.note for link in cited), [link.note for link in cited]
