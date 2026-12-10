"""The trails of MATRIX, target matching, the suppressor, network proximity and genetic rescue, held to the sentence of every lead they have for every gene of the data.

A trail is worked out again from the lead and the tables the method read, and `trail.check` holds it to the lead it is the trail of. These tests hold it further, method by method, to what the sentence says: the numbers,
the genes, the drug and the mechanism the sentence quotes, the signs of a path, the scores of an interaction, the papers of a finding. They are held on **every reason of every gene** these five methods say anything of
(20,360 genes and about 168,000 reasons, which a pass makes in about twenty seconds), because a builder that is right for the 198 genes of the project and wrong for a gene that is not would be a builder that was only
tried where it was looked at. The other methods have builders and tests of their own.
"""
from __future__ import annotations

import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field

import pytest

from rp8 import library, matrix as matrix_data, nominate, pharmacology as pharm, relations, rescue as rescue_data
from rp8.candidates import Candidate
from rp8.engines import matrix, proximity, rescue, suppressor, target
from rp8.tables import trail, trail_graph as graph, trail_sources as sources
from rp8.tables.trails import common, matrix as matrix_trail
from rp8.universe import cdg_genes

THE_METHODS = (matrix, target, suppressor, proximity, rescue)
GRADES = {"matrix": ("X1", "X2", "X3"), "target": ("M1", "M2", "M3", "M4"), "suppressor": ("I1", "I2", "I3"), "proximity": ("N1", "N2", "N3"), "rescue": ("G1", "G2", "G3")}
MOST_EXAMPLES = 4
ORDINAL = r"[\d,]+(?:st|nd|rd|th)"


@dataclass
class Walk:
    """What one pass over every reason found: how many of each grade, and for each rule that a trail must keep, the reasons that broke it."""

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


def the_drug_step(candidate: Candidate, links: list, protein: str, walk: Walk, *, any_way: bool = False) -> None:
    """The step that is the same in five methods: the drug is recorded as acting on the protein the sentence names, from the mechanism the sentence quotes."""
    chembl = [link for link in links if link.source == "chembl"]
    walk.keep("one record of ChEMBL", len(chembl) == 1, candidate, f"has {len(chembl)}")
    if len(chembl) != 1:
        return
    step = chembl[0]
    mechanism = re.fullmatch(r"ChEMBL writes the mechanism as: (.*)", step.note)
    walk.keep("the ChEMBL step names the mechanism", bool(mechanism), candidate, step.note)
    walk.keep("the drug and the protein of the step are in the sentence", step.start in candidate.because and step.end == protein and protein in candidate.because, candidate, f"{step.start} / {step.end} / {protein}")
    walk.keep("the ChEMBL record is a compound with an address that opens it", bool(re.fullmatch(r"CHEMBL\d+", step.record)) and step.url == sources.chembl(step.record), candidate, step.record)
    if not any_way:
        walk.keep("the mechanism of ChEMBL is the one in parentheses in the sentence", bool(mechanism) and f"({mechanism.group(1)})" in candidate.because, candidate, step.note)
    walk.keep("the step says what the drug does as the package reads it", step.says == "is recorded as acting on" if any_way else step.says.startswith("is recorded as "), candidate, step.says)
    if not any_way:
        phrase = step.says.removeprefix("is recorded as ")
        walk.keep("the step says what the sentence says the drug does", f"is recorded as {phrase} {step.end}" in candidate.because or f"is recorded as acting on {step.end}" in candidate.because, candidate, step.says)


def the_disease_step(candidate: Candidate, links: list, walk: Walk) -> None:
    direction = pharm.directions().get(candidate.gene)
    first = links[0]
    walk.keep("the first step is the direction of the disease, the method's own", not first.is_a_record and first.start == f"The disease of {candidate.gene}" and first.says == "is taken to be" and first.end == common.THE_DISEASE_IS.get(direction), candidate, first.text)


def check_matrix(candidate: Candidate, links: list, walk: Walk) -> None:
    gene = candidate.gene
    base = [link for link in links if link.branch == 0]
    walk.keep("MATRIX: two steps of the reasoning, the placing and the claim", [link.source for link in base[:2]] == ["matrix", "monarch"] and len(base) in (2, 3), candidate, str([link.source for link in base]))
    placing, claim = links[0], links[1]
    drugs = re.search(rf"puts .* ({ORDINAL}) of ([\d,]+) drugs for (.*), which {re.escape(gene)} causes, and puts that disease ({ORDINAL}) of ([\d,]+) diseases for the drug", candidate.because)
    walk.keep("MATRIX: the sentence has the two placings", bool(drugs), candidate)
    if drugs:
        walk.keep("MATRIX: the placing of the drug among the drugs is the sentence's", placing.says == f"is put {drugs.group(1)} of {drugs.group(2)} drugs by MATRIX for" and placing.end == drugs.group(3), candidate, f"{placing.says} / {placing.end}")
        walk.keep("MATRIX: the placing of the disease among the diseases is the sentence's", placing.note.startswith(f"The disease is put {drugs.group(4)} of {drugs.group(5)} diseases for the drug"), candidate, placing.note[:90])
    walk.keep("MATRIX: the placing is a score of the table of scores, which has no page for one row", bool(re.fullmatch(r"EC:\d+ for MONDO:\d+", placing.record)) and placing.url == sources.MATRIX_SCORES, candidate, placing.record)
    walk.keep("MATRIX: the note says that the model does not say why or which way", matrix_trail.WHAT_MATRIX_DOES_NOT_SAY in placing.note, candidate)
    walk.keep("MATRIX: the note says what the two placings mean together", (matrix_trail.THE_DRUG_IS_HIGH_FOR_MANY if candidate.grade == "X3" else matrix_trail.THE_TWO_LISTS_AGREE) in placing.note, candidate)
    disease_id = placing.record.split(" for ")[1]
    walk.keep("MATRIX: the claim is of this gene and this disease, from Monarch, with a page", claim.start == gene and claim.says == "is recorded as a cause of" and claim.end == placing.end and claim.record == disease_id
              and claim.source == "monarch" and claim.url == sources.monarch(disease_id), candidate, claim.text)
    walk.keep("MATRIX: the claim says who gathered it", re.fullmatch(r"Monarch gathers the claim from (OMIM|Orphanet|ClinGen)(, (OMIM|Orphanet|ClinGen))*( and (OMIM|Orphanet|ClinGen))?", claim.note) is not None, candidate, claim.note)
    if gene not in cdg_genes():
        walk.keep("MATRIX: for a gene the links were not looked for, nothing is said of them", len(links) == 2, candidate, f"{len(links)} steps")
        return
    statement = [link for link in links if link.says == "was found in the Every Cure knowledge graph between"]
    branches = [link for link in links if link.branch > 0]
    walk.keep("MATRIX: a lead has links in the graph or says that it has none, and never both", (len(statement) == 1 and not branches) or (not statement and branches), candidate, f"{len(statement)} statements, {len(branches)} steps of links")
    for number in sorted({link.branch for link in branches}):
        steps = [link for link in branches if link.branch == number]
        name = library.items(candidate.track)[candidate.item].name
        walk.keep("MATRIX: a link is one edge or two", len(steps) in (1, 2), candidate, f"branch {number} has {len(steps)}")
        walk.keep("MATRIX: a link starts from the drug", steps[0].start == name, candidate, steps[0].start)
        between = {steps[0].end} & {steps[-1].start, steps[-1].end} if len(steps) == 2 else set()
        other_end = ({steps[-1].start, steps[-1].end} - between) if len(steps) == 2 else {steps[0].end}
        walk.keep("MATRIX: a link ends at the disease or at the gene, through one node between where it has two edges", other_end <= {placing.end, gene} and bool(other_end) and (len(steps) == 1 or len(between) == 1), candidate, f"{[step.text for step in steps]}")
        walk.keep("MATRIX: every edge of a link is a record of a source the graph names", all(step.source.startswith("graph:") and step.url == sources.EVERY_CURE_GRAPH and step.record for step in steps), candidate)
    said = [link for link in branches if "pairs that MATRIX puts first have a link of this kind" in link.note]
    walk.keep("MATRIX: each kind of link says how often it exists, once", len(said) == len({link.note.split(": ")[0] for link in said}) and (not branches or said), candidate, f"{len(said)}")
    walk.keep("MATRIX: how often is said as the graph layer says it", all(any(graph.how_often(shape) in link.note for shape in graph.ORDER) for link in said), candidate)
    walk.keep("MATRIX: the statement that there is no link says what that means", all(link.note.startswith("The graph is the one MATRIX was trained on") for link in statement), candidate)


def check_target(candidate: Candidate, links: list, walk: Walk) -> None:
    gene, grade, via = candidate.gene, candidate.grade, candidate.via
    the_disease_step(candidate, links, walk)
    walk.keep("target: the steps are those of the grade", len(links) == {"M1": 2, "M4": 2, "M2": 3, "M3": 4}[grade], candidate, f"{len(links)}")
    if grade in ("M1", "M4"):
        the_drug_step(candidate, links, gene, walk)
        walk.keep("target: M1 says the direction in the words of the sentence", grade == "M4" or f"the disease is {links[0].end} and" in candidate.because, candidate, links[0].end)
        return
    the_drug_step(candidate, links, via, walk)
    middle = links[1]
    if grade == "M2":
        by_complex = " is a close relative of " not in candidate.because
        walk.keep("target: M2 names the two genes of the relation", middle.start == gene and middle.end == via, candidate, middle.text)
        walk.keep("target: M2 through a complex cites the Complex Portal and a relative cites a record of a relation", middle.source == "complex_portal" if by_complex else middle.source in ("human_gem", "hgnc_group", "uniprot"), candidate, middle.source)
        walk.keep("target: the sentence says the relation the step says", (" is in the same complex as " in candidate.because) == (middle.says == "is in the same complex as"), candidate, middle.says)
        if by_complex:
            size = re.search(r"which has (\d+) members$", middle.note)
            walk.keep("target: a complex is small enough to say something", bool(size) and int(size.group(1)) <= relations.MAX_COMPLEX_MEMBERS and bool(re.fullmatch(r"CPX-\d+", middle.record)), candidate, middle.note)
        else:
            backup = relations.grade(gene, via)
            walk.keep("target: a relative is one that the relations module grades as one", backup is not None and backup.grade in ("P1", "P2"), candidate)
        return
    sign = 1 if middle.says == "switches on" else -1
    direction = pharm.directions()[gene]
    if candidate.because.startswith(f"{gene} switches "):
        moves = links[2]
        walk.keep("target: M3 from the gene names the edge the sentence names", (middle.start, middle.end) == (gene, via) and f"{gene} {middle.says} {via} in the curated pathway" in candidate.because, candidate, middle.text)
        walk.keep("target: M3 says which way the neighbour moves as the sentence does", moves.start == via and f"{via} moves {moves.end} when {gene} is" in candidate.because and (moves.end == "up") == (sign * (1 if direction == "GoF" else -1) > 0), candidate, moves.text)
    else:
        turns = links[2]
        walk.keep("target: M3 to the gene names the edge the sentence names", (middle.start, middle.end) == (via, gene) and f"{via} {middle.says} {gene} in the curated pathway" in candidate.because, candidate, middle.text)
        walk.keep("target: M3 to the gene says what the drug does to the gene as the sentence does", turns.end == f"{gene} down" and direction == "GoF" and f"turns {gene} down" in candidate.because, candidate, turns.text)
    walk.keep("target: M3 cites an edge of the curated pathway", middle.source == "omnipath" and middle.record == f"{middle.start} to {middle.end}" and middle.url == sources.omnipath(middle.start, middle.end), candidate, middle.record)


def check_suppressor(candidate: Candidate, links: list, walk: Walk) -> None:
    gene, grade, via = candidate.gene, candidate.grade, candidate.via
    the_disease_step(candidate, links, walk)
    if grade == "I1":
        walk.keep("suppressor: I1 speaks to a loss of function", links[0].end == common.THE_DISEASE_IS["LoF"], candidate, links[0].end)
        walk.keep("suppressor: I1 has the four steps", [link.source for link in links] == ["", "omnipath", "chembl", ""], candidate, str([link.source for link in links]))
        edge = links[1]
        walk.keep("suppressor: I1 names the edge as the sentence does", (edge.start, edge.end) == (via, gene) and f"{via} {edge.says} {gene} in the curated pathway" in candidate.because, candidate, edge.text)
        walk.keep("suppressor: I1 says the drug raises the gene", links[3].says == "raises" and links[3].end == gene and f" raises {gene}" in candidate.because, candidate, links[3].text)
        the_drug_step(candidate, links, via, walk)
    elif grade == "I2":
        walk.keep("suppressor: I2 has the three steps", [link.source for link in links] == ["", "string", "chembl"], candidate, str([link.source for link in links]))
        binds = links[1]
        score = re.search(r"is (\d\.\d\d) of 1$", binds.note)
        walk.keep("suppressor: I2 quotes the score of the sentence", bool(score) and f"interaction score {score.group(1)} of 1" in candidate.because and (binds.start, binds.end) == (via, gene), candidate, binds.note)
        the_drug_step(candidate, links, via, walk)
    else:
        middle, partner = (piece.strip() for piece in via.split(","))
        walk.keep("suppressor: I3 has the four steps", [link.source for link in links] == ["", "string", "string", "chembl"], candidate, str([link.source for link in links]))
        first, second = links[1], links[2]
        walk.keep("suppressor: I3 goes from the gene through the protein between to the drug's", (first.start, first.end, second.start, second.end) == (middle, gene, partner, middle) and f"{partner} binds {middle}, which binds {gene}" in candidate.because, candidate, f"{first.text} / {second.text}")
        the_drug_step(candidate, links, partner, walk)
    for link in links:
        if link.source == "string":
            walk.keep("suppressor: an interaction has the address of the pair in STRING", link.url == sources.string_pair(link.start, link.end) and link.record == f"{link.start} and {link.end}", candidate, link.record)


def a_path(links: list) -> tuple[list[str], int]:
    """The proteins of the edges of a path, from one end to the other, and the product of the signs along it, or nothing if the edges are not one path."""
    edges = [(link.start, link.end, 1 if link.says == "switches on" else -1) for link in links if link.source == "omnipath"]
    degree = Counter(node for edge in edges for node in edge[:2])
    ends = sorted(node for node, count in degree.items() if count == 1)
    if len(ends) != 2 or any(count > 2 for count in degree.values()) or len(degree) != len(edges) + 1:
        return [], 0
    return ends, math.prod(sign for _, _, sign in edges)


def check_proximity(candidate: Candidate, links: list, walk: Walk) -> None:
    gene, grade, via = candidate.gene, candidate.grade, candidate.via
    if grade in ("N1", "N2"):
        steps = 2 if grade == "N1" else 3
        the_disease_step(candidate, links, walk)
        edges = [link for link in links if link.source == "omnipath"]
        walk.keep("proximity: the sentence says how many steps and the path has as many edges", f"{via} is {steps} steps from {gene}" in candidate.because and len(edges) == steps and len(links) == steps + 3, candidate, f"{len(edges)} edges")
        ends, product = a_path(links)
        walk.keep("proximity: the edges are one path between the gene and the protein", ends == sorted((gene, via)), candidate, str(ends))
        own = links[-2]
        walk.keep("proximity: the signs multiply to what the step says", own.end == ("plus" if product > 0 else "minus") and not own.is_a_record, candidate, f"{own.end} / {product}")
        needs = (1 if pharm.directions()[gene] == "LoF" else -1) * product
        verb = "raises or props up" if needs > 0 else "lowers or blocks"
        walk.keep("proximity: the drug does what the signs need, in the sentence's words and in the step's", f"a drug that {verb} {via} moves it the way the disease needs" in candidate.because and links[-1].says == f"is recorded as {'raising or propping up' if needs > 0 else 'lowering or blocking'}", candidate, verb)
        for edge in edges:
            walk.keep("proximity: an edge is of the curated pathway with its address", edge.record == f"{edge.start} to {edge.end}" and edge.url == sources.omnipath(edge.start, edge.end), candidate, edge.record)
        the_drug_step(candidate, links, via, walk)
        return
    binds = [link for link in links if link.source == "string"]
    walk.keep("proximity: N3 is one interaction or two, the drug's record, and the step that says the direction is not judged", len(binds) in (1, 2) and [link.source for link in links[len(binds):]] == ["chembl", ""] and links[-1].says == "is not judged for this kind of lead", candidate, str([link.source for link in links]))
    walk.keep("proximity: N3 goes from the gene to the protein", binds[0].start == gene and binds[-1].end == via and (len(binds) == 1 or binds[0].end == binds[1].start), candidate, f"{binds[0].start} / {binds[-1].end}")
    scores = [float(re.search(r"is (\d\.\d\d) of 1$", link.note).group(1)) for link in binds]
    walk.keep("proximity: each interaction is as strong as the method asks", all(score + 0.005 >= proximity.STRONG / 1000 for score in scores), candidate, str(scores))
    closeness = scores[0] if len(scores) == 1 else 0.5 * math.sqrt(scores[0] * scores[1])
    held = proximity._near_in_experiments(gene, {gene} | relations.complex_partners_of(gene) | relations.family_of(gene)).get(via)
    walk.keep("proximity: the closeness of the path is the engine's", held is not None and abs(held - closeness) < 0.01, candidate, f"{closeness:.3f} / {held}")
    walk.keep("proximity: the sentence says the protein is near in experiments and the direction is not judged", f"{via} binds {gene}, or a protein that binds {gene}, in experiments" in candidate.because and "the direction is not judged" in candidate.because, candidate)
    the_drug_step(candidate, links, via, walk, any_way=True)


def check_rescue(candidate: Candidate, links: list, walk: Walk) -> None:
    grade, via = candidate.grade, candidate.via
    the_disease_step(candidate, links, walk)
    walk.keep("rescue: the disease is a loss, the only one this method speaks to", links[0].end == common.THE_DISEASE_IS["LoF"], candidate, links[0].end)
    finding = links[1]
    papers = [link for link in links if link.source == "pubmed"]
    walk.keep("rescue: the finding is a record of the Alliance and the papers are records of PubMed", finding.source == "alliance" and finding.url == sources.ALLIANCE and all(link.record.startswith("PMID:") and link.url == sources.pubmed(link.record.removeprefix("PMID:")) for link in papers), candidate, finding.source)
    in_the_sentence = re.search(r"\(PubMed ([^)]*)\)", candidate.because)
    walk.keep("rescue: the papers of the sentence are the papers of the steps, in order", [link.record.removeprefix("PMID:") for link in papers] == (in_the_sentence.group(1).split(", ") if in_the_sentence else []), candidate, str([link.record for link in papers]))
    walk.keep("rescue: a finding with no paper has no step for one", bool(papers) == bool(in_the_sentence), candidate)
    count = re.search(r"reported in (\d+) publication", candidate.because)
    walk.keep("rescue: the number of publications is the sentence's", bool(count) and f"reported in {count.group(1)} publication" in finding.note, candidate, finding.note)
    walk.keep("rescue: the step says what was done as the sentence does", f"{finding.start[0].lower()}{finding.start[1:]} {finding.says} {finding.end}" in candidate.because, candidate, finding.text)
    walk.keep("rescue: a finding that makes more than one pair says so in the sentence and the step", ("the same finding gives" in candidate.because) == ("the same finding gives" in finding.note), candidate)
    walk.keep("rescue: G3 says the direction is not judged in its last step as in its sentence", (grade == "G3") == (links[-1].says == "is not judged for this kind of lead") == ("the direction is not judged" in candidate.because), candidate)
    the_drug_step(candidate, links, via, walk)


CHECKS = {"matrix": check_matrix, "target": check_target, "suppressor": check_suppressor, "proximity": check_proximity, "rescue": check_rescue}


@pytest.fixture(scope="module")
def walk() -> Walk:
    """Every reason of every gene of the five methods, traced and held to its sentence. Nothing but what the tests below ask for is kept, so that the pass does not hold a hundred thousand trails in memory."""
    found = Walk()
    for gene in sorted(set(pharm.directions()) | set(rescue_data.findings()) | set(matrix_data.diseases())):
        for _, reasons in nominate.reasons_for(gene, methods=THE_METHODS).items():
            for candidate in reasons:
                links = list(trail.trace(candidate))
                found.reasons[candidate.bin] += 1
                CHECKS[candidate.method](candidate, links, found)
    return found


def rule(walk: Walk, text: str) -> None:
    assert walk.saw[text] > 0, f"nothing was held to the rule {text!r}, so it holds for nothing"
    assert not walk.broken[text], f"{walk.howmany[text]} of {walk.saw[text]} reasons break {text!r}: {walk.broken[text]}"


RULES = [
    "one record of ChEMBL", "the ChEMBL step names the mechanism", "the drug and the protein of the step are in the sentence", "the ChEMBL record is a compound with an address that opens it",
    "the mechanism of ChEMBL is the one in parentheses in the sentence", "the step says what the drug does as the package reads it", "the step says what the sentence says the drug does",
    "the first step is the direction of the disease, the method's own",
    "MATRIX: two steps of the reasoning, the placing and the claim", "MATRIX: the sentence has the two placings", "MATRIX: the placing of the drug among the drugs is the sentence's",
    "MATRIX: the placing of the disease among the diseases is the sentence's", "MATRIX: the placing is a score of the table of scores, which has no page for one row",
    "MATRIX: the note says that the model does not say why or which way", "MATRIX: the note says what the two placings mean together", "MATRIX: the claim is of this gene and this disease, from Monarch, with a page",
    "MATRIX: the claim says who gathered it", "MATRIX: for a gene the links were not looked for, nothing is said of them", "MATRIX: a lead has links in the graph or says that it has none, and never both",
    "MATRIX: a link is one edge or two", "MATRIX: a link starts from the drug", "MATRIX: a link ends at the disease or at the gene, through one node between where it has two edges", "MATRIX: every edge of a link is a record of a source the graph names",
    "MATRIX: each kind of link says how often it exists, once", "MATRIX: how often is said as the graph layer says it", "MATRIX: the statement that there is no link says what that means",
    "target: the steps are those of the grade", "target: M1 says the direction in the words of the sentence", "target: M2 names the two genes of the relation",
    "target: M2 through a complex cites the Complex Portal and a relative cites a record of a relation", "target: the sentence says the relation the step says", "target: a complex is small enough to say something",
    "target: a relative is one that the relations module grades as one", "target: M3 from the gene names the edge the sentence names", "target: M3 says which way the neighbour moves as the sentence does",
    "target: M3 to the gene names the edge the sentence names", "target: M3 to the gene says what the drug does to the gene as the sentence does", "target: M3 cites an edge of the curated pathway",
    "suppressor: I1 speaks to a loss of function", "suppressor: I1 has the four steps", "suppressor: I1 names the edge as the sentence does", "suppressor: I1 says the drug raises the gene",
    "suppressor: I2 has the three steps", "suppressor: I2 quotes the score of the sentence", "suppressor: I3 has the four steps", "suppressor: I3 goes from the gene through the protein between to the drug's",
    "suppressor: an interaction has the address of the pair in STRING",
    "proximity: the sentence says how many steps and the path has as many edges", "proximity: the edges are one path between the gene and the protein", "proximity: the signs multiply to what the step says",
    "proximity: the drug does what the signs need, in the sentence's words and in the step's", "proximity: an edge is of the curated pathway with its address",
    "proximity: N3 is one interaction or two, the drug's record, and the step that says the direction is not judged", "proximity: N3 goes from the gene to the protein", "proximity: each interaction is as strong as the method asks",
    "proximity: the closeness of the path is the engine's", "proximity: the sentence says the protein is near in experiments and the direction is not judged",
    "rescue: the disease is a loss, the only one this method speaks to", "rescue: the finding is a record of the Alliance and the papers are records of PubMed", "rescue: the papers of the sentence are the papers of the steps, in order",
    "rescue: a finding with no paper has no step for one", "rescue: the number of publications is the sentence's", "rescue: the step says what was done as the sentence does",
    "rescue: a finding that makes more than one pair says so in the sentence and the step", "rescue: G3 says the direction is not judged in its last step as in its sentence",
]


def test_every_grade_of_the_five_methods_has_leads_in_the_data_so_that_every_builder_was_tried_on_every_grade(walk):
    for method, grades in GRADES.items():
        for grade in grades:
            assert walk.reasons[f"{method}/{grade}"] > 0, f"no lead of {method}/{grade} was found anywhere, so its builder was never tried"


@pytest.mark.parametrize("text", RULES)
def test_a_trail_keeps_the_rule(walk, text):
    rule(walk, text)


def test_no_rule_that_is_checked_is_missing_from_the_list_of_rules_that_are_tested(walk):
    assert set(walk.saw) == set(RULES), sorted(set(walk.saw) ^ set(RULES))


def test_a_trail_that_does_not_match_the_sentence_of_its_lead_cannot_be_made():
    """The builders find the record the sentence quotes, and a sentence they cannot find a record for stops the build, so a trail that disagrees with its lead is never published."""
    gene = "PMM2"
    found = [c for reasons in nominate.reasons_for(gene, methods=(matrix,)).values() for c in reasons]
    assert found
    changed = Candidate(**{**found[0].__dict__, "because": re.sub(ORDINAL, "9999th", found[0].because, count=1)})
    assert changed.because != found[0].because
    with pytest.raises(trail.CannotTrace, match="no placing of MATRIX makes the sentence"):
        trail.trace(changed)
    other = Candidate(**{**found[0].__dict__, "via": "Another disease"})
    with pytest.raises(trail.CannotTrace, match="no placing of MATRIX makes the sentence"):
        trail.trace(other)
    mutations = {
        ("target", "M1"): lambda because: because.replace("(", "(not ", 1),
        ("suppressor", "I2"): lambda because: re.sub(r"interaction score \d\.\d\d", "interaction score 9.99", because),
        ("proximity", "N1"): lambda because: because.replace("(", "(not ", 1),
        ("rescue", "G3"): lambda because: because.replace("(", "(not ", 1),
    }
    for (method, grade), change in mutations.items():
        module = {"target": target, "suppressor": suppressor, "proximity": proximity, "rescue": rescue}[method]
        some = next(c for g in sorted(pharm.directions()) for reasons in nominate.reasons_for(g, methods=(module,)).values() for c in reasons if c.grade == grade)
        changed = Candidate(**{**some.__dict__, "because": change(some.because)})
        assert changed.because != some.because
        with pytest.raises(trail.CannotTrace):
            trail.trace(changed)
