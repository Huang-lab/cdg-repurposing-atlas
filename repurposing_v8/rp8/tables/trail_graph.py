#!/usr/bin/env python3
"""The links that the Every Cure knowledge graph holds between a drug and a disease or a gene, said to a reader in plain words.

MATRIX scores every drug against every disease and does not say why. The graph it was trained on is public, so a reader can ask how a drug that MATRIX puts first for a disease is connected to that disease, or to the
gene that causes it, in the graph. `scripts/fetch_v8_trail.py` reads the graph once and keeps, for each drug and disease that the method proposes for the 198 genes, the short links that join them (`trail/`). This module reads
that table and the summary beside it, and says each link as steps (`trail.Link`), one branch for each link.

**A link is a possible connection and not the reasoning of the model.** MATRIX scores from what it learned of the whole graph, and which links it used is not published. So each kind of link carries how often it exists
for the pairs that MATRIX puts first and how often for the other pairs of the same drugs and diseases (`how_often`), counted by the script from the same graph: a link that the other pairs have as often says nothing about
these. The words of each kind, of each relation and of each source are in this module and nowhere else, and a test holds them to every relation and source that the table holds, so that a new release of the graph that
brings one more stops the build and is never shown as a code.
"""
from __future__ import annotations

import csv
import gzip
import json
import re
from dataclasses import dataclass
from functools import lru_cache

from .. import paths
from . import trail_sources as sources
from .trail import Link

TRAIL = paths.PACKAGE / "trail"
LINKS_FILE = TRAIL / "matrix_graph_links.csv.gz"
SUMMARY_FILE = TRAIL / "matrix_graph_summary.json"

# The order the kinds of link are shown in: a warning first, then the links that come closest to the disease, and the links to the gene last.
ORDER = ("contraindicated", "treats", "related_disease", "feature", "protein_disease", "acts_on_gene", "protein_gene")
KINDS = {
    "contraindicated": "The graph records the drug as contraindicated in this disease, which is a warning against giving it and not a reason for giving it",
    "treats": "The graph records the drug as a treatment of this very disease",
    "related_disease": "The graph records the drug as a treatment of a broader or a narrower disease",
    "feature": "The graph records the drug as a treatment of a feature that this disease is recorded with",
    "protein_disease": "The graph records the drug as acting on a protein that is associated with this disease",
    "acts_on_gene": "The graph records the drug as acting on this gene",
    "protein_gene": "The graph records the drug as acting on a protein that is linked to this gene by binding or by regulation, in whichever direction the graph writes it",
}
# What a reader is told once about the links of a lead of MATRIX, above the links.
LINKS_HEADING = "Possible links in the Every Cure knowledge graph"
ABOUT_THE_LINKS = (
    "MATRIX does not say why it puts a drug first. These are the short links, in the graph it was trained on, between the drug and the disease or the gene. "
    "A link is a possible connection and not what the model used. How often a link of each kind exists for the pairs that MATRIX puts first, and for other pairs of the same drugs, is said beside it, "
    "because a link that every pair has says nothing about this one."
)
# What the pairs are, for the sentence that counts them: a link to a disease is counted over the diseases of the genes, a link to a gene over the genes.
THINGS = {"disease": "diseases", "gene": "genes"}
# How much more often the pairs that MATRIX puts first have a link of a kind than the other pairs do: from this many times it is called much more, from this many somewhat more, and below it hardly more than chance.
MUCH_MORE, SOMEWHAT_MORE = 3.0, 1.5

# What each relation says, in the order a reader reads a step. A relation that has no direction in what it says (two proteins that bind, a gene associated with a disease) is read from the node the path came from, so
# that a path reads from the drug onwards; the others are read as the graph writes them.
SAYS = {
    "treats": "is recorded as a treatment of",
    "applied_to_treat": "is recorded as used to treat",
    "treats_or_applied_or_studied_to_treat": "is recorded as used, or studied, to treat",
    "contraindicated_in": "is recorded as contraindicated in",
    "affects": "is recorded as affecting",
    "regulates": "is recorded as regulating",
    "interacts_with": "is recorded as interacting with",
    "directly_physically_interacts_with": "is recorded as binding directly to",
    "physically_interacts_with": "is recorded as binding",
    "genetically_interacts_with": "is recorded as interacting genetically with",
    "associated_with": "is recorded as associated with",
    "gene_associated_with_condition": "is recorded as associated with",
    "genetically_associated_with": "is recorded as genetically associated with",
    "causes": "is recorded as a cause of",
    "has_phenotype": "is recorded as having the feature",
    "manifestation_of": "is recorded as a feature of",
    "subclass_of": "is a kind of",
    "superclass_of": "is a broader group of diseases that includes",
}
# The same relations in the few words a line of the picture has room for, and the words that head its three columns. A line is drawn with an arrow that points the way the graph records the relation, so
# "regulates" is read from the box the arrow leaves to the box it reaches. Every relation of SAYS must have its short form, so a relation that the build learns of cannot be drawn without words.
PICTURE_SAYS = {
    "treats": "treats",
    "applied_to_treat": "used to treat",
    "treats_or_applied_or_studied_to_treat": "used or studied to treat",
    "contraindicated_in": "contraindicated in",
    "affects": "affects",
    "regulates": "regulates",
    "interacts_with": "interacts with",
    "directly_physically_interacts_with": "binds directly",
    "physically_interacts_with": "binds",
    "genetically_interacts_with": "interacts genetically",
    "associated_with": "associated with",
    "gene_associated_with_condition": "associated with",
    "genetically_associated_with": "genetically associated",
    "causes": "causes",
    "has_phenotype": "has the feature",
    "manifestation_of": "a feature of",
    "subclass_of": "is a kind of",
    "superclass_of": "includes",
}
PICTURE_COLUMNS = ("The drug", "What the graph links it to", "The gene, or its disease")
PICTURE_ABOUT = "Each box is something the graph holds, and each arrow is a link that it records, drawn the way the graph records it."
PICTURE_WARNING = "A link that warns against the drug is in orange."
PICTURE_SWIPE = "Swipe sideways to see the whole picture."
RECORDS_HEADING = "The records behind each link"
PICTURE_LABEL = "A picture of the possible links, which the list under it writes out in words"


def picture_words() -> dict[str, str]:
    """The short form of each relation, by the sentence the steps say it in: what the page needs to put a word on an arrow."""
    if set(PICTURE_SAYS) != set(SAYS):
        raise KeyError(f"the relations of the picture and of the steps differ: {sorted(set(PICTURE_SAYS) ^ set(SAYS))}")
    out: dict[str, str] = {}
    for relation, said in SAYS.items():
        if out.setdefault(said, PICTURE_SAYS[relation]) != PICTURE_SAYS[relation]:
            raise ValueError(f"two relations that the steps say in the same words are given two short forms: {said!r}")
    return out


READ_FROM_THE_NODE_THE_PATH_CAME_FROM = frozenset({
    "contraindicated_in", "interacts_with", "directly_physically_interacts_with", "physically_interacts_with", "genetically_interacts_with", "associated_with", "genetically_associated_with",
})
HOW_IT_WAS_MADE = {
    "manual_agent": "curated by people",
    "automated_agent": "made by a program",
    "data_analysis_pipeline": "calculated from measurements",
    "manual_validation_of_automated_agent": "made by a program and checked by people",
    "not_provided": "",
}

COLUMNS = ("drug", "target", "drug_node", "target_node", "shape", "place", "how_many", "via", "via_name", "via_kind", "via_edges", "first_predicate", "first_forward", "first_source", "first_agent", "first_papers",
           "second_predicate", "second_forward", "second_source", "second_agent", "second_papers")


@dataclass(frozen=True)
class GraphLink:
    """One row of the table of the script: one path of one or two edges from a drug to a disease or a gene, and how many of its kind the pair has."""

    drug: str                   # the identifier of the drug in the list of MATRIX
    target: str                 # the identifier of the disease, or the symbol of the gene
    drug_node: str              # the node of the graph the drug is
    target_node: str
    shape: str                  # the kind of link, a key of `KINDS`
    place: int                  # 1 for the best link of its kind for the pair
    how_many: int               # how many links of its kind the pair has in all
    via: str                    # the node between, or nothing for a link of one edge
    via_name: str
    via_edges: int | None       # how many edges the node between has in the whole graph
    first_predicate: str
    first_forward: bool         # whether the first edge is written from the drug
    first_source: str
    first_agent: str
    first_papers: tuple[str, ...]
    second_predicate: str
    second_forward: bool        # whether the second edge is written from the disease or the gene (the end of the path)
    second_source: str
    second_agent: str
    second_papers: tuple[str, ...]


def _papers(text: str) -> tuple[str, ...]:
    return tuple(piece.removeprefix("PMID:") for piece in text.split(";") if piece)


@lru_cache(maxsize=1)
def links() -> dict[tuple[str, str], tuple[GraphLink, ...]]:
    """Every link of the table, by (drug of MATRIX, disease or gene), in the order of the table: the kinds in the order of the script and, within a kind, the best first."""
    out: dict[tuple[str, str], list[GraphLink]] = {}
    with gzip.open(LINKS_FILE, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if tuple(reader.fieldnames or ()) != COLUMNS:
            raise ValueError(f"the table of links has the columns {reader.fieldnames}, and this module reads {COLUMNS}")
        for row in reader:
            out.setdefault((row["drug"], row["target"]), []).append(GraphLink(
                drug=row["drug"], target=row["target"], drug_node=row["drug_node"], target_node=row["target_node"], shape=row["shape"], place=int(row["place"]), how_many=int(row["how_many"]),
                via=row["via"], via_name=row["via_name"], via_edges=int(row["via_edges"]) if row["via_edges"] else None, first_predicate=row["first_predicate"], first_forward=row["first_forward"] == "1",
                first_source=row["first_source"], first_agent=row["first_agent"], first_papers=_papers(row["first_papers"]), second_predicate=row["second_predicate"],
                second_forward=row["second_forward"] == "1", second_source=row["second_source"], second_agent=row["second_agent"], second_papers=_papers(row["second_papers"]),
            ))
    return {key: tuple(found) for key, found in out.items()}


@lru_cache(maxsize=1)
def summary() -> dict:
    return json.loads(SUMMARY_FILE.read_text(encoding="utf-8"))


def plain_name(name: str) -> str:
    """A node as a reader reads it: the graph names a protein "PTCH1 protein, human" and a gene "phosphomannomutase 2, human", and the ", human" says what no reader needs."""
    return re.sub(r"\s*,\s*human$", "", name.strip())


def how_often(shape: str) -> str:
    """How often a kind of link exists for the pairs that MATRIX puts first and for the other pairs of the same drugs and diseases (or genes), and what that says, from the counts of the script."""
    found = summary()["shapes"][shape]
    mine, others = found["proposed_with_a_link"] / found["proposed_pairs"], found["other_with_a_link"] / found["other_pairs"]
    counts = (f"{found['proposed_with_a_link']:,} of the {found['proposed_pairs']:,} pairs that MATRIX puts first have a link of this kind ({mine:.1%}), "
              f"and {found['other_with_a_link']:,} of the {found['other_pairs']:,} other pairs of the same drugs and {THINGS[found['target']]} do ({others:.1%})")
    if others == 0:
        return f"{counts}: no other pair has one"
    lift = mine / others
    if lift >= MUCH_MORE:
        return f"{counts}: {lift:.1f} times as often, much more than chance"
    if lift >= SOMEWHAT_MORE:
        return f"{counts}: {lift:.1f} times as often, somewhat more than chance"
    if lift >= 1:
        return f"{counts}: {lift:.1f} times as often, hardly more than chance, so a link of this kind says little"
    return f"{counts}: less often than for the other pairs, so a link of this kind says nothing in favour of a pair"


def _how_recorded(agent: str, papers: tuple[str, ...]) -> str:
    if agent not in HOW_IT_WAS_MADE:
        raise KeyError(f"the graph names an agent that the trails do not know: {agent!r}")
    cited = ""
    if papers:
        cited = "cites PubMed " + (papers[0] if len(papers) == 1 else f"{papers[0]} and {papers[1]}")
    return "; ".join(piece for piece in (HOW_IT_WAS_MADE[agent], cited) if piece)


def _says(predicate: str) -> str:
    if predicate not in SAYS:
        raise KeyError(f"the graph names a relation that the trails do not know: {predicate!r}")
    return SAYS[predicate]


def _join(*pieces: str) -> str:
    """Sentences, each without its full stop, as one note that ends with one, or nothing where there is no sentence."""
    kept = [piece for piece in pieces if piece]
    return (". ".join(kept) + ".") if kept else ""


def branch_of(found: GraphLink, drug: str, target: str, branch: int, shown_of_its_kind: int) -> list[Link]:
    """The steps of one link, as a branch: the drug and the node between, then the node between and the end of the path, each step with the source that recorded it and the papers it cites.

    `drug` and `target` are the names a reader reads for the drug and for the disease or the gene. The first step of the first link of a kind carries what the kind is and how often it exists (`how_often`).
    The record of a step is the edge as the graph writes it, with the identifiers of the two nodes, which is how it is found in the graph; a contraindication is written both ways round in the graph (PrimeKG) and is read
    as the drug being contraindicated in the disease whichever way it is written.
    """
    middle = plain_name(found.via_name) if found.via else target
    first_note = _how_recorded(found.first_agent, found.first_papers)
    if found.place == 1:
        of_its_kind = "1 link of this kind joins the two in the graph" if found.how_many == 1 else f"{found.how_many:,} links of this kind join the two in the graph"
        if shown_of_its_kind < found.how_many:
            of_its_kind += f", and the {shown_of_its_kind} best are shown, those from the most careful sources first and then those through the nodes with the fewest records"
        first_note = _join(f"{KINDS[found.shape]}: {how_often(found.shape)}", of_its_kind, first_note)
    if found.via and found.via_edges:
        first_note = _join(first_note.removesuffix("."), f"{middle} has {found.via_edges:,} records in the graph")
    other_end = found.via or found.target_node
    first_subject, first_object = (found.drug_node, other_end) if found.first_forward else (other_end, found.drug_node)
    steps = [Link(
        start=drug, says=_says(found.first_predicate), end=middle, source=sources.graph_source(found.first_source), record=f"{first_subject} {found.first_predicate} {first_object}",
        url=sources.EVERY_CURE_GRAPH, note=first_note, branch=branch,
    )]
    if found.via:
        from_the_end = found.second_forward         # the edge is written from the disease or the gene, which is the end of the path
        subject, object_ = (found.target_node, found.via) if from_the_end else (found.via, found.target_node)
        reads_the_path_way = found.second_predicate in READ_FROM_THE_NODE_THE_PATH_CAME_FROM or not from_the_end
        start, finish = (middle, target) if reads_the_path_way else (target, middle)
        steps.append(Link(
            start=start, says=_says(found.second_predicate), end=finish, source=sources.graph_source(found.second_source), record=f"{subject} {found.second_predicate} {object_}",
            url=sources.EVERY_CURE_GRAPH, note=_join(_how_recorded(found.second_agent, found.second_papers)), branch=branch,
        ))
    return steps


def branches_of(drug_id: str, drug: str, target_id: str, target: str, start: int) -> tuple[list[Link], int]:
    """The branches for one pair of a drug of MATRIX and a disease (or a gene), numbered from `start`, in the order of `ORDER`, and the number the next one is to have."""
    found = links().get((drug_id, target_id), ())
    out: list[Link] = []
    number = start
    for shape in ORDER:
        of_a_kind = [link for link in found if link.shape == shape]
        for link in of_a_kind:
            out += branch_of(link, drug, target, number, len(of_a_kind))
            number += 1
    return out, number
