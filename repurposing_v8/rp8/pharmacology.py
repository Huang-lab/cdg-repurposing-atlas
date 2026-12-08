#!/usr/bin/env python3
"""What is recorded about drugs acting on proteins and about proteins acting on one another, read once and shared by the methods that reason from them.

Three methods read the same records (`engines/target.py`, `engines/suppressor.py`, `engines/proximity.py`), and each of them has to read them the same way or a difference between their figures could
come from the reading and not from the reasoning. So the reading is here and the reasoning is in the methods.

**A drug's action is read as the whole of what ChEMBL wrote.** `INVERSE AGONIST` is never read as `AGONIST`, because the action is one recorded token and is compared as one. An action that
has no direction (a modulator, a substrate, a binding agent) can be matched to no disease, so it is not a record here, except in `targets()`, which says only that a drug acts on a protein.
Records of a catalogue entry that only borrows another approved drug's identifier are not its own and are left out, which is the fault version 5 had with stereoisomers that carried a neighbour's mechanism.

**A signed edge is used only when it is well curated.** The pathway resource records whether one protein switches another on or off. An edge is used when it is in the curated core at a standard of at
least `MIN_CURATION` sources.

**A hub says nothing about any one protein.** A protein that acts on more than `MAX_DEGREE` others in the curated pathway, or is acted on by more than that many, is a hub, and so is a protein with more than
`MAX_PARTNERS` partners in the experimental interaction network. Which direction is asked depends on the part the protein plays, and each method says which: a regulator is asked what it acts on,
a neighbour what acts on it, a protein on a path both, and a partner in the experimental network the experimental network.
"""
from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache

import pandas as pd

from . import library, paths

# What a recorded action does to the protein. These are whole recorded tokens: `INVERSE AGONIST` is in the second set and not in the first.
RAISES = library.ACTIVATOR_TOKENS | {"STABILISER", "STABILIZER", "CHAPERONE", "COFACTOR"}
LOWERS = library.INHIBITOR_TOKENS | {"DISRUPTING AGENT", "SEQUESTERING AGENT", "CHELATING AGENT"}
# An edge is used only when it is curated at a standard of at least this many sources, and a protein with more partners than this, in the direction used, is a hub.
MIN_CURATION = 2
MAX_DEGREE = 30
# What the recorded direction of a disease gene may be, and what each means for the drug that is wanted on the gene's own protein.
DIRECTIONS = ("LoF", "GoF", "mixed")
# The experimental score of the interaction network, out of 1000, from which a pair counts as bound, and the most partners a protein can have in that network before it is a hub.
BOUND_FROM = 500
MAX_PARTNERS = 40


@dataclass(frozen=True)
class Record:
    """What ChEMBL records about one drug acting on one protein."""

    item: str
    action: str
    raises: bool
    lowers: bool
    specificity: float      # 1 for a single protein, less for a drug recorded against a group of proteins
    note: str               # the recorded mechanism, in ChEMBL's words


@lru_cache(maxsize=1)
def _mechanisms() -> tuple[tuple[str, str, str, str, int, str], ...]:
    """Every recorded mechanism of a drug of the catalogue, as (gene, item, action, kind of target, how many components the target has, the mechanism in ChEMBL's words)."""
    frame = pd.read_csv(paths.NETWORKS / "chembl_mechanisms.csv.gz", dtype=str, keep_default_na=False)
    keys = library.key_of_entry(library.DRUG)
    borrowing = library.entries_that_borrow()
    rows = []
    for row in frame.itertuples(index=False):
        key = keys.get(row.therapeutic_id)
        if key is None or row.therapeutic_id in borrowing:
            continue
        rows.append((row.gene, key, row.action_type.strip().upper(), row.target_type, int(row.n_components) if row.n_components.isdigit() else 1, row.mechanism_of_action))
    return tuple(rows)


@lru_cache(maxsize=1)
def records() -> dict[str, tuple[Record, ...]]:
    """Every drug's recorded action on each protein, by gene, where the action has a direction."""
    out: dict[str, dict[tuple[str, str], Record]] = defaultdict(dict)
    for gene, item, action, kind, components, note in _mechanisms():
        raises, lowers = action in RAISES, action in LOWERS
        if not raises and not lowers:
            continue
        specificity = 1.0 if kind == "SINGLE PROTEIN" else (0.75 if components <= 4 else 0.45)
        out[gene].setdefault((item, action), Record(item, action, raises, lowers, specificity, note))
    return {gene: tuple(sorted(found.values(), key=lambda r: (r.item, r.action))) for gene, found in sorted(out.items())}


@lru_cache(maxsize=1)
def targets() -> dict[str, tuple[tuple[str, float], ...]]:
    """For each gene, the drugs recorded as acting on its protein in any way at all, with how specific the record is, whether or not the action has a direction."""
    out: dict[str, dict[str, float]] = defaultdict(dict)
    for gene, item, _action, kind, components, _note in _mechanisms():
        specificity = 1.0 if kind == "SINGLE PROTEIN" else (0.75 if components <= 4 else 0.45)
        out[gene][item] = max(out[gene].get(item, 0.0), specificity)
    return {gene: tuple(sorted(found.items())) for gene, found in sorted(out.items())}


@lru_cache(maxsize=1)
def targets_of_each_drug() -> dict[str, int]:
    """How many proteins a drug is recorded as acting on, which is how much a lead on one of them says about that protein in particular."""
    genes_of: dict[str, set[str]] = defaultdict(set)
    for gene, found in targets().items():
        for item, _specificity in found:
            genes_of[item].add(gene)
    return {item: len(genes) for item, genes in sorted(genes_of.items())}


@lru_cache(maxsize=1)
def directions() -> dict[str, str]:
    """What the loss or the gain of each gene's protein does, as recorded: `LoF`, `GoF`, `mixed` where it depends on the variant, or something that is none of those."""
    frame = pd.read_csv(paths.LIBRARY / "gene_universe.csv", dtype=str, keep_default_na=False)
    return dict(zip(frame["hgnc_symbol"], frame["default_direction"]))


@lru_cache(maxsize=1)
def signed_edges() -> tuple[dict[str, tuple[tuple[str, int, int], ...]], dict[str, tuple[tuple[str, int, int], ...]]]:
    """The curated signed edges, as (the genes each gene acts on, the genes that act on each gene), each as (gene, sign, how well curated)."""
    frame = pd.read_csv(paths.NETWORKS / "omnipath_directed_human.csv.gz", dtype=str, keep_default_na=False)
    acts_on: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    acted_on_by: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    for row in frame.itertuples(index=False):
        if row.is_curated_core != "1" or int(row.curation_effort) < MIN_CURATION or row.sign not in ("1", "-1") or row.source_gene == row.target_gene:
            continue
        sign, effort = int(row.sign), int(row.curation_effort)
        acts_on[row.source_gene].append((row.target_gene, sign, effort))
        acted_on_by[row.target_gene].append((row.source_gene, sign, effort))

    def frozen(edges: dict[str, list[tuple[str, int, int]]]) -> dict[str, tuple[tuple[str, int, int], ...]]:
        return {gene: tuple(sorted(rows)) for gene, rows in sorted(edges.items())}

    return frozen(acts_on), frozen(acted_on_by)


@lru_cache(maxsize=1)
def bound() -> dict[str, tuple[tuple[str, int], ...]]:
    """For each gene, the genes its protein is seen to bind in experiments, with the experimental score of the interaction network, from `BOUND_FROM` up."""
    frame = pd.read_csv(paths.ENGINE_CACHES / "string_edges.csv.gz", dtype=str, keep_default_na=False)
    out: dict[str, dict[str, int]] = defaultdict(dict)
    for row in frame.itertuples(index=False):
        score = int(row.experimental)
        if score < BOUND_FROM or row.gene_a == row.gene_b:
            continue
        for one, other in ((row.gene_a, row.gene_b), (row.gene_b, row.gene_a)):
            out[one][other] = max(out[one].get(other, 0), score)
    return {gene: tuple(sorted(found.items())) for gene, found in sorted(out.items())}


@lru_cache(maxsize=1)
def _partners_in_the_network() -> dict[str, int]:
    frame = pd.read_csv(paths.ENGINE_CACHES / "string_degrees.csv.gz", dtype=str, keep_default_na=False)
    return {row.gene: int(row.string_deg) for row in frame.itertuples(index=False)}


def is_a_hub_of_the_network(gene: str) -> bool:
    """A protein with more partners in the experimental interaction network than a protein can have a particular relation to."""
    return max(_partners_in_the_network().get(gene, 0), len(bound().get(gene, ()))) > MAX_PARTNERS


def is_a_hub(gene: str) -> bool:
    """A protein with more partners than a protein can have a particular relation to: the curated pathway says something about every one of them and so about none."""
    acts_on, acted_on_by = signed_edges()
    return len(acts_on.get(gene, ())) > MAX_DEGREE or len(acted_on_by.get(gene, ())) > MAX_DEGREE


def drug_strength(record: Record, extra: float = 1.0) -> float:
    """Only to order leads within one grade: a drug recorded against one protein, and against few, says more about that protein than one recorded against many."""
    return round(record.specificity * extra / math.log2(2.0 + targets_of_each_drug().get(record.item, 1)), 6)


def name(item: str) -> str:
    return library.items(library.DRUG)[item].name


def verb(record: Record) -> str:
    """What the drug does, as the verb of a clause about the drug: `a drug that lowers or blocks the protein`."""
    return "raises or props up" if record.raises else "lowers or blocks"


def acting(record: Record) -> str:
    """The same, as the phrase that follows "is recorded as": `raising or propping up` or `lowering or blocking`."""
    return "raising or propping up" if record.raises else "lowering or blocking"
