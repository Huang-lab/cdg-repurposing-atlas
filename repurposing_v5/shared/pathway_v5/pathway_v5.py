#!/usr/bin/env python3
"""The Reactome pathway tree that version 5 reads, from one pinned table of parent and child pathways of Homo sapiens.

Version 4 marked a pathway as "metabolic or small-molecule transport" when it lies under one of three Reactome roots:
Metabolism (R-HSA-1430728), Transport of small molecules (R-HSA-382551) and Post-translational protein modification (R-HSA-597592),
minus six sub-branches of ubiquitin, SUMO, NEDD8 and ISG15 chemistry (`fetch_complex_and_reactome_v4.py`).
The third root brings the vesicle trafficking of the N-glycosylation pathway into the set (COPII and COPI transport, cargo concentration in the ER),
so a rule that asks "which enzymes share a metabolic pathway with this gene" paired vesicle-trafficking genes with the AMPA receptor blocker
perampanel (known defect 27 of version 4).

This module gives both sets from the same table, so that the version 4 set is reproduced exactly and the narrower set (the Metabolism tree only)
is derived the same way.
The table `reactome_relation_human_v5.csv.gz` is committed, so nothing here needs the internet.
`build_pathway_v5.py` writes it from the two files that Reactome publishes.
"""
from __future__ import annotations

import csv
import gzip
from collections import defaultdict, deque
from pathlib import Path

HERE = Path(__file__).resolve().parent
RELATION = HERE / "reactome_relation_human_v5.csv.gz"

METABOLISM_ROOT = "R-HSA-1430728"          # Metabolism
SMALL_MOLECULE_TRANSPORT_ROOT = "R-HSA-382551"  # Transport of small molecules
PROTEIN_MODIFICATION_ROOT = "R-HSA-597592"   # Post-translational protein modification

# The roots and the excluded sub-branches of version 4 (`fetch_complex_and_reactome_v4.py`), copied so that the version 4 set can be reproduced.
V4_ROOTS = frozenset({METABOLISM_ROOT, SMALL_MOLECULE_TRANSPORT_ROOT, PROTEIN_MODIFICATION_ROOT})
V4_EXCLUDED_SUBTREES = frozenset({
    "R-HSA-983168",   # Antigen processing: ubiquitination and proteasome degradation
    "R-HSA-2990846",  # SUMOylation
    "R-HSA-8951664",  # Neddylation
    "R-HSA-1169408",  # ISG15 antiviral mechanism
    "R-HSA-8852135",  # Protein ubiquitination
    "R-HSA-5688426",  # Deubiquitination
})


def load_children(path: Path = RELATION) -> dict[str, list[str]]:
    """Parent pathway to its child pathways, in the order of the committed table."""
    children: dict[str, list[str]] = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            children[row["parent"]].append(row["child"])
    return dict(children)


def subtree(roots, excluded=frozenset(), children: dict[str, list[str]] | None = None) -> frozenset[str]:
    """The roots and everything below them, leaving out the excluded sub-branches and everything below those."""
    children = load_children() if children is None else children
    cut: set[str] = set()
    queue = deque(sorted(excluded))
    while queue:
        node = queue.popleft()
        if node not in cut:
            cut.add(node)
            queue.extend(c for c in children.get(node, ()) if c not in cut)
    inside: set[str] = set()
    queue = deque(sorted(roots))
    while queue:
        node = queue.popleft()
        if node in inside or node in cut:
            continue
        inside.add(node)
        queue.extend(c for c in children.get(node, ()) if c not in inside and c not in cut)
    return frozenset(inside)


def version_4_metabolic_or_transport_pathways() -> frozenset[str]:
    """The set that version 4 stored in the column `is_metabolic_or_transport` (reproduced exactly by a test)."""
    return subtree(V4_ROOTS, V4_EXCLUDED_SUBTREES)


def metabolism_tree_pathways() -> frozenset[str]:
    """Only the pathways under Reactome Metabolism: no protein modification and no transport of small molecules."""
    return subtree({METABOLISM_ROOT})
