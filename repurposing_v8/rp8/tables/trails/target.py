#!/usr/bin/env python3
"""The trail of a lead of target matching: the direction the disease needs, how the protein the drug acts on is related to the gene's, and the drug's recorded action on it.

The sentence of a lead (`engines/target.py`) is one of four. **`M1` and `M4`**: the drug is recorded as acting on the gene's own protein; the trail is the direction of the disease and the record of ChEMBL.
**`M2`**: the drug acts on a partner in the same complex, or, for a gain of function, on a close relative; the trail adds the record that makes the partner a partner (the Complex Portal) or a relative (the
metabolic model, the family of HGNC, or the protein entry). **`M3`**: the drug acts on a protein that the gene's protein switches on or off, or, for a gain of function, one that drives the gene; the trail adds the
edge of the curated pathway, and the method's own step that turns the sign of the edge into the way the neighbour moves.
Every record is found again from the lead's gene, its item and its `via`, and the sentence is held to it: the drug's record is the one whose mechanism the sentence quotes (`common.the_record_of`), and the
edge is the one whose sign the sentence says.
"""
from __future__ import annotations

import re

from ... import pharmacology as pharm
from ...candidates import Candidate
from ..trail import CannotTrace, Link
from . import common


def _the_sign(sentence: str, switcher: str) -> int:
    found = re.search(rf"{re.escape(switcher)} (switches on|switches off) ", sentence)
    if not found:
        raise CannotTrace(f"the sentence does not say that {switcher} switches anything on or off")
    return 1 if found.group(1) == "switches on" else -1


def trace(candidate: Candidate) -> list[Link]:
    gene, grade, via = candidate.gene, candidate.grade, candidate.via
    steps = [common.the_disease_needs(gene)]
    if grade in ("M1", "M4"):
        return steps + [common.drug_acts_on(candidate, gene)]
    if grade == "M2":
        relation = common.close_relative(gene, via) if " is a close relative of " in candidate.because else common.same_complex(gene, via)
        return steps + [relation, common.drug_acts_on(candidate, via)]
    if grade != "M3":
        raise CannotTrace(f"target matching has no grade {grade}")
    direction = pharm.directions()[gene]
    if candidate.because.startswith(f"{gene} switches "):
        sign = _the_sign(candidate.because, gene)
        # The sign of the edge is how the gene moves its neighbour; the neighbour moves the way the edge says when the gene is overactive, and the other way when it is lost.
        moves_up = sign * (1 if direction == "GoF" else -1) > 0
        return steps + [
            common.switches(gene, via, sign),
            Link(start=via, says="moves", end="up" if moves_up else "down", note=f"when {gene} is {'lost' if direction == 'LoF' else 'overactive'}: the sign of the edge, flipped for a loss and kept for a gain"),
            common.drug_acts_on(candidate, via),
        ]
    sign = _the_sign(candidate.because, via)
    return steps + [
        common.switches(via, gene, sign),
        Link(start=f"A drug that acts on {via} the way the edge needs", says="turns", end=f"{gene} down", note=f"{via} {'switches on' if sign > 0 else 'switches off'} {gene}, and the disease is a gain of function"),
        common.drug_acts_on(candidate, via),
    ]
