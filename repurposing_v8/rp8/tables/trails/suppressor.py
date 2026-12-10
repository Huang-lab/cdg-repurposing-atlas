#!/usr/bin/env python3
"""The trail of a lead of the interaction-based suppressor: how the protein the drug acts on is joined to the gene's, and the drug's recorded action on it.

**`I1`**: a regulator that the curated pathway records as switching the gene on or off, acted on so that the gene goes up: the edge of the pathway, the drug's record, and the method's own step that says the
drug raises the gene. **`I2`**: a protein that binds the gene's in experiments: the interaction (STRING) with its experimental score, which the sentence quotes, and the drug's record. **`I3`**: the same through one
protein in between: two interactions, each with its score, and the drug's record. The direction of the disease is the method's own step in each, and the scores are read again from the table the method read.
"""
from __future__ import annotations

import re

from ...candidates import Candidate
from ..trail import CannotTrace, Link
from . import common


def trace(candidate: Candidate) -> list[Link]:
    gene, grade, via = candidate.gene, candidate.grade, candidate.via
    steps = [common.the_disease_needs(gene)]
    if grade == "I1":
        found = re.search(rf"^{re.escape(via)} (switches on|switches off) {re.escape(gene)} in the curated pathway", candidate.because)
        if not found:
            raise CannotTrace(f"the sentence does not say that {via} switches {gene} on or off")
        sign = 1 if found.group(1) == "switches on" else -1
        return steps + [
            common.switches(via, gene, sign),
            common.drug_acts_on(candidate, via),
            Link(start=f"A drug that acts on {via} this way", says="raises", end=gene, note=f"{via} {found.group(1)} {gene}, and the disease is a loss of function"),
        ]
    if grade == "I2":
        link, score = common.binds(via, gene)
        if f"interaction score {score / 1000:.2f} of 1" not in candidate.because:
            raise CannotTrace(f"the sentence quotes another score than the {score / 1000:.2f} of the table for {via} and {gene}")
        return steps + [link, common.drug_acts_on(candidate, via)]
    if grade != "I3":
        raise CannotTrace(f"the suppressor has no grade {grade}")
    middle, partner = (piece.strip() for piece in via.split(","))
    first, _ = common.binds(middle, gene)
    second, _ = common.binds(partner, middle)
    return steps + [first, second, common.drug_acts_on(candidate, partner)]
