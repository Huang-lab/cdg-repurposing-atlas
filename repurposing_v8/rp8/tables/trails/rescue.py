#!/usr/bin/env python3
"""The trail of a lead of genetic rescue: the experiment in a model organism, the papers that report it, and the drug's recorded action on the gene that rescued.

The finding is found again from the table the method read (`rescue.findings`): the one of the lead's suppressor whose clause, written by the engine again, is in the lead's sentence. The trail is the direction of
the disease (a loss, the only one this method speaks to), the finding with the genes as the species names them and what was done to which, one step for each paper that reports it (PubMed), and the drug's record.
Where the record does not say whether the gene was lost or gained (`G3`), the sentence says that the direction is not judged, and so does the last step.
"""
from __future__ import annotations

from ... import rescue
from ...candidates import Candidate
from ...engines import rescue as engine
from .. import trail_sources as sources
from ..trail import CannotTrace, Link
from . import common


def _the_finding(candidate: Candidate) -> rescue.Finding:
    for finding in rescue.findings().get(candidate.gene, ()):
        if finding.suppressor == candidate.via and f", and {engine._what_happened(finding, candidate.gene)}" in candidate.because:
            return finding
    raise CannotTrace(f"no finding of the table makes the sentence of {candidate.gene} / {candidate.item}")


def trace(candidate: Candidate) -> list[Link]:
    finding = _the_finding(candidate)
    in_cells = finding.organism == rescue.HUMAN_CELLS

    def named(in_the_species: str, human: str) -> str:
        return in_the_species if in_cells else f"{in_the_species} (the counterpart of {human})"

    rescued, suppressor = named(finding.rescued_in_organism, candidate.gene), named(finding.suppressor_in_organism, finding.suppressor)
    start, says = {
        rescue.LOSS: (f"Losing {suppressor}", "rescued the defect of"),
        rescue.GAIN: (f"Extra {suppressor}", "rescued the defect of"),
        rescue.NOT_SAID: (f"A change in {suppressor}", "suppressed the defect of"),
    }[finding.done]
    note = [f"in {'human cells' if in_cells else finding.organism}", f"reported in {finding.publications} publication{'' if finding.publications == 1 else 's'}"]
    if finding.done == rescue.NOT_SAID:
        note.append("the record does not say whether it was a loss or a gain")
    if finding.fan_out > 1:
        note.append(f"the same finding gives {finding.fan_out} pairs of human genes, so it does not say which pair did it")
    steps = [
        common.the_disease_needs(candidate.gene),
        Link(start=start, says=says, end=rescued, source="alliance", record=f"{finding.rescued_in_organism} and {finding.suppressor_in_organism}, {finding.organism}", url=sources.ALLIANCE, note="; ".join(note)),
    ]
    steps += [Link(start="The finding", says="is reported in", end=f"PubMed {pmid}", source="pubmed", record=f"PMID:{pmid}", url=sources.pubmed(pmid)) for pmid in finding.pmids]
    steps.append(common.drug_acts_on(candidate, finding.suppressor))
    if finding.done == rescue.NOT_SAID:
        steps.append(common.direction_not_judged())
    return steps
