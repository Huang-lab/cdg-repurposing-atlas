#!/usr/bin/env python3
"""The trail of a lead of the MATRIX method: where MATRIX put the drug, who says the gene causes the disease, and how the drug is connected to the disease or the gene in the graph MATRIX was trained on.

The sentence of a lead (`engines/matrix.py`) says two things: MATRIX puts the drug at a place among the drugs of a disease that the gene causes, and puts the disease at a place among the diseases of the drug. This
builder finds the placing the sentence is about by running the engine's own loop again for the disease the lead names (`via`) and keeping the placing whose sentence is the lead's sentence, word for word, so that a
trail that disagrees with its lead cannot be built.

**The steps of the reasoning** (branch 0) are the placing of MATRIX and the claim, gathered by Monarch from OMIM, Orphanet and ClinGen, that the gene causes the disease.
**The branches** (1, 2, ...) are the short links that the Every Cure knowledge graph holds between the drug and the disease, and between the drug and the gene (`trail_graph.py`): each is a possible connection, and
none of them is the reasoning of the model, which does not say what it used. Where the graph holds none, a step says so, because the score then rests on what the model learned of the whole graph and on nothing that
can be read from it. That statement is made only for the 198 genes that the links were looked for: for another gene (a gene of the benchmark, which this table does not show) nothing was looked for and nothing is said.
"""
from __future__ import annotations

from functools import lru_cache

from ... import library, matrix
from ...candidates import Candidate
from ...engines import matrix as engine
from ...universe import cdg_genes
from .. import trail_graph as graph, trail_sources as sources
from ..trail import CannotTrace, Link

WHO_SAYS_A_GENE_CAUSES_A_DISEASE = {"omim": "OMIM", "orphanet": "Orphanet", "clingen": "ClinGen"}
THE_TWO_LISTS_AGREE = "the two lists agree, so the drug stands out for this disease and not for every disease"
THE_DRUG_IS_HIGH_FOR_MANY = "MATRIX puts this drug high for a great many diseases, so its place here says little about this one"
WHAT_MATRIX_DOES_NOT_SAY = "MATRIX does not say why the drug and the disease go together, or which way the drug works, so the direction is not judged and this may help or harm"


@lru_cache(maxsize=1)
def _entry_keys() -> dict[str, dict[str, str]]:
    return {track: library.key_of_entry(track) for track in (library.DRUG, library.NUTRIENT)}


def _the_placing_of(candidate: Candidate) -> tuple[matrix.Disease, matrix.Placing, str]:
    """The disease, the placing and the name of the drug that the sentence of the lead is about: the one whose sentence, made by the engine again, is the lead's sentence."""
    name = library.items(candidate.track)[candidate.item].name
    for disease in matrix.diseases().get(candidate.gene, ()):
        if disease.name != candidate.via:
            continue
        for placing in matrix.placings().get(disease.disease_id, ()):
            grade = engine.grade_of(placing)
            if grade != candidate.grade:
                continue
            for entry in matrix.entries().get(placing.drug_id, ()):
                key = _entry_keys()[entry.track].get(entry.therapeutic_id)
                if key is None or library.one_track(entry.track, key) != (candidate.track, candidate.item):
                    continue
                shown = name if name.lower() == entry.drug.lower() else f"{name} (MATRIX's name for it is {entry.drug})"
                if engine._what_matrix_said(placing, disease, shown, grade) == candidate.because:
                    return disease, placing, shown
    raise CannotTrace(f"no placing of MATRIX makes the sentence of {candidate.gene} / {candidate.item}")


def _names(sources_of_the_claim: tuple[str, ...]) -> str:
    names = [WHO_SAYS_A_GENE_CAUSES_A_DISEASE[source] for source in sources_of_the_claim]
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def trace(candidate: Candidate) -> list[Link]:
    disease, placing, shown = _the_placing_of(candidate)
    name = library.items(candidate.track)[candidate.item].name
    place = engine._ordinal
    note = [f"The disease is put {place(placing.column_rank)} of {placing.column_of:,} diseases for the drug"]
    note.append(THE_DRUG_IS_HIGH_FOR_MANY if candidate.grade == "X3" else THE_TWO_LISTS_AGREE)
    note.append(WHAT_MATRIX_DOES_NOT_SAY)
    steps = [
        Link(start=shown, says=f"is put {place(placing.row_rank)} of {disease.scored_drugs:,} drugs by MATRIX for", end=disease.name, source="matrix", record=f"{placing.drug_id} for {disease.disease_id}",
             url=sources.MATRIX_SCORES, note="; ".join(note)),
        Link(start=candidate.gene, says="is recorded as a cause of", end=disease.name, source="monarch", record=disease.disease_id, url=sources.monarch(disease.disease_id),
             note=f"Monarch gathers the claim from {_names(disease.sources)}"),
    ]
    if candidate.gene not in cdg_genes():
        return steps
    on_the_disease, next_branch = graph.branches_of(placing.drug_id, name, disease.disease_id, disease.name, 1)
    on_the_gene, _ = graph.branches_of(placing.drug_id, name, candidate.gene, candidate.gene, next_branch)
    if not on_the_disease and not on_the_gene:
        steps.append(Link(start="No short link", says="was found in the Every Cure knowledge graph between", end=f"{name} and {disease.name} or {candidate.gene}",
                          note="The graph is the one MATRIX was trained on, so the score rests on what the model learned of the whole graph. "
                               "None of the seven kinds of short link that were looked for was found; links that come only from text mining, or that pass through a very general item, were left out, so this does not say that the graph holds no connection"))
    return steps + on_the_disease + on_the_gene
