#!/usr/bin/env python3
"""A drug that the MATRIX model of Every Cure puts among the first for a disease that the gene causes.

MATRIX is a model that was trained on drug-disease pairs and scores every drug of its list against every disease of its list. This method reads its public scores (`matrix.py`), takes the diseases a gene
causes, and offers the catalogue entries of the drugs that MATRIX puts first for them. It is the one method here that does not reason from the gene's biology at all: it asks what a model of the whole of
the literature on drugs and diseases says, and it is judged like every other method, by what share of what it offers is a known treatment.

**Two places, because the first drugs of a disease are mostly the same drugs.** A hundred drugs hold three of every five places among the first thirty of the diseases of the table: MATRIX puts a corticosteroid or
a cytotoxic drug near the top for a very large share of diseases. A drug that is first for every disease says nothing about this one. So each drug has two places, **the row place** (among the drugs of the
disease) and **the column place** (among the diseases of the drug), and the grade says whether both are near the front. A drug that is among the first ten of a disease and the disease is among the first
hundredth of the drug's diseases is a drug MATRIX connects to this disease in particular; a drug among the first ten whose disease is not among the first twentieth is a drug MATRIX puts first for a great many.

**Direction is not judged.** MATRIX has no direction of effect: it says a drug and a disease go together and not whether the drug raises or lowers anything. So no lead here says which way the drug works, and
each says so. The one thing that can be judged without MATRIX is a drug recorded as acting on the gene's own protein the wrong way round (lowering a protein that is already lost, or raising one that is
overactive), which is not offered, because it would make the disease worse.

**What it cannot see.** The public table leaves out the pairs MATRIX was trained on, which are mostly the known treatments (its documentation says so), so a known treatment of a disease is mostly not in the
list of the disease at all, and what this finds is what MATRIX thinks beyond what it was taught. The documentation also says one of its training sets is taken from regulatory authorities, which is what a list
of approvals is, so some of what it finds on such a list it may have been given: the benchmark says so beside the method. A drug of MATRIX is matched to a catalogue entry by identifier or by name, and
where its list folds related salts or names a related compound as a synonym, the match follows it, which is why a reason says the name MATRIX gave the drug beside the name of the entry. MATRIX scores no
nutrient as a class, and a disease that has no list (a disease of a gene that Monarch does not link to one MATRIX scores) has nothing.

| Grade | The drug |
| --- | --- |
| `X1` | is among the first ten of a disease the gene causes, and the disease is among the first hundredth of the drug's diseases: MATRIX connects the two in particular |
| `X2` | is among the first thirty, and the disease is among the first twentieth of the drug's diseases |
| `X3` | is among the first ten of the disease, and the disease is not among the first twentieth of the drug's: MATRIX puts the drug first for a great many diseases |

The strongest thirty leads of each grade are kept for a gene, by the geometric mean of the two shares (the place among the disease's drugs over their number, and the place among the drug's diseases over theirs).

**The thirty are chosen before the register.** As for every method added in version 8, the cap is applied before the register removes anything. The first places of many diseases are held by chemotherapy and by
withdrawn drugs, which the register removes, so a gene can show fewer than thirty in a grade although more were available. For the 198 CDG genes and for the genes of the development list that have a known
treatment this leaves under one place in a hundred empty; for genes of cancer, whose first drugs are mostly chemotherapy, it leaves more, and nothing here is shown or scored for them.

**Where another method proposes the same lead.** This method says nothing about mechanism, but its grades are in the order of how direct they are like those of every method, so a lead that a method of mechanism
proposes too is credited to the more direct of the two grades (`candidates.merge`), and a small share of what the carried methods show for the CDG genes (under one lead in a hundred) is credited to a grade of
this method. Nothing is lost by it: both reasons are shown, and each method is measured on everything it proposed, credited or not (`benchmark/measure.py`); only the kind of lead that is counted and shown
beside the lead is the one it is credited to.
"""
from __future__ import annotations

import math
from functools import lru_cache

from .. import library, matrix, pharmacology as pharm, resources
from ..candidates import Candidate

METHOD = "matrix"
# This method says something about genes of every disease, not only about the 198, so it can be put to the benchmark.
CAN_BE_TESTED = True
# MATRIX and the table that says which gene causes which disease, and the regulatory indications that the documentation of MATRIX says one of its training sets was taken from.
INPUT_RESOURCES = (resources.MATRIX, resources.MONARCH, *resources.REGULATORY_INDICATIONS)

# The places that make a grade, set by reasoning about the table and by no answer list: the first ten and the first thirty of a disease's drugs, and the first hundredth and the first twentieth of a drug's
# diseases. If the two lists were unrelated, one drug in a hundred of the first ten would have the disease in its first hundredth; in the table it is about one in six.
FIRST_TEN, FIRST_THIRTY = 10, 30
FIRST_HUNDREDTH, FIRST_TWENTIETH = 0.01, 0.05
# The most leads kept for one gene in one grade.
MOST_PER_GRADE = 30
LEARNED_ON = (
    "a model that Every Cure trained, which this method did not train: its documentation says it was trained on curated drug-disease pairs, one set of them taken from regulatory authorities, and that the pairs "
    "used in training are left out of the public table. Nothing was fitted here, and the direction of each gene was read from UniProt. Five values were set by reasoning about the table and by no answer list: "
    f"the first {FIRST_TEN} and the first {FIRST_THIRTY} of a disease's drugs, the first hundredth and the first twentieth of a drug's diseases, and at most {MOST_PER_GRADE} leads kept for a gene in a grade"
)

GRADES = ("X1", "X2", "X3")
MEANING = {
    "X1": "is among the first ten of a disease the gene causes, and the disease is among the first hundredth of the drug's diseases: MATRIX connects the two in particular",
    "X2": "is among the first thirty of a disease the gene causes, and the disease is among the first twentieth of the drug's diseases",
    "X3": "is among the first ten of a disease the gene causes, and the disease is not among the first twentieth of the drug's diseases: MATRIX puts the drug first for a great many diseases",
}
CANNOT = ("this is a model's score and not a reason: it does not say why the drug and the disease go together, or which way the drug works, so the direction is not judged; the public table leaves out the pairs "
          "MATRIX was trained on, which are mostly the known treatments, and one of its training sets is taken from regulatory authorities; a drug is matched to a catalogue entry by identifier or by name, "
          "and where the list of MATRIX folds related salts or names a related compound as a synonym, the match follows it")


def grade_of(placing: matrix.Placing) -> str | None:
    """The grade of one placing, or None where it is not among the first ten of the disease, or among the first thirty with the disease among the first twentieth of the drug's."""
    share_of_drug = placing.column_rank / placing.column_of
    if placing.row_rank <= FIRST_TEN and share_of_drug <= FIRST_HUNDREDTH:
        return "X1"
    if placing.row_rank <= FIRST_THIRTY and share_of_drug <= FIRST_TWENTIETH:
        return "X2"
    if placing.row_rank <= FIRST_TEN:
        return "X3"
    return None


def _ordinal(number: int) -> str:
    teens = number % 100 in (11, 12, 13)
    return f"{number:,}{'th' if teens else {1: 'st', 2: 'nd', 3: 'rd'}.get(number % 10, 'th')}"


def _strength(placing: matrix.Placing, scored_drugs: int) -> float:
    """Only to order leads within one grade: one minus the geometric mean of the two shares, so a drug that is first in both lists is 1 and one that is last in both is 0."""
    return round(1.0 - math.sqrt((placing.row_rank / scored_drugs) * (placing.column_rank / placing.column_of)), 6)


def _what_matrix_said(placing: matrix.Placing, disease: matrix.Disease, drug: str, grade: str) -> str:
    where = (f"MATRIX, a model of Every Cure that scores every drug of its list against every disease, puts {drug} {_ordinal(placing.row_rank)} of {disease.scored_drugs:,} drugs for {disease.name}, "
             f"which {disease.gene} causes, and puts that disease {_ordinal(placing.column_rank)} of {placing.column_of:,} diseases for the drug")
    if grade == "X3":
        where += ", so MATRIX puts this drug high for a great many diseases and its place here says little about this one"
    else:
        where += ", so the two lists agree and the drug stands out for this disease and not for every disease"
    return where + "; MATRIX does not say whether the drug raises or lowers anything, so the direction is not judged and this may help or harm"


def _kept(found: dict[tuple[str, str], Candidate]) -> list[Candidate]:
    """The strongest `MOST_PER_GRADE` of each grade, the ties settled by the track and the item so that nothing depends on the order of a dictionary."""
    out = []
    for grade in GRADES:
        of_grade = sorted((c for c in found.values() if c.grade == grade), key=lambda c: (-c.strength, c.track, c.item))
        out += of_grade[:MOST_PER_GRADE]
    return out


def for_gene(gene: str) -> list[Candidate]:
    diseases = matrix.diseases().get(gene, ())
    if not diseases:
        return []
    direction = pharm.directions().get(gene)
    # A drug recorded as acting on the gene's own protein the wrong way round would make the disease worse: lowering a protein that is lost, or raising one that is overactive. The records are kept under
    # the drug's key and a lead under the key of the one track it belongs to, which for an item on both catalogues is another key, so both are put to one track before they are compared.
    worse = {library.one_track(library.DRUG, r.item) for r in pharm.records().get(gene, ()) if (direction == "LoF" and r.lowers) or (direction == "GoF" and r.raises)}
    keys = {track: library.key_of_entry(track) for track in (library.DRUG, library.NUTRIENT)}
    found: dict[tuple[str, str], Candidate] = {}
    for disease in diseases:
        for placing in matrix.placings().get(disease.disease_id, ()):
            grade = grade_of(placing)
            if grade is None:
                continue
            for entry in matrix.entries().get(placing.drug_id, ()):
                key = keys[entry.track].get(entry.therapeutic_id)
                if key is None:
                    continue
                at = library.one_track(entry.track, key)
                if at in worse:
                    continue
                name = library.items(at[0])[at[1]].name
                shown = name if name.lower() == entry.drug.lower() else f"{name} (MATRIX's name for it is {entry.drug})"
                strength = _strength(placing, disease.scored_drugs)
                held = found.get(at)
                if held is None or (GRADES.index(grade), -strength) < (GRADES.index(held.grade), -held.strength):
                    found[at] = Candidate(gene=gene, track=at[0], item=at[1], method=METHOD, grade=grade, because=_what_matrix_said(placing, disease, shown, grade), strength=strength,
                                          via=disease.name, claim=f"MATRIX puts {name} among the first drugs for a disease that {gene} causes")
    return _kept(found)


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


@lru_cache(maxsize=1)
def reachable_genes() -> frozenset[str]:
    """Genes this method has a lead for: a disease that MATRIX has a list of drugs for, and a drug among the first of it that a catalogue has an entry for."""
    return frozenset(gene for gene in sorted(matrix.diseases()) if for_gene(gene))
