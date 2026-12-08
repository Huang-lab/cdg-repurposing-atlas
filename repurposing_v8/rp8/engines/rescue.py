#!/usr/bin/env python3
"""A drug that acts on a gene which rescued the broken gene in yeast, in flies, in worms or in cells.

When a gene is broken in a model organism, geneticists look for a second change that makes the organism well again, and the curated record of these findings is large. A rescue is the nearest an experiment gets
to showing that raising or lowering one protein can compensate for the loss of another, which is what a drug does. This method reads the record, maps both genes to the human genes they are orthologs of
(`rescue.py`), and offers a drug that acts on the gene that did the rescuing, in the direction the experiment used.

**Only a loss of function.** What a rescue experiment rescues is a mutant or a deletion, so it speaks to a disease where the human protein is lost. A gene that is a gain of function, or whose direction depends on
the variant, gets nothing here, as in `suppressor`.

**Direction is judged where the experiment says what it did, and not otherwise.** A synthetic rescue is a loss of the second gene, so the drug that is wanted lowers or blocks its protein. A dosage rescue is a gain,
so the drug raises or props up the protein. A phenotypic or genetic suppression does not say which, so a drug that acts on the protein either way is offered, as the last grade, and says that the direction is not judged.
That is only where nothing else says: when another finding of the same two genes says what was done, a finding that does not say is not used, because it would offer the drug that works against it.
A drug that is recorded as acting on the gene's own protein the wrong way round (lowering a protein that is already lost) is not offered, because it would make the disease worse.

**A finding about a family is not a finding about a gene.** A yeast gene can be the ortholog of two human genes or of sixty, and a finding about it is a finding about all of them: the table says how many human pairs
a finding made at the least (`fan_out`). A finding that made more than four is about a family, and is not used.

**A gene that rescues dozens of genes says nothing about any one.** A suppressor recorded as rescuing more than thirty different human genes (in findings this method accepts) is a general helper, and is a hub in the
sense of `pharmacology.py`: its link to any one gene is a fact about helpers.

**What it cannot see.** The defect that was rescued is a deletion or a mutation of a gene of another species, which is not the patient's disease. Most findings are one publication, so the table says how many.
The finding rarely says how much of the suppressing gene's activity was changed, so a drug that changes it by a little may do nothing, and one that changes it by a lot may be toxic.

The strongest thirty leads of each grade are kept for a gene, by how many publications say so and how few human pairs the finding made.

| Grade | The drug |
| --- | --- |
| `G1` | acts, the way the experiment needs, on a gene that rescued this one, in a finding that made one or two human pairs |
| `G2` | the same, in a finding that made three or four human pairs, so which pair did it is less certain |
| `G3` | acts on a gene that suppressed this one's defect, where no finding of the two genes says whether the gene was lost or added: the direction is not judged |
"""
from __future__ import annotations

from functools import lru_cache

from .. import library, pharmacology as pharm, rescue, resources
from ..candidates import Candidate

METHOD = "rescue"
# This method says something about genes of every disease, not only about the 198, so it can be put to the benchmark.
CAN_BE_TESTED = True
INPUT_RESOURCES = (resources.CHEMBL, resources.ALLIANCE, resources.UNIPROT)

# A finding that made at most this many human pairs is about a gene and not much of a family (one gene on one side and two on the other, or two of each is the next step).
SMALL_FAMILY = 2
# A finding that made more pairs than this is about a family, and is not used.
LARGEST_FAMILY = 4
# A suppressor recorded as rescuing more different genes than this is a general helper, and says nothing about any one.
MOST_RESCUED = 30
# The most leads kept for one gene in one grade.
MOST_PER_GRADE = 30
# The fifth value is the one of the table, which `scripts/fetch_v8_inputs.py` applies when it maps a gene of another species to the human genes it is an ortholog of (`LEAST_METHODS`): three.
LEARNED_ON = (
    "nothing: no parameter was fitted; the direction of each gene was read from UniProt, the action of each drug from ChEMBL and the findings from the genetic interactions that the Alliance of Genome Resources "
    "curates. Five values were set by reasoning about families of genes and not by any answer list: an ortholog call counts when at least three methods made it, a finding that made at most "
    f"{SMALL_FAMILY} pairs of human genes is about a gene and one that made more than {LARGEST_FAMILY} is about a family and is not used, a gene that rescues more than {MOST_RESCUED} genes is a general helper "
    f"and is not used, and at most {MOST_PER_GRADE} leads are kept for a gene in a grade"
)

GRADES = ("G1", "G2", "G3")
MEANING = {
    "G1": "acts, the way a model-organism experiment needs, on a gene that rescued this one, in a finding that made one or two human pairs",
    "G2": "the same, in a finding that made three or four human pairs, so which pair did it is less certain",
    "G3": "acts on a gene that suppressed this one's defect in a model organism, where no finding of the two genes says whether it was lost or added; the direction is not judged",
}
CANNOT = ("this rests on a mutant or a deletion in yeast, flies, worms or cell lines, which is not the patient's disease; most findings are one publication, "
          "the finding rarely says how much the suppressing gene's activity was changed, and a drug that acts on a protein in a cell type or at a dose that is not the one the disease needs does nothing")


def _what_happened(finding: rescue.Finding, gene: str) -> str:
    """The finding, in a clause: where, what was done to which gene, how many publications say so, and how much of a family it was."""
    in_cells = finding.organism == rescue.HUMAN_CELLS

    def named(in_the_species: str, human: str) -> str:
        return in_the_species if in_cells else f"{in_the_species} (the counterpart of {human})"

    rescued, suppressor = named(finding.rescued_in_organism, gene), named(finding.suppressor_in_organism, finding.suppressor)
    what = {
        rescue.LOSS: f"losing {suppressor} rescued the defect of {rescued}",
        rescue.GAIN: f"extra {suppressor} rescued the defect of {rescued}",
        rescue.NOT_SAID: f"a change in {suppressor} suppressed the defect of {rescued}, and the record does not say whether it was a loss or a gain",
    }[finding.done]
    papers = f"reported in {finding.publications} publication{'' if finding.publications == 1 else 's'}" + (f" (PubMed {', '.join(finding.pmids)})" if finding.pmids else "")
    family = f"; the same finding gives {finding.fan_out} pairs of human genes, so it does not say which pair did it" if finding.fan_out > 1 else ""
    return f"in {'human cells' if in_cells else finding.organism} {what}; {papers}{family}"


def _kept(found: dict[str, Candidate]) -> list[Candidate]:
    """The strongest `MOST_PER_GRADE` of each grade, the ties settled by the item so that nothing depends on the order of a dictionary."""
    out = []
    for grade in GRADES:
        of_grade = sorted((c for c in found.values() if c.grade == grade), key=lambda c: (-c.strength, c.item))
        out += of_grade[:MOST_PER_GRADE]
    return out


def for_gene(gene: str) -> list[Candidate]:
    if pharm.directions().get(gene) != "LoF":
        return []
    records = pharm.records()
    # A drug recorded as acting on the gene's own protein the wrong way round would make a loss worse, so it is not offered through another gene either.
    worse = {r.item for r in records.get(gene, ()) if r.lowers}
    rescues = rescue.rescued_by_each(LARGEST_FAMILY)
    accepted = [f for f in rescue.findings().get(gene, ()) if f.fan_out <= LARGEST_FAMILY and rescues.get(f.suppressor, 0) <= MOST_RESCUED]
    # Where a finding of the same two genes says what was done, a finding that does not say adds nothing but the drug that works against it.
    said = {f.suppressor for f in accepted if f.done != rescue.NOT_SAID}
    found: dict[str, Candidate] = {}
    for finding in accepted:
        if finding.done == rescue.NOT_SAID and finding.suppressor in said:
            continue
        grade = "G3" if finding.done == rescue.NOT_SAID else ("G1" if finding.fan_out <= SMALL_FAMILY else "G2")
        for record in records.get(finding.suppressor, ()):
            if record.item in worse or (finding.done == rescue.LOSS and not record.lowers) or (finding.done == rescue.GAIN and not record.raises):
                continue
            acts = f"{pharm.name(record.item)} is recorded as {pharm.acting(record)} {finding.suppressor} ({record.note})"
            because = f"{acts}, and {_what_happened(finding, gene)}"
            if grade == "G3":
                because += "; the direction is not judged, so this may help or harm"
            strength = pharm.drug_strength(record, min(finding.publications, 3) / (3 * finding.fan_out))
            held = found.get(record.item)
            if held is None or (GRADES.index(grade), -strength) < (GRADES.index(held.grade), -held.strength):
                found[record.item] = Candidate(gene=gene, track=library.DRUG, item=record.item, method=METHOD, grade=grade, because=because, strength=strength,
                                               via=finding.suppressor, claim=acts)
    return _kept(found)


def for_all(genes: list[str]) -> list[Candidate]:
    return [candidate for gene in genes for candidate in for_gene(gene)]


@lru_cache(maxsize=1)
def reachable_genes() -> frozenset[str]:
    """Genes this method has a lead for: a loss of function, a finding that another gene rescued it, and a drug acting on that gene in the direction the finding needs."""
    return frozenset(gene for gene in sorted(rescue.findings()) if for_gene(gene))
