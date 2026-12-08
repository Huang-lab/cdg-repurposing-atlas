#!/usr/bin/env python3
"""What yeast, flies, worms and cell lines say about which gene rescues which, read from the table `scripts/fetch_v8_inputs.py` made of the Alliance of Genome Resources' files.

A geneticist who has a broken gene in a model organism looks for a second change that makes the organism well again: a **suppressor**. The curated record of these findings is large (tens of thousands of rows
for the three species with the most work done), and each row names two genes of one species. The table keeps the ones that say one gene rescues or suppresses the defect of another, and maps both genes to the human
genes they are orthologs of, so that a row of yeast genes becomes a pair of human genes: the gene whose defect was rescued, and the gene that rescued it.

**Which gene is which.** In the sources, the first gene of a row (the bait) is the one whose defect is rescued and the second (the hit) is the one that rescues it. Canto, the curation tool of PomBase, words the relation as
"synthetically rescued by", "rescued by overexpression of" and "rescued by", and BioGRID defines the kinds as one gene rescuing the defect of another; `scripts/fetch_v8_inputs.py` says how this was checked against the genes
that FlyBase and WormBase name for suppressing.

**What was done to the suppressing gene.** The kind of finding says it for two of the four kinds. A **synthetic rescue** is a loss: taking the second gene away makes the first one's defect better. A **dosage rescue** is a
gain: more of the second gene makes it better. A **phenotypic suppression** and a **genetic suppression** do not say, and the method does not guess.

**A finding about a family is not a finding about a gene.** One yeast gene may be the ortholog of two human genes, of five, or of sixty (the histones), and a finding about it is then a finding about all of them. The
table says, in `fan_out`, how many human pairs a finding made: 1 is one gene of the species on each side standing for one human gene each, and a gene is never paired with itself. Where several rows of the source make the same
pair, the finding is the narrowest of them, and its publications and rows are those of the rows that made the fewest pairs. A method that reads the table must say how much of a family it accepts.

**A gene that rescues many genes says nothing about any one.** A suppressor that is recorded as rescuing dozens of different genes is a general helper (a chaperone, a regulator of growth, a gene that keeps a cell alive
under any stress) and its link to any one gene is a fact about helpers. `rescued_by_each` counts, for each suppressor, how many different genes it rescues in findings the method accepts, which is what the hub test reads.
"""
from __future__ import annotations

import csv
import gzip
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache

from . import paths

# What the kind of finding says was done to the suppressing gene: taking it away, giving more of it, or not saying.
LOSS, GAIN, NOT_SAID = "loss", "gain", "not said"
WHAT_WAS_DONE = {
    "synthetic rescue": LOSS,
    "dosage rescue": GAIN,
    "phenotypic suppression": NOT_SAID,
    "genetic suppression": NOT_SAID,
}
HUMAN_CELLS = "Homo sapiens"


@dataclass(frozen=True)
class Finding:
    """One gene rescuing another in one species, by one kind of finding, as the table records it."""

    rescued: str                 # the human gene whose defect was rescued
    suppressor: str              # the human gene that rescued it
    kind: str                    # synthetic rescue, dosage rescue, phenotypic suppression or genetic suppression
    organism: str
    rescued_in_organism: str     # what the gene is called in the species (up to three, joined by "/")
    suppressor_in_organism: str
    publications: int
    pmids: tuple[str, ...]       # up to three PubMed numbers, the smallest first
    rows: int
    fan_out: int                 # how many human pairs the finding made, at the least of the rows that make it

    @property
    def done(self) -> str:
        """What was done to the suppressing gene: `LOSS`, `GAIN` or `NOT_SAID`."""
        return WHAT_WAS_DONE[self.kind]


@lru_cache(maxsize=1)
def findings() -> dict[str, tuple[Finding, ...]]:
    """Every finding, by the human gene whose defect was rescued, in the order of the table (suppressor, kind, species)."""
    out: dict[str, list[Finding]] = defaultdict(list)
    with gzip.open(paths.NETWORKS / "genetic_rescue.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            out[row["rescued_gene"]].append(Finding(
                rescued=row["rescued_gene"], suppressor=row["suppressor_gene"], kind=row["kind"], organism=row["organism"],
                rescued_in_organism=row["rescued_in_organism"], suppressor_in_organism=row["suppressor_in_organism"],
                publications=int(row["publications"]), pmids=tuple(p for p in row["pmids"].split(";") if p), rows=int(row["rows"]), fan_out=int(row["fan_out"]),
            ))
    return {gene: tuple(found) for gene, found in sorted(out.items())}


@lru_cache(maxsize=None)
def rescued_by_each(largest_fan_out: int) -> dict[str, int]:
    """For each suppressor, how many different human genes it is recorded as rescuing, counting only the findings whose fan-out is at most `largest_fan_out`."""
    rescued: dict[str, set[str]] = defaultdict(set)
    for gene, found in findings().items():
        for finding in found:
            if finding.fan_out <= largest_fan_out:
                rescued[finding.suppressor].add(gene)
    return {suppressor: len(genes) for suppressor, genes in sorted(rescued.items())}
