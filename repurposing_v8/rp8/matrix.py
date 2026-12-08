#!/usr/bin/env python3
"""What the MATRIX model of Every Cure says about which drug treats which disease, read from the three tables `scripts/fetch_v8_inputs.py` made of its public scores.

MATRIX is a model that was trained on drug-disease pairs and then scores every drug of its list (about 1,700) against every disease of its list (about 22,500). The scores are public, and the table
of them is 39 million rows. Three small tables are kept here, and each answers one question.

**Which diseases does a gene cause?** `diseases()`: Monarch gathers the claims of OMIM, Orphanet and ClinGen that a gene causes a disease. Only the diseases that MATRIX has a list of drugs for are kept,
and a gene is known by the symbol this package uses for it.

**Where does MATRIX put a drug for a disease?** `placings()`: the first thirty drugs of each disease's list, by MATRIX's final score (`transformed_treat_score`), each with two places. The first is the **row**
place: the place of the drug in the list of the disease, among the drugs that have a score for it. The second is the **column** place: the place of the disease in the list that MATRIX gives the drug, among
the diseases that have a score for it. Both are counted by the same score, and a tie (none was found) would go to the smaller identifier.

**Why two places.** The first drugs of one disease are, for a very large share of diseases, the same drugs: of the 1,410 drugs that are among the first thirty of any disease, the hundred that come up most
often hold three places in five. A drug that MATRIX puts first for every disease is not put first for this one in particular, and nothing about the disease can be read from it. The second place says which
is which: if the disease is also among the first of the drug's own diseases, the two lists agree, and the drug stands out for the disease and not for every disease.

**Which catalogue entry is the drug?** `entries()`: a drug of MATRIX is matched to the entries of the two catalogues by the ChEBI identifier, by the InChIKey and by the name (`scripts/fetch_v8_inputs.py` says how).
Several entries can stand for one drug (a salt, a hydrate), and one drug can be on both catalogues.

**What the public table leaves out.** MATRIX was trained on drug-disease pairs, and its documentation says the pairs used in training are left out of the public table. A drug that is a known treatment of a disease
and was in the training is therefore not in the list of that disease at all, which is why some diseases have fewer drugs than the list holds (455 of the 7,452 here), and why a known treatment is mostly
not what this finds.
"""
from __future__ import annotations

import csv
import gzip
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache

from . import paths


@dataclass(frozen=True)
class Disease:
    """One disease that a gene causes, and that MATRIX has a list of drugs for."""

    gene: str
    disease_id: str                  # the MONDO identifier
    name: str                        # as the disease list of Every Cure names it
    sources: tuple[str, ...]         # who says the gene causes it: omim, orphanet, clingen
    scored_drugs: int                # how many drugs have a score for it, which is the length of its list


@dataclass(frozen=True)
class Placing:
    """Where MATRIX puts one drug for one disease: among the disease's drugs (`row_rank` of `scored_drugs`) and among the drug's diseases (`column_rank` of `column_of`). One is the best place."""

    disease_id: str
    drug_id: str                     # the identifier of the drug in the list of Every Cure
    row_rank: int
    column_rank: int
    column_of: int
    score: float


@dataclass(frozen=True)
class Entry:
    """One entry of one catalogue that a drug of MATRIX stands for."""

    drug_id: str
    drug: str                        # the name MATRIX gives the drug, which is not always the name of the entry
    track: str
    therapeutic_id: str
    routes: tuple[str, ...]          # chebi, inchikey, name: which of the three routes reached the entry


def _rows(file: str):
    with gzip.open(paths.NETWORKS / file, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle)


@lru_cache(maxsize=1)
def diseases() -> dict[str, tuple[Disease, ...]]:
    """The diseases each gene causes, by gene, in the order of the table (the disease identifier)."""
    out: dict[str, list[Disease]] = defaultdict(list)
    for row in _rows("matrix_gene_disease.csv.gz"):
        out[row["gene"]].append(Disease(gene=row["gene"], disease_id=row["disease_id"], name=row["disease"], sources=tuple(row["sources"].split(";")), scored_drugs=int(row["scored_drugs"])))
    return {gene: tuple(found) for gene, found in sorted(out.items())}


@lru_cache(maxsize=1)
def placings() -> dict[str, tuple[Placing, ...]]:
    """The first drugs of each disease's list, by disease, the first of the list first."""
    out: dict[str, list[Placing]] = defaultdict(list)
    for row in _rows("matrix_scores.csv.gz"):
        out[row["disease_id"]].append(Placing(disease_id=row["disease_id"], drug_id=row["drug_id"], row_rank=int(row["row_rank"]), column_rank=int(row["column_rank"]),
                                              column_of=int(row["column_of"]), score=float(row["score"])))
    return {disease: tuple(sorted(found, key=lambda p: p.row_rank)) for disease, found in sorted(out.items())}


@lru_cache(maxsize=1)
def entries() -> dict[str, tuple[Entry, ...]]:
    """The entries of the catalogues each drug of MATRIX stands for, by the drug's identifier."""
    out: dict[str, list[Entry]] = defaultdict(list)
    for row in _rows("matrix_drug_entries.csv.gz"):
        out[row["drug_id"]].append(Entry(drug_id=row["drug_id"], drug=row["drug"], track=row["track"], therapeutic_id=row["therapeutic_id"], routes=tuple(row["routes"].split("+"))))
    return {drug: tuple(sorted(found, key=lambda e: (e.track, e.therapeutic_id))) for drug, found in sorted(out.items())}
