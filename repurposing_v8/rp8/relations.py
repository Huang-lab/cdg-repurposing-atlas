#!/usr/bin/env python3
"""How two genes are related, and how good a backup one is for the other.

When a gene is broken, another gene that does the same job may be able to cover for it, and a drug that raises that second gene becomes a hypothesis.
Everything turns on how good the backup is, and version 6 answered that with a chain of yes-or-no filters, each of which either kept a pair or deleted it.
A pair that failed a filter vanished with no record, and a filter written to remove a wrong pair removed defensible ones with it: 45 of the 198 CDG genes lost every backup they had.

Here the question is answered with a grade and the reason for it, from four independent sources, and nothing is deleted for being a weak backup. It is shown as a weak backup.

| Grade | What it means | What has to be true |
| --- | --- | --- |
| `P1` | stands in | either protein can run the same reaction on its own, or the two have exactly the same enzyme activities, or they are two names for one protein |
| `P2` | partly covers | the backup has some but not all of the enzyme activities, or the two are close relatives of the same family |
| `P3` | related only | the two are in the same family, with nothing recorded about whether one can do the other's job |
| none | not a backup | the two work side by side in one machine and neither can run it alone, so raising one cannot cover for the other |

Being in the same complex is not on its own a reason to reject a pair, because many real alternatives sit inside one complex.
It is a reason only when there is no evidence of substitution at all; then the two are co-workers, like the subunits of the oligosaccharyltransferase, and raising one cannot replace the other.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache

import pandas as pd

from . import humangem, paths

# Below this, two proteins of one family are too distant for sequence relatedness alone to say anything about covering for each other.
MIN_PERCENT_IDENTITY = 45.0
# A complex with more members than this is a machine like the ribosome; co-membership says nothing about two genes in particular.
MAX_COMPLEX_MEMBERS = 15

GRADES = ("P1", "P2", "P3")
MEANING = {
    "P1": "stands in: either protein can do the whole job on its own",
    "P2": "partly covers: the backup does some of the job, not all of it",
    "P3": "related only: same family, with nothing recorded about covering",
}


@dataclass(frozen=True)
class Backup:
    gene: str
    backup: str
    grade: str
    because: str


@lru_cache(maxsize=1)
def _enzyme_activities() -> tuple[dict[str, frozenset[str]], dict[tuple[str, str], float], dict[str, str]]:
    """What each gene's enzyme numbers are, how similar two related proteins are, and what family each belongs to."""
    activities: dict[str, set[str]] = defaultdict(set)
    identity: dict[tuple[str, str], float] = {}
    family: dict[str, str] = {}
    with open(paths.ENGINE_CACHES / "paralog_candidates.csv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            gene, backup = row["gene"], row["paralog"]
            activities[gene] |= {e.strip() for e in row["gene_ec"].split(";") if e.strip()}
            activities[backup] |= {e.strip() for e in row["paralog_ec"].split(";") if e.strip()}
            if row["gene_family"]:
                family.setdefault(gene, row["gene_family"])
            if row["paralog_family"]:
                family.setdefault(backup, row["paralog_family"])
            if gene == backup:
                continue
            try:
                score = float(row["min_pct_id"])
            except ValueError:
                continue
            for key in ((gene, backup), (backup, gene)):
                identity[key] = max(identity.get(key, 0.0), score)
    return {g: frozenset(e) for g, e in activities.items()}, identity, family


@lru_cache(maxsize=1)
def _same_protein() -> dict[str, frozenset[str]]:
    """Genes that share one reviewed protein entry, such as the two copies of the survival motor neuron gene."""
    frame = pd.read_csv(paths.NETWORKS / "uniprot_human_reviewed.csv.gz", dtype=str, keep_default_na=False)
    out: dict[str, set[str]] = defaultdict(set)
    for primary in frame["gene_primary"]:
        names = [n.strip() for n in primary.split(";") if n.strip()]
        if 2 <= len(names) <= 3:
            for name in names:
                out[name] |= {other for other in names if other != name}
    return {gene: frozenset(others) for gene, others in sorted(out.items())}


@lru_cache(maxsize=1)
def _complex_partners() -> dict[str, frozenset[str]]:
    """Genes that sit together in one complex of a size where co-membership says something about them in particular."""
    frame = pd.read_csv(paths.NETWORKS / "complexportal_human.csv.gz", dtype=str, keep_default_na=False)
    out: dict[str, set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        size = int(row.n_uniprot) if str(row.n_uniprot).isdigit() else 99
        if size > MAX_COMPLEX_MEMBERS:
            continue
        members = sorted({g.strip() for g in row.genes.split(";") if g.strip()})
        for gene in members:
            out[gene] |= {other for other in members if other != gene}
    return {gene: frozenset(others) for gene, others in sorted(out.items())}


@lru_cache(maxsize=1)
def _family_pairs() -> dict[str, frozenset[str]]:
    """Genes HGNC places in one family, which is where a candidate backup comes from when nothing functional is recorded."""
    frame = pd.read_csv(paths.NETWORKS / "hgnc_paralog_pairs.csv.gz", dtype=str, keep_default_na=False)
    out: dict[str, set[str]] = defaultdict(set)
    for row in frame.itertuples(index=False):
        if row.gene_a and row.gene_b and row.gene_a != row.gene_b:
            out[row.gene_a].add(row.gene_b)
            out[row.gene_b].add(row.gene_a)
    return {gene: frozenset(others) for gene, others in sorted(out.items())}


def complex_partners_of(gene: str) -> frozenset[str]:
    """The genes that sit in one small complex with this one."""
    return _complex_partners().get(gene, frozenset())


def family_of(gene: str) -> frozenset[str]:
    """The genes HGNC places in one family with this one."""
    return _family_pairs().get(gene, frozenset())


def grade(gene: str, backup: str) -> Backup | None:
    """How good a backup `backup` is for `gene`, and why, or nothing when it is not a backup at all."""
    if gene == backup:
        return None
    activities, identity, family = _enzyme_activities()
    model = humangem.read()

    # Two proteins recorded as members of one small complex build one machine between them, so raising either cannot replace the other.
    # This comes first because it beats the other three sources when they disagree, and here they sometimes do.
    # The metabolic model writes a handful of obligate pairs as alternatives, among them POMT1 with POMT2, ALG13 with ALG14, PIGF with PIGO and B4GALT1 with LALBA;
    # in each of those the two proteins are the two halves of one enzyme, and an enzyme number recorded against both belongs to the pair and not to either one.
    # Across the 198 CDG genes this overrules 25 of 2,192 pairs the model calls alternatives, and every one of the 25 is a pair of obligate partners.
    if backup in _complex_partners().get(gene, frozenset()):
        return None

    shared_reactions = model.substitutable(gene, backup)
    if shared_reactions:
        example = sorted(shared_reactions)[0]
        return Backup(gene, backup, "P1", f"either protein can run the same reaction on its own ({len(shared_reactions)} in the metabolic model, for example {example})")

    if backup in _same_protein().get(gene, frozenset()):
        return Backup(gene, backup, "P1", "the two are listed as one protein entry")

    mine, theirs = activities.get(gene, frozenset()), activities.get(backup, frozenset())
    shared = mine & theirs
    if mine and shared == mine:
        return Backup(gene, backup, "P1", f"the backup has every enzyme activity of the gene ({', '.join(sorted(mine))})")
    if mine and shared and len(shared) * 2 >= len(mine):
        return Backup(gene, backup, "P2", f"the backup has {len(shared)} of the gene's {len(mine)} enzyme activities ({', '.join(sorted(shared))})")

    if mine and theirs and not shared:
        return Backup(gene, backup, "P3", "the two are related but their recorded enzyme activities do not overlap")

    related = backup in _family_pairs().get(gene, frozenset()) or (family.get(gene) and family.get(gene) == family.get(backup))
    if not related:
        return None
    closeness = identity.get((gene, backup), 0.0)
    if closeness >= MIN_PERCENT_IDENTITY:
        return Backup(gene, backup, "P2", f"close relatives of the same family, alike in {closeness:.0f} of every 100 amino acids")
    if model.both_present(gene, backup):
        return Backup(gene, backup, "P3", "both act in metabolism, and the model has them doing different reactions")
    return Backup(gene, backup, "P3", "same family, with nothing recorded about whether one can do the other's job")


def backups_for(gene: str) -> list[Backup]:
    """Every gene that might cover for this one, best grade first."""
    candidates = set()
    candidates |= _family_pairs().get(gene, frozenset())
    candidates |= _same_protein().get(gene, frozenset())
    candidates |= _complex_partners().get(gene, frozenset())
    activities, identity, family = _enzyme_activities()
    candidates |= {other for (one, other) in identity if one == gene}
    model = humangem.read()
    for rid in model.gene_reactions.get(gene, frozenset()):
        candidates |= set(model.reactions[rid].genes)
    out = [b for b in (grade(gene, other) for other in sorted(candidates)) if b is not None]
    return sorted(out, key=lambda b: (GRADES.index(b.grade), b.backup))
